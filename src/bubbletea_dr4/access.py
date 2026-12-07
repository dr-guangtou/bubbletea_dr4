"""Resilient dual-backend data access for Gaia DR4, Legacy Survey DR10.1, DESI, and SDSS.

Combines:
1. Authenticated ESA Gaia Archive TAP (sync + async ADQL with retry/backoff) for
   full DR4 multi-table joins (`gaia_source`, `all_source_astrometry`, `all_source_flags`,
   `spurious_signal`, `galaxy_candidates`, `qso_candidates`, `gaia_crf4`, `vari_agn`,
   `dr3_neighbourhood`) and DataLink products.
2. LSDB HATS cloud-native catalog access with retry/backoff for `legacysurvey_dr10.1`,
   `desi_dr1_zcat`, `sdss_dr18_specphotoall`, `gaia_dr4`, and `gaia_dr4_all_source`.
3. Programmatic 30 GB sandbox storage-budget guard across `~/data/gaia/`.
"""

from __future__ import annotations

import io
import logging
import os
import subprocess
import time
from pathlib import Path
from typing import Any

import lsdb
import numpy as np
import pandas as pd
import requests

from bubbletea_dr4.config import (
    ESA_GAIA_LOGIN_URL,
    ESA_GAIA_TAP_URL,
    LSDB_HATS_URLS,
    STORAGE_DIR,
)

logger = logging.getLogger(__name__)

SANDBOX_ROOT = STORAGE_DIR.parent
MAX_SANDBOX_GB = 30.0

DR4_FULL_FEATURE_COLUMNS_SQL = """
    gs.source_id,
    gs.ra,
    gs.dec,
    gs.l,
    gs.b,
    gs.phot_g_mean_mag,
    gs.phot_bp_mean_mag,
    gs.phot_rp_mean_mag,
    gs.bp_rp,
    gs.phot_g_mean_flux,
    gs.phot_g_mean_flux_error,
    gs.phot_g_mean_flux_over_error,
    gs.phot_bp_mean_flux,
    gs.phot_bp_mean_flux_error,
    gs.phot_bp_mean_flux_over_error,
    gs.phot_rp_mean_flux,
    gs.phot_rp_mean_flux_error,
    gs.phot_rp_mean_flux_over_error,
    gs.parallax,
    gs.parallax_error,
    gs.parallax_over_error,
    gs.tentative_parallax_bias,
    gs.pm,
    gs.pmra,
    gs.pmra_error,
    gs.pmdec,
    gs.pmdec_error,
    gs.pmra_pmdec_corr,
    gs.astrometric_params,
    gs.astrometry_origin,
    gs.g_photometry_origin,
    gs.colour_origin,
    gs.unreliable_astrometry,
    gs.unreliable_g_photometry,
    gs.astrometric_gof_al,
    gs.astrometric_excess_noise,
    gs.ruwe,
    gs.ipd_frac_high_gof,
    gs.ipd_gof_harmonic_amplitude,
    gs.ipd_gof_harmonic_phase,
    gs.ipd_frac_multi_peak,
    gs.ipd_frac_odd_win,
    gs.blended,
    gs.visibility_periods_used,
    gs.phot_variable_flag,
    gs.phot_variable_score,
    gs.phot_variable_best_class,
    gs.classprob_dsc_combmod_galaxy,
    gs.classprob_dsc_combmod_quasar,
    gs.classprob_dsc_combmod_star,
    asa.quality_flag,
    asa.duplicated_source,
    asa.sea_env_flag,
    asa.sea_num_detections,
    asa.sea_num_components,
    asa.sea_power_ratio,
    asa.sea_power_fraction,
    asf.non_single_star,
    asf.in_galaxy_candidates,
    asf.in_qso_candidates,
    asf.has_xp,
    asf.has_epoch_astrometry,
    ss.phot_g_corr_ipd,
    ss.phot_g_corr_exf,
    ss.phot_g_scanangle_ampl2,
    ss.phot_g_scanangle_ampl2_over_error,
    ss.phot_g_scanangle_f2,
    ss.astro_scanangle_ampl3,
    ss.astro_scanangle_ampl3_over_error,
    ss.astro_scanangle_f2,
    gc.radius_sersic,
    gc.n_sersic,
    gc.flags_sersic,
    gc.radius_de_vaucouleurs,
    gc.flags_de_vaucouleurs,
    gc.redshift_ugc,
    qc.redshift_qsoc,
    qc.host_galaxy_detected,
    qc.host_galaxy_flag,
    crf.in_crf4,
    va.qso_variability,
    va.non_qso_variability
"""

DR4_FULL_JOIN_FROM_SQL = """
FROM gaiadr4.gaia_source AS gs
LEFT JOIN gaiadr4.all_source_astrometry AS asa ON gs.source_id = asa.source_id
LEFT JOIN gaiadr4.all_source_flags AS asf ON gs.source_id = asf.source_id
LEFT JOIN gaiadr4.spurious_signal AS ss ON gs.source_id = ss.source_id
LEFT JOIN gaiadr4.galaxy_candidates AS gc ON gs.source_id = gc.source_id
LEFT JOIN gaiadr4.qso_candidates AS qc ON gs.source_id = qc.source_id
LEFT JOIN gaiadr4.gaia_crf4 AS crf ON gs.source_id = crf.source_id
LEFT JOIN gaiadr4.vari_agn AS va ON gs.source_id = va.source_id
"""


def measure_sandbox_gb(root: Path = SANDBOX_ROOT) -> float:
    """Measure exact cumulative disk usage under ``root`` in GiB."""
    completed = subprocess.run(
        ["du", "-sk", str(root)],
        capture_output=True,
        text=True,
        check=True,
    )
    kib = int(completed.stdout.strip().split()[0])
    return kib / (1024.0 * 1024.0)


def check_storage_budget(max_gb: float = MAX_SANDBOX_GB, root: Path = SANDBOX_ROOT) -> float:
    """Verify cumulative sandbox usage stays below ``max_gb``; raise RuntimeError if exceeded."""
    used_gb = measure_sandbox_gb(root)
    logger.info("Sandbox disk usage (%s): %.3f GiB / %.1f GiB cap", root, used_gb, max_gb)
    if used_gb >= max_gb:
        raise RuntimeError(
            f"Sandbox storage budget exceeded: {used_gb:.2f} GiB >= {max_gb:.1f} GiB at {root}. "
            "Pausing execution per PI guardrail."
        )
    return used_gb


def _load_esa_credentials() -> tuple[str, str]:
    """Read ESA credentials from environment (falling back to sourcing ~/.zprofile)."""
    user = os.environ.get("ESA_DATA_USER")
    password = os.environ.get("ESA_DATA_PASS")
    if user and password:
        return user, password

    zprofile = Path.home() / ".zprofile"
    if zprofile.exists():
        cmd = 'source ~/.zprofile 2>/dev/null; printf "%s\\n%s" "$ESA_DATA_USER" "$ESA_DATA_PASS"'
        completed = subprocess.run(
            ["zsh", "-c", cmd],
            capture_output=True,
            text=True,
            check=False,
        )
        lines = completed.stdout.splitlines()
        if len(lines) >= 2 and lines[0] and lines[1]:
            return lines[0], lines[1]

    raise RuntimeError(
        "ESA_DATA_USER and ESA_DATA_PASS are not available in environment or ~/.zprofile."
    )


class ESAGaiaClient:
    """Authenticated ESA Gaia Archive TAP client with sync/async queries and retries."""

    def __init__(self, timeout_sec: int = 120) -> None:
        self.timeout_sec = timeout_sec
        self.session = requests.Session()
        self._logged_in = False

    def login(self) -> None:
        """Authenticate against ESA TAP using environment credentials (never logged)."""
        if self._logged_in:
            return
        user, password = _load_esa_credentials()
        resp = self.session.post(
            ESA_GAIA_LOGIN_URL,
            data={"username": user, "password": password},
            timeout=30,
        )
        resp.raise_for_status()
        self._logged_in = True
        logger.info("Authenticated with ESA Gaia Archive TAP.")

    def query_sync(
        self,
        adql: str,
        max_retries: int = 4,
        dtype: dict[str, Any] | None = None,
    ) -> pd.DataFrame:
        """Execute a synchronous ADQL query and return a DataFrame with string-safe IDs."""
        self.login()
        default_dtype: dict[str, Any] = {"source_id": str, "dr3_source_id": str}
        if dtype:
            default_dtype.update(dtype)

        last_err: Exception | None = None
        for attempt in range(1, max_retries + 1):
            try:
                resp = self.session.post(
                    f"{ESA_GAIA_TAP_URL}/sync",
                    data={
                        "REQUEST": "doQuery",
                        "LANG": "ADQL",
                        "FORMAT": "csv",
                        "QUERY": adql,
                    },
                    timeout=self.timeout_sec,
                )
                if resp.status_code in {429, 500, 502, 503, 504}:
                    raise requests.HTTPError(f"HTTP {resp.status_code}: {resp.text[:200]}")
                resp.raise_for_status()
                text = resp.text.strip()
                if not text:
                    return pd.DataFrame()
                return pd.read_csv(io.StringIO(text), dtype=default_dtype)
            except Exception as exc:  # noqa: BLE001
                last_err = exc
                wait = min(2.0**attempt, 20.0)
                logger.warning(
                    "ESA TAP sync attempt %d/%d failed (%s); retrying in %.1fs",
                    attempt,
                    max_retries,
                    str(exc)[:140],
                    wait,
                )
                time.sleep(wait)
        raise RuntimeError(f"ESA TAP sync failed after {max_retries} retries: {last_err}")

    def query_async(
        self,
        adql: str,
        poll_interval_sec: float = 2.0,
        max_wait_sec: int = 900,
        dtype: dict[str, Any] | None = None,
    ) -> pd.DataFrame:
        """Submit an asynchronous ADQL job on authenticated ESA TAP and download CSV."""
        self.login()
        default_dtype: dict[str, Any] = {"source_id": str, "dr3_source_id": str}
        if dtype:
            default_dtype.update(dtype)

        resp = self.session.post(
            f"{ESA_GAIA_TAP_URL}/async",
            data={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "PHASE": "RUN",
                "QUERY": adql,
            },
            allow_redirects=False,
            timeout=60,
        )
        if resp.status_code not in {200, 303}:
            resp.raise_for_status()
        job_url = resp.headers.get("Location")
        if not job_url:
            raise RuntimeError(f"ESA async TAP did not return job Location: {resp.text[:200]}")

        t0 = time.perf_counter()
        while True:
            phase_resp = self.session.get(f"{job_url}/phase", timeout=30)
            phase_resp.raise_for_status()
            phase = phase_resp.text.strip().upper()
            if phase == "COMPLETED":
                break
            if phase in {"ERROR", "ABORTED"}:
                err_resp = self.session.get(f"{job_url}/error", timeout=30)
                raise RuntimeError(f"ESA async job {job_url} ended in {phase}: {err_resp.text}")
            if time.perf_counter() - t0 > max_wait_sec:
                raise TimeoutError(f"ESA async job {job_url} exceeded {max_wait_sec}s")
            time.sleep(poll_interval_sec)

        result_resp = self.session.get(f"{job_url}/results/result", timeout=180)
        result_resp.raise_for_status()
        text = result_resp.text.strip()
        if not text:
            return pd.DataFrame()
        return pd.read_csv(io.StringIO(text), dtype=default_dtype)

    def fetch_dr4_by_source_ids(
        self,
        source_ids: list[str],
        chunk_size: int = 400,
    ) -> pd.DataFrame:
        """Fetch full multi-table Gaia DR4 features for a list of string DR4 ``source_id``s."""
        clean_ids = sorted({str(sid).strip() for sid in source_ids if str(sid).strip().isdigit()})
        if not clean_ids:
            return pd.DataFrame()

        frames: list[pd.DataFrame] = []
        for idx in range(0, len(clean_ids), chunk_size):
            batch = clean_ids[idx : idx + chunk_size]
            id_list = ", ".join(batch)
            adql = (
                f"SELECT {DR4_FULL_FEATURE_COLUMNS_SQL} "
                f"{DR4_FULL_JOIN_FROM_SQL} "
                f"WHERE gs.source_id IN ({id_list})"
            )
            df = self.query_sync(adql)
            if not df.empty:
                frames.append(df)
            logger.info(
                "Fetched DR4 features batch %d-%d / %d -> %d rows",
                idx + 1,
                min(idx + chunk_size, len(clean_ids)),
                len(clean_ids),
                len(df),
            )
        if not frames:
            return pd.DataFrame()
        out = pd.concat(frames, ignore_index=True)
        return out.drop_duplicates(subset=["source_id"]).reset_index(drop=True)

    def map_dr3_to_dr4_ids(
        self,
        dr3_ids: list[str],
        chunk_size: int = 500,
    ) -> pd.DataFrame:
        """Map Gaia DR3 ``source_id`` strings to Gaia DR4 via ``gaiadr4.dr3_neighbourhood``."""
        clean_ids = sorted({str(sid).strip() for sid in dr3_ids if str(sid).strip().isdigit()})
        if not clean_ids:
            return pd.DataFrame()
        frames: list[pd.DataFrame] = []
        for idx in range(0, len(clean_ids), chunk_size):
            batch = clean_ids[idx : idx + chunk_size]
            adql = (
                "SELECT dr3_source_id, source_id, angular_distance, magnitude_difference, "
                "probable_match, proper_motion_propagation "
                "FROM gaiadr4.dr3_neighbourhood "
                f"WHERE dr3_source_id IN ({', '.join(batch)})"
            )
            df = self.query_sync(adql)
            if not df.empty:
                frames.append(df)
        if not frames:
            return pd.DataFrame()
        return pd.concat(frames, ignore_index=True)


def open_lsdb_with_retry(
    catalog_key: str,
    columns: list[str] | None = None,
    search_filter: Any = None,
    max_retries: int = 4,
) -> lsdb.Catalog:
    """Open an LSDB HATS catalog with bounded retry-with-backoff against transient HTTP drops."""
    url = LSDB_HATS_URLS[catalog_key]
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            return lsdb.open_catalog(url, columns=columns, search_filter=search_filter)
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            wait = min(2.0**attempt, 16.0)
            logger.warning(
                "LSDB open_catalog(%s) attempt %d/%d failed (%s); retrying in %.1fs",
                catalog_key,
                attempt,
                max_retries,
                str(exc)[:140],
                wait,
            )
            time.sleep(wait)
    raise RuntimeError(f"LSDB open_catalog({catalog_key}) failed after retries: {last_err}")


def crossmatch_points_to_lsdb(
    points_df: pd.DataFrame,
    catalog_key: str,
    columns: list[str],
    ra_col: str = "ra",
    dec_col: str = "dec",
    radius_arcsec: float = 1.5,
    suffixes: tuple[str, str] = ("", "_ls"),
    max_retries: int = 4,
) -> pd.DataFrame:
    """Cross-match a small in-memory table of sky positions against an LSDB HATS catalog."""
    if points_df.empty:
        return pd.DataFrame()

    pts = points_df.copy()
    pts[ra_col] = pts[ra_col].astype(np.float64)
    pts[dec_col] = pts[dec_col].astype(np.float64)
    local_cat = lsdb.from_dataframe(
        pts,
        ra_column=ra_col,
        dec_column=dec_col,
        margin_threshold=max(radius_arcsec, 5.0),
    )

    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            remote_cat = open_lsdb_with_retry(catalog_key, columns=columns)
            matched = local_cat.crossmatch(
                remote_cat,
                radius_arcsec=radius_arcsec,
                n_neighbors=1,
                suffixes=suffixes,
            ).compute()
            return pd.DataFrame(matched).reset_index(drop=True)
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            wait = min(3.0**attempt, 30.0)
            logger.warning(
                "LSDB crossmatch(%s) attempt %d/%d failed (%s); retrying in %.1fs",
                catalog_key,
                attempt,
                max_retries,
                str(exc)[:160],
                wait,
            )
            time.sleep(wait)
    raise RuntimeError(f"LSDB crossmatch({catalog_key}) failed after retries: {last_err}")
