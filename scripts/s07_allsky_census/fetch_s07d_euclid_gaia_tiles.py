"""Phase 7D (Step 1A): Fetch Gaia DR4 multi-table pre-candidates across the Euclid DR1 lonely sky.

Scans all 77 HEALPix order-3 primary-key tiles covering the PI-approved locked lonely sky
overlapping Euclid DR1 MER-wide (``1,809.5 deg^2``: ``387.8 deg^2`` North + ``1,421.8 deg^2``
South) down to ``G <= 21.5`` using the benchmarked 98%-UCD-recall lossless SQL retrieval floor
and full 4-table DR4 LEFT JOINs (``gaia_source``, ``all_source_astrometry``,
``all_source_flags``, ``spurious_signal``).

Checkpointed per order-3 tile under ``~/data/gaia/storage/s07_allsky/euclid_dr4_tiles_ord3/``
with automatic order-4 subtile fallback on timeout.

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07d_euclid_lonely_gaia_raw_v1.parquet``
"""

from __future__ import annotations

import concurrent.futures
import json
import logging
import threading
import time

import numpy as np
import pandas as pd

from bubbletea_dr4.access import ESAGaiaClient, check_storage_budget
from bubbletea_dr4.config import RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.features import (
    apply_stellar_flux_excess_locus,
    compute_dr4_derived_features,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07d_fetch_gaia")

S07_DIR = STORAGE_DIR / "s07_allsky"
TILE_DIR = S07_DIR / "euclid_dr4_tiles_ord3"
MASK_PQ = S07_DIR / "s07b_locked_lonely_mask_ord6_v1.parquet"
LOCUS_JSON = RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json"

_thread_local = threading.local()


def _get_esa_client() -> ESAGaiaClient:
    client = getattr(_thread_local, "esa", None)
    if client is None:
        client = ESAGaiaClient(timeout_sec=150)
        client.login()
        _thread_local.esa = client
    return client


def _build_tile_adql(sid_lo: int, sid_hi: int) -> str:
    return f"""
    SELECT
        gs.source_id, gs.ra, gs.dec, gs.l, gs.b,
        gs.phot_g_mean_mag, gs.phot_bp_mean_mag, gs.phot_rp_mean_mag, gs.bp_rp,
        gs.phot_g_mean_flux, gs.phot_bp_mean_flux, gs.phot_rp_mean_flux,
        gs.parallax, gs.parallax_error, gs.tentative_parallax_bias,
        gs.pmra, gs.pmra_error, gs.pmdec, gs.pmdec_error, gs.pmra_pmdec_corr,
        gs.astrometric_params, gs.astrometry_origin, gs.unreliable_g_photometry,
        gs.astrometric_gof_al, gs.astrometric_excess_noise, gs.ruwe,
        gs.ipd_frac_high_gof, gs.ipd_gof_harmonic_amplitude, gs.ipd_frac_multi_peak,
        gs.phot_variable_flag, gs.phot_variable_score,
        gs.classprob_dsc_combmod_galaxy, gs.classprob_dsc_combmod_quasar,
        gs.classprob_dsc_combmod_star,
        asa.sea_env_flag, asa.sea_power_ratio, asa.sea_power_fraction,
        asf.non_single_star, asf.in_galaxy_candidates,
        asf.in_qso_candidates, asf.has_epoch_astrometry,
        ss.phot_g_corr_ipd, ss.phot_g_corr_exf, ss.phot_g_scanangle_ampl2
    FROM gaiadr4.gaia_source AS gs
    LEFT JOIN gaiadr4.all_source_astrometry AS asa ON gs.source_id = asa.source_id
    LEFT JOIN gaiadr4.all_source_flags AS asf ON gs.source_id = asf.source_id
    LEFT JOIN gaiadr4.spurious_signal AS ss ON gs.source_id = ss.source_id
    WHERE gs.source_id BETWEEN {sid_lo} AND {sid_hi}
      AND gs.phot_g_mean_mag BETWEEN 13.95 AND 21.52
      AND (gs.phot_bp_mean_mag - gs.phot_rp_mean_mag) BETWEEN 0.38 AND 2.22
      AND gs.phot_g_mean_flux > 0
      AND ((gs.phot_bp_mean_flux + gs.phot_rp_mean_flux)
           / gs.phot_g_mean_flux) BETWEEN 1.35 AND 16.0
      AND (gs.astrometric_gof_al >= 2.0 OR gs.astrometric_excess_noise >= 1.0)
      AND (
          gs.astrometric_params = 3
          OR (
              gs.parallax_error > 0 AND ABS(gs.parallax) / gs.parallax_error <= 6.5
              AND gs.pmra_error > 0 AND ABS(gs.pmra) / gs.pmra_error <= 6.5
              AND gs.pmdec_error > 0 AND ABS(gs.pmdec) / gs.pmdec_error <= 6.5
          )
      )
    """


def fetch_one_order3_tile(ipix3: int, valid_ipix6_set: set[int]) -> tuple[int, int, float]:
    """Fetch, filter to locked Euclid-lonely order-6 pixels, and cache one order-3 tile."""
    ckpt = TILE_DIR / f"dr4_ord3_{ipix3:04d}.parquet"
    if ckpt.exists():
        df_c = pd.read_parquet(ckpt, columns=["source_id"])
        return ipix3, len(df_c), 0.0

    t0 = time.perf_counter()
    esa = _get_esa_client()
    sid_lo = int(ipix3) << 53
    sid_hi = ((int(ipix3) + 1) << 53) - 1

    try:
        df = esa.query_sync(_build_tile_adql(sid_lo, sid_hi))
    except Exception as exc:  # noqa: BLE001
        logger.warning(
            "Tile %04d sync failed (%s); falling back to 4 order-4 subtiles.", ipix3, str(exc)[:100]
        )
        sub_frames = []
        for sub4 in range(4):
            ip4 = (int(ipix3) << 2) + sub4
            lo4 = ip4 << 51
            hi4 = ((ip4 + 1) << 51) - 1
            sub_df = esa.query_sync(_build_tile_adql(lo4, hi4))
            if not sub_df.empty:
                sub_frames.append(sub_df)
        df = pd.concat(sub_frames, ignore_index=True) if sub_frames else pd.DataFrame()

    if not df.empty:
        df["source_id"] = df["source_id"].astype(str)
        sids_int = df["source_id"].astype(np.int64).to_numpy()
        ipix6 = sids_int >> 47
        keep = np.isin(ipix6, list(valid_ipix6_set))
        df = df.loc[keep].copy()
        df["ipix6"] = ipix6[keep]
    else:
        df = pd.DataFrame(columns=["source_id", "ipix6"])

    df.to_parquet(ckpt, index=False)
    dt = time.perf_counter() - t0
    return ipix3, len(df), dt


def main() -> None:
    check_storage_budget()
    TILE_DIR.mkdir(parents=True, exist_ok=True)

    mask = pd.read_parquet(MASK_PQ)
    euc_lonely = mask[mask["is_lonely_primary"] & mask["in_euclid_dr1_mer"]].copy()
    valid_ipix6 = set(euc_lonely["ipix6"].astype(np.int64).tolist())
    ord3_tiles = sorted({ip6 >> 6 for ip6 in valid_ipix6})
    logger.info(
        "Phase 7D Euclid-lonely footprint: %d order-6 pixels (%.1f deg^2) across %d order-3 tiles.",
        len(valid_ipix6),
        len(valid_ipix6) * 0.8392936452111669,
        len(ord3_tiles),
    )

    done = 0
    total_rows = 0
    t_start = time.perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(fetch_one_order3_tile, t, valid_ipix6): t for t in ord3_tiles}
        for fut in concurrent.futures.as_completed(futs):
            ip3, nrows, dt = fut.result()
            done += 1
            total_rows += nrows
            if done % 10 == 0 or done == len(ord3_tiles):
                elapsed = time.perf_counter() - t_start
                logger.info(
                    "Progress %2d / %2d tiles | last tile %04d: %5d rows (%.1fs) | "
                    "cumulative=%d rows (%.1f min)",
                    done,
                    len(ord3_tiles),
                    ip3,
                    nrows,
                    dt,
                    total_rows,
                    elapsed / 60.0,
                )

    # Concatenate all 77 checkpointed tiles & enrich with DR4 features + mask metadata
    frames = []
    for ip3 in ord3_tiles:
        p = TILE_DIR / f"dr4_ord3_{ip3:04d}.parquet"
        if p.exists():
            sub = pd.read_parquet(p)
            if not sub.empty:
                frames.append(sub)
    full = (
        pd.concat(frames, ignore_index=True)
        .drop_duplicates(subset=["source_id"])
        .reset_index(drop=True)
    )
    full["source_id"] = full["source_id"].astype(str)

    # Compute standardized derived DR4 features + stellar flux-excess locus
    full = compute_dr4_derived_features(full)
    locus = json.loads(LOCUS_JSON.read_text(encoding="utf-8"))
    full = apply_stellar_flux_excess_locus(full, locus)

    # Attach locked mask columns (including PI-approved bonus lonely flags & nearest host!)
    mask_cols = [
        "ipix6",
        "sigma_g215_deg2",
        "ebv_sf11_med",
        "m10_min",
        "is_lonely_primary",
        "is_lonely_strict_1p5rvir",
        "is_lonely_d50_m90",
        "is_lonely_d50_m90_1p5rvir",
        "in_legacy_dr10_1",
        "in_euclid_dr1_north",
        "in_euclid_dr1_south",
        "nearest_host_name",
        "nearest_host_d_mpc",
        "nearest_host_log_mstar",
        "nearest_host_sep_kpc",
        "nearest_host_sep_rvir",
    ]
    full = full.merge(mask[mask_cols], on="ipix6", how="left")

    out_pq = S07_DIR / "s07d_euclid_lonely_gaia_raw_v1.parquet"
    full.to_parquet(out_pq, index=False)
    check_storage_budget()

    record_outputs(outputs=[out_pq], inputs=[MASK_PQ, LOCUS_JSON])
    logger.info(
        "Saved %d Euclid-lonely Gaia DR4 pre-candidates to %s (%.1f MB).",
        len(full),
        out_pq,
        out_pq.stat().st_size / (1024.0 * 1024.0),
    )


if __name__ == "__main__":
    main()
