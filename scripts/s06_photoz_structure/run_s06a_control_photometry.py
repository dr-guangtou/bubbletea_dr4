"""Extract Gaia DR4 XP calibrated spectra and deblended SPHEREx SEDs for Stage 6A controls.

Reuses Stage 5D cached SPHEREx/XP products under ``~/data/gaia/storage/s05_spherex/`` and
extracts missing controls from ``s06a_master_sample_v1.parquet``.

Two modes (matching the two specialized venvs):
  1. ``--mode xp`` (run via ``uv run --with gaiaxpy python ...``):
     Downloads missing Gaia DR4 ``MEAN_SPECTRUM_XP`` VOTables and calibrates all objects
     to 360-1000 nm (10 nm sampling) in uJy -> ``s06a_gaia_xp_calibrated_v1.parquet``.
  2. ``--mode spherex`` (run via ``spherex_psb/.venv/bin/python ...``):
     Builds clean Euclid DR1 + Gaia DR4 bright-star neighbor catalogs and runs
     ``spherex_psb`` joint weighted linear least-squares ePSF forced photometry
     (reusing the warm local R7 calibration cache), checkpointing each target cleanly.
"""

from __future__ import annotations

import argparse
import io
import logging
import os
import sys
import time
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s06a_ctrl_phot")

STORAGE_DIR = Path(
    os.environ.get("BUBBLETEA_DR4_DATA", str(Path.home() / "data" / "gaia" / "storage"))
).expanduser()
S05_DIR = STORAGE_DIR / "s05_spherex"
S06_DIR = STORAGE_DIR / "s06_photoz"
XP_CACHE_DIR = S05_DIR / "xp_cache"
RESULTS_DIR = S05_DIR / "results"
BUNDLES_DIR = S05_DIR / "bundles"

GAIA_DATALINK_URL = "https://gea.esac.esa.int/data-server/data"
GAIA_TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
EUCLID_TAP_SYNC = "https://eas.esac.esa.int/tap-server/tap/sync"


def run_xp_mode() -> None:
    """Download missing Gaia DR4 MEAN_SPECTRUM_XP VOTables and calibrate via gaiaxpy."""
    from gaiaxpy import calibrate

    XP_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    master = pd.read_parquet(S06_DIR / "s06a_master_sample_v1.parquet")
    master["source_id"] = master["source_id"].astype(str)

    xml_paths: list[tuple[str, Path]] = []
    # Pre-check which missing source_ids actually have XP in gaiadr4.gaia_source
    missing_sids = [
        str(r.source_id)
        for r in master.itertuples()
        if not (XP_CACHE_DIR / f"xp_{r.source_id}.xml").exists()
        or (XP_CACHE_DIR / f"xp_{r.source_id}.xml").stat().st_size < 500
    ]
    has_xp_set = set(missing_sids)
    if missing_sids:
        id_str = ", ".join(missing_sids)
        try:
            r_chk = requests.post(
                GAIA_TAP_SYNC,
                data={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "QUERY": (
                        "SELECT source_id, has_xp FROM gaiadr4.gaia_source "
                        f"WHERE source_id IN ({id_str})"
                    ),
                },
                headers={"Connection": "close"},
                timeout=30,
            )
            if r_chk.status_code == 200 and r_chk.text.strip():
                df_chk = pd.read_csv(io.StringIO(r_chk.text))
                has_xp_set = set(
                    df_chk[df_chk["has_xp"].astype(str).str.lower() == "true"]["source_id"].astype(
                        str
                    )
                )
                logger.info(
                    "Gaia DR4 TAP has_xp=True: %d / %d missing objects.",
                    len(has_xp_set),
                    len(missing_sids),
                )
        except Exception as exc:  # noqa: BLE001
            logger.warning("has_xp pre-check warning: %s", str(exc)[:80])

    for r in master.itertuples():
        sid = str(r.source_id)
        out_xml = XP_CACHE_DIR / f"xp_{sid}.xml"
        if (not out_xml.exists() or out_xml.stat().st_size < 500) and sid in has_xp_set:
            params = {
                "RETRIEVAL_TYPE": "MEAN_SPECTRUM_XP",
                "ID": sid,
                "FORMAT": "VOTABLE_PLAIN",
            }
            for attempt in range(2):
                try:
                    resp = requests.get(
                        GAIA_DATALINK_URL,
                        params=params,
                        headers={"Connection": "close"},
                        timeout=18,
                    )
                    if resp.status_code == 200 and b"<VOTABLE" in resp.content[:500]:
                        out_xml.write_bytes(resp.content)
                        logger.info("  [XP %s] Downloaded (%d bytes)", sid, len(resp.content))
                        break
                    logger.warning(
                        "  [XP %s] HTTP %d len=%d (attempt %d)",
                        sid,
                        resp.status_code,
                        len(resp.content),
                        attempt + 1,
                    )
                except Exception as exc:  # noqa: BLE001
                    logger.warning("  [XP %s] Error: %s", sid, str(exc)[:80])
                time.sleep(1.5)
        if out_xml.exists() and out_xml.stat().st_size >= 500:
            xml_paths.append((sid, out_xml))

    logger.info("Calibrating %d / %d Gaia DR4 XP spectra...", len(xml_paths), len(master))
    sampling = np.arange(360.0, 1001.0, 10.0)
    rows = []
    for sid, p_xml in xml_paths:
        try:
            cal_df, wl_nm = calibrate(str(p_xml), sampling=sampling, save_file=False)
            if cal_df.empty:
                continue
            # gaiaxpy flux is in W m^-2 nm^-1:
            # 1 W m^-2 nm^-1 = 1e-7 W cm^-2? Wait: exact SI -> uJy conversion:
            # F_nu [W m^-2 Hz^-1] = F_lambda [W m^-2 nm^-1] * lambda_nm * (lambda_m / c)
            # = F_lambda * (lambda_nm^2 * 1e-9) / 2.99792458e8
            # 1 Jy = 1e-26 W m^-2 Hz^-1 => 1 uJy = 1e-32 W m^-2 Hz^-1
            # => F_nu [uJy] = F_lambda [W m^-2 nm^-1] * (lambda_nm^2) * 1e23 / 2.99792458e8
            #               = F_lambda * (lambda_nm^2) * 3.33564095e14
            fl = np.asarray(cal_df["flux"].iloc[0], dtype=float)
            fe = np.asarray(cal_df["flux_error"].iloc[0], dtype=float)
            wl = np.asarray(wl_nm, dtype=float)
            conv = (wl**2) * 3.33564095e14
            f_ujy = fl * conv
            e_ujy = fe * conv
            for w_i, f_i, e_i in zip(wl, f_ujy, e_ujy, strict=True):
                rows.append(
                    {
                        "source_id": sid,
                        "wl_nm": float(w_i),
                        "wl_um": float(w_i) / 1000.0,
                        "flux_ujy": float(f_i),
                        "flux_err_ujy": float(e_i),
                    }
                )
        except Exception as exc:  # noqa: BLE001
            logger.warning("  [XP %s] Calibration failed: %s", sid, str(exc)[:100])

    out_df = pd.DataFrame(rows)
    out_pq = S06_DIR / "s06a_gaia_xp_calibrated_v1.parquet"
    out_df.to_parquet(out_pq, index=False)
    logger.info(
        "Saved %s (%d sources, %d rows).",
        out_pq,
        out_df["source_id"].nunique() if not out_df.empty else 0,
        len(out_df),
    )


def query_clean_neighbors(
    sid: str, ra: float, dec: float, radius_arcsec: float = 95.0, ie_max: float = 21.5
) -> pd.DataFrame:
    """Query Euclid DR1 MER + Gaia DR4 bright stars (G <= 18.5) within radius_arcsec."""
    cache_p = RESULTS_DIR / f"clean_neighbors_{sid}.parquet"
    if cache_p.exists():
        return pd.read_parquet(cache_p)

    r_deg = radius_arcsec / 3600.0
    c0 = SkyCoord(ra * u.deg, dec * u.deg)

    # 1. Euclid DR1 wide survey neighbors
    adql_euc = f"""
    SELECT object_id, right_ascension AS ra, declination AS dec,
           flux_detection_total, ellipticity, position_angle, semimajor_axis,
           point_like_prob
    FROM dr1.mer_catalogue_wide_survey
    WHERE 1 = CONTAINS(
        POINT(right_ascension, declination),
        CIRCLE({ra:.6f}, {dec:.6f}, {r_deg:.6f})
    )
      AND vis_det = 1
      AND flux_detection_total > {10.0 ** ((23.9 - ie_max) / 2.5):.4f}
    """
    df_e = pd.DataFrame()
    for attempt in range(3):
        try:
            resp = requests.post(
                EUCLID_TAP_SYNC,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql_euc},
                headers={"Connection": "close"},
                timeout=60,
            )
            if resp.status_code == 200 and resp.text.strip():
                df_e = pd.read_csv(io.StringIO(resp.text))
                break
        except Exception:  # noqa: BLE001
            pass
        time.sleep(2.0 * (attempt + 1))

    rows_all = []
    if not df_e.empty:
        c1 = SkyCoord(
            df_e["ra"].astype(float).values * u.deg, df_e["dec"].astype(float).values * u.deg
        )
        df_e["sep_arcsec"] = c0.separation(c1).arcsec
        fl = pd.to_numeric(df_e["flux_detection_total"], errors="coerce")
        df_e["ie_mag"] = np.where(fl > 0, 23.9 - 2.5 * np.log10(np.maximum(fl, 1e-9)), np.nan)
        df_e = df_e[(df_e["sep_arcsec"] > 1.2) & (df_e["sep_arcsec"] <= radius_arcsec)]
        rows_all.append(
            df_e[
                [
                    "ra",
                    "dec",
                    "sep_arcsec",
                    "ie_mag",
                    "ellipticity",
                    "position_angle",
                    "semimajor_axis",
                    "point_like_prob",
                ]
            ].copy()
        )

    # 2. Gaia DR4 bright stars (G <= 18.5, catches saturated stars missing from Euclid MER)
    adql_g = f"""
    SELECT ra, dec, phot_g_mean_mag AS ie_mag
    FROM gaiadr4.gaia_source
    WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_deg:.6f}))
      AND phot_g_mean_mag <= 18.5
    """
    df_g = pd.DataFrame()
    for attempt in range(3):
        try:
            resp = requests.post(
                GAIA_TAP_SYNC,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql_g},
                headers={"Connection": "close"},
                timeout=45,
            )
            if resp.status_code == 200 and resp.text.strip():
                df_g = pd.read_csv(io.StringIO(resp.text))
                break
        except Exception:  # noqa: BLE001
            pass
        time.sleep(2.0 * (attempt + 1))

    if not df_g.empty:
        c2 = SkyCoord(
            df_g["ra"].astype(float).values * u.deg, df_g["dec"].astype(float).values * u.deg
        )
        df_g["sep_arcsec"] = c0.separation(c2).arcsec
        df_g = df_g[(df_g["sep_arcsec"] > 1.2) & (df_g["sep_arcsec"] <= radius_arcsec)].copy()
        df_g["ellipticity"] = 0.0
        df_g["position_angle"] = 0.0
        df_g["semimajor_axis"] = 0.0
        df_g["point_like_prob"] = 1.0
        rows_all.append(df_g)

    if rows_all:
        nbrs = pd.concat(rows_all, ignore_index=True).sort_values("ie_mag").reset_index(drop=True)
        # Deduplicate sources within 1.5" (keeping brighter entry)
        keep_mask = np.ones(len(nbrs), dtype=bool)
        coords = SkyCoord(nbrs["ra"].values * u.deg, nbrs["dec"].values * u.deg)
        for i in range(len(nbrs)):
            if not keep_mask[i]:
                continue
            seps = coords[i].separation(coords[i + 1 :]).arcsec
            dup_rel = np.where(seps < 1.5)[0]
            for d in dup_rel:
                keep_mask[i + 1 + int(d)] = False
        nbrs = nbrs[keep_mask].head(45).reset_index(drop=True)
    else:
        nbrs = pd.DataFrame(
            columns=[
                "ra",
                "dec",
                "sep_arcsec",
                "ie_mag",
                "ellipticity",
                "position_angle",
                "semimajor_axis",
                "point_like_prob",
            ]
        )
    cache_p.parent.mkdir(parents=True, exist_ok=True)
    nbrs.to_parquet(cache_p, index=False)
    return nbrs


def run_spherex_mode(max_new: int = 100) -> None:
    """Run deblended SPHEREx photometry for any missing targets in s06a_master_sample_v1."""
    # Import Stage 5D's tested SPHEREx runner directly so fitting code is 100% identical!
    repo_root = Path(__file__).resolve().parents[2]
    sys.path.insert(0, str(repo_root / "scripts" / "s05_verification"))
    from run_s05d_spherex_photometry import process_one_target

    master = pd.read_parquet(S06_DIR / "s06a_master_sample_v1.parquet")
    master["source_id"] = master["source_id"].astype(str)

    todo = []
    for r in master.itertuples():
        sid = str(r.source_id)
        if not (RESULTS_DIR / f"meta_{sid}.json").exists():
            todo.append(r)

    logger.info(
        "SPHEREx status: %d / %d already cached; %d new controls to process.",
        len(master) - len(todo),
        len(master),
        len(todo),
    )

    # First build all missing clean neighbor catalogs (fast ~1.5s each)
    for r in todo[:max_new]:
        sid = str(r.source_id)
        nbrs = query_clean_neighbors(sid, float(r.ra), float(r.dec))
        logger.info("  [%s] %s clean neighbors ready: %d", sid, r.group, len(nbrs))

    # Then retrieve SPHEREx cutouts + joint ePSF forced photometry per target
    t_all = time.time()
    for idx, r in enumerate(todo[:max_new], start=1):
        sid = str(r.source_id)
        logger.info(
            "=== [%d/%d] Processing %s (%s, z=%.4f, G=%.2f) ===",
            idx,
            min(len(todo), max_new),
            sid,
            r.group,
            float(r.spec_z_true) if pd.notna(r.spec_z_true) else -1.0,
            float(r.g_mag_v35),
        )
        process_one_target(
            r,
            is_deep_priority=False,
            refit_from_cache=False,
        )
    logger.info("Finished SPHEREx batch in %.1f min.", (time.time() - t_all) / 60.0)


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 6A control XP + SPHEREx extraction.")
    parser.add_argument("--mode", choices=["xp", "spherex"], required=True)
    parser.add_argument("--max-new", type=int, default=100)
    args = parser.parse_args()
    if args.mode == "xp":
        run_xp_mode()
    else:
        run_spherex_mode(max_new=args.max_new)


if __name__ == "__main__":
    main()
