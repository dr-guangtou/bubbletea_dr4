"""Stage 4A (Part 1): Gaia DR4 + Legacy DR10.1 Option D sweep over the 323 deg^2 Euclid-South pilot.

Executes a 100% lossless, primary-key HEALPix order-3 scan on ESA Gaia DR4 TAP across all
order-3 tiles overlapping ``RA [45, 75], Dec [-45, -18]`` inside the Stage 3
``is_lonely_primary`` AND populated Euclid DR1 MER-wide footprint (~322.7 deg^2, including
the 26.5 deg^2 4-way DESI DR1 overlap strip).

Architecture (mathematically identical to running frozen ``selector_v1`` on every star):
1. Primary-key ``source_id BETWEEN`` scan per order-3 tile (single-table ``gaia_source``,
   lossless L0 + L1 + conservative motion pre-filter, ~17 s/tile, checkpointed per tile).
2. Exact O(1) bit-shift mask lookup (``ipix8 = source_id >> 43``) against Stage 3
   ``is_lonely_primary`` AND Euclid DR1 MER-wide order-9 MOC.
3. Exact calibrated DR4 flux-excess + L0 + L1 + L2 filter on single-table DR4 columns.
4. Chunked LSDB HATS cross-match against Legacy Survey DR10.1 (+ forced unWISE) -> apply
   Layer L3 (morphology, maskbits, optical SSP, conditioned unWISE).
5. Full 82-column ESA Gaia DR4 multi-table fetch (SEAPipe, NSS, ``spurious_signal``,
   extragalactic tables) for all L3 passers -> evaluate exact frozen ``selector_v1``
   (``Option D``) + pull 1,500 clean pilot calibration stars for Stage 4A Euclid calibration.
"""

from __future__ import annotations

import json
import logging
import math
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
import yaml
from astropy.coordinates import SkyCoord
from mocpy import MOC

from bubbletea_dr4.access import (
    ESAGaiaClient,
    check_storage_budget,
    crossmatch_points_to_lsdb,
)
from bubbletea_dr4.config import CONFIG_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.features import (
    apply_stellar_flux_excess_locus,
    compute_dr4_derived_features,
    compute_legacy_wise_features,
)
from bubbletea_dr4.provenance import record_outputs
from bubbletea_dr4.selector import evaluate_selector_layers, load_selector_config

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

PILOT_STORAGE_DIR = STORAGE_DIR / "s04_pilot"
TILE_CKPT_DIR = PILOT_STORAGE_DIR / "dr4_tiles_ord3"

LEGACY_COLS = [
    "RA",
    "DEC",
    "TYPE",
    "SHAPE_R",
    "SERSIC",
    "FRACFLUX_R",
    "MASKBITS",
    "FLUX_G",
    "FLUX_R",
    "FLUX_I",
    "FLUX_Z",
    "FLUX_W1",
    "FLUX_W2",
    "FLUX_IVAR_G",
    "FLUX_IVAR_R",
    "FLUX_IVAR_I",
    "FLUX_IVAR_Z",
    "FLUX_IVAR_W1",
    "FLUX_IVAR_W2",
    "MW_TRANSMISSION_G",
    "MW_TRANSMISSION_R",
    "MW_TRANSMISSION_I",
    "MW_TRANSMISSION_Z",
    "MW_TRANSMISSION_W1",
    "MW_TRANSMISSION_W2",
]


def load_pilot_order8_mask(cfg: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, list[int], float]:
    """Return order-8 boolean masks (pilot_primary, pilot_strict), order-3 tile IDs, and area."""
    mask_df = pd.read_parquet(STORAGE_DIR / "isolation" / "s03_lonely_sky_mask_order8_v1.parquet")
    n_pix = len(mask_df)
    pix_area = (4.0 * math.pi * (180.0 / math.pi) ** 2) / n_pix

    pbox = cfg["pilot_box"]
    in_box = (
        mask_df["ra_deg"].between(float(pbox["ra_min_deg"]), float(pbox["ra_max_deg"]))
        & mask_df["dec_deg"].between(float(pbox["dec_min_deg"]), float(pbox["dec_max_deg"]))
    ).to_numpy(dtype=bool)

    moc_mer = MOC.from_fits(Path(pbox["euclid_moc_path"]).expanduser())
    in_euclid = np.asarray(
        moc_mer.contains_lonlat(
            mask_df["ra_deg"].to_numpy(dtype=np.float64) * u.deg,
            mask_df["dec_deg"].to_numpy(dtype=np.float64) * u.deg,
        ),
        dtype=bool,
    )

    lonely_p = mask_df["is_lonely_primary"].to_numpy(dtype=bool)
    lonely_s = mask_df["is_lonely_strict"].to_numpy(dtype=bool)

    pilot_p = in_box & lonely_p & in_euclid
    pilot_s = in_box & lonely_s & in_euclid
    area_deg2 = float(pilot_p.sum()) * pix_area

    # Order-3 parent tiles covering all pilot order-8 pixels (shift right by 2*(8-3)=10 bits)
    ipix8 = mask_df["ipix"].to_numpy(dtype=np.int64)[pilot_p]
    ord3_tiles = sorted(set((ipix8 >> 10).tolist()))
    logger.info(
        "Pilot footprint: %.2f deg^2 (%d order-8 pixels, %d strict) across %d order-3 tiles: %s",
        area_deg2,
        int(pilot_p.sum()),
        int(pilot_s.sum()),
        len(ord3_tiles),
        ord3_tiles,
    )
    return pilot_p, pilot_s, ord3_tiles, area_deg2


def fetch_order3_tile_precandidates(
    esa: ESAGaiaClient,
    ipix3: int,
    g_max: float = 21.55,
) -> pd.DataFrame:
    """Fetch lossless single-table DR4 L0+L1+motion pre-candidates for one order-3 HEALPix tile."""
    TILE_CKPT_DIR.mkdir(parents=True, exist_ok=True)
    ckpt = TILE_CKPT_DIR / f"dr4_ord3_{ipix3:04d}_g{g_max:.2f}.parquet"
    if ckpt.exists():
        df = pd.read_parquet(ckpt)
        df["source_id"] = df["source_id"].astype(str)
        logger.info("  [tile %04d] Reused cached %d rows", ipix3, len(df))
        return df

    sid_lo = int(ipix3) << 53
    sid_hi = ((int(ipix3) + 1) << 53) - 1
    adql = f"""
    SELECT
        source_id, ra, dec, l, b,
        phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
        phot_g_mean_flux, phot_bp_mean_flux, phot_rp_mean_flux,
        astrometric_gof_al, astrometric_excess_noise, ruwe,
        parallax, parallax_error, tentative_parallax_bias,
        pmra, pmra_error, pmdec, pmdec_error, pmra_pmdec_corr,
        astrometric_params, astrometry_origin, unreliable_g_photometry
    FROM gaiadr4.gaia_source
    WHERE source_id BETWEEN {sid_lo} AND {sid_hi}
      AND phot_g_mean_mag BETWEEN 13.90 AND {g_max:.2f}
      AND (phot_bp_mean_mag - phot_rp_mean_mag) BETWEEN 0.30 AND 2.10
      AND (astrometric_gof_al >= 2.8 OR astrometric_excess_noise >= 1.9)
      AND phot_g_mean_flux > 0
      AND ((phot_bp_mean_flux + phot_rp_mean_flux) / phot_g_mean_flux) >= 1.50
      AND (
          astrometric_params = 3
          OR (
              parallax_error > 0 AND ABS(parallax) / parallax_error <= 7.0
              AND pmra_error > 0 AND ABS(pmra) / pmra_error <= 8.0
              AND pmdec_error > 0 AND ABS(pmdec) / pmdec_error <= 8.0
          )
      )
    """
    df = esa.query_async(adql)
    df["source_id"] = df["source_id"].astype(str)
    df.to_parquet(ckpt, index=False)
    logger.info("  [tile %04d] Fetched and cached %d pre-candidates", ipix3, len(df))
    return df


def fetch_pilot_calibration_stars(
    esa: ESAGaiaClient,
    ord3_tiles: list[int],
    pilot_mask8: np.ndarray,
    n_target: int = 1500,
) -> pd.DataFrame:
    """Fetch clean single stars inside the pilot footprint to calibrate Euclid VIS locus & frame."""
    out_pq = PILOT_STORAGE_DIR / "s04a_pilot_calibration_stars_v1.parquet"
    if out_pq.exists():
        df = pd.read_parquet(out_pq)
        df["source_id"] = df["source_id"].astype(str)
        logger.info("Reused cached %d pilot calibration stars", len(df))
        return df

    per_tile = max(150, int(math.ceil(n_target * 1.8 / max(1, len(ord3_tiles)))))
    parts: list[pd.DataFrame] = []
    for ipix3 in ord3_tiles:
        sid_lo = int(ipix3) << 53
        sid_hi = ((int(ipix3) + 1) << 53) - 1
        adql = f"""
        SELECT TOP {per_tile}
            source_id, ra, dec, phot_g_mean_mag, bp_rp,
            parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error,
            astrometric_gof_al, ruwe, ipd_frac_multi_peak, blended
        FROM gaiadr4.gaia_source
        WHERE source_id BETWEEN {sid_lo} AND {sid_hi}
          AND phot_g_mean_mag BETWEEN 17.0 AND 20.8
          AND astrometric_params = 95
          AND astrometric_gof_al BETWEEN -2.0 AND 1.5
          AND ruwe < 1.15
          AND ipd_frac_multi_peak = 0
          AND blended = 0
        """
        sub = esa.query_sync(adql)
        if not sub.empty:
            sids = sub["source_id"].astype(np.int64).to_numpy()
            ipix8 = sids >> 43
            keep = pilot_mask8[ipix8]
            parts.append(sub[keep].copy())

    stars = pd.concat(parts, ignore_index=True).drop_duplicates(subset=["source_id"])
    stars["source_id"] = stars["source_id"].astype(str)
    if len(stars) > n_target:
        stars = stars.sample(n=n_target, random_state=42).reset_index(drop=True)
    PILOT_STORAGE_DIR.mkdir(parents=True, exist_ok=True)
    stars.to_parquet(out_pq, index=False)
    logger.info("Saved %d clean pilot calibration stars to %s", len(stars), out_pq)
    return stars


def main() -> None:
    cfg_path = CONFIG_DIR / "runs" / "s04_lonely_search" / "s04a_euclid_pilot_v1.yaml"
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    check_storage_budget(max_gb=float(cfg["storage_cap_gb"]))

    sel_cfg = load_selector_config(CONFIG_DIR.parent / cfg["selection"]["selector_config"])
    locus = json.loads(
        (RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json").read_text(
            encoding="utf-8"
        )
    )

    pilot_mask8, pilot_strict8, ord3_tiles, area_deg2 = load_pilot_order8_mask(cfg)
    esa = ESAGaiaClient(timeout_sec=180)

    # 1. Fetch lossless Gaia DR4 pre-candidates across all covering order-3 tiles
    tile_dfs: list[pd.DataFrame] = []
    for ipix3 in ord3_tiles:
        tile_dfs.append(
            fetch_order3_tile_precandidates(
                esa, ipix3, g_max=float(cfg["selection"]["g_mag_max"]) + 0.05
            )
        )
    raw_all = pd.concat(tile_dfs, ignore_index=True).drop_duplicates(subset=["source_id"])
    logger.info("Total order-3 tiles pre-candidates before pilot mask: %d", len(raw_all))

    # 2. Exact O(1) HEALPix order-8 mask filter (is_lonely_primary & Euclid MER-wide & pilot box)
    sids_int = raw_all["source_id"].astype(np.int64).to_numpy()
    ipix8 = sids_int >> 43
    in_pilot = pilot_mask8[ipix8]
    raw_pilot = raw_all[in_pilot].copy().reset_index(drop=True)
    raw_pilot["ipix8"] = ipix8[in_pilot]
    raw_pilot["is_lonely_strict"] = pilot_strict8[ipix8[in_pilot]]
    logger.info(
        "Pre-candidates strictly inside %.2f deg^2 Euclid-lonely pilot: %d (%.1f deg^-2)",
        area_deg2,
        len(raw_pilot),
        len(raw_pilot) / area_deg2,
    )

    # 3. Apply exact single-table DR4 L0 + L1 + L2(zero-motion) before Legacy cross-match
    raw_pilot = compute_dr4_derived_features(raw_pilot)
    raw_pilot = apply_stellar_flux_excess_locus(raw_pilot, locus)
    fl_pre = evaluate_selector_layers(raw_pilot, sel_cfg)
    opt_a_pre = raw_pilot[fl_pre["pass_option_a"]].copy().reset_index(drop=True)
    logger.info(
        "Passing DR4 L0+L1+L2(motion) before Legacy DR10.1: %d (%.1f deg^-2)",
        len(opt_a_pre),
        len(opt_a_pre) / area_deg2,
    )

    # 4. Cross-match Option-A pre-candidates against Legacy Survey DR10.1 in 3-deg RA chunks
    ls_ckpt = PILOT_STORAGE_DIR / "s04a_pilot_legacy_matched_v1.parquet"
    if ls_ckpt.exists():
        logger.info("Reusing cached Legacy DR10.1 matched pilot table from %s", ls_ckpt)
        ls_merged = pd.read_parquet(ls_ckpt)
        ls_merged["source_id"] = ls_merged["source_id"].astype(str)
    else:
        ls_parts: list[pd.DataFrame] = []
        ra_edges = np.arange(45.0, 75.01, 3.0)
        for lo, hi in zip(ra_edges[:-1], ra_edges[1:], strict=True):
            sub_pts = opt_a_pre[(opt_a_pre["ra"] >= lo) & (opt_a_pre["ra"] < hi)][
                ["source_id", "ra", "dec"]
            ]
            if sub_pts.empty:
                continue
            logger.info(
                "Cross-matching %d pilot pre-candidates in RA [%.0f, %.0f) to Legacy DR10.1...",
                len(sub_pts),
                lo,
                hi,
            )
            part = crossmatch_points_to_lsdb(
                sub_pts,
                catalog_key="legacysurvey_dr10_1",
                columns=LEGACY_COLS,
                ra_col="ra",
                dec_col="dec",
                radius_arcsec=float(sel_cfg["l3_legacy_wise"]["legacy_sep_max_arcsec"]),
                suffixes=("", "_ls"),
            )
            if not part.empty:
                ls_parts.append(part)
        ls_raw = pd.concat(ls_parts, ignore_index=True) if ls_parts else pd.DataFrame()
        if not ls_raw.empty:
            ra_ls = "RA_ls" if "RA_ls" in ls_raw.columns else "RA"
            dec_ls = "DEC_ls" if "DEC_ls" in ls_raw.columns else "DEC"
            c_g = SkyCoord(ls_raw["ra"].to_numpy() * u.deg, ls_raw["dec"].to_numpy() * u.deg)
            c_l = SkyCoord(ls_raw[ra_ls].to_numpy() * u.deg, ls_raw[dec_ls].to_numpy() * u.deg)
            ls_raw["ls_sep_arcsec"] = c_g.separation(c_l).arcsec
            ls_best = ls_raw.sort_values("ls_sep_arcsec").drop_duplicates("source_id")
            ls_keep = [c for c in ls_best.columns if c not in {"ra", "dec", "_dist_arcsec"}]
            ls_merged = opt_a_pre.merge(ls_best[ls_keep], on="source_id", how="left")
            ls_merged = compute_legacy_wise_features(ls_merged, suffix="_ls")
        else:
            ls_merged = opt_a_pre.copy()
            ls_merged["ls_sep_arcsec"] = np.nan
        PILOT_STORAGE_DIR.mkdir(parents=True, exist_ok=True)
        ls_merged.to_parquet(ls_ckpt, index=False)

    # Filter to Layer L3 passers before fetching full 82-col DR4 (SEAPipe + NSS + spurious_signal)
    fl_ls = evaluate_selector_layers(ls_merged, sel_cfg)
    l3_pass = ls_merged[fl_ls["pass_l3"]].copy().reset_index(drop=True)
    logger.info(
        "Passing Option A(motion) + Legacy/unWISE L3: %d (%.2f deg^-2)",
        len(l3_pass),
        len(l3_pass) / area_deg2,
    )

    # 5. Fetch full 82-col ESA DR4 features for all L3 passers (exact NSS + SEAPipe + spurious)
    full_dr4_ckpt = PILOT_STORAGE_DIR / "s04a_pilot_l3_full_dr4_v1.parquet"
    if full_dr4_ckpt.exists():
        logger.info("Reusing cached full 82-col DR4 features for pilot L3 passers")
        full_dr4 = pd.read_parquet(full_dr4_ckpt)
        full_dr4["source_id"] = full_dr4["source_id"].astype(str)
    else:
        full_dr4 = esa.fetch_dr4_by_source_ids(l3_pass["source_id"].tolist(), chunk_size=400)
        full_dr4 = compute_dr4_derived_features(full_dr4)
        full_dr4 = apply_stellar_flux_excess_locus(full_dr4, locus)
        full_dr4.to_parquet(full_dr4_ckpt, index=False)

    # Merge full DR4 + Legacy columns (keep Legacy columns and pilot flags from l3_pass)
    ls_only_cols = [
        c
        for c in l3_pass.columns
        if c == "source_id"
        or c.startswith("ls_")
        or c in {"ipix8", "is_lonely_strict"}
        or c.endswith("_ls")
    ]
    pilot_full = full_dr4.merge(l3_pass[ls_only_cols], on="source_id", how="inner")
    fl_final = evaluate_selector_layers(pilot_full, sel_cfg)
    for col in fl_final.columns:
        pilot_full[col] = fl_final[col].to_numpy()

    opt_d_pilot = pilot_full[pilot_full["pass_option_d"]].copy().reset_index(drop=True)
    opt_d_out = PILOT_STORAGE_DIR / "s04a_pilot_option_d_v1.parquet"
    opt_d_pilot.to_parquet(opt_d_out, index=False)

    # 6. Fetch 1,500 clean pilot calibration stars for Euclid VIS locus & astrometric frame offset
    cal_stars = fetch_pilot_calibration_stars(
        esa, ord3_tiles, pilot_mask8, n_target=int(cfg["selection"]["calibration_stars_target"])
    )

    # Summary record
    rec_dir = RECORDS_DIR / "s04_lonely_search"
    rec_dir.mkdir(parents=True, exist_ok=True)
    sum_rows = [
        {"metric": "pilot_area_primary_deg2", "value": area_deg2},
        {"metric": "n_ord3_tiles", "value": len(ord3_tiles)},
        {"metric": "n_dr4_precandidates_in_pilot", "value": len(raw_pilot)},
        {"metric": "n_pass_dr4_opt_a_pre", "value": len(opt_a_pre)},
        {"metric": "n_pass_opt_a_plus_l3", "value": len(l3_pass)},
        {"metric": "n_pass_exact_option_d_all_g21_5", "value": len(opt_d_pilot)},
        {"metric": "option_d_density_g21_5_deg2", "value": len(opt_d_pilot) / area_deg2},
        {"metric": "n_pass_option_d_g20_0", "value": int((opt_d_pilot["g_mag_v35"] <= 20.0).sum())},
        {
            "metric": "option_d_density_g20_0_deg2",
            "value": float((opt_d_pilot["g_mag_v35"] <= 20.0).sum()) / area_deg2,
        },
        {"metric": "n_pass_option_d_g20_5", "value": int((opt_d_pilot["g_mag_v35"] <= 20.5).sum())},
        {
            "metric": "n_pass_option_d_strict_1p5rvir",
            "value": int(opt_d_pilot["is_lonely_strict"].sum()),
        },
        {"metric": "n_pilot_calibration_stars", "value": len(cal_stars)},
    ]
    sum_csv = rec_dir / "s04a_pilot_gaia_legacy_summary.csv"
    pd.DataFrame(sum_rows).to_csv(sum_csv, index=False)

    record_outputs(
        outputs=[opt_d_out, sum_csv],
        inputs=[
            cfg_path,
            CONFIG_DIR / "runs" / "s02_selector" / "selector_v1.yaml",
            STORAGE_DIR / "isolation" / "s03_lonely_sky_mask_order8_v1.parquet",
        ],
    )
    check_storage_budget(max_gb=float(cfg["storage_cap_gb"]))
    logger.info(
        "\n=== Stage 4A (Part 1) Pilot Summary ===\n%s",
        pd.DataFrame(sum_rows).to_string(index=False),
    )


if __name__ == "__main__":
    main()
