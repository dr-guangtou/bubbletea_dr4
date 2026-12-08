"""Stage 4B: Full-Footprint Bright Lonely-UCD Search (14,850.2 deg^2, 14.0 <= G_v3.5 <= 20.0).

Executes a 100% lossless, resumable, primary-key HEALPix order-2 sweep across all 119
order-2 tiles covering the Stage 3 ``is_lonely_primary`` footprint (14,850.2 deg^2):
1. Concurrent (3-worker) primary-key ``source_id BETWEEN`` scan on ESA Gaia DR4 TAP at
   13.90 <= G <= 20.05 (checkpointed per order-2 tile).
2. Exact O(1) bit-shift filter (``ipix8 = source_id >> 43``) against ``is_lonely_primary``
   and ``is_lonely_strict``, plus exact ``in_euclid_dr1`` tagging via the Euclid DR1 MER MOC.
3. Calibrated Gaia DR4 L0 + L1 + L2 filter on single-table columns.
4. Checkpointed 15-deg RA-strip LSDB HATS cross-match to Legacy Survey DR10.1 (+ unWISE)
   and Layer L3 evaluation.
5. Full 82-column multi-table ESA Gaia DR4 fetch for all L3 passers -> exact Option D
   (frozen ``selector_v1`` or ``--selector-config`` override).
6. Automatic Euclid DR1 MER-wide + morphology + Option E enrichment for the ``in_euclid_dr1``
   bright subset (~500 sources inside the 1,182 deg^2 Euclid overlap).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import logging
import math
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
import yaml
from mocpy import MOC

from bubbletea_dr4.access import (
    ESAGaiaClient,
    check_storage_budget,
    open_lsdb_with_retry,
)
from bubbletea_dr4.config import CONFIG_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.euclid import (
    compute_euclid_ucd_features,
    crossmatch_points_to_euclid_hats,
    evaluate_option_e,
    fetch_euclid_morphology_by_ids,
)
from bubbletea_dr4.features import (
    apply_stellar_flux_excess_locus,
    compute_dr4_derived_features,
    compute_legacy_wise_features,
)
from bubbletea_dr4.provenance import record_outputs
from bubbletea_dr4.selector import evaluate_selector_layers, load_selector_config

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

BRIGHT_STORAGE_DIR = STORAGE_DIR / "s04_bright"
TILE_CKPT_DIR = BRIGHT_STORAGE_DIR / "dr4_tiles_ord2"
LEGACY_TILE_DIR = BRIGHT_STORAGE_DIR / "legacy_tiles_ord3"

_WORKER_REMOTE_LS: Any = None


def _init_legacy_worker() -> None:
    """Open one independent LSDB legacysurvey_dr10_1 handle per OS worker process."""
    import dask

    dask.config.set(num_workers=3)
    global _WORKER_REMOTE_LS  # noqa: PLW0603
    _WORKER_REMOTE_LS = open_lsdb_with_retry("legacysurvey_dr10_1", columns=LEGACY_COLS)


def _match_ord3_tile_worker(args_tuple: tuple[int, pd.DataFrame, float]) -> tuple[int, int]:
    """Cross-match one HEALPix order-3 tile to Legacy DR10.1 inside an isolated OS process."""
    import time

    import lsdb

    t_id, sub, ls_rad = args_tuple
    ckpt = LEGACY_TILE_DIR / f"ls_ord3_{t_id:04d}.parquet"
    if ckpt.exists():
        return t_id, len(pd.read_parquet(ckpt, columns=["source_id"]))
    sub = sub.copy()
    sub["ra"] = sub["ra"].astype(np.float64)
    sub["dec"] = sub["dec"].astype(np.float64)
    for attempt in range(1, 8):
        try:
            local_cat = lsdb.from_dataframe(
                sub,
                ra_column="ra",
                dec_column="dec",
                margin_threshold=max(ls_rad, 5.0),
            )
            matched = local_cat.crossmatch(
                _WORKER_REMOTE_LS,
                radius_arcsec=ls_rad,
                n_neighbors=1,
                suffixes=("", "_ls"),
                suffix_method="all_columns",
            ).compute()
            xm = pd.DataFrame(matched).reset_index(drop=True)
            if not xm.empty:
                xm["source_id"] = xm["source_id"].astype(str)
                xm = xm.drop_duplicates(subset=["source_id"])
            else:
                xm = pd.DataFrame(columns=["source_id"])
            xm.to_parquet(ckpt, index=False)
            return t_id, len(xm)
        except Exception as exc:  # noqa: BLE001
            if attempt == 7:
                raise
            wait = min(3.0 * attempt, 20.0)
            logger.warning(
                "Legacy ord3 tile %04d attempt %d failed (%s); retry %.0fs",
                t_id,
                attempt,
                str(exc)[:100],
                wait,
            )
            time.sleep(wait)
    return t_id, 0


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


def _fetch_one_order2_tile(ipix2: int, pre_cfg: dict[str, Any]) -> tuple[int, int]:
    """Fetch and checkpoint one order-2 HEALPix tile on ESA Gaia DR4 TAP."""
    TILE_CKPT_DIR.mkdir(parents=True, exist_ok=True)
    g_max = float(pre_cfg["g_mag_max"])
    ckpt = TILE_CKPT_DIR / f"dr4_ord2_{ipix2:03d}_g{g_max:.2f}.parquet"
    if ckpt.exists():
        df = pd.read_parquet(ckpt, columns=["source_id"])
        return ipix2, len(df)

    sid_lo = int(ipix2) << 55
    sid_hi = ((int(ipix2) + 1) << 55) - 1
    g_min_f = float(pre_cfg["g_mag_min"])
    ex_min = float(pre_cfg["raw_bp_rp_excess_min"])
    plx_max = float(pre_cfg["parallax_sig_max"])
    pmra_max = float(pre_cfg["pmra_sig_max"])
    pmdec_max = float(pre_cfg["pmdec_sig_max"])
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
      AND phot_g_mean_mag BETWEEN {g_min_f:.2f} AND {g_max:.2f}
      AND (phot_bp_mean_mag - phot_rp_mean_mag) BETWEEN 0.30 AND 2.10
      AND (astrometric_gof_al >= 2.8 OR astrometric_excess_noise >= 1.9)
      AND phot_g_mean_flux > 0
      AND ((phot_bp_mean_flux + phot_rp_mean_flux) / phot_g_mean_flux) >= {ex_min:.2f}
      AND (
          astrometric_params = 3
          OR (
              parallax_error > 0 AND ABS(parallax) / parallax_error <= {plx_max:.1f}
              AND pmra_error > 0 AND ABS(pmra) / pmra_error <= {pmra_max:.1f}
              AND pmdec_error > 0 AND ABS(pmdec) / pmdec_error <= {pmdec_max:.1f}
          )
      )
    """
    esa = ESAGaiaClient(timeout_sec=240)
    df = esa.query_async(adql)
    df["source_id"] = df["source_id"].astype(str)
    df.to_parquet(ckpt, index=False)
    return ipix2, len(df)


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 4B full-footprint bright lonely-UCD search")
    parser.add_argument(
        "--selector-config",
        type=str,
        default=None,
        help="Optional override selector YAML path relative to repo root",
    )
    parser.add_argument(
        "--tiles-only",
        action="store_true",
        help="Only fetch and cache the 119 lossless order-2 Gaia DR4 tiles, then exit",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=None,
        help="Override concurrent ESA DR4 TAP worker count",
    )
    args = parser.parse_args()

    cfg_path = CONFIG_DIR / "runs" / "s04_lonely_search" / "s04b_full_bright_v1.yaml"
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    check_storage_budget(max_gb=float(cfg["archival_vetoes"]["storage_budget_gb"]))

    sel_rel = args.selector_config or cfg["selection"]["selector_config"]
    sel_path = CONFIG_DIR / sel_rel if not Path(sel_rel).is_absolute() else Path(sel_rel)
    if not sel_path.exists():
        sel_path = CONFIG_DIR.parent / sel_rel
    sel_cfg = load_selector_config(sel_path)
    logger.info("Using selector config: %s", sel_path)

    locus = json.loads(
        (RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json").read_text(
            encoding="utf-8"
        )
    )

    # 1. Load Stage 3 isolation mask (order 8) and covering order-2 tiles
    mask_df = pd.read_parquet(STORAGE_DIR / cfg["footprint"]["isolation_mask_parquet"])
    n_pix = len(mask_df)
    pix_area = (4.0 * math.pi * (180.0 / math.pi) ** 2) / n_pix
    primary_mask8 = mask_df["is_lonely_primary"].to_numpy(dtype=bool)
    strict_mask8 = mask_df["is_lonely_strict"].to_numpy(dtype=bool)
    area_primary = float(primary_mask8.sum()) * pix_area
    area_strict = float(strict_mask8.sum()) * pix_area

    ipix8_primary = mask_df["ipix"].to_numpy(dtype=np.int64)[primary_mask8]
    ord2_tiles = sorted(set((ipix8_primary >> 12).tolist()))
    logger.info(
        "Stage 4B footprint: %.2f deg^2 primary (%.2f deg^2 strict) across %d order-2 tiles",
        area_primary,
        area_strict,
        len(ord2_tiles),
    )

    # 2. Fetch all 119 order-2 tiles with concurrent ESA TAP workers (checkpointed)
    pre_cfg = cfg["gaia_dr4_prefilter"]
    n_workers = int(args.workers or cfg["footprint"]["max_concurrent_esa_queries"])
    g_max = float(pre_cfg["g_mag_max"])
    todo_tiles = [
        t
        for t in ord2_tiles
        if not (TILE_CKPT_DIR / f"dr4_ord2_{t:03d}_g{g_max:.2f}.parquet").exists()
    ]
    logger.info(
        "Order-2 tile cache: %d / %d already cached, %d to fetch (%d workers)",
        len(ord2_tiles) - len(todo_tiles),
        len(ord2_tiles),
        len(todo_tiles),
        n_workers,
    )
    if todo_tiles:
        done = 0
        with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as pool:
            futs = {pool.submit(_fetch_one_order2_tile, t, pre_cfg): t for t in todo_tiles}
            for fut in concurrent.futures.as_completed(futs):
                t_id, nrows = fut.result()
                done += 1
                if done % 10 == 0 or done == len(todo_tiles):
                    logger.info(
                        "  Completed %d / %d order-2 tiles (latest tile %03d: %d rows)",
                        done,
                        len(todo_tiles),
                        t_id,
                        nrows,
                    )
    if args.tiles_only:
        logger.info("All %d order-2 Gaia DR4 tiles cached (--tiles-only done).", len(ord2_tiles))
        return

    # 3. Combine tiles, apply exact order-8 primary lonely-sky mask, and run DR4 L0+L1+L2
    l012_ckpt = BRIGHT_STORAGE_DIR / "s04b_dr4_l012_passers_v1.parquet"
    if l012_ckpt.exists():
        l012_df = pd.read_parquet(l012_ckpt)
        l012_df["source_id"] = l012_df["source_id"].astype(str)
        logger.info("Reused cached %d bright L0+L1+L2 passers", len(l012_df))
    else:
        parts = []
        for t in ord2_tiles:
            df_t = pd.read_parquet(TILE_CKPT_DIR / f"dr4_ord2_{t:03d}_g{g_max:.2f}.parquet")
            if not df_t.empty:
                parts.append(df_t)
        raw_df = pd.concat(parts, ignore_index=True).drop_duplicates(subset=["source_id"])
        raw_df["source_id"] = raw_df["source_id"].astype(str)
        sids_int = raw_df["source_id"].astype(np.int64).to_numpy()
        ipix8 = sids_int >> 43
        in_primary = primary_mask8[ipix8]
        lonely_raw = raw_df[in_primary].copy().reset_index(drop=True)
        lonely_raw["is_lonely_strict"] = strict_mask8[ipix8[in_primary]]
        logger.info(
            "Combined %d DR4 pre-candidates -> %d inside is_lonely_primary (%.2f deg^2)",
            len(raw_df),
            len(lonely_raw),
            area_primary,
        )

        # Evaluate exact single-table DR4 L0 + L1 + L2
        feat_df = compute_dr4_derived_features(lonely_raw)
        feat_df = apply_stellar_flux_excess_locus(feat_df, locus)
        ev_flags = evaluate_selector_layers(feat_df, sel_cfg)
        g_min = float(cfg["selection"]["g_v35_min"])
        g_cut = float(cfg["selection"]["g_v35_max"])
        keep_l012 = (
            ev_flags["pass_l0"]
            & ev_flags["pass_l1"]
            & ev_flags["pass_l2"]
            & (feat_df["g_mag_v35"] >= g_min)
            & (feat_df["g_mag_v35"] <= g_cut)
        )
        l012_df = feat_df[keep_l012].copy().reset_index(drop=True)
        BRIGHT_STORAGE_DIR.mkdir(parents=True, exist_ok=True)
        l012_df.to_parquet(l012_ckpt, index=False)
        logger.info(
            "Bright (14 <= G_v3.5 <= 20) DR4 L0+L1+L2 passers: %d (%.2f deg^-2)",
            len(l012_df),
            len(l012_df) / area_primary,
        )

    # 4. Cross-match L0+L1+L2 passers to Legacy DR10.1 HATS by HEALPix order-3 tile (383 tiles)
    # Using 6 isolated OS processes (ProcessPoolExecutor) avoids Dask GIL/scheduler contention.
    LEGACY_TILE_DIR.mkdir(parents=True, exist_ok=True)
    l012_df["ipix3"] = l012_df["source_id"].astype(np.int64).to_numpy() >> 53
    ord3_list = sorted(l012_df["ipix3"].unique().tolist())
    todo_ord3 = [
        t for t in ord3_list if not (LEGACY_TILE_DIR / f"ls_ord3_{t:04d}.parquet").exists()
    ]
    logger.info(
        "Legacy DR10.1 order-3 cache: %d / %d cached, %d to cross-match (3 polite OS processes)",
        len(ord3_list) - len(todo_ord3),
        len(ord3_list),
        len(todo_ord3),
    )

    if todo_ord3:
        ls_rad = float(cfg["selection"]["legacy_match_radius_arcsec"])
        work_items = [
            (t, l012_df[l012_df["ipix3"] == t][["source_id", "ra", "dec"]].copy(), ls_rad)
            for t in todo_ord3
        ]
        with concurrent.futures.ProcessPoolExecutor(
            max_workers=3, initializer=_init_legacy_worker
        ) as pool:
            futs = [pool.submit(_match_ord3_tile_worker, item) for item in work_items]
            for done, fut in enumerate(concurrent.futures.as_completed(futs), start=1):
                t_id, n_m = fut.result()
                if done % 20 == 0 or done == len(todo_ord3):
                    logger.info(
                        "  Legacy DR10.1 matched %d / %d order-3 tiles (latest %04d: %d rows)",
                        done,
                        len(todo_ord3),
                        t_id,
                        n_m,
                    )

    ls_parts = []
    for t in ord3_list:
        part = pd.read_parquet(LEGACY_TILE_DIR / f"ls_ord3_{t:04d}.parquet")
        if not part.empty:
            part["source_id"] = part["source_id"].astype(str)
            ls_parts.append(part)

    ls_all = (
        pd.concat(ls_parts, ignore_index=True).drop_duplicates(subset=["source_id"])
        if ls_parts
        else pd.DataFrame(columns=["source_id"])
    )
    if "_dist_arcsec" in ls_all.columns and "ls_sep_arcsec" not in ls_all.columns:
        ls_all = ls_all.rename(columns={"_dist_arcsec": "ls_sep_arcsec"})
    ls_drop = [c for c in ls_all.columns if c in l012_df.columns and c != "source_id"]
    merged = l012_df.merge(ls_all.drop(columns=ls_drop), on="source_id", how="left")
    merged = compute_legacy_wise_features(merged)
    ev_ls = evaluate_selector_layers(merged, sel_cfg)
    l3_pass = merged[
        ev_ls["pass_l0"] & ev_ls["pass_l1"] & ev_ls["pass_l2"] & ev_ls["pass_l3"]
    ].copy()
    logger.info(
        "Bright Legacy DR10.1 L3 passers (before full 82-col DR4 veto): %d (%.3f deg^-2)",
        len(l3_pass),
        len(l3_pass) / area_primary,
    )

    # 5. Fetch full 82-column multi-table ESA DR4 rows for ALL bright L3 passers
    full_dr4_ckpt = BRIGHT_STORAGE_DIR / "s04b_bright_l3_full_dr4_v1.parquet"
    if full_dr4_ckpt.exists():
        full_dr4 = pd.read_parquet(full_dr4_ckpt)
        full_dr4["source_id"] = full_dr4["source_id"].astype(str)
        logger.info("Reused cached full 82-col DR4 table (%d rows)", len(full_dr4))
    else:
        esa = ESAGaiaClient(timeout_sec=240)
        full_dr4 = esa.fetch_dr4_by_source_ids(
            l3_pass["source_id"].astype(str).tolist(),
            chunk_size=400,
        )
        full_dr4["source_id"] = full_dr4["source_id"].astype(str)
        full_dr4.to_parquet(full_dr4_ckpt, index=False)

    # Merge full 82-col DR4 with Legacy columns + isolation flags and run exact Option D
    keep_extra = [
        "source_id",
        "is_lonely_strict",
        "ls_sep_arcsec",
        *[
            c
            for c in l3_pass.columns
            if c.startswith("ls_") or c.endswith("_ls") or c in LEGACY_COLS
        ],
    ]
    keep_extra = [c for c in dict.fromkeys(keep_extra) if c in l3_pass.columns]
    extra_df = l3_pass[keep_extra].drop_duplicates(subset=["source_id"])
    drop_overlap = [c for c in extra_df.columns if c in full_dr4.columns and c != "source_id"]
    cand_full = full_dr4.merge(extra_df.drop(columns=drop_overlap), on="source_id", how="inner")
    cand_full = compute_dr4_derived_features(cand_full)
    cand_full = apply_stellar_flux_excess_locus(cand_full, locus)
    cand_full = compute_legacy_wise_features(cand_full)
    cand_flags = evaluate_selector_layers(cand_full, sel_cfg)
    drop_f = [c for c in cand_flags.columns if c in cand_full.columns]
    if drop_f:
        cand_full = cand_full.drop(columns=drop_f)
    cand_full = pd.concat([cand_full, cand_flags], axis=1)

    opt_d = (
        cand_full[
            cand_full["pass_option_d"]
            & (cand_full["g_mag_v35"] >= float(cfg["selection"]["g_v35_min"]))
            & (cand_full["g_mag_v35"] <= float(cfg["selection"]["g_v35_max"]))
        ]
        .copy()
        .reset_index(drop=True)
    )
    # Tag Euclid-calibrated compact high-purity core (ls_shape_r <= 0.55 rejects 83% of bright
    # Euclid-resolved background galaxies at 94.3% confirmed UCD retention)
    opt_d["pass_selector_v2_compact"] = opt_d["ls_shape_r"].isna() | (opt_d["ls_shape_r"] <= 0.55)

    # Tag exact Euclid DR1 MER-wide coverage
    moc_mer = MOC.from_fits(Path(cfg["footprint"]["euclid_moc_fits"]).expanduser())
    opt_d["in_euclid_dr1"] = np.asarray(
        moc_mer.contains_lonlat(
            opt_d["ra"].to_numpy(dtype=np.float64) * u.deg,
            opt_d["dec"].to_numpy(dtype=np.float64) * u.deg,
        ),
        dtype=bool,
    )
    logger.info(
        "FINAL Stage 4B bright (G_v3.5 <= 20.0) Option D survivors: %d "
        "(%.3f deg^-2; strict=%d; in_euclid_dr1=%d)",
        len(opt_d),
        len(opt_d) / area_primary,
        int(opt_d["is_lonely_strict"].sum()),
        int(opt_d["in_euclid_dr1"].sum()),
    )

    # 6. Automatic Euclid DR1 Option E enrichment inside the 1,182 deg^2 Euclid overlap
    euc_sub = opt_d[opt_d["in_euclid_dr1"]].copy()
    euc_locus_path = RECORDS_DIR / "s04_lonely_search" / "s04a_euclid_vis_stellar_locus.json"
    if not euc_sub.empty and euc_locus_path.exists():
        euc_locus = json.loads(euc_locus_path.read_text(encoding="utf-8"))
        euc_cfg = yaml.safe_load(
            (CONFIG_DIR / cfg["selection"]["euclid_selector_config"]).read_text(encoding="utf-8")
        )
        euc_xm_ckpt = BRIGHT_STORAGE_DIR / "s04b_bright_euclid_mer_v1.parquet"
        if euc_xm_ckpt.exists():
            euc_xm = pd.read_parquet(euc_xm_ckpt)
            euc_xm["source_id"] = euc_xm["source_id"].astype(str)
        else:
            euc_xm = crossmatch_points_to_euclid_hats(
                euc_sub[["source_id", "ra", "dec"]],
                radius_arcsec=float(cfg["selection"]["euclid_match_radius_arcsec"]),
                ra_chunk_deg=15.0,
            )
            if not euc_xm.empty:
                euc_xm["source_id"] = euc_xm["source_id"].astype(str)
                euc_xm = euc_xm.drop_duplicates(subset=["source_id"])
            euc_xm.to_parquet(euc_xm_ckpt, index=False)

        if not euc_xm.empty:
            morph_df = fetch_euclid_morphology_by_ids(
                euc_xm["euclid_object_id"].astype(str).tolist(),
                cache_path=BRIGHT_STORAGE_DIR / "s04b_bright_euclid_morph_v1.parquet",
            )
            if not morph_df.empty:
                euc_xm = euc_xm.merge(morph_df, on="euclid_object_id", how="left")
            drop_e = [c for c in euc_xm.columns if c in opt_d.columns and c != "source_id"]
            opt_d = opt_d.merge(euc_xm.drop(columns=drop_e), on="source_id", how="left")
            opt_d = compute_euclid_ucd_features(opt_d)
            opt_d = evaluate_option_e(opt_d, euc_locus, euc_cfg)
            n_euc_pass = int(opt_d.loc[opt_d["in_euclid_dr1"], "pass_option_e"].sum())
            logger.info(
                "Bright Euclid DR1 overlap enrichment: %d / %d Option D survivors pass Option E!",
                n_euc_pass,
                int(opt_d["in_euclid_dr1"].sum()),
            )

    out_pq = BRIGHT_STORAGE_DIR / "s04b_bright_option_d_v1.parquet"
    opt_d.to_parquet(out_pq, index=False)

    # Save concise summary record
    rec_dir = RECORDS_DIR / "s04_lonely_search"
    rec_dir.mkdir(parents=True, exist_ok=True)
    summary_rows = [
        {"metric": "primary_lonely_area_deg2", "value": f"{area_primary:.2f}"},
        {"metric": "strict_lonely_area_deg2", "value": f"{area_strict:.2f}"},
        {"metric": "n_order2_tiles_queried", "value": str(len(ord2_tiles))},
        {"metric": "n_bright_l012_passers", "value": str(len(l012_df))},
        {"metric": "n_bright_l3_passers", "value": str(len(l3_pass))},
        {"metric": "n_bright_option_d_primary", "value": str(len(opt_d))},
        {"metric": "n_bright_option_d_strict", "value": str(int(opt_d["is_lonely_strict"].sum()))},
        {"metric": "density_bright_option_d_deg2", "value": f"{len(opt_d) / area_primary:.4f}"},
        {"metric": "n_bright_in_euclid_dr1", "value": str(int(opt_d["in_euclid_dr1"].sum()))},
        {
            "metric": "n_bright_euclid_option_e",
            "value": str(
                int(opt_d.loc[opt_d["in_euclid_dr1"], "pass_option_e"].sum())
                if "pass_option_e" in opt_d.columns
                else 0
            ),
        },
    ]
    sum_csv = rec_dir / "s04b_bright_search_summary.csv"
    pd.DataFrame(summary_rows).to_csv(sum_csv, index=False)
    record_outputs(
        outputs=[sum_csv, out_pq],
        inputs=[cfg_path, sel_path, STORAGE_DIR / cfg["footprint"]["isolation_mask_parquet"]],
    )
    check_storage_budget(max_gb=float(cfg["archival_vetoes"]["storage_budget_gb"]))


if __name__ == "__main__":
    main()
