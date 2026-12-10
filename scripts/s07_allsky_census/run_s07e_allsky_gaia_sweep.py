"""Phase 7E (Step 2A): Full-sky extragalactic lonely-UCD Gaia DR4 sweep (22,828 deg^2, G <= 21.5).

Scans all 550 HEALPix order-3 primary-key tiles covering the PI-approved locked primary
lonely sky (``22,827.9 deg^2`` across 27,199 order-6 pixels; Option A: D<=40 Mpc,
logM*>=9.5, max(200 kpc, 1.0 R_vir) on the Phase 7A density/crowding/dust mask) down to
``G <= 21.5``.

Each order-3 tile is fetched via 4-table Gaia DR4 LEFT JOINs using the benchmarked 98%-recall
SQL retrieval floor, enriched with derived features + locked mask & bonus lonely flags, scored
immediately with frozen ``s07c_gaia_scorer_v1_1.json``, and checkpointed under
``~/data/gaia/storage/s07_allsky/allsky_dr4_tiles_ord3/`` (retaining Tier 1 + 2 + 3 as a
partitioned Parquet archive to avoid duplicating ~2.2 GB on disk).

Outputs:
  - ``~/data/gaia/storage/s07_allsky/allsky_dr4_tiles_ord3/s07e_ord3_*.parquet`` (tile archive)
  - ``~/data/gaia/storage/s07_allsky/s07e_allsky_tier12_gaia_v1_1.parquet`` (all Tier 1 + Tier 2)
  - ``~/data/gaia/storage/s07_allsky/s07e_allsky_xmatch_targets_v1_1.parquet`` (T1 + T2 G<=20.5)
  - ``records/s07_allsky_census/s07e_allsky_gaia_yield_summary.csv``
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
from bubbletea_dr4.config import CONFIG_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.features import (
    apply_stellar_flux_excess_locus,
    compute_dr4_derived_features,
)
from bubbletea_dr4.gaia_scorer import MultiTierGaiaScorer
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07e_allsky_sweep")

S07_DIR = STORAGE_DIR / "s07_allsky"
TILE_DIR = S07_DIR / "allsky_dr4_tiles_ord3"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
MASK_PQ = S07_DIR / "s07b_locked_lonely_mask_ord6_v1.parquet"
LOCUS_JSON = RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json"
SCORER_JSON = CONFIG_DIR / "runs" / "s07_allsky_census" / "s07c_gaia_scorer_v1_1.json"

MASK_JOIN_COLS = [
    "ipix6",
    "sigma_g215_deg2",
    "ebv_sf11_med",
    "m10_min",
    "is_lonely_primary",
    "is_lonely_strict_1p5rvir",
    "is_lonely_d50_m90",
    "is_lonely_d50_m90_1p5rvir",
    "in_legacy_dr10_1",
    "in_euclid_dr1_mer",
    "in_euclid_dr1_north",
    "in_euclid_dr1_south",
    "nearest_host_name",
    "nearest_host_d_mpc",
    "nearest_host_log_mstar",
    "nearest_host_sep_kpc",
    "nearest_host_sep_rvir",
]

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


def process_one_order3_tile(
    ipix3: int,
    valid_ipix6_arr: np.ndarray,
    mask_df: pd.DataFrame,
    locus: dict,
    scorer: MultiTierGaiaScorer,
) -> tuple[int, int, int, int, float]:
    """Fetch, filter to locked lonely pixels, score with v1.1, and checkpoint one order-3 tile."""
    ckpt = TILE_DIR / f"s07e_ord3_{ipix3:04d}.parquet"
    if ckpt.exists():
        c_df = pd.read_parquet(ckpt, columns=["gaia_ucd_tier"])
        vc = c_df["gaia_ucd_tier"].value_counts().to_dict()
        return (
            ipix3,
            len(c_df),
            int(vc.get("Tier_1_HighProb", 0)),
            int(vc.get("Tier_2_Possible", 0)),
            0.0,
        )

    t0 = time.perf_counter()
    esa = _get_esa_client()
    sid_lo = int(ipix3) << 53
    sid_hi = ((int(ipix3) + 1) << 53) - 1

    try:
        df = esa.query_sync(_build_tile_adql(sid_lo, sid_hi))
    except Exception as exc:  # noqa: BLE001
        logger.warning(
            "Tile %04d sync failed (%s); falling back to 4 order-4 subtiles.",
            ipix3,
            str(exc)[:100],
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
        keep = np.isin(ipix6, valid_ipix6_arr)
        df = df.loc[keep].copy().reset_index(drop=True)
        df["ipix6"] = ipix6[keep]

    if df.empty:
        empty_df = pd.DataFrame(columns=["source_id", "ipix6", "gaia_ucd_tier"])
        empty_df.to_parquet(ckpt, index=False)
        return ipix3, 0, 0, 0, time.perf_counter() - t0

    df = compute_dr4_derived_features(df)
    df = apply_stellar_flux_excess_locus(df, locus)
    sc = scorer.score_dataframe(df)
    df = pd.concat([df, sc], axis=1)
    # Retain Tier 1, Tier 2, and Tier 3 (drop hard-rejected NSS/bad-phot/bad-color pre-filter rows)
    df = df[df["pass_gaia_prefilter"]].copy().reset_index(drop=True)
    df = df.merge(mask_df, on="ipix6", how="left")

    df.to_parquet(ckpt, index=False)
    vc = df["gaia_ucd_tier"].value_counts().to_dict()
    dt = time.perf_counter() - t0
    return (
        ipix3,
        len(df),
        int(vc.get("Tier_1_HighProb", 0)),
        int(vc.get("Tier_2_Possible", 0)),
        dt,
    )


def main() -> None:
    check_storage_budget()
    TILE_DIR.mkdir(parents=True, exist_ok=True)
    REC_DIR.mkdir(parents=True, exist_ok=True)

    mask = pd.read_parquet(MASK_PQ)
    lonely_mask = mask[mask["is_lonely_primary"]].copy()
    valid_ipix6_arr = np.sort(lonely_mask["ipix6"].to_numpy(dtype=np.int64))
    mask_join = lonely_mask[MASK_JOIN_COLS].copy()
    ord3_tiles = sorted({int(ip6 >> 6) for ip6 in valid_ipix6_arr})
    area_tot = float(len(valid_ipix6_arr)) * 0.8392936452111669

    locus = json.loads(LOCUS_JSON.read_text(encoding="utf-8"))
    scorer = MultiTierGaiaScorer.load_json(SCORER_JSON)

    logger.info(
        "Phase 7E all-sky lonely sweep: %d order-6 pixels (%.1f deg^2) across %d order-3 tiles "
        "using %s (tau1=%.3f, tau2=%.3f).",
        len(valid_ipix6_arr),
        area_tot,
        len(ord3_tiles),
        scorer.model_id,
        scorer.tau_tier1,
        scorer.tau_tier2,
    )

    done = 0
    tot_pref = 0
    tot_t1 = 0
    tot_t2 = 0
    t_start = time.perf_counter()

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = {
            ex.submit(process_one_order3_tile, t, valid_ipix6_arr, mask_join, locus, scorer): t
            for t in ord3_tiles
        }
        for fut in concurrent.futures.as_completed(futs):
            ip3, n_all, n_t1, n_t2, dt = fut.result()
            done += 1
            tot_pref += n_all
            tot_t1 += n_t1
            tot_t2 += n_t2
            if done % 25 == 0 or done == len(ord3_tiles):
                elapsed = time.perf_counter() - t_start
                logger.info(
                    "Progress %3d / %3d tiles | last %04d (%d rows, T1=%d, %.1fs) | "
                    "cumul: pref=%d, T1=%d, T2=%d (%.1f min)",
                    done,
                    len(ord3_tiles),
                    ip3,
                    n_all,
                    n_t1,
                    dt,
                    tot_pref,
                    tot_t1,
                    tot_t2,
                    elapsed / 60.0,
                )
            if done % 75 == 0:
                check_storage_budget()

    # Aggregate Tier 1 + Tier 2 across all 550 tiles and compute exact magnitude-stratified yields
    logger.info("Consolidating Tier 1 + Tier 2 catalogs and computing exact all-sky yields...")
    t12_frames: list[pd.DataFrame] = []
    mag_bins = [
        (14.0, 20.0, "14.0-20.0"),
        (20.0, 20.5, "20.0-20.5"),
        (20.5, 21.0, "20.5-21.0"),
        (21.0, 21.52, "21.0-21.5"),
        (14.0, 21.52, "All (14.0-21.5)"),
    ]
    bin_counts = {
        lbl: {
            "n_prefilter_pass": 0,
            "n_tier1": 0,
            "n_tier2": 0,
            "n_tier3": 0,
            "n_t1_strict_1p5rvir": 0,
            "n_t1_d50_m90": 0,
            "n_t1_in_legacy": 0,
            "n_t1_in_euclid": 0,
        }
        for _, _, lbl in mag_bins
    }

    for ip3 in ord3_tiles:
        p = TILE_DIR / f"s07e_ord3_{ip3:04d}.parquet"
        if not p.exists():
            continue
        sub = pd.read_parquet(p)
        if sub.empty or "g_mag_v35" not in sub.columns:
            continue
        g = sub["g_mag_v35"].to_numpy(dtype=float)
        tier = sub["gaia_ucd_tier"].to_numpy(dtype=str)
        st15 = sub["is_lonely_strict_1p5rvir"].fillna(False).to_numpy(dtype=bool)
        d50 = sub["is_lonely_d50_m90"].fillna(False).to_numpy(dtype=bool)
        in_leg = sub["in_legacy_dr10_1"].fillna(False).to_numpy(dtype=bool)
        in_euc = sub["in_euclid_dr1_mer"].fillna(False).to_numpy(dtype=bool)

        for lo, hi, lbl in mag_bins:
            m = (g >= lo) & (g < hi)
            m_t1 = m & (tier == "Tier_1_HighProb")
            m_t2 = m & (tier == "Tier_2_Possible")
            m_t3 = m & (tier == "Tier_3_LowProb")
            bc = bin_counts[lbl]
            bc["n_prefilter_pass"] += int(m.sum())
            bc["n_tier1"] += int(m_t1.sum())
            bc["n_tier2"] += int(m_t2.sum())
            bc["n_tier3"] += int(m_t3.sum())
            bc["n_t1_strict_1p5rvir"] += int((m_t1 & st15).sum())
            bc["n_t1_d50_m90"] += int((m_t1 & d50).sum())
            bc["n_t1_in_legacy"] += int((m_t1 & in_leg).sum())
            bc["n_t1_in_euclid"] += int((m_t1 & in_euc).sum())

        t12_sub = sub[sub["gaia_ucd_tier"].isin(["Tier_1_HighProb", "Tier_2_Possible"])].copy()
        if not t12_sub.empty:
            t12_frames.append(t12_sub)

    t12_all = (
        pd.concat(t12_frames, ignore_index=True)
        .drop_duplicates(subset=["source_id"])
        .reset_index(drop=True)
    )
    t12_all["source_id"] = t12_all["source_id"].astype(str)
    t12_pq = S07_DIR / "s07e_allsky_tier12_gaia_v1_1.parquet"
    t12_all.to_parquet(t12_pq, index=False)

    # PI-approved Phase 7E external cross-match target set:
    # 100% of Tier_1_HighProb (G <= 21.5) + 100% of Tier_2_Possible (G <= 20.5)
    xm_targets = t12_all[
        (t12_all["gaia_ucd_tier"] == "Tier_1_HighProb")
        | ((t12_all["gaia_ucd_tier"] == "Tier_2_Possible") & (t12_all["g_mag_v35"] <= 20.5))
    ].reset_index(drop=True)
    xm_pq = S07_DIR / "s07e_allsky_xmatch_targets_v1_1.parquet"
    xm_targets.to_parquet(xm_pq, index=False)

    rows = []
    for _, _, lbl in mag_bins:
        bc = bin_counts[lbl]
        rows.append(
            {
                "g_bin": lbl,
                "area_deg2": round(area_tot, 1),
                **bc,
                "dens_tier1_deg2": round(bc["n_tier1"] / area_tot, 3),
                "dens_tier2_deg2": round(bc["n_tier2"] / area_tot, 3),
                "dens_tier12_deg2": round((bc["n_tier1"] + bc["n_tier2"]) / area_tot, 3),
            }
        )
    y_df = pd.DataFrame(rows)
    y_csv = REC_DIR / "s07e_allsky_gaia_yield_summary.csv"
    y_df.to_csv(y_csv, index=False)

    used_gb = check_storage_budget()
    record_outputs(outputs=[t12_pq, xm_pq, y_csv], inputs=[MASK_PQ, LOCUS_JSON, SCORER_JSON])

    logger.info(
        "Phase 7E All-Sky Yield Summary (%.1f deg^2):\n%s", area_tot, y_df.to_string(index=False)
    )
    logger.info(
        "Saved Tier 1+2 (%d rows, %.1f MB) and XMatch Targets (%d rows, %.1f MB). "
        "Disk: %.2f GiB / 30 GiB.",
        len(t12_all),
        t12_pq.stat().st_size / (1024.0 * 1024.0),
        len(xm_targets),
        xm_pq.stat().st_size / (1024.0 * 1024.0),
        used_gb,
    )


if __name__ == "__main__":
    main()
