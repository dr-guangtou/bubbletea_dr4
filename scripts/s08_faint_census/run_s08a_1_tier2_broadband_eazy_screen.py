"""Stage 8A-1: Exhaustive Broadband Flat-Prior EAZY Screen of All Tier 2 Euclid E_core Candidates.

Completes 100% broadband optical + Euclid NIR + unWISE flat-prior EAZY + PHOENIX screening
of every strict ``1.5 R_vir`` lonely, ``v1.2+`` Gaia-vetoed, Fornax-calibrated ``Option E_core``
candidate in ``Tier_2_Possible`` across the full ``1,809.5 deg^2`` Euclid DR1 lonely sky down
to ``G <= 21.5``:
  - Bright ``G <= 20.5`` Tier 2 from ``s07e_allsky_xmatch_enriched_v1_2.parquet`` (22 sources)
  - Faint ``20.5 < G <= 21.5`` Tier 2 from ``s07d_euclid_tier12_enriched_v1.parquet`` rescored
    with frozen ``s07c_gaia_scorer_v1_2.json`` plus live ESA Gaia DR4 ``v1.2+`` QSO veto check.

Combines the resulting Tier 2 local-Universe finalists with the unverified Tier 1 next-tier
pool from Phase 7F-1 (``s07f_1_euclid_ecore_267_screen_v1.parquet``) to define the complete
Stage 8A-2 Euclid DR1 0.1" VIS 2-D structural verification queue.

Outputs:
  - ``~/data/gaia/storage/s08_faint_census/s08a_1_tier2_broadband_eazy_screen_v1.parquet``
  - ``records/s08_faint_census/s08a_1_tier2_broadband_eazy_screen.csv``
  - ``records/s08_faint_census/s08a_1_combined_vis_queue.csv``
"""

from __future__ import annotations

import concurrent.futures
import io
import logging
import sys
from typing import Any

import numpy as np
import pandas as pd

from bubbletea_dr4.access import ESAGaiaClient, check_storage_budget
from bubbletea_dr4.config import (
    CONFIG_DIR,
    ESA_GAIA_TAP_URL,
    PROJECT_ROOT,
    RECORDS_DIR,
    STORAGE_DIR,
)
from bubbletea_dr4.gaia_scorer import MultiTierGaiaScorer, compute_gaia_qso_veto_mask
from bubbletea_dr4.provenance import record_outputs

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s06_photoz_structure"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s07_allsky_census"))
from run_s06b_eazy_photoz import (  # noqa: E402
    load_manifest,
    run_one_eazy_config,
    summarize_pdf_table,
)
from run_s07f_1_broadband_eazy_screen import (  # noqa: E402
    EUCLID_TAP_SYNC,
    STAGE6_GAMMA_BROADBAND,
    _query_one_ps1,
    build_eazy_phot_table,
    tap_csv,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s08a_1_tier2_screen")

S07_DIR = STORAGE_DIR / "s07_allsky"
S06_DIR = STORAGE_DIR / "s06_photoz"
S08_DIR = STORAGE_DIR / "s08_faint_census"
REC_DIR = RECORDS_DIR / "s08_faint_census"

V1_2_CFG = CONFIG_DIR / "runs" / "s07_allsky_census" / "s07c_gaia_scorer_v1_2.json"
IN_S7E_PQ = S07_DIR / "s07e_allsky_xmatch_enriched_v1_2.parquet"
IN_S7D_PQ = S07_DIR / "s07d_euclid_tier12_enriched_v1.parquet"
IN_S7F1_PQ = S07_DIR / "s07f_1_euclid_ecore_267_screen_v1.parquet"
IN_S7F2_PQ = S07_DIR / "s07f_2c_finalists_16_unified_v1.parquet"
IN_S6D_PQ = S06_DIR / "s06d_unified_assessment_v1.parquet"

QSO_CHECK_PQ = S08_DIR / "s08a_1_faint_tier2_gaia_qso_veto_v1.parquet"
MER_CACHE_PQ = S08_DIR / "s08a_1_tier2_euclid_mer_phz_v1.parquet"
PS1_CACHE_PQ = S08_DIR / "s08a_1_tier2_ps1_north_v1.parquet"
OUT_PQ = S08_DIR / "s08a_1_tier2_broadband_eazy_screen_v1.parquet"

# Previously visually rejected by PI (elongated higher-z galaxy in Euclid VIS)
PI_PRE_REJECTED_IDS = {"4875395468510753280"}


def _apply_ecore_and_ls_mask(df: pd.DataFrame) -> pd.Series:
    """Exact Fornax Option E_core + Legacy local-SSP mask matching Phase 7F-1."""
    g_minus_ie = df["phot_g_mean_mag"] - df["euclid_ie_mag"]
    m_ecore = (
        (g_minus_ie <= 1.45)
        & (df["euclid_sersic_re_arcsec"] <= 0.35)
        & (df["euclid_mumax_minus_mag"] <= -1.60)
        & (df["euclid_ellipticity"] <= 0.25)
        & df["euclid_ye_minus_he"].between(-0.15, 0.45)
    )
    has_ls = df["has_legacy_match"].astype(bool)
    m_leg = (~has_ls) | (
        df["ls_g_minus_r"].between(0.40, 0.95)
        & df["ls_r_minus_z"].between(0.25, 0.75)
        & (df["ls_z_minus_w1_ab"].isna() | (df["ls_z_minus_w1_ab"] <= 0.15))
        & (df["ls_w1_minus_w2_vega"].isna() | (df["ls_w1_minus_w2_vega"] <= 0.35))
    )
    return m_ecore & m_leg


def fetch_faint_tier2_gaia_qso_cols(source_ids: list[str]) -> pd.DataFrame:
    """Query ESA Gaia DR4 TAP for v1.2+ QSO veto columns on faint Tier 2 candidates."""
    if QSO_CHECK_PQ.exists():
        cached = pd.read_parquet(QSO_CHECK_PQ)
        cached["source_id"] = cached["source_id"].astype(str)
        if set(source_ids).issubset(set(cached["source_id"])):
            return cached

    if not source_ids:
        return pd.DataFrame(
            columns=[
                "source_id",
                "phot_variable_best_class",
                "classprob_dsc_combmod_quasar",
                "redshift_qsoc",
                "qso_variability",
            ]
        )

    id_list = ", ".join(str(int(x)) for x in sorted(set(source_ids)))
    adql = f"""
    SELECT gs.source_id,
           gs.phot_variable_best_class,
           gs.classprob_dsc_combmod_quasar,
           qc.redshift_qsoc,
           va.qso_variability
    FROM gaiadr4.gaia_source AS gs
    LEFT JOIN gaiadr4.qso_candidates AS qc ON gs.source_id = qc.source_id
    LEFT JOIN gaiadr4.vari_agn AS va ON gs.source_id = va.source_id
    WHERE gs.source_id IN ({id_list})
    """
    cli = ESAGaiaClient(timeout_sec=120)
    cli.login()
    resp = cli.session.post(
        f"{ESA_GAIA_TAP_URL}/sync",
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=120,
    )
    resp.raise_for_status()
    out = pd.read_csv(io.StringIO(resp.text))
    out["source_id"] = out["source_id"].astype(str)
    out.to_parquet(QSO_CHECK_PQ, index=False)
    logger.info("Fetched DR4 v1.2+ QSO veto cols for %d faint Tier 2 rows", len(out))
    return out


def select_tier2_complete_ecore_pool() -> pd.DataFrame:
    """Assemble all v1.2+ strict-1.5Rvir Tier 2 Option E_core candidates down to G=21.5."""
    s7e = pd.read_parquet(IN_S7E_PQ)
    s7d = pd.read_parquet(IN_S7D_PQ)
    s7f1 = pd.read_parquet(IN_S7F1_PQ)
    s6d = pd.read_parquet(IN_S6D_PQ)

    for d in (s7e, s7d, s7f1, s6d):
        d["source_id"] = d["source_id"].astype(str)

    s6_ids = set(s6d["source_id"])
    t1_ids = set(s7f1["source_id"])

    # 1. Bright Tier 2 (G <= 20.5) already v1.2+ vetted in s7e
    b_t2 = s7e[
        (s7e["allsky_vet_status_v1_2"] == "Euclid_OptionE_Survivor")
        & s7e["is_lonely_strict_1p5rvir"].astype(bool)
        & (s7e["gaia_ucd_tier_v1_2"] == "Tier_2_Possible")
    ].copy()
    b_t2 = b_t2[_apply_ecore_and_ls_mask(b_t2)].copy()
    b_t2["tier2_source"] = "s07e_bright_le20p5"
    b_t2["g_minus_ie"] = b_t2["phot_g_mean_mag"] - b_t2["euclid_ie_mag"]
    b_t2["in_stage6"] = b_t2["source_id"].isin(s6_ids)

    # 2. Faint Tier 2 (20.5 < G <= 21.5) from s7d rescored with frozen v1.2+ scorer
    scorer = MultiTierGaiaScorer.load_json(V1_2_CFG)
    sc_out = scorer.score_dataframe(s7d)
    s7d["gaia_ucd_tier_v1_2_raw"] = sc_out["gaia_ucd_tier"]
    s7d["s_ucd_v1_2"] = sc_out["s_ucd"]
    s7d["has_legacy_match"] = s7d["ls_type"].notna() & (
        ~s7d["ls_type"].astype(str).isin(["", "None", "nan"])
    )

    f_t2 = s7d[
        (s7d["gaia_ucd_tier_v1_2_raw"] == "Tier_2_Possible")
        & s7d["is_lonely_strict_1p5rvir"].astype(bool)
        & (s7d["realsky_class"] == "Fornax_Matched_UCD_Cand")
        & (s7d["phot_g_mean_mag"] > 20.5)
    ].copy()
    f_t2 = f_t2[_apply_ecore_and_ls_mask(f_t2)].copy()
    f_t2 = f_t2[~f_t2["source_id"].isin(t1_ids | set(b_t2["source_id"]))].copy()

    # Apply live DR4 v1.2+ QSO veto to faint Tier 2
    qso_cols = fetch_faint_tier2_gaia_qso_cols(f_t2["source_id"].tolist())
    f_t2 = f_t2.merge(
        qso_cols.drop(columns=["classprob_dsc_combmod_quasar"], errors="ignore"),
        on="source_id",
        how="left",
    )
    _, veto_mask = compute_gaia_qso_veto_mask(f_t2, scorer.qso_veto_params)
    n_vetoed = int(veto_mask.sum())
    if n_vetoed > 0:
        logger.info(
            "v1.2+ Gaia QSO veto scrubbed %d/%d faint Tier 2 candidates.", n_vetoed, len(f_t2)
        )
    f_t2 = f_t2[~veto_mask].copy()
    f_t2["tier2_source"] = "s07d_faint_20p5_21p5"
    f_t2["g_minus_ie"] = f_t2["phot_g_mean_mag"] - f_t2["euclid_ie_mag"]
    f_t2["in_stage6"] = f_t2["source_id"].isin(s6_ids)
    f_t2["s_ucd"] = f_t2["s_ucd_v1_2"]

    keep_cols = [
        "source_id",
        "ra",
        "dec",
        "tier2_source",
        "in_stage6",
        "phot_g_mean_mag",
        "euclid_object_id",
        "euclid_ie_mag",
        "g_minus_ie",
        "euclid_ye_minus_he",
        "euclid_sersic_re_arcsec",
        "euclid_ellipticity",
        "euclid_mumax_minus_mag",
        "euclid_gaia_disp_mas",
        "ebv_sf11_med",
        "has_legacy_match",
        "ls_g_ab",
        "ls_g_snr",
        "ls_r_ab",
        "ls_r_snr",
        "ls_i_ab",
        "ls_i_snr",
        "ls_z_ab",
        "ls_z_snr",
        "ls_w1_ab",
        "ls_w1_snr",
        "ls_w2_ab",
        "ls_w2_snr",
        "ls_g_minus_r",
        "ls_r_minus_z",
        "ls_z_minus_w1_ab",
        "ls_w1_minus_w2_vega",
        "s_ucd",
        "nearest_host_name",
        "nearest_host_sep_rvir",
    ]
    b_sub = b_t2[[c for c in keep_cols if c in b_t2.columns]].copy()
    f_sub = f_t2[[c for c in keep_cols if c in f_t2.columns]].copy()
    pool = pd.concat([b_sub, f_sub], ignore_index=True).drop_duplicates("source_id")
    pool = pool.sort_values("phot_g_mean_mag").reset_index(drop=True)
    logger.info(
        "Complete Tier 2 Option E_core pool (G <= 21.5): %d sources "
        "(bright <=20.5: %d, faint 20.5-21.5: %d, Legacy: %d, Euclid-North: %d, in Stage 6: %d)",
        len(pool),
        int((pool["phot_g_mean_mag"] <= 20.5).sum()),
        int((pool["phot_g_mean_mag"] > 20.5).sum()),
        int(pool["has_legacy_match"].astype(bool).sum()),
        int((~pool["has_legacy_match"].astype(bool)).sum()),
        int(pool["in_stage6"].sum()),
    )
    return pool


def fetch_or_load_mer_phz(pool: pd.DataFrame) -> pd.DataFrame:
    """Fetch Euclid DR1 MER total/template fluxes + tile_index + PHZ."""
    if MER_CACHE_PQ.exists():
        mer = pd.read_parquet(MER_CACHE_PQ)
        if len(mer) >= len(pool) - 1:
            logger.info("Loaded cached Tier 2 MER+PHZ: %d rows", len(mer))
            return mer

    oids = sorted(pool["euclid_object_id"].dropna().astype("int64").unique().tolist())
    id_str = ", ".join(str(x) for x in oids)
    adql_mer = f"""
    SELECT object_id, tile_index,
           flux_detection_total, fluxerr_detection_total,
           flux_y_templfit, fluxerr_y_templfit,
           flux_j_templfit, fluxerr_j_templfit,
           flux_h_templfit, fluxerr_h_templfit,
           flux_vis_sersic, fluxerr_vis_sersic
    FROM dr1.mer_catalogue_wide_survey
    WHERE object_id IN ({id_str})
    """
    adql_phz = f"""
    SELECT object_id, phz_median, phz_mode_1, phz_mode_1_area, phz_flags
    FROM dr1.phz_photo_z_wide
    WHERE object_id IN ({id_str})
    """
    mer_df = tap_csv(EUCLID_TAP_SYNC, adql_mer).drop_duplicates("object_id")
    phz_df = tap_csv(EUCLID_TAP_SYNC, adql_phz).drop_duplicates("object_id")
    out = mer_df.merge(phz_df, on="object_id", how="left")
    out["object_id"] = out["object_id"].astype("int64")
    out.to_parquet(MER_CACHE_PQ, index=False)
    logger.info("Fetched & saved %d Tier 2 MER+PHZ rows", len(out))
    return out


def fetch_or_load_ps1(pool: pd.DataFrame) -> pd.DataFrame:
    """Fetch Pan-STARRS1 DR2 optical photometry for Euclid-North Tier 2 targets."""
    need = pool[~pool["has_legacy_match"].astype(bool)]
    if PS1_CACHE_PQ.exists():
        ps = pd.read_parquet(PS1_CACHE_PQ)
        ps["source_id"] = ps["source_id"].astype(str)
        if len(ps) >= len(need):
            return ps
    tasks = [(str(r.source_id), float(r.ra), float(r.dec)) for r in need.itertuples()]
    logger.info("Querying MAST Pan-STARRS1 DR2 for %d Tier 2 Euclid-North sources...", len(tasks))
    rows: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for res in ex.map(_query_one_ps1, tasks):
            rows.append(res)
    ps_df = pd.DataFrame(rows)
    ps_df.to_parquet(PS1_CACHE_PQ, index=False)
    logger.info(
        "Saved Tier 2 PS1 photometry (%d/%d with r-band)",
        int(ps_df["f_ps1_r_ujy"].notna().sum()),
        len(ps_df),
    )
    return ps_df


def build_combined_vis_queue(t2_out: pd.DataFrame) -> pd.DataFrame:
    """Combine unverified Tier 1 next-tier and Tier 2 local-Universe finalists for Stage 8A-2."""
    s7f1 = pd.read_parquet(IN_S7F1_PQ)
    s7f2 = pd.read_parquet(IN_S7F2_PQ)
    s6d = pd.read_parquet(IN_S6D_PQ)
    for d in (s7f1, s7f2, s6d):
        d["source_id"] = d["source_id"].astype(str)

    done_ids = set(s7f2["source_id"]) | set(s6d["source_id"]) | PI_PRE_REJECTED_IDS

    # Tier 1 next-tier: non-stellar & (z_MAP <= 0.085 or P(z<0.02) >= 0.08 or P(z<0.05) >= 0.25)
    t1_rem = s7f1[~s7f1["source_id"].isin(done_ids)].copy()
    t1_sel = t1_rem[
        (t1_rem["dchi2_star_minus_gal"] > 0.0)
        & (
            (t1_rem["eazy_cal_zmap"] <= 0.085)
            | (t1_rem["eazy_cal_p_lt_0p020"] >= 0.08)
            | (t1_rem["eazy_cal_p_lt_0p050"] >= 0.25)
        )
    ].copy()
    t1_sel["stage8a_origin"] = "Tier1_next_tier"

    # Tier 2 local-Universe finalists: non-stellar & low-z support
    t2_rem = t2_out[~t2_out["source_id"].isin(done_ids)].copy()
    t2_sel = t2_rem[
        (t2_rem["dchi2_star_minus_gal"] > 0.0)
        & (
            (t2_rem["eazy_cal_zmap"] <= 0.085)
            | (t2_rem["eazy_cal_p_lt_0p020"] >= 0.08)
            | (t2_rem["eazy_cal_p_lt_0p050"] >= 0.15)
        )
    ].copy()
    t2_sel["stage8a_origin"] = np.where(
        t2_sel["phot_g_mean_mag"] <= 20.5, "Tier2_bright_le20p5", "Tier2_faint_20p5_21p5"
    )

    cols = [
        "source_id",
        "stage8a_origin",
        "ra",
        "dec",
        "phot_g_mean_mag",
        "euclid_object_id",
        "tile_index",
        "euclid_ie_mag",
        "g_minus_ie",
        "euclid_ye_minus_he",
        "euclid_sersic_re_arcsec",
        "euclid_ellipticity",
        "euclid_gaia_disp_mas",
        "ebv_sf11_med",
        "has_legacy_match",
        "ls_g_ab",
        "ls_g_snr",
        "ls_r_ab",
        "ls_r_snr",
        "ls_i_ab",
        "ls_i_snr",
        "ls_z_ab",
        "ls_z_snr",
        "ls_w1_ab",
        "ls_w1_snr",
        "ls_w2_ab",
        "ls_w2_snr",
        "f_ps1_g_ujy",
        "e_ps1_g_ujy",
        "f_ps1_r_ujy",
        "e_ps1_r_ujy",
        "f_ps1_i_ujy",
        "e_ps1_i_ujy",
        "f_ps1_z_ujy",
        "e_ps1_z_ujy",
        "f_ps1_y_ujy",
        "e_ps1_y_ujy",
        "flux_detection_total",
        "fluxerr_detection_total",
        "flux_y_templfit",
        "fluxerr_y_templfit",
        "flux_j_templfit",
        "fluxerr_j_templfit",
        "flux_h_templfit",
        "fluxerr_h_templfit",
        "phz_median",
        "eazy_cal_zmap",
        "eazy_cal_zmed",
        "eazy_cal_p_lt_0p007",
        "eazy_cal_p_lt_0p020",
        "eazy_cal_p_lt_0p050",
        "phoenix_star_teff",
        "dchi2_star_minus_gal",
        "nearest_host_name",
        "nearest_host_sep_rvir",
    ]
    q = pd.concat(
        [
            t1_sel[[c for c in cols if c in t1_sel.columns]],
            t2_sel[[c for c in cols if c in t2_sel.columns]],
        ],
        ignore_index=True,
    ).drop_duplicates("source_id")
    q = q.sort_values(
        ["eazy_cal_p_lt_0p020", "eazy_cal_p_lt_0p050", "eazy_cal_zmap"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    return q


def main() -> None:
    check_storage_budget()
    S08_DIR.mkdir(parents=True, exist_ok=True)
    REC_DIR.mkdir(parents=True, exist_ok=True)

    pool = select_tier2_complete_ecore_pool()
    mer = fetch_or_load_mer_phz(pool)
    ps1 = fetch_or_load_ps1(pool)

    pool["euclid_object_id_str"] = pool["euclid_object_id"].astype("int64").astype(str)
    mer["object_id_str"] = mer["object_id"].astype("int64").astype(str)
    merged = pool.merge(mer, left_on="euclid_object_id_str", right_on="object_id_str", how="left")
    merged = merged.merge(ps1, on="source_id", how="left")

    manifest = load_manifest()
    phot_df, band_to_fid, use_bands = build_eazy_phot_table(merged, manifest)

    eazy_res_cache = S08_DIR / "s08a_1_tier2_eazy_res_cache_v1.parquet"
    eazy_npz_cache = S08_DIR / "s08a_1_tier2_eazy_raw_cache_v1.npz"
    if eazy_res_cache.exists() and eazy_npz_cache.exists():
        res_df = pd.read_parquet(eazy_res_cache)
        npz = np.load(eazy_npz_cache)
        zgrid = npz["zgrid"]
        lnp_clean = npz["lnp_clean"]
    else:
        logger.info(
            "Running calibrated flat-prior EAZY + PHOENIX on %d Tier 2 candidates...", len(phot_df)
        )
        res_df, zgrid, lnp_clean, _, _ = run_one_eazy_config(
            "s08a_1_tier2_broadband_flat",
            phot_df,
            use_bands,
            band_to_fid,
            apply_prior=False,
            run_phoenix=True,
        )
        res_df.to_parquet(eazy_res_cache, index=False)
        np.savez_compressed(eazy_npz_cache, zgrid=zgrid, lnp_clean=lnp_clean)

    cal_df = summarize_pdf_table(
        phot_df[["source_id", "z_spec"]].copy(),
        zgrid,
        lnp_clean,
        gamma=STAGE6_GAMMA_BROADBAND,
        prefix="eazy_cal",
    ).drop(columns=["z_spec"])

    out = merged.merge(
        res_df.drop(columns=["group", "sample_role", "z_spec"]),
        on="source_id",
        how="left",
    ).merge(cal_df, on="source_id", how="left")
    out["source_id"] = out["source_id"].astype(str)
    out.to_parquet(OUT_PQ, index=False)

    csv_cols = [
        "source_id",
        "tier2_source",
        "in_stage6",
        "ra",
        "dec",
        "phot_g_mean_mag",
        "euclid_ie_mag",
        "g_minus_ie",
        "euclid_ye_minus_he",
        "euclid_sersic_re_arcsec",
        "euclid_ellipticity",
        "euclid_gaia_disp_mas",
        "has_legacy_match",
        "tile_index",
        "phz_median",
        "eazy_cal_zmap",
        "eazy_cal_zmed",
        "eazy_cal_p_lt_0p007",
        "eazy_cal_p_lt_0p020",
        "eazy_cal_p_lt_0p050",
        "phoenix_star_teff",
        "dchi2_star_minus_gal",
        "nearest_host_name",
        "nearest_host_sep_rvir",
    ]
    out_csv = REC_DIR / "s08a_1_tier2_broadband_eazy_screen.csv"
    out[[c for c in csv_cols if c in out.columns]].sort_values(
        ["eazy_cal_p_lt_0p020", "eazy_cal_zmap"], ascending=[False, True]
    ).to_csv(out_csv, index=False)

    queue = build_combined_vis_queue(out)
    queue_pq = S08_DIR / "s08a_1_combined_vis_queue_v1.parquet"
    queue_csv = REC_DIR / "s08a_1_combined_vis_queue.csv"
    queue.to_parquet(queue_pq, index=False)
    q_show = [
        "source_id",
        "stage8a_origin",
        "phot_g_mean_mag",
        "euclid_sersic_re_arcsec",
        "euclid_ellipticity",
        "euclid_gaia_disp_mas",
        "has_legacy_match",
        "eazy_cal_zmap",
        "eazy_cal_zmed",
        "eazy_cal_p_lt_0p020",
        "eazy_cal_p_lt_0p050",
        "dchi2_star_minus_gal",
    ]
    queue[[c for c in q_show if c in queue.columns]].to_csv(queue_csv, index=False)

    print(f"\n=== STAGE 8A-1 TIER 2 BROADBAND EAZY SCREEN (N={len(out)}) ===")
    non_star = out["dchi2_star_minus_gal"] > 0
    print(f"  Star-preferred (dchi2 < 0): {int((~non_star).sum())}")
    print(
        f"  Non-stellar & z_MAP <= 0.085: {int((non_star & (out['eazy_cal_zmap'] <= 0.085)).sum())}"
    )
    print(
        "  Non-stellar & P(z<0.02) >= 0.08: "
        f"{int((non_star & (out['eazy_cal_p_lt_0p020'] >= 0.08)).sum())}"
    )
    print(
        "  Non-stellar & P(z<0.05) >= 0.15: "
        f"{int((non_star & (out['eazy_cal_p_lt_0p050'] >= 0.15)).sum())}"
    )
    print(f"\n=== STAGE 8A-2 COMBINED VIS VERIFICATION QUEUE (N={len(queue)}) ===")
    print(queue["stage8a_origin"].value_counts().to_string())
    print(queue[[c for c in q_show if c in queue.columns]].to_string(index=False))

    record_outputs(
        outputs=[OUT_PQ, out_csv, queue_pq, queue_csv],
        inputs=[IN_S7E_PQ, IN_S7D_PQ, IN_S7F1_PQ, IN_S7F2_PQ, IN_S6D_PQ],
    )


if __name__ == "__main__":
    main()
