"""Phase 9C-2 (Track 2 Flagship): Multi-Survey Enrich, Morphology/Color Screen & Flat-Prior EAZY.

Processes the complete direct Euclid DR1 MER + PHZ lonely-sky compact-spheroid sweep
(``s09c_1_euclid_mer_ce_sweep_v1.parquet``, 1,809.5 deg^2, ``I_E <= 19.5``):
  1. Removes Euclid saturated bright-star halos (``det_quality_flag & 256 != 0``) and reuses the
     cached HEALPix-chunked Gaia DR4 cross-match (``14/14`` chunks) to veto moving Milky Way stars
     (``pm_zero_sig > 3.5`` or ``abs_plx_sig > 3.5``), PHZ-NULL Gaia stars (``p_star > 0.85``),
     and Gaia QSOs (``p_qso > 0.90``) — while retaining ALL non-Gaia Euclid galaxies for 100%
     completeness on diffuse-nucleus cEs.
  2. Fetches ESA Euclid DR1 ``dr1.mer_morphology_wide_survey`` (``sersic_sersic_vis_radius``,
     ``sersic_sersic_vis_index``, ``sersic_sersic_vis_axis_ratio``, ``flux_radius``) AND built-in
     Euclid MER PSF-matched optical ``templfit`` photometry (DECam ``g, r, i, z`` in Euclid-South;
     UNIONS/Pan-STARRS ``g, r, i, z`` in Euclid-North) in fast batched TAP calls (~30s total).
  3. Applies M32-like compact-spheroid morphology cuts (``0.06" <= R_e <= 2.5"``, ``q >= 0.55``,
     ``q >= 0.55``, ``vis_c13 >= 0.25``) and passive + post-starburst optical color cuts
     (``0.30 <= (g - r)_0 <= 1.05``, ``0.15 <= (r - z)_0 <= 0.78``), then cross-matches the clean
     compact-spheroid queue against LSDB DESI DR1 spectroscopy and MAST Pan-STARRS1 DR2 (for North
     ``g, r, i, z, y`` optical coverage).
  4. Runs Stage 6B calibrated flat-prior broadband EAZY + PHOENIX stellar fitting (``gamma = 0.65``)
     on all surviving compact spheroids and shortlists all non-stellar local-Universe cE candidates
     (``z_spec <= 0.035 OR eazy_cal_zmap <= 0.045 OR eazy_cal_p_lt_0p035 >= 0.20``) for Phase 9C-3
     3-D host isolation and 0.1" Euclid VIS 2-D structural modeling.

Outputs:
  - ``~/data/gaia/storage/s09_lonely_ce/s09c_2_eazy_screened_v1.parquet``
  - ``~/data/gaia/storage/s09_lonely_ce/s09c_2_track2_shortlist_v1.parquet``
  - ``records/s09_lonely_ce/s09c_2_eazy_screen_summary.csv``
  - ``records/s09_lonely_ce/s09c_2_track2_shortlist.csv``
"""

from __future__ import annotations

import concurrent.futures
import logging
import sys
import time
from typing import Any

import numpy as np
import pandas as pd

from bubbletea_dr4.access import check_storage_budget, crossmatch_points_to_lsdb
from bubbletea_dr4.config import PROJECT_ROOT, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.euclid import fetch_euclid_morphology_by_ids, query_euclid_tap_sync
from bubbletea_dr4.provenance import record_outputs

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s06_photoz_structure"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s07_allsky_census"))
from run_s06b_eazy_photoz import (  # noqa: E402
    BAND_WL_UM,
    deredden_factor,
    load_manifest,
    pdf_from_lnp,
    run_one_eazy_config,
    summarize_pdf_table,
)
from run_s07f_1_broadband_eazy_screen import (  # noqa: E402
    STAGE6_GAMMA_BROADBAND,
    _query_one_ps1,
    build_eazy_phot_table,
)

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s09c_2_xmatch_eazy")

S09_DIR = STORAGE_DIR / "s09_lonely_ce"
XM_CKPT_DIR = S09_DIR / "s09c_2_xm_chunks"
REC_DIR = RECORDS_DIR / "s09_lonely_ce"

IN_SWEEP_PQ = S09_DIR / "s09c_1_euclid_mer_ce_sweep_v1.parquet"
EUC_OPT_CACHE_PQ = S09_DIR / "s09c_2_euclid_opt_morph_cache_v1.parquet"
DESI_CACHE_PQ = S09_DIR / "s09c_2_desi_xmatch_cache_v1.parquet"
PS1_CACHE_PQ = S09_DIR / "s09c_2_ps1_north_cache_v1.parquet"
EAZY_RES_PQ = S09_DIR / "s09c_2_eazy_res_cache_v1.parquet"
EAZY_NPZ = S09_DIR / "s09c_2_eazy_raw_cache_v1.npz"
OUT_SCREEN_PQ = S09_DIR / "s09c_2_eazy_screened_v1.parquet"
OUT_SHORT_PQ = S09_DIR / "s09c_2_track2_shortlist_v1.parquet"

DESI_COLS = [
    "TARGETID",
    "TARGET_RA",
    "TARGET_DEC",
    "Z",
    "ZWARN",
    "SPECTYPE",
    "SUBTYPE",
    "ZCAT_PRIMARY",
]


def load_cached_gaia_dr4(sweep: pd.DataFrame) -> pd.DataFrame:
    """Merge the 14 cached HEALPix-chunked Gaia DR4 cross-matches and compute PM/plx stats."""
    parts = [pd.read_parquet(p) for p in sorted(XM_CKPT_DIR.glob("gaia_dr4_hp*.parquet"))]
    if not parts:
        raise FileNotFoundError(f"No cached gaia_dr4_hp*.parquet chunks in {XM_CKPT_DIR}")
    xm_g = pd.concat(parts, ignore_index=True)
    xm_g = xm_g.sort_values("_dist_arcsec").drop_duplicates("object_id").reset_index(drop=True)
    xm_g = xm_g.rename(
        columns={
            c: c[:-5]
            for c in xm_g.columns
            if c.endswith("_gaia") and c not in {"ra_gaia", "dec_gaia"}
        }
    )
    ren_g = {
        "source_id": "gaia_source_id",
        "phot_g_mean_mag": "gaia_g_mag",
        "bp_rp": "gaia_bp_rp",
        "parallax": "gaia_parallax",
        "parallax_error": "gaia_parallax_error",
        "pmra": "gaia_pmra",
        "pmra_error": "gaia_pmra_error",
        "pmdec": "gaia_pmdec",
        "pmdec_error": "gaia_pmdec_error",
        "ruwe": "gaia_ruwe",
        "astrometric_excess_noise": "gaia_aen",
        "phot_variable_best_class": "gaia_var_class",
        "classprob_dsc_combmod_galaxy": "gaia_p_gal",
        "classprob_dsc_combmod_quasar": "gaia_p_qso",
        "classprob_dsc_combmod_star": "gaia_p_star",
        "_dist_arcsec": "gaia_sep_arcsec",
    }
    keep_g = ["object_id"] + [c for c in ren_g if c in xm_g.columns]
    xm_g = xm_g[keep_g].rename(columns=ren_g)
    xm_g["gaia_source_id"] = xm_g["gaia_source_id"].astype("Int64").astype(str)

    out = sweep.merge(xm_g, on="object_id", how="left")
    out["has_gaia_match"] = out["gaia_source_id"].notna() & (
        ~out["gaia_source_id"].isin(["", "<NA>", "nan", "None"])
    )
    out["gaia_source_id"] = out["gaia_source_id"].fillna("").astype(str)

    for col in (
        "gaia_g_mag",
        "gaia_bp_rp",
        "gaia_pmra",
        "gaia_pmra_error",
        "gaia_pmdec",
        "gaia_pmdec_error",
        "gaia_parallax",
        "gaia_parallax_error",
        "gaia_ruwe",
        "gaia_aen",
        "gaia_p_gal",
        "gaia_p_qso",
        "gaia_p_star",
    ):
        if col in out.columns:
            out[col] = pd.to_numeric(out[col], errors="coerce").to_numpy(
                dtype=float, na_value=np.nan
            )

    with np.errstate(divide="ignore", invalid="ignore"):
        out["gaia_pm_zero_sig"] = np.sqrt(
            (
                out["gaia_pmra"]
                / np.where(out["gaia_pmra_error"] > 0, out["gaia_pmra_error"], np.nan)
            )
            ** 2
            + (
                out["gaia_pmdec"]
                / np.where(out["gaia_pmdec_error"] > 0, out["gaia_pmdec_error"], np.nan)
            )
            ** 2
        )
        out["gaia_abs_plx_sig"] = np.abs(out["gaia_parallax"]) / np.where(
            out["gaia_parallax_error"] > 0, out["gaia_parallax_error"], np.nan
        )

    out["source_id"] = np.where(
        out["has_gaia_match"],
        out["gaia_source_id"],
        "EUC_" + out["object_id"].astype(str),
    )
    return out


def fetch_euclid_optical_and_morph(oids: list[int]) -> pd.DataFrame:
    """Fetch built-in Euclid DR1 MER optical templfit fluxes + dr1.mer_morphology via ESA TAP."""
    if EUC_OPT_CACHE_PQ.exists():
        cached = pd.read_parquet(EUC_OPT_CACHE_PQ)
        cached["object_id"] = cached["object_id"].astype("int64")
        if len(cached) >= len(oids) - 5:
            logger.info(
                "Loaded cached Euclid MER optical + morphology table (%d rows).", len(cached)
            )
            return cached

    clean_ids = sorted({int(x) for x in oids})
    logger.info(
        "Fetching Euclid DR1 MER optical templfit + morphology for %d objects...", len(clean_ids)
    )
    t0 = time.time()

    # 1. Optical templfit photometry from dr1.mer_catalogue_wide_survey in batches of 500
    opt_cols = [
        "object_id",
        "flux_g_ext_decam_templfit",
        "fluxerr_g_ext_decam_templfit",
        "flux_r_ext_decam_templfit",
        "fluxerr_r_ext_decam_templfit",
        "flux_i_ext_decam_templfit",
        "fluxerr_i_ext_decam_templfit",
        "flux_z_ext_decam_templfit",
        "fluxerr_z_ext_decam_templfit",
        "flux_g_ext_hsc_templfit",
        "fluxerr_g_ext_hsc_templfit",
        "flux_r_ext_megacam_templfit",
        "fluxerr_r_ext_megacam_templfit",
        "flux_i_ext_panstarrs_templfit",
        "fluxerr_i_ext_panstarrs_templfit",
        "flux_z_ext_panstarrs_templfit",
        "fluxerr_z_ext_panstarrs_templfit",
    ]
    batches = [clean_ids[i : i + 500] for i in range(0, len(clean_ids), 500)]

    def _fetch_opt_batch(batch: list[int]) -> pd.DataFrame:
        adql = (
            f"SELECT {', '.join(opt_cols)} FROM dr1.mer_catalogue_wide_survey "
            f"WHERE object_id IN ({', '.join(str(x) for x in batch)})"
        )
        return query_euclid_tap_sync(adql, timeout_sec=90)

    opt_parts: list[pd.DataFrame] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for idx, df_b in enumerate(ex.map(_fetch_opt_batch, batches), start=1):
            if not df_b.empty:
                opt_parts.append(df_b)
            if idx % 5 == 0 or idx == len(batches):
                logger.info(
                    "  MER optical batch %d/%d done (%.1fs)", idx, len(batches), time.time() - t0
                )
    opt_df = pd.concat(opt_parts, ignore_index=True).drop_duplicates("object_id")
    opt_df["object_id"] = opt_df["object_id"].astype("int64")

    # 2. Euclid DR1 morphology (sersic_sersic_vis_radius, index, axis_ratio, flux_radius)
    morph_df = fetch_euclid_morphology_by_ids(
        [str(x) for x in clean_ids],
        batch_size=600,
        cache_path=S09_DIR / "s09c_2_euclid_morph_raw.parquet",
    )
    morph_df["object_id"] = morph_df["euclid_object_id"].astype("int64")
    morph_df = morph_df.drop(columns=["euclid_object_id"])

    out = opt_df.merge(morph_df, on="object_id", how="left")
    out.to_parquet(EUC_OPT_CACHE_PQ, index=False)
    logger.info("Saved Euclid optical + morphology (%d rows) in %.1fs.", len(out), time.time() - t0)
    return out


def derive_decam_and_optical_colors(df: pd.DataFrame) -> pd.DataFrame:
    """Convert MW-dereddened Euclid MER DECam templfit uJy fluxes to ls_*_ab columns for EAZY."""
    ebv = df["ebv_sf11_med"].fillna(0.02).to_numpy(dtype=float)
    for b in ("g", "r", "i", "z"):
        fl = pd.to_numeric(df[f"flux_{b}_ext_decam_templfit"], errors="coerce").to_numpy(
            dtype=float, na_value=np.nan
        )
        er = pd.to_numeric(df[f"fluxerr_{b}_ext_decam_templfit"], errors="coerce").to_numpy(
            dtype=float, na_value=np.nan
        )
        fac = np.array([deredden_factor(BAND_WL_UM[f"decam_{b}"], float(e)) for e in ebv])
        f_corr = np.where(fl > 0, fl * fac, np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            df[f"ls_{b}_ab"] = np.where(f_corr > 0, 23.9 - 2.5 * np.log10(f_corr), np.nan)
            df[f"ls_{b}_snr"] = np.where((fl > 0) & (er > 0), fl / er, np.nan)

    df["has_legacy_match"] = df["ls_r_ab"].notna() & df["ls_g_ab"].notna()
    df["ls_g_minus_r"] = df["ls_g_ab"] - df["ls_r_ab"]
    df["ls_r_minus_z"] = df["ls_r_ab"] - df["ls_z_ab"]
    # Also compute North r - z from MegaCam r / Pan-STARRS z if DECam absent
    fl_rn = pd.to_numeric(df["flux_r_ext_megacam_templfit"], errors="coerce").to_numpy(
        dtype=float, na_value=np.nan
    )
    fl_zn = pd.to_numeric(df["flux_z_ext_panstarrs_templfit"], errors="coerce").to_numpy(
        dtype=float, na_value=np.nan
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        df["north_r_minus_z_obs"] = np.where(
            (fl_rn > 0) & (fl_zn > 0), -2.5 * np.log10(fl_rn / fl_zn), np.nan
        )
    return df


def crossmatch_desi_small(df: pd.DataFrame) -> pd.DataFrame:
    """Fast LSDB DESI DR1 cross-match on the compact-spheroid pre-EAZY pool."""
    if DESI_CACHE_PQ.exists():
        cached = pd.read_parquet(DESI_CACHE_PQ)
        if "object_id" in cached.columns:
            cached["object_id"] = cached["object_id"].astype("int64")
            logger.info("Loaded cached DESI DR1 matches (%d rows).", len(cached))
            return cached
    pts = df[["object_id", "ra", "dec"]].copy()
    logger.info("Cross-matching %d compact spheroids against LSDB DESI DR1 zcat...", len(pts))
    xm = crossmatch_points_to_lsdb(
        pts, "desi_dr1_zcat", columns=DESI_COLS, radius_arcsec=2.0, suffixes=("", "_desi")
    )
    if not xm.empty:
        xm = xm.rename(columns={c: c[:-5] for c in xm.columns if c.endswith("_desi")})
        xm = xm[xm["ZCAT_PRIMARY"].astype(bool)].copy()
        xm = xm.sort_values("_dist_arcsec").drop_duplicates("object_id").reset_index(drop=True)
        xm = xm[
            ["object_id", "TARGETID", "Z", "ZWARN", "SPECTYPE", "SUBTYPE", "_dist_arcsec"]
        ].rename(
            columns={
                "TARGETID": "desi_targetid",
                "Z": "desi_z",
                "ZWARN": "desi_zwarn",
                "SPECTYPE": "desi_spectype",
                "SUBTYPE": "desi_subtype",
                "_dist_arcsec": "desi_sep_arcsec",
            }
        )
    else:
        xm = pd.DataFrame(
            columns=["object_id", "desi_targetid", "desi_z", "desi_zwarn", "desi_spectype"]
        )
    xm.to_parquet(DESI_CACHE_PQ, index=False)
    logger.info("  DESI DR1 matched %d / %d compact spheroids.", len(xm), len(pts))
    return xm


def fetch_ps1_north(north_df: pd.DataFrame) -> pd.DataFrame:
    """Query MAST Pan-STARRS1 DR2 photometry for Euclid-North compact spheroids."""
    if north_df.empty:
        return pd.DataFrame(columns=["source_id"])
    if PS1_CACHE_PQ.exists():
        cached = pd.read_parquet(PS1_CACHE_PQ)
        cached["source_id"] = cached["source_id"].astype(str)
        if set(north_df["source_id"].astype(str)).issubset(set(cached["source_id"])):
            logger.info("Reused cached PS1 photometry for %d Euclid-North objects.", len(north_df))
            return cached
    tasks = [(str(r.source_id), float(r.ra), float(r.dec)) for r in north_df.itertuples()]
    logger.info(
        "Querying MAST Pan-STARRS1 DR2 for %d Euclid-North compact spheroids...", len(tasks)
    )
    rows: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for idx, res in enumerate(ex.map(_query_one_ps1, tasks), start=1):
            rows.append(res)
            if idx % 200 == 0 or idx == len(tasks):
                logger.info("  PS1 [%d/%d] queried", idx, len(tasks))
    ps = pd.DataFrame(rows)
    ps.to_parquet(PS1_CACHE_PQ, index=False)
    return ps


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    t_all = time.time()

    sweep_raw = pd.read_parquet(IN_SWEEP_PQ)
    n_raw = len(sweep_raw)
    dq = sweep_raw["det_quality_flag"].fillna(0).astype(int)
    unsat = sweep_raw[(dq & 256) == 0].copy()
    sub = (
        unsat[
            unsat["phz_median"].isna() | (unsat["phz_median"] <= 0.12) | (unsat["ie_mag"] <= 16.5)
        ]
        .copy()
        .reset_index(drop=True)
    )

    # 1. Merge cached Gaia DR4 and veto moving stars, PHZ-NULL stars, and Gaia QSOs
    df = load_cached_gaia_dr4(sub)
    has_g = df["has_gaia_match"].astype(bool)
    is_moving = has_g & ((df["gaia_pm_zero_sig"] > 3.5) | (df["gaia_abs_plx_sig"] > 3.5))
    is_phz_null_star = df["phz_median"].isna() & has_g & (df["gaia_p_star"].fillna(0.0) > 0.85)
    is_qso = has_g & (
        (df["gaia_p_qso"].fillna(0.0) > 0.90)
        | df["gaia_var_class"].fillna("").astype(str).str.upper().str.contains("AGN|QSO")
    )
    d1 = df[(~is_moving) & (~is_phz_null_star) & (~is_qso)].copy().reset_index(drop=True)

    funnel: list[dict[str, Any]] = [
        {"step": "0a_euclid_mer_lonely_sweep_raw_ie_le_19p5", "n_rows": n_raw},
        {"step": "0b_after_saturated_star_bit256_removal", "n_rows": len(unsat)},
        {"step": "0c_after_phz_le_0p12_or_null_or_ie_le_16p5", "n_rows": len(sub)},
        {"step": "1_after_gaia_dr4_star_pm_and_qso_veto", "n_rows": len(d1)},
    ]
    logger.info("Clean non-star galaxy pool entering Euclid TAP opt+morph fetch: %d", len(d1))

    # 2. Fetch Euclid built-in optical templfit + official dr1.mer_morphology_wide_survey
    euc_om = fetch_euclid_optical_and_morph(d1["object_id"].tolist())
    d1 = d1.merge(euc_om, on="object_id", how="left")
    d1 = derive_decam_and_optical_colors(d1)

    # 3. Official Euclid VIS Sersic compactness & roundness cut for M32-like cEs:
    #    - Resolved: sersic_sersic_vis_radius >= 0.06" (kills residual point stars / binaries!)
    #    - Compact: sersic_sersic_vis_radius <= 2.5" (or bright I_E <= 16.5)
    #    - Spheroidal: sersic_sersic_vis_axis_ratio >= 0.55 (or missing -> ellipticity <= 0.35)
    re_vis = pd.to_numeric(d1["sersic_sersic_vis_radius"], errors="coerce")
    q_vis = pd.to_numeric(d1["sersic_sersic_vis_axis_ratio"], errors="coerce")
    is_ce_morph = (
        (re_vis.isna() | ((re_vis >= 0.06) & ((re_vis <= 2.5) | (d1["ie_mag"] <= 16.5))))
        & (q_vis.isna() | (q_vis >= 0.55))
        & (d1["vis_c13"] >= 0.25)
    )
    d2 = d1[is_ce_morph].copy().reset_index(drop=True)
    funnel.append({"step": "2_after_euclid_vis_sersic_compact_spheroid_cut", "n_rows": len(d2)})

    # 4. Passive + Post-Starburst optical color cut (South DECam g-r & r-z; North r-z)
    has_decam = d2["has_legacy_match"].astype(bool)
    ok_south = (~has_decam) | (
        d2["ls_g_minus_r"].between(0.30, 1.05)
        & (d2["ls_r_minus_z"].isna() | d2["ls_r_minus_z"].between(0.15, 0.78))
    )
    ok_north = has_decam | (
        d2["north_r_minus_z_obs"].isna() | d2["north_r_minus_z_obs"].between(0.10, 0.90)
    )
    d3 = d2[ok_south & ok_north].copy().reset_index(drop=True)
    funnel.append({"step": "3_after_passive_psb_optical_color_cut", "n_rows": len(d3)})

    # 5. Exclude faint PHZ-missing artifacts lacking optical coverage (I_E > 17.5)
    has_opt_any = (
        d3["has_legacy_match"].astype(bool)
        | d3["north_r_minus_z_obs"].notna()
        | (d3["ie_mag"] <= 17.5)
    )
    d3 = d3[has_opt_any | d3["phz_median"].notna()].copy().reset_index(drop=True)
    funnel.append({"step": "4_after_optical_or_phz_coverage_check", "n_rows": len(d3)})

    # 6. Cross-match surviving compact spheroids against DESI DR1 spectroscopy
    xm_d = crossmatch_desi_small(d3)
    d3 = d3.merge(xm_d, on="object_id", how="left")
    d3["has_desi_match"] = d3["desi_z"].notna()
    has_d_ok = d3["has_desi_match"].astype(bool) & (d3["desi_zwarn"].fillna(99) == 0)
    is_desi_bad = has_d_ok & (
        d3["desi_spectype"].isin(["STAR", "QSO"])
        | ((d3["desi_spectype"] == "GALAXY") & (d3["desi_z"] > 0.045))
    )
    d4 = d3[~is_desi_bad].copy().reset_index(drop=True)
    d4["is_desi_lowz_gal"] = (
        d4["has_desi_match"].astype(bool)
        & (d4["desi_zwarn"].fillna(99) == 0)
        & (d4["desi_spectype"] == "GALAXY")
        & (d4["desi_z"] <= 0.045)
    )
    funnel.append({"step": "5_after_desi_dr1_spec_veto", "n_rows": len(d4)})

    # 7. Query MAST Pan-STARRS1 DR2 for Euclid-North candidates lacking DECam optical photometry
    north_sub = d4[~d4["has_legacy_match"].astype(bool)].copy()
    if len(north_sub) > 1500:
        keep_n = (
            d4["has_legacy_match"].astype(bool)
            | d4["is_desi_lowz_gal"]
            | (d4["ie_mag"] <= 18.0)
            | (d4["phz_median"].fillna(9.0) <= 0.08)
        )
        d4 = d4[keep_n].copy().reset_index(drop=True)
        north_sub = d4[~d4["has_legacy_match"].astype(bool)].copy()
        funnel.append({"step": "5b_north_ps1_queue_phz_le_0p08", "n_rows": len(d4)})

    if not north_sub.empty:
        ps1_df = fetch_ps1_north(north_sub)
        d4 = d4.merge(ps1_df, on="source_id", how="left")
        has_ps1 = (
            (~d4["has_legacy_match"].astype(bool))
            & d4["f_ps1_g_ujy"].notna()
            & d4["f_ps1_r_ujy"].notna()
        )
        with np.errstate(divide="ignore", invalid="ignore"):
            ps1_gr = -2.5 * np.log10(d4["f_ps1_g_ujy"] / d4["f_ps1_r_ujy"])
            ps1_rz = -2.5 * np.log10(d4["f_ps1_r_ujy"] / d4["f_ps1_z_ujy"])
        d4["ps1_g_minus_r"] = ps1_gr
        d4["ps1_r_minus_z"] = ps1_rz
        ok_ps1 = (~has_ps1) | (
            ps1_gr.between(0.25, 1.10) & (ps1_rz.isna() | ps1_rz.between(0.10, 0.85))
        )
        d4 = d4[ok_ps1 | d4["is_desi_lowz_gal"]].copy().reset_index(drop=True)
        funnel.append({"step": "6_after_ps1_north_passive_psb_color_cut", "n_rows": len(d4)})

    # Require at least one optical survey (DECam or PS1) so EAZY has full 0.45-1.8 um leverage
    has_opt_eazy = d4["has_legacy_match"].astype(bool) | (
        d4["f_ps1_r_ujy"].notna() if "f_ps1_r_ujy" in d4.columns else False
    )
    pool = d4[has_opt_eazy | d4["is_desi_lowz_gal"]].copy().reset_index(drop=True)
    funnel.append({"step": "7_entering_broadband_flat_prior_eazy", "n_rows": len(pool)})
    logger.info(
        "Entering calibrated broadband EAZY + PHOENIX: %d cands "
        "(%d DECam-South, %d PS1-North, %d DESI low-z)",
        len(pool),
        int(pool["has_legacy_match"].sum()),
        int((~pool["has_legacy_match"]).sum()),
        int(pool["is_desi_lowz_gal"].sum()),
    )

    # 8. Calibrated flat-prior broadband EAZY + PHOENIX (gamma = 0.65)
    manifest = load_manifest()
    phot_df, band_to_fid, use_bands = build_eazy_phot_table(pool, manifest)

    if (
        EAZY_RES_PQ.exists()
        and EAZY_NPZ.exists()
        and len(pd.read_parquet(EAZY_RES_PQ)) == len(phot_df)
    ):
        res_df = pd.read_parquet(EAZY_RES_PQ)
        npz = np.load(EAZY_NPZ)
        zgrid, lnp_clean = npz["zgrid"], npz["lnp_clean"]
    else:
        res_df, zgrid, lnp_clean, _, _ = run_one_eazy_config(
            "s09c_2_ce_broadband_flat",
            phot_df,
            use_bands,
            band_to_fid,
            apply_prior=False,
            run_phoenix=True,
        )
        res_df.to_parquet(EAZY_RES_PQ, index=False)
        np.savez_compressed(EAZY_NPZ, zgrid=zgrid, lnp_clean=lnp_clean)

    cal_df = summarize_pdf_table(
        phot_df[["source_id", "z_spec"]].copy(),
        zgrid,
        lnp_clean,
        gamma=STAGE6_GAMMA_BROADBAND,
        prefix="eazy_cal",
    ).drop(columns=["z_spec"])

    pz_all = pdf_from_lnp(zgrid, lnp_clean, gamma=STAGE6_GAMMA_BROADBAND)
    m35, m45 = zgrid <= 0.035, zgrid <= 0.045
    cal_df["eazy_cal_p_lt_0p035"] = np.trapezoid(pz_all[:, m35], zgrid[m35], axis=1)
    cal_df["eazy_cal_p_lt_0p045"] = np.trapezoid(pz_all[:, m45], zgrid[m45], axis=1)

    res_df["source_id"] = res_df["source_id"].astype(str)
    cal_df["source_id"] = cal_df["source_id"].astype(str)
    eazy_keep = [
        "source_id",
        "z_phot",
        "chi2_gal",
        "chi2_star",
        "dchi2_star_minus_gal",
        "best_star_model",
        "n_bands",
    ]
    screened = pool.merge(
        res_df[[c for c in eazy_keep if c in res_df.columns]], on="source_id", how="left"
    )
    screened = screened.merge(cal_df, on="source_id", how="left")

    z_est = np.where(
        screened["is_desi_lowz_gal"].astype(bool),
        screened["desi_z"].to_numpy(dtype=float),
        np.clip(screened["eazy_cal_zmed"].fillna(0.05).to_numpy(dtype=float), 0.002, 1.0),
    )
    d_mpc = z_est * 299792.458 / 70.0
    screened["z_best_est"] = z_est
    screened["d_mpc_est"] = d_mpc
    screened["mie_abs_est"] = screened["ie_mag"] - 5.0 * np.log10(np.maximum(d_mpc, 1.0)) - 25.0
    re_use_arc = pd.to_numeric(screened["sersic_sersic_vis_radius"], errors="coerce").fillna(
        screened["semimajor_axis"] * 0.1
    )
    screened["re_pc_est"] = re_use_arc * (np.pi / 648000.0) * d_mpc * 1e6
    screened.to_parquet(OUT_SCREEN_PQ, index=False)

    # Shortlist non-stellar local-Universe cE candidates for Phase 9C-3 3-D isolation + VIS 2-D
    non_star = screened["is_desi_lowz_gal"].astype(bool) | (
        screened["dchi2_star_minus_gal"].fillna(-99.0) > 2.0
    )
    lowz_hit = (
        screened["is_desi_lowz_gal"].astype(bool)
        | (screened["eazy_cal_zmap"].fillna(9.0) <= 0.045)
        | (screened["eazy_cal_p_lt_0p035"].fillna(0.0) >= 0.20)
    )
    ce_box = screened["mie_abs_est"].between(-20.2, -13.5) & screened["re_pc_est"].between(
        40.0, 900.0
    )
    short = screened[non_star & lowz_hit & ce_box].copy()
    short = short.sort_values(
        ["is_desi_lowz_gal", "eazy_cal_p_lt_0p035", "ie_mag"],
        ascending=[False, False, True],
    ).reset_index(drop=True)
    short.to_parquet(OUT_SHORT_PQ, index=False)

    funnel.extend(
        [
            {"step": "8_non_star_lowz_eazy_ce_shortlist", "n_rows": len(short)},
            {
                "step": "8a_shortlist_with_gaia_dr4_match",
                "n_rows": int(short["has_gaia_match"].sum()),
            },
            {
                "step": "8b_shortlist_euclid_only_no_gaia",
                "n_rows": int((~short["has_gaia_match"]).sum()),
            },
            {
                "step": "8c_shortlist_desi_spec_z_le_0p045",
                "n_rows": int(short["is_desi_lowz_gal"].sum()),
            },
            {"step": "elapsed_min", "n_rows": round((time.time() - t_all) / 60.0, 2)},
        ]
    )
    sum_csv = REC_DIR / "s09c_2_eazy_screen_summary.csv"
    pd.DataFrame(funnel).to_csv(sum_csv, index=False)

    short_cols = [
        "source_id",
        "object_id",
        "tile_index",
        "ra",
        "dec",
        "ie_mag",
        "ye_minus_he",
        "sersic_sersic_vis_radius",
        "sersic_sersic_vis_index",
        "sersic_sersic_vis_axis_ratio",
        "has_gaia_match",
        "gaia_g_mag",
        "has_legacy_match",
        "ls_g_minus_r",
        "ls_r_minus_z",
        "is_desi_lowz_gal",
        "desi_z",
        "phz_median",
        "eazy_cal_zmap",
        "eazy_cal_zmed",
        "eazy_cal_p_lt_0p035",
        "dchi2_star_minus_gal",
        "mie_abs_est",
        "re_pc_est",
    ]
    short_csv = REC_DIR / "s09c_2_track2_shortlist.csv"
    short[[c for c in short_cols if c in short.columns]].to_csv(short_csv, index=False)

    print("\n=== PHASE 9C-2 TRACK 2 ENRICHMENT & BROADBAND EAZY FUNNEL ===")
    print(pd.DataFrame(funnel).to_string(index=False))
    print(f"\nTop 25 Track 2 shortlist candidates (out of {len(short)}):")
    disp = [
        c
        for c in (
            "source_id",
            "object_id",
            "ie_mag",
            "has_gaia_match",
            "is_desi_lowz_gal",
            "desi_z",
            "sersic_sersic_vis_radius",
            "sersic_sersic_vis_axis_ratio",
            "ls_g_minus_r",
            "eazy_cal_zmap",
            "eazy_cal_p_lt_0p035",
            "dchi2_star_minus_gal",
            "mie_abs_est",
            "re_pc_est",
        )
        if c in short.columns
    ]
    print(short[disp].head(25).to_string(index=False))

    record_outputs(outputs=[OUT_SCREEN_PQ, OUT_SHORT_PQ, sum_csv, short_csv], inputs=[IN_SWEEP_PQ])


if __name__ == "__main__":
    main()
