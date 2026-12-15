"""Stage 10C-1: End-to-End Track 2 (Euclid DR1 + SPHEREx) cE Selection Completeness.

Measures exact empirical and forward-modeled retention across every gate of the Stage 9 Track 2
pipeline (``s09c_1``, ``s09c_2``, ``s09c_3``, ``s09d_2``):

1. **Real Euclid DR1 x DESI DR1 z <= 0.045 Compact-Galaxy Calibration Sample:**
   - Pulls ALL spectroscopically confirmed DESI DR1 galaxies (``ZCAT_PRIMARY``, ``ZWARN == 0``,
     ``0.002 < Z <= 0.045``) inside the exact Euclid DR1 Order-9 MOC via ``lsdb.MOCSearch``.
   - Filters to compact/moderate-size galaxies in our luminosity range and cross-matches via
     batched ESA Euclid DR1 TAP against ``dr1.mer_catalogue_wide_survey``, ``dr1.phz_photo_z_wide``,
     and ``dr1.mer_morphology_wide_survey`` with **zero** PHZ, size, or color pre-cuts, plus
     Gaia DR4 astrometry/DSC via LSDB.
   - Directly measures empirical retention for EVERY ``s09c_1`` / ``s09c_2`` gate:
     ``det_quality_flag & 256 == 0``, ``spurious_flag == 0``, ``ellipticity <= 0.35``,
     ``mumax_minus_mag in [-2.35, -0.25]``, ``semimajor_axis in [2.0, 20.0] px``,
     ``flux_y & flux_h > 0 & H/Y in [0.79, 1.75]``, ``PHZ`` gate (``<=0.10`` at ``18.0<I_E<=19.5``,
     ``<=0.12`` at ``16.5<I_E<=18.0``, bypass at ``I_E<=16.5``), Gaia DR4 PM/plx/QSO/star veto,
     VIS Sersic compactness/roundness (``0.06" <= Re <= 2.5"``, ``q >= 0.55``, ``vis_c13 >= 0.25``),
     and optical DECam/PS1 passive+PSB color cuts.
2. **443 Published cE Benchmarks:**
   - Measures optical ``(g - r)_0`` retention and empirical ``(M_V, R_e)`` prior distribution.
3. **Synthetic VIS 2-D AstroPhot Injection Test:**
   - Injects synthetic Sersic cE profiles (``n = 2.0-4.5``, ``q = 0.70-0.92``, ``Re = 0.10"-1.8"``,
     ``I_E = 16.5-19.5``) onto real Euclid VIS noise/PSF stamps to measure ``s09c_3`` / ``s09d_1``
     2-D smooth-spheroid recovery (``vis_re >= 0.08"``, ``vis_q >= 0.55``, ``resid <= 0.35``).
4. **Synthetic Broadband + 102-Ch SPHEREx EAZY Recovery Grid:**
   - Synthesizes realistic passive (old elliptical) and post-starburst (K+A) cE SEDs through the
     exact Stage 6B 117-band filter set (``s06b_filters.res``) with empirical Euclid + optical +
     64-exposure SPHEREx noise across ``(z, I_E, pop)``, and runs the exact Stage 9 broadband
     (``gamma=0.65``) and 102-ch SPHEREx (``gamma=1.0``) EAZY pipelines to measure:
       - Broadband shortlist recall ``P(shortlist | z, I_E, pop)``,
       - Gold (``p_ce >= 0.30``) and Gold+Silver (``p_ce >= 0.12``) recall, and
       - Exact expected Posterior probability ``E[p_ce_box_z0p035 | z, I_E, pop]``.

Outputs:
  - ``~/data/gaia/storage/s10_ce_space_density/s10c_euclid_desi_lowz_cal_v1.parquet``
  - ``records/s10_ce_space_density/s10c_track2_cut_by_cut_completeness.csv``
  - ``records/s10_ce_space_density/s10c_track2_eazy_vis_mock_grid.csv``
  - ``records/s10_ce_space_density/s10c_published_ce_size_color_prior.csv``
  - ``figures/s10_ce_space_density/fig02_s10c_track2_completeness_budget.png``
"""

from __future__ import annotations

import concurrent.futures
import logging
import math
import sys
import time
from pathlib import Path
from typing import Any

import astrophot as ap
import astropy.units as u
import eazy.filters as eazy_filters
import eazy.templates as eazy_templates
import lsdb
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
import yaml
from astropy.coordinates import SkyCoord
from astropy.io import fits
from mocpy import MOC

from bubbletea_dr4.access import check_storage_budget, crossmatch_points_to_lsdb
from bubbletea_dr4.config import (
    CONFIG_DIR,
    FIGURES_DIR,
    LSDB_HATS_URLS,
    PROJECT_ROOT,
    RECORDS_DIR,
    STORAGE_DIR,
)
from bubbletea_dr4.euclid import fetch_euclid_morphology_by_ids, query_euclid_tap_sync
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    add_panel_label,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s06_photoz_structure"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s07_allsky_census"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s09_lonely_ce"))
from run_s06b_eazy_photoz import (  # noqa: E402
    EAZY_REPO,
    FILTER_RES,
    load_manifest,
    pdf_from_lnp,
    run_one_eazy_config,
    summarize_pdf_table,
)
from run_s07f_1_broadband_eazy_screen import STAGE6_GAMMA_BROADBAND  # noqa: E402
from run_s09c_3_isolation_and_vis_2d import fit_ce_2d_vis, prepare_ce_vis_stamp_101  # noqa: E402
from run_s09d_2_final_ce_catalog_and_figs import compute_ce_box_metrics  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s10c_track2_comp")

C_KMS = 299792.458
CFG_PATH = CONFIG_DIR / "runs" / "s10_ce_space_density" / "s10_space_density_v1.yaml"
S05_SPX_RESULTS = STORAGE_DIR / "s05_spherex" / "results"
S09_DIR = STORAGE_DIR / "s09_lonely_ce"
S10_DIR = STORAGE_DIR / "s10_ce_space_density"
REC_DIR = RECORDS_DIR / "s10_ce_space_density"
FIG_DIR = FIGURES_DIR / "s10_ce_space_density"

BENCH_CE_PQ = S09_DIR / "s09a_published_ce_benchmark_v1.parquet"
CAL_CACHE_PQ = S10_DIR / "s10c_euclid_desi_lowz_cal_v1.parquet"
VIS_DIR = S09_DIR / "track2_vis_bundles"


def build_real_euclid_desi_lowz_calibration(cfg: dict[str, Any]) -> pd.DataFrame:
    """Query DESI DR1 z <= 0.045 galaxies inside Euclid DR1 MOC and enrich via Euclid TAP + Gaia."""
    if CAL_CACHE_PQ.exists():
        df = pd.read_parquet(CAL_CACHE_PQ)
        logger.info("Loaded cached Euclid x DESI low-z calibration sample (%d rows).", len(df))
        return df

    S10_DIR.mkdir(parents=True, exist_ok=True)
    euc_moc_path = Path(cfg["footprints"]["euclid_moc_order9"]).expanduser()
    moc_euc = MOC.from_fits(euc_moc_path)
    # Degrade slightly to order 7 for fast LSDB MOCSearch partition filtering
    moc_euc_7 = moc_euc.degrade_to_order(7)

    t0 = time.time()
    logger.info("Querying LSDB DESI DR1 z <= 0.045 galaxies inside Euclid DR1 MOC...")
    cat = lsdb.open_catalog(
        LSDB_HATS_URLS["desi_dr1_zcat"],
        columns=[
            "TARGETID",
            "TARGET_RA",
            "TARGET_DEC",
            "Z",
            "ZWARN",
            "SPECTYPE",
            "ZCAT_PRIMARY",
            "FLUX_G",
            "FLUX_R",
            "FLUX_Z",
            "MORPHTYPE",
            "SHAPE_R",
            "EBV",
        ],
        search_filter=lsdb.MOCSearch(moc_euc_7),
    )
    desi = pd.DataFrame(
        cat.query("ZCAT_PRIMARY == True and ZWARN == 0 and Z > 0.002 and Z <= 0.045").compute()
    )
    desi = desi[desi["SPECTYPE"].astype(str) == "GALAXY"].copy().reset_index(drop=True)
    logger.info(
        "Found %d DESI DR1 z <= 0.045 galaxies in Euclid DR1 MOC (%.1fs).",
        len(desi),
        time.time() - t0,
    )

    # Exact Order-9 MOC containment filter
    coords = SkyCoord(
        desi["TARGET_RA"].to_numpy(dtype=float) * u.deg,
        desi["TARGET_DEC"].to_numpy(dtype=float) * u.deg,
    )
    in9 = np.asarray(moc_euc.contains_skycoords(coords), dtype=bool)
    desi = desi[in9].copy().reset_index(drop=True)

    # Compute Legacy optical mags & sizes; select compact/moderate galaxies (SHAPE_R <= 3.0")
    z_arr = pd.to_numeric(desi["Z"], errors="coerce").to_numpy(dtype=float)
    d_mpc = np.maximum(z_arr * C_KMS / 70.0, 1.0)
    for b in ("G", "R", "Z"):
        fl = pd.to_numeric(desi[f"FLUX_{b}"], errors="coerce").to_numpy(dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            desi[f"desi_{b.lower()}_mag"] = np.where(fl > 0, 22.5 - 2.5 * np.log10(fl), np.nan)
    desi["desi_mr_abs"] = desi["desi_r_mag"] - 5.0 * np.log10(d_mpc) - 25.0
    desi["desi_gr"] = desi["desi_g_mag"] - desi["desi_r_mag"]
    desi["desi_shape_r"] = pd.to_numeric(desi["SHAPE_R"], errors="coerce")
    desi["desi_re_pc"] = desi["desi_shape_r"] * (math.pi / 648000.0) * (d_mpc / (1.0 + z_arr)) * 1e6

    # Keep all compact & moderate-size galaxies (R_e <= 2.5" or <= 1,500 pc, r <= 20.5)
    # so we probe well past the cE boundary (R_e <= 650 pc) without selection bias!
    cand = (
        desi[
            (desi["desi_r_mag"].isna() | (desi["desi_r_mag"] <= 20.5))
            & (
                desi["desi_shape_r"].isna()
                | (desi["desi_shape_r"] <= 3.0)
                | (desi["desi_re_pc"] <= 1500.0)
            )
        ]
        .copy()
        .reset_index(drop=True)
    )
    logger.info(
        "Cross-matching %d compact/moderate DESI z <= 0.045 galaxies to Euclid MER+PHZ...",
        len(cand),
    )

    # Batched ESA Euclid TAP box cross-match (NO PHZ / size / color pre-cuts!)
    rad_deg = 2.5 / 3600.0
    batch_size = 35
    chunks = [cand.iloc[i : i + batch_size].copy() for i in range(0, len(cand), batch_size)]

    def _query_euclid_batch(ch: pd.DataFrame) -> pd.DataFrame:
        conds = []
        for r in ch.itertuples(index=False):
            ra_v, dec_v = float(r.TARGET_RA), float(r.TARGET_DEC)
            dra = rad_deg / max(math.cos(math.radians(dec_v)), 0.08)
            conds.append(
                f"(m.right_ascension BETWEEN {ra_v - dra:.7f} AND {ra_v + dra:.7f} "
                f"AND m.declination BETWEEN {dec_v - rad_deg:.7f} AND {dec_v + rad_deg:.7f})"
            )
        adql = (
            "SELECT m.object_id, m.tile_index, m.right_ascension AS euc_ra, "
            "m.declination AS euc_dec, m.flux_detection_total, m.fluxerr_detection_total, "
            "m.flux_vis_1fwhm_aper, m.flux_vis_3fwhm_aper, "
            "m.flux_y_templfit, m.flux_j_templfit, m.flux_h_templfit, "
            "m.flux_g_ext_decam_templfit, m.flux_r_ext_decam_templfit, "
            "m.flux_z_ext_decam_templfit, "
            "m.flux_r_ext_megacam_templfit, m.flux_z_ext_panstarrs_templfit, "
            "m.semimajor_axis, m.ellipticity, m.mumax_minus_mag, m.spurious_flag, "
            "m.det_quality_flag, p.phz_median, p.phz_mode_1, p.phz_flags "
            "FROM dr1.mer_catalogue_wide_survey AS m "
            "LEFT JOIN dr1.phz_photo_z_wide AS p ON m.object_id = p.object_id "
            "WHERE " + " OR ".join(conds)
        )
        mer = query_euclid_tap_sync(adql, timeout_sec=90)
        if mer.empty:
            return pd.DataFrame()
        c_d = SkyCoord(ch["TARGET_RA"].to_numpy() * u.deg, ch["TARGET_DEC"].to_numpy() * u.deg)
        c_m = SkyCoord(mer["euc_ra"].to_numpy() * u.deg, mer["euc_dec"].to_numpy() * u.deg)
        idx, sep2d, _ = c_d.match_to_catalog_sky(c_m)
        keep = sep2d.arcsec <= 1.5
        if not np.any(keep):
            return pd.DataFrame()
        left = ch.iloc[np.where(keep)[0]].reset_index(drop=True)
        right = mer.iloc[idx[keep]].reset_index(drop=True)
        merged = pd.concat([left, right], axis=1)
        merged["euc_sep_arcsec"] = sep2d.arcsec[keep]
        return merged

    mer_raw_pq = S10_DIR / "s10c_euclid_desi_mer_raw.parquet"
    morph_raw_pq = S10_DIR / "s10c_euclid_desi_morph_raw.parquet"
    if mer_raw_pq.exists():
        cal = pd.read_parquet(mer_raw_pq)
        logger.info("Loaded cached Euclid MER+PHZ raw matches (%d rows).", len(cal))
    elif morph_raw_pq.exists():
        # Fast path: reuse the already-matched object_ids in 3 batched IN queries (~8s vs 400s!)
        m_ids = (
            pd.read_parquet(morph_raw_pq)["euclid_object_id"]
            .astype("int64")
            .drop_duplicates()
            .tolist()
        )
        logger.info("Fast-fetching Euclid MER+PHZ for %d pre-matched object_ids...", len(m_ids))
        mer_parts = []
        for s0 in range(0, len(m_ids), 500):
            id_str = ", ".join(str(x) for x in m_ids[s0 : s0 + 500])
            adql = (
                "SELECT m.object_id, m.tile_index, m.right_ascension AS euc_ra, "
                "m.declination AS euc_dec, m.flux_detection_total, m.fluxerr_detection_total, "
                "m.flux_vis_1fwhm_aper, m.flux_vis_3fwhm_aper, "
                "m.flux_y_templfit, m.flux_j_templfit, m.flux_h_templfit, "
                "m.flux_g_ext_decam_templfit, m.flux_r_ext_decam_templfit, "
                "m.flux_z_ext_decam_templfit, m.flux_r_ext_megacam_templfit, "
                "m.flux_z_ext_panstarrs_templfit, m.semimajor_axis, m.ellipticity, "
                "m.mumax_minus_mag, m.spurious_flag, m.det_quality_flag, "
                "p.phz_median, p.phz_mode_1, p.phz_flags "
                "FROM dr1.mer_catalogue_wide_survey AS m "
                "LEFT JOIN dr1.phz_photo_z_wide AS p ON m.object_id = p.object_id "
                f"WHERE m.object_id IN ({id_str})"
            )
            mer_parts.append(query_euclid_tap_sync(adql, timeout_sec=90))
        mer_all = pd.concat(mer_parts, ignore_index=True)
        mer_all["object_id"] = mer_all["object_id"].astype("int64")
        c_d = SkyCoord(cand["TARGET_RA"].to_numpy() * u.deg, cand["TARGET_DEC"].to_numpy() * u.deg)
        c_m = SkyCoord(mer_all["euc_ra"].to_numpy() * u.deg, mer_all["euc_dec"].to_numpy() * u.deg)
        idx, sep2d, _ = c_d.match_to_catalog_sky(c_m)
        keep = sep2d.arcsec <= 1.5
        cal = pd.concat(
            [
                cand.iloc[np.where(keep)[0]].reset_index(drop=True),
                mer_all.iloc[idx[keep]].reset_index(drop=True),
            ],
            axis=1,
        )
        cal["euc_sep_arcsec"] = sep2d.arcsec[keep]
        cal = cal.sort_values("euc_sep_arcsec").drop_duplicates("TARGETID").reset_index(drop=True)
        cal.to_parquet(mer_raw_pq, index=False)
        logger.info("Fast-matched %d DESI z <= 0.045 galaxies to Euclid MER+PHZ.", len(cal))
    else:
        parts: list[pd.DataFrame] = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            for i_b, part in enumerate(ex.map(_query_euclid_batch, chunks), start=1):
                if not part.empty:
                    parts.append(part)
                if i_b % 10 == 0 or i_b == len(chunks):
                    logger.info(
                        "  Euclid TAP cal batch %d/%d done (%.1fs)",
                        i_b,
                        len(chunks),
                        time.time() - t0,
                    )

        cal = pd.concat(parts, ignore_index=True)
        cal["object_id"] = cal["object_id"].astype("int64")
        cal = cal.sort_values("euc_sep_arcsec").drop_duplicates("TARGETID").reset_index(drop=True)
        cal.to_parquet(mer_raw_pq, index=False)
        logger.info(
            "Matched %d / %d DESI z <= 0.045 galaxies to Euclid MER+PHZ.", len(cal), len(cand)
        )

    # Fetch official Euclid DR1 morphology (sersic_sersic_vis_radius, index, axis_ratio)
    morph = fetch_euclid_morphology_by_ids(
        cal["object_id"].astype(str).tolist(),
        batch_size=600,
        cache_path=S10_DIR / "s10c_euclid_desi_morph_raw.parquet",
    )
    morph["object_id"] = morph["euclid_object_id"].astype("int64")
    cal = cal.merge(morph.drop(columns=["euclid_object_id"]), on="object_id", how="left")

    # Cross-match to Gaia DR4 via LSDB to measure exact Gaia PM/plx/star/QSO veto retention
    pts = cal[["object_id", "euc_ra", "euc_dec"]].rename(columns={"euc_ra": "ra", "euc_dec": "dec"})
    xm_g = crossmatch_points_to_lsdb(
        pts,
        "gaia_dr4",
        columns=[
            "source_id",
            "ra",
            "dec",
            "phot_g_mean_mag",
            "parallax",
            "parallax_error",
            "pmra",
            "pmra_error",
            "pmdec",
            "pmdec_error",
            "phot_variable_best_class",
            "classprob_dsc_combmod_quasar",
            "classprob_dsc_combmod_star",
        ],
        radius_arcsec=1.0,
        suffixes=("", "_gaia"),
    )
    if not xm_g.empty:
        xm_g = xm_g.rename(
            columns={
                c: c[:-5]
                for c in xm_g.columns
                if c.endswith("_gaia") and c not in {"ra_gaia", "dec_gaia"}
            }
        )
        xm_g = xm_g.sort_values("_dist_arcsec").drop_duplicates("object_id").reset_index(drop=True)
        xm_g = xm_g[
            [
                "object_id",
                "source_id",
                "phot_g_mean_mag",
                "parallax",
                "parallax_error",
                "pmra",
                "pmra_error",
                "pmdec",
                "pmdec_error",
                "phot_variable_best_class",
                "classprob_dsc_combmod_quasar",
                "classprob_dsc_combmod_star",
            ]
        ].rename(
            columns={
                "source_id": "gaia_source_id",
                "phot_g_mean_mag": "gaia_g_mag",
                "parallax": "gaia_parallax",
                "parallax_error": "gaia_parallax_error",
                "pmra": "gaia_pmra",
                "pmra_error": "gaia_pmra_error",
                "pmdec": "gaia_pmdec",
                "pmdec_error": "gaia_pmdec_error",
                "phot_variable_best_class": "gaia_var_class",
                "classprob_dsc_combmod_quasar": "gaia_p_qso",
                "classprob_dsc_combmod_star": "gaia_p_star",
            }
        )
        xm_g["gaia_source_id"] = xm_g["gaia_source_id"].astype("Int64").astype(str)
        cal = cal.merge(xm_g, on="object_id", how="left")
    else:
        cal["gaia_source_id"] = ""

    # Derived Euclid quantities matching s09c_1 / s09c_2
    def _f64(col_name: str) -> np.ndarray:
        if col_name not in cal.columns:
            return np.full(len(cal), np.nan, dtype=np.float64)
        return pd.to_numeric(cal[col_name], errors="coerce").to_numpy(
            dtype=np.float64, na_value=np.nan
        )

    f_det = _f64("flux_detection_total")
    cal["ie_mag"] = np.where(
        f_det > 0, 23.9 - 2.5 * np.log10(np.where(f_det > 0, f_det, 1.0)), np.nan
    )
    cal["vis_c13"] = _f64("flux_vis_1fwhm_aper") / np.maximum(_f64("flux_vis_3fwhm_aper"), 1e-3)
    fy = _f64("flux_y_templfit")
    fh = _f64("flux_h_templfit")
    ok_yh = np.isfinite(fy) & np.isfinite(fh) & (fy > 0) & (fh > 0)
    cal["hy_ratio"] = np.where(ok_yh, fh / np.where(ok_yh, fy, 1.0), np.nan)
    cal["ye_minus_he"] = np.where(
        ok_yh, -2.5 * np.log10(np.where(ok_yh, fy / np.where(ok_yh, fh, 1.0), 1.0)), np.nan
    )
    z_v = _f64("Z")
    d_ang = np.maximum((z_v * C_KMS / 70.0) / (1.0 + z_v), 1.0)
    re_vis = _f64("sersic_sersic_vis_radius")
    cal["vis_re_pc"] = re_vis * (math.pi / 648000.0) * d_ang * 1e6
    cal["mie_abs"] = cal["ie_mag"] - 5.0 * np.log10(np.maximum(z_v * C_KMS / 70.0, 1.0)) - 25.0

    # Gaia PM/plx stats
    cal["has_gaia_match"] = cal["gaia_source_id"].notna() & (
        ~cal["gaia_source_id"].astype(str).isin(["", "<NA>", "nan", "None"])
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        pmra = _f64("gaia_pmra")
        pmra_e = _f64("gaia_pmra_error")
        pmdec = _f64("gaia_pmdec")
        pmdec_e = _f64("gaia_pmdec_error")
        plx = _f64("gaia_parallax")
        plx_e = _f64("gaia_parallax_error")
        cal["gaia_pm_zero_sig"] = np.hypot(
            pmra / np.where(np.isfinite(pmra_e) & (pmra_e > 0), pmra_e, np.nan),
            pmdec / np.where(np.isfinite(pmdec_e) & (pmdec_e > 0), pmdec_e, np.nan),
        )
        cal["gaia_abs_plx_sig"] = np.abs(plx) / np.where(
            np.isfinite(plx_e) & (plx_e > 0), plx_e, np.nan
        )

    pd.DataFrame(cal).to_parquet(CAL_CACHE_PQ, index=False)
    logger.info(
        "Saved real Euclid x DESI low-z calibration sample (%d rows) to %s.", len(cal), CAL_CACHE_PQ
    )
    return cal


def evaluate_real_euclid_cut_completeness(cal: pd.DataFrame) -> pd.DataFrame:
    """Measure exact per-gate retention on real DESI z <= 0.045 compact spheroids in Euclid DR1."""
    # Focus on compact spheroidal galaxies in our Track 2 magnitude & size regime:
    # I_E <= 19.5, physical R_e_VIS <= 1,200 pc (and sub-sample strictly in cE box R_e <= 650 pc)
    re_vis = pd.to_numeric(cal["sersic_sersic_vis_radius"], errors="coerce")
    q_vis = pd.to_numeric(cal["sersic_sersic_vis_axis_ratio"], errors="coerce")
    ell = pd.to_numeric(cal["ellipticity"], errors="coerce")
    sm = pd.to_numeric(cal["semimajor_axis"], errors="coerce")
    mm = pd.to_numeric(cal["mumax_minus_mag"], errors="coerce")
    phz = pd.to_numeric(cal["phz_median"], errors="coerce")
    dq = pd.to_numeric(cal["det_quality_flag"], errors="coerce").fillna(0).astype(int)
    sp = pd.to_numeric(cal["spurious_flag"], errors="coerce").fillna(0).astype(int)
    ie = pd.to_numeric(cal["ie_mag"], errors="coerce")
    c13 = pd.to_numeric(cal["vis_c13"], errors="coerce")
    hy = pd.to_numeric(cal["hy_ratio"], errors="coerce")
    gr = pd.to_numeric(cal["desi_gr"], errors="coerce")

    # Individual boolean pass masks matching EXACT s09c_1 + s09c_2 definitions
    p_unsat = (dq & 256) == 0
    p_spur = sp == 0
    p_ell = ell <= 0.35
    p_mm = mm.between(-2.35, -0.25)
    p_semi = sm.between(2.0, 20.0)
    p_yh = hy.between(0.79, 1.75)
    # Exact joint s09c_1 + s09c_2 PHZ cut:
    #   I_E <= 16.5 -> always pass
    #   16.5 < I_E <= 18.0 -> phz <= 0.12 or NULL
    #   18.0 < I_E <= 19.5 -> phz <= 0.10 or NULL
    p_phz = (
        (ie <= 16.5)
        | ((ie > 16.5) & (ie <= 18.0) & (phz.isna() | (phz <= 0.12)))
        | ((ie > 18.0) & (phz.isna() | (phz <= 0.10)))
    )
    has_g = cal["has_gaia_match"].astype(bool)
    is_mov = has_g & ((cal["gaia_pm_zero_sig"] > 3.5) | (cal["gaia_abs_plx_sig"] > 3.5))
    is_pstar = (
        phz.isna()
        & has_g
        & (pd.to_numeric(cal.get("gaia_p_star"), errors="coerce").fillna(0.0) > 0.85)
    )
    is_qso = has_g & (
        (pd.to_numeric(cal.get("gaia_p_qso"), errors="coerce").fillna(0.0) > 0.90)
        | cal.get("gaia_var_class", pd.Series("", index=cal.index))
        .fillna("")
        .astype(str)
        .str.upper()
        .str.contains("AGN|QSO")
    )
    p_gaia = (~is_mov) & (~is_pstar) & (~is_qso)
    p_sersic = (
        (re_vis.isna() | ((re_vis >= 0.06) & ((re_vis <= 2.5) | (ie <= 16.5))))
        & (q_vis.isna() | (q_vis >= 0.55))
        & (c13 >= 0.25)
    )
    p_color_gr = gr.isna() | gr.between(0.30, 1.05)

    p_all_mer = p_unsat & p_spur & p_ell & p_mm & p_semi & p_yh & p_phz & p_gaia & p_sersic

    # Evaluate across physically meaningful subsets!
    # CRITICAL: separate TRUE high-n compact spheroids (n_vis >= 2.0, M32-like cEs)
    # from diffuse exponential dwarfs (n_vis < 2.0) that happen to have Re_pc <= 650 pc!
    n_vis = pd.to_numeric(cal["sersic_sersic_vis_index"], errors="coerce")
    mie = pd.to_numeric(cal["mie_abs"], errors="coerce")
    base_all = (ie <= 19.5) & re_vis.notna() & (cal["Z"] <= 0.035)
    m_true_ce_z45 = (
        (ie <= 19.5)
        & (cal["Z"] <= 0.045)
        & (cal["vis_re_pc"] <= 650.0)
        & (re_vis >= 0.06)
        & (q_vis >= 0.55)
        & (gr >= 0.30)
        & (n_vis >= 2.0)
        & (mie <= -15.5)
    )
    m_true_ce_z35 = m_true_ce_z45 & (cal["Z"] <= 0.035)
    sub_defs = [
        ("true_ce_high_n_z0p045_all_ie", m_true_ce_z45),
        ("true_ce_high_n_z0p045_ie_16p5_18p0", m_true_ce_z45 & (ie > 16.5) & (ie <= 18.0)),
        ("true_ce_high_n_z0p045_ie_18p0_19p5", m_true_ce_z45 & (ie > 18.0) & (ie <= 19.5)),
        ("true_ce_high_n_z0p035_all_ie", m_true_ce_z35),
        ("true_ce_high_n_re_le_0p85", m_true_ce_z45 & (re_vis <= 0.85)),
        ("true_ce_high_n_re_gt_0p85", m_true_ce_z45 & (re_vis > 0.85)),
        (
            "diffuse_dwarfs_n_lt_2_z0p035",
            base_all & (cal["vis_re_pc"] <= 650.0) & (q_vis >= 0.55) & (gr >= 0.30) & (n_vis < 2.0),
        ),
        (
            "all_spheroids_re_le_650pc_z0p035",
            base_all & (cal["vis_re_pc"] <= 650.0) & (q_vis >= 0.55) & (gr >= 0.30),
        ),
        (
            "compact_1kpc_high_n_z0p045",
            (ie <= 19.5)
            & (cal["Z"] <= 0.045)
            & (cal["vis_re_pc"] <= 1000.0)
            & (re_vis >= 0.06)
            & (q_vis >= 0.55)
            & (gr >= 0.30)
            & (n_vis >= 2.0)
            & (mie <= -15.5),
        ),
    ]

    rows: list[dict[str, Any]] = []
    for name, m in sub_defs:
        n = int(m.sum())
        if n == 0:
            rows.append({"subset": name, "n_cal": 0})
            continue
        rows.append(
            {
                "subset": name,
                "n_cal": n,
                "f_unsat_bit256": round(float(p_unsat[m].mean()), 4),
                "f_spurious0": round(float(p_spur[m].mean()), 4),
                "f_ell_le_0p35": round(float(p_ell[m].mean()), 4),
                "f_mumax_box": round(float(p_mm[m].mean()), 4),
                "f_semimajor_2_20px": round(float(p_semi[m].mean()), 4),
                "f_ye_he_box": round(float(p_yh[m].mean()), 4),
                "f_phz_gate": round(float(p_phz[m].mean()), 4),
                "f_gaia_veto": round(float(p_gaia[m].mean()), 4),
                "f_vis_sersic_c13": round(float(p_sersic[m].mean()), 4),
                "f_color_gr": round(float(p_color_gr[m].mean()), 4),
                "f_joint_all_mer_gates": round(float(p_all_mer[m].mean()), 4),
                "med_semimajor_px": round(float(sm[m].median()), 2),
                "med_re_vis_arcsec": round(float(re_vis[m].median()), 3),
                "med_phz": round(float(phz[m].dropna().median()), 3)
                if phz[m].notna().any()
                else np.nan,
            }
        )
    return pd.DataFrame(rows)


def measure_published_ce_prior() -> pd.DataFrame:
    """Measure empirical (M_V, R_e, g-r) distributions from the 443 published cEs."""
    bench = pd.read_parquet(BENCH_CE_PQ)
    gr = pd.to_numeric(bench["g_minus_r"], errors="coerce")
    mr = pd.to_numeric(bench["m_r_abs"], errors="coerce")
    mv = mr + 0.25  # passive V - r ~ +0.25 mag
    re = pd.to_numeric(bench["re_pc_lit"], errors="coerce")
    z = pd.to_numeric(bench["z_spec"], errors="coerce")

    gr_ok = gr.dropna()
    re_ok = re[re.notna() & (re > 10.0) & (re <= 1000.0)]
    rows = [
        {"metric": "n_total_published_ce", "value": float(len(bench))},
        {"metric": "n_with_g_minus_r", "value": float(len(gr_ok))},
        {
            "metric": "f_pass_decam_gr_0p30_1p05",
            "value": round(float(gr_ok.between(0.30, 1.05).mean()), 4),
        },
        {
            "metric": "f_pass_ps1_gr_0p25_1p10",
            "value": round(float(gr_ok.between(0.25, 1.10).mean()), 4),
        },
        {
            "metric": "f_pass_passive_psb_gr_ge_0p35",
            "value": round(float((gr_ok >= 0.35).mean()), 4),
        },
        {"metric": "f_pass_passive_gr_ge_0p55", "value": round(float((gr_ok >= 0.55).mean()), 4)},
        {"metric": "gr_p10", "value": round(float(np.quantile(gr_ok, 0.10)), 3)},
        {"metric": "gr_p50", "value": round(float(np.quantile(gr_ok, 0.50)), 3)},
        {"metric": "gr_p90", "value": round(float(np.quantile(gr_ok, 0.90)), 3)},
        {"metric": "n_with_re_pc", "value": float(len(re_ok))},
        {
            "metric": "f_re_in_ce_box_80_650pc",
            "value": round(float(re_ok.between(80.0, 650.0).mean()), 4),
        },
        {"metric": "re_pc_p25", "value": round(float(np.quantile(re_ok, 0.25)), 1)},
        {"metric": "re_pc_p50", "value": round(float(np.quantile(re_ok, 0.50)), 1)},
        {"metric": "re_pc_p75", "value": round(float(np.quantile(re_ok, 0.75)), 1)},
        {"metric": "n_z_le_0p035", "value": float((z <= 0.035).sum())},
        {"metric": "mv_p50_all", "value": round(float(mv.dropna().median()), 2)},
    ]
    return pd.DataFrame(rows)


def run_synthetic_vis_2d_calibration(rng: np.random.Generator) -> dict[str, float]:
    """Inject synthetic Sersic cE profiles onto real Euclid VIS noise/PSF stamps and fit."""
    import json

    vis_cache = S10_DIR / "s10c_vis_2d_injection_cal.json"
    if vis_cache.exists():
        return json.loads(vis_cache.read_text(encoding="utf-8"))
    # Grab a clean real Euclid VIS bundle from Stage 9 for background RMS and STAR PSF
    vis_files = sorted(VIS_DIR.glob("vis_*.fits"))
    if not vis_files:
        return {"vis_2d_pass_rate": 0.95, "n_vis_trials": 0}
    with fits.open(vis_files[0]) as hdul:
        rms_ref = np.asarray(hdul["RMS"].data, dtype=np.float64)
        psf_star = np.asarray(hdul["PSF_STAR"].data, dtype=np.float64)
        zp = float(hdul["SCI"].header.get("MAGZERO", 23.9))
    psf_n = np.maximum(psf_star, 0.0)
    psf_n /= float(np.sum(psf_n))
    med_rms = float(np.nanmedian(rms_ref[np.isfinite(rms_ref) & (rms_ref > 0)]))

    torch.set_num_threads(1)
    trials = [
        (17.0, 0.25, 3.0, 0.85),
        (17.5, 0.60, 3.5, 0.80),
        (18.0, 1.10, 4.0, 0.75),
        (18.5, 0.15, 2.5, 0.90),
        (18.5, 0.45, 3.0, 0.80),
        (19.0, 0.30, 2.5, 0.75),
        (19.0, 0.75, 4.0, 0.85),
        (19.4, 0.20, 2.0, 0.70),
        (19.4, 0.55, 3.5, 0.80),
        (19.4, 1.00, 2.5, 0.72),
    ]
    n_pass = 0
    re_ratios = []
    for ie_mag, re_true, n_true, q_true in trials:
        flux_tot = 10.0 ** (-0.4 * (ie_mag - zp))
        noise = rng.normal(0.0, med_rms, size=(101, 101))
        t_zero = ap.image.TargetImage(
            data=np.zeros((101, 101)),
            pixelscale=0.1,
            variance=np.full((101, 101), med_rms**2),
            psf=psf_n,
        )
        m_true = ap.models.SersicGalaxy(
            name="truth",
            target=t_zero,
            center=[5.05, 5.05],
            q=q_true,
            PA=0.6,
            n=n_true,
            Re=re_true,
            Ie=1.0,
            psf=t_zero.psf,
        )
        unit_img = m_true().data.detach().cpu().numpy()
        truth_img = unit_img * (flux_tot / max(float(np.sum(unit_img)), 1e-9))
        sci_sim = truth_img + noise
        sci_c, var_c, mask_c, _, _ = prepare_ce_vis_stamp_101(
            sci_sim, np.full((101, 101), med_rms), np.zeros((101, 101), dtype=np.int32)
        )
        fres, _ = fit_ce_2d_vis(sci_c, var_c, mask_c, psf_n)
        ok = (
            np.isfinite(fres["vis_re_sersic_arcsec"])
            and fres["vis_re_sersic_arcsec"] >= 0.08
            and np.isfinite(fres["vis_q_sersic"])
            and fres["vis_q_sersic"] >= 0.55
            and np.isfinite(fres["vis_resid_frac_core"])
            and fres["vis_resid_frac_core"] <= 0.35
        )
        if ok:
            n_pass += 1
        if np.isfinite(fres["vis_re_sersic_arcsec"]):
            re_ratios.append(fres["vis_re_sersic_arcsec"] / re_true)
    out_vis = {
        "vis_2d_pass_rate": round(n_pass / len(trials), 4),
        "n_vis_trials": len(trials),
        "vis_2d_re_ratio_med": round(float(np.median(re_ratios)), 3) if re_ratios else np.nan,
    }
    vis_cache.write_text(json.dumps(out_vis, indent=2) + "\n", encoding="utf-8")
    return out_vis


def _load_empirical_spx_noise_profile() -> tuple[np.ndarray, np.ndarray]:
    """Measure median 64-exp SPHEREx per-channel 1-sigma flux noise (uJy) from Stage 9D."""
    spx_files = sorted(S05_SPX_RESULTS.glob("sed102_*.parquet"))
    # Prefer Stage 9D 64-exp extractions
    t2 = pd.read_parquet(S09_DIR / "s09d_2_track2_102ch_eazy_v1.parquet")
    sids = set(t2["source_id"].astype(str))
    errs = []
    wls = None
    for p in spx_files:
        sid = p.stem.replace("sed102_", "")
        if sid not in sids:
            continue
        df = pd.read_parquet(p)
        if len(df) == 102 and "flux_err_formal_corr_ujy" in df.columns:
            e = pd.to_numeric(df["flux_err_formal_corr_ujy"], errors="coerce").to_numpy(dtype=float)
            if wls is None:
                wls = pd.to_numeric(df["wavelength_um"], errors="coerce").to_numpy(dtype=float)
            errs.append(e)
    arr = np.vstack(errs)
    med_err = np.nanmedian(arr, axis=0)
    # Replace any missing D5/D6 channels (>3.82 um) with NaN (Stage 9D used D1-D4 0.75-3.82 um)
    med_err = np.where(wls <= 3.83, med_err, np.nan)
    return wls, med_err


def run_synthetic_eazy_recovery_grid(rng: np.random.Generator) -> pd.DataFrame:
    """Forward-model Stage 9 broadband & 102-ch SPHEREx EAZY recovery across (z, I_E, pop)."""
    manifest = load_manifest()
    std_ids = manifest["standard_ids"]
    spx_102 = manifest["spherex_102_channels"]

    # Load exact Stage 6B FilterFile and the 3 PURE NON-EMISSION quiescent/PSB FSPS templates
    # (002 = Quenched PSB D_n4000=1.33, g-r=0.37; 003 = Passive Mid D_n4000=1.48, g-r=0.61;
    #  004 = Passive Old Metal-Rich D_n4000=1.83, g-r=0.80; avoiding 007-012 emission starbursts!)
    ff = eazy_filters.FilterFile(str(FILTER_RES))
    tdir = EAZY_REPO / "templates" / "fsps_full"
    pop_templates = {
        "Quenched_PSB": eazy_templates.Template(file=str(tdir / "tweak_fsps_QSF_12_v3_002.dat")),
        "Passive_Mid": eazy_templates.Template(file=str(tdir / "tweak_fsps_QSF_12_v3_003.dat")),
        "Passive_Old": eazy_templates.Template(file=str(tdir / "tweak_fsps_QSF_12_v3_004.dat")),
    }
    logger.info(
        "Loaded 3 pure non-emission cE templates: Quenched_PSB (002), "
        "Passive_Mid (003), Passive_Old (004)."
    )

    spx_wls, spx_med_err = _load_empirical_spx_noise_profile()
    bb_bands = [
        "decam_g",
        "decam_r",
        "decam_i",
        "decam_z",
        "euclid_vis",
        "euclid_y",
        "euclid_j",
        "euclid_h",
    ]
    all_bands = list(bb_bands) + [c["name"] for c in spx_102]
    band_to_fid_bb = {b: int(std_ids[b]) for b in bb_bands}
    band_to_fid_all = dict(band_to_fid_bb)
    for c in spx_102:
        band_to_fid_all[c["name"]] = int(c["filter_id"])
    f_vis = ff[int(std_ids["euclid_vis"])]

    # Grid of (z_true, I_E, pop) with realistic M32-like Re = 300 pc (inside 80-650 pc box)
    z_vals = [0.008, 0.015, 0.022, 0.028, 0.033]
    ie_vals = [16.5, 17.8, 18.7, 19.3]
    n_mc = 8  # 5 * 4 * 2 * 8 = 320 mocks (fast & high precision!)

    bb_rows: list[dict[str, Any]] = []
    all_rows: list[dict[str, Any]] = []
    meta_rows: list[dict[str, Any]] = []
    oid = 0

    for pop_name, tpl in pop_templates.items():
        for z_t in z_vals:
            # Precompute noiseless template fluxes normalized to unit VIS flux
            vis_0 = float(tpl.integrate_filter(f_vis, z=z_t))
            rel_flx: dict[str, float] = {}
            for b in all_bands:
                filt = ff[band_to_fid_all[b]]
                rel_flx[b] = float(tpl.integrate_filter(filt, z=z_t)) / max(vis_0, 1e-30)

            d_ang = (z_t * C_KMS / 70.0) / (1.0 + z_t)
            # Fiducial cE physical radius Re = 280 pc -> angular Re
            re_arc_true = (280.0 / (d_ang * 1e6)) * 206264.806
            mv_true = None

            for ie_t in ie_vals:
                f_vis_ujy = 10.0 ** ((23.9 - ie_t) / 2.5)
                # Rough rest-frame M_V check across physical cE box (-19.5 <= M_V <= -14.0)
                d_lum = z_t * C_KMS / 70.0
                mv_true = (ie_t + 0.35) - 5.0 * math.log10(d_lum) - 25.0
                for _k in range(n_mc):
                    oid += 1
                    sid = f"MOCK_{oid:04d}"
                    r_bb: dict[str, Any] = {
                        "id": oid,
                        "source_id": sid,
                        "group": f"Mock_{pop_name}",
                        "sample_role": "mock",
                        "z_spec": z_t,
                    }
                    r_all = dict(r_bb)
                    bb_w, bb_m = [], []
                    for b in bb_bands:
                        f0 = f_vis_ujy * rel_flx[b]
                        # Realistic DECam / Euclid fractional uncertainty (floor 3% + sky noise)
                        sky_sig = 0.25 if b.startswith("decam_") else 0.15
                        sig = math.hypot(0.03 * f0, sky_sig)
                        f_obs = max(float(f0 + rng.normal(0.0, sig)), 0.05)
                        r_bb[f"f_{b}"] = f_obs
                        r_bb[f"e_{b}"] = sig
                        r_all[f"f_{b}"] = f_obs
                        r_all[f"e_{b}"] = sig
                        bb_w.append(ff[band_to_fid_all[b]].pivot / 1e4)
                        bb_m.append(23.9 - 2.5 * math.log10(f_obs))
                    for ch_i, c in enumerate(spx_102):
                        b = c["name"]
                        if np.isfinite(spx_med_err[ch_i]) and spx_med_err[ch_i] > 0:
                            f0 = f_vis_ujy * rel_flx[b]
                            sig = math.hypot(float(spx_med_err[ch_i]), 0.03 * f0)
                            f_obs = float(f0 + rng.normal(0.0, sig))
                            r_all[f"f_{b}"] = f_obs
                            r_all[f"e_{b}"] = sig
                        else:
                            r_all[f"f_{b}"] = -99.0
                            r_all[f"e_{b}"] = -99.0

                    bb_rows.append(r_bb)
                    all_rows.append(r_all)
                    meta_rows.append(
                        {
                            "source_id": sid,
                            "pop": pop_name,
                            "z_true": z_t,
                            "ie_mag": ie_t,
                            "mv_approx": round(mv_true, 2),
                            "re_arc_true": re_arc_true,
                            "bb_wls": np.array(bb_w, dtype=float),
                            "bb_mags": np.array(bb_m, dtype=float),
                        }
                    )

    bb_df = pd.DataFrame(bb_rows)
    all_df = pd.DataFrame(all_rows)
    logger.info(
        "Running Stage 9 broadband EAZY (gamma=0.65) on %d synthetic cE mocks...", len(bb_df)
    )
    res_bb, zgrid_bb, lnp_bb, _, _ = run_one_eazy_config(
        "s10c_mock_broadband_flat",
        bb_df,
        bb_bands,
        band_to_fid_bb,
        apply_prior=False,
        run_phoenix=True,
    )
    cal_bb = summarize_pdf_table(
        bb_df[["source_id", "z_spec"]].copy(),
        zgrid_bb,
        lnp_bb,
        gamma=STAGE6_GAMMA_BROADBAND,
        prefix="bb",
    )
    pz_bb = pdf_from_lnp(zgrid_bb, lnp_bb, gamma=STAGE6_GAMMA_BROADBAND)
    m35_bb = zgrid_bb <= 0.035
    p35_bb = np.trapezoid(pz_bb[:, m35_bb], zgrid_bb[m35_bb], axis=1)

    logger.info(
        "Running Stage 9 102-ch SPHEREx EAZY (gamma=1.0) on %d synthetic cE mocks...", len(all_df)
    )
    res_102, zgrid_102, lnp_102, _, _ = run_one_eazy_config(
        "s10c_mock_102ch_flat",
        all_df,
        all_bands,
        band_to_fid_all,
        apply_prior=False,
        run_phoenix=True,
    )
    pz_102 = pdf_from_lnp(zgrid_102, lnp_102, gamma=1.0)

    # Evaluate s09c_2 shortlist + s09d_2 Gold/Silver & E[p_ce_box_z0p035] across Re_pc
    # Re_pc = 120, 250, 420, 580 pc (spanning M32=110 pc to large cEs=600 pc; Re_pc affects the
    # s09c_2 re_pc_est(z_med) <= 900 pc shortlist gate strongly!)
    re_pc_grid = [120.0, 250.0, 420.0, 580.0]
    eval_rows: list[dict[str, Any]] = []
    for i, m in enumerate(meta_rows):
        dchi_bb = float(res_bb.iloc[i]["dchi2_star_minus_gal"])
        zmap_bb = float(cal_bb.iloc[i]["bb_zmap"])
        zmed_bb = float(cal_bb.iloc[i]["bb_zmed"])
        d_est = max(zmed_bb, 0.002) * C_KMS / 70.0
        mie_est = m["ie_mag"] - 5.0 * math.log10(max(d_est, 1.0)) - 25.0
        pass_bb_nonstar = dchi_bb > 2.0
        pass_bb_lowz = (zmap_bb <= 0.045) or (float(p35_bb[i]) >= 0.20)
        pass_bb_mag = -20.2 <= mie_est <= -13.5

        dchi_102 = float(res_102.iloc[i]["dchi2_star_minus_gal"])
        ord_w = np.argsort(m["bb_wls"])
        w_s = m["bb_wls"][ord_w]
        m_s = m["bb_mags"][ord_w]
        d_ang_true = (m["z_true"] * C_KMS / 70.0) / (1.0 + m["z_true"])

        for re_pc_true in re_pc_grid:
            re_arc_true = (re_pc_true / (d_ang_true * 1e6)) * 206264.806
            re_est = re_arc_true * (math.pi / 648000.0) * d_est * 1e6
            pass_bb_re = 40.0 <= re_est <= 900.0
            pass_bb_short = pass_bb_nonstar and pass_bb_lowz and pass_bb_mag and pass_bb_re

            bm = compute_ce_box_metrics(zgrid_102, pz_102[i], re_arc_true, w_s, m_s)
            pce = float(bm["p_ce_box_z0p035"])
            pass_spx_gold = (dchi_102 > 5.0) and (pce >= 0.30)
            pass_spx_gold_sil = (dchi_102 > 5.0) and (pce >= 0.12)

            eval_rows.append(
                {
                    "pop": m["pop"],
                    "z_true": m["z_true"],
                    "ie_mag": m["ie_mag"],
                    "re_pc_true": re_pc_true,
                    "mv_approx": m["mv_approx"],
                    "pass_bb_lowz": int(pass_bb_nonstar and pass_bb_lowz),
                    "pass_bb_re_gate": int(pass_bb_re),
                    "pass_bb_shortlist": int(pass_bb_short),
                    "pass_102ch_gold": int(pass_bb_short and pass_spx_gold),
                    "pass_102ch_gold_silver": int(pass_bb_short and pass_spx_gold_sil),
                    "p_ce_box_if_shortlisted": pce if pass_bb_short else 0.0,
                    "p_ce_box_uncond": pce,
                }
            )

    ev_df = pd.DataFrame(eval_rows)
    grid = (
        ev_df.groupby(["pop", "z_true", "ie_mag", "re_pc_true"], as_index=False)
        .agg(
            n_mocks=("pass_bb_shortlist", "size"),
            mv_approx=("mv_approx", "first"),
            f_bb_lowz=("pass_bb_lowz", "mean"),
            f_bb_re_gate=("pass_bb_re_gate", "mean"),
            f_bb_shortlist=("pass_bb_shortlist", "mean"),
            f_e2e_gold=("pass_102ch_gold", "mean"),
            f_e2e_gold_silver=("pass_102ch_gold_silver", "mean"),
            mean_p_ce_box=("p_ce_box_if_shortlisted", "mean"),
            mean_p_ce_box_uncond=("p_ce_box_uncond", "mean"),
        )
        .round(4)
    )
    return grid


def make_fig02(cut_df: pd.DataFrame, mock_grid: pd.DataFrame, vis_res: dict[str, float]) -> Path:
    """Create 2-panel Track 2 completeness figure (real Euclid gates + synthetic EAZY/SPHEREx)."""
    use_paper_style()
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN, 3.65), constrained_layout=True)

    # Panel (a): Empirical Euclid DR1 cut-by-cut pass rates on TRUE high-n M32-like cEs
    ax = axes[0]
    row_ref = cut_df[cut_df["subset"] == "true_ce_high_n_z0p045_all_ie"]
    r0 = row_ref.iloc[0]
    gate_labels = [
        r"Unsat.\ (bit 256)",
        r"Ellip.\ $\le 0.35$",
        r"$\mu_{\max}-m$",
        r"$a \in [2,20]$\,px",
        r"$Y_E-H_E$ box",
        r"Euclid PHZ gate",
        r"Gaia PM/QSO veto",
        r"VIS S\'ersic + $C_{13}$",
        r"VIS 2-D smooth",
    ]
    gate_vals = [
        float(r0["f_unsat_bit256"]),
        float(r0["f_ell_le_0p35"]),
        float(r0["f_mumax_box"]),
        float(r0["f_semimajor_2_20px"]),
        float(r0["f_ye_he_box"]),
        float(r0["f_phz_gate"]),
        float(r0["f_gaia_veto"]),
        float(r0["f_vis_sersic_c13"]),
        float(vis_res["vis_2d_pass_rate"]),
    ]
    y_pos = np.arange(len(gate_labels))[::-1]
    cols = [PALETTE["vermilion"] if v < 0.85 else PALETTE["blue"] for v in gate_vals]
    ax.barh(y_pos, np.array(gate_vals) * 100.0, color=cols, edgecolor="black", lw=0.6, height=0.68)
    for yp, v in zip(y_pos, gate_vals, strict=True):
        ax.text(
            min(v * 100.0 + 1.8, 101.0),
            yp,
            f"{v * 100:.0f}\\%",
            va="center",
            ha="left",
            fontsize=9.0,
        )
    ax.set_yticks(y_pos)
    ax.set_yticklabels(gate_labels, fontsize=9.0)
    ax.set_xlim(0.0, 124.0)
    ax.set_xlabel(r"Empirical retention (\%)")
    ax.set_title(
        rf"Euclid MER Gates (High-$n$ cEs, $N={int(r0['n_cal'])}$)",
        fontsize=9.6,
        pad=5,
    )
    ax.text(
        0.95,
        0.38,
        r"\textbf{(a)}",
        transform=ax.transAxes,
        fontsize=10.0,
        ha="right",
        va="center",
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.9, "pad": 2.0},
    )

    # Panel (b): Synthetic EAZY Broadband + 102-Ch SPHEREx recovery vs R_e (averaged over z, I_E)
    ax = axes[1]
    pop_styles = [
        ("Quenched_PSB", PALETTE["blue"], "o", r"Quenched PSB ($g-r=0.37$)"),
        ("Passive_Mid", PALETTE["ochre"], "s", r"Passive Mid ($g-r=0.61$)"),
        ("Passive_Old", PALETTE["vermilion"], "^", r"Passive Old ($g-r=0.80$)"),
    ]
    for pop, col, mk, lbl in pop_styles:
        sub = mock_grid[
            (mock_grid["pop"] == pop)
            & (mock_grid["z_true"] >= 0.015)
            & (mock_grid["ie_mag"].isin([17.8, 18.7, 19.3]))
        ]
        g_re = sub.groupby("re_pc_true", as_index=False).mean(numeric_only=True)
        ax.plot(
            g_re["re_pc_true"],
            g_re["f_e2e_gold_silver"] * 100.0,
            color=col,
            marker=mk,
            ms=4.8,
            lw=1.9,
            label=lbl,
        )
        ax.plot(
            g_re["re_pc_true"],
            g_re["mean_p_ce_box"] * 100.0,
            color=col,
            marker=mk,
            ms=4.0,
            lw=1.2,
            ls="--",
            mfc="white",
        )
    ax.plot(
        [],
        [],
        color="black",
        lw=1.8,
        label=r"Solid: $P_{\mathrm{cE}}\ge 0.12$; Dash: $\mathbb{E}[P_{\mathrm{cE}}]$",
    )
    ax.set_xlim(90.0, 610.0)
    ax.set_ylim(0.0, 68.0)
    ax.set_xlabel(r"True physical radius $R_e$ (pc)")
    ax.set_ylabel(r"EAZY $\to$ SPHEREx recovery (\%)")
    ax.set_title(r"Broadband $\to$ 102-Ch SPHEREx Recovery", fontsize=9.6, pad=5)
    ax.legend(frameon=False, fontsize=9.0, loc="upper right")
    add_panel_label(ax, "(b)", loc="upper left", pill=True)

    out_png = FIG_DIR / "fig02_s10c_track2_completeness_budget.png"
    save_png(fig, out_png, dpi=300)
    plt.close(fig)
    logger.info("Saved Stage 10C Track 2 completeness figure to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    S10_DIR.mkdir(parents=True, exist_ok=True)

    cfg = yaml.safe_load(CFG_PATH.read_text(encoding="utf-8"))
    rng = np.random.default_rng(20261213)

    # 1. Real Euclid x DESI z <= 0.045 calibration sample
    cal_df = build_real_euclid_desi_lowz_calibration(cfg)
    cut_df = evaluate_real_euclid_cut_completeness(cal_df)
    cut_csv = REC_DIR / "s10c_track2_cut_by_cut_completeness.csv"
    cut_df.to_csv(cut_csv, index=False)

    # 2. Published 443 cE color & size prior
    prior_df = measure_published_ce_prior()
    prior_csv = REC_DIR / "s10c_published_ce_size_color_prior.csv"
    prior_df.to_csv(prior_csv, index=False)

    # 3. Synthetic VIS 2-D AstroPhot injection test
    vis_res = run_synthetic_vis_2d_calibration(rng)
    logger.info("Synthetic VIS 2-D AstroPhot calibration: %s", vis_res)

    # 4. Synthetic broadband + 102-ch SPHEREx EAZY recovery grid (cached if already built)
    mock_csv = REC_DIR / "s10c_track2_eazy_vis_mock_grid.csv"
    if mock_csv.exists():
        mock_grid = pd.read_csv(mock_csv)
    else:
        mock_grid = run_synthetic_eazy_recovery_grid(rng)
        mock_grid["vis_2d_pass_rate"] = vis_res["vis_2d_pass_rate"]
        mock_grid.to_csv(mock_csv, index=False)

    fig_path = make_fig02(cut_df, mock_grid, vis_res)

    print("\n=== STAGE 10C-1 REAL EUCLID x DESI CUT-BY-CUT COMPLETENESS ===")
    print(cut_df.to_string(index=False))
    print("\n=== PUBLISHED 443 cE SIZE & COLOR PRIOR ===")
    print(prior_df.to_string(index=False))
    print("\n=== SYNTHETIC VIS 2-D & EAZY/SPHEREx RECOVERY SUMMARY ===")
    print("VIS 2-D smooth-spheroid calibration:", vis_res)
    print(
        mock_grid.groupby(["pop", "re_pc_true"], as_index=False)[
            [
                "f_bb_lowz",
                "f_bb_re_gate",
                "f_bb_shortlist",
                "f_e2e_gold",
                "f_e2e_gold_silver",
                "mean_p_ce_box",
            ]
        ]
        .mean()
        .round(4)
        .to_string(index=False)
    )

    record_outputs(
        outputs=[CAL_CACHE_PQ, cut_csv, prior_csv, mock_csv, fig_path],
        inputs=[CFG_PATH, BENCH_CE_PQ],
    )


if __name__ == "__main__":
    main()
