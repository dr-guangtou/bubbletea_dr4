"""Calibrated multi-template EAZY (eazy-py) photo-z ablation and P(z) audit (Stage 6B).

Runs controlled EAZY photo-z experiments across:
  1. Our 36-object Euclid DR1 + SPHEREx + Gaia DR4 XP master sample
     (12 bright Gold + 1 Silver + 8 Fornax UCDs + 9 DESI/SDSS compact galaxies +
     6 Milky Way K/M calibration stars):
       - ``EAZY_102ch_flat``   : Optical + Gaia XP + Euclid + 102-ch SPHEREx LVF (flat prior)
       - ``EAZY_102ch_prior``  : Same filters + EAZY H-band luminosity prior (tests low-z bias!)
       - ``EAZY_binned_flat``  : Optical + Gaia XP + Euclid + 15-band composite SPHEREx (flat)
       - ``EAZY_noSPX_flat``   : Optical + Gaia XP + Euclid ONLY (measures SPHEREx value added)
       - ``EAZY_SPXonly_flat`` : 102-ch SPHEREx ONLY (0.75-5.0 um, flat prior)
       - ``PHOENIX_stars``     : EAZY built-in PHOENIX stellar template chi2 comparison
  2. An independent 200-galaxy local ``sdss48k`` low-z benchmark (z = 0.03-0.06,
     100 passive + 100 younger/PSB) using 102-ch SPHEREx-only photometry to measure
     high-N PIT and 68%/95% credible-interval calibration at z < 0.1.

Calibrates a single transparent posterior temperature factor ``gamma`` strictly on the
spectroscopic controls so nominal 68% and 95% P(z) credible intervals match empirical
coverage, then computes calibrated local-Universe probabilities P_cal(D < 30 Mpc) and
P_cal(z < 0.02) for every candidate and control.

Outputs (under ``~/data/gaia/storage/s06_photoz/`` and ``records/s06_photoz_structure/``):
  - ``s06b_eazy_master_results_v1.parquet``
  - ``s06b_eazy_pz_grids_v1.npz``
  - ``s06b_sdss48k_200_results_v1.parquet``
  - ``s06b_calibration_summary_v1.json``
  - ``records/s06_photoz_structure/s06b_photoz_ablation_metrics.csv``
  - ``records/s06_photoz_structure/s06b_gold_calibrated_pz.csv``
"""

from __future__ import annotations

import argparse
import json
import logging
import os
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.table import Table
from dust_extinction.parameter_averages import G23

from bubbletea_dr4.config import RECORDS_DIR, STORAGE_DIR

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s06b_eazy")

S05_DIR = STORAGE_DIR / "s05_spherex"
S06_DIR = STORAGE_DIR / "s06_photoz"
EAZY_REPO = S06_DIR / "eazy-photoz"
FILTER_RES = S06_DIR / "filters" / "s06b_filters.res"
FILTER_MANIFEST = S06_DIR / "filters" / "s06b_filter_manifest.json"
EAZY_WORK = S06_DIR / "eazy_runs"
SDSS48K_DIR = Path.home() / "data" / "spherex" / "spherex_sdss48k_phot"
OUT_REC_DIR = RECORDS_DIR / "s06_photoz_structure"

# Effective wavelengths (um) for Galactic extinction correction (G23, R_V = 3.1)
BAND_WL_UM: dict[str, float] = {
    "decam_g": 0.4820,
    "decam_r": 0.6423,
    "decam_i": 0.7807,
    "decam_z": 0.9159,
    "ps1_g": 0.4849,
    "ps1_r": 0.6201,
    "ps1_i": 0.7535,
    "ps1_z": 0.8674,
    "ps1_y": 0.9628,
    "euclid_vis": 0.7103,
    "euclid_y": 1.0831,
    "euclid_j": 1.3635,
    "euclid_h": 1.7680,
    "wise_w1": 3.3682,
    "wise_w2": 4.6179,
}

_EXT_MODEL = G23(Rv=3.1)


def deredden_factor(wl_um: float, ebv_sf11: float) -> float:
    """Return multiplicative flux dereddening factor 10^(+0.4 A_lambda) via G23."""
    if not np.isfinite(ebv_sf11) or ebv_sf11 <= 0.0:
        return 1.0
    w = float(np.clip(wl_um, 0.12, 30.0))
    av = 3.1 * float(ebv_sf11)
    a_lam = float(_EXT_MODEL(w * u.micron)) * av
    return float(10.0 ** (0.4 * a_lam))


def load_manifest() -> dict[str, Any]:
    return json.loads(FILTER_MANIFEST.read_text(encoding="utf-8"))


def build_36obj_photometry_table(manifest: dict[str, Any]) -> tuple[pd.DataFrame, dict[str, int]]:
    """Build uniform AB uJy dereddened photometry table for all cached Stage 6A objects."""
    master = pd.read_parquet(S06_DIR / "s06a_master_sample_v1.parquet")
    master["source_id"] = master["source_id"].astype(str)

    xp_pq = S06_DIR / "s06a_gaia_xp_calibrated_v1.parquet"
    if not xp_pq.exists():
        xp_pq = S05_DIR / "s05d_gaia_xp_calibrated_v1.parquet"
    xp_df = pd.read_parquet(xp_pq) if xp_pq.exists() else pd.DataFrame()
    if not xp_df.empty:
        xp_df["source_id"] = xp_df["source_id"].astype(str)

    spx_102 = manifest["spherex_102_channels"]
    spx_15 = manifest["spherex_15_med_bands"]
    xp_8 = manifest["gaia_xp_8_bands"]
    std_ids = manifest["standard_ids"]

    sch_wls = np.array([c["wl_um"] for c in spx_102], dtype=float)

    # Map band column prefix -> EAZY filter ID
    band_to_fid: dict[str, int] = {
        "decam_g": std_ids["decam_g"],
        "decam_r": std_ids["decam_r"],
        "decam_i": std_ids["decam_i"],
        "decam_z": std_ids["decam_z"],
        "ps1_g": std_ids["ps1_g"],
        "ps1_r": std_ids["ps1_r"],
        "ps1_i": std_ids["ps1_i"],
        "ps1_z": std_ids["ps1_z"],
        "ps1_y": std_ids["ps1_y"],
        "euclid_vis": std_ids["euclid_vis"],
        "euclid_y": std_ids["euclid_y"],
        "euclid_j": std_ids["euclid_j"],
        "euclid_h": std_ids["euclid_h"],
        "wise_w1": std_ids["wise_w1"],
        "wise_w2": std_ids["wise_w2"],
    }
    for rec in spx_102:
        band_to_fid[rec["name"]] = int(rec["filter_id"])
    for rec in spx_15:
        band_to_fid[rec["name"]] = int(rec["filter_id"])
    for rec in xp_8:
        band_to_fid[rec["name"]] = int(rec["filter_id"])

    rows = []
    for idx_obj, r in master.iterrows():
        sid = str(r.source_id)
        exp_pq = S05_DIR / "results" / f"per_exposure_{sid}.parquet"
        has_spx = exp_pq.exists()
        ebv = float(r.ebv_sf11) if pd.notna(r.ebv_sf11) else 0.02

        row_d: dict[str, Any] = {
            "id": int(idx_obj) + 1,
            "source_id": sid,
            "group": str(r.group),
            "sample_role": str(r.sample_role),
            "z_spec": float(r.spec_z_true) if pd.notna(r.spec_z_true) else -1.0,
            "has_spherex": bool(has_spx),
            "ebv_sf11": ebv,
        }
        # Initialize all fluxes/errors to -99 (EAZY missing sentinel)
        for b in band_to_fid:
            row_d[f"f_{b}"] = -99.0
            row_d[f"e_{b}"] = -99.0

        # 1. Optical Legacy DR10 (DECam) + Pan-STARRS1 (prefer DECam when both exist, else PS1)
        has_ls = pd.notna(r.f_ls_r_ujy) and float(r.f_ls_r_ujy) > 0
        if has_ls:
            for b in ("g", "r", "i", "z"):
                fl = float(getattr(r, f"f_ls_{b}_ujy", np.nan))
                er = float(getattr(r, f"e_ls_{b}_ujy", np.nan))
                if np.isfinite(fl) and fl > 0 and np.isfinite(er) and er > 0:
                    fac = deredden_factor(BAND_WL_UM[f"decam_{b}"], ebv)
                    f_c = fl * fac
                    e_c = np.hypot(er * fac, 0.03 * f_c)
                    row_d[f"f_decam_{b}"] = f_c
                    row_d[f"e_decam_{b}"] = e_c
        else:
            for b in ("g", "r", "i", "z", "y"):
                fl = float(getattr(r, f"f_ps1_{b}_ujy", np.nan))
                er = float(getattr(r, f"e_ps1_{b}_ujy", np.nan))
                if np.isfinite(fl) and fl > 0 and np.isfinite(er) and er > 0:
                    fac = deredden_factor(BAND_WL_UM[f"ps1_{b}"], ebv)
                    f_c = fl * fac
                    e_c = np.hypot(er * fac, 0.03 * f_c)
                    row_d[f"f_ps1_{b}"] = f_c
                    row_d[f"e_ps1_{b}"] = e_c

        # 2. Euclid DR1 VIS (flux_detection_total) + NISP Y/J/H (templfit: morphology-matched total)
        euc_pairs = [
            ("euclid_vis", "flux_detection_total", "fluxerr_detection_total"),
            ("euclid_y", "flux_y_templfit", "fluxerr_y_templfit"),
            ("euclid_j", "flux_j_templfit", "fluxerr_j_templfit"),
            ("euclid_h", "flux_h_templfit", "fluxerr_h_templfit"),
        ]
        for bname, fc, ec in euc_pairs:
            fl = float(getattr(r, fc, np.nan))
            er = float(getattr(r, ec, np.nan))
            if np.isfinite(fl) and fl > 0:
                fac = deredden_factor(BAND_WL_UM[bname], ebv)
                f_c = fl * fac
                e_raw = er * fac if (np.isfinite(er) and er > 0) else 0.03 * f_c
                row_d[f"f_{bname}"] = f_c
                row_d[f"e_{bname}"] = np.hypot(e_raw, 0.03 * f_c)

        # 3. Gaia DR4 XP synthetic 8 medium bands (400-960 nm)
        if not xp_df.empty:
            sub_xp = xp_df[xp_df["source_id"] == sid]
            if not sub_xp.empty:
                wl_nm_arr = (
                    sub_xp["wl_nm"].to_numpy(dtype=float)
                    if "wl_nm" in sub_xp.columns
                    else sub_xp["wl_um"].to_numpy(dtype=float) * 1000.0
                )
                err_col = "flux_err_ujy" if "flux_err_ujy" in sub_xp.columns else "err_ujy"
                fl_arr = sub_xp["flux_ujy"].to_numpy(dtype=float)
                er_arr = sub_xp[err_col].to_numpy(dtype=float)
                for xrec in xp_8:
                    m_x = (
                        (wl_nm_arr >= xrec["wl_min_nm"])
                        & (wl_nm_arr < xrec["wl_max_nm"])
                        & np.isfinite(fl_arr)
                        & np.isfinite(er_arr)
                        & (er_arr > 0)
                    )
                    if m_x.sum() >= 3:
                        fx = fl_arr[m_x]
                        ex = er_arr[m_x]
                        w = 1.0 / (ex**2)
                        fm = float(np.sum(w * fx) / np.sum(w))
                        ef = float(1.0 / np.sqrt(np.sum(w)))
                        es = float(np.std(fx, ddof=1) / np.sqrt(len(fx)))
                        fac = deredden_factor(xrec["wl_eff_um"], ebv)
                        f_c = fm * fac
                        e_c = np.hypot(max(ef, es) * fac, 0.05 * max(abs(f_c), 1.0))
                        row_d[f"f_{xrec['name']}"] = f_c
                        row_d[f"e_{xrec['name']}"] = e_c

        # 4. Deblended SPHEREx per-exposure -> 102 exact LVF channels + 15 composite medium bands
        f_spx_3p3 = np.nan
        e_spx_3p3 = np.nan
        if has_spx:
            pe = pd.read_parquet(exp_pq)
            if "screen_reason" in pe.columns:
                sr = pe["screen_reason"].fillna("").astype(str).str.strip()
                pe = pe[sr == ""].copy()
            # Filter finite exposures with positive error (flux_model_ujy from spherex_psb)
            fl_col = "flux_model_ujy" if "flux_model_ujy" in pe.columns else "flux_ujy"
            er_col = "flux_model_err_ujy" if "flux_model_err_ujy" in pe.columns else "flux_err_ujy"
            pe = pe[
                np.isfinite(pe["cwave_um"])
                & np.isfinite(pe[fl_col])
                & np.isfinite(pe[er_col])
                & (pe[er_col] > 0)
            ].copy()
            if not pe.empty:
                cwave = pe["cwave_um"].to_numpy(dtype=float)
                fl_e = pe[fl_col].to_numpy(dtype=float)
                er_e = pe[er_col].to_numpy(dtype=float)
                # Map each exposure to its nearest of the 102 DR1 channels
                nearest_ch = np.argmin(np.abs(cwave[:, None] - sch_wls[None, :]), axis=1)
                for ch_i, crec in enumerate(spx_102):
                    sel = nearest_ch == ch_i
                    if not np.any(sel):
                        continue
                    # Only include exposures within 1.2 * bandwidth of the channel center
                    sel = sel & (np.abs(cwave - crec["wl_um"]) <= 1.2 * crec["bandwidth_um"])
                    if not np.any(sel):
                        continue
                    fx = fl_e[sel]
                    ex = er_e[sel]
                    w = 1.0 / (ex**2)
                    fm = float(np.sum(w * fx) / np.sum(w))
                    ef = float(1.0 / np.sqrt(np.sum(w)))
                    es = float(np.std(fx, ddof=1) / np.sqrt(len(fx))) if len(fx) >= 3 else 0.0
                    fac = deredden_factor(crec["wl_um"], ebv)
                    f_c = fm * fac
                    e_c = np.hypot(max(ef, es) * fac, 0.05 * max(abs(f_c), 5.0))
                    row_d[f"f_{crec['name']}"] = f_c
                    row_d[f"e_{crec['name']}"] = e_c

                # 15 composite medium bands
                for mrec in spx_15:
                    sel = (cwave >= mrec["wl_min_um"]) & (cwave < mrec["wl_max_um"])
                    if not np.any(sel):
                        continue
                    fx = fl_e[sel]
                    ex = er_e[sel]
                    w = 1.0 / (ex**2)
                    fm = float(np.sum(w * fx) / np.sum(w))
                    ef = float(1.0 / np.sqrt(np.sum(w)))
                    es = float(np.std(fx, ddof=1) / np.sqrt(len(fx))) if len(fx) >= 3 else 0.0
                    fac = deredden_factor(mrec["wl_eff_um"], ebv)
                    f_c = fm * fac
                    e_c = np.hypot(max(ef, es) * fac, 0.04 * max(abs(f_c), 5.0))
                    row_d[f"f_{mrec['name']}"] = f_c
                    row_d[f"e_{mrec['name']}"] = e_c
                    if mrec["name"] == "SPX_M12_3p30":
                        f_spx_3p3, e_spx_3p3 = f_c, e_c

        # 5. AllWISE W1/W2 (include ONLY when unblended vs deblended SPHEREx 3.3 um!)
        w1_blended = False
        if pd.notna(r.f_w1_ujy) and float(r.f_w1_ujy) > 0:
            fac_w1 = deredden_factor(BAND_WL_UM["wise_w1"], ebv)
            f_w1 = float(r.f_w1_ujy) * fac_w1
            e_w1 = np.hypot(float(r.e_w1_ujy) * fac_w1, 0.05 * f_w1)
            if np.isfinite(f_spx_3p3) and np.isfinite(e_spx_3p3):
                diff_sig = (f_w1 - f_spx_3p3) / np.hypot(e_w1, e_spx_3p3)
                if diff_sig > 3.0 and (f_w1 / max(f_spx_3p3, 1.0) > 1.5):
                    w1_blended = True
            if not w1_blended:
                row_d["f_wise_w1"] = f_w1
                row_d["e_wise_w1"] = e_w1
                if pd.notna(r.f_w2_ujy) and float(r.f_w2_ujy) > 0:
                    fac_w2 = deredden_factor(BAND_WL_UM["wise_w2"], ebv)
                    f_w2 = float(r.f_w2_ujy) * fac_w2
                    e_w2 = np.hypot(float(r.e_w2_ujy) * fac_w2, 0.05 * f_w2)
                    row_d["f_wise_w2"] = f_w2
                    row_d["e_wise_w2"] = e_w2
        row_d["wise_blended_masked"] = bool(w1_blended)
        rows.append(row_d)

    phot_df = pd.DataFrame(rows)
    logger.info(
        "Built photometry table: %d objects (%d with SPHEREx, %d WISE-blended masked).",
        len(phot_df),
        int(phot_df["has_spherex"].sum()),
        int(phot_df["wise_blended_masked"].sum()),
    )
    return phot_df, band_to_fid


def run_one_eazy_config(
    run_name: str,
    phot_df: pd.DataFrame,
    use_bands: list[str],
    band_to_fid: dict[str, int],
    *,
    apply_prior: bool = False,
    prior_filter: int = 413,
    sys_err: float = 0.03,
    run_phoenix: bool = False,
    reuse_tempfilt: Any = None,
) -> tuple[pd.DataFrame, np.ndarray, np.ndarray, dict[str, Any], Any]:
    """Run eazy.photoz.PhotoZ on phot_df for a specified filter subset and prior setting."""
    import eazy
    from eazy import photoz

    os.environ["EAZYCODE"] = str(EAZY_REPO)
    eazy.set_data_path(str(EAZY_REPO))

    run_dir = EAZY_WORK / run_name
    run_dir.mkdir(parents=True, exist_ok=True)
    # Symlink templates directory into run_dir so EAZY relative template paths resolve cleanly
    tpl_link = run_dir / "templates"
    if not tpl_link.exists():
        tpl_link.symlink_to(EAZY_REPO / "templates")

    # Write FITS catalog + translate file
    cols = ["id", "z_spec"]
    trans_lines = []
    for b in use_bands:
        cols.extend([f"f_{b}", f"e_{b}"])
        fid = band_to_fid[b]
        trans_lines.append(f"f_{b} F{fid}")
        trans_lines.append(f"e_{b} E{fid}")

    cat_tbl = Table.from_pandas(phot_df[cols].copy())
    cat_fits = run_dir / f"{run_name}_cat.fits"
    trans_file = run_dir / f"{run_name}.translate"
    cat_tbl.write(cat_fits, format="fits", overwrite=True)
    trans_file.write_text("\n".join(trans_lines) + "\n", encoding="utf-8")

    # Change into run_dir cleanly for EAZY execution
    cwd_orig = os.getcwd()
    try:
        os.chdir(run_dir)
        params: dict[str, Any] = {
            "CATALOG_FILE": str(cat_fits),
            "CATALOG_FORMAT": "fits",
            "FILTERS_RES": str(FILTER_RES),
            "TEMPLATES_FILE": "templates/fsps_full/tweak_fsps_QSF_12_v3.param",
            "TEMP_ERR_FILE": "templates/TEMPLATE_ERROR.v2.0.zfourge",
            "TEMP_ERR_A2": 0.20,
            "SYS_ERR": sys_err,
            "APPLY_PRIOR": "y" if apply_prior else "n",
            "PRIOR_FILE": "templates/prior_F160W_TAO.dat",
            "PRIOR_FILTER": prior_filter,
            "PRIOR_ABZP": 23.9,
            "Z_MIN": 0.000,
            "Z_MAX": 1.000,
            "Z_STEP": 0.002,
            "Z_STEP_TYPE": 0,
            "FIX_ZSPEC": "n",
            "MAIN_OUTPUT_FILE": f"{run_name}.eazypy",
            "VERBOSITY": 0,
        }
        pz = photoz.PhotoZ(
            param_file=None,
            translate_file=str(trans_file),
            zeropoint_file=None,
            params=params,
            load_prior=apply_prior,
            load_products=False,
            n_proc=6,
            tempfilt=reuse_tempfilt,
        )
        pz.fit_catalog(n_proc=6, verbose=False, prior=apply_prior)

        zgrid = np.asarray(pz.zgrid, dtype=float)
        # Extract full log-likelihood / log-posterior grid
        # Note: pz.lnp includes prior if apply_prior else flat chi2 likelihood (-0.5 * chi2)
        lnp = np.asarray(pz.lnp, dtype=float)
        # Replace -inf/nan safely
        lnp_clean = np.where(np.isfinite(lnp), lnp, -1e9)
        lnp_shift = lnp_clean - np.max(lnp_clean, axis=1, keepdims=True)
        pdf = np.exp(np.clip(lnp_shift, -700.0, 0.0))
        area = np.trapezoid(pdf, zgrid, axis=1)
        pdf = np.where(area[:, None] > 0, pdf / area[:, None], 1.0 / (zgrid[-1] - zgrid[0]))

        # Optional built-in PHOENIX stellar template fit on the exact same filters
        star_chi2 = np.full(len(phot_df), np.nan)
        star_nuse = np.full(len(phot_df), np.nan)
        star_teff = np.full(len(phot_df), np.nan)
        if run_phoenix:
            try:
                pz.fit_phoenix_stars(wave_lim=[3500.0, 5.0e4])
                if hasattr(pz, "star_chi2"):
                    sc_raw = np.asarray(pz.star_chi2, dtype=float)
                    if sc_raw.ndim == 2:
                        best_ix = np.nanargmin(sc_raw, axis=1)
                        star_chi2 = np.nanmin(sc_raw, axis=1)
                    else:
                        best_ix = np.zeros(len(phot_df), dtype=int)
                        star_chi2 = sc_raw
                if hasattr(pz, "star_nusefilt"):
                    star_nuse = np.asarray(pz.star_nusefilt, dtype=float)
                if hasattr(pz, "star_templates") and sc_raw.ndim == 2:
                    for j, ix in enumerate(best_ix):
                        if 0 <= int(ix) < len(pz.star_templates):
                            name_t = str(pz.star_templates[int(ix)].name)
                            for tok in name_t.replace("-", "_").replace("t", "_").split("_"):
                                if tok.isdigit() and 400 <= int(tok) <= 15000:
                                    star_teff[j] = float(tok)
                                    break
            except Exception as exc:  # noqa: BLE001
                logger.warning("[%s] PHOENIX star fit skipped: %s", run_name, str(exc)[:120])

        res_df = summarize_pdf_table(
            phot_df[["source_id", "group", "sample_role", "z_spec"]].copy(),
            zgrid,
            lnp_clean,
            gamma=1.0,
            prefix=run_name,
        )
        res_df[f"{run_name}_chi2_best"] = np.asarray(pz.chi2_best, dtype=float)
        res_df[f"{run_name}_nusefilt"] = np.asarray(pz.nusefilt, dtype=int)
        res_df[f"{run_name}_zml"] = np.asarray(pz.zml, dtype=float)
        res_df[f"{run_name}_zbest"] = np.asarray(pz.zbest, dtype=float)
        if run_phoenix:
            res_df["phoenix_star_chi2"] = star_chi2
            res_df["phoenix_star_nuse"] = star_nuse
            res_df["phoenix_star_teff"] = star_teff
            res_df["dchi2_star_minus_gal"] = star_chi2 - np.asarray(pz.chi2_best, dtype=float)
        meta = {"run_name": run_name, "n_bands": len(use_bands), "apply_prior": apply_prior}
        tf_obj = pz.tempfilt
    finally:
        os.chdir(cwd_orig)
    return res_df, zgrid, lnp_clean, meta, tf_obj


def pdf_from_lnp(zgrid: np.ndarray, lnp: np.ndarray, gamma: float = 1.0) -> np.ndarray:
    """Compute normalized P(z) from log-posterior lnp with temperature scaling gamma >= 1."""
    scaled = lnp / max(float(gamma), 1e-3)
    shifted = scaled - np.max(scaled, axis=1, keepdims=True)
    raw = np.exp(np.clip(shifted, -700.0, 0.0))
    area = np.trapezoid(raw, zgrid, axis=1)
    return np.where(area[:, None] > 0, raw / area[:, None], 1.0 / (zgrid[-1] - zgrid[0]))


def summarize_pdf_table(
    base_df: pd.DataFrame,
    zgrid: np.ndarray,
    lnp: np.ndarray,
    *,
    gamma: float = 1.0,
    prefix: str = "pz",
) -> pd.DataFrame:
    """Compute point estimates, 68%/95% intervals, PIT, and local-UCD probabilities from lnp."""
    pdf = pdf_from_lnp(zgrid, lnp, gamma=gamma)
    dz = np.diff(zgrid)
    out = base_df.copy().reset_index(drop=True)
    n_obj = len(out)
    z_med = np.full(n_obj, np.nan)
    z_map = np.full(n_obj, np.nan)
    z_lo68 = np.full(n_obj, np.nan)
    z_hi68 = np.full(n_obj, np.nan)
    z_lo95 = np.full(n_obj, np.nan)
    z_hi95 = np.full(n_obj, np.nan)
    p_lt_007 = np.full(n_obj, np.nan)  # D < 30 Mpc
    p_lt_020 = np.full(n_obj, np.nan)  # D < 88 Mpc
    p_lt_050 = np.full(n_obj, np.nan)
    pit = np.full(n_obj, np.nan)

    for i in range(n_obj):
        p = pdf[i]
        cdf = np.concatenate([[0.0], np.cumsum(0.5 * (p[:-1] + p[1:]) * dz)])
        if cdf[-1] > 0:
            cdf /= cdf[-1]
        z_map[i] = float(zgrid[int(np.argmax(p))])
        z_med[i] = float(np.interp(0.50, cdf, zgrid))
        z_lo68[i] = float(np.interp(0.16, cdf, zgrid))
        z_hi68[i] = float(np.interp(0.84, cdf, zgrid))
        z_lo95[i] = float(np.interp(0.025, cdf, zgrid))
        z_hi95[i] = float(np.interp(0.975, cdf, zgrid))
        p_lt_007[i] = float(np.interp(0.007, zgrid, cdf))
        p_lt_020[i] = float(np.interp(0.020, zgrid, cdf))
        p_lt_050[i] = float(np.interp(0.050, zgrid, cdf))
        zs = float(out.at[i, "z_spec"])
        if np.isfinite(zs) and zs >= 0.0:
            pit[i] = float(np.interp(zs, zgrid, cdf))

    out[f"{prefix}_zmap"] = z_map
    out[f"{prefix}_zmed"] = z_med
    out[f"{prefix}_z16"] = z_lo68
    out[f"{prefix}_z84"] = z_hi68
    out[f"{prefix}_z025"] = z_lo95
    out[f"{prefix}_z975"] = z_hi95
    out[f"{prefix}_sig68"] = 0.5 * (z_hi68 - z_lo68)
    out[f"{prefix}_p_lt_0p007"] = p_lt_007
    out[f"{prefix}_p_lt_0p020"] = p_lt_020
    out[f"{prefix}_p_lt_0p050"] = p_lt_050
    out[f"{prefix}_pit"] = pit
    return out


def calibrate_posterior_gamma(
    zgrid: np.ndarray, lnp: np.ndarray, z_spec: np.ndarray, mask: np.ndarray
) -> tuple[float, dict[str, float]]:
    """Find temperature factor gamma >= 1 matching nominal 68% and 95% coverage on controls."""
    idx = np.where(mask & np.isfinite(z_spec) & (z_spec >= 0.0))[0]
    if len(idx) < 5:
        return 1.0, {"n_cal": int(len(idx)), "cov68_raw": np.nan, "cov95_raw": np.nan}

    dz = np.diff(zgrid)

    def _cov(gam: float) -> tuple[float, float]:
        pdf = pdf_from_lnp(zgrid, lnp[idx], gamma=gam)
        c68, c95 = 0, 0
        for j, i_obj in enumerate(idx):
            p = pdf[j]
            cdf = np.concatenate([[0.0], np.cumsum(0.5 * (p[:-1] + p[1:]) * dz)])
            if cdf[-1] > 0:
                cdf /= cdf[-1]
            u_val = float(np.interp(z_spec[i_obj], zgrid, cdf))
            # Handle z_spec near z=0 boundary cleanly (one-sided upper bound if z<0.006)
            if z_spec[i_obj] <= 0.006:
                if u_val <= 0.68:
                    c68 += 1
                if u_val <= 0.95:
                    c95 += 1
            else:
                if 0.16 <= u_val <= 0.84:
                    c68 += 1
                if 0.025 <= u_val <= 0.975:
                    c95 += 1
        return c68 / len(idx), c95 / len(idx)

    c68_raw, c95_raw = _cov(1.0)
    grid_gam = np.concatenate([np.linspace(1.0, 5.0, 41), np.linspace(5.5, 25.0, 40)])
    best_g = 1.0
    best_loss = 1e9
    for g in grid_gam:
        c68, c95 = _cov(float(g))
        loss = (c68 - 0.68) ** 2 + (c95 - 0.95) ** 2
        if loss < best_loss:
            best_loss = loss
            best_g = float(g)
    c68_cal, c95_cal = _cov(best_g)
    return best_g, {
        "n_cal": int(len(idx)),
        "gamma": best_g,
        "cov68_raw": c68_raw,
        "cov95_raw": c95_raw,
        "cov68_cal": c68_cal,
        "cov95_cal": c95_cal,
    }


def compute_metrics(
    z_phot: np.ndarray,
    z_spec: np.ndarray,
    z16: np.ndarray,
    z84: np.ndarray,
    z025: np.ndarray,
    z975: np.ndarray,
) -> dict[str, float]:
    """Compute standard photo-z accuracy and interval coverage metrics."""
    m = np.isfinite(z_phot) & np.isfinite(z_spec) & (z_spec >= 0.0)
    if m.sum() == 0:
        return {}
    dz = (z_phot[m] - z_spec[m]) / (1.0 + z_spec[m])
    bias = float(np.median(dz))
    nmad = float(1.4826 * np.median(np.abs(dz - bias)))
    out05 = float(np.mean(np.abs(dz) > 0.05))
    out15 = float(np.mean(np.abs(dz) > 0.15))
    # One-sided bound for z_spec <= 0.006 (UCDs near z=0 boundary)
    in68 = np.where(
        z_spec[m] <= 0.006,
        z_spec[m] <= z84[m],
        (z_spec[m] >= z16[m]) & (z_spec[m] <= z84[m]),
    )
    in95 = np.where(
        z_spec[m] <= 0.006,
        z_spec[m] <= z975[m],
        (z_spec[m] >= z025[m]) & (z_spec[m] <= z975[m]),
    )
    return {
        "n": int(m.sum()),
        "bias": bias,
        "sigma_nmad": nmad,
        "outlier_0p05": out05,
        "outlier_0p15": out15,
        "cov68": float(np.mean(in68)),
        "cov95": float(np.mean(in95)),
        "med_sig68": float(np.median(0.5 * (z84[m] - z16[m]))),
    }


def run_sdss48k_200_benchmark(manifest: dict[str, Any]) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Run SPHEREx-only 102-ch EAZY photo-z benchmark on 200 local sdss48k galaxies."""
    if not (SDSS48K_DIR / "targets.parquet").exists():
        logger.warning("sdss48k directory not found; skipping 200-galaxy benchmark.")
        return pd.DataFrame(), {}

    logger.info("Building 200-galaxy local sdss48k (z=0.03-0.06) SPHEREx benchmark...")
    t_all = pd.read_parquet(SDSS48K_DIR / "targets.parquet")
    ebv_all = pd.read_parquet(SDSS48K_DIR / "ebv.parquet")
    t_all = t_all.merge(ebv_all[["target", "ebv"]], on="target", how="left")
    # Keep clean unique galaxies with >= 150 SPHEREx measurements and low extinction
    t_clean = t_all[
        (t_all["repeat_group"] == -1)
        & (~t_all["in_magellanic"].astype(bool))
        & (t_all["n_meas"] >= 180)
        & (t_all["ebv"] < 0.08)
    ].copy()
    rng = np.random.default_rng(42)
    passive = t_clean[t_clean["dn4000_emission_subtracted"] >= 1.70]
    younger = t_clean[t_clean["dn4000_emission_subtracted"] <= 1.55]
    p_idx = rng.choice(passive.index.to_numpy(), size=min(100, len(passive)), replace=False)
    y_idx = rng.choice(younger.index.to_numpy(), size=min(100, len(younger)), replace=False)
    sample = pd.concat([t_clean.loc[p_idx], t_clean.loc[y_idx]], ignore_index=True)
    target_ids = set(sample["target"].astype(int).tolist())

    # Read only needed columns for the 200 selected targets via pyarrow filter!
    import pyarrow.parquet as pq

    tbl_ph = pq.read_table(
        SDSS48K_DIR / "photometry.parquet",
        columns=["target", "wv_um", "opt_flux_uJy", "opt_flux_uJy_err", "converged"],
        filters=[("target", "in", sorted(target_ids))],
    )
    ph = tbl_ph.to_pandas()
    ph = ph[
        ph["converged"].astype(bool)
        & np.isfinite(ph["opt_flux_uJy"])
        & np.isfinite(ph["opt_flux_uJy_err"])
        & (ph["opt_flux_uJy_err"] > 0)
    ].copy()
    logger.info("  Loaded %d SPHEREx rows for %d sdss48k galaxies.", len(ph), len(sample))

    spx_102 = manifest["spherex_102_channels"]
    sch_wls = np.array([c["wl_um"] for c in spx_102], dtype=float)
    band_to_fid = {c["name"]: int(c["filter_id"]) for c in spx_102}
    use_bands = [c["name"] for c in spx_102]

    rows = []
    ph_groups = dict(tuple(ph.groupby("target")))
    for idx_g, r in sample.iterrows():
        tid = int(r.target)
        ebv = float(r.ebv) if pd.notna(r.ebv) else 0.02
        rd: dict[str, Any] = {
            "id": idx_g + 1,
            "source_id": str(r.source_id),
            "group": (
                "SDSS48k_Passive"
                if float(r.dn4000_emission_subtracted) >= 1.70
                else "SDSS48k_YoungPSB"
            ),
            "sample_role": "sdss48k",
            "z_spec": float(r.redshift),
            "dn4000": float(r.dn4000_emission_subtracted),
            "log_mstar": float(r.log_stellar_mass_msun),
        }
        for b in use_bands:
            rd[f"f_{b}"] = -99.0
            rd[f"e_{b}"] = -99.0
        sub = ph_groups.get(tid)
        if sub is not None and not sub.empty:
            cw = sub["wv_um"].to_numpy(dtype=float)
            fl = sub["opt_flux_uJy"].to_numpy(dtype=float)
            er = sub["opt_flux_uJy_err"].to_numpy(dtype=float)
            nch = np.argmin(np.abs(cw[:, None] - sch_wls[None, :]), axis=1)
            for ci, crec in enumerate(spx_102):
                sel = (nch == ci) & (np.abs(cw - crec["wl_um"]) <= 1.2 * crec["bandwidth_um"])
                if not np.any(sel):
                    continue
                fx, ex = fl[sel], er[sel]
                w = 1.0 / (ex**2)
                fm = float(np.sum(w * fx) / np.sum(w))
                ef = float(1.0 / np.sqrt(np.sum(w)))
                es = float(np.std(fx, ddof=1) / np.sqrt(len(fx))) if len(fx) >= 3 else 0.0
                fac = deredden_factor(crec["wl_um"], ebv)
                f_c = fm * fac
                e_c = np.hypot(max(ef, es) * fac, 0.04 * max(abs(f_c), 5.0))
                rd[f"f_{crec['name']}"] = f_c
                rd[f"e_{crec['name']}"] = e_c
        rows.append(rd)

    s48_df = pd.DataFrame(rows)
    res_df, zgrid, lnp, _, _ = run_one_eazy_config(
        "sdss48k_spx102_flat",
        s48_df,
        use_bands,
        band_to_fid,
        apply_prior=False,
        sys_err=0.04,
        run_phoenix=False,
    )
    res_df["dn4000"] = s48_df["dn4000"].values
    res_df["log_mstar"] = s48_df["log_mstar"].values
    gam, cal_info = calibrate_posterior_gamma(
        zgrid, lnp, res_df["z_spec"].to_numpy(), np.ones(len(res_df), dtype=bool)
    )
    cal_df = summarize_pdf_table(
        res_df[["source_id", "group", "sample_role", "z_spec"]],
        zgrid,
        lnp,
        gamma=gam,
        prefix="cal",
    )
    for col in cal_df.columns:
        if col.startswith("cal_"):
            res_df[col] = cal_df[col].values

    m_raw = compute_metrics(
        res_df["sdss48k_spx102_flat_zmed"].to_numpy(),
        res_df["z_spec"].to_numpy(),
        res_df["sdss48k_spx102_flat_z16"].to_numpy(),
        res_df["sdss48k_spx102_flat_z84"].to_numpy(),
        res_df["sdss48k_spx102_flat_z025"].to_numpy(),
        res_df["sdss48k_spx102_flat_z975"].to_numpy(),
    )
    m_cal = compute_metrics(
        res_df["cal_zmed"].to_numpy(),
        res_df["z_spec"].to_numpy(),
        res_df["cal_z16"].to_numpy(),
        res_df["cal_z84"].to_numpy(),
        res_df["cal_z025"].to_numpy(),
        res_df["cal_z975"].to_numpy(),
    )
    logger.info(
        "sdss48k (N=%d, SPHEREx-only): bias=%+.4f NMAD=%.4f out05=%.1f%% "
        "| raw cov68=%.2f cov95=%.2f -> cal (gamma=%.2f) cov68=%.2f cov95=%.2f",
        m_raw["n"],
        m_raw["bias"],
        m_raw["sigma_nmad"],
        100.0 * m_raw["outlier_0p05"],
        m_raw["cov68"],
        m_raw["cov95"],
        gam,
        m_cal["cov68"],
        m_cal["cov95"],
    )
    res_df.to_parquet(S06_DIR / "s06b_sdss48k_200_results_v1.parquet", index=False)
    return res_df, {"raw": m_raw, "calibrated": m_cal, "gamma_info": cal_info}


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 6B calibrated EAZY photo-z pipeline.")
    parser.add_argument("--sdss48k-only", action="store_true", help="Run only 200-gal sdss48k.")
    args = parser.parse_args()

    OUT_REC_DIR.mkdir(parents=True, exist_ok=True)
    EAZY_WORK.mkdir(parents=True, exist_ok=True)
    manifest = load_manifest()

    # 1. Independent 200-galaxy sdss48k low-z SPHEREx benchmark (reuse cache if present)
    s48_pq = S06_DIR / "s06b_sdss48k_200_results_v1.parquet"
    s48_json = S06_DIR / "s06b_sdss48k_200_summary_v1.json"
    if (not args.sdss48k_only) and s48_pq.exists() and s48_json.exists():
        s48_res = pd.read_parquet(s48_pq)
        s48_summary = json.loads(s48_json.read_text(encoding="utf-8"))
        logger.info("Loaded cached sdss48k 200-galaxy benchmark (%d rows).", len(s48_res))
    else:
        s48_res, s48_summary = run_sdss48k_200_benchmark(manifest)
        s48_json.write_text(json.dumps(s48_summary, indent=2) + "\n", encoding="utf-8")
    if args.sdss48k_only:
        logger.info("Finished --sdss48k-only smoke benchmark cleanly.")
        return

    # 2. Full 36-object Euclid + SPHEREx + optical ablation matrix (uniform filters across all 36)
    phot_df, band_to_fid = build_36obj_photometry_table(manifest)
    opt_euc = (
        ["decam_g", "decam_r", "decam_i", "decam_z"]
        + ["ps1_g", "ps1_r", "ps1_i", "ps1_z", "ps1_y"]
        + ["euclid_vis", "euclid_y", "euclid_j", "euclid_h"]
    )
    xp_names = [x["name"] for x in manifest["gaia_xp_8_bands"]]
    spx_102_names = [c["name"] for c in manifest["spherex_102_channels"]]
    spx_15_names = [c["name"] for c in manifest["spherex_15_med_bands"]]
    wise_names = ["wise_w1", "wise_w2"]

    configs = [
        ("eazy_102ch_flat", opt_euc + spx_102_names + wise_names, False, True),
        ("eazy_102ch_prior", opt_euc + spx_102_names + wise_names, True, False),
        ("eazy_102ch_xp_flat", opt_euc + xp_names + spx_102_names + wise_names, False, False),
        ("eazy_binned_flat", opt_euc + spx_15_names + wise_names, False, False),
        ("eazy_nospx_flat", opt_euc + wise_names, False, False),
        ("eazy_spxonly_flat", spx_102_names, False, False),
    ]

    merged = phot_df[
        ["source_id", "group", "sample_role", "z_spec", "has_spherex", "wise_blended_masked"]
    ].copy()
    npz_store: dict[str, np.ndarray] = {}
    ablation_rows = []
    cal_summary: dict[str, Any] = {"sdss48k_200": s48_summary, "runs": {}}

    # Control mask: confirmed Fornax UCDs + DESI/SDSS spectroscopic compact galaxies
    ctrl_gal_ucd_mask = merged["sample_role"].isin(["control_ucd", "control_galaxy"]).to_numpy()
    ctrl_ucd_mask = (merged["sample_role"] == "control_ucd").to_numpy()
    ctrl_gal_mask = (merged["sample_role"] == "control_galaxy").to_numpy()
    z_spec_arr = merged["z_spec"].to_numpy(dtype=float)

    # Pass all superset bands to EAZY ONCE so tempfilt is integrated once (~2.5m)
    # and reused across all 6 ablation configs by masking non-selected bands to -99!
    superset_bands = opt_euc + xp_names + spx_102_names + spx_15_names + wise_names
    shared_tf: Any = None
    for rname, blist, prior_flag, do_phx in configs:
        logger.info(
            "Running EAZY config %-20s (%d active filters, prior=%s)...",
            rname,
            len(blist),
            prior_flag,
        )
        sub_phot = phot_df.copy()
        active_set = set(blist)
        for b in superset_bands:
            if b not in active_set:
                sub_phot[f"f_{b}"] = -99.0
                sub_phot[f"e_{b}"] = -99.0
        rdf, zgrid, lnp, _, tf_out = run_one_eazy_config(
            rname,
            sub_phot,
            superset_bands,
            band_to_fid,
            apply_prior=prior_flag,
            prior_filter=413,
            sys_err=0.03,
            run_phoenix=do_phx,
            reuse_tempfilt=shared_tf,
        )
        if shared_tf is None:
            shared_tf = tf_out
        npz_store["zgrid"] = zgrid
        npz_store[f"{rname}_lnp"] = lnp

        # Calibrate posterior temperature gamma on spectroscopic controls (UCDs + compact galaxies)
        gam, gam_info = calibrate_posterior_gamma(zgrid, lnp, z_spec_arr, ctrl_gal_ucd_mask)
        cal_df = summarize_pdf_table(
            merged[["source_id", "group", "sample_role", "z_spec"]],
            zgrid,
            lnp,
            gamma=gam,
            prefix=f"{rname}_cal",
        )
        for c in rdf.columns:
            if c not in merged.columns:
                merged[c] = rdf[c].values
        for c in cal_df.columns:
            if c not in merged.columns:
                merged[c] = cal_df[c].values
        npz_store[f"{rname}_pdf_raw"] = pdf_from_lnp(zgrid, lnp, gamma=1.0)
        npz_store[f"{rname}_pdf_cal"] = pdf_from_lnp(zgrid, lnp, gamma=gam)

        # Evaluate metrics overall (UCD+Gal), UCD-only, and Gal-only
        for sub_label, smask in [
            ("All_Controls_UCD+Gal", ctrl_gal_ucd_mask),
            ("Fornax_UCDs", ctrl_ucd_mask),
            ("DESI_SDSS_CompactGals", ctrl_gal_mask),
        ]:
            mr = compute_metrics(
                merged.loc[smask, f"{rname}_zmed"].to_numpy(),
                z_spec_arr[smask],
                merged.loc[smask, f"{rname}_z16"].to_numpy(),
                merged.loc[smask, f"{rname}_z84"].to_numpy(),
                merged.loc[smask, f"{rname}_z025"].to_numpy(),
                merged.loc[smask, f"{rname}_z975"].to_numpy(),
            )
            mc = compute_metrics(
                merged.loc[smask, f"{rname}_cal_zmed"].to_numpy(),
                z_spec_arr[smask],
                merged.loc[smask, f"{rname}_cal_z16"].to_numpy(),
                merged.loc[smask, f"{rname}_cal_z84"].to_numpy(),
                merged.loc[smask, f"{rname}_cal_z025"].to_numpy(),
                merged.loc[smask, f"{rname}_cal_z975"].to_numpy(),
            )
            ablation_rows.append(
                {
                    "run_name": rname,
                    "subset": sub_label,
                    "n_filters": len(blist),
                    "apply_prior": prior_flag,
                    "gamma_cal": gam,
                    "n_obj": mr.get("n", 0),
                    "bias": mr.get("bias", np.nan),
                    "sigma_nmad": mr.get("sigma_nmad", np.nan),
                    "outlier_0p05": mr.get("outlier_0p05", np.nan),
                    "outlier_0p15": mr.get("outlier_0p15", np.nan),
                    "cov68_raw": mr.get("cov68", np.nan),
                    "cov95_raw": mr.get("cov95", np.nan),
                    "cov68_cal": mc.get("cov68", np.nan),
                    "cov95_cal": mc.get("cov95", np.nan),
                    "med_sig68_raw": mr.get("med_sig68", np.nan),
                    "med_sig68_cal": mc.get("med_sig68", np.nan),
                }
            )
        cal_summary["runs"][rname] = gam_info
        logger.info(
            "  [%s] gamma=%.2f | UCD+Gal cov68: %.2f->%.2f | cov95: %.2f->%.2f",
            rname,
            gam,
            gam_info.get("cov68_raw", np.nan),
            gam_info.get("cov68_cal", np.nan),
            gam_info.get("cov95_raw", np.nan),
            gam_info.get("cov95_cal", np.nan),
        )

    # Also evaluate Euclid DR1 official NNPZ PHZ on the same control subsets for comparison!
    master_meta = pd.read_parquet(S06_DIR / "s06a_master_sample_v1.parquet")
    master_meta["source_id"] = master_meta["source_id"].astype(str)
    merged = merged.merge(
        master_meta[
            [
                "source_id",
                "ra",
                "dec",
                "g_mag_v35",
                "euclid_ie_mag",
                "euclid_sersic_re_arcsec",
                "euclid_ellipticity",
                "phz_median",
                "phz_70_lo",
                "phz_70_hi",
                "phz_95_lo",
                "phz_95_hi",
                "phz_classification",
                "spe_z",
                "spe_z_prob",
                "spe_class",
            ]
        ],
        on="source_id",
        how="left",
    )
    for sub_label, smask in [
        ("All_Controls_UCD+Gal", ctrl_gal_ucd_mask),
        ("Fornax_UCDs", ctrl_ucd_mask),
        ("DESI_SDSS_CompactGals", ctrl_gal_mask),
    ]:
        me = compute_metrics(
            merged.loc[smask, "phz_median"].to_numpy(),
            z_spec_arr[smask],
            merged.loc[smask, "phz_70_lo"].to_numpy(),
            merged.loc[smask, "phz_70_hi"].to_numpy(),
            merged.loc[smask, "phz_95_lo"].to_numpy(),
            merged.loc[smask, "phz_95_hi"].to_numpy(),
        )
        ablation_rows.append(
            {
                "run_name": "euclid_dr1_phz_nnpz",
                "subset": sub_label,
                "n_filters": 9,
                "apply_prior": True,
                "gamma_cal": 1.0,
                "n_obj": me.get("n", 0),
                "bias": me.get("bias", np.nan),
                "sigma_nmad": me.get("sigma_nmad", np.nan),
                "outlier_0p05": me.get("outlier_0p05", np.nan),
                "outlier_0p15": me.get("outlier_0p15", np.nan),
                "cov68_raw": me.get("cov68", np.nan),
                "cov95_raw": me.get("cov95", np.nan),
                "cov68_cal": me.get("cov68", np.nan),
                "cov95_cal": me.get("cov95", np.nan),
                "med_sig68_raw": me.get("med_sig68", np.nan),
                "med_sig68_cal": me.get("med_sig68", np.nan),
            }
        )

    ablation_df = pd.DataFrame(ablation_rows)
    ablation_df.to_csv(OUT_REC_DIR / "s06b_photoz_ablation_metrics.csv", index=False)
    merged.to_parquet(S06_DIR / "s06b_eazy_master_results_v1.parquet", index=False)
    np.savez_compressed(S06_DIR / "s06b_eazy_pz_grids_v1.npz", **npz_store)
    (S06_DIR / "s06b_calibration_summary_v1.json").write_text(
        json.dumps(cal_summary, indent=2) + "\n", encoding="utf-8"
    )

    # Export clean publication CSV for the 12 Gold + 1 Silver targets + key controls
    pub_cols = [
        "source_id",
        "group",
        "ra",
        "dec",
        "g_mag_v35",
        "euclid_ie_mag",
        "euclid_sersic_re_arcsec",
        "euclid_ellipticity",
        "z_spec",
        "wise_blended_masked",
        "eazy_102ch_flat_nusefilt",
        "eazy_102ch_flat_zmed",
        "eazy_102ch_flat_cal_zmed",
        "eazy_102ch_flat_cal_z16",
        "eazy_102ch_flat_cal_z84",
        "eazy_102ch_flat_cal_z975",
        "eazy_102ch_flat_cal_p_lt_0p007",
        "eazy_102ch_flat_cal_p_lt_0p020",
        "eazy_102ch_flat_cal_p_lt_0p050",
        "eazy_102ch_prior_zmed",
        "eazy_binned_flat_cal_zmed",
        "eazy_nospx_flat_cal_zmed",
        "phz_median",
        "spe_z",
        "spe_z_prob",
        "dchi2_star_minus_gal",
    ]
    pub_cols = [c for c in pub_cols if c in merged.columns]
    merged[pub_cols].sort_values(
        ["group", "eazy_102ch_flat_cal_p_lt_0p007"], ascending=[True, False]
    ).to_csv(OUT_REC_DIR / "s06b_gold_calibrated_pz.csv", index=False)
    logger.info("Saved Stage 6B EAZY results, P(z) grids, and CSV records cleanly.")


if __name__ == "__main__":
    main()
