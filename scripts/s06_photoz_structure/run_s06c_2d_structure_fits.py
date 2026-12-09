"""Run PSF-convolved 2-D Euclid DR1 VIS structural modeling (AstroPhot + imcascade MGE).

Fits every object in ``s06a_master_sample_v1.parquet`` (36 objects: 12 Gold + 1 Silver +
8 Fornax UCDs + 9 DESI/SDSS compact galaxies + 6 Milky Way K/M stars) on 51x51 px
(5.1"x5.1") MER VIS stamps using BOTH:
  - Official MER ``GRID-PSF-VIS`` (fetched via HTTP Range partial read)
  - Empirical in-tile ``PSF_STAR`` (median-stacked from isolated unsaturated stars)

Models per (object x PSF):
  1. ``PointSource`` (AstroPhot): 0-size null hypothesis.
  2. ``Sersic_low_n`` (AstroPhot): 2-D PSF-convolved Sersic with 0.5 <= n <= 1.5.
  3. ``Sersic_free_n`` (AstroPhot): 2-D PSF-convolved Sersic with 0.5 <= n <= 6.0.
  4. ``imcascade_MGE``: concentric 6-Gaussian expansion (non-parametric R_e,MGE).

Also runs a 48-object synthetic PSF-convolved injection grid (R_e = 0.00-0.35", I_E = 18.6
& 19.5) into real VIS sky noise to calibrate the empirical MER VIS resolution floor
``R_e_min`` and ``delta_BIC = BIC_PSF - BIC_ext`` threshold alongside the 6 real MW stars.

Outputs (under ``~/data/gaia/storage/s06_photoz/`` and ``records/s06_photoz_structure/``):
  - ``s06c_2d_structure_fits_v1.parquet``
  - ``s06c_injection_calibration_v1.parquet``
  - ``s06c_vis_2d_models_v1.npz``
  - ``records/s06_photoz_structure/s06c_euclid_vis_2d_summary.csv``
"""

from __future__ import annotations

import logging
import os
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import astrophot as ap
import imcascade
import numpy as np
import pandas as pd
import sep
import torch
from astropy.io import fits
from scipy.optimize import curve_fit

from bubbletea_dr4.config import RECORDS_DIR, STORAGE_DIR

torch.set_num_threads(1)

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s06c_2d_fit")

S06_DIR = STORAGE_DIR / "s06_photoz"
VIS_DIR = S06_DIR / "euclid_vis_bundles"
REC_DIR = RECORDS_DIR / "s06_photoz_structure"
PIX_SCALE = 0.1  # Euclid MER VIS mosaic pixel scale [arcsec/px]


def decompose_psf_3gauss(psf_2d: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Fit a 3-component concentric circular Gaussian model to a 21x21 VIS PSF for imcascade."""
    ny, nx = psf_2d.shape
    cy, cx = ny // 2, nx // 2
    yy, xx = np.mgrid[:ny, :nx]
    rr = np.hypot(xx - cx, yy - cy).ravel()
    z = np.maximum(psf_2d.astype(np.float64), 0.0)
    z /= max(float(np.sum(z)), 1e-12)

    def _psf3(
        r: np.ndarray, a1: float, s1: float, a2: float, s2: float, a3: float, s3: float
    ) -> np.ndarray:
        return (
            a1 * np.exp(-0.5 * (r / s1) ** 2)
            + a2 * np.exp(-0.5 * (r / s2) ** 2)
            + a3 * np.exp(-0.5 * (r / s3) ** 2)
        )

    p0 = [0.22, 0.78, 0.03, 1.45, 0.005, 3.2]
    try:
        popt, _ = curve_fit(
            _psf3,
            rr,
            z.ravel(),
            p0=p0,
            bounds=([0.0, 0.35, 0.0, 0.9, 0.0, 1.8], [2.0, 1.6, 1.0, 3.5, 0.5, 8.0]),
            maxfev=8000,
        )
        sigs = np.array([popt[1], popt[3], popt[5]], dtype=float)
        amps = np.array(
            [
                popt[0] * 2.0 * np.pi * popt[1] ** 2,
                popt[2] * 2.0 * np.pi * popt[3] ** 2,
                popt[4] * 2.0 * np.pi * popt[5] ** 2,
            ],
            dtype=float,
        )
        # Keep positive-weight components and renormalize
        keep = amps > 1e-5
        sigs, amps = sigs[keep], amps[keep]
        amps /= np.sum(amps)
        return sigs, amps
    except Exception:  # noqa: BLE001
        return np.array([0.85, 1.8]), np.array([0.88, 0.12])


def prepare_vis_stamp(
    sci_101: np.ndarray, rms_101: np.ndarray, flag_101: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Crop 51x51 stamp, subtract outer clipped sky, and mask unrelated neighbors."""
    sci = np.asarray(sci_101[25:76, 25:76], dtype=np.float64).copy()
    rms = np.asarray(rms_101[25:76, 25:76], dtype=np.float64).copy()
    flg = np.asarray(flag_101[25:76, 25:76], dtype=np.int32).copy()

    ny, nx = sci.shape
    cy, cx = ny // 2, nx // 2
    yy, xx = np.mgrid[:ny, :nx]
    rr = np.hypot(xx - cx, yy - cy)

    # Euclid MER BGSUB FLAG maps set high informational bits (>=2^4, e.g. bit 18/23/24 on >65% of
    # good sky pixels for single-dither CR repair / CCD gaps). Only mask true invalid/bad/saturated
    # pixels (bits 0..3: INVALID, HOT, COLD, SATUR) plus non-finite or non-positive RMS!
    bad = (~np.isfinite(sci)) | (~np.isfinite(rms)) | (rms <= 0) | ((flg & 0x0F) != 0)
    # Never mask the central 5x5 core unless non-finite or non-positive RMS
    bad = np.where(rr <= 2.5, (~np.isfinite(sci)) | (~np.isfinite(rms)) | (rms <= 0), bad)

    # Outer annulus sky pedestal
    sky_ann = (~bad) & (rr >= 18.0) & (rr <= 24.5)
    if sky_ann.sum() >= 30:
        vals = sci[sky_ann]
        med = float(np.median(vals))
        mad = 1.4826 * float(np.median(np.abs(vals - med)))
        keep_sky = np.abs(vals - med) <= 3.0 * max(mad, 1e-5)
        sky = float(np.median(vals[keep_sky])) if keep_sky.any() else med
        sky_rms = float(np.std(vals[keep_sky], ddof=1)) if keep_sky.sum() > 5 else mad
    else:
        sky = 0.0
        sky_rms = float(np.nanmedian(rms[~bad])) if np.any(~bad) else 0.05

    sci_sub = sci - sky
    # Neighbor segmentation via SEP on C-contiguous copy
    data_c = np.ascontiguousarray(np.where(bad, 0.0, sci_sub), dtype=np.float64)
    err_c = np.ascontiguousarray(np.where(bad, max(sky_rms, 1e-4), rms), dtype=np.float64)
    nbr_mask = np.zeros_like(bad, dtype=bool)
    try:
        objs, segmap = sep.extract(
            data_c,
            thresh=2.5,
            err=err_c,
            minarea=4,
            deblend_nthresh=32,
            deblend_cont=0.005,
            segmentation_map=True,
        )
        if len(objs) > 0:
            # Identify central target label (closest object to (cx, cy))
            dists = np.hypot(objs["x"] - cx, objs["y"] - cy)
            tgt_label = int(np.argmin(dists)) + 1
            for k in range(1, len(objs) + 1):
                if k == tgt_label:
                    continue
                if dists[k - 1] > 3.5:
                    nbr_mask |= segmap == k
    except Exception:  # noqa: BLE001
        pass

    full_mask = bad | nbr_mask
    # Fitting variance: RMS^2 + 1% fractional surface-brightness systematic floor (muse_fun recipe)
    rms_safe = np.where((~np.isfinite(rms)) | (rms <= 0), max(sky_rms, 1e-4), rms)
    var_fit = (rms_safe**2) + (0.01 * np.maximum(sci_sub, 0.0)) ** 2
    sci_clean = np.where(full_mask, 0.0, sci_sub)
    return sci_clean, var_fit, full_mask, sky, sky_rms


def fit_single_stamp(
    sci: np.ndarray,
    var: np.ndarray,
    mask: np.ndarray,
    psf_raw: np.ndarray,
    *,
    run_imcascade: bool = True,
) -> dict[str, Any]:
    """Fit PointSource, AstroPhot Sersic (low-n & free-n), and imcascade MGE on one 51x51 stamp."""
    psf = np.maximum(np.asarray(psf_raw, dtype=np.float64), 0.0)
    psf_sum = float(np.sum(psf))
    psf_norm = psf / max(psf_sum, 1e-12)

    valid = ~mask
    n_pix = int(np.sum(valid))
    ln_n = float(np.log(max(n_pix, 10)))

    # Initial flux & centroid inside central 9x9
    ny, nx = sci.shape
    yy, xx = np.mgrid[:ny, :nx]
    rr = np.hypot(xx - nx // 2, yy - ny // 2)
    core = valid & (rr <= 5.0)
    f_init = max(float(np.sum(sci[core])), 1.0)
    # AstroPhot plane coords: center of 51x51 stamp at pixelscale=0.1 is [2.55, 2.55]
    c_init = [0.5 * nx * PIX_SCALE, 0.5 * ny * PIX_SCALE]

    t_img = ap.image.TargetImage(
        data=sci,
        pixelscale=PIX_SCALE,
        variance=var,
        mask=mask,
        psf=psf_norm,
    )

    out: dict[str, Any] = {"n_pix": n_pix, "psf_sum_raw": psf_sum}

    # --- Model 1: PointSource (k = 3 params: x, y, flux) ---
    m_pt = ap.models.PointSource(name="pt", target=t_img, center=c_init, psf=t_img.psf)
    m_pt.initialize()
    c_pt_xy = list(c_init)
    f_pt = f_init
    try:
        ap.fit.LM(m_pt, verbose=0).fit()
        mod_pt = m_pt().data.detach().cpu().numpy()
        chi2_pt = float(np.sum(((sci[valid] - mod_pt[valid]) ** 2) / var[valid]))
        out["chi2_pt"] = chi2_pt
        out["bic_pt"] = chi2_pt + 3.0 * ln_n
        f_pt = max(float(m_pt["flux"].value), 1.0)
        c_pt_xy = m_pt["center"].value.detach().cpu().numpy().tolist()
        out["flux_pt"] = f_pt
        out["mod_pt"] = mod_pt.astype(np.float32)
    except Exception:  # noqa: BLE001
        out["chi2_pt"] = np.nan
        out["bic_pt"] = np.nan
        out["flux_pt"] = np.nan
        out["mod_pt"] = np.zeros_like(sci, dtype=np.float32)

    # --- Model 2A: AstroPhot Sersic low-n (0.5 <= n <= 1.5, k = 7 params) ---
    # --- Model 2B: AstroPhot Sersic free-n (0.5 <= n <= 6.0, k = 7 params) ---
    for tag, n_hi in (("low_n", 1.5), ("free_n", 6.0)):
        best_res = None
        for re_try in (0.02, 0.08, 0.22):
            m_s = ap.models.SersicGalaxy(
                name=f"sersic_{tag}",
                target=t_img,
                center=c_pt_xy,
                q=0.90,
                PA=0.5,
                n=1.0,
                Re=re_try,
                Ie=1.0,
                psf=t_img.psf,
            )
            # In AstroPhot 1.0 (caskade), active parameter bounds live on `.valid` (not `.limits`).
            m_s["n"].valid = (0.5, n_hi)
            m_s["Re"].valid = (0.005, 2.5)
            m_s["q"].valid = (0.2, 1.0)
            s_unit = float(m_s().data.sum())
            m_s["Ie"].value = f_pt / max(s_unit, 1e-6)
            try:
                ap.fit.LM(m_s, verbose=0).fit()
                mod_s = m_s().data.detach().cpu().numpy()
                chi2_s = float(np.sum(((sci[valid] - mod_s[valid]) ** 2) / var[valid]))
                if best_res is None or chi2_s < best_res["chi2"]:
                    re_val = float(m_s["Re"].value)
                    re_err = (
                        float(m_s["Re"].uncertainty)
                        if (
                            m_s["Re"].uncertainty is not None and np.isfinite(m_s["Re"].uncertainty)
                        )
                        else np.nan
                    )
                    best_res = {
                        "chi2": chi2_s,
                        "bic": chi2_s + 7.0 * ln_n,
                        "re": re_val,
                        "re_err": re_err,
                        "n": float(m_s["n"].value),
                        "q": float(m_s["q"].value),
                        "pa_deg": float(np.rad2deg(float(m_s["PA"].value)) % 180.0),
                        "flux": float(np.sum(mod_s)),
                        "mod": mod_s.astype(np.float32),
                    }
            except Exception:  # noqa: BLE001
                continue
        if best_res is not None:
            out[f"chi2_{tag}"] = best_res["chi2"]
            out[f"bic_{tag}"] = best_res["bic"]
            out[f"re_{tag}"] = best_res["re"]
            out[f"re_err_{tag}"] = best_res["re_err"]
            out[f"n_{tag}"] = best_res["n"]
            out[f"q_{tag}"] = best_res["q"]
            out[f"pa_{tag}"] = best_res["pa_deg"]
            out[f"flux_{tag}"] = best_res["flux"]
            out[f"mod_{tag}"] = best_res["mod"]
        else:
            for k in ("chi2", "bic", "re", "re_err", "n", "q", "pa", "flux"):
                out[f"{k}_{tag}"] = np.nan
            out[f"mod_{tag}"] = np.zeros_like(sci, dtype=np.float32)

    # --- Model 3: imcascade concentric 6-Gaussian MGE (non-parametric R_e) ---
    if run_imcascade:
        try:
            psf_sig, psf_a = decompose_psf_3gauss(psf_norm)
            sigs = np.array([0.30, 0.60, 1.20, 2.40, 4.80, 9.60], dtype=float)
            w_im = np.where(valid, 1.0 / np.sqrt(var), 0.0)
            fit_im = imcascade.Fitter(
                sci,
                sigs,
                psf_sig,
                psf_a,
                weight=w_im,
                mask=mask.astype(bool),
                sky_model=False,
                verbose=False,
            )
            p_min = fit_im.run_ls_min()
            ir = imcascade.ImcascadeResults(fit_im)
            re_mge_arcsec = float(ir.calc_r50()) * PIX_SCALE
            mod_mge = np.asarray(fit_im.make_model(p_min), dtype=np.float64)
            chi2_mge = float(np.sum(((sci[valid] - mod_mge[valid]) ** 2) / var[valid]))
            out["re_mge"] = re_mge_arcsec
            out["q_mge"] = float(p_min[2])
            out["chi2_mge"] = chi2_mge
            out["bic_mge"] = chi2_mge + len(p_min) * ln_n
            out["flux_mge"] = float(np.sum(mod_mge))
            out["mod_mge"] = mod_mge.astype(np.float32)
        except Exception as exc:  # noqa: BLE001
            logger.debug("imcascade fit error: %s", exc)
            for k in ("re_mge", "q_mge", "chi2_mge", "bic_mge", "flux_mge"):
                out[k] = np.nan
            out["mod_mge"] = np.zeros_like(sci, dtype=np.float32)

    # Delta BIC = BIC_PSF - BIC_ext (positive means extended model is statistically preferred!)
    out["dbic_low_n"] = float(out["bic_pt"] - out["bic_low_n"])
    out["dbic_free_n"] = float(out["bic_pt"] - out["bic_free_n"])
    out["dbic_mge"] = float(out["bic_pt"] - out.get("bic_mge", np.nan))
    out["flux_core_raw"] = f_init
    return out


def _fit_one_injection_task(
    task: tuple[float, float, int, float, np.ndarray, np.ndarray, int],
) -> dict[str, Any]:
    """Worker for one synthetic injection trial."""
    torch.set_num_threads(1)
    ie_mag, re_true, trial, med_rms, truth_img, psf_norm, seed = task
    rng = np.random.default_rng(seed)
    mask_zero = np.zeros((51, 51), dtype=bool)
    sig_pix = np.sqrt(med_rms**2 + np.maximum(truth_img, 0.0) * 0.015)
    obs = truth_img + rng.normal(0.0, sig_pix)
    var_obs = sig_pix**2 + (0.01 * np.maximum(obs, 0.0)) ** 2
    res = fit_single_stamp(obs, var_obs, mask_zero, psf_norm, run_imcascade=True)
    return {
        "ie_mag_true": ie_mag,
        "re_true_arcsec": re_true,
        "trial": trial,
        "re_low_n": res["re_low_n"],
        "n_low_n": res["n_low_n"],
        "re_free_n": res["re_free_n"],
        "re_mge": res["re_mge"],
        "dbic_low_n": res["dbic_low_n"],
        "dbic_free_n": res["dbic_free_n"],
        "dbic_mge": res["dbic_mge"],
    }


def run_synthetic_injection_grid(
    ref_rms: np.ndarray, ref_psf: np.ndarray, zp: float, *, n_workers: int = 4
) -> pd.DataFrame:
    """Inject PSF-convolved Sersic models (0.00-0.35\") into VIS noise to calibrate R_e_min."""
    logger.info(
        "Running 48-object synthetic VIS resolution-floor injection grid (%d workers)...", n_workers
    )
    psf_norm = np.maximum(ref_psf.astype(np.float64), 0.0)
    psf_norm /= float(np.sum(psf_norm))
    med_rms = float(np.nanmedian(ref_rms))
    var_base = np.full((51, 51), med_rms**2, dtype=np.float64)

    re_grid = [0.00, 0.02, 0.04, 0.06, 0.08, 0.12, 0.20, 0.35]
    mag_grid = [18.6, 19.5]
    tasks = []
    seed_i = 20261209

    for ie_mag in mag_grid:
        flux_tot = 10.0 ** ((zp - ie_mag) / 2.5)
        for re_true in re_grid:
            dummy = ap.image.TargetImage(
                data=np.zeros((51, 51), dtype=np.float64),
                pixelscale=PIX_SCALE,
                variance=var_base,
                psf=psf_norm,
            )
            if re_true == 0.0:
                m_true = ap.models.PointSource(
                    name="truth",
                    target=dummy,
                    center=[2.55, 2.55],
                    flux=flux_tot,
                    psf=dummy.psf,
                )
            else:
                m_true = ap.models.SersicGalaxy(
                    name="truth",
                    target=dummy,
                    center=[2.55, 2.55],
                    q=0.92,
                    PA=0.4,
                    n=1.0,
                    Re=re_true,
                    Ie=1.0,
                    psf=dummy.psf,
                )
            truth_raw = m_true().data.detach().cpu().numpy()
            raw_sum = float(np.sum(truth_raw))
            if raw_sum <= 0.0 or not np.isfinite(raw_sum):
                raise RuntimeError(
                    f"Synthetic truth model has invalid sum={raw_sum} at Re={re_true}"
                )
            truth_img = truth_raw * (flux_tot / raw_sum)

            for trial in range(3):
                seed_i += 1
                tasks.append((ie_mag, re_true, trial, med_rms, truth_img, psf_norm, seed_i))

    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as pool:
            rows = list(pool.map(_fit_one_injection_task, tasks))
    else:
        rows = [_fit_one_injection_task(t) for t in tasks]
    inj_df = pd.DataFrame(rows)
    logger.info("Synthetic injection grid complete (%d trials).", len(inj_df))
    return inj_df


def _fit_one_object_task(
    task: tuple[dict[str, Any], np.ndarray],
) -> tuple[dict[str, Any], dict[str, np.ndarray]] | None:
    """Worker to fit one real Euclid VIS bundle with both GRID-PSF and empirical STAR-PSF."""
    torch.set_num_threads(1)
    r_dict, median_star_psf = task
    sid = str(r_dict["source_id"])
    p_b = VIS_DIR / f"s06c_vis_bundle_{sid}.fits"
    if not p_b.exists():
        return None
    with fits.open(p_b) as hdul:
        sci_101 = np.asarray(hdul["SCI"].data, dtype=np.float64)
        rms_101 = np.asarray(hdul["RMS"].data, dtype=np.float64)
        flg_101 = np.asarray(hdul["FLAG"].data, dtype=np.int32)
        psf_grid = np.asarray(hdul["PSF_GRID"].data, dtype=np.float64)
        psf_star = np.asarray(hdul["PSF_STAR"].data, dtype=np.float64)
        hdr = hdul["SCI"].header

    sci, var, mask, sky, sky_rms = prepare_vis_stamp(sci_101, rms_101, flg_101)
    has_intile_star = bool(np.all(np.isfinite(psf_star)) and float(np.sum(psf_star)) > 0.5)
    psf_star_use = psf_star if has_intile_star else median_star_psf

    res_g = fit_single_stamp(sci, var, mask, psf_grid, run_imcascade=True)
    res_s = fit_single_stamp(sci, var, mask, psf_star_use, run_imcascade=True)

    arrays = {
        f"{sid}_sci": sci.astype(np.float32),
        f"{sid}_var": var.astype(np.float32),
        f"{sid}_mask": mask.astype(np.uint8),
        f"{sid}_psf_grid": psf_grid.astype(np.float32),
        f"{sid}_psf_star": psf_star_use.astype(np.float32),
        f"{sid}_mod_pt_star": res_s["mod_pt"],
        f"{sid}_mod_lown_star": res_s["mod_low_n"],
        f"{sid}_mod_mge_star": res_s["mod_mge"],
    }

    re_star_low = res_s["re_low_n"]
    re_grid_low = res_g["re_low_n"]
    re_star_mge = res_s["re_mge"]
    re_grid_mge = res_g["re_mge"]
    psf_sys_low = abs(re_grid_low - re_star_low)
    psf_sys_mge = abs(re_grid_mge - re_star_mge)
    mod_sys = abs(re_star_low - re_star_mge)

    row_out = {
        "source_id": sid,
        "group": str(r_dict["group"]),
        "sample_role": str(r_dict["sample_role"]),
        "euclid_ie_mag": float(r_dict["euclid_ie_mag"]),
        "mer_sersic_re_arcsec": float(r_dict["euclid_sersic_re_arcsec"]),
        "mer_ellipticity": float(r_dict["euclid_ellipticity"]),
        "grid_fwhm_arcsec": float(hdr.get("PSFGFWHM", np.nan)),
        "grid_stamp_sum": float(hdr.get("PSFGSUM", np.nan)),
        "star_fwhm_arcsec": float(hdr.get("PSFSFWHM", np.nan)),
        "n_psf_stars": int(hdr.get("NPSFSTAR", 0)),
        "psf_star_source": "in_tile" if has_intile_star else "median_fallback",
        "sky_pedestal": sky,
        "sky_rms": sky_rms,
        "n_pix": res_s["n_pix"],
        "star_chi2_pt": res_s["chi2_pt"],
        "star_bic_pt": res_s["bic_pt"],
        "star_re_low_n": re_star_low,
        "star_re_err_low_n": res_s["re_err_low_n"],
        "star_n_low_n": res_s["n_low_n"],
        "star_q_low_n": res_s["q_low_n"],
        "star_pa_low_n": res_s["pa_low_n"],
        "star_dbic_low_n": res_s["dbic_low_n"],
        "star_re_free_n": res_s["re_free_n"],
        "star_n_free_n": res_s["n_free_n"],
        "star_q_free_n": res_s["q_free_n"],
        "star_dbic_free_n": res_s["dbic_free_n"],
        "star_re_mge": re_star_mge,
        "star_q_mge": res_s["q_mge"],
        "star_dbic_mge": res_s["dbic_mge"],
        "grid_re_low_n": re_grid_low,
        "grid_n_low_n": res_g["n_low_n"],
        "grid_dbic_low_n": res_g["dbic_low_n"],
        "grid_re_free_n": res_g["re_free_n"],
        "grid_n_free_n": res_g["n_free_n"],
        "grid_dbic_free_n": res_g["dbic_free_n"],
        "grid_re_mge": re_grid_mge,
        "grid_dbic_mge": res_g["dbic_mge"],
        "sigma_re_psf_low_n": psf_sys_low,
        "sigma_re_psf_mge": psf_sys_mge,
        "sigma_re_model_sys": mod_sys,
        "re_adopted_arcsec": float(0.5 * (re_star_low + re_star_mge))
        if np.isfinite(re_star_mge)
        else re_star_low,
        "re_adopted_err_arcsec": float(
            np.sqrt(
                np.clip(
                    res_s["re_err_low_n"] if np.isfinite(res_s["re_err_low_n"]) else 0.01,
                    0.005,
                    0.25,
                )
                ** 2
                + psf_sys_low**2
                + (0.5 * mod_sys) ** 2
            )
        ),
    }
    return row_out, arrays


def main() -> None:
    REC_DIR.mkdir(parents=True, exist_ok=True)
    master = pd.read_parquet(S06_DIR / "s06a_master_sample_v1.parquet")
    master["source_id"] = master["source_id"].astype(str)
    inv = pd.read_parquet(S06_DIR / "s06c_vis_psf_inventory_v1.parquet")
    inv["source_id"] = inv["source_id"].astype(str)

    # Build a clean median fallback empirical star PSF across all valid in-tile stacks
    valid_star_psfs = []
    for sid in inv["source_id"]:
        p_b = VIS_DIR / f"s06c_vis_bundle_{sid}.fits"
        if not p_b.exists():
            continue
        with fits.open(p_b) as hdul:
            ps = np.asarray(hdul["PSF_STAR"].data, dtype=np.float64)
            if np.all(np.isfinite(ps)) and float(np.sum(ps)) > 0.5:
                valid_star_psfs.append(ps / float(np.sum(ps)))
    median_star_psf = (
        np.median(np.asarray(valid_star_psfs), axis=0)
        if valid_star_psfs
        else np.zeros((21, 21), dtype=np.float64)
    )
    if float(np.sum(median_star_psf)) > 0:
        median_star_psf /= float(np.sum(median_star_psf))
    logger.info("Loaded %d / %d valid in-tile empirical star PSFs.", len(valid_star_psfs), len(inv))

    t0_all = time.time()
    n_workers = min(4, max(1, (os.cpu_count() or 2) // 2))
    logger.info("Fitting %d real VIS bundles with %d parallel workers...", len(master), n_workers)

    # Grab reference RMS/PSF/ZP from first valid in-tile star bundle for synthetic injections
    ref_rms_for_inj = None
    ref_psf_for_inj = None
    ref_zp_for_inj = 24.5
    for sid in master["source_id"]:
        p_b = VIS_DIR / f"s06c_vis_bundle_{sid}.fits"
        if not p_b.exists():
            continue
        with fits.open(p_b) as hdul:
            psf_s = np.asarray(hdul["PSF_STAR"].data, dtype=np.float64)
            if np.all(np.isfinite(psf_s)) and float(np.sum(psf_s)) > 0.5:
                _, var_r, _, _, _ = prepare_vis_stamp(
                    np.asarray(hdul["SCI"].data, dtype=np.float64),
                    np.asarray(hdul["RMS"].data, dtype=np.float64),
                    np.asarray(hdul["FLAG"].data, dtype=np.int32),
                )
                ref_rms_for_inj = np.sqrt(var_r)
                ref_psf_for_inj = psf_s.copy()
                ref_zp_for_inj = float(hdul["SCI"].header.get("MAGZERO", 24.5))
                break

    obj_tasks = [(r._asdict(), median_star_psf) for r in master.itertuples(index=False)]
    fit_rows = []
    model_arrays: dict[str, np.ndarray] = {}
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        for idx, res_pair in enumerate(pool.map(_fit_one_object_task, obj_tasks), start=1):
            if res_pair is None:
                continue
            row_out, arrays = res_pair
            fit_rows.append(row_out)
            model_arrays.update(arrays)
            logger.info(
                '[%2d/%2d] %-19s (%-17s) | STAR-PSF Re: low_n=%.3f"(n=%.2f) '
                'MGE=%.3f" dBIC=%.0f | GRID Re=%.3f" (MER=%.3f")',
                idx,
                len(master),
                row_out["source_id"],
                row_out["group"],
                row_out["star_re_low_n"],
                row_out["star_n_low_n"],
                row_out["star_re_mge"] if np.isfinite(row_out["star_re_mge"]) else -1.0,
                row_out["star_dbic_low_n"],
                row_out["grid_re_low_n"],
                row_out["mer_sersic_re_arcsec"],
            )

    fits_df = pd.DataFrame(fit_rows)

    # Calibrate empirical resolution classification from MW stars + synthetic injections!
    inj_df = run_synthetic_injection_grid(
        ref_rms_for_inj, ref_psf_for_inj, ref_zp_for_inj, n_workers=n_workers
    )
    inj_df.to_parquet(S06_DIR / "s06c_injection_calibration_v1.parquet", index=False)

    # Resolution floor from BOTH real MW stars and synthetic Re=0 injections
    mw_stars = fits_df[fits_df["sample_role"] == "control_star"]
    inj_pt = inj_df[inj_df["re_true_arcsec"] == 0.0]
    re_floor_star = float(np.nanmax(mw_stars["re_adopted_arcsec"])) if not mw_stars.empty else 0.04
    re_low_star_max = float(np.nanmax(mw_stars["star_re_low_n"])) if not mw_stars.empty else 0.04
    dbic_mge_star_max = float(np.nanmax(mw_stars["star_dbic_mge"])) if not mw_stars.empty else 0.0
    logger.info(
        'Empirical MW star ceiling (N=%d): max Re_adopted=%.4f" (low_n=%.4f"), '
        "max dBIC_low_n=%.1f, max dBIC_mge=%.1f | "
        'Synthetic Re=0 max Re_low_n=%.4f", max dBIC_low_n=%.1f',
        len(mw_stars),
        re_floor_star,
        re_low_star_max,
        float(np.nanmax(mw_stars["star_dbic_low_n"])),
        dbic_mge_star_max,
        float(inj_pt["re_low_n"].max()),
        float(inj_pt["dbic_low_n"].max()),
    )

    # Assign transparent resolution status anchored directly to empirical MW stars & injections:
    # Real bright stars have Re_adopted <= 0.042" and dBIC_mge < 0 (even when sub-pixel core PSF
    # variation gives modest AstroPhot dBIC_low_n). Therefore a genuinely resolved source must
    # exceed BOTH the empirical size floor (Re >= max(0.065", 1.5*max_MW_star)) AND positive MGE
    # + AstroPhot preference over PointSource!
    re_secure = max(0.065, re_floor_star * 1.5)
    re_marginal = max(0.045, re_floor_star * 1.15)
    dbic_mge_req = max(25.0, dbic_mge_star_max + 25.0)

    def _classify_res(row: pd.Series) -> str:
        re_a = float(row["re_adopted_arcsec"])
        re_l = float(row["star_re_low_n"])
        db_l = float(row["star_dbic_low_n"])
        db_m = float(row["star_dbic_mge"]) if np.isfinite(row["star_dbic_mge"]) else db_l
        if re_a >= re_secure and re_l >= 0.055 and db_l >= 100.0 and db_m >= dbic_mge_req:
            return "Resolved"
        if re_a >= re_marginal and db_l >= 30.0 and db_m >= max(15.0, dbic_mge_star_max + 15.0):
            return "Marginally_Resolved"
        return "Unresolved_StarLike"

    fits_df["vis_resolution_status"] = fits_df.apply(_classify_res, axis=1)
    fits_df.to_parquet(S06_DIR / "s06c_2d_structure_fits_v1.parquet", index=False)
    np.savez_compressed(S06_DIR / "s06c_vis_2d_models_v1.npz", **model_arrays)

    # Export clean CSV summary to records/
    csv_cols = [
        "source_id",
        "group",
        "euclid_ie_mag",
        "grid_fwhm_arcsec",
        "star_fwhm_arcsec",
        "n_psf_stars",
        "mer_sersic_re_arcsec",
        "star_re_low_n",
        "star_n_low_n",
        "star_q_low_n",
        "star_dbic_low_n",
        "star_re_free_n",
        "star_n_free_n",
        "star_re_mge",
        "star_dbic_mge",
        "grid_re_low_n",
        "grid_re_mge",
        "sigma_re_psf_low_n",
        "sigma_re_model_sys",
        "re_adopted_arcsec",
        "re_adopted_err_arcsec",
        "vis_resolution_status",
    ]
    fits_df[csv_cols].to_csv(REC_DIR / "s06c_euclid_vis_2d_summary.csv", index=False)
    logger.info(
        "Completed Stage 6C 2-D fits for %d objects in %.1f min. Resolution breakdown: %s",
        len(fits_df),
        (time.time() - t0_all) / 60.0,
        fits_df["vis_resolution_status"].value_counts().to_dict(),
    )


if __name__ == "__main__":
    main()
