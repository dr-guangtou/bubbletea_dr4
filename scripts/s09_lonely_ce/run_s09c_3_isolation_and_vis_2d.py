"""Phase 9C-3 (Track 2 Flagship): 3-D Host Isolation & 0.1" Euclid VIS 2-D Structural Modeling.

Evaluates rigorous 3-D host isolation on the Phase 9C-2 Track 2 broadband-EAZY shortlist across
``1,809.5 deg^2`` of Euclid DR1 lonely sky using our 42,925-host Stage 7B + 2MRS catalog (both at
standard ``|dv| <= 1,000 km/s`` AND conservative photo-z safety window ``|dv| <= 4,500 km/s``),
cross-checks against all 443 published cEs, and for all isolated Track 2 finalists:
  1. Fetches Euclid DR1 MER ``0.1"`` VIS ``101x101`` (``10.1"x10.1"``) cutouts + RMS + FLAG +
     GRID-PSF + empirical in-tile STAR-PSF (with HTTP 206 range-read fallback).
  2. Fits 2-D PSF-convolved ``AstroPhot`` PointSource + free-n Sersic (``0.5 <= n <= 6.0``)
     and non-parametric ``imcascade`` MGE directly on the full ``10.1"x10.1"`` VIS stamp so bright
     ``R_e ~ 0.5"-1.8"`` cE wings are never clipped.
  3. Fetches ``2'x2'`` Legacy DR10 wide environment stamps (where covered) and renders
     ``fig03_s09c_track2_euclid_vis_mosaic.png`` for mandatory visual auditing of spiral arms,
     clumps, tidal tails, mergers, and uncatalogued bright host galaxies.

Outputs:
  - ``~/data/gaia/storage/s09_lonely_ce/s09c_3_isolated_vis_2d_v1.parquet``
  - ``records/s09_lonely_ce/s09c_3_isolated_vis_2d.csv``
  - ``figures/s09_lonely_ce/fig03_s09c_track2_euclid_vis_mosaic.png``
"""

from __future__ import annotations

import concurrent.futures
import logging
import sys
import threading
import time
import warnings
from pathlib import Path
from typing import Any

import astrophot as ap
import imcascade
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import sep
import torch
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS
from PIL import Image

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import FIGURES_DIR, PROJECT_ROOT, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.isolation_3d import evaluate_3d_isolation
from bubbletea_dr4.plotting import add_scale_bar, save_png, use_paper_style
from bubbletea_dr4.provenance import record_outputs

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s06_photoz_structure"))
from fetch_s06c_euclid_vis_and_psfs import (  # noqa: E402
    build_empirical_star_psf,
    fetch_cutout_fits,
    fetch_rms_and_grid_psf,
    range_get,
    read_remote_header,
    resolve_tile_products,
)
from run_s06c_2d_structure_fits import decompose_psf_3gauss  # noqa: E402

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s09c_3_iso_vis")

S09_DIR = STORAGE_DIR / "s09_lonely_ce"
VIS_DIR = S09_DIR / "track2_vis_bundles"
ENV_DIR = S09_DIR / "track2_env_cutouts"
REC_DIR = RECORDS_DIR / "s09_lonely_ce"
FIG_DIR = FIGURES_DIR / "s09_lonely_ce"

SHORT_PQ = S09_DIR / "s09c_2_track2_shortlist_v1.parquet"
HOSTS_3D_PQ = S09_DIR / "s09a_unified_3d_hosts_z0p06_v1.parquet"
BENCH_CE_PQ = S09_DIR / "s09a_published_ce_benchmark_v1.parquet"
OUT_PQ = S09_DIR / "s09c_3_isolated_vis_2d_v1.parquet"

LS_CUTOUT_URL = "https://www.legacysurvey.org/viewer/cutout.jpg"
PIX_SCALE = 0.1
MAX_VIS_QUEUE = 40


def prepare_ce_vis_stamp_101(
    sci_101: np.ndarray, rms_101: np.ndarray, flag_101: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    """Prepare full 101x101 (10.1"x10.1") VIS stamp with outer-annulus sky and neighbor mask."""
    sci = np.asarray(sci_101, dtype=np.float64).copy()
    rms = np.asarray(rms_101, dtype=np.float64).copy()
    flg = np.asarray(flag_101, dtype=np.int32).copy()

    ny, nx = sci.shape
    cy, cx = ny // 2, nx // 2
    yy, xx = np.mgrid[:ny, :nx]
    rr = np.hypot(xx - cx, yy - cy)

    bad = (~np.isfinite(sci)) | (~np.isfinite(rms)) | (rms <= 0) | ((flg & 0x0F) != 0)
    bad = np.where(rr <= 3.0, (~np.isfinite(sci)) | (~np.isfinite(rms)) | (rms <= 0), bad)

    # Outer annulus 3.5"-4.8" sky pedestal (safe for cE up to R_e ~ 1.8")
    sky_ann = (~bad) & (rr >= 35.0) & (rr <= 48.0)
    if int(np.sum(sky_ann)) >= 30:
        vals = sci[sky_ann]
        med = float(np.nanmedian(vals))
        mad = float(np.nanmedian(np.abs(vals - med))) * 1.4826
        keep = np.abs(vals - med) <= 3.0 * max(mad, 1e-6)
        sky = float(np.nanmedian(vals[keep])) if np.any(keep) else med
    else:
        sky = float(np.nanmedian(sci[~bad])) if np.any(~bad) else 0.0
    sci_sub = sci - sky

    # Mask unrelated neighbor sources detected by SEP outside central 8 px
    nb_mask = np.zeros_like(bad, dtype=bool)
    try:
        arr = np.ascontiguousarray(np.where(bad, 0.0, sci_sub), dtype=np.float64)
        rms_med = float(np.nanmedian(rms[~bad])) if np.any(~bad) else 0.05
        objs, seg = sep.extract(arr, thresh=3.0, err=rms_med, minarea=6, segmentation_map=True)
        c_lbl = int(seg[cy, cx])
        for i_obj, o in enumerate(objs, start=1):
            if i_obj == c_lbl:
                continue
            d_c = np.hypot(float(o["x"]) - cx, float(o["y"]) - cy)
            if d_c > 8.0:
                nb_mask |= seg == i_obj
    except Exception:  # noqa: BLE001
        pass

    mask = bad | nb_mask
    var = np.where(mask, 1e6, np.maximum(rms, 1e-4) ** 2)
    sci_clean = np.where(np.isfinite(sci_sub), sci_sub, 0.0)
    return sci_clean, var, mask, sky, float(np.nanmedian(rms[~bad])) if np.any(~bad) else np.nan


def fit_ce_2d_vis(
    sci: np.ndarray, var: np.ndarray, mask: np.ndarray, psf: np.ndarray
) -> tuple[dict[str, Any], np.ndarray]:
    """Fit AstroPhot PointSource + free-n Sersic + imcascade MGE on a 101x101 VIS stamp."""
    ny, nx = sci.shape
    cy, cx = ny // 2, nx // 2
    yy, xx = np.mgrid[:ny, :nx]
    rr = np.hypot(xx - cx, yy - cy)
    valid = ~mask

    psf_n = np.maximum(np.asarray(psf, dtype=np.float64), 0.0)
    psf_n /= max(float(np.sum(psf_n)), 1e-12)
    n_pix = int(np.sum(valid))
    ln_n = float(np.log(max(n_pix, 10)))
    flux_tot = max(float(np.sum(sci[valid & (rr <= 25.0)])), 1.0)
    c_init = [0.5 * nx * PIX_SCALE, 0.5 * ny * PIX_SCALE]

    r_grid = np.linspace(1.0, 25.0, 49)
    flux_r = np.array([float(np.sum(sci[valid & (rr <= r0)])) for r0 in r_grid])
    half_idx = np.where(flux_r >= 0.5 * max(flux_r[-1], 1e-3))[0]
    re_guess_arcsec = (
        float(np.clip(r_grid[half_idx[0]] * PIX_SCALE, 0.15, 2.2)) if len(half_idx) else 0.50
    )

    t_img = ap.image.TargetImage(
        data=sci,
        pixelscale=PIX_SCALE,
        variance=var,
        mask=mask,
        psf=psf_n,
    )

    # 1. PointSource null model
    bic_psf = np.nan
    c_pt_xy = list(c_init)
    f_pt = flux_tot
    try:
        m_pt = ap.models.PointSource(name="pt", target=t_img, center=c_init, psf=t_img.psf)
        m_pt.initialize()
        ap.fit.LM(m_pt, verbose=0).fit()
        mod_p = m_pt().data.detach().cpu().numpy()
        chi2_p = float(np.sum(((sci[valid] - mod_p[valid]) ** 2) / var[valid]))
        bic_psf = chi2_p + 3.0 * ln_n
        c_pt_xy = m_pt["center"].value.detach().cpu().numpy().tolist()
        f_pt = max(float(m_pt["flux"].value), flux_tot)
    except Exception:  # noqa: BLE001
        pass

    # 2. Free-n Sersic model (0.5 <= n <= 6.0, 0.03" <= R_e <= 3.5")
    res: dict[str, Any] = {
        "vis_re_sersic_arcsec": np.nan,
        "vis_n_sersic": np.nan,
        "vis_q_sersic": np.nan,
        "vis_rchi2_sersic": np.nan,
        "vis_dbic_psf_minus_sersic": np.nan,
        "vis_resid_frac_core": np.nan,
        "vis_re_mge_arcsec": np.nan,
        "vis_q_mge": np.nan,
    }
    resid_img = np.zeros_like(sci)
    best_chi2 = np.inf
    for re_try in (re_guess_arcsec, 0.25, 0.85):
        try:
            m_ser = ap.models.SersicGalaxy(
                name="ce_sersic",
                target=t_img,
                center=c_pt_xy,
                q=0.85,
                PA=0.5,
                n=2.0,
                Re=re_try,
                Ie=1.0,
                psf=t_img.psf,
            )
            m_ser["n"].valid = (0.5, 6.0)
            m_ser["Re"].valid = (0.03, 3.5)
            m_ser["q"].valid = (0.20, 1.0)
            s_unit = float(m_ser().data.sum())
            m_ser["Ie"].value = f_pt / max(s_unit, 1e-6)
            ap.fit.LM(m_ser, verbose=0).fit()
            mod_s = m_ser().data.detach().cpu().numpy()
            cur_resid = sci - mod_s
            chi2_s = float(np.sum((cur_resid[valid] ** 2) / var[valid]))
            if chi2_s < best_chi2:
                best_chi2 = chi2_s
                resid_img = cur_resid
                bic_s = chi2_s + 7.0 * ln_n
                res["vis_re_sersic_arcsec"] = float(m_ser["Re"].value)
                res["vis_n_sersic"] = float(m_ser["n"].value)
                res["vis_q_sersic"] = float(m_ser["q"].value)
                res["vis_rchi2_sersic"] = chi2_s / max(n_pix - 7, 1)
                if np.isfinite(bic_psf):
                    res["vis_dbic_psf_minus_sersic"] = bic_psf - bic_s
                core = valid & (rr <= 15.0)
                res["vis_resid_frac_core"] = float(
                    np.sum(np.abs(resid_img[core])) / max(np.sum(np.abs(sci[core])), 1e-3)
                )
        except Exception:  # noqa: BLE001
            continue

    # 3. Non-parametric imcascade 8-Gaussian MGE covering 0.04"-2.2"
    try:
        psf_sig, psf_amp = decompose_psf_3gauss(psf_n)
        mge_sigs = np.geomspace(0.45, 22.0, 8)
        w_im = np.where(valid, 1.0 / np.sqrt(var), 0.0)
        fitter = imcascade.Fitter(
            sci,
            mge_sigs,
            psf_sig,
            psf_amp,
            weight=w_im,
            mask=mask.astype(bool),
            sky_model=False,
            verbose=False,
        )
        p_min = fitter.run_ls_min()
        ir = imcascade.ImcascadeResults(fitter)
        res["vis_re_mge_arcsec"] = float(ir.calc_r50()) * PIX_SCALE
        res["vis_q_mge"] = float(p_min[2]) if len(p_min) > 2 else res["vis_q_sersic"]
    except Exception:  # noqa: BLE001
        pass

    return res, resid_img


def fetch_vis_and_env(queue: pd.DataFrame) -> None:
    """Fetch Euclid DR1 101x101 VIS bundles + 2'x2' Legacy DR10 environment stamps."""
    VIS_DIR.mkdir(parents=True, exist_ok=True)
    ENV_DIR.mkdir(parents=True, exist_ok=True)

    missing_tiles = [
        int(r.tile_index)
        for r in queue.itertuples()
        if not (VIS_DIR / f"vis_{r.object_id}.fits").exists()
    ]
    tile_info = resolve_tile_products(sorted(set(missing_tiles))) if missing_tiles else {}
    header_cache: dict[str, Any] = {}
    cache_lock = threading.Lock()

    def _work(r: Any) -> str:
        oid = int(r.object_id)
        ra, dec = float(r.ra), float(r.dec)
        # 2'x2' Legacy DR10 wide stamp (optional, South only)
        env_jpg = ENV_DIR / f"env_{oid}.jpg"
        if bool(r.has_legacy_match) and (not env_jpg.exists() or env_jpg.stat().st_size < 500):
            try:
                resp = requests.get(
                    LS_CUTOUT_URL,
                    params={
                        "ra": ra,
                        "dec": dec,
                        "size": 200,
                        "layer": "ls-dr10",
                        "pixscale": 0.60,
                    },
                    timeout=25,
                )
                if resp.status_code == 200 and len(resp.content) > 500:
                    env_jpg.write_bytes(resp.content)
            except Exception:  # noqa: BLE001
                pass

        out_fits = VIS_DIR / f"vis_{oid}.fits"
        if out_fits.exists():
            return str(oid)
        tid = int(r.tile_index)
        coord = SkyCoord(ra * u.deg, dec * u.deg)
        tinfo = tile_info[tid]
        t0 = time.time()

        try:
            vis_big, vis_big_hdr = fetch_cutout_fits(
                tinfo["vis_path"], tinfo["vis_file"], ra, dec, 3.0
            )
        except Exception:  # noqa: BLE001
            try:
                vis_big, vis_big_hdr = fetch_cutout_fits(
                    tinfo["vis_path"], tinfo["vis_file"], ra, dec, 1.2
                )
            except Exception:  # noqa: BLE001
                v_hdr, v_hbytes = read_remote_header(tinfo["vis_file"], offset=0)
                w_v = WCS(v_hdr)
                nx_v, ny_v = int(v_hdr["NAXIS1"]), int(v_hdr["NAXIS2"])
                pb_v = abs(int(v_hdr["BITPIX"])) // 8
                dt_v = np.dtype({-32: ">f4", -64: ">f8"}[int(v_hdr["BITPIX"])])
                _, yv_0 = w_v.world_to_pixel(coord)
                r0_v = int(np.clip(np.floor(float(yv_0)) - 220, 0, ny_v - 1))
                r1_v = int(np.clip(np.ceil(float(yv_0)) + 220, 0, ny_v - 1))
                nr_v = r1_v - r0_v + 1
                raw_v = range_get(
                    tinfo["vis_file"], v_hbytes + r0_v * nx_v * pb_v, nr_v * nx_v * pb_v
                )
                strip_v = (
                    np.frombuffer(raw_v, dtype=dt_v)
                    .reshape(nr_v, nx_v)
                    .astype(dt_v.newbyteorder("="))
                )
                sw_v = w_v.slice((slice(r0_v, r1_v + 1), slice(None)))
                c_v = Cutout2D(
                    strip_v, coord, (401, 401), wcs=sw_v, mode="partial", fill_value=np.nan
                )
                vis_big = np.asarray(c_v.data, dtype=np.float32)
                vis_big_hdr = v_hdr.copy()
                vis_big_hdr.update(c_v.wcs.to_header())

        cut_sci = Cutout2D(
            vis_big, coord, (101, 101), wcs=WCS(vis_big_hdr), mode="partial", fill_value=np.nan
        )
        sci_hdr = vis_big_hdr.copy()
        sci_hdr.update(cut_sci.wcs.to_header())
        sci_hdr["MAGZERO"] = float(tinfo["zero_point"])
        sci_hdr["TILEID"] = tid
        sci_hdr["EUCID"] = str(oid)

        flag_path, flag_file = tinfo["aux"]["FLAG"]
        try:
            flg_big, flg_hdr = fetch_cutout_fits(flag_path, flag_file, ra, dec, 0.15)
            cut_flg = Cutout2D(
                flg_big, coord, (101, 101), wcs=WCS(flg_hdr), mode="partial", fill_value=1
            ).data
        except Exception:  # noqa: BLE001
            cut_flg = np.zeros((101, 101), dtype=np.int32)

        _, rms_file = tinfo["aux"]["RMS"]
        _, gpsf_file = tinfo["aux"]["GRID_PSF"]
        with cache_lock:
            if rms_file not in header_cache:
                header_cache[rms_file] = read_remote_header(rms_file, offset=0)
            if gpsf_file not in header_cache:
                _, b0 = read_remote_header(gpsf_file, offset=0)
                h1, b1 = read_remote_header(gpsf_file, offset=b0)
                header_cache[gpsf_file] = (h1, b0 + b1)
            local_hcache = {rms_file: header_cache[rms_file], gpsf_file: header_cache[gpsf_file]}
        rms_stamp, psf_grid, ginfo = fetch_rms_and_grid_psf(
            rms_file, gpsf_file, coord, stamp_size=101, header_cache=local_hcache
        )
        psf_star, sinfo = build_empirical_star_psf(
            vis_big, vis_big_hdr, ra, dec, oid, stamp_size=21
        )
        sci_hdr["PSFGFWHM"] = (
            round(ginfo["grid_fwhm_arcsec"], 5) if np.isfinite(ginfo["grid_fwhm_arcsec"]) else -1.0
        )
        sci_hdr["PSFSFWHM"] = (
            round(sinfo["star_fwhm_arcsec"], 5) if np.isfinite(sinfo["star_fwhm_arcsec"]) else -1.0
        )
        sci_hdr["NPSFSTAR"] = int(sinfo["n_psf_stars"])

        hdul = fits.HDUList(
            [
                fits.PrimaryHDU(),
                fits.ImageHDU(
                    data=np.asarray(cut_sci.data, dtype=np.float32), header=sci_hdr, name="SCI"
                ),
                fits.ImageHDU(data=np.asarray(rms_stamp, dtype=np.float32), name="RMS"),
                fits.ImageHDU(data=np.asarray(cut_flg, dtype=np.int32), name="FLAG"),
                fits.ImageHDU(data=np.asarray(psf_grid, dtype=np.float32), name="PSF_GRID"),
                fits.ImageHDU(data=np.asarray(psf_star, dtype=np.float32), name="PSF_STAR"),
            ]
        )
        hdul.writeto(out_fits, overwrite=True)
        logger.info(
            "  VIS [%s] fetched in %.1fs (STAR N=%d)",
            oid,
            time.time() - t0,
            int(sinfo["n_psf_stars"]),
        )
        return str(oid)

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        futs = [pool.submit(_work, r) for r in queue.itertuples()]
        for fut in concurrent.futures.as_completed(futs):
            fut.result()


def make_vis_mosaic(df: pd.DataFrame, stamps: dict[int, tuple[np.ndarray, np.ndarray]]) -> Path:
    """Render 0.1" VIS + Sersic-residual + 2'x2' environment visual mosaic for Track 2 audit."""
    use_paper_style()
    n = len(df)
    ncols_obj = 3
    nrows = int(np.ceil(n / ncols_obj))
    fig, axes = plt.subplots(
        nrows, ncols_obj * 3, figsize=(16.2, 2.25 * nrows + 0.8), squeeze=False
    )
    fig.subplots_adjust(left=0.015, right=0.985, top=0.945, bottom=0.02, wspace=0.06, hspace=0.38)

    for idx, r in df.iterrows():
        rr = idx // ncols_obj
        cc = (idx % ncols_obj) * 3
        ax_v, ax_r, ax_e = axes[rr, cc], axes[rr, cc + 1], axes[rr, cc + 2]
        oid = int(r["object_id"])
        if oid in stamps:
            sci, resid = stamps[oid]
            rms_s = max(float(np.nanpercentile(np.abs(sci[:15, :15]), 68)), 1e-3)
            vmax = max(float(np.nanpercentile(sci[40:61, 40:61], 99.5)), 10.0 * rms_s)
            ax_v.imshow(
                np.arcsinh(sci / (3.0 * rms_s)),
                origin="lower",
                cmap="magma",
                vmin=np.arcsinh(-1.0),
                vmax=np.arcsinh(vmax / (3.0 * rms_s)),
                extent=[-5.05, 5.05, -5.05, 5.05],
            )
            add_scale_bar(
                ax_v, length_arcsec=2.0, location="lower left", on_dark=True, fontsize=9.0
            )
            vlim = max(float(np.nanpercentile(np.abs(resid[35:66, 35:66]), 98)), 5.0 * rms_s)
            ax_r.imshow(
                resid,
                origin="lower",
                cmap="coolwarm",
                vmin=-vlim,
                vmax=vlim,
                extent=[-5.05, 5.05, -5.05, 5.05],
            )
        env_p = ENV_DIR / f"env_{oid}.jpg"
        if env_p.exists():
            ax_e.imshow(np.asarray(Image.open(env_p)), extent=[-60, 60, -60, 60])
            add_scale_bar(
                ax_e, length_arcsec=20.0, location="lower left", on_dark=True, fontsize=9.0
            )
        else:
            ax_e.text(
                0.5,
                0.5,
                "North\n(no LS)",
                ha="center",
                va="center",
                transform=ax_e.transAxes,
                fontsize=9.0,
            )

        for ax in (ax_v, ax_r, ax_e):
            ax.set_xticks([])
            ax.set_yticks([])

        tag = "SPEC" if bool(r["is_desi_lowz_gal"]) else f"P={r['eazy_cal_p_lt_0p035']:.2f}"
        ax_v.set_title(
            rf"\#{idx + 1} $I_E={r['ie_mag']:.1f}$ ({tag})",
            fontsize=9.0,
            pad=2,
        )
        ax_r.set_title(
            rf"$R_e={r['vis_re_sersic_arcsec']:.2f}''$, "
            rf"$n={r['vis_n_sersic']:.1f}$, $q={r['vis_q_sersic']:.2f}$",
            fontsize=9.0,
            pad=2,
        )
        ax_e.set_title(
            rf"$R_{{\mathrm{{host}}}}={r['iso3d_wide_rproj_kpc']:.0f}$\,kpc",
            fontsize=9.0,
            pad=2,
        )

    for j in range(n, nrows * ncols_obj):
        rr = j // ncols_obj
        cc = (j % ncols_obj) * 3
        for k in range(3):
            axes[rr, cc + k].axis("off")

    fig.suptitle(
        r"Phase 9C-3 (Track 2): Euclid DR1 $0.1''$ VIS + S\'ersic Residual "
        r"+ $2'\times 2'$ Environment Audit",
        fontsize=12.0,
        y=0.985,
    )
    out_png = FIG_DIR / "fig03_s09c_track2_euclid_vis_mosaic.png"
    save_png(fig, out_png, dpi=200)
    plt.close(fig)
    logger.info("Saved Track 2 VIS visual mosaic to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    short = pd.read_parquet(SHORT_PQ)
    # Enforce strict PI-approved z <= 0.035 horizon on spectroscopically confirmed DESI galaxies
    short = (
        short[~(short["is_desi_lowz_gal"].astype(bool) & (short["desi_z"] > 0.035))]
        .copy()
        .reset_index(drop=True)
    )
    h3d = pd.read_parquet(HOSTS_3D_PQ)
    bench = pd.read_parquet(BENCH_CE_PQ)
    logger.info("Loaded Phase 9C-2 Track 2 shortlist: %d candidates", len(short))

    # 1. Dual-window 3-D isolation: standard 1,000 km/s AND conservative photo-z 4,500 km/s
    iso_std = evaluate_3d_isolation(short, h3d, z_col="z_best_est", dv_kms=1000.0)
    iso_wide = evaluate_3d_isolation(short, h3d, z_col="z_best_est", dv_kms=4500.0)[
        [
            "iso3d_nearest_host",
            "iso3d_nearest_rproj_kpc",
            "iso3d_tier",
            "iso3d_n_hosts_500kpc",
        ]
    ].rename(
        columns={
            "iso3d_nearest_host": "iso3d_wide_host",
            "iso3d_nearest_rproj_kpc": "iso3d_wide_rproj_kpc",
            "iso3d_tier": "iso3d_wide_tier",
            "iso3d_n_hosts_500kpc": "iso3d_wide_n_hosts_500kpc",
        }
    )
    short = pd.concat([short.reset_index(drop=True), iso_std, iso_wide], axis=1)

    # Literature benchmark check (443 published cEs)
    lit_match: list[str] = []
    for r in short.itertuples():
        seps = (
            np.hypot(
                (bench["ra"].to_numpy() - float(r.ra)) * np.cos(np.deg2rad(float(r.dec))),
                bench["dec"].to_numpy() - float(r.dec),
            )
            * 3600.0
        )
        j = int(np.argmin(seps))
        lit_match.append(str(bench.iloc[j]["bench_id"]) if seps[j] <= 5.0 else "NEW")
    short["lit_ce_match"] = lit_match

    # Keep candidates isolated from massive hosts even under wide photo-z window (>= 300 kpc)
    # (for spec-confirmed candidates, use exact 1,000 km/s isolation!)
    r_iso_use = np.where(
        short["is_desi_lowz_gal"].astype(bool),
        short["iso3d_nearest_rproj_kpc"].to_numpy(dtype=float),
        short["iso3d_wide_rproj_kpc"].to_numpy(dtype=float),
    )
    short["r_iso_effective_kpc"] = r_iso_use
    iso_pool = short[short["r_iso_effective_kpc"] >= 300.0].copy()
    logger.info(
        "3-D isolation retained %d / %d Track 2 cands (r_iso_eff >= 300 kpc; %d Tier A >= 500 kpc)",
        len(iso_pool),
        len(short),
        int((iso_pool["r_iso_effective_kpc"] >= 500.0).sum()),
    )

    # Prioritize top <= MAX_VIS_QUEUE isolated candidates for 0.1" VIS 2-D modeling
    iso_pool = (
        iso_pool.sort_values(
            ["is_desi_lowz_gal", "eazy_cal_p_lt_0p035", "ie_mag"],
            ascending=[False, False, True],
        )
        .head(MAX_VIS_QUEUE)
        .reset_index(drop=True)
    )

    fetch_vis_and_env(iso_pool)

    # 2. Run 101x101 2-D VIS AstroPhot + imcascade MGE modeling
    torch.set_num_threads(1)
    star_psfs = []
    for r in iso_pool.itertuples():
        p = VIS_DIR / f"vis_{int(r.object_id)}.fits"
        if p.exists():
            with fits.open(p) as hdul:
                ps = np.asarray(hdul["PSF_STAR"].data, dtype=np.float64)
                if np.all(np.isfinite(ps)) and float(np.sum(ps)) > 0.5:
                    star_psfs.append(ps / np.sum(ps))
    med_star_psf = np.median(star_psfs, axis=0) if star_psfs else None
    if med_star_psf is not None:
        med_star_psf /= np.sum(med_star_psf)

    fit_rows: list[dict[str, Any]] = []
    stamps: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for idx, r in enumerate(iso_pool.itertuples(), start=1):
        oid = int(r.object_id)
        p = VIS_DIR / f"vis_{oid}.fits"
        with fits.open(p) as hdul:
            sci_101 = np.asarray(hdul["SCI"].data, dtype=np.float64)
            rms_101 = np.asarray(hdul["RMS"].data, dtype=np.float64)
            flg_101 = np.asarray(hdul["FLAG"].data, dtype=np.int32)
            psf_grid = np.asarray(hdul["PSF_GRID"].data, dtype=np.float64)
            psf_star = np.asarray(hdul["PSF_STAR"].data, dtype=np.float64)

        sci, var, mask, _, _ = prepare_ce_vis_stamp_101(sci_101, rms_101, flg_101)
        has_star = bool(np.all(np.isfinite(psf_star)) and float(np.sum(psf_star)) > 0.5)
        psf_use = psf_star if has_star else (med_star_psf if med_star_psf is not None else psf_grid)
        fres, resid = fit_ce_2d_vis(sci, var, mask, psf_use)
        stamps[oid] = (sci, resid)

        d_mpc = float(r.d_mpc_est)
        re_arc = fres["vis_re_sersic_arcsec"]
        fres["vis_re_pc_est"] = (
            re_arc * (np.pi / 648000.0) * d_mpc * 1e6 if np.isfinite(re_arc) else np.nan
        )
        fres["object_id"] = oid
        fit_rows.append(fres)
        logger.info(
            '  [%d/%d] EUC %s | Re=%.3f" (%.0f pc), n=%.2f, q=%.2f, resid=%.2f',
            idx,
            len(iso_pool),
            oid,
            re_arc if np.isfinite(re_arc) else -1.0,
            fres["vis_re_pc_est"] if np.isfinite(fres["vis_re_pc_est"]) else -1.0,
            fres["vis_n_sersic"] if np.isfinite(fres["vis_n_sersic"]) else -1.0,
            fres["vis_q_sersic"] if np.isfinite(fres["vis_q_sersic"]) else -1.0,
            fres["vis_resid_frac_core"] if np.isfinite(fres["vis_resid_frac_core"]) else -1.0,
        )

    out = iso_pool.merge(pd.DataFrame(fit_rows), on="object_id", how="left")
    out.to_parquet(OUT_PQ, index=False)

    out_cols = [
        "source_id",
        "object_id",
        "ra",
        "dec",
        "ie_mag",
        "has_gaia_match",
        "gaia_g_mag",
        "is_desi_lowz_gal",
        "desi_z",
        "eazy_cal_zmap",
        "eazy_cal_zmed",
        "eazy_cal_p_lt_0p035",
        "ls_g_minus_r",
        "ye_minus_he",
        "vis_re_sersic_arcsec",
        "vis_re_mge_arcsec",
        "vis_n_sersic",
        "vis_q_sersic",
        "vis_resid_frac_core",
        "vis_re_pc_est",
        "mie_abs_est",
        "iso3d_nearest_rproj_kpc",
        "iso3d_wide_rproj_kpc",
        "iso3d_wide_host",
        "lit_ce_match",
    ]
    out_csv = REC_DIR / "s09c_3_isolated_vis_2d.csv"
    out[[c for c in out_cols if c in out.columns]].to_csv(out_csv, index=False)

    fig_path = make_vis_mosaic(out, stamps)
    print("\n=== PHASE 9C-3 ISOLATED TRACK 2 VIS 2-D SUMMARY ===")
    print(out[[c for c in out_cols if c in out.columns]].to_string(index=False))

    record_outputs(outputs=[OUT_PQ, out_csv, fig_path], inputs=[SHORT_PQ, HOSTS_3D_PQ, BENCH_CE_PQ])


if __name__ == "__main__":
    main()
