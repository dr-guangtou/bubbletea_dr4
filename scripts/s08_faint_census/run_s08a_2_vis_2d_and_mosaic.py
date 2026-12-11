"""Stage 8A-2: Euclid DR1 0.1" VIS 2-D Structural Modeling, Visual Mosaic & SIMBAD 15' Audit.

Verifies all 22 combined Stage 8A candidates (17 unverified Tier 1 next-tier + 5 faint
Tier 2 local-Universe candidates across 1,809.5 deg^2 Euclid DR1 lonely sky to G <= 21.5):
  1. Fetches Euclid DR1 MER VIS 101x101 (0.1"/px) cutouts + RMS + FLAG + GRID-PSF +
     empirical in-tile STAR-PSF (with HTTP 206 range_get fallback on tile cutout errors).
  2. Fits 2-D PSF-convolved AstroPhot PointSource, low-n/free-n Sersic, and imcascade MGE
     models with both STAR-PSF and GRID-PSF.
  3. Queries SIMBAD TAP within 15' for any local (z < 0.025) or bright (B/V < 15.5) host.
  4. Renders a full visual inspection mosaic (fig01_s08a_nexttier_vis_mosaic.png) so every
     binary star, blend, or elongated galaxy is visually audited before SPHEREx extraction.

Outputs:
  - ``~/data/gaia/storage/s08_faint_census/s08a_2_vis_2d_assessment_v1.parquet``
  - ``records/s08_faint_census/s08a_2_vis_2d_assessment.csv``
  - ``figures/s08_faint_census/fig01_s08a_nexttier_vis_mosaic.png``
"""

from __future__ import annotations

import concurrent.futures
import logging
import sys
import threading
import time
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import FIGURES_DIR, PROJECT_ROOT, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import add_scale_bar, save_png, use_paper_style
from bubbletea_dr4.provenance import record_outputs

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s06_photoz_structure"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s07_allsky_census"))
from fetch_s06c_euclid_vis_and_psfs import (  # noqa: E402
    build_empirical_star_psf,
    fetch_cutout_fits,
    fetch_rms_and_grid_psf,
    range_get,
    read_remote_header,
    resolve_tile_products,
)
from run_s06c_2d_structure_fits import fit_single_stamp, prepare_vis_stamp  # noqa: E402
from run_s07f_2a_vis_2d_and_astrometry import query_simbad_nearby_galaxies  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s08a_2_vis")

S08_DIR = STORAGE_DIR / "s08_faint_census"
VIS_DIR = S08_DIR / "s08a_vis_bundles"
REC_DIR = RECORDS_DIR / "s08_faint_census"
FIG_DIR = FIGURES_DIR / "s08_faint_census"

QUEUE_PQ = S08_DIR / "s08a_1_combined_vis_queue_v1.parquet"
OUT_PQ = S08_DIR / "s08a_2_vis_2d_assessment_v1.parquet"


def fetch_vis_bundles(queue: pd.DataFrame) -> None:
    """Fetch Euclid DR1 MER VIS cutouts, RMS, FLAG, GRID-PSF, and empirical STAR-PSF."""
    VIS_DIR.mkdir(parents=True, exist_ok=True)
    missing_tiles = [
        int(r.tile_index)
        for r in queue.itertuples()
        if not (VIS_DIR / f"s08a_vis_bundle_{r.source_id}.fits").exists()
    ]
    if not missing_tiles:
        logger.info("All %d Stage 8A Euclid VIS bundles already cached.", len(queue))
        return

    tile_info = resolve_tile_products(missing_tiles)
    header_cache: dict[str, Any] = {}
    cache_lock = threading.Lock()

    def _work(r: Any) -> str:
        sid = str(r.source_id)
        out_fits = VIS_DIR / f"s08a_vis_bundle_{sid}.fits"
        if out_fits.exists():
            return sid
        tid = int(r.tile_index)
        ra, dec = float(r.ra), float(r.dec)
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
                logger.warning("[%s] Cutout service failed; using HTTP 206 range read...", sid)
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
        sci_hdr["GAIAID"] = sid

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
            local_hcache = {
                rms_file: header_cache[rms_file],
                gpsf_file: header_cache[gpsf_file],
            }
        rms_stamp, psf_grid, ginfo = fetch_rms_and_grid_psf(
            rms_file, gpsf_file, coord, stamp_size=101, header_cache=local_hcache
        )
        psf_star, sinfo = build_empirical_star_psf(
            vis_big, vis_big_hdr, ra, dec, int(r.euclid_object_id), stamp_size=21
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
            '  VIS [%s] fetched in %.1fs | GRID=%.4f" STAR=%.4f" (N=%d)',
            sid,
            time.time() - t0,
            ginfo["grid_fwhm_arcsec"],
            sinfo["star_fwhm_arcsec"] if np.isfinite(sinfo["star_fwhm_arcsec"]) else -1.0,
            int(sinfo["n_psf_stars"]),
        )
        return sid

    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        futs = [pool.submit(_work, r) for r in queue.itertuples()]
        for fut in concurrent.futures.as_completed(futs):
            fut.result()


def run_2d_vis_fits(queue: pd.DataFrame) -> pd.DataFrame:
    """Run AstroPhot + imcascade MGE 2-D structural modeling on all Stage 8A VIS bundles."""
    torch.set_num_threads(1)
    star_psfs = []
    for r in queue.itertuples():
        p = VIS_DIR / f"s08a_vis_bundle_{r.source_id}.fits"
        if p.exists():
            with fits.open(p) as hdul:
                ps = np.asarray(hdul["PSF_STAR"].data, dtype=np.float64)
                if np.all(np.isfinite(ps)) and float(np.sum(ps)) > 0.5:
                    star_psfs.append(ps / np.sum(ps))
    med_star_psf = np.median(star_psfs, axis=0)
    med_star_psf /= np.sum(med_star_psf)

    rows: list[dict[str, Any]] = []
    for r in queue.itertuples():
        sid = str(r.source_id)
        p = VIS_DIR / f"s08a_vis_bundle_{sid}.fits"
        with fits.open(p) as hdul:
            sci_101 = np.asarray(hdul["SCI"].data, dtype=np.float64)
            rms_101 = np.asarray(hdul["RMS"].data, dtype=np.float64)
            flg_101 = np.asarray(hdul["FLAG"].data, dtype=np.int32)
            psf_grid = np.asarray(hdul["PSF_GRID"].data, dtype=np.float64)
            psf_star = np.asarray(hdul["PSF_STAR"].data, dtype=np.float64)
            hdr = hdul["SCI"].header

        sci, var, mask, _, _ = prepare_vis_stamp(sci_101, rms_101, flg_101)
        has_intile = bool(np.all(np.isfinite(psf_star)) and float(np.sum(psf_star)) > 0.5)
        psf_star_use = psf_star if has_intile else med_star_psf

        res_s = fit_single_stamp(sci, var, mask, psf_star_use, run_imcascade=True)
        res_g = fit_single_stamp(sci, var, mask, psf_grid, run_imcascade=True)

        yy, xx = np.mgrid[: sci.shape[0], : sci.shape[1]]
        rr = np.hypot(xx - 25.0, yy - 25.0)
        c_peak = float(np.nanmax(sci[rr <= 3.0]))
        ring = sci[(rr >= 5.0) & (rr <= 20.0) & (~mask)]
        ring_peak = float(np.nanmax(ring)) if len(ring) else 0.0
        comp_ratio = ring_peak / max(c_peak, 1e-6)

        rows.append(
            {
                "source_id": sid,
                "vis_grid_fwhm": float(hdr.get("PSFGFWHM", np.nan)),
                "vis_star_fwhm": float(hdr.get("PSFSFWHM", np.nan)),
                "vis_n_psf_stars": int(hdr.get("NPSFSTAR", 0)),
                "vis_re_mge_star": float(res_s["re_mge"]),
                "vis_q_mge_star": float(res_s["q_mge"]),
                "vis_dbic_mge_star": float(res_s["dbic_mge"]),
                "vis_re_lown_star": float(res_s["re_low_n"]),
                "vis_n_freen_star": float(res_s["n_free_n"]),
                "vis_re_freen_star": float(res_s["re_free_n"]),
                "vis_q_freen_star": float(res_s["q_free_n"]),
                "vis_dbic_freen_star": float(res_s["dbic_free_n"]),
                "vis_re_mge_grid": float(res_g["re_mge"]),
                "vis_dbic_mge_grid": float(res_g["dbic_mge"]),
                "vis_companion_peak_ratio": round(comp_ratio, 3),
                "vis_is_resolved": bool((res_s["dbic_mge"] >= 50.0) and (res_s["re_mge"] >= 0.065)),
            }
        )
        logger.info(
            '  2-D VIS [%s]: Re_mge=%.3f" (q=%.2f, dBIC_mge=%+.0f, n_free=%.2f, comp=%.2f)',
            sid,
            res_s["re_mge"],
            res_s["q_mge"],
            res_s["dbic_mge"],
            res_s["n_free_n"],
            comp_ratio,
        )
    return pd.DataFrame(rows)


def make_vis_mosaic(df: pd.DataFrame) -> Path:
    """Plot visual mosaic (5x5 grid for 22 targets) of 5.1\"x5.1\" Euclid VIS cutouts."""
    use_paper_style()
    n = len(df)
    ncols = 5
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(15.8, 3.25 * nrows + 0.8))
    fig.subplots_adjust(wspace=0.11, hspace=0.38, left=0.02, right=0.98, top=0.94, bottom=0.03)

    for idx, ax in enumerate(axes.ravel()):
        if idx >= n:
            ax.axis("off")
            continue
        r = df.iloc[idx]
        sid = str(r["source_id"])
        with fits.open(VIS_DIR / f"s08a_vis_bundle_{sid}.fits") as hdul:
            sci_101 = np.asarray(hdul["SCI"].data, dtype=np.float64)
            rms_101 = np.asarray(hdul["RMS"].data, dtype=np.float64)
            flg_101 = np.asarray(hdul["FLAG"].data, dtype=np.int32)

        sci, _, _, _, sky_rms = prepare_vis_stamp(sci_101, rms_101, flg_101)
        soft = max(2.0 * sky_rms, 1e-4)
        disp = np.arcsinh(sci / soft)
        vmin = np.arcsinh(-1.5 * sky_rms / soft)
        vmax = float(np.nanpercentile(disp, 99.7))
        ax.imshow(
            disp,
            origin="lower",
            cmap="magma",
            vmin=vmin,
            vmax=max(vmax, vmin + 1.0),
            extent=[-2.55, 2.55, -2.55, 2.55],
        )
        ax.plot(0.0, 0.0, "+", color="#00FFFF", markersize=6.5, markeredgewidth=0.9, alpha=0.8)
        add_scale_bar(ax, length_arcsec=1.0, location="lower left", on_dark=True, fontsize=9.0)

        re_mge = float(r["vis_re_mge_star"])
        q_mge = float(r["vis_q_mge_star"])
        dbic = float(r["vis_dbic_mge_star"])
        zmap = float(r["eazy_cal_zmap"])
        p02 = float(r["eazy_cal_p_lt_0p020"])
        disp_mas = (
            float(r["euclid_gaia_disp_mas"]) if pd.notna(r.get("euclid_gaia_disp_mas")) else np.nan
        )
        tag = "T2" if str(r["stage8a_origin"]).startswith("Tier2") else "T1"
        disp_txt = rf"$\Delta\theta={disp_mas:.1f}$" if np.isfinite(disp_mas) else ""

        ax.set_title(
            rf"\#{idx + 1} [{tag}]: $\ldots${sid[-6:]} "
            rf"($G={r['phot_g_mean_mag']:.2f}$, $z={zmap:.2f}$)",
            fontsize=9.0,
            pad=4,
        )
        ax.text(
            0.03,
            0.96,
            rf"$R_e={re_mge:.2f}''$, $q={q_mge:.2f}$, $\Delta\mathrm{{BIC}}={dbic:+.0f}$",
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=9.0,
            color="white",
            bbox={
                "boxstyle": "round,pad=0.14",
                "facecolor": "black",
                "edgecolor": "none",
                "alpha": 0.65,
            },
        )
        ax.text(
            0.97,
            0.04,
            rf"$P_{{.02}}={p02:.2f}$, {disp_txt}",
            transform=ax.transAxes,
            ha="right",
            va="bottom",
            fontsize=9.0,
            color="#FDFEFE",
            bbox={
                "boxstyle": "round,pad=0.14",
                "facecolor": "black",
                "edgecolor": "none",
                "alpha": 0.65,
            },
        )
        sim_id = str(r.get("simbad_15m_gal_id", "") or "").strip()
        if sim_id and sim_id.lower() != "nan":
            ax.set_xlabel(
                f"{sim_id} ({r['simbad_15m_gal_sep_arcmin']:.1f}')", fontsize=9.0, color="#922B21"
            )
        ax.set_xticks([])
        ax.set_yticks([])

    fig.suptitle(
        r"Stage 8A-2: Euclid DR1 $0.1''$ VIS Cutouts ($5.1'' \times 5.1''$)"
        r" of All 22 Tier 1 Next-Tier + Tier 2 Local Candidates",
        fontsize=12.5,
        y=0.985,
    )
    out_png = FIG_DIR / "fig01_s08a_nexttier_vis_mosaic.png"
    save_png(fig, out_png, dpi=220)
    plt.close(fig)
    logger.info("Saved Stage 8A-2 visual mosaic to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    queue = pd.read_parquet(QUEUE_PQ)
    queue["source_id"] = queue["source_id"].astype(str)

    if OUT_PQ.exists():
        merged = pd.read_parquet(OUT_PQ)
        logger.info("Loaded cached Stage 8A-2 table (%d rows) from %s", len(merged), OUT_PQ)
    else:
        fetch_vis_bundles(queue)
        vis_df = run_2d_vis_fits(queue)
        sim_df = query_simbad_nearby_galaxies(queue)
        merged = queue.merge(vis_df, on="source_id", how="left").merge(
            sim_df, on="source_id", how="left"
        )
        merged.to_parquet(OUT_PQ, index=False)

    csv_cols = [
        "source_id",
        "stage8a_origin",
        "ra",
        "dec",
        "phot_g_mean_mag",
        "euclid_ie_mag",
        "euclid_ye_minus_he",
        "euclid_gaia_disp_mas",
        "has_legacy_match",
        "eazy_cal_zmap",
        "eazy_cal_zmed",
        "eazy_cal_p_lt_0p020",
        "eazy_cal_p_lt_0p050",
        "dchi2_star_minus_gal",
        "vis_re_mge_star",
        "vis_q_mge_star",
        "vis_dbic_mge_star",
        "vis_n_freen_star",
        "vis_companion_peak_ratio",
        "vis_is_resolved",
        "nearest_host_name",
        "nearest_host_sep_rvir",
        "simbad_15m_gal_id",
        "simbad_15m_gal_z",
        "simbad_15m_gal_sep_arcmin",
    ]
    out_csv = REC_DIR / "s08a_2_vis_2d_assessment.csv"
    merged[[c for c in csv_cols if c in merged.columns]].to_csv(out_csv, index=False)
    fig_path = make_vis_mosaic(merged)

    show = [
        "source_id",
        "stage8a_origin",
        "phot_g_mean_mag",
        "eazy_cal_zmap",
        "eazy_cal_p_lt_0p020",
        "vis_re_mge_star",
        "vis_q_mge_star",
        "vis_dbic_mge_star",
        "vis_companion_peak_ratio",
        "euclid_gaia_disp_mas",
        "simbad_15m_gal_id",
    ]
    print("\n=== STAGE 8A-2: ALL 22 TIER 1 NEXT-TIER + TIER 2 VIS 2-D RESULTS ===")
    print(merged[[c for c in show if c in merged.columns]].to_string(index=False))

    record_outputs(outputs=[OUT_PQ, out_csv, fig_path], inputs=[QUEUE_PQ])


if __name__ == "__main__":
    main()
