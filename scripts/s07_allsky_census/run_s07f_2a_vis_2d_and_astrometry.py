"""Phase 7F-2A: Euclid VIS 2-D Modeling, SIMBAD 15' Host Audit & Epoch Astrometry (Top 16).

Takes the top 16 brand-new non-stellar local-Universe finalists from Stage 7F-1
(``eazy_cal_zmap <= 0.05``, ``eazy_cal_p_lt_0p020 >= 0.13``, ``dchi2_star_minus_gal > 0``,
not in Stage 6, excluding visually rejected ``4875395468510753280``) and performs four
independent verification checks:

1. Fetches Euclid DR1 MER VIS ``101 x 101`` (``0.1"``/px) cutouts + ``RMS`` + ``FLAG`` +
   ``GRID-PSF-VIS`` + empirical in-tile ``STAR-PSF`` stacks (reusing Stage 6C helpers).
2. Runs calibrated 2-D PSF-convolved structural modeling (``AstroPhot`` PointSource +
   low-n/free-n Sérsic + ``imcascade`` MGE with both ``STAR-PSF`` and ``GRID-PSF``).
3. Queries SIMBAD TAP within ``15'`` for any bright/local galaxy (``z < 0.025`` or
   ``B/V < 15.5``) to catch uncatalogued host groups or underestimated exclusion radii.
4. Fetches raw Gaia DR4 ``EPOCH_ASTROMETRY`` (AF1-AF9 transits) via ESA DataLink and
   tests zero proper motion directly.

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07f_2a_finalists_16_vis_astro_v1.parquet``
  - ``records/s07_allsky_census/s07f_2a_finalists_16_vis_astro.csv``
  - ``figures/s07_allsky_census/fig08_s07f_finalists_vis_mosaic.png``
"""

from __future__ import annotations

import concurrent.futures
import io
import logging
import sys
import threading
import time
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import torch
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS

from bubbletea_dr4.access import ESAGaiaClient, check_storage_budget
from bubbletea_dr4.config import FIGURES_DIR, PROJECT_ROOT, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.datalink import (
    extract_af_observations,
    fetch_epoch_astrometry_batch,
    fit_epoch_astrometry_models,
)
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
from run_s06c_2d_structure_fits import fit_single_stamp, prepare_vis_stamp  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07f_2a_vis")

S07_DIR = STORAGE_DIR / "s07_allsky"
VIS_DIR = S07_DIR / "s07f_vis_bundles"
EPOCH_DIR = S07_DIR / "s07f_epoch_astro"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
FIG_DIR = FIGURES_DIR / "s07_allsky_census"

SCREEN_PQ = S07_DIR / "s07f_1_euclid_ecore_267_screen_v1.parquet"
OUT_PQ = S07_DIR / "s07f_2a_finalists_16_vis_astro_v1.parquet"
SIMBAD_TAP = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"


def select_top16_finalists() -> pd.DataFrame:
    """Select the exact 16 brand-new non-stellar z_map<=0.05 & P(z<0.02)>=0.13 finalists."""
    df = pd.read_parquet(SCREEN_PQ)
    df["source_id"] = df["source_id"].astype(str)
    cand = (
        df[
            (~df["in_stage6"].astype(bool))
            & (df["dchi2_star_minus_gal"] > 0.0)
            & (df["source_id"] != "4875395468510753280")
            & (df["eazy_cal_zmap"] <= 0.05)
            & (df["eazy_cal_p_lt_0p020"] >= 0.13)
        ]
        .sort_values(["eazy_cal_p_lt_0p020", "eazy_cal_p_lt_0p050"], ascending=False)
        .reset_index(drop=True)
    )
    logger.info("Selected %d brand-new Stage 7F-2A finalists.", len(cand))
    return cand


def fetch_vis_bundles(finalists: pd.DataFrame) -> None:
    """Fetch Euclid DR1 MER VIS cutouts, RMS, FLAG, GRID-PSF, and empirical STAR-PSF."""
    VIS_DIR.mkdir(parents=True, exist_ok=True)
    missing_tiles = [
        int(r.tile_index)
        for r in finalists.itertuples()
        if not (VIS_DIR / f"s07f_vis_bundle_{r.source_id}.fits").exists()
    ]
    if not missing_tiles:
        logger.info("All %d Euclid VIS bundles already cached.", len(finalists))
        return

    tile_info = resolve_tile_products(missing_tiles)
    header_cache: dict[str, Any] = {}
    cache_lock = threading.Lock()

    def _work(r: Any) -> str:
        sid = str(r.source_id)
        out_fits = VIS_DIR / f"s07f_vis_bundle_{sid}.fits"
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
        futs = [pool.submit(_work, r) for r in finalists.itertuples()]
        for fut in concurrent.futures.as_completed(futs):
            fut.result()


def run_2d_vis_fits(finalists: pd.DataFrame) -> pd.DataFrame:
    """Run AstroPhot + imcascade MGE 2-D structural modeling on all 16 VIS bundles."""
    torch.set_num_threads(1)
    # Build median empirical star PSF across tiles as fallback if a tile had 0 PSF stars
    star_psfs = []
    for r in finalists.itertuples():
        p = VIS_DIR / f"s07f_vis_bundle_{r.source_id}.fits"
        if p.exists():
            with fits.open(p) as hdul:
                ps = np.asarray(hdul["PSF_STAR"].data, dtype=np.float64)
                if np.all(np.isfinite(ps)) and float(np.sum(ps)) > 0.5:
                    star_psfs.append(ps / np.sum(ps))
    med_star_psf = np.median(star_psfs, axis=0)
    med_star_psf /= np.sum(med_star_psf)

    rows: list[dict[str, Any]] = []
    for r in finalists.itertuples():
        sid = str(r.source_id)
        p = VIS_DIR / f"s07f_vis_bundle_{sid}.fits"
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

        # Check secondary peak / blend ratio in 0.4"-2.0" annulus vs central peak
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


def query_simbad_nearby_galaxies(finalists: pd.DataFrame) -> pd.DataFrame:
    """Query SIMBAD within 15' for any local (z < 0.025) or bright (B/V < 15.5) galaxy."""
    rows: list[dict[str, Any]] = []
    for r in finalists.itertuples():
        sid = str(r.source_id)
        ra, dec = float(r.ra), float(r.dec)
        adql = f"""
        SELECT TOP 5 b.main_id, b.otype_txt, b.ra, b.dec, b.rvz_redshift, f.B, f.V,
               DISTANCE(POINT('ICRS', b.ra, b.dec),
                        POINT('ICRS', {ra:.6f}, {dec:.6f})) * 60.0 AS sep_arcmin
        FROM basic AS b
        LEFT JOIN allfluxes AS f ON b.oid = f.oidref
        WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.25)) = 1
          AND (
              b.otype_txt LIKE 'G%'
              OR b.otype_txt IN (
                  'GiG', 'GiC', 'GiP', 'BiC', 'SyG', 'LIN',
                  'H2G', 'LSB', 'rG', 'EmG', 'AGN', 'BCG', 'cD'
              )
          )
          AND (
              (b.rvz_redshift IS NOT NULL AND b.rvz_redshift < 0.025)
              OR (f.B IS NOT NULL AND f.B < 15.5)
              OR (f.V IS NOT NULL AND f.V < 15.5)
          )
        ORDER BY sep_arcmin ASC
        """
        hit_id, hit_z, hit_b, hit_sep = "", np.nan, np.nan, np.nan
        try:
            resp = requests.post(
                SIMBAD_TAP,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=30,
            )
            if resp.status_code == 200 and len(resp.text.splitlines()) > 1:
                sub = pd.read_csv(io.StringIO(resp.text))
                if not sub.empty:
                    g0 = sub.iloc[0]
                    hit_id = str(g0["main_id"]).strip()
                    hit_z = float(g0["rvz_redshift"]) if pd.notna(g0["rvz_redshift"]) else np.nan
                    hit_b = float(g0["B"]) if pd.notna(g0.get("B")) else np.nan
                    hit_sep = float(g0["sep_arcmin"])
        except Exception as exc:  # noqa: BLE001
            logger.warning("SIMBAD 15' check failed for %s: %s", sid, str(exc)[:100])
        rows.append(
            {
                "source_id": sid,
                "simbad_15m_gal_id": hit_id,
                "simbad_15m_gal_z": hit_z,
                "simbad_15m_gal_bmag": hit_b,
                "simbad_15m_gal_sep_arcmin": round(hit_sep, 2) if np.isfinite(hit_sep) else np.nan,
            }
        )
    return pd.DataFrame(rows)


def run_epoch_astrometry_checks(finalists: pd.DataFrame) -> pd.DataFrame:
    """Fetch Gaia DR4 EPOCH_ASTROMETRY AF1-AF9 transits and test zero proper motion."""
    esa = ESAGaiaClient(timeout_sec=120)
    sids = finalists["source_id"].astype(str).tolist()
    ep_map = fetch_epoch_astrometry_batch(esa, sids, EPOCH_DIR, max_workers=4)
    rows: list[dict[str, Any]] = []
    for sid in sids:
        ep = ep_map.get(sid, pd.DataFrame())
        if ep.empty:
            rows.append(
                {
                    "source_id": sid,
                    "ep_n_transits": 0,
                    "ep_pm_tot_masyr": np.nan,
                    "ep_pm_sig": np.nan,
                    "ep_static_pass": np.nan,
                }
            )
            continue
        af = extract_af_observations(ep)
        fit = fit_epoch_astrometry_models(af)
        pm_sig = float(fit.get("pm_sig_scaled", fit.get("pm_sig", np.nan)))
        rows.append(
            {
                "source_id": sid,
                "ep_n_transits": int(fit.get("n_transits", len(af))),
                "ep_pm_tot_masyr": round(float(fit.get("pm_tot_masyr", np.nan)), 3),
                "ep_pm_sig": round(pm_sig, 2) if np.isfinite(pm_sig) else np.nan,
                "ep_static_pass": bool(np.isfinite(pm_sig) and pm_sig <= 3.5),
            }
        )
    return pd.DataFrame(rows)


def make_vis_mosaic(df: pd.DataFrame) -> Path:
    """Plot 4x4 visual mosaic of 5\"x5\" Euclid DR1 0.1\" VIS cutouts for all 16 finalists."""
    use_paper_style()
    fig, axes = plt.subplots(4, 4, figsize=(14.5, 15.2))
    fig.subplots_adjust(wspace=0.12, hspace=0.34, left=0.03, right=0.98, top=0.95, bottom=0.03)

    for idx, ax in enumerate(axes.ravel()):
        if idx >= len(df):
            ax.axis("off")
            continue
        r = df.iloc[idx]
        sid = str(r["source_id"])
        with fits.open(VIS_DIR / f"s07f_vis_bundle_{sid}.fits") as hdul:
            sci_101 = np.asarray(hdul["SCI"].data, dtype=np.float64)
            rms_101 = np.asarray(hdul["RMS"].data, dtype=np.float64)
            flg_101 = np.asarray(hdul["FLAG"].data, dtype=np.int32)

        sci, var, _, _, sky_rms = prepare_vis_stamp(sci_101, rms_101, flg_101)
        # 51x51 stamp = 5.1" x 5.1" centered on target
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
        ax.plot(0.0, 0.0, "+", color="#00FFFF", markersize=7, markeredgewidth=0.9, alpha=0.8)
        add_scale_bar(ax, length_arcsec=1.0, location="lower left", on_dark=True, fontsize=9.0)

        re_mge = float(r["vis_re_mge_star"])
        q_mge = float(r["vis_q_mge_star"])
        dbic = float(r["vis_dbic_mge_star"])
        zmap = float(r["eazy_cal_zmap"])
        p02 = float(r["eazy_cal_p_lt_0p020"])
        disp_mas = (
            float(r["euclid_gaia_disp_mas"]) if pd.notna(r.get("euclid_gaia_disp_mas")) else np.nan
        )
        disp_txt = rf"$\Delta\theta={disp_mas:.1f}$\,mas" if np.isfinite(disp_mas) else ""
        sim_txt = (
            f" | {r['simbad_15m_gal_id']} ({r['simbad_15m_gal_sep_arcmin']:.1f}')"
            if pd.notna(r["simbad_15m_gal_id"]) and str(r["simbad_15m_gal_id"]).strip()
            else ""
        )

        ax.set_title(
            rf"\#{idx + 1}: $\ldots${sid[-6:]} ($G={r['phot_g_mean_mag']:.2f}$, $z={zmap:.3f}$)",
            fontsize=9.5,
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
                "boxstyle": "round,pad=0.16",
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
                "boxstyle": "round,pad=0.16",
                "facecolor": "black",
                "edgecolor": "none",
                "alpha": 0.65,
            },
        )
        if sim_txt:
            ax.set_xlabel(sim_txt.removeprefix(" | "), fontsize=9.0, color="#922B21")
        ax.set_xticks([])
        ax.set_yticks([])

    fig.suptitle(
        r"Phase 7F-2A: Euclid DR1 $0.1''$ VIS Cutouts ($5.1'' \times 5.1''$)"
        r" of Top 16 Brand-New Local Finalists",
        fontsize=12.5,
        y=0.985,
    )
    out_png = FIG_DIR / "fig08_s07f_finalists_vis_mosaic.png"
    save_png(fig, out_png, dpi=250)
    plt.close(fig)
    logger.info("Saved visual VIS mosaic to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    if OUT_PQ.exists():
        merged = pd.read_parquet(OUT_PQ)
        logger.info("Loaded cached 7F-2A merged table (%d rows) from %s", len(merged), OUT_PQ)
    else:
        finalists = select_top16_finalists()
        fetch_vis_bundles(finalists)
        vis_df = run_2d_vis_fits(finalists)
        sim_df = query_simbad_nearby_galaxies(finalists)
        ep_df = run_epoch_astrometry_checks(finalists)

        merged = (
            finalists.merge(vis_df, on="source_id", how="left")
            .merge(sim_df, on="source_id", how="left")
            .merge(ep_df, on="source_id", how="left")
        )
        merged.to_parquet(OUT_PQ, index=False)

    csv_cols = [
        "source_id",
        "ra",
        "dec",
        "phot_g_mean_mag",
        "euclid_ie_mag",
        "euclid_ye_minus_he",
        "ls_g_minus_r",
        "ls_z_minus_w1_ab",
        "eazy_cal_zmap",
        "eazy_cal_zmed",
        "eazy_cal_p_lt_0p007",
        "eazy_cal_p_lt_0p020",
        "eazy_cal_p_lt_0p050",
        "dchi2_star_minus_gal",
        "vis_re_mge_star",
        "vis_q_mge_star",
        "vis_dbic_mge_star",
        "vis_n_freen_star",
        "vis_companion_peak_ratio",
        "vis_is_resolved",
        "ep_n_transits",
        "ep_pm_tot_masyr",
        "ep_pm_sig",
        "ep_static_pass",
        "nearest_host_name",
        "nearest_host_sep_rvir",
        "simbad_15m_gal_id",
        "simbad_15m_gal_z",
        "simbad_15m_gal_sep_arcmin",
    ]
    out_csv = REC_DIR / "s07f_2a_finalists_16_vis_astro.csv"
    merged[csv_cols].to_csv(out_csv, index=False)
    fig_path = make_vis_mosaic(merged)

    print("\n=== STAGE 7F-2A: TOP 16 BRAND-NEW FINALISTS (VIS 2-D + EPOCH PM + SIMBAD 15') ===")
    show = [
        "source_id",
        "phot_g_mean_mag",
        "eazy_cal_zmap",
        "eazy_cal_p_lt_0p020",
        "vis_re_mge_star",
        "vis_q_mge_star",
        "vis_dbic_mge_star",
        "vis_companion_peak_ratio",
        "ep_pm_sig",
        "simbad_15m_gal_id",
        "simbad_15m_gal_sep_arcmin",
    ]
    print(merged[show].to_string(index=False))

    record_outputs(
        outputs=[OUT_PQ, out_csv, fig_path],
        inputs=[SCREEN_PQ],
    )


if __name__ == "__main__":
    main()
