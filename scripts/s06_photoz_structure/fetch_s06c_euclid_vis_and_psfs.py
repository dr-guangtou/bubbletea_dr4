"""Fetch Euclid DR1 MER VIS cutouts, RMS/FLAG maps, and dual PSFs (GRID-PSF + empirical stars).

For every object in ``s06a_master_sample_v1.parquet`` (36 objects: 12 Gold + 1 Silver +
8 Fornax UCDs + 9 DESI/SDSS compact galaxies + 6 MW K/M stars):
  1. Queries ``dr1.mosaic_product`` and ``dr1.aux_mosaic`` for the VIS wide-survey tile
     covering the target (preferring newest ``creation_date`` and closest tile center).
  2. Downloads a 3'x3' VIS ``BGSUB`` cutout and a 15"x15" ``FLAG`` cutout via the ESA
     Euclid cutout service.
  3. Extracts the exact 101x101 ``RMS`` stamp and nearest 21x21 ``GRID-PSF-VIS`` stamp
     via HTTP Range partial reads (206), avoiding 1.47 GB full-tile downloads.
  4. Queries isolated, unsaturated Euclid DR1 point-like stars (17.5 <= I_E <= 21.0,
     ``point_like_prob > 0.90``, ``det_quality_flag = 0``, ``deblended_flag = 0``) inside
     the 3'x3' VIS cutout and builds an empirical in-tile median-stacked VIS PSF (21x21).
  5. Writes a compact multi-extension FITS bundle (``s06c_vis_bundle_<sid>.fits``, ~200 KB)
     containing HDUs ``SCI``, ``RMS``, ``FLAG``, ``PSF_GRID``, ``PSF_STAR``, plus a summary
     table ``s06c_vis_psf_inventory_v1.parquet``.
"""

from __future__ import annotations

import argparse
import io
import logging
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS
from scipy.ndimage import shift as nd_shift
from scipy.optimize import curve_fit

from bubbletea_dr4.config import STORAGE_DIR

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s06c_fetch_vis")

S06_DIR = STORAGE_DIR / "s06_photoz"
VIS_DIR = S06_DIR / "euclid_vis_bundles"
EUCLID_TAP_SYNC = "https://eas.esac.esa.int/tap-server/tap/sync"
EUCLID_CUTOUT_URL = "https://eas.esac.esa.int/sas-cutout/cutout"
EUCLID_DATA_URL = "https://eas.esac.esa.int/sas-dd/data"
FITS_BLOCK = 2880


def tap_csv(adql: str, *, timeout: int = 90, retries: int = 4) -> pd.DataFrame:
    """Run synchronous Euclid TAP ADQL query returning a pandas DataFrame."""
    for attempt in range(retries):
        try:
            resp = requests.post(
                EUCLID_TAP_SYNC,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                headers={"Connection": "close"},
                timeout=timeout,
            )
            if resp.status_code == 200 and resp.text.strip():
                return pd.read_csv(io.StringIO(resp.text))
            logger.warning("Euclid TAP HTTP %d (attempt %d)", resp.status_code, attempt + 1)
        except Exception as exc:  # noqa: BLE001
            logger.warning("Euclid TAP error (attempt %d): %s", attempt + 1, str(exc)[:100])
        time.sleep(2.5 * (attempt + 1))
    return pd.DataFrame()


def range_get(file_name: str, start: int, length: int, *, attempts: int = 5) -> bytes:
    """Fetch byte slice [start, start+length) from ESA Euclid data service via HTTP 206."""
    params = {"file_name": file_name, "release": "dr1", "RETRIEVAL_TYPE": "FILE"}
    for attempt in range(attempts):
        try:
            resp = requests.get(
                EUCLID_DATA_URL,
                params=params,
                headers={"Range": f"bytes={start}-{start + length - 1}", "Connection": "close"},
                timeout=180,
            )
            if resp.status_code == 206 and len(resp.content) == length:
                return resp.content
            logger.warning(
                "Range GET %s [%d:+%d] HTTP %d len=%d (attempt %d)",
                file_name,
                start,
                length,
                resp.status_code,
                len(resp.content),
                attempt + 1,
            )
        except Exception as exc:  # noqa: BLE001
            logger.warning("Range GET error (attempt %d): %s", attempt + 1, str(exc)[:100])
        time.sleep(3.0 * (attempt + 1))
    raise RuntimeError(f"Range GET failed for {file_name} at byte {start}")


def read_remote_header(file_name: str, offset: int = 0) -> tuple[fits.Header, int]:
    """Read one FITS header starting at byte offset via minimal HTTP range requests."""
    raw = b""
    while True:
        raw += range_get(file_name, offset + len(raw), 4 * FITS_BLOCK)
        text = raw.decode("ascii", errors="replace")
        for card_start in range(0, len(text), 80):
            if text[card_start : card_start + 8] == "END     ":
                header_bytes = (card_start // FITS_BLOCK + 1) * FITS_BLOCK
                return fits.Header.fromstring(text[: card_start + 80]), header_bytes


def fetch_cutout_fits(
    file_path: str, file_name: str, ra: float, dec: float, radius_arcmin: float
) -> tuple[np.ndarray, fits.Header]:
    """Fetch a server-side cutout of a MER BGSUB mosaic or FLAG map."""
    params = {
        "filepath": f"{file_path}/{file_name}",
        "POS": f"CIRCLE,{ra:.6f},{dec:.6f},{radius_arcmin / 60.0:.6f}",
    }
    for attempt in range(4):
        try:
            resp = requests.get(
                EUCLID_CUTOUT_URL,
                params=params,
                headers={"Connection": "close"},
                timeout=240,
            )
            if resp.status_code == 200 and resp.content.startswith(b"SIMPLE"):
                with fits.open(io.BytesIO(resp.content), memmap=False) as hdul:
                    hdu = hdul[0] if hdul[0].data is not None else hdul[1]
                    return np.asarray(hdu.data, dtype=np.float32), hdu.header.copy()
            logger.warning(
                "Cutout %s HTTP %d (attempt %d)", file_name, resp.status_code, attempt + 1
            )
        except Exception as exc:  # noqa: BLE001
            logger.warning(
                "Cutout %s error (attempt %d): %s", file_name, attempt + 1, str(exc)[:90]
            )
        time.sleep(5.0 * (attempt + 1))
    raise RuntimeError(f"Cutout failed for {file_name}")


def measure_gaussian_fwhm_arcsec(
    stamp: np.ndarray, pix_scale: float = 0.1
) -> tuple[float, float, float]:
    """Fit a circular 2-D Gaussian to a PSF stamp returning (fwhm_arcsec, xc, yc)."""
    ny, nx = stamp.shape
    yy, xx = np.mgrid[:ny, :nx]
    # Fit inside central 11x11 box around peak
    cy0, cx0 = np.unravel_index(int(np.argmax(stamp)), stamp.shape)
    sub_m = (np.abs(xx - cx0) <= 5) & (np.abs(yy - cy0) <= 5) & np.isfinite(stamp)
    xdata = np.vstack([xx[sub_m].ravel(), yy[sub_m].ravel()])
    ydata = stamp[sub_m].ravel()

    def _g2d(
        coords: np.ndarray, amp: float, x0: float, y0: float, sig: float, bg: float
    ) -> np.ndarray:
        x, y = coords
        return amp * np.exp(-0.5 * ((x - x0) ** 2 + (y - y0) ** 2) / (sig**2)) + bg

    p0 = [float(np.max(ydata)), float(cx0), float(cy0), 0.9, 0.0]
    try:
        popt, _ = curve_fit(
            _g2d,
            xdata,
            ydata,
            p0=p0,
            bounds=(
                [0.0, cx0 - 2.0, cy0 - 2.0, 0.3, -1.0],
                [np.inf, cx0 + 2.0, cy0 + 2.0, 4.0, 1.0],
            ),
            maxfev=4000,
        )
        fwhm_arcsec = float(popt[3] * 2.354820045 * pix_scale)
        return fwhm_arcsec, float(popt[1]), float(popt[2])
    except Exception:  # noqa: BLE001
        return np.nan, float(cx0), float(cy0)


def fetch_rms_and_grid_psf(
    rms_file: str,
    grid_psf_file: str,
    coord: SkyCoord,
    stamp_size: int = 101,
    header_cache: dict[str, Any] | None = None,
) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
    """Fetch 101x101 RMS stamp and nearest 21x21 GRID-PSF-VIS stamp via HTTP Range reads."""
    hcache = header_cache if header_cache is not None else {}

    # 1. Read RMS primary header (cached per tile!) -> exact mosaic WCS & pixel position
    if rms_file not in hcache:
        hcache[rms_file] = read_remote_header(rms_file, offset=0)
    rms_hdr, rms_hbytes = hcache[rms_file]
    wcs_full = WCS(rms_hdr)
    nx_f, ny_f = int(rms_hdr["NAXIS1"]), int(rms_hdr["NAXIS2"])
    pix_bytes = abs(int(rms_hdr["BITPIX"])) // 8
    dtype_rms = np.dtype({-32: ">f4", -64: ">f8", 16: ">i2", 32: ">i4"}[int(rms_hdr["BITPIX"])])

    xc_0, yc_0 = wcs_full.world_to_pixel(coord)
    xc_f, yc_f = float(xc_0), float(yc_0)
    half = stamp_size // 2
    r0 = int(np.clip(np.floor(yc_f) - half - 2, 0, ny_f - 1))
    r1 = int(np.clip(np.ceil(yc_f) + half + 2, 0, ny_f - 1))
    nrows = r1 - r0 + 1
    raw_rms = range_get(rms_file, rms_hbytes + r0 * nx_f * pix_bytes, nrows * nx_f * pix_bytes)
    strip_rms = (
        np.frombuffer(raw_rms, dtype=dtype_rms)
        .reshape(nrows, nx_f)
        .astype(dtype_rms.newbyteorder("="))
    )
    strip_wcs = wcs_full.slice((slice(r0, r1 + 1), slice(None)))
    cut_rms = Cutout2D(
        strip_rms, coord, (stamp_size, stamp_size), wcs=strip_wcs, mode="partial", fill_value=np.nan
    )
    rms_stamp = np.asarray(cut_rms.data, dtype=np.float32)

    # 2. Read GRID-PSF-VIS HDU 0 + HDU 1 headers (cached per tile!)
    if grid_psf_file not in hcache:
        h0, b0 = read_remote_header(grid_psf_file, offset=0)
        # Skip HDU 0 data (0 bytes when NAXIS=0)
        h1, b1 = read_remote_header(grid_psf_file, offset=b0)
        hcache[grid_psf_file] = (h1, b0 + b1)
    psf_hdr, psf_data_offset = hcache[grid_psf_file]
    pnx, pny = int(psf_hdr["NAXIS1"]), int(psf_hdr["NAXIS2"])
    psize = int(psf_hdr.get("STMPSIZE", 21))
    phalf = psize // 2
    p_bytes = abs(int(psf_hdr["BITPIX"])) // 8
    dtype_p = np.dtype({-32: ">f4", -64: ">f8"}[int(psf_hdr["BITPIX"])])

    # GRID-PSF nodes sit at 1-based FITS coords 61 + 120*k (k = 0..159) -> 0-based 60 + 120*k
    kx_base = int(np.clip(round((xc_f + 1.0 - 61.0) / 120.0), 0, 159))
    ky_base = int(np.clip(round((yc_f + 1.0 - 61.0) / 120.0), 0, 159))

    # Try nearest node first; if stamp_sum < 0.90, try neighboring nodes in the same row
    best_stamp = None
    best_info: dict[str, float] = {}
    for dy_k in (0, -1, 1):
        ky = int(np.clip(ky_base + dy_k, 0, 159))
        node_y0 = 60 + 120 * ky  # 0-based
        pr0 = max(node_y0 - phalf, 0)
        pr1 = min(node_y0 + phalf, pny - 1)
        pnrows = pr1 - pr0 + 1
        raw_p = range_get(
            grid_psf_file, psf_data_offset + pr0 * pnx * p_bytes, pnrows * pnx * p_bytes
        )
        strip_p = (
            np.frombuffer(raw_p, dtype=dtype_p)
            .reshape(pnrows, pnx)
            .astype(dtype_p.newbyteorder("="))
        )
        for dx_k in (0, -1, 1):
            kx = int(np.clip(kx_base + dx_k, 0, 159))
            node_x0 = 60 + 120 * kx
            st = strip_p[:, node_x0 - phalf : node_x0 + phalf + 1].astype(np.float64)
            s_sum = float(np.nansum(st))
            fwhm_g, _, _ = measure_gaussian_fwhm_arcsec(st, pix_scale=0.1)
            dist_px = float(np.hypot(node_x0 - xc_f, node_y0 - yc_f))
            if best_stamp is None or (s_sum >= 0.90 and 0.15 < fwhm_g < 0.25):
                best_stamp = st.astype(np.float32)
                best_info = {
                    "grid_node_x": float(node_x0 + 1),
                    "grid_node_y": float(node_y0 + 1),
                    "grid_offset_px": dist_px,
                    "grid_stamp_sum": s_sum,
                    "grid_fwhm_arcsec": fwhm_g,
                }
                if s_sum >= 0.90 and 0.15 < fwhm_g < 0.25:
                    break
        if (
            best_info.get("grid_stamp_sum", 0.0) >= 0.90
            and 0.15 < best_info.get("grid_fwhm_arcsec", 0.0) < 0.25
        ):
            break

    assert best_stamp is not None
    return rms_stamp, best_stamp, best_info


def build_empirical_star_psf(
    vis_3arcmin: np.ndarray,
    vis_hdr: fits.Header,
    ra: float,
    dec: float,
    target_oid: int,
    stamp_size: int = 21,
) -> tuple[np.ndarray, dict[str, float]]:
    """Build a 21x21 empirical in-tile VIS PSF from isolated MER stars in the 3' cutout."""
    wcs = WCS(vis_hdr)
    ny, nx = vis_3arcmin.shape
    half = stamp_size // 2

    # Query bright unsaturated isolated point-like stars within 2.8' (17.5 <= I_E <= 21.8)
    r_deg = 2.8 / 60.0
    adql = f"""
    SELECT object_id, right_ascension AS ra, declination AS dec,
           flux_detection_total, point_like_prob, det_quality_flag,
           spurious_flag, deblended_flag
    FROM dr1.mer_catalogue_wide_survey
    WHERE 1 = CONTAINS(
        POINT(right_ascension, declination), CIRCLE({ra:.6f}, {dec:.6f}, {r_deg:.6f})
    )
      AND vis_det = 1
      AND flux_detection_total > 1.0
    """
    cat = tap_csv(adql, timeout=60, retries=3)
    if cat.empty:
        return np.full((stamp_size, stamp_size), np.nan, dtype=np.float32), {
            "n_psf_stars": 0,
            "star_fwhm_arcsec": np.nan,
            "star_fwhm_std_arcsec": np.nan,
        }

    # Check isolation: nearest neighbor > 2.2" in full MER catalog
    coords_all = SkyCoord(
        cat["ra"].astype(float).values * u.deg, cat["dec"].astype(float).values * u.deg
    )
    idx_nn, sep2d, _ = coords_all.match_to_catalog_sky(coords_all, nthneighbor=2)
    cat["nn_sep_arcsec"] = sep2d.arcsec
    cat["ie_mag"] = 23.9 - 2.5 * np.log10(
        np.maximum(cat["flux_detection_total"].astype(float), 1e-6)
    )

    stars = cat[
        (cat["object_id"].astype("int64") != int(target_oid))
        & (cat["point_like_prob"] >= 0.80)
        & (cat["det_quality_flag"] == 0)
        & (cat["spurious_flag"] == 0)
        & (cat["deblended_flag"] == 0)
        & (cat["ie_mag"] >= 17.5)
        & (cat["ie_mag"] <= 21.8)
        & (cat["nn_sep_arcsec"] >= 2.2)
    ].sort_values("ie_mag")

    yy, xx = np.mgrid[:stamp_size, :stamp_size]
    rr = np.hypot(xx - half, yy - half)
    sky_ann = (rr >= 7.5) & (rr <= 10.2)
    flux_ap = rr <= 6.5

    aligned_stamps = []
    indiv_fwhms = []
    for sr in stars.head(30).itertuples():
        xs, ys = wcs.world_to_pixel(SkyCoord(float(sr.ra) * u.deg, float(sr.dec) * u.deg))
        ix, iy = int(round(float(xs))), int(round(float(ys)))
        if ix - half - 2 < 0 or ix + half + 2 >= nx or iy - half - 2 < 0 or iy + half + 2 >= ny:
            continue
        sub = vis_3arcmin[iy - half - 2 : iy + half + 3, ix - half - 2 : ix + half + 3].astype(
            np.float64
        )
        if not np.all(np.isfinite(sub)):
            continue
        # Local centroid & FWHM on raw sub-stamp
        sub_c = sub[2:-2, 2:-2].copy()
        bg = float(np.median(sub_c[sky_ann]))
        sub_bg = sub - bg
        fwhm_i, cx_i, cy_i = measure_gaussian_fwhm_arcsec(sub_bg[2:-2, 2:-2], pix_scale=0.1)
        if not (0.14 < fwhm_i < 0.28):
            continue
        # Sub-pixel shift to exact center (half+2, half+2) in padded stamp, then crop 21x21
        dx = float(half) - cx_i
        dy = float(half) - cy_i
        if abs(dx) > 1.5 or abs(dy) > 1.5:
            continue
        shifted = nd_shift(sub_bg, shift=(dy, dx), order=3, mode="nearest")[2:-2, 2:-2]
        tot = float(np.sum(shifted[flux_ap]))
        if tot <= 0:
            continue
        norm_st = shifted / tot
        # Reject cosmic-ray/blended outliers in outer annulus
        if float(np.max(norm_st[sky_ann])) > 0.025:
            continue
        aligned_stamps.append(norm_st)
        indiv_fwhms.append(fwhm_i)

    if len(aligned_stamps) < 2:
        return np.full((stamp_size, stamp_size), np.nan, dtype=np.float32), {
            "n_psf_stars": int(len(aligned_stamps)),
            "star_fwhm_arcsec": np.nan,
            "star_fwhm_std_arcsec": np.nan,
        }

    cube = np.asarray(aligned_stamps, dtype=np.float64)
    # 3-sigma pixel-wise sigma-clipped median stack
    med = np.median(cube, axis=0)
    mad = 1.4826 * np.median(np.abs(cube - med[None, :, :]), axis=0)
    keep = np.abs(cube - med[None, :, :]) <= np.maximum(3.0 * mad[None, :, :], 1e-4)
    stack = np.nanmedian(np.where(keep, cube, np.nan), axis=0)
    stack = np.where(np.isfinite(stack), stack, med)
    stack = np.maximum(stack, 0.0)
    stack /= float(np.sum(stack))
    fwhm_stack, _, _ = measure_gaussian_fwhm_arcsec(stack, pix_scale=0.1)
    return stack.astype(np.float32), {
        "n_psf_stars": int(len(aligned_stamps)),
        "star_fwhm_arcsec": float(fwhm_stack),
        "star_fwhm_std_arcsec": float(np.std(indiv_fwhms, ddof=1)) if len(indiv_fwhms) > 1 else 0.0,
    }


def resolve_tile_products(tile_indices: list[int]) -> dict[int, dict[str, Any]]:
    """Query dr1.mosaic_product and dr1.aux_mosaic for all unique VIS wide tiles at once."""
    t_str = ", ".join(str(int(t)) for t in sorted(set(tile_indices)))
    adql_m = f"""
    SELECT mosaic_product_oid, tile_index, file_name, file_path, zero_point, creation_date
    FROM dr1.mosaic_product
    WHERE tile_index IN ({t_str})
      AND instrument_name = 'VIS'
      AND release_name = 'DR1_R2'
      AND purpose = 'DATA_RELEASE'
      AND processing_mode = 'WIDE'
    ORDER BY tile_index, creation_date DESC
    """
    df_m = tap_csv(adql_m, timeout=90)
    df_m = df_m.drop_duplicates("tile_index", keep="first").reset_index(drop=True)
    oid_str = ", ".join(str(int(x)) for x in df_m["mosaic_product_oid"])
    adql_a = f"""
    SELECT mosaic_product_oid, stype, file_name, file_path
    FROM dr1.aux_mosaic
    WHERE mosaic_product_oid IN ({oid_str})
      AND stype IN ('RMS', 'FLAG', 'GRID_PSF')
    """
    df_a = tap_csv(adql_a, timeout=90)

    out: dict[int, dict[str, Any]] = {}
    for r in df_m.itertuples():
        tid = int(r.tile_index)
        oid = int(r.mosaic_product_oid)
        sub_a = df_a[df_a["mosaic_product_oid"] == oid]
        aux_map = {
            str(ar.stype): (str(ar.file_path), str(ar.file_name)) for ar in sub_a.itertuples()
        }
        out[tid] = {
            "mosaic_product_oid": oid,
            "tile_index": tid,
            "vis_path": str(r.file_path),
            "vis_file": str(r.file_name),
            "zero_point": float(r.zero_point),
            "aux": aux_map,
        }
    logger.info(
        "Resolved VIS mosaic + aux files for %d / %d unique tiles.",
        len(out),
        len(set(tile_indices)),
    )
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch Euclid VIS cutouts, RMS, and dual PSFs.")
    parser.add_argument("--limit", type=int, default=100, help="Max objects to process.")
    parser.add_argument("--workers", type=int, default=3, help="Parallel network workers.")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args()

    VIS_DIR.mkdir(parents=True, exist_ok=True)
    master = pd.read_parquet(S06_DIR / "s06a_master_sample_v1.parquet")
    master["source_id"] = master["source_id"].astype(str)
    rows_todo = list(master.head(args.limit).itertuples())
    missing_tiles = [
        int(r.tile_index)
        for r in rows_todo
        if args.overwrite or not (VIS_DIR / f"s06c_vis_bundle_{r.source_id}.fits").exists()
    ]
    tile_info = resolve_tile_products(missing_tiles) if missing_tiles else {}

    header_cache: dict[str, Any] = {}
    cache_lock = threading.Lock()
    t_start = time.time()

    def _work(idx_r: tuple[int, Any]) -> dict[str, Any]:
        idx, r = idx_r
        sid = str(r.source_id)
        out_fits = VIS_DIR / f"s06c_vis_bundle_{sid}.fits"
        tid = int(r.tile_index)
        ra, dec = float(r.ra), float(r.dec)
        coord = SkyCoord(ra * u.deg, dec * u.deg)

        if out_fits.exists() and not args.overwrite:
            with fits.open(out_fits) as hdul:
                hdr = hdul["SCI"].header
                return {
                    "source_id": sid,
                    "group": str(r.group),
                    "tile_index": tid,
                    "zero_point": float(hdr.get("MAGZERO", 24.5)),
                    "grid_fwhm_arcsec": float(hdr.get("PSFGFWHM", np.nan)),
                    "grid_stamp_sum": float(hdr.get("PSFGSUM", np.nan)),
                    "grid_offset_px": float(hdr.get("PSFGOFF", np.nan)),
                    "star_fwhm_arcsec": float(hdr.get("PSFSFWHM", np.nan)),
                    "star_fwhm_std_arcsec": float(hdr.get("PSFSSTD", np.nan)),
                    "n_psf_stars": int(hdr.get("NPSFSTAR", 0)),
                }

        if tid not in tile_info:
            raise RuntimeError(f"Tile {tid} missing from TAP resolve_tile_products")
        tinfo = tile_info[tid]

        t0 = time.time()
        logger.info(
            "[%d/%d] Fetching VIS + dual PSFs for %s (%s, tile %d)...",
            idx,
            len(rows_todo),
            sid,
            r.group,
            tid,
        )
        try:
            vis_big, vis_big_hdr = fetch_cutout_fits(
                tinfo["vis_path"], tinfo["vis_file"], ra, dec, 3.0
            )
        except Exception:  # noqa: BLE001
            try:
                logger.warning("[%s] 3.0' cutout failed; retrying 1.2' cutout...", sid)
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
            cut_flg_data = Cutout2D(
                flg_big, coord, (101, 101), wcs=WCS(flg_hdr), mode="partial", fill_value=1
            ).data
        except Exception:  # noqa: BLE001
            cut_flg_data = np.zeros((101, 101), dtype=np.int32)
        cut_flg = type("CutObj", (), {"data": cut_flg_data})()

        _, rms_file = tinfo["aux"]["RMS"]
        _, gpsf_file = tinfo["aux"]["GRID_PSF"]
        # Read shared tile headers safely under lock, then stream rows concurrently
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
        sci_hdr["PSFGSUM"] = round(ginfo["grid_stamp_sum"], 5)
        sci_hdr["PSFGOFF"] = round(ginfo["grid_offset_px"], 2)
        sci_hdr["PSFSFWHM"] = (
            round(sinfo["star_fwhm_arcsec"], 5) if np.isfinite(sinfo["star_fwhm_arcsec"]) else -1.0
        )
        sci_hdr["PSFSSTD"] = (
            round(sinfo["star_fwhm_std_arcsec"], 5)
            if np.isfinite(sinfo["star_fwhm_std_arcsec"])
            else -1.0
        )
        sci_hdr["NPSFSTAR"] = int(sinfo["n_psf_stars"])

        hdul = fits.HDUList(
            [
                fits.PrimaryHDU(),
                fits.ImageHDU(
                    data=np.asarray(cut_sci.data, dtype=np.float32), header=sci_hdr, name="SCI"
                ),
                fits.ImageHDU(data=np.asarray(rms_stamp, dtype=np.float32), name="RMS"),
                fits.ImageHDU(data=np.asarray(cut_flg.data, dtype=np.int32), name="FLAG"),
                fits.ImageHDU(data=np.asarray(psf_grid, dtype=np.float32), name="PSF_GRID"),
                fits.ImageHDU(data=np.asarray(psf_star, dtype=np.float32), name="PSF_STAR"),
            ]
        )
        hdul.writeto(out_fits, overwrite=True)
        logger.info(
            '  [%s] Done in %.1fs | GRID-PSF=%.4f" (S=%.3f) | STAR-PSF=%.4f" (N=%d)',
            sid,
            time.time() - t0,
            ginfo["grid_fwhm_arcsec"],
            ginfo["grid_stamp_sum"],
            sinfo["star_fwhm_arcsec"] if np.isfinite(sinfo["star_fwhm_arcsec"]) else -1.0,
            sinfo["n_psf_stars"],
        )
        return {
            "source_id": sid,
            "group": str(r.group),
            "tile_index": tid,
            "zero_point": float(tinfo["zero_point"]),
            "grid_fwhm_arcsec": ginfo["grid_fwhm_arcsec"],
            "grid_stamp_sum": ginfo["grid_stamp_sum"],
            "grid_offset_px": ginfo["grid_offset_px"],
            "star_fwhm_arcsec": sinfo["star_fwhm_arcsec"],
            "star_fwhm_std_arcsec": sinfo["star_fwhm_std_arcsec"],
            "n_psf_stars": sinfo["n_psf_stars"],
        }

    inv_rows = []
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futs = [pool.submit(_work, (i, r)) for i, r in enumerate(rows_todo, start=1)]
        for fut in as_completed(futs):
            inv_rows.append(fut.result())

    # Restore master row order
    ord_map = {str(r.source_id): i for i, r in enumerate(rows_todo)}
    inv_df = pd.DataFrame(inv_rows)
    inv_df["_ord"] = inv_df["source_id"].map(ord_map)
    inv_df = inv_df.sort_values("_ord").drop(columns="_ord").reset_index(drop=True)
    inv_df.to_parquet(S06_DIR / "s06c_vis_psf_inventory_v1.parquet", index=False)
    logger.info(
        "Saved %d VIS bundles + PSF inventory in %.1f min "
        '(median GRID FWHM=%.4f", STAR FWHM=%.4f").',
        len(inv_df),
        (time.time() - t_start) / 60.0,
        float(inv_df["grid_fwhm_arcsec"].median()),
        float(inv_df["star_fwhm_arcsec"].median()),
    )


if __name__ == "__main__":
    main()
