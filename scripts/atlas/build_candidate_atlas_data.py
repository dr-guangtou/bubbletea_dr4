"""Build Self-Contained Data Payload for the Interactive UCD & cE Candidate Atlas.

Assembles all 17 active premier/confirmed lonely UCD & M32-like cE candidates across Stages 7F,
8A, and 9:
  - 6 Faint Lonely Local-UCD Finalists (5 Premier + 1 Marginal from Stages 7F & 8A),
  - 5 Euclid DR1 + 102-Ch SPHEREx Lonely cE Discoveries (4 Gold + 1 Silver, Stage 9 Track 2),
  - 6 All-Sky DESI DR1 Spec-Confirmed Lonely cE Discoveries (3 Passive + 3 PSB, Stage 9 Track 1).

For each candidate, fetches/loads and embeds:
  1. True three-color Euclid DR1 RGB (15"x15", 0.1"/px: R=H_E, G=(Y_E+J_E)/2, B=VIS; North UP,
     East LEFT) + high-resolution 0.1" VIS mono cutout (with HTTP 206 range-read fallback).
  2. Three-color ground-based optical RGB (Legacy Survey DR10 g/r/z, or DR9/PS1 fallback in North)
     at both matched 15"x15" close-up AND 2'x2' wide field.
  3. Complete broadband optical + Euclid + unWISE SED + 102-channel NIR-deblended SPHEREx spectrum
     (raw channels + 15-bin weighted curve) + calibrated EAZY P(z) posterior (or rest-frame 1-D
     DESI DR1 optical spectrum for Track 1).
  4. Quantitative relation to the 6 nearest potential massive host galaxies (projected separation
     R_proj [kpc], R_proj / R_vir, velocity offset dv [km/s], host log M_*, R_vir, sky bearing,
     and direct Legacy Survey viewer links).

Outputs:
  - ``~/data/gaia/storage/atlas/candidate_atlas_data_v1.json``
"""

from __future__ import annotations

import base64
import concurrent.futures
import io
import json
import logging
import sys
import time
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS
from PIL import Image

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import PROJECT_ROOT, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.euclid import (
    EUCLID_BANDS,
    fetch_euclid_band_cutout,
    fetch_legacy_cutout_jpeg,
    lookup_euclid_mosaics_by_tiles,
    make_euclid_rgb,
    make_vis_greyscale,
    read_euclid_flux_ujy,
)

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s06_photoz_structure"))
from fetch_s06c_euclid_vis_and_psfs import range_get, read_remote_header  # noqa: E402
from run_s06b_eazy_photoz import BAND_WL_UM, deredden_factor, pdf_from_lnp  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("build_atlas_data")

ATLAS_DIR = STORAGE_DIR / "atlas"
CUT_DIR = ATLAS_DIR / "cutouts"
OUT_JSON = ATLAS_DIR / "candidate_atlas_data_v1.json"

S07_DIR = STORAGE_DIR / "s07_allsky"
S08_DIR = STORAGE_DIR / "s08_faint_census"
S09_DIR = STORAGE_DIR / "s09_lonely_ce"
S05_SPX_DIR = STORAGE_DIR / "s05_spherex" / "results"
HOSTS_3D_PQ = S09_DIR / "s09a_unified_3d_hosts_z0p06_v1.parquet"

C_KMS = 299792.458
H0_KMS_MPC = 70.0


def _sf(val: Any) -> float | None:
    """Convert numeric scalar safely to JSON-friendly rounded float or None."""
    try:
        v = float(val)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def _arr_to_png_b64(img_uint8: np.ndarray, out_size: int = 260) -> str:
    """Encode an RGB or grayscale uint8 image (already North-UP) as a crisp base64 PNG data URI."""
    im = Image.fromarray(img_uint8)
    if im.size != (out_size, out_size):
        im = im.resize(
            (out_size, out_size),
            Image.Resampling.NEAREST if out_size <= 260 else Image.Resampling.BICUBIC,
        )
    buf = io.BytesIO()
    im.save(buf, format="PNG", optimize=True)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii")


def _file_to_data_uri(path: Path, mime: str = "image/jpeg") -> str:
    """Encode a cached JPEG/PNG file as a base64 data URI."""
    return f"data:{mime};base64," + base64.b64encode(path.read_bytes()).decode("ascii")


def _fetch_band_with_range_fallback(
    file_path: str,
    file_name: str,
    ra: float,
    dec: float,
    out_path: Path,
    stamp_px: int = 151,
) -> Path | None:
    """Fetch a 15\"x15\" Euclid FITS band cutout with HTTP 206 byte-range fallback on HTTP 500."""
    got = fetch_euclid_band_cutout(
        file_path, file_name, ra, dec, half_size_arcsec=7.55, out_path=out_path
    )
    if got is not None:
        return got
    # Fallback: direct HTTP 206 range read of the exact row strip around (ra, dec)
    try:
        hdr, hbytes = read_remote_header(file_name, offset=0)
        w = WCS(hdr)
        nx, ny = int(hdr["NAXIS1"]), int(hdr["NAXIS2"])
        pb = abs(int(hdr["BITPIX"])) // 8
        dt = np.dtype({-32: ">f4", -64: ">f8"}[int(hdr["BITPIX"])])
        coord = SkyCoord(ra * u.deg, dec * u.deg)
        _, y0 = w.world_to_pixel(coord)
        half = stamp_px // 2 + 12
        r0 = int(np.clip(np.floor(float(y0)) - half, 0, ny - 1))
        r1 = int(np.clip(np.ceil(float(y0)) + half, 0, ny - 1))
        nr = r1 - r0 + 1
        raw = range_get(file_name, hbytes + r0 * nx * pb, nr * nx * pb)
        strip = np.frombuffer(raw, dtype=dt).reshape(nr, nx).astype(dt.newbyteorder("="))
        sw = w.slice((slice(r0, r1 + 1), slice(None)))
        cut = Cutout2D(
            strip, coord, (stamp_px, stamp_px), wcs=sw, mode="partial", fill_value=np.nan
        )
        chdr = hdr.copy()
        chdr.update(cut.wcs.to_header())
        out_path.parent.mkdir(parents=True, exist_ok=True)
        fits.PrimaryHDU(data=np.asarray(cut.data, dtype=np.float32), header=chdr).writeto(
            out_path, overwrite=True
        )
        return out_path
    except Exception as exc:  # noqa: BLE001
        logger.warning("Range fallback failed for %s: %s", file_name, str(exc)[:80])
        return None


def build_euclid_rgb_and_vis(
    sid: str, ra: float, dec: float, tile_index: int, tile_lookup: dict[str, Any]
) -> tuple[str | None, str | None]:
    """Fetch VIS/Y/J/H 15\"x15\" cutouts and return North-UP (euclid_rgb_b64, euclid_vis_b64)."""
    tinfo = tile_lookup.get(str(int(tile_index)), {})
    if not tinfo:
        return None, None

    flux_by_band: dict[str, np.ndarray] = {}
    for band in EUCLID_BANDS:
        binfo = tinfo.get(band)
        if not binfo:
            continue
        p = CUT_DIR / f"euc_{sid}_{band}.fits"
        got = _fetch_band_with_range_fallback(
            binfo["file_path"], binfo["file_name"], ra, dec, p, stamp_px=151
        )
        if got is not None:
            flux_by_band[band] = read_euclid_flux_ujy(got, float(binfo["zero_point"]))

    # Center-crop all bands to identical square shape (150x150 = 15"x15")
    if flux_by_band:
        h_min = min(arr.shape[0] for arr in flux_by_band.values())
        w_min = min(arr.shape[1] for arr in flux_by_band.values())
        sz = min(h_min, w_min, 151)
        for b, arr in list(flux_by_band.items()):
            cy, cx = arr.shape[0] // 2, arr.shape[1] // 2
            h0, w0 = max(cy - sz // 2, 0), max(cx - sz // 2, 0)
            flux_by_band[b] = arr[h0 : h0 + sz, w0 : w0 + sz]

    rgb_b64, vis_b64 = None, None
    if all(b in flux_by_band for b in EUCLID_BANDS):
        rgb = make_euclid_rgb(flux_by_band)
        if rgb is not None:
            # Flip vertically so North is UP, East is LEFT (matching Legacy Survey JPEGs!)
            rgb_b64 = _arr_to_png_b64(np.flipud(rgb), out_size=260)
    if "VIS" in flux_by_band:
        vg = make_vis_greyscale(flux_by_band["VIS"])
        # Render VIS mono with subtle warm-ivory astronomy stretch (magma-inspired or crisp gray)
        v_u8 = np.clip(np.flipud(vg) * 255.0, 0, 255).astype(np.uint8)
        vis_b64 = _arr_to_png_b64(v_u8, out_size=260)
    return rgb_b64, vis_b64


def fetch_ground_cutouts(sid: str, ra: float, dec: float) -> tuple[str | None, str | None, str]:
    """Fetch matched 15\"x15\" close-up and 2'x2' wide ground optical 3-color JPEGs."""
    close_b64, wide_b64, used_layer = None, None, "ls-dr10"
    for layer in ("ls-dr10", "ls-dr9", "ps1"):
        p_c = CUT_DIR / f"opt_{sid}_{layer}_close15.jpg"
        got = fetch_legacy_cutout_jpeg(ra, dec, p_c, pixscale=0.10, size_px=150, layers=(layer,))
        if got is not None:
            close_b64 = _file_to_data_uri(got, "image/jpeg")
            used_layer = layer
            p_w = CUT_DIR / f"opt_{sid}_{layer}_wide120.jpg"
            got_w = fetch_legacy_cutout_jpeg(
                ra, dec, p_w, pixscale=0.60, size_px=200, layers=(layer,)
            )
            if got_w is not None:
                wide_b64 = _file_to_data_uri(got_w, "image/jpeg")
            break
    return close_b64, wide_b64, used_layer


def extract_broadband_sed(row: pd.Series) -> list[dict[str, Any]]:
    """Build MW-dereddened broadband Optical + Euclid + unWISE SED points in uJy."""
    ebv = _sf(row.get("ebv_sf11_med")) or 0.02
    pts: list[dict[str, Any]] = []

    def _add(band: str, survey: str, wl: float, fl: float | None, er: float | None) -> None:
        if fl is None or fl <= 0:
            return
        e_use = er if (er is not None and er > 0) else 0.05 * fl
        pts.append(
            {
                "band": band,
                "survey": survey,
                "wl_um": round(wl, 4),
                "flux_ujy": round(fl, 3),
                "err_ujy": round(e_use, 3),
                "ab_mag": round(23.9 - 2.5 * float(np.log10(fl)), 2),
                "snr": round(fl / max(e_use, 1e-6), 1),
            }
        )

    # 1. Optical DECam / Legacy (already MW-dereddened in ls_*_ab)
    has_ls = _sf(row.get("ls_r_ab")) is not None
    if has_ls:
        for b in ("g", "r", "i", "z"):
            mag = _sf(row.get(f"ls_{b}_ab"))
            snr = _sf(row.get(f"ls_{b}_snr"))
            if mag is not None and 10.0 < mag < 26.0:
                fl = 10.0 ** ((23.9 - mag) / 2.5)
                er = float(np.hypot(fl / snr if (snr and snr > 1) else 0.08 * fl, 0.03 * fl))
                _add(f"DECam {b}", "Legacy DR10", BAND_WL_UM[f"decam_{b}"], fl, er)
    else:
        for b in ("g", "r", "i", "z", "y"):
            fl_raw = _sf(row.get(f"f_ps1_{b}_ujy"))
            er_raw = _sf(row.get(f"e_ps1_{b}_ujy"))
            if fl_raw is not None and fl_raw > 0:
                fac = deredden_factor(BAND_WL_UM[f"ps1_{b}"], ebv)
                fl = fl_raw * fac
                er = float(np.hypot((er_raw * fac) if er_raw else 0.05 * fl, 0.03 * fl))
                _add(f"PS1 {b}", "Pan-STARRS1", BAND_WL_UM[f"ps1_{b}"], fl, er)

    # 2. Euclid VIS, Y, J, H (observed -> deredden)
    for lbl, bk, fc, ec in (
        ("Euclid VIS", "euclid_vis", "flux_detection_total", "fluxerr_detection_total"),
        ("Euclid Y_E", "euclid_y", "flux_y_templfit", "fluxerr_y_templfit"),
        ("Euclid J_E", "euclid_j", "flux_j_templfit", "fluxerr_j_templfit"),
        ("Euclid H_E", "euclid_h", "flux_h_templfit", "fluxerr_h_templfit"),
    ):
        fl_raw = _sf(row.get(fc))
        er_raw = _sf(row.get(ec))
        if fl_raw is not None and fl_raw > 0:
            fac = deredden_factor(BAND_WL_UM[bk], ebv)
            fl = fl_raw * fac
            er = float(
                np.hypot((er_raw * fac) if (er_raw and er_raw > 0) else 0.03 * fl, 0.03 * fl)
            )
            _add(lbl, "Euclid DR1", BAND_WL_UM[bk], fl, er)

    # 3. unWISE W1, W2 (already MW-dereddened in ls_w*_ab)
    for b, bk in (("w1", "wise_w1"), ("w2", "wise_w2")):
        mag = _sf(row.get(f"ls_{b}_ab"))
        snr = _sf(row.get(f"ls_{b}_snr"))
        if mag is not None and 10.0 < mag < 24.0 and (snr is None or snr >= 3.0):
            fl = 10.0 ** ((23.9 - mag) / 2.5)
            er = float(np.hypot(fl / snr if (snr and snr > 1) else 0.08 * fl, 0.05 * fl))
            _add(f"unWISE {b.upper()}", "unWISE", BAND_WL_UM[bk], fl, er)

    pts.sort(key=lambda x: x["wl_um"])
    return pts


def extract_spherex_sed(sid: str) -> dict[str, Any] | None:
    """Load 102-channel NIR-deblended SPHEREx spectrum + 15-bin curve + summary metadata."""
    sed_p = S05_SPX_DIR / f"sed102_{sid}.parquet"
    meta_p = S05_SPX_DIR / f"meta_{sid}.json"
    if not sed_p.exists():
        return None
    df = pd.read_parquet(sed_p)
    meta = json.loads(meta_p.read_text(encoding="utf-8")) if meta_p.exists() else {}

    fc = "flux_corr_ujy" if "flux_corr_ujy" in df.columns else "flux_ujy"
    ec = (
        "flux_err_formal_corr_ujy"
        if "flux_err_formal_corr_ujy" in df.columns
        else "flux_err_formal_ujy"
    )
    ok = (
        df["wavelength_um"].notna()
        & df[fc].notna()
        & df[ec].notna()
        & (df[ec] > 0)
        & (df["wavelength_um"] <= 4.95)
    )
    sub = df[ok].copy()
    raw_pts = [
        {
            "wl_um": round(float(r.wavelength_um), 4),
            "flux_ujy": round(float(getattr(r, fc)), 3),
            "err_ujy": round(float(getattr(r, ec)), 3),
            "det": int(r.detector) if hasattr(r, "detector") and pd.notna(r.detector) else 0,
        }
        for r in sub.itertuples()
    ]

    # Clean 15-bin inverse-variance weighted curve across D1-D4 (0.76-3.82 um)
    wls = sub["wavelength_um"].to_numpy(dtype=float)
    flx = sub[fc].to_numpy(dtype=float)
    err = sub[ec].to_numpy(dtype=float)
    edges = np.geomspace(0.76, 3.82, 16)
    binned: list[dict[str, Any]] = []
    for k in range(len(edges) - 1):
        m = (wls >= edges[k]) & (wls < edges[k + 1])
        if np.sum(m) >= 1:
            w = 1.0 / (err[m] ** 2)
            bf = float(np.sum(w * flx[m]) / np.sum(w))
            be = float(1.0 / np.sqrt(np.sum(w)))
            binned.append(
                {
                    "wl_um": round(float(np.mean(wls[m])), 4),
                    "flux_ujy": round(bf, 3),
                    "err_ujy": round(be, 3),
                    "snr": round(bf / max(be, 1e-6), 1),
                    "n_ch": int(np.sum(m)),
                }
            )
    return {
        "mode": str(meta.get("mode", "nir_deblended")),
        "n_used": int(meta.get("n_used", 0)),
        "n_neighbors": int(meta.get("n_neighbors", 0)),
        "snr_1p5um": _sf(meta.get("snr_1p5um")),
        "snr_2p1um": _sf(meta.get("snr_2p1um")),
        "raw": raw_pts,
        "binned": binned,
    }


def extract_desi_1d_spec(sid: str, z_spec: float) -> dict[str, Any] | None:
    """Load rest-frame 1-D DESI DR1 optical spectrum (3,700-6,850 A) binned cleanly for SVG."""
    p = S09_DIR / "track1_desi_spectra" / f"desi_{sid}.npz"
    if not p.exists():
        return None
    npz = np.load(p)
    wl_rest = npz["wl"] / (1.0 + z_spec)
    fl = npz["fl"]
    m = (wl_rest >= 3700.0) & (wl_rest <= 6850.0) & np.isfinite(fl)
    if np.sum(m) < 50:
        return None
    w_m, f_m = wl_rest[m], fl[m]
    # Rebin into 360 crisp ~8.7 A rest-frame pixels so SVG renders smoothly & shows Balmer/CaHK/Ha
    edges = np.linspace(3700.0, 6850.0, 361)
    idx = np.digitize(w_m, edges) - 1
    out_w, out_f = [], []
    for k in range(360):
        sel = idx == k
        if np.any(sel):
            out_w.append(round(float(np.mean(w_m[sel])), 1))
            out_f.append(round(float(np.nanmedian(f_m[sel])), 3))
    return {"wl_rest_a": out_w, "flux_flam": out_f}


def find_nearby_hosts(
    ra: float,
    dec: float,
    z_best: float,
    category: str,
    hosts_df: pd.DataFrame,
) -> dict[str, Any]:
    """Compute top 6 nearest potential massive host galaxies with exact projected/3-D geometry."""
    c_dec = max(float(np.cos(np.deg2rad(dec))), 0.05)
    # Tangent-plane offsets (East positive = +dx_deg for standard math, map displays East LEFT)
    dra_deg = ((hosts_df["ra_deg"].to_numpy(dtype=float) - ra + 180.0) % 360.0) - 180.0
    dx_deg = dra_deg * c_dec
    dy_deg = hosts_df["dec_deg"].to_numpy(dtype=float) - dec
    sep_deg = np.hypot(dx_deg, dy_deg)

    h_dist = hosts_df["dist_mpc"].to_numpy(dtype=float)
    h_z = hosts_df["z_host"].to_numpy(dtype=float)
    h_rvir = hosts_df["r_vir_kpc"].to_numpy(dtype=float)
    h_logm = hosts_df["log_mstar"].to_numpy(dtype=float)

    if category == "UCD":
        # Local-volume hosts D <= 50 Mpc, log M_* >= 9.5 ranked by R_proj / R_vir
        mask = (h_dist <= 50.0) & (h_logm >= 9.5) & (sep_deg <= 30.0)
        mode_lbl = "Local Volume (D <= 50 Mpc, log M* >= 9.5)"
        r_proj_kpc = np.deg2rad(sep_deg) * h_dist * 1000.0
        r_over_rvir = r_proj_kpc / np.maximum(h_rvir, 10.0)
        dv_kms = np.abs(h_z - z_best) * C_KMS / (1.0 + z_best)
        sub_idx = np.where(mask)[0]
        order = sub_idx[np.argsort(r_over_rvir[sub_idx])[:6]]
    else:
        # 3-D host search at candidate redshift
        # (|dv| <= 1,000 km/s for Track 1 spec; <= 4,500 km/s for Track 2 photo-z)
        dv_lim = 1000.0 if category == "cE_Spec" else 4500.0
        dv_kms = np.abs(h_z - z_best) * C_KMS / (1.0 + z_best)
        d_ang_mpc = max((C_KMS * z_best / H0_KMS_MPC) / (1.0 + z_best), 3.0)
        r_proj_kpc = np.deg2rad(sep_deg) * d_ang_mpc * 1000.0
        r_over_rvir = r_proj_kpc / np.maximum(h_rvir, 10.0)
        mask = (dv_kms <= dv_lim) & (r_proj_kpc <= 15000.0)
        if int(np.sum(mask)) < 6:
            # Widen slightly so radar always shows context hosts
            mask = (dv_kms <= max(dv_lim, 6000.0)) & (r_proj_kpc <= 35000.0)
        mode_lbl = (
            f"3-D Spec Velocity Slice (|dv| <= {int(dv_lim):,} km/s)"
            if category == "cE_Spec"
            else f"3-D Photo-z Safety Slice (|dv| <= {int(dv_lim):,} km/s)"
        )
        sub_idx = np.where(mask)[0]
        order = sub_idx[np.argsort(r_proj_kpc[sub_idx])[:6]]

    rows: list[dict[str, Any]] = []
    for j in order:
        h = hosts_df.iloc[int(j)]
        d_use = (
            float(h_dist[j])
            if category == "UCD"
            else max((C_KMS * z_best / H0_KMS_MPC) / (1.0 + z_best), 3.0)
        )
        rows.append(
            {
                "host_name": str(h["host_name"]),
                "host_source": str(h["host_source"]),
                "ra": round(float(h["ra_deg"]), 5),
                "dec": round(float(h["dec_deg"]), 5),
                "dist_mpc": round(float(h["dist_mpc"]), 1),
                "z_host": round(float(h["z_host"]), 5),
                "log_mstar": round(float(h["log_mstar"]), 2),
                "r_vir_kpc": round(float(h["r_vir_kpc"]), 1),
                "sep_arcmin": round(float(sep_deg[j]) * 60.0, 1),
                "r_proj_kpc": round(float(r_proj_kpc[j]), 1),
                "r_over_rvir": round(float(r_over_rvir[j]), 2),
                "dv_kms": round(float(dv_kms[j]), 0),
                "dx_kpc": round(float(np.deg2rad(dx_deg[j]) * d_use * 1000.0), 1),
                "dy_kpc": round(float(np.deg2rad(dy_deg[j]) * d_use * 1000.0), 1),
                "ls_url": (
                    f"https://www.legacysurvey.org/viewer?ra={float(h['ra_deg']):.5f}"
                    f"&dec={float(h['dec_deg']):.5f}&layer=ls-dr10&zoom=13"
                ),
            }
        )
    return {"mode": mode_lbl, "hosts": rows}


def load_pz_curves() -> dict[str, dict[str, Any]]:
    """Load exact calibrated 102-ch EAZY P(z) posteriors for all 11 Euclid+SPHEREx candidates."""
    pz_map: dict[str, dict[str, Any]] = {}

    def _pack(zgrid: np.ndarray, pz: np.ndarray) -> dict[str, Any]:
        # Sample z in [0, 0.25] cleanly (~125 points) for crisp SVG posterior plot
        m = zgrid <= 0.25
        return {
            "z": [round(float(x), 4) for x in zgrid[m]],
            "p": [round(float(y), 4) for y in pz[m]],
            "p_gt_0p25": round(float(np.trapezoid(pz[~m], zgrid[~m])), 4) if np.any(~m) else 0.0,
        }

    # 1. Stage 7F Top 3 full-depth
    r7 = pd.read_parquet(S07_DIR / "s07f_3b_eazy102_fulldepth_res_v1.parquet")
    n7 = np.load(S07_DIR / "s07f_3b_eazy102_fulldepth_raw_v1.npz")
    p7 = pdf_from_lnp(n7["zgrid"], n7["lnp_full"], gamma=1.0)
    for i, sid in enumerate(r7["source_id"].astype(str)):
        pz_map[sid] = _pack(n7["zgrid"], p7[i])

    # 2. Stage 8A expanded 13
    r8 = pd.read_parquet(S08_DIR / "s08a_3b_eazy102_res_v1.parquet")
    n8 = np.load(S08_DIR / "s08a_3b_eazy102_raw_v1.npz")
    p8 = pdf_from_lnp(n8["zgrid"], n8["lnp_clean"], gamma=1.0)
    for i, sid in enumerate(r8["source_id"].astype(str)):
        pz_map[sid] = _pack(n8["zgrid"], p8[i])

    # 3. Stage 9 Track 2 20
    r9 = pd.read_parquet(S09_DIR / "s09d_2_eazy102_res_cache_v1.parquet")
    n9 = np.load(S09_DIR / "s09d_2_eazy102_raw_cache_v1.npz")
    p9 = pdf_from_lnp(n9["zgrid"], n9["lnp_clean"], gamma=1.0)
    for i, sid in enumerate(r9["source_id"].astype(str)):
        pz_map[sid] = _pack(n9["zgrid"], p9[i])

    return pz_map


def main() -> None:
    check_storage_budget()
    ATLAS_DIR.mkdir(parents=True, exist_ok=True)
    CUT_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    hosts_df = pd.read_parquet(HOSTS_3D_PQ)
    pz_map = load_pz_curves()

    # Load master source tables across Stages 7F, 8A, and 9
    s7f_16 = pd.read_parquet(S07_DIR / "s07f_2c_finalists_16_unified_v1.parquet")
    s7f_16["source_id"] = s7f_16["source_id"].astype(str)
    s7f_top3 = pd.read_parquet(S07_DIR / "s07f_3b_top3_fulldepth_comparison_v1.parquet")
    s7f_top3["source_id"] = s7f_top3["source_id"].astype(str)
    s8a = pd.read_parquet(S08_DIR / "s08a_3b_expanded_unified_v1.parquet")
    s8a["source_id"] = s8a["source_id"].astype(str)
    s9_t1 = pd.read_parquet(S09_DIR / "s09b_track1_spec_lonely_ces_v1.parquet")
    s9_t1["source_id"] = s9_t1["source_id"].astype(str)
    s9_t2 = pd.read_parquet(S09_DIR / "s09d_2_track2_102ch_eazy_v1.parquet")
    s9_t2["source_id"] = s9_t2["source_id"].astype(str)
    s9_final = pd.read_csv(
        RECORDS_DIR / "s09_lonely_ce/s09_final_lonely_ce_catalog.csv", dtype={"source_id": str}
    )

    # Assemble ordered candidate list (17 active UCD & cE candidates)
    cand_specs: list[dict[str, Any]] = []

    # --- Group A: 3 Stage 7F Premier Faint Lonely UCDs (Full-Depth SPHEREx) ---
    for r3 in s7f_top3.itertuples():
        sid = str(r3.source_id)
        base = s7f_16[s7f_16["source_id"] == sid].iloc[0]
        cand_specs.append(
            {
                "id": sid,
                "short_label": f"UCD ...{sid[-6:]}",
                "category": "UCD",
                "tier_label": "Premier Faint Lonely UCD (Stage 7F)",
                "stage": "Stage 7F",
                "hemisphere": "South",
                "pop_class": "Old Compact Stellar System",
                "row": base,
                "ra": float(base["ra"]),
                "dec": float(base["dec"]),
                "tile_index": int(base["tile_index"]),
                "euclid_object_id": str(int(base["euclid_object_id"])),
                "mag_primary": _sf(r3.phot_g_mean_mag),
                "mag_band": "G",
                "ie_mag": _sf(base.get("euclid_ie_mag")),
                "g_minus_r": _sf(base.get("ls_g_minus_r")),
                "ye_minus_he": _sf(base.get("euclid_ye_minus_he")),
                "z_type": "SPHEREx 102-ch Full-Depth EAZY",
                "z_map": _sf(r3.full_zmap),
                "z_best": _sf(r3.full_zmed),
                "z_16": _sf(r3.full_z16),
                "z_84": _sf(r3.full_z84),
                "p_primary": _sf(r3.full_p_ucd_box),
                "p_primary_label": "P(UCD box)",
                "p_lowz": _sf(r3.full_p_lt_0p020),
                "p_lowz_label": "P(z < 0.02)",
                "dchi2_star": _sf(r3.full_dchi2_star)
                if hasattr(r3, "full_dchi2_star")
                else _sf(base.get("spx102_dchi2_star")),
                "mv_abs": _sf(r3.full_mv_zmed),
                "re_arcsec": _sf(r3.vis_re_mge_star),
                "re_pc": _sf(r3.full_re_pc_zmed),
                "n_sersic": _sf(base.get("vis_n_free_star")),
                "q_axis": _sf(r3.vis_q_mge_star),
                "disp_7yr_mas": _sf(r3.euclid_gaia_disp_mas),
                "log_mstar": None,
                "sigma_star": None,
                "spec_indices": None,
            }
        )

    # --- Group B: 3 Stage 8A Expanded Faint Lonely UCDs (2 Premier + 1 Marginal) ---
    s8a_sel = s8a[
        s8a["s08a_verdict"].isin(["Top_Local_UCD_Finalist", "Marginal_Local_or_cE"])
    ].copy()
    for _, base in s8a_sel.iterrows():
        sid = str(base["source_id"])
        is_marg = str(base["s08a_verdict"]) == "Marginal_Local_or_cE"
        hemi = "North" if float(base["dec"]) > 0 else "South"
        cand_specs.append(
            {
                "id": sid,
                "short_label": f"UCD ...{sid[-6:]}",
                "category": "UCD",
                "tier_label": "Marginal Local UCD / cE (Stage 8A)"
                if is_marg
                else f"Premier Faint Lonely UCD (Stage 8A {hemi})",
                "stage": "Stage 8A",
                "hemisphere": hemi,
                "pop_class": "Old Compact Stellar System",
                "row": base,
                "ra": float(base["ra"]),
                "dec": float(base["dec"]),
                "tile_index": int(base["tile_index"]),
                "euclid_object_id": str(int(base["euclid_object_id"])),
                "mag_primary": _sf(base["phot_g_mean_mag"]),
                "mag_band": "G",
                "ie_mag": _sf(base.get("euclid_ie_mag")),
                "g_minus_r": _sf(base.get("ls_g_minus_r")),
                "ye_minus_he": _sf(base.get("euclid_ye_minus_he")),
                "z_type": "SPHEREx 102-ch (96 exp) EAZY",
                "z_map": _sf(base.get("spx102_zmap")),
                "z_best": _sf(base.get("spx102_zmed")),
                "z_16": _sf(base.get("spx102_z16")),
                "z_84": _sf(base.get("spx102_z84")),
                "p_primary": _sf(base.get("p_ucd_box")),
                "p_primary_label": "P(UCD box)",
                "p_lowz": _sf(base.get("spx102_p_lt_0p020")),
                "p_lowz_label": "P(z < 0.02)",
                "dchi2_star": _sf(base.get("spx102_dchi2_star")),
                "mv_abs": _sf(base.get("mv_at_zmed")),
                "re_arcsec": _sf(base.get("vis_re_mge_star")),
                "re_pc": _sf(base.get("re_pc_at_zmed")),
                "n_sersic": _sf(base.get("vis_n_free_star")),
                "q_axis": _sf(base.get("vis_q_mge_star")),
                "disp_7yr_mas": _sf(base.get("euclid_gaia_disp_mas")),
                "log_mstar": None,
                "sigma_star": None,
                "spec_indices": None,
            }
        )

    # --- Group C: 5 Stage 9 Track 2 Euclid DR1 + SPHEREx Lonely cEs ---
    t2_sel = s9_t2[
        s9_t2["s09_tier"].isin(["Track2_Gold_Lonely_cE", "Track2_Silver_Lonely_cE"])
    ].sort_values("p_ce_box_z0p035", ascending=False)
    for _, base in t2_sel.iterrows():
        sid = str(base["source_id"])
        is_gold = str(base["s09_tier"]) == "Track2_Gold_Lonely_cE"
        hemi = "North" if float(base["dec"]) > 0 else "South"
        gr = (
            _sf(base.get("ls_g_minus_r"))
            if _sf(base.get("ls_g_minus_r")) is not None
            else _sf(base.get("ps1_g_minus_r"))
        )
        cand_specs.append(
            {
                "id": sid,
                "short_label": f"cE ...{sid[-6:]}",
                "category": "cE_Euclid",
                "tier_label": (
                    "Euclid+SPHEREx Gold Lonely cE"
                    if is_gold
                    else "Euclid+SPHEREx Silver (No Gaia) Lonely cE"
                ),
                "stage": "Stage 9 Track 2",
                "hemisphere": hemi,
                "pop_class": str(base.get("pop_class", "cE")).replace("_", " "),
                "row": base,
                "ra": float(base["ra"]),
                "dec": float(base["dec"]),
                "tile_index": int(base["tile_index"]),
                "euclid_object_id": str(int(base["object_id"])),
                "mag_primary": _sf(base["ie_mag"]),
                "mag_band": "I_E",
                "ie_mag": _sf(base["ie_mag"]),
                "g_minus_r": gr,
                "ye_minus_he": _sf(base.get("ye_minus_he")),
                "z_type": "SPHEREx 102-ch (64 exp) EAZY",
                "z_map": _sf(base.get("spx102_zmap")),
                "z_best": _sf(base.get("spx102_zmed")),
                "z_16": _sf(base.get("spx102_z16")),
                "z_84": _sf(base.get("spx102_z84")),
                "p_primary": _sf(base.get("p_ce_box_z0p035")),
                "p_primary_label": "P(cE box, z<=0.035)",
                "p_lowz": _sf(base.get("p_z_le_0p035")),
                "p_lowz_label": "P(z <= 0.035)",
                "dchi2_star": _sf(base.get("spx102_dchi2_star")),
                "mv_abs": _sf(base.get("mv_at_zmed")),
                "re_arcsec": _sf(base.get("vis_re_sersic_arcsec")),
                "re_pc": _sf(base.get("re_pc_at_zmed")),
                "n_sersic": _sf(base.get("vis_n_sersic")),
                "q_axis": _sf(base.get("vis_q_sersic")),
                "disp_7yr_mas": None,
                "log_mstar": _sf(base.get("log_mstar_msun")),
                "sigma_star": _sf(base.get("sigma_star_msun_pc2")),
                "spec_indices": None,
            }
        )

    # --- Group D: 6 Stage 9 Track 1 DESI DR1 Spec-Confirmed Lonely cEs ---
    t1_sel = s9_t1[
        s9_t1["track1_class"].isin(["Passive_Lonely_cE", "PostStarburst_Lonely_cE"])
    ].sort_values(["track1_class", "iso3d_nearest_rproj_kpc"], ascending=[True, False])
    for _, base in t1_sel.iterrows():
        sid = str(base["source_id"])
        f_row = s9_final[s9_final["source_id"] == sid].iloc[0]
        is_pas = str(base["track1_class"]) == "Passive_Lonely_cE"
        hemi = "North" if float(base["dec"]) > 0 else "South"
        cand_specs.append(
            {
                "id": sid,
                "short_label": f"cE ...{sid[-6:]}",
                "category": "cE_Spec",
                "tier_label": (
                    "DESI Spec-Confirmed Passive Lonely cE"
                    if is_pas
                    else "DESI Spec-Confirmed Post-Starburst Lonely cE"
                ),
                "stage": "Stage 9 Track 1",
                "hemisphere": hemi,
                "pop_class": "Passive Lonely cE" if is_pas else "Post-Starburst Lonely cE",
                "row": base,
                "ra": float(base["ra"]),
                "dec": float(base["dec"]),
                "tile_index": None,
                "euclid_object_id": None,
                "mag_primary": _sf(base["ls_r_ab"]),
                "mag_band": "r",
                "ie_mag": None,
                "g_minus_r": _sf(base.get("ls_g_minus_r")),
                "ye_minus_he": None,
                "z_type": "DESI DR1 Spec-z",
                "z_map": _sf(base["z_use"]),
                "z_best": _sf(base["z_use"]),
                "z_16": _sf(base["z_use"]),
                "z_84": _sf(base["z_use"]),
                "p_primary": 1.0,
                "p_primary_label": "Spec Confirmed",
                "p_lowz": 1.0,
                "p_lowz_label": "z_spec <= 0.035",
                "dchi2_star": None,
                "mv_abs": _sf(f_row["mv_abs"]),
                "re_arcsec": _sf(base.get("ls_shape_r")),
                "re_pc": _sf(base.get("re_pc_ls")),
                "n_sersic": None,
                "q_axis": None,
                "disp_7yr_mas": None,
                "log_mstar": _sf(f_row["log_mstar_msun"]),
                "sigma_star": _sf(f_row["sigma_star_msun_pc2"]),
                "spec_indices": {
                    "dn4000": _sf(base.get("spec_dn4000")),
                    "ew_hdelta_abs_a": _sf(base.get("spec_ew_hdelta_abs_a")),
                    "ew_halpha_em_a": _sf(base.get("spec_ew_halpha_em_a")),
                    "ew_oiii_em_a": _sf(base.get("spec_ew_oiii_em_a")),
                    "desi_n_dwarf_500kpc": int(base.get("desi_3d_n_any_500kpc", 0)),
                    "desi_min_dwarf_kpc": _sf(base.get("desi_3d_min_any_rproj_kpc")),
                },
            }
        )

    # Resolve Euclid 4-band tile mosaics for all 11 Euclid-covered candidates in one batch
    tile_ids = [int(c["tile_index"]) for c in cand_specs if c["tile_index"] is not None]
    tile_lookup = lookup_euclid_mosaics_by_tiles(tile_ids, ATLAS_DIR / "atlas_euclid_tiles_v1.json")
    logger.info("Resolved Euclid 4-band mosaics for %d unique tiles.", len(tile_lookup))

    def _process_one(spec: dict[str, Any]) -> dict[str, Any]:
        sid = spec["id"]
        ra, dec = spec["ra"], spec["dec"]
        euc_rgb, euc_vis = (None, None)
        if spec["tile_index"] is not None:
            euc_rgb, euc_vis = build_euclid_rgb_and_vis(
                sid, ra, dec, spec["tile_index"], tile_lookup
            )
        opt_close, opt_wide, opt_layer = fetch_ground_cutouts(sid, ra, dec)
        bb_sed = extract_broadband_sed(spec["row"])
        spx_sed = extract_spherex_sed(sid)
        desi_spec = (
            extract_desi_1d_spec(sid, float(spec["z_best"]))
            if spec["category"] == "cE_Spec"
            else None
        )
        hosts_info = find_nearby_hosts(
            ra, dec, float(spec["z_best"] or 0.02), spec["category"], hosts_df
        )
        nearest_h = hosts_info["hosts"][0] if hosts_info["hosts"] else None

        logger.info(
            "  Built [%s] (%s) | euc_rgb=%s | opt=%s(%s) | bb=%d | spx=%s | hosts=%d",
            sid,
            spec["category"],
            "OK" if euc_rgb else "None",
            opt_layer,
            "OK" if opt_close else "None",
            len(bb_sed),
            f"{len(spx_sed['binned'])}bins" if spx_sed else "None",
            len(hosts_info["hosts"]),
        )
        return {
            "id": sid,
            "short_label": spec["short_label"],
            "category": spec["category"],
            "tier_label": spec["tier_label"],
            "stage": spec["stage"],
            "hemisphere": spec["hemisphere"],
            "pop_class": spec["pop_class"],
            "ra": round(ra, 6),
            "dec": round(dec, 6),
            "euclid_object_id": spec["euclid_object_id"],
            "mag_primary": round(spec["mag_primary"], 2)
            if spec["mag_primary"] is not None
            else None,
            "mag_band": spec["mag_band"],
            "ie_mag": round(spec["ie_mag"], 2) if spec["ie_mag"] is not None else None,
            "g_minus_r": round(spec["g_minus_r"], 3) if spec["g_minus_r"] is not None else None,
            "ye_minus_he": round(spec["ye_minus_he"], 3)
            if spec["ye_minus_he"] is not None
            else None,
            "z_type": spec["z_type"],
            "z_map": round(spec["z_map"], 4) if spec["z_map"] is not None else None,
            "z_best": round(spec["z_best"], 5) if spec["z_best"] is not None else None,
            "z_16": round(spec["z_16"], 4) if spec["z_16"] is not None else None,
            "z_84": round(spec["z_84"], 4) if spec["z_84"] is not None else None,
            "p_primary": round(spec["p_primary"], 4) if spec["p_primary"] is not None else None,
            "p_primary_label": spec["p_primary_label"],
            "p_lowz": round(spec["p_lowz"], 4) if spec["p_lowz"] is not None else None,
            "p_lowz_label": spec["p_lowz_label"],
            "dchi2_star": round(spec["dchi2_star"], 1) if spec["dchi2_star"] is not None else None,
            "mv_abs": round(spec["mv_abs"], 2) if spec["mv_abs"] is not None else None,
            "re_arcsec": round(spec["re_arcsec"], 3) if spec["re_arcsec"] is not None else None,
            "re_pc": round(spec["re_pc"], 1) if spec["re_pc"] is not None else None,
            "n_sersic": round(spec["n_sersic"], 2) if spec["n_sersic"] is not None else None,
            "q_axis": round(spec["q_axis"], 2) if spec["q_axis"] is not None else None,
            "disp_7yr_mas": round(spec["disp_7yr_mas"], 1)
            if spec["disp_7yr_mas"] is not None
            else None,
            "log_mstar": round(spec["log_mstar"], 2) if spec["log_mstar"] is not None else None,
            "sigma_star": round(spec["sigma_star"], 1) if spec["sigma_star"] is not None else None,
            "spec_indices": spec["spec_indices"],
            "r_host_nearest_kpc": nearest_h["r_proj_kpc"] if nearest_h else None,
            "r_host_nearest_rvir": nearest_h["r_over_rvir"] if nearest_h else None,
            "nearest_host_name": nearest_h["host_name"] if nearest_h else None,
            "images": {
                "euclid_rgb": euc_rgb,
                "euclid_vis": euc_vis,
                "opt_close": opt_close,
                "opt_wide": opt_wide,
                "opt_layer": opt_layer,
            },
            "sed": {
                "broadband": bb_sed,
                "spherex": spx_sed,
            },
            "pz": pz_map.get(sid),
            "desi_spec": desi_spec,
            "nearby_hosts": hosts_info,
            "links": {
                "legacy_closeup": (
                    f"https://www.legacysurvey.org/viewer?ra={ra:.6f}&dec={dec:.6f}"
                    f"&layer={opt_layer}&zoom=15"
                ),
                "legacy_wide": (
                    f"https://www.legacysurvey.org/viewer?ra={ra:.6f}&dec={dec:.6f}"
                    f"&layer={opt_layer}&zoom=11"
                ),
                "simbad": (
                    f"https://simbad.u-strasbg.fr/simbad/sim-coo?"
                    f"Coord={ra:.6f}%20{dec:+.6f}&Radius=2&Radius.unit=arcmin"
                ),
                "esasky": (
                    f"https://sky.esa.int/esasky/?target={ra:.6f}%20{dec:.6f}"
                    "&hips=Euclid+Q1+VIS&fov=0.02&cooframe=J2000"
                ),
            },
        }

    # Fetch cutouts and assemble all 17 candidates in parallel (max_workers=4)
    ordered_records: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_process_one, sp) for sp in cand_specs]
        for fut in futs:
            ordered_records.append(fut.result())

    payload = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "n_candidates": len(ordered_records),
        "counts": {
            "UCD": sum(1 for r in ordered_records if r["category"] == "UCD"),
            "cE_Euclid": sum(1 for r in ordered_records if r["category"] == "cE_Euclid"),
            "cE_Spec": sum(1 for r in ordered_records if r["category"] == "cE_Spec"),
        },
        "candidates": ordered_records,
    }
    OUT_JSON.write_text(json.dumps(payload, separators=(",", ":")), encoding="utf-8")
    mb = OUT_JSON.stat().st_size / (1024 * 1024)
    logger.info(
        "Wrote %d-candidate interactive atlas payload (%.2f MB) to %s in %.1fs.",
        len(ordered_records),
        mb,
        OUT_JSON,
        time.time() - t0,
    )


if __name__ == "__main__":
    main()
