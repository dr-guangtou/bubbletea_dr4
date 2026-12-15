"""Stage 5D: SPHEREx Point-Source Forced Spectrophotometry for Verified Gold Lonely-UCD Candidates.

Runs using the vetted ``spherex_psb`` environment and its local R7 SPHEREx calibration cache
(``/Users/shuang/data/spherex/calibration/spherex_retrieval_cache``):

1. Loads the 12 visually verified Euclid Gold + 1 Silver candidates plus 2 spectroscopic
   calibration controls (1 confirmed Fornax UCD + 1 SDSS z=0.1038 compact elliptical).
2. Fetches Euclid DR1 MER-wide neighbor catalogs within 90" (I_E <= 21.5) via ESA Euclid TAP
   so nearby stars and galaxies are jointly modeled in both Northern and Southern hemispheres.
3. Retrieves R7 SPHEREx DR1+QR3 (plus DR1/QR3 Deep for NEP Deep target 1437517823030654336)
   cutout bundles at polite concurrency (max_workers=2) via ``spherex-retrieval``.
4. Runs ``spherex_psb`` joint weighted linear least-squares ePSF forced photometry with
   ``cwave2`` background, official Solid Angle Pixel Map (SAPM), and R7 flag screening.
5. Assembles extinction-corrected 102-channel and 10-bin spectrophotometric SEDs (0.75-5.0 um)
   for every target and saves checkpointed Parquet/CSV outputs under ``storage/s05_spherex/``.
"""

from __future__ import annotations

import io
import json
import logging
import math
import os
import time
import warnings
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io.fits.verify import VerifyWarning
from astropy.table import Table
from astropy.wcs import FITSFixedWarning
from spherex_psb import CALIBRATION_ROOT, DEEP_COLLECTIONS, WIDE_COLLECTIONS
from spherex_psb.archive.discovery import find_exposures
from spherex_psb.extraction.fit import FitSettings, Source, measure_exposure
from spherex_psb.extraction.render import POINT_SOURCE, SersicShape
from spherex_psb.products.bundle import list_bundles, read_bundle
from spherex_psb.spectra.assemble import (
    bin_to_channels,
    extinction_correction,
    galactic_ebv,
    screen_exposures,
)
from spherex_retrieval.core import retrieve

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)
warnings.filterwarnings("ignore", category=FITSFixedWarning)
warnings.filterwarnings("ignore", category=VerifyWarning)

STORAGE_DIR = Path(
    os.environ.get("BUBBLETEA_DR4_DATA", str(Path.home() / "data" / "gaia" / "storage"))
).expanduser()
SPHEREX_DIR = STORAGE_DIR / "s05_spherex"
BUNDLES_ROOT = SPHEREX_DIR / "bundles"
RESULTS_DIR = SPHEREX_DIR / "results"
RETRIEVAL_CACHE = CALIBRATION_ROOT / "spherex_retrieval_cache"
EUCLID_TAP_URL = "https://eas.esac.esa.int/tap-server/tap/sync"

# High-priority targets + controls get deeper per-detector sampling (58 exp); remaining 9 get 34 exp
DEEP_PRIORITY_IDS = {
    "4812772302714535040",  # #1 sharpest South Gold (Re=0.127", STAR_K_EARLY)
    "1437517823030654336",  # North Gold inside SPHEREx NEP Deep Field (3,653 exp!)
    "1708309536744574592",  # #1 sharpest North Gold (Re=0.114")
    "4741697564696041984",  # Round warm South Gold (e=0.067)
    "1682168780937040128",  # Control: SDSS z=0.1038 compact elliptical in Euclid-North
}

NEP_DEEP_IDS = {"1437517823030654336"}

# 10 broad spectrophotometric bins spanning 0.75-5.0 um (pairs with Euclid Y/J/H + WISE W1/W2)
BROAD_BINS: list[tuple[str, float, float]] = [
    ("B1_0.75_0.93", 0.75, 0.93),
    ("B2_0.93_1.11", 0.93, 1.11),
    ("B3_1.11_1.38", 1.11, 1.38),
    ("B4_1.38_1.64", 1.38, 1.64),
    ("B5_1.64_1.95", 1.64, 1.95),
    ("B6_1.95_2.22", 1.95, 2.22),
    ("B7_2.22_2.42", 2.22, 2.42),
    ("B8_2.42_3.10", 2.42, 3.10),
    ("B9_3.10_3.82", 3.10, 3.82),
    ("B10_3.82_5.00", 3.82, 5.00),
]


def query_euclid_neighbors(
    sid: str,
    ra: float,
    dec: float,
    radius_arcsec: float = 95.0,
    ie_max: float = 21.5,
) -> pd.DataFrame:
    """Fetch Euclid DR1 MER-wide neighbors within radius_arcsec (cached per target)."""
    cache_p = RESULTS_DIR / f"euclid_neighbors_{sid}.parquet"
    if cache_p.exists():
        return pd.read_parquet(cache_p)

    d_dec = radius_arcsec / 3600.0
    d_ra = d_dec / max(0.15, abs(math.cos(math.radians(dec))))
    adql = (
        "SELECT object_id, right_ascension AS ra, declination AS dec, "
        "flux_detection_total, point_like_prob, semimajor_axis, ellipticity "
        "FROM dr1.mer_catalogue_wide_survey "
        f"WHERE right_ascension BETWEEN {ra - d_ra:.6f} AND {ra + d_ra:.6f} "
        f"AND declination BETWEEN {dec - d_dec:.6f} AND {dec + d_dec:.6f} "
        "AND vis_det = 1 AND flux_detection_total > 0"
    )
    df = pd.DataFrame()
    for attempt in range(4):
        try:
            resp = requests.post(
                EUCLID_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=60,
            )
            if resp.status_code == 200 and len(resp.text.strip().splitlines()) > 1:
                df = pd.read_csv(io.StringIO(resp.text))
                break
        except Exception:  # noqa: BLE001
            pass
        time.sleep(2.0 * (attempt + 1))

    if not df.empty:
        c0 = SkyCoord(ra * u.deg, dec * u.deg)
        c1 = SkyCoord(
            df["ra"].to_numpy(dtype=float) * u.deg,
            df["dec"].to_numpy(dtype=float) * u.deg,
        )
        df["sep_arcsec"] = c0.separation(c1).arcsec
        flux = pd.to_numeric(df["flux_detection_total"], errors="coerce")
        df["ie_mag"] = np.where(flux > 0, 23.9 - 2.5 * np.log10(np.maximum(flux, 1e-9)), np.nan)
        # Keep neighbors outside 1.2" of target, within radius_arcsec, brighter than ie_max
        mask_nbr = (
            (df["sep_arcsec"] > 1.2)
            & (df["sep_arcsec"] <= radius_arcsec)
            & (df["ie_mag"] <= ie_max)
        )
        df = df[mask_nbr].sort_values("ie_mag").head(45).reset_index(drop=True)
    cache_p.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(cache_p, index=False)
    return df


def build_sources(ra: float, dec: float, ie_mag: float, nbrs: pd.DataFrame) -> list[Source]:
    """Build target (POINT_SOURCE) + Euclid DR1 neighbor Source list for spherex_psb."""
    sources = [Source("target", float(ra), float(dec), POINT_SOURCE, float(ie_mag), True)]
    for i, r in nbrs.iterrows():
        plp = float(r.get("point_like_prob", 0.5) or 0.5)
        sma_arcsec = float(r.get("semimajor_axis", 0.0) or 0.0) * 0.1
        ell = float(r.get("ellipticity", 0.0) or 0.0)
        pa = float(r.get("position_angle", 0.0) or 0.0)
        if plp >= 0.5 or sma_arcsec < 0.8:
            shape = POINT_SOURCE
        else:
            q = float(np.clip(1.0 - ell, 0.2, 1.0))
            shape = SersicShape(1.0, min(sma_arcsec, 12.0), q, pa)
        sources.append(
            Source(f"n{i:03d}", float(r["ra"]), float(r["dec"]), shape, float(r["ie_mag"]))
        )
    return sources


def select_detector_subset(frames: Table, counts_by_det: dict[int, int]) -> Table:
    """Pick uniform-in-time exposures per detector (covers all 17 LVF channels evenly)."""
    keep: list[int] = []
    det_arr = np.asarray(frames["detector"])
    mjd_arr = np.asarray(frames["time_bounds_lower"])
    for det in range(1, 7):
        n_want = int(counts_by_det.get(det, 0))
        rows = np.where(det_arr == det)[0]
        if len(rows) == 0 or n_want <= 0:
            continue
        rows = rows[np.argsort(mjd_arr[rows])]
        picks = np.unique(np.linspace(0, len(rows) - 1, min(n_want, len(rows))).astype(int))
        keep.extend(rows[picks].tolist())
    subset = frames[sorted(keep)]
    subset.meta = dict(frames.meta)
    return subset


def retrieve_target_bundles(
    sid: str,
    ra: float,
    dec: float,
    frames: Table,
    size_deg: float = 0.045,
) -> Path:
    """Download missing SPHEREx cutout bundles into BUNDLES_ROOT/<sid> (polite max_workers=2)."""
    out_dir = BUNDLES_ROOT / sid
    out_dir.mkdir(parents=True, exist_ok=True)

    def _stable_name(obs_id: str, det: int) -> str:
        return f"cutout_{obs_id}_D{int(det)}.fits"

    def _normalize_names() -> None:
        for p in out_dir.glob("cutout_*.fits"):
            parts = p.stem.split("_")
            if len(parts) >= 6 and parts[1].isdigit() and len(parts[1]) == 4:
                tgt = out_dir / ("cutout_" + "_".join(parts[2:]) + ".fits")
                if not tgt.exists():
                    p.rename(tgt)
                else:
                    p.unlink()

    _normalize_names()
    existing = {p.name for p in out_dir.glob("cutout_*.fits")}
    wanted = [_stable_name(o, d) for o, d in zip(frames["obs_id"], frames["detector"], strict=True)]
    todo = frames[[w not in existing for w in wanted]]
    if len(todo) == 0:
        return out_dir

    coord = SkyCoord(ra * u.deg, dec * u.deg)
    colls = tuple(sorted(set(np.asarray(todo["collection"]).astype(str))))
    remaining = todo
    for attempt in range(3):
        try:
            retrieve(
                coord,
                size_deg * u.deg,
                query_backend=lambda c, s, bandpass=None, table=remaining: table,
                cutout_backend="irsa",
                collections=colls,
                include_sapm=True,
                output_dir=out_dir,
                cache_dir=RETRIEVAL_CACHE,
                max_workers=2,
            )
        except Exception as exc:  # noqa: BLE001
            logger.warning(
                "SPHEREx retrieve attempt %d for %s warning: %s",
                attempt + 1,
                sid,
                str(exc)[:100],
            )
        _normalize_names()
        present = {p.name for p in out_dir.glob("cutout_*.fits")}
        still = [
            _stable_name(o, d) not in present
            for o, d in zip(remaining["obs_id"], remaining["detector"], strict=True)
        ]
        remaining = remaining[still]
        if len(remaining) == 0:
            break
        time.sleep(15 * (attempt + 1))
    return out_dir


def summarize_broad_bins(per_exp: pd.DataFrame, ebv: float) -> list[dict[str, Any]]:
    """Compute inverse-variance-weighted extinction-corrected broad-bin SEDs (0.75-5.0 um)."""
    usable = per_exp[(per_exp["reject_reason"] == "") & (per_exp["screen_reason"] == "")].copy()
    if usable.empty:
        return []
    corr = extinction_correction(usable["cwave_um"].to_numpy(dtype=float), ebv)
    usable["flux_corr"] = usable["flux_model_ujy"].to_numpy(dtype=float) * corr
    usable["err_corr"] = usable["flux_model_err_ujy"].to_numpy(dtype=float) * corr

    out = []
    for name, lo, hi in BROAD_BINS:
        sub = usable[(usable["cwave_um"] >= lo) & (usable["cwave_um"] < hi)]
        if sub.empty:
            out.append(
                {
                    "bin_name": name,
                    "wl_lo_um": lo,
                    "wl_hi_um": hi,
                    "wl_eff_um": 0.5 * (lo + hi),
                    "n_exp": 0,
                    "flux_ujy": np.nan,
                    "err_formal_ujy": np.nan,
                    "err_scatter_ujy": np.nan,
                    "snr": np.nan,
                }
            )
            continue
        f = sub["flux_corr"].to_numpy(dtype=float)
        e = np.maximum(sub["err_corr"].to_numpy(dtype=float), 1e-6)
        w = 1.0 / (e**2)
        mean = float(np.sum(w * f) / np.sum(w))
        err_f = float(1.0 / math.sqrt(float(np.sum(w))))
        if len(f) > 2:
            # Robust MAD-based standard error guards against single faint-source outliers
            med = float(np.median(f))
            mad = float(1.4826 * np.median(np.abs(f - med)))
            err_s = mad / math.sqrt(len(f))
            use_err = max(err_f, err_s)
        else:
            err_s = np.nan
            use_err = err_f
        out.append(
            {
                "bin_name": name,
                "wl_lo_um": lo,
                "wl_hi_um": hi,
                "wl_eff_um": float(np.sum(w * sub["cwave_um"].to_numpy(dtype=float)) / np.sum(w)),
                "n_exp": int(len(f)),
                "flux_ujy": mean,
                "err_formal_ujy": err_f,
                "err_scatter_ujy": err_s,
                "snr": mean / use_err if use_err > 0 else np.nan,
            }
        )
    return out


def process_one_target(
    row: Any,
    is_deep_priority: bool,
    *,
    refit_from_cache: bool = False,
) -> dict[str, Any]:
    """Run full SPHEREx discovery, cutout retrieval, forced photometry, and SED assembly."""
    sid = str(row.source_id)
    ra, dec = float(row.ra), float(row.dec)
    ie_mag = float(row.euclid_ie_mag) if pd.notna(row.euclid_ie_mag) else float(row.g_mag_v35) - 0.8
    out_exp_pq = RESULTS_DIR / f"per_exposure_{sid}.parquet"
    out_sed_pq = RESULTS_DIR / f"sed102_{sid}.parquet"
    out_bin_pq = RESULTS_DIR / f"sed10bin_{sid}.parquet"
    out_meta_json = RESULTS_DIR / f"meta_{sid}.json"

    if (
        (not refit_from_cache)
        and out_exp_pq.exists()
        and out_bin_pq.exists()
        and out_meta_json.exists()
    ):
        logger.info("[%s] Cached SPHEREx photometry found; skipping.", sid)
        return json.loads(out_meta_json.read_text(encoding="utf-8"))

    t0 = time.time()
    clean_nbr_p = RESULTS_DIR / f"clean_neighbors_{sid}.parquet"
    nbrs = (
        pd.read_parquet(clean_nbr_p)
        if clean_nbr_p.exists()
        else query_euclid_neighbors(sid, ra, dec)
    )
    sources = build_sources(ra, dec, ie_mag, nbrs)

    if refit_from_cache:
        cutout_dir = BUNDLES_ROOT / sid
        n_disc, n_req = 0, 0
        if out_meta_json.exists():
            old_m = json.loads(out_meta_json.read_text(encoding="utf-8"))
            n_disc = int(old_m.get("n_discovered", 0))
            n_req = int(old_m.get("n_requested", 0))
    else:
        colls = WIDE_COLLECTIONS + DEEP_COLLECTIONS if sid in NEP_DEEP_IDS else WIDE_COLLECTIONS
        frames = find_exposures(ra, dec, 0.045, collections=colls)
        if is_deep_priority:
            per_det = {1: 12, 2: 12, 3: 12, 4: 12, 5: 5, 6: 5}
        else:
            per_det = {1: 7, 2: 7, 3: 7, 4: 7, 5: 3, 6: 3}
        sub_frames = select_detector_subset(frames, per_det)
        n_disc, n_req = len(frames), len(sub_frames)
        logger.info(
            "[%s] (%s, G=%.2f, I_E=%.2f): %d total exposures -> fetching %d bundles...",
            sid,
            row.group,
            float(row.g_mag_v35),
            ie_mag,
            n_disc,
            n_req,
        )
        cutout_dir = retrieve_target_bundles(sid, ra, dec, sub_frames, size_deg=0.045)
    bundles = list_bundles(cutout_dir)

    settings = FitSettings(background_model="cwave2")
    records: list[dict[str, Any]] = []
    for bp in bundles:
        try:
            b = read_bundle(bp)
            res = measure_exposure(b, sources, settings)
            rec = dict(res.record)
            rec["bundle"] = bp.name
            records.append(rec)
        except Exception as exc:  # noqa: BLE001
            records.append({"bundle": bp.name, "reject_reason": f"read_error:{str(exc)[:60]}"})

    per_exp = pd.DataFrame(records)
    if not per_exp.empty and "flux_model_ujy" in per_exp.columns:
        per_exp = screen_exposures(per_exp, flux_column="flux_model_ujy")
    else:
        per_exp["screen_reason"] = "empty"

    try:
        ebv_info = galactic_ebv(ra, dec)
        ebv = float(ebv_info["ebv_sandf"])
    except Exception:  # noqa: BLE001
        ebv = 0.02

    sed102 = bin_to_channels(per_exp, flux_column="flux_model_ujy", release="dr1")
    corr102 = extinction_correction(sed102["wavelength_um"].to_numpy(dtype=float), ebv)
    sed102["flux_corr_ujy"] = sed102["flux_ujy"] * corr102
    sed102["flux_err_formal_corr_ujy"] = sed102["flux_err_formal_ujy"] * corr102

    broad_df = pd.DataFrame(summarize_broad_bins(per_exp, ebv))
    broad_df["source_id"] = sid
    broad_df["group"] = str(row.group)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    per_exp.to_parquet(out_exp_pq, index=False)
    sed102.to_parquet(out_sed_pq, index=False)
    broad_df.to_parquet(out_bin_pq, index=False)

    n_used = int(((per_exp["reject_reason"] == "") & (per_exp["screen_reason"] == "")).sum())
    # Pull H-band (1.38-1.64 um) and K-band (1.95-2.22 um) S/N & flux
    b4 = broad_df[broad_df["bin_name"] == "B4_1.38_1.64"]
    b6 = broad_df[broad_df["bin_name"] == "B6_1.95_2.22"]
    meta = {
        "source_id": sid,
        "group": str(row.group),
        "n_discovered": int(n_disc),
        "n_requested": int(n_req),
        "n_bundles": int(len(bundles)),
        "n_used": n_used,
        "n_neighbors": int(len(nbrs)),
        "ebv_sandf": ebv,
        "f_1p5um_ujy": float(b4["flux_ujy"].iloc[0]) if not b4.empty else np.nan,
        "snr_1p5um": float(b4["snr"].iloc[0]) if not b4.empty else np.nan,
        "f_2p1um_ujy": float(b6["flux_ujy"].iloc[0]) if not b6.empty else np.nan,
        "snr_2p1um": float(b6["snr"].iloc[0]) if not b6.empty else np.nan,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    out_meta_json.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    logger.info(
        "[%s] Done in %.1fs: %d/%d used | F(1.5um)=%.1f uJy (S/N=%.1f) | "
        "F(2.1um)=%.1f uJy (S/N=%.1f)",
        sid,
        meta["elapsed_sec"],
        n_used,
        len(bundles),
        meta["f_1p5um_ujy"],
        meta["snr_1p5um"],
        meta["f_2p1um_ujy"],
        meta["snr_2p1um"],
    )
    return meta


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description="Stage 5D SPHEREx forced photometry")
    parser.add_argument(
        "--refit",
        action="store_true",
        help="Re-fit all cached local SPHEREx bundles using clean Euclid+Gaia neighbor catalogs",
    )
    args = parser.parse_args()

    master = pd.read_parquet(SPHEREX_DIR / "s05d_targets_and_controls_v1.parquet")
    master["source_id"] = master["source_id"].astype(str)
    ucd_ctrl = master[master["group"] == "Control_FornaxUCD"].head(1)
    gal_ctrl = master[master["source_id"] == "1682168780937040128"]
    targets = pd.concat(
        [
            master[master["group"].isin(["Gold_South", "Gold_North", "Silver_South"])],
            ucd_ctrl,
            gal_ctrl,
        ],
        ignore_index=True,
    )
    deep_ids = set(DEEP_PRIORITY_IDS) | set(ucd_ctrl["source_id"].tolist())

    metas: list[dict[str, Any]] = []
    for r in targets.itertuples(index=False):
        try:
            metas.append(
                process_one_target(
                    r,
                    is_deep_priority=(str(r.source_id) in deep_ids),
                    refit_from_cache=args.refit,
                )
            )
        except Exception as exc:  # noqa: BLE001
            logger.error("[%s] FAILED: %s", r.source_id, exc)

    summary_df = pd.DataFrame(metas)
    summary_df.to_parquet(SPHEREX_DIR / "s05d_spherex_run_summary_v1.parquet", index=False)
    logger.info("SPHEREx Point-Source Summary:\n%s", summary_df.to_string(index=False))


if __name__ == "__main__":
    main()
