"""Phase 7F-3A: Full-Depth (All D1-D6 WIDE) SPHEREx Extraction for Top 3 Faint UCD Finalists.

Retrieves and forward-models ALL available SPHEREx DR1 WIDE exposures (D1-D6,
0.75-5.0 um: 481 + 384 + 417 = 1,282 total bundles, ~204 MB total disk) for the
three premier faint (G = 21.2-21.5) Euclid-VIS-resolved lonely local-UCD finalists:
  1. ``4732041378702823680`` (481 exposures)
  2. ``4833772420751989760`` (384 exposures)
  3. ``5066960493199232640`` (417 exposures)

Backs up the earlier 34-exposure results to ``per_exposure_{sid}_34exp_backup.parquet``
for direct before/after S/N and photo-z comparison, reuses all cached cutout bundles,
fetches missing exposures in crash-resilient 80-bundle batches (max_workers=4), and
runs ``spherex_psb`` joint weighted linear least-squares ePSF forced photometry.

Command:
  ``/Users/shuang/Dropbox/work/project/otters/spherex_psb/.venv/bin/python \
    scripts/s07_allsky_census/run_s07f_3a_top3_fulldepth_spherex.py``
"""

from __future__ import annotations

import io
import json
import logging
import shutil
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(REPO_ROOT / "scripts" / "s05_verification"))

from run_s05d_spherex_photometry import (  # noqa: E402
    BUNDLES_ROOT,
    RESULTS_DIR,
    RETRIEVAL_CACHE,
    build_sources,
    summarize_broad_bins,
)
from spherex_psb import WIDE_COLLECTIONS  # noqa: E402
from spherex_psb.archive.discovery import find_exposures  # noqa: E402
from spherex_psb.extraction.fit import FitSettings, measure_exposure  # noqa: E402
from spherex_psb.products.bundle import list_bundles, read_bundle  # noqa: E402
from spherex_psb.spectra.assemble import (  # noqa: E402
    bin_to_channels,
    extinction_correction,
    galactic_ebv,
    screen_exposures,
)
from spherex_retrieval.core import retrieve  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07f_3a_fulldepth")

S07_DIR = Path.home() / "data" / "gaia" / "storage" / "s07_allsky"
IN_PQ = S07_DIR / "s07f_2c_finalists_16_unified_v1.parquet"

TOP3_IDS: list[str] = [
    "4732041378702823680",
    "4833772420751989760",
    "5066960493199232640",
]


def _stable_name(obs_id: str, detector: int) -> str:
    return f"cutout_{obs_id}_D{int(detector)}.fits"


def _normalize_bundle_names(out_dir: Path) -> None:
    """Strip numeric batch index prefix from cutout filenames to stable obs_id_D{det} names."""
    for p in list(out_dir.glob("cutout_*.fits")):
        parts = p.stem.split("_")
        if len(parts) >= 6 and parts[1].isdigit() and len(parts[1]) == 4:
            tgt = out_dir / ("cutout_" + "_".join(parts[2:]) + ".fits")
            if not tgt.exists():
                p.rename(tgt)
            else:
                p.unlink()


def retrieve_all_wide_bundles(
    sid: str, ra: float, dec: float, frames: Any, *, max_workers: int = 4, batch_size: int = 80
) -> Path:
    """Download all missing WIDE cutout bundles in crash-resilient batches."""
    out_dir = BUNDLES_ROOT / sid
    out_dir.mkdir(parents=True, exist_ok=True)
    _normalize_bundle_names(out_dir)

    present = {p.name for p in out_dir.glob("cutout_*.fits")}
    need_mask = [
        _stable_name(o, d) not in present
        for o, d in zip(frames["obs_id"], frames["detector"], strict=True)
    ]
    remaining = frames[need_mask]
    logger.info(
        "[%s] %d / %d WIDE bundles already cached; fetching %d remaining (max_workers=%d)...",
        sid,
        len(frames) - len(remaining),
        len(frames),
        len(remaining),
        max_workers,
    )
    if len(remaining) == 0:
        return out_dir

    coord = SkyCoord(ra * u.deg, dec * u.deg)
    for b_start in range(0, len(remaining), batch_size):
        chunk = remaining[b_start : b_start + batch_size]
        colls = tuple(sorted(set(np.asarray(chunk["collection"]).astype(str))))
        t_b = time.time()
        workers_use = max_workers
        for attempt in range(4):
            try:
                retrieve(
                    coord,
                    0.045 * u.deg,
                    query_backend=lambda c, s, bandpass=None, table=chunk: table,
                    cutout_backend="irsa",
                    collections=colls,
                    include_sapm=True,
                    output_dir=out_dir,
                    cache_dir=RETRIEVAL_CACHE,
                    max_workers=workers_use,
                )
            except Exception as exc:  # noqa: BLE001
                logger.warning(
                    "[%s] batch %d attempt %d warning (%s); backing off...",
                    sid,
                    b_start // batch_size + 1,
                    attempt + 1,
                    str(exc)[:100],
                )
                workers_use = 2
            _normalize_bundle_names(out_dir)
            present = {p.name for p in out_dir.glob("cutout_*.fits")}
            still = [
                _stable_name(o, d) not in present
                for o, d in zip(chunk["obs_id"], chunk["detector"], strict=True)
            ]
            chunk = chunk[still]
            if len(chunk) == 0:
                break
            time.sleep(10 * (attempt + 1))

        n_now = len(list(out_dir.glob("cutout_*.fits")))
        logger.info(
            "[%s] Batch %d/%d finished in %.1fs -> %d / %d bundles on disk",
            sid,
            b_start // batch_size + 1,
            (len(remaining) - 1) // batch_size + 1,
            time.time() - t_b,
            n_now,
            len(frames),
        )
    return out_dir


EUCLID_TAP_SYNC = "https://eas.esac.esa.int/tap-server/tap/sync"


def query_nir_complete_neighbors(
    ra: float, dec: float, radius_arcsec: float = 60.0
) -> pd.DataFrame:
    """Query Euclid DR1 MER for NIR-complete deblending neighbors (H > 5 uJy OR VIS > 5 uJy).

    Selecting deblending neighbors in NIR avoids missing optically faint, ultra-red galaxies
    within 1-3 SPHEREx pixels (6.2"/px) that otherwise leak +15-20 uJy of 2-4 um flux.
    """
    eps = radius_arcsec / 3600.0
    cosd = max(np.cos(np.deg2rad(dec)), 0.1)
    adql = f"""
    SELECT object_id, right_ascension AS ra, declination AS dec,
           flux_detection_total, flux_h_templfit,
           ellipticity, position_angle, semimajor_axis, point_like_prob
    FROM dr1.mer_catalogue_wide_survey
    WHERE right_ascension BETWEEN {ra - eps / cosd:.6f} AND {ra + eps / cosd:.6f}
      AND declination BETWEEN {dec - eps:.6f} AND {dec + eps:.6f}
      AND (flux_h_templfit > 5.0 OR flux_detection_total > 5.0)
    """
    resp = requests.post(
        EUCLID_TAP_SYNC,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=60,
    )
    resp.raise_for_status()
    df = pd.read_csv(io.StringIO(resp.text))
    c0 = SkyCoord(ra * u.deg, dec * u.deg)
    c1 = SkyCoord(df["ra"].to_numpy() * u.deg, df["dec"].to_numpy() * u.deg)
    df["sep_arcsec"] = c0.separation(c1).arcsec
    df = df[(df["sep_arcsec"] >= 1.5) & (df["sep_arcsec"] <= radius_arcsec)].copy()
    df["max_flux"] = np.nanmax(
        np.vstack([df["flux_h_templfit"].fillna(0.0), df["flux_detection_total"].fillna(0.0)]),
        axis=0,
    )
    near = df[df["sep_arcsec"] <= 25.0]
    far = df[df["sep_arcsec"] > 25.0].sort_values("max_flux", ascending=False).head(35)
    out = pd.concat([near, far], ignore_index=True)
    out["ie_mag"] = 23.9 - 2.5 * np.log10(np.maximum(out["flux_detection_total"].fillna(1.0), 0.1))
    return out


def run_one_fulldepth(row: Any) -> dict[str, Any]:
    """Fetch all D1-D6 WIDE bundles and run full NIR-deblended joint ePSF forced photometry."""
    sid = str(row.source_id)
    ra, dec = float(row.ra), float(row.dec)
    ie_mag = float(row.euclid_ie_mag)

    # Backup original 34-exposure results for clean before/after comparison
    out_exp_pq = RESULTS_DIR / f"per_exposure_{sid}.parquet"
    backup_34 = RESULTS_DIR / f"per_exposure_{sid}_34exp_backup.parquet"
    if out_exp_pq.exists() and not backup_34.exists():
        old_df = pd.read_parquet(out_exp_pq)
        if len(old_df) <= 60:
            shutil.copy2(out_exp_pq, backup_34)
            logger.info("[%s] Backed up %d-exp table to %s", sid, len(old_df), backup_34.name)

    t0 = time.time()
    nir_nbr_p = RESULTS_DIR / f"clean_neighbors_{sid}_nir_complete.parquet"
    if nir_nbr_p.exists():
        nbrs = pd.read_parquet(nir_nbr_p)
    else:
        nbrs = query_nir_complete_neighbors(ra, dec, radius_arcsec=60.0)
        nbrs.to_parquet(nir_nbr_p, index=False)
    sources = build_sources(ra, dec, ie_mag, nbrs)

    frames = find_exposures(ra, dec, 0.045, collections=WIDE_COLLECTIONS)
    n_disc = len(frames)
    cutout_dir = retrieve_all_wide_bundles(sid, ra, dec, frames, max_workers=4, batch_size=80)
    bundles = list_bundles(cutout_dir)

    logger.info("[%s] Fitting joint ePSF model across %d bundles...", sid, len(bundles))
    t_fit = time.time()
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
    logger.info(
        "[%s] Joint ePSF fit of %d bundles took %.1fs", sid, len(bundles), time.time() - t_fit
    )

    per_exp = pd.DataFrame(records)
    if not per_exp.empty and "flux_model_ujy" in per_exp.columns:
        per_exp = screen_exposures(per_exp, flux_column="flux_model_ujy")
    else:
        per_exp["screen_reason"] = "empty"

    try:
        ebv = float(galactic_ebv(ra, dec)["ebv_sandf"])
    except Exception:  # noqa: BLE001
        ebv = 0.02

    sed102 = bin_to_channels(per_exp, flux_column="flux_model_ujy", release="dr1")
    corr102 = extinction_correction(sed102["wavelength_um"].to_numpy(dtype=float), ebv)
    sed102["flux_corr_ujy"] = sed102["flux_ujy"] * corr102
    sed102["flux_err_formal_corr_ujy"] = sed102["flux_err_formal_ujy"] * corr102

    broad_df = pd.DataFrame(summarize_broad_bins(per_exp, ebv))
    broad_df["source_id"] = sid
    broad_df["group"] = "S07F_Top3_FullDepth"

    out_sed_pq = RESULTS_DIR / f"sed102_{sid}.parquet"
    out_bin_pq = RESULTS_DIR / f"sed10bin_{sid}.parquet"
    out_meta_json = RESULTS_DIR / f"meta_{sid}.json"

    per_exp.to_parquet(out_exp_pq, index=False)
    sed102.to_parquet(out_sed_pq, index=False)
    broad_df.to_parquet(out_bin_pq, index=False)

    n_used = int(((per_exp["reject_reason"] == "") & (per_exp["screen_reason"] == "")).sum())
    b4 = broad_df[broad_df["bin_name"] == "B4_1.38_1.64"]
    b6 = broad_df[broad_df["bin_name"] == "B6_1.95_2.22"]
    meta = {
        "source_id": sid,
        "group": "S07F_Top3_FullDepth",
        "mode": "full_depth_all_wide_D1_D6",
        "n_discovered": int(n_disc),
        "n_requested": int(n_disc),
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
        "[%s] FULL-DEPTH DONE in %.1f min: %d/%d used | F(1.5um)=%.1f uJy (S/N=%.1f) | "
        "F(2.1um)=%.1f uJy (S/N=%.1f)",
        sid,
        meta["elapsed_sec"] / 60.0,
        n_used,
        len(bundles),
        meta["f_1p5um_ujy"],
        meta["snr_1p5um"],
        meta["f_2p1um_ujy"],
        meta["snr_2p1um"],
    )
    return meta


def main() -> None:
    df = pd.read_parquet(IN_PQ)
    df["source_id"] = df["source_id"].astype(str)
    sub = df[df["source_id"].isin(TOP3_IDS)].copy()
    order_map = {sid: i for i, sid in enumerate(TOP3_IDS)}
    sub["_ord"] = sub["source_id"].map(order_map)
    sub = sub.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)

    t_all = time.time()
    metas = []
    for idx, row in enumerate(sub.itertuples(), start=1):
        logger.info("=== [%d/3] Full-Depth SPHEREx Option B for %s ===", idx, row.source_id)
        metas.append(run_one_fulldepth(row))

    logger.info(
        "ALL 3 FULL-DEPTH SPHEREx EXTRACTIONS COMPLETE in %.1f min.",
        (time.time() - t_all) / 60.0,
    )
    print(pd.DataFrame(metas).to_string(index=False))


if __name__ == "__main__":
    main()
