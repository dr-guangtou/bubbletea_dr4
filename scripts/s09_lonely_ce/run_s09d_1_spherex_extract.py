"""Phase 9D-1 (Track 2 Flagship): NIR-Complete Deblended SPHEREx 102-Ch Extraction for Lonely cEs.

Runs ``spherex_psb`` joint weighted linear least-squares ePSF forced photometry across
64 evenly wavelength-spaced SPHEREx DR1 WIDE D1-D4 exposures (16 per detector, 0.75-3.82 um)
for every visually audited, 3-D-isolated Track 2 compact elliptical finalist.

Uses the NIR-complete Euclid DR1 MER deblending list (``flux_h_templfit > 5 uJy OR
flux_detection_total > 5 uJy`` within 60") so optically faint, red neighbors never contaminate
D3-D4 (1.6-3.8 um) continuum and the 1.6 um H-minus stellar bump.

Usage:
  ``/Users/shuang/Dropbox/work/project/otters/spherex_psb/.venv/bin/python \
    scripts/s09_lonely_ce/run_s09d_1_spherex_extract.py [--ids id1,id2,...]``
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(REPO_ROOT / "scripts" / "s05_verification"))
sys.path.insert(0, str(REPO_ROOT / "scripts" / "s07_allsky_census"))

from run_s05d_spherex_photometry import (  # noqa: E402
    BUNDLES_ROOT,
    RESULTS_DIR,
    build_sources,
    summarize_broad_bins,
)
from run_s07f_3a_top3_fulldepth_spherex import (  # noqa: E402
    query_nir_complete_neighbors,
    retrieve_all_wide_bundles,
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

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s09d_1_spherex")

S09_DIR = Path.home() / "data" / "gaia" / "storage" / "s09_lonely_ce"
IN_VIS_PQ = S09_DIR / "s09c_3_isolated_vis_2d_v1.parquet"
N_PER_DETECTOR = 16  # 16 x 4 detectors (D1-D4) = 64 exposures (~10 MB / target, ~1.2 min)


def subsample_d1_d4_frames(frames: Any, n_per_det: int = N_PER_DETECTOR) -> Any:
    """Pick up to n_per_det evenly spaced exposures per detector in D1-D4 (0.75-3.82 um)."""
    keep_idx: list[int] = []
    dets = np.asarray(frames["detector"]).astype(int)
    for det in (1, 2, 3, 4):
        idx = np.where(dets == det)[0]
        if len(idx) == 0:
            continue
        if len(idx) <= n_per_det:
            keep_idx.extend(idx.tolist())
        else:
            pick = np.linspace(0, len(idx) - 1, n_per_det).round().astype(int)
            keep_idx.extend(idx[np.unique(pick)].tolist())
    return frames[sorted(set(keep_idx))]


def extract_one_target(row: Any) -> dict[str, Any]:
    """Retrieve 64 D1-D4 WIDE bundles and run NIR-complete deblended ePSF extraction."""
    sid = str(row.source_id)
    ra, dec = float(row.ra), float(row.dec)
    ie_mag = float(row.ie_mag)

    out_exp_pq = RESULTS_DIR / f"per_exposure_{sid}.parquet"
    out_sed_pq = RESULTS_DIR / f"sed102_{sid}.parquet"
    out_bin_pq = RESULTS_DIR / f"sed10bin_{sid}.parquet"
    out_meta_json = RESULTS_DIR / f"meta_{sid}.json"
    if out_meta_json.exists() and out_sed_pq.exists():
        meta = json.loads(out_meta_json.read_text(encoding="utf-8"))
        if meta.get("mode") in {
            "s09d_nir_deblended_64exp",
            "s08a_nir_deblended_96exp",
            "full_depth_all_wide_D1_D6",
        }:
            logger.info(
                "[%s] Already extracted (%s, n_used=%d); skipping.",
                sid,
                meta["mode"],
                meta["n_used"],
            )
            return meta

    t0 = time.time()
    nir_nbr_p = RESULTS_DIR / f"clean_neighbors_{sid}_nir_complete.parquet"
    if nir_nbr_p.exists():
        nbrs = pd.read_parquet(nir_nbr_p)
    else:
        nbrs = query_nir_complete_neighbors(ra, dec, radius_arcsec=60.0)
        nbrs.to_parquet(nir_nbr_p, index=False)
    sources = build_sources(ra, dec, ie_mag, nbrs)

    frames_all = find_exposures(ra, dec, 0.045, collections=WIDE_COLLECTIONS)
    frames_sub = subsample_d1_d4_frames(frames_all, n_per_det=N_PER_DETECTOR)
    cutout_dir = retrieve_all_wide_bundles(sid, ra, dec, frames_sub, max_workers=4, batch_size=64)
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
        ebv = float(galactic_ebv(ra, dec)["ebv_sandf"])
    except Exception:  # noqa: BLE001
        ebv = 0.02

    sed102 = bin_to_channels(per_exp, flux_column="flux_model_ujy", release="dr1")
    corr102 = extinction_correction(sed102["wavelength_um"].to_numpy(dtype=float), ebv)
    sed102["flux_corr_ujy"] = sed102["flux_ujy"] * corr102
    sed102["flux_err_formal_corr_ujy"] = sed102["flux_err_formal_ujy"] * corr102

    broad_df = pd.DataFrame(summarize_broad_bins(per_exp, ebv))
    broad_df["source_id"] = sid
    broad_df["group"] = "S09D_Track2_Lonely_cE"

    per_exp.to_parquet(out_exp_pq, index=False)
    sed102.to_parquet(out_sed_pq, index=False)
    broad_df.to_parquet(out_bin_pq, index=False)

    n_used = int(((per_exp["reject_reason"] == "") & (per_exp["screen_reason"] == "")).sum())
    b4 = broad_df[broad_df["bin_name"] == "B4_1.38_1.64"]
    b6 = broad_df[broad_df["bin_name"] == "B6_1.95_2.22"]
    meta = {
        "source_id": sid,
        "object_id": int(row.object_id),
        "group": "S09D_Track2_Lonely_cE",
        "mode": "s09d_nir_deblended_64exp",
        "n_discovered": int(len(frames_all)),
        "n_requested": int(len(frames_sub)),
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
        "[%s] DONE in %.1fs: %d/%d used (%d NIR nbrs) | "
        "F(1.5)=%.1f (S/N=%.1f) | F(2.1)=%.1f (S/N=%.1f)",
        sid,
        meta["elapsed_sec"],
        n_used,
        len(bundles),
        len(nbrs),
        meta["f_1p5um_ujy"],
        meta["snr_1p5um"],
        meta["f_2p1um_ujy"],
        meta["snr_2p1um"],
    )
    return meta


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--ids",
        type=str,
        default="",
        help="Comma-separated list of visually approved source_ids (or object_ids) to extract.",
    )
    args = parser.parse_args()

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    BUNDLES_ROOT.mkdir(parents=True, exist_ok=True)

    df = pd.read_parquet(IN_VIS_PQ)
    df["source_id"] = df["source_id"].astype(str)
    if args.ids.strip():
        keep = {x.strip() for x in args.ids.split(",") if x.strip()}
        sel = df[df["source_id"].isin(keep) | df["object_id"].astype(str).isin(keep)].copy()
    else:
        # Default smooth, round, VIS-resolved early-type selection
        sel = df[
            (df["vis_re_sersic_arcsec"].fillna(0.0) >= 0.08)
            & (df["vis_q_sersic"].fillna(0.0) >= 0.55)
            & (df["vis_resid_frac_core"].fillna(1.0) <= 0.35)
        ].copy()
    sel = sel.reset_index(drop=True)
    logger.info(
        "Extracting 64-exp NIR-deblended SPHEREx for %d Track 2 lonely cE finalists...", len(sel)
    )

    t_all = time.time()
    metas = []
    for idx, row in enumerate(sel.itertuples(), start=1):
        logger.info(
            "=== [%d/%d] SPHEREx for %s (I_E=%.2f) ===", idx, len(sel), row.source_id, row.ie_mag
        )
        metas.append(extract_one_target(row))

    summary = pd.DataFrame(metas)
    summary.to_parquet(S09_DIR / "s09d_1_spherex_meta_v1.parquet", index=False)
    logger.info(
        "ALL %d SPHEREx extractions done in %.1f min.", len(metas), (time.time() - t_all) / 60.0
    )
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
