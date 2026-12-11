"""Phase 7F-2B (Part 1): Extract 102-Ch SPHEREx DR1 Forced SEDs for Clean Round Finalists.

Runs under the vetted ``spherex_psb`` environment using Stage 5D/6A's exact
joint weighted linear least-squares ePSF deblended forced photometry
(``process_one_target``) for the 9 visually clean, round, non-binary Stage 7F-2A
finalists (#1, #2, #3, #4, #8, #9, #11, #13, #16).

Command:
  ``/Users/shuang/Dropbox/work/project/otters/spherex_psb/.venv/bin/python \
    scripts/s07_allsky_census/run_s07f_2b_spherex_extract.py``

Outputs (cached under ``~/data/gaia/storage/s05_spherex/results/``):
  - ``per_exposure_{source_id}.parquet``
  - ``meta_{source_id}.json``
"""

from __future__ import annotations

import logging
import sys
import time
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(REPO_ROOT / "scripts" / "s05_verification"))
sys.path.insert(0, str(REPO_ROOT / "scripts" / "s06_photoz_structure"))

from run_s05d_spherex_photometry import RESULTS_DIR, process_one_target  # noqa: E402
from run_s06a_control_photometry import query_clean_neighbors  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07f_2b_spherex")

S07_DIR = Path.home() / "data" / "gaia" / "storage" / "s07_allsky"
IN_PQ = S07_DIR / "s07f_2a_finalists_16_vis_astro_v1.parquet"

# Clean, round, non-binary Stage 7F-2A finalists (excluding #6/#7/#12 binaries & #5/#10/#14/#15)
CLEAN_ROUND_IDS: list[str] = [
    "4732041378702823680",  # #1  Re=0.073", q=0.83, disp=1.0 mas, z_map=0.000
    "1129849082027862144",  # #2  Re=0.048", q=0.99, disp=8.3 mas, z_map=0.014
    "5066960493199232640",  # #3  Re=0.200", q=0.88, disp=23.0 mas, z_map=0.020
    "4746950928173784832",  # #4  Re=0.056", q=1.00, disp=15.0 mas, z_map=0.028
    "1682395009750781952",  # #8  Re=0.096", q=0.90, disp=8.2 mas, z_map=0.016
    "4833772420751989760",  # #9  Re=0.105", q=0.93, disp=1.6 mas, z_map=0.028
    "4840935635927938944",  # #11 Re=0.116", q=1.00, disp=2.6 mas, z_map=0.038
    "4772001513906650752",  # #13 Re=0.058", q=0.82, disp=2.7 mas, z_map=0.022
    "4869836475159439744",  # #16 Re=0.125", q=0.76, disp=11.0 mas, z_map=0.046
]


def main() -> None:
    df = pd.read_parquet(IN_PQ)
    df["source_id"] = df["source_id"].astype(str)
    sub = df[df["source_id"].isin(CLEAN_ROUND_IDS)].copy()
    sub["group"] = "S07F_RoundFinalist"
    if "g_mag_v35" not in sub.columns:
        sub["g_mag_v35"] = sub["phot_g_mean_mag"]

    # Preserve exact priority order
    order_map = {sid: i for i, sid in enumerate(CLEAN_ROUND_IDS)}
    sub["_ord"] = sub["source_id"].map(order_map)
    sub = sub.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)

    todo = [r for r in sub.itertuples() if not (RESULTS_DIR / f"meta_{r.source_id}.json").exists()]
    logger.info(
        "SPHEREx status: %d / %d already cached; %d new finalists to extract.",
        len(sub) - len(todo),
        len(sub),
        len(todo),
    )

    for r in todo:
        sid = str(r.source_id)
        nbrs = query_clean_neighbors(sid, float(r.ra), float(r.dec))
        logger.info("  [%s] clean deblending neighbors ready: %d", sid, len(nbrs))

    t0 = time.time()
    for idx, r in enumerate(todo, start=1):
        logger.info(
            "=== [%d/%d] SPHEREx extraction for %s (G=%.2f, I_E=%.2f, z_bb=%.3f) ===",
            idx,
            len(todo),
            r.source_id,
            float(r.g_mag_v35),
            float(r.euclid_ie_mag),
            float(r.eazy_cal_zmap),
        )
        process_one_target(r, is_deep_priority=False, refit_from_cache=False)

    logger.info("Finished 9-target SPHEREx extraction in %.1f min.", (time.time() - t0) / 60.0)


if __name__ == "__main__":
    main()
