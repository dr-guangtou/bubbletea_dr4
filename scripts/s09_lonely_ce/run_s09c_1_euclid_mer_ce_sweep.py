"""Phase 9C-1 (Track 2 Flagship): Complete Euclid DR1 MER + PHZ Lonely cE Sweep (1,809.5 deg^2).

Queries ESA Euclid DR1 TAP (``dr1.mer_catalogue_wide_survey`` LEFT JOIN ``dr1.phz_photo_z_wide``)
directly across the entire locked Euclid DR1 lonely sky (``1,809.5 deg^2`` primary, strict
strict ``1.5 R_vir``), completely bypassing the UCD ``Re <= 0.35"`` and ``s_vs_galaxy`` biases:
  - ``flux_detection_total >= 57.5 uJy`` (``I_E <= 19.5``, reaching M32 out to ``z = 0.035``)
  - ``spurious_flag = 0``, ``ellipticity <= 0.35``
  - Star-free compact high-surface-brightness locus: ``mumax_minus_mag BETWEEN -2.35 AND -0.25``
    and ``semimajor_axis BETWEEN 2.0 AND 20.0`` (0.2"-2.0" semi-major axis)
  - Low-z prefilter: ``phz_median <= 0.10 OR phz_median IS NULL OR flux_detection_total >= 229.1``
    (``I_E <= 18.0`` always retained regardless of PHZ)
  - Passive + post-starburst NIR color window: ``Y_E - H_E in [-0.25, +0.60]``

Runs in crash-resilient, checkpointed RA/Dec cells (``max_workers=3``), then filters strictly to
pixels inside our locked order-6 Euclid DR1 lonely mask (recording both ``1.0 R_vir`` and strict
``1.5 R_vir`` flags).

Outputs:
  - ``~/data/gaia/storage/s09_lonely_ce/s09c_1_euclid_mer_ce_sweep_v1.parquet``
  - ``records/s09_lonely_ce/s09c_1_euclid_mer_ce_sweep_summary.csv``
"""

from __future__ import annotations

import concurrent.futures
import io
import logging
import time
from typing import Any

import astropy.units as u
import cdshealpix
import numpy as np
import pandas as pd
import requests

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s09c_1_euclid_sweep")

S07_DIR = STORAGE_DIR / "s07_allsky"
S09_DIR = STORAGE_DIR / "s09_lonely_ce"
CKPT_DIR = S09_DIR / "s09c_1_euclid_cells"
REC_DIR = RECORDS_DIR / "s09_lonely_ce"

MASK_PQ = S07_DIR / "s07b_locked_lonely_mask_ord6_v1.parquet"
OUT_PQ = S09_DIR / "s09c_1_euclid_mer_ce_sweep_v1.parquet"
EUCLID_TAP = "https://eas.esac.esa.int/tap-server/tap/sync"


def build_query_cells(mask: pd.DataFrame) -> pd.DataFrame:
    """Partition the 1,809.5 deg^2 Euclid DR1 lonely sky into compact ~10x6 deg TAP boxes."""
    euc = mask[
        mask["is_lonely_primary"].astype(bool)
        & (mask["in_euclid_dr1_north"].astype(bool) | mask["in_euclid_dr1_south"].astype(bool))
    ].copy()
    euc["ra_cell"] = np.floor(euc["ra_deg"] / 10.0).astype(int) * 10
    euc["dec_cell"] = np.floor(euc["dec_deg"] / 6.0).astype(int) * 6
    cells = (
        euc.groupby(["ra_cell", "dec_cell"])
        .agg(
            n_pix=("ipix6", "size"),
            ra_min=("ra_deg", "min"),
            ra_max=("ra_deg", "max"),
            dec_min=("dec_deg", "min"),
            dec_max=("dec_deg", "max"),
        )
        .reset_index()
    )
    # Pad by 0.6 deg (slightly > 1 order-6 pixel radius) to cover pixel edges cleanly
    cells["ra_lo"] = np.maximum(cells["ra_min"] - 0.7, 0.0)
    cells["ra_hi"] = np.minimum(cells["ra_max"] + 0.7, 360.0)
    cells["dec_lo"] = np.maximum(cells["dec_min"] - 0.6, -90.0)
    cells["dec_hi"] = np.minimum(cells["dec_max"] + 0.6, 90.0)
    cells["cell_id"] = [
        f"r{int(r.ra_cell):03d}_d{int(r.dec_cell):+03d}" for r in cells.itertuples()
    ]
    return cells


def query_one_cell(row: Any) -> tuple[str, int, float]:
    """Query ESA Euclid TAP for one compact sky cell with crash-safe parquet checkpointing."""
    cid = str(row.cell_id)
    ckpt = CKPT_DIR / f"cell_{cid}.parquet"
    if ckpt.exists():
        return cid, -1, 0.0

    adql = f"""
    SELECT m.object_id, m.tile_index, m.right_ascension AS ra, m.declination AS dec,
           m.flux_detection_total, m.fluxerr_detection_total,
           m.flux_vis_1fwhm_aper, m.flux_vis_3fwhm_aper,
           m.flux_y_templfit, m.fluxerr_y_templfit,
           m.flux_j_templfit, m.fluxerr_j_templfit,
           m.flux_h_templfit, m.fluxerr_h_templfit,
           m.semimajor_axis, m.kron_radius, m.ellipticity, m.mumax_minus_mag,
           m.point_like_flag, m.point_like_prob, m.spurious_flag, m.det_quality_flag,
           p.phz_median, p.phz_mode_1, p.phz_mode_1_area, p.phz_flags
    FROM dr1.mer_catalogue_wide_survey AS m
    LEFT JOIN dr1.phz_photo_z_wide AS p ON m.object_id = p.object_id
    WHERE m.right_ascension BETWEEN {row.ra_lo:.4f} AND {row.ra_hi:.4f}
      AND m.declination BETWEEN {row.dec_lo:.4f} AND {row.dec_hi:.4f}
      AND m.flux_detection_total >= 57.5
      AND m.spurious_flag = 0
      AND m.ellipticity <= 0.35
      AND m.mumax_minus_mag BETWEEN -2.35 AND -0.25
      AND m.semimajor_axis BETWEEN 2.0 AND 20.0
      AND (p.phz_median <= 0.10 OR p.phz_median IS NULL OR m.flux_detection_total >= 229.1)
      AND m.flux_y_templfit > 0 AND m.flux_h_templfit > 0
      AND (m.flux_h_templfit / m.flux_y_templfit) BETWEEN 0.79 AND 1.75
    """
    t0 = time.time()
    last_err: Exception | None = None
    for attempt in range(1, 5):
        try:
            resp = requests.post(
                EUCLID_TAP,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                headers={"Connection": "close"},
                timeout=120,
            )
            if resp.status_code in {429, 500, 502, 503, 504}:
                raise requests.HTTPError(f"HTTP {resp.status_code}: {resp.text[:140]}")
            resp.raise_for_status()
            txt = resp.text.strip()
            df = (
                pd.read_csv(io.StringIO(txt))
                if (txt and len(txt.splitlines()) > 1)
                else pd.DataFrame()
            )
            df.to_parquet(ckpt, index=False)
            return cid, len(df), time.time() - t0
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(min(4.0 * attempt, 20.0))
    raise RuntimeError(f"Euclid TAP cell {cid} failed after 4 retries: {last_err}")


def main() -> None:
    check_storage_budget()
    S09_DIR.mkdir(parents=True, exist_ok=True)
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    REC_DIR.mkdir(parents=True, exist_ok=True)

    mask = pd.read_parquet(MASK_PQ)
    cells = build_query_cells(mask)
    logger.info(
        "Prepared %d compact Euclid DR1 TAP cells covering 1,809.5 deg^2 lonely sky.", len(cells)
    )

    t_all = time.time()
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(query_one_cell, r): r.cell_id for r in cells.itertuples()}
        for fut in concurrent.futures.as_completed(futs):
            cid, nrows, dt = fut.result()
            done += 1
            if nrows >= 0 and (done % 10 == 0 or done == len(cells)):
                logger.info(
                    "  [%d/%d] Cell %s -> %d rows (%.1fs) | elapsed %.1f min",
                    done,
                    len(cells),
                    cid,
                    nrows,
                    dt,
                    (time.time() - t_all) / 60.0,
                )

    # Combine, deduplicate by object_id, and filter strictly to locked Euclid DR1 lonely mask pixels
    parts = [
        pd.read_parquet(p) for p in sorted(CKPT_DIR.glob("cell_*.parquet")) if p.stat().st_size > 0
    ]
    parts = [df for df in parts if len(df) > 0]
    raw = pd.concat(parts, ignore_index=True).drop_duplicates("object_id").reset_index(drop=True)
    logger.info(
        "Combined raw Euclid MER sweep: %d unique objects before exact mask filter.", len(raw)
    )

    ipix6 = cdshealpix.lonlat_to_healpix(
        raw["ra"].to_numpy(dtype=float) * u.deg,
        raw["dec"].to_numpy(dtype=float) * u.deg,
        depth=6,
    )
    raw["ipix6"] = ipix6.astype("int64")
    m_cols = [
        "ipix6",
        "is_lonely_primary",
        "is_lonely_strict_1p5rvir",
        "in_euclid_dr1_north",
        "in_euclid_dr1_south",
        "in_legacy_dr10_1",
        "ebv_sf11_med",
        "sigma_g215_deg2",
    ]
    merged = raw.merge(mask[m_cols], on="ipix6", how="inner")
    merged = merged[merged["is_lonely_primary"].astype(bool)].copy().reset_index(drop=True)

    merged["ie_mag"] = 23.9 - 2.5 * np.log10(np.maximum(merged["flux_detection_total"], 1e-3))
    merged["ye_minus_he"] = -2.5 * np.log10(
        np.maximum(merged["flux_y_templfit"], 1e-3) / np.maximum(merged["flux_h_templfit"], 1e-3)
    )
    merged["vis_c13"] = merged["flux_vis_1fwhm_aper"] / np.maximum(
        merged["flux_vis_3fwhm_aper"], 1e-3
    )
    merged["object_id"] = merged["object_id"].astype("int64")
    merged.to_parquet(OUT_PQ, index=False)

    summary = pd.DataFrame(
        [
            {"metric": "n_tap_cells", "value": len(cells)},
            {"metric": "n_unique_in_lonely_primary_1809deg2", "value": len(merged)},
            {
                "metric": "n_in_lonely_strict_1p5rvir_1670deg2",
                "value": int(merged["is_lonely_strict_1p5rvir"].astype(bool).sum()),
            },
            {
                "metric": "n_euclid_south",
                "value": int(merged["in_euclid_dr1_south"].astype(bool).sum()),
            },
            {
                "metric": "n_euclid_north",
                "value": int(merged["in_euclid_dr1_north"].astype(bool).sum()),
            },
            {"metric": "n_bright_ie_le_18p0", "value": int((merged["ie_mag"] <= 18.0).sum())},
            {"metric": "n_ie_le_19p0", "value": int((merged["ie_mag"] <= 19.0).sum())},
            {"metric": "elapsed_min", "value": round((time.time() - t_all) / 60.0, 2)},
        ]
    )
    sum_csv = REC_DIR / "s09c_1_euclid_mer_ce_sweep_summary.csv"
    summary.to_csv(sum_csv, index=False)
    print("\n=== PHASE 9C-1 DIRECT EUCLID DR1 MER LONELY cE SWEEP SUMMARY ===")
    print(summary.to_string(index=False))

    record_outputs(outputs=[OUT_PQ, sum_csv], inputs=[MASK_PQ])


if __name__ == "__main__":
    main()
