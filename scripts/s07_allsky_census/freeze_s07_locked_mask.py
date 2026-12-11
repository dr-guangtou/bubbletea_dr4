"""Freeze the PI-approved Gate 1 Stage 7 order-6 lonely-sky & dual-use host-zone bitmask.

Reads ``config/runs/s07_allsky_census/s07_mask_v1.yaml``, Phase 7A's order-6 Gaia DR4
stellar-density + GaiaUnlimited M10 + SF11 E(B-V) map, and Phase 7B's unified D <= 50 Mpc
non-redshift-prioritized local host galaxy atlas, and produces the permanent order-6 bitmask
containing:
  - ``is_clean_extragalactic``: approved clean base sky (~26,970 deg^2)
  - ``is_host_zone_primary`` & ``is_lonely_primary``: Option A (D<=40 Mpc, logM*>=9.5, 1.0 R_vir)
  - Bonus flags: ``is_lonely_strict_1p5rvir``, ``is_lonely_d50_m90``, ``is_lonely_d50_m90_1p5rvir``
  - Survey footprint overlap flags: ``in_legacy_dr10_1``, ``in_euclid_dr1_mer``,
    ``in_euclid_dr1_north``, ``in_euclid_dr1_south``
  - Nearest primary-host metadata per pixel (for dual-use future host-centered UCD searches).

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07b_locked_lonely_mask_ord6_v1.parquet``
  - ``records/s07_allsky_census/s07b_locked_mask_summary.json``
"""

from __future__ import annotations

import json
import logging
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml
from astropy import units as u
from astropy.coordinates import SkyCoord
from mocpy import MOC

from bubbletea_dr4.config import CONFIG_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07_freeze_mask")

S07_DIR = STORAGE_DIR / "s07_allsky"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
FULL_SKY_DEG2 = 4.0 * math.pi * (180.0 / math.pi) ** 2
ORDER = 6
N_PIX_ORD6 = 12 * (4**ORDER)
PIX_AREA_DEG2 = FULL_SKY_DEG2 / N_PIX_ORD6


def _compute_host_exclusion_mask(
    pix_xyz: np.ndarray,
    hosts: pd.DataFrame,
    *,
    d_max_mpc: float,
    log_mstar_min: float,
    r_min_kpc: float,
    r_vir_multiplier: float,
    r_max_deg: float,
    compute_nearest: bool = False,
) -> tuple[np.ndarray, dict[str, np.ndarray] | None]:
    """Compute exact angular exclusion mask over all order-6 pixels for a host selection rule."""
    sel = (hosts["dist_mpc"].to_numpy(dtype=float) <= d_max_mpc) & (
        hosts["log_mstar"].to_numpy(dtype=float) >= log_mstar_min
    )
    sub = hosts.loc[sel].reset_index(drop=True)
    n_pix = len(pix_xyz)
    if sub.empty:
        return np.zeros(n_pix, dtype=bool), None

    ra_h = np.deg2rad(sub["ra_deg"].to_numpy(dtype=float))
    dec_h = np.deg2rad(sub["dec_deg"].to_numpy(dtype=float))
    h_xyz = np.column_stack(
        [np.cos(dec_h) * np.cos(ra_h), np.cos(dec_h) * np.sin(ra_h), np.sin(dec_h)]
    )
    h_d = sub["dist_mpc"].to_numpy(dtype=float)
    h_rv = sub["r_vir_kpc"].to_numpy(dtype=float)
    r_kpc = np.maximum(r_min_kpc, r_vir_multiplier * h_rv)
    r_rad = np.minimum(r_kpc / (h_d * 1000.0), np.deg2rad(r_max_deg))
    cos_r = np.cos(r_rad)

    masked = np.zeros(n_pix, dtype=bool)
    best_sep_rvir = np.full(n_pix, np.inf, dtype=np.float64) if compute_nearest else None
    best_idx = np.full(n_pix, -1, dtype=np.int32) if compute_nearest else None
    best_sep_kpc = np.full(n_pix, np.nan, dtype=np.float64) if compute_nearest else None

    chunk = 350
    for i0 in range(0, len(sub), chunk):
        i1 = min(i0 + chunk, len(sub))
        dots = np.clip(pix_xyz @ h_xyz[i0:i1].T, -1.0, 1.0)
        masked |= np.any(dots >= cos_r[None, i0:i1], axis=1)

        if compute_nearest and best_sep_rvir is not None and best_idx is not None:
            # Physical projected separation in units of each host's R_vir
            ang_rad = np.arccos(dots)
            sep_kpc = ang_rad * (h_d[None, i0:i1] * 1000.0)
            sep_rvir = sep_kpc / np.maximum(h_rv[None, i0:i1], 1.0)
            local_arg = np.argmin(sep_rvir, axis=1)
            row_idx = np.arange(n_pix)
            local_min = sep_rvir[row_idx, local_arg]
            better = local_min < best_sep_rvir
            best_sep_rvir[better] = local_min[better]
            best_idx[better] = i0 + local_arg[better]
            if best_sep_kpc is not None:
                best_sep_kpc[better] = sep_kpc[row_idx[better], local_arg[better]]

    nearest_info: dict[str, np.ndarray] | None = None
    if (
        compute_nearest
        and best_idx is not None
        and best_sep_rvir is not None
        and best_sep_kpc is not None
    ):
        names = sub["name"].astype(str).to_numpy()
        nearest_info = {
            "nearest_host_name": np.where(best_idx >= 0, names[np.maximum(best_idx, 0)], ""),
            "nearest_host_d_mpc": np.where(best_idx >= 0, h_d[np.maximum(best_idx, 0)], np.nan),
            "nearest_host_log_mstar": np.where(
                best_idx >= 0,
                sub["log_mstar"].to_numpy(dtype=float)[np.maximum(best_idx, 0)],
                np.nan,
            ),
            "nearest_host_sep_kpc": best_sep_kpc,
            "nearest_host_sep_rvir": best_sep_rvir,
        }
    return masked, nearest_info


def main() -> None:
    cfg_path = CONFIG_DIR / "runs" / "s07_allsky_census" / "s07_mask_v1.yaml"
    cfg: dict[str, Any] = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))

    sky = pd.read_parquet(S07_DIR / "s07a_order6_gaia_density_dust_v1.parquet")
    hosts = pd.read_parquet(S07_DIR / "s07b_local_host_atlas_d50mpc_v1.parquet")
    assert len(sky) == N_PIX_ORD6, f"Expected {N_PIX_ORD6} order-6 pixels, got {len(sky)}"

    # Re-evaluate base clean extragalactic mask explicitly from YAML parameters
    bcfg = cfg["base_extragalactic_clean_mask"]
    clean_base = (
        (np.abs(sky["gal_b_deg"].to_numpy(dtype=float)) >= float(bcfg["abs_b_min_deg"]))
        & (sky["sigma_g215_deg2"].to_numpy(dtype=float) <= float(bcfg["sigma_g215_max_deg2"]))
        & (sky["ebv_sf11_med"].to_numpy(dtype=float) <= float(bcfg["ebv_sf11_med_max"]))
        & (sky["m10_min"].to_numpy(dtype=float) >= float(bcfg["gaiaunlimited_m10_min_floor"]))
        & (~sky["in_lmc"].to_numpy(dtype=bool))
        & (~sky["in_smc"].to_numpy(dtype=bool))
        & (~sky["in_mw_gc"].to_numpy(dtype=bool))
    )
    sky["is_clean_extragalactic"] = clean_base

    # 3-D unit vectors for all order-6 pixel centers
    ra_p = np.deg2rad(sky["ra_deg"].to_numpy(dtype=float))
    dec_p = np.deg2rad(sky["dec_deg"].to_numpy(dtype=float))
    pix_xyz = np.column_stack(
        [np.cos(dec_p) * np.cos(ra_p), np.cos(dec_p) * np.sin(ra_p), np.sin(dec_p)]
    )

    # Primary host exclusion (Option A: D<=40 Mpc, logM*>=9.5, max(200 kpc, 1.0 R_vir))
    pcfg = cfg["primary_host_exclusion"]
    host_primary, nearest_info = _compute_host_exclusion_mask(
        pix_xyz,
        hosts,
        d_max_mpc=float(pcfg["d_max_mpc"]),
        log_mstar_min=float(pcfg["log_mstar_min"]),
        r_min_kpc=float(pcfg["r_min_kpc"]),
        r_vir_multiplier=float(pcfg["r_vir_multiplier"]),
        r_max_deg=float(pcfg["r_max_deg"]),
        compute_nearest=True,
    )
    sky["is_host_zone_primary"] = host_primary
    sky["is_lonely_primary"] = clean_base & (~host_primary)
    if nearest_info is not None:
        for k, v in nearest_info.items():
            sky[k] = v

    # PI-approved auxiliary lonely flags
    for flag_name, fcfg in cfg["auxiliary_lonely_flags"].items():
        h_mask, _ = _compute_host_exclusion_mask(
            pix_xyz,
            hosts,
            d_max_mpc=float(fcfg["d_max_mpc"]),
            log_mstar_min=float(fcfg["log_mstar_min"]),
            r_min_kpc=float(fcfg["r_min_kpc"]),
            r_vir_multiplier=float(fcfg["r_vir_multiplier"]),
            r_max_deg=float(fcfg["r_max_deg"]),
            compute_nearest=False,
        )
        col_map = {
            "strict_1p5rvir": "is_lonely_strict_1p5rvir",
            "d50_m90_1p0rvir": "is_lonely_d50_m90",
            "d50_m90_1p5rvir": "is_lonely_d50_m90_1p5rvir",
        }
        sky[col_map[flag_name]] = clean_base & (~h_mask)

    # Survey footprints at order-6: Legacy DR10.1 & Euclid DR1 MER-wide
    sf = cfg["survey_footprints"]
    leg_ord6 = np.zeros(N_PIX_ORD6, dtype=bool)
    s3_pq = STORAGE_DIR / sf["stage3_legacy_mask_order8"]
    if s3_pq.exists():
        s3 = pd.read_parquet(s3_pq, columns=["ipix", "in_legacy_dr10_1"])
        leg_ip6 = np.unique(
            s3.loc[s3["in_legacy_dr10_1"].astype(bool), "ipix"].to_numpy(dtype=np.int64) >> 4
        )
        leg_ord6[leg_ip6] = True
    sky["in_legacy_dr10_1"] = leg_ord6

    euc_moc_path = Path(sf["euclid_moc_path"]).expanduser()
    in_euclid = np.zeros(N_PIX_ORD6, dtype=bool)
    if euc_moc_path.exists():
        moc = MOC.from_fits(euc_moc_path)
        coords = SkyCoord(
            ra=sky["ra_deg"].to_numpy(dtype=float) * u.deg,
            dec=sky["dec_deg"].to_numpy(dtype=float) * u.deg,
            frame="icrs",
        )
        in_euclid = np.asarray(moc.contains_skycoords(coords), dtype=bool)
    sky["in_euclid_dr1_mer"] = in_euclid
    sky["in_euclid_dr1_north"] = in_euclid & (sky["dec_deg"].to_numpy(dtype=float) > 0.0)
    sky["in_euclid_dr1_south"] = in_euclid & (sky["dec_deg"].to_numpy(dtype=float) <= 0.0)

    out_pq = S07_DIR / "s07b_locked_lonely_mask_ord6_v1.parquet"
    sky.to_parquet(out_pq, index=False)

    summary = {
        "run_id": cfg["run_id"],
        "n_pix_ord6": int(N_PIX_ORD6),
        "pix_area_deg2": float(PIX_AREA_DEG2),
        "clean_extragalactic_deg2": float(sky["is_clean_extragalactic"].sum() * PIX_AREA_DEG2),
        "host_zone_primary_in_clean_deg2": float(
            (sky["is_clean_extragalactic"] & sky["is_host_zone_primary"]).sum() * PIX_AREA_DEG2
        ),
        "lonely_primary_deg2": float(sky["is_lonely_primary"].sum() * PIX_AREA_DEG2),
        "lonely_strict_1p5rvir_deg2": float(sky["is_lonely_strict_1p5rvir"].sum() * PIX_AREA_DEG2),
        "lonely_d50_m90_deg2": float(sky["is_lonely_d50_m90"].sum() * PIX_AREA_DEG2),
        "lonely_d50_m90_1p5rvir_deg2": float(
            sky["is_lonely_d50_m90_1p5rvir"].sum() * PIX_AREA_DEG2
        ),
        "lonely_primary_in_legacy_deg2": float(
            (sky["is_lonely_primary"] & sky["in_legacy_dr10_1"]).sum() * PIX_AREA_DEG2
        ),
        "euclid_dr1_total_deg2": float(sky["in_euclid_dr1_mer"].sum() * PIX_AREA_DEG2),
        "lonely_primary_in_euclid_total_deg2": float(
            (sky["is_lonely_primary"] & sky["in_euclid_dr1_mer"]).sum() * PIX_AREA_DEG2
        ),
        "lonely_primary_in_euclid_north_deg2": float(
            (sky["is_lonely_primary"] & sky["in_euclid_dr1_north"]).sum() * PIX_AREA_DEG2
        ),
        "lonely_primary_in_euclid_south_deg2": float(
            (sky["is_lonely_primary"] & sky["in_euclid_dr1_south"]).sum() * PIX_AREA_DEG2
        ),
        "n_primary_hosts": int(
            (
                (hosts["dist_mpc"] <= float(pcfg["d_max_mpc"]))
                & (hosts["log_mstar"] >= float(pcfg["log_mstar_min"]))
            ).sum()
        ),
    }
    REC_DIR.mkdir(parents=True, exist_ok=True)
    summary_path = REC_DIR / "s07b_locked_mask_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    record_outputs(
        outputs=[out_pq, summary_path],
        inputs=[
            cfg_path,
            S07_DIR / "s07a_order6_gaia_density_dust_v1.parquet",
            S07_DIR / "s07b_local_host_atlas_d50mpc_v1.parquet",
        ],
    )
    logger.info("Locked Stage 7 mask summary:\n%s", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
