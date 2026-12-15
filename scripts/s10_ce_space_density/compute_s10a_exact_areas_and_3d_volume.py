"""Stage 10A–10B: Exact Fine-Resolution Sky Areas & 3-D Lonely Volume Filling Fraction.

Computes exact survey solid angles and redshift-dependent 3-D lonely volume filling fractions
for both Stage 9 discovery tracks across z in [0.002, 0.035]:

1. Exact fine-resolution sky areas:
   - Euclid DR1 MER-wide Order-9 MOC (``euclid_dr1_mer_wide_order9_moc.fits``) intersected with
     the locked Stage 7B lonely-sky mask (Order-6 pixel MOC and direct Order-8/9 evaluation),
     separating Euclid-South and Euclid-North, and cross-checked against Order-8 empirical source
     occupancy in ``s09c_1_euclid_mer_ce_sweep_v1.parquet`` and Order-6 rasterized areas.
   - DESI DR1 exact Order-9 tile MOC (``tiles-iron.csv``, BRIGHT BGS/MWS and ALL programs,
     radius 1.627 deg) AND LSDB HATS Order-6 ``desi_dr1_zcat`` MOC intersected with
     ``is_lonely_primary`` (baseline for Track 1) and ``is_lonely_strict_1p5rvir``, plus
     Legacy DR10.1 overlap.

2. Monte Carlo 3-D lonely volume filling fraction ``f_lonely_3D(z)``:
   - Draws uniform random sky points inside the exact Order-9 Euclid DR1 (strict & primary)
     and DESI DR1 BRIGHT (primary & strict) footprints across 18 redshift shells in [0.002, 0.035].
   - Evaluates exact 3-D host exclusion against the 42,925-host 2MRS + cleaned Stage 7B catalog
     (``log_mstar >= 9.7``) for both Track 1 (``|dv| <= 1,000 km/s``) and Track 2
     (``|dv| <= 4,500 km/s``), under Tier A (``>= 500 kpc & >= 1.5 R_vir``) and Tier A+B
     (``>= 300 kpc & >= 1.0 R_vir``).

3. 2MRS K_s <= 11.75 completeness sensitivity near z = 0.035:
   - Empirically benchmarks 2MRS-only vs. 2MRS+DESI (M_r <= -19.5) host exclusion across a
     clean 900 deg^2 DESI DR1 calibration patch (preserving real large-scale structure clustering)
     to measure both ``f_lonely_3D_cat(z)`` (catalog-isolated surveyed volume fraction) and
     ``f_true_iso_given_cat(z)`` (true-isolation fraction among 2MRS-isolated galaxies).

Outputs:
  - ``records/s10_ce_space_density/s10a_exact_sky_areas.csv``
  - ``records/s10_ce_space_density/s10b_lonely_3d_volume_fraction.csv``
  - ``records/s10_ce_space_density/s10b_2mrs_completeness_sensitivity.csv``
  - ``~/data/gaia/storage/s10_ce_space_density/s10a_tiles_iron.csv``
  - ``~/data/gaia/storage/s10_ce_space_density/s10b_desi_patch_hosts_z0p05.parquet``
  - ``figures/s10_ce_space_density/fig01_s10ab_areas_and_3d_volume_fraction.png``
"""

from __future__ import annotations

import logging
import math
import time
from pathlib import Path
from typing import Any

import astropy.units as u
import cdshealpix
import lsdb
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import yaml
from astropy.cosmology import FlatLambdaCDM
from mocpy import MOC

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import CONFIG_DIR, FIGURES_DIR, LSDB_HATS_URLS, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    add_panel_label,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s10a_areas_3dvol")

C_KMS = 299792.458
DEG2_PER_SR = (180.0 / math.pi) ** 2
FULL_SKY_DEG2 = 4.0 * math.pi * DEG2_PER_SR

CFG_PATH = CONFIG_DIR / "runs" / "s10_ce_space_density" / "s10_space_density_v1.yaml"
S07_DIR = STORAGE_DIR / "s07_allsky"
S09_DIR = STORAGE_DIR / "s09_lonely_ce"
S10_DIR = STORAGE_DIR / "s10_ce_space_density"
REC_DIR = RECORDS_DIR / "s10_ce_space_density"
FIG_DIR = FIGURES_DIR / "s10_ce_space_density"

MASK_PQ = S07_DIR / "s07b_locked_lonely_mask_ord6_v1.parquet"
SWEEP_PQ = S09_DIR / "s09c_1_euclid_mer_ce_sweep_v1.parquet"
HOSTS_3D_PQ = S09_DIR / "s09a_unified_3d_hosts_z0p06_v1.parquet"
S7B_HOSTS_PQ = S07_DIR / "s07b_local_host_atlas_d50mpc_v1.parquet"


def moc_area_deg2(moc: MOC) -> float:
    """Return exact solid angle of a MOC in square degrees."""
    return float(moc.sky_fraction * FULL_SKY_DEG2)


def moc_from_ord6_pixels(ipix6: np.ndarray) -> MOC:
    """Build an exact MOC from nested HEALPix order-6 pixel indices."""
    idx = np.unique(np.asarray(ipix6, dtype=np.uint64))
    depths = np.full(len(idx), 6, dtype=np.uint8)
    return MOC.from_healpix_cells(idx, depths, max_depth=6)


def fetch_desi_tiles_csv(url: str, cache_path: Path) -> pd.DataFrame:
    """Download and cache the official DESI DR1 iron tiles table (~793 KB)."""
    if cache_path.exists() and cache_path.stat().st_size > 10000:
        return pd.read_csv(cache_path)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    logger.info("Downloading DESI DR1 tiles table from %s...", url)
    resp = requests.get(url, timeout=60)
    resp.raise_for_status()
    cache_path.write_bytes(resp.content)
    return pd.read_csv(cache_path)


def build_desi_tile_moc(
    tiles_df: pd.DataFrame, *, program: str | None = None, radius_deg: float = 1.627
) -> MOC:
    """Build exact Order-9 MOC from observed DESI DR1 tile centers and focal-plane radius."""
    sub = tiles_df.copy()
    if "EFFTIME_SPEC" in sub.columns:
        sub = sub[pd.to_numeric(sub["EFFTIME_SPEC"], errors="coerce").fillna(0.0) > 0.0]
    if "SURVEY" in sub.columns:
        # Keep main + sv1/sv2/sv3/special observed tiles (all present in desi_dr1_zcat)
        sub = sub[sub["SURVEY"].astype(str).str.lower().isin(["main", "sv1", "sv2", "sv3"])]
    if program is not None and "PROGRAM" in sub.columns:
        sub = sub[sub["PROGRAM"].astype(str).str.upper() == program.upper()]
    ra = pd.to_numeric(sub["TILERA"], errors="coerce").to_numpy(dtype=float)
    dec = pd.to_numeric(sub["TILEDEC"], errors="coerce").to_numpy(dtype=float)
    ok = np.isfinite(ra) & np.isfinite(dec)
    ra, dec = ra[ok], dec[ok]
    mocs = [
        MOC.from_cone(
            lon=float(r) * u.deg,
            lat=float(d) * u.deg,
            radius=float(radius_deg) * u.deg,
            max_depth=9,
        )
        for r, d in zip(ra, dec, strict=True)
    ]
    # Tree-reduce union for speed
    while len(mocs) > 1:
        nxt = []
        for i in range(0, len(mocs), 2):
            if i + 1 < len(mocs):
                nxt.append(mocs[i].union(mocs[i + 1]))
            else:
                nxt.append(mocs[i])
        mocs = nxt
    return mocs[0]


def sample_uniform_in_moc(
    moc: MOC, n_samples: int, rng: np.random.Generator
) -> tuple[np.ndarray, np.ndarray]:
    """Sample n_samples uniform sky coordinates (ra_deg, dec_deg) inside an Order-9 MOC."""
    m9 = moc.degrade_to_order(9) if moc.max_order > 9 else moc
    # Flatten MOC to uniform depth-9 nested HEALPix pixels
    flat = m9.flatten()
    # mocpy flatten() returns pixels at m9.max_order
    depth = int(m9.max_order)
    chosen = rng.choice(flat, size=n_samples, replace=True)
    # Randomize uniformly inside each chosen cell by descending 4 sub-levels (depth+4)
    sub_depth = min(depth + 4, 15)
    n_sub = 4 ** (sub_depth - depth)
    sub_off = rng.integers(0, n_sub, size=n_samples, dtype=np.uint64)
    fine_pix = (chosen.astype(np.uint64) * np.uint64(n_sub)) + sub_off
    lon, lat = cdshealpix.healpix_to_lonlat(fine_pix, depth=sub_depth)
    return lon.deg.astype(np.float64), lat.deg.astype(np.float64)


def compute_exact_areas(cfg: dict[str, Any]) -> tuple[pd.DataFrame, dict[str, MOC]]:
    """Measure exact Order-9 MOC, Order-8 occupancy, and Order-6 areas for Euclid & DESI."""
    mask = pd.read_parquet(MASK_PQ)
    pix6_deg2 = FULL_SKY_DEG2 / float(12 * (4**6))
    pix8_deg2 = FULL_SKY_DEG2 / float(12 * (4**8))

    p1 = mask["is_lonely_primary"].astype(bool)
    s15 = mask["is_lonely_strict_1p5rvir"].astype(bool)
    leg = mask["in_legacy_dr10_1"].astype(bool)
    north_mask = mask["dec_deg"].to_numpy(dtype=float) > 0.0
    south_mask = ~north_mask

    moc_p1 = moc_from_ord6_pixels(mask.loc[p1, "ipix6"].to_numpy())
    moc_s15 = moc_from_ord6_pixels(mask.loc[s15, "ipix6"].to_numpy())
    moc_p1_n = moc_from_ord6_pixels(mask.loc[p1 & north_mask, "ipix6"].to_numpy())
    moc_p1_s = moc_from_ord6_pixels(mask.loc[p1 & south_mask, "ipix6"].to_numpy())
    moc_s15_n = moc_from_ord6_pixels(mask.loc[s15 & north_mask, "ipix6"].to_numpy())
    moc_s15_s = moc_from_ord6_pixels(mask.loc[s15 & south_mask, "ipix6"].to_numpy())
    moc_p1_leg = moc_from_ord6_pixels(mask.loc[p1 & leg, "ipix6"].to_numpy())

    # 1. Euclid DR1 MER-wide Order-9 MOC
    euc_moc_path = Path(cfg["footprints"]["euclid_moc_order9"]).expanduser()
    moc_euc = MOC.from_fits(euc_moc_path)

    moc_euc_p1 = moc_euc.intersection(moc_p1)
    moc_euc_s15 = moc_euc.intersection(moc_s15)
    moc_euc_p1_s = moc_euc.intersection(moc_p1_s)
    moc_euc_p1_n = moc_euc.intersection(moc_p1_n)
    moc_euc_s15_s = moc_euc.intersection(moc_s15_s)
    moc_euc_s15_n = moc_euc.intersection(moc_s15_n)

    # Order-8 empirical source occupancy from s09c_1_euclid_mer_ce_sweep_v1.parquet
    sw = pd.read_parquet(
        SWEEP_PQ,
        columns=[
            "ra",
            "dec",
            "is_lonely_primary",
            "is_lonely_strict_1p5rvir",
            "in_euclid_dr1_south",
            "in_euclid_dr1_north",
        ],
    )
    ip8 = cdshealpix.lonlat_to_healpix(
        sw["ra"].to_numpy(dtype=float) * u.deg,
        sw["dec"].to_numpy(dtype=float) * u.deg,
        depth=8,
    )
    sw["ipix8"] = ip8.astype(np.int64)
    ord8_euc_p1 = sw.loc[sw["is_lonely_primary"].astype(bool), "ipix8"].nunique() * pix8_deg2
    ord8_euc_s15 = (
        sw.loc[sw["is_lonely_strict_1p5rvir"].astype(bool), "ipix8"].nunique() * pix8_deg2
    )
    ord8_euc_s15_s = (
        sw.loc[
            sw["is_lonely_strict_1p5rvir"].astype(bool) & sw["in_euclid_dr1_south"].astype(bool),
            "ipix8",
        ].nunique()
        * pix8_deg2
    )
    ord8_euc_s15_n = (
        sw.loc[
            sw["is_lonely_strict_1p5rvir"].astype(bool) & sw["in_euclid_dr1_north"].astype(bool),
            "ipix8",
        ].nunique()
        * pix8_deg2
    )

    # Exact Order-9 MOC intersected with queried (in_euclid_dr1) Order-6 cells
    in_euc6 = mask["in_euclid_dr1_north"].astype(bool) | mask["in_euclid_dr1_south"].astype(bool)
    moc_s15_euc6 = moc_from_ord6_pixels(mask.loc[s15 & in_euc6, "ipix6"].to_numpy())
    moc_p1_euc6 = moc_from_ord6_pixels(mask.loc[p1 & in_euc6, "ipix6"].to_numpy())
    moc_euc_s15_queried = moc_euc.intersection(moc_s15_euc6)
    moc_euc_p1_queried = moc_euc.intersection(moc_p1_euc6)

    # Order-6 rasterized areas (Stages 7D / 8B / 9C legacy reference)
    ord6_euc_p1 = float((p1 & in_euc6).sum()) * pix6_deg2
    ord6_euc_s15 = float((s15 & in_euc6).sum()) * pix6_deg2
    ord6_euc_s15_s = float((s15 & mask["in_euclid_dr1_south"].astype(bool)).sum()) * pix6_deg2
    ord6_euc_s15_n = float((s15 & mask["in_euclid_dr1_north"].astype(bool)).sum()) * pix6_deg2

    # 2. DESI DR1 exact Order-9 tile MOCs (BRIGHT BGS/MWS, DARK, ALL) + LSDB Order-6 HATS MOC
    tiles_df = fetch_desi_tiles_csv(
        cfg["footprints"]["desi_dr1_tiles_url"], S10_DIR / "s10a_tiles_iron.csv"
    )
    rad_deg = float(cfg["footprints"]["desi_tile_radius_deg"])
    moc_desi_bright = build_desi_tile_moc(tiles_df, program="BRIGHT", radius_deg=rad_deg)
    moc_desi_all = build_desi_tile_moc(tiles_df, program=None, radius_deg=rad_deg)
    moc_desi_hats = lsdb.open_catalog(
        LSDB_HATS_URLS["desi_dr1_zcat"], columns=["TARGET_RA", "TARGET_DEC"]
    ).hc_structure.moc

    moc_desi_bright_p1 = moc_desi_bright.intersection(moc_p1)
    moc_desi_bright_s15 = moc_desi_bright.intersection(moc_s15)
    moc_desi_all_p1 = moc_desi_all.intersection(moc_p1)
    moc_desi_all_s15 = moc_desi_all.intersection(moc_s15)
    moc_desi_bright_p1_leg = moc_desi_bright.intersection(moc_p1_leg)
    moc_desi_hats_p1 = moc_desi_hats.intersection(moc_p1)
    moc_desi_hats_s15 = moc_desi_hats.intersection(moc_s15)

    # Euclid x DESI overlap inside lonely mask
    moc_euc_desi_s15 = moc_euc_s15.intersection(moc_desi_bright)
    moc_euc_desi_p1 = moc_euc_p1.intersection(moc_desi_bright)

    rows = [
        {
            "region": "allsky_lonely_primary_1p0rvir",
            "resolution": "Order-6_MOC",
            "area_deg2": round(moc_area_deg2(moc_p1), 2),
            "sky_fraction": round(moc_p1.sky_fraction, 6),
            "role": "Stage 7E parent lonely mask",
        },
        {
            "region": "allsky_lonely_strict_1p5rvir",
            "resolution": "Order-6_MOC",
            "area_deg2": round(moc_area_deg2(moc_s15), 2),
            "sky_fraction": round(moc_s15.sky_fraction, 6),
            "role": "Stage 7E strict lonely mask",
        },
        {
            "region": "euclid_dr1_total_wide",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc), 2),
            "sky_fraction": round(moc_euc.sky_fraction, 6),
            "role": "Full Euclid DR1 MER-wide footprint",
        },
        {
            "region": "euclid_dr1_lonely_strict_1p5rvir",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc_s15), 2),
            "sky_fraction": round(moc_euc_s15.sky_fraction, 6),
            "role": "Track 2 HEADLINE baseline (Order-9 MOC)",
        },
        {
            "region": "euclid_dr1_lonely_strict_south",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc_s15_s), 2),
            "sky_fraction": round(moc_euc_s15_s.sky_fraction, 6),
            "role": "Track 2 South strict (DECam optical)",
        },
        {
            "region": "euclid_dr1_lonely_strict_north",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc_s15_n), 2),
            "sky_fraction": round(moc_euc_s15_n.sky_fraction, 6),
            "role": "Track 2 North strict (PS1 optical)",
        },
        {
            "region": "euclid_dr1_lonely_primary_1p0rvir",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc_p1), 2),
            "sky_fraction": round(moc_euc_p1.sky_fraction, 6),
            "role": "Track 2 primary sensitivity (Order-9 MOC)",
        },
        {
            "region": "euclid_dr1_lonely_primary_south",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc_p1_s), 2),
            "sky_fraction": round(moc_euc_p1_s.sky_fraction, 6),
            "role": "Track 2 South primary",
        },
        {
            "region": "euclid_dr1_lonely_primary_north",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc_p1_n), 2),
            "sky_fraction": round(moc_euc_p1_n.sky_fraction, 6),
            "role": "Track 2 North primary",
        },
        {
            "region": "euclid_dr1_lonely_strict_1p5rvir",
            "resolution": "Order-8_s09c1_sources",
            "area_deg2": round(ord8_euc_s15, 2),
            "sky_fraction": round(ord8_euc_s15 / FULL_SKY_DEG2, 6),
            "role": "Track 2 HEADLINE verified swept VIS+NISP area (Order-8)",
        },
        {
            "region": "euclid_dr1_lonely_strict_queried_ord6",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc_s15_queried), 2),
            "sky_fraction": round(moc_euc_s15_queried.sky_fraction, 6),
            "role": "Order-9 MOC inside queried in_euclid_dr1 Order-6 cells",
        },
        {
            "region": "euclid_dr1_lonely_primary_queried_ord6",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc_p1_queried), 2),
            "sky_fraction": round(moc_euc_p1_queried.sky_fraction, 6),
            "role": "Order-9 MOC inside queried primary Order-6 cells",
        },
        {
            "region": "euclid_dr1_lonely_strict_south",
            "resolution": "Order-8_s09c1_sources",
            "area_deg2": round(ord8_euc_s15_s, 2),
            "sky_fraction": round(ord8_euc_s15_s / FULL_SKY_DEG2, 6),
            "role": "Empirical Order-8 South check",
        },
        {
            "region": "euclid_dr1_lonely_strict_north",
            "resolution": "Order-8_s09c1_sources",
            "area_deg2": round(ord8_euc_s15_n, 2),
            "sky_fraction": round(ord8_euc_s15_n / FULL_SKY_DEG2, 6),
            "role": "Empirical Order-8 North check",
        },
        {
            "region": "euclid_dr1_lonely_primary_1p0rvir",
            "resolution": "Order-8_s09c1_sources",
            "area_deg2": round(ord8_euc_p1, 2),
            "sky_fraction": round(ord8_euc_p1 / FULL_SKY_DEG2, 6),
            "role": "Empirical Order-8 primary check",
        },
        {
            "region": "euclid_dr1_lonely_strict_1p5rvir",
            "resolution": "Order-6_raster",
            "area_deg2": round(ord6_euc_s15, 2),
            "sky_fraction": round(ord6_euc_s15 / FULL_SKY_DEG2, 6),
            "role": "Stage 8B/9C Order-6 reference (boundary overcount)",
        },
        {
            "region": "euclid_dr1_lonely_strict_south",
            "resolution": "Order-6_raster",
            "area_deg2": round(ord6_euc_s15_s, 2),
            "sky_fraction": round(ord6_euc_s15_s / FULL_SKY_DEG2, 6),
            "role": "Stage 8B Order-6 South reference",
        },
        {
            "region": "euclid_dr1_lonely_strict_north",
            "resolution": "Order-6_raster",
            "area_deg2": round(ord6_euc_s15_n, 2),
            "sky_fraction": round(ord6_euc_s15_n / FULL_SKY_DEG2, 6),
            "role": "Stage 8B Order-6 North reference",
        },
        {
            "region": "euclid_dr1_lonely_primary_1p0rvir",
            "resolution": "Order-6_raster",
            "area_deg2": round(ord6_euc_p1, 2),
            "sky_fraction": round(ord6_euc_p1 / FULL_SKY_DEG2, 6),
            "role": "Stage 9C Order-6 primary reference",
        },
        {
            "region": "desi_dr1_bright_total",
            "resolution": "Order-9_tile_MOC",
            "area_deg2": round(moc_area_deg2(moc_desi_bright), 2),
            "sky_fraction": round(moc_desi_bright.sky_fraction, 6),
            "role": "Full DESI DR1 BRIGHT (BGS/MWS) tile footprint",
        },
        {
            "region": "desi_dr1_all_total",
            "resolution": "Order-9_tile_MOC",
            "area_deg2": round(moc_area_deg2(moc_desi_all), 2),
            "sky_fraction": round(moc_desi_all.sky_fraction, 6),
            "role": "Full DESI DR1 BRIGHT+DARK tile footprint",
        },
        {
            "region": "desi_dr1_bright_lonely_primary",
            "resolution": "Order-9_tile_MOC",
            "area_deg2": round(moc_area_deg2(moc_desi_bright_p1), 2),
            "sky_fraction": round(moc_desi_bright_p1.sky_fraction, 6),
            "role": "Track 1 HEADLINE baseline (DESI BRIGHT x primary)",
        },
        {
            "region": "desi_dr1_bright_lonely_strict",
            "resolution": "Order-9_tile_MOC",
            "area_deg2": round(moc_area_deg2(moc_desi_bright_s15), 2),
            "sky_fraction": round(moc_desi_bright_s15.sky_fraction, 6),
            "role": "Track 1 strict 1.5 R_vir sensitivity",
        },
        {
            "region": "desi_dr1_bright_lonely_primary_legacy",
            "resolution": "Order-9_tile_MOC",
            "area_deg2": round(moc_area_deg2(moc_desi_bright_p1_leg), 2),
            "sky_fraction": round(moc_desi_bright_p1_leg.sky_fraction, 6),
            "role": "Track 1 overlap with Legacy DR10.1",
        },
        {
            "region": "desi_dr1_all_lonely_primary",
            "resolution": "Order-9_tile_MOC",
            "area_deg2": round(moc_area_deg2(moc_desi_all_p1), 2),
            "sky_fraction": round(moc_desi_all_p1.sky_fraction, 6),
            "role": "DESI DR1 ALL programs x primary",
        },
        {
            "region": "desi_dr1_all_lonely_strict",
            "resolution": "Order-9_tile_MOC",
            "area_deg2": round(moc_area_deg2(moc_desi_all_s15), 2),
            "sky_fraction": round(moc_desi_all_s15.sky_fraction, 6),
            "role": "DESI DR1 ALL programs x strict",
        },
        {
            "region": "desi_dr1_hats_lonely_primary",
            "resolution": "Order-6_HATS_MOC",
            "area_deg2": round(moc_area_deg2(moc_desi_hats_p1), 2),
            "sky_fraction": round(moc_desi_hats_p1.sky_fraction, 6),
            "role": "LSDB HATS Order-6 cross-check (boundary overcount)",
        },
        {
            "region": "desi_dr1_hats_lonely_strict",
            "resolution": "Order-6_HATS_MOC",
            "area_deg2": round(moc_area_deg2(moc_desi_hats_s15), 2),
            "sky_fraction": round(moc_desi_hats_s15.sky_fraction, 6),
            "role": "LSDB HATS Order-6 strict cross-check",
        },
        {
            "region": "euclid_x_desi_bright_lonely_strict",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc_desi_s15), 2),
            "sky_fraction": round(moc_euc_desi_s15.sky_fraction, 6),
            "role": "Joint Euclid DR1 x DESI BRIGHT strict overlap",
        },
        {
            "region": "euclid_x_desi_bright_lonely_primary",
            "resolution": "Order-9_MOC",
            "area_deg2": round(moc_area_deg2(moc_euc_desi_p1), 2),
            "sky_fraction": round(moc_euc_desi_p1.sky_fraction, 6),
            "role": "Joint Euclid DR1 x DESI BRIGHT primary overlap",
        },
    ]

    mocs_out = {
        "euclid_strict": moc_euc_s15,
        "euclid_primary": moc_euc_p1,
        "desi_bright_primary": moc_desi_bright_p1,
        "desi_bright_strict": moc_desi_bright_s15,
    }
    return pd.DataFrame(rows), mocs_out


def evaluate_mc_3d_lonely_fraction(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    z_grid: np.ndarray,
    hosts_df: pd.DataFrame,
    *,
    dv_kms: float,
    r_tier_kpc: float,
    rvir_mult: float,
    h0: float = 70.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized Monte Carlo measurement of f_lonely_3D(z) and binomial 1-sigma error."""
    n_pts = len(ra_deg)
    ra_r = np.deg2rad(ra_deg)
    dec_r = np.deg2rad(dec_deg)
    p_xyz = np.column_stack(
        [np.cos(dec_r) * np.cos(ra_r), np.cos(dec_r) * np.sin(ra_r), np.sin(dec_r)]
    )

    h_ra = np.deg2rad(hosts_df["ra_deg"].to_numpy(dtype=float))
    h_dec = np.deg2rad(hosts_df["dec_deg"].to_numpy(dtype=float))
    h_xyz = np.column_stack(
        [np.cos(h_dec) * np.cos(h_ra), np.cos(h_dec) * np.sin(h_ra), np.sin(h_dec)]
    )
    h_z = hosts_df["z_host"].to_numpy(dtype=float)
    h_rvir = np.maximum(hosts_df["r_vir_kpc"].to_numpy(dtype=float), 50.0)
    r_excl_kpc = np.maximum(r_tier_kpc, rvir_mult * h_rvir)

    dz_tol = dv_kms / C_KMS
    f_vals = np.empty(len(z_grid), dtype=np.float64)
    f_errs = np.empty(len(z_grid), dtype=np.float64)

    for iz, z_val in enumerate(z_grid):
        m_z = np.abs(h_z - z_val) <= dz_tol
        if not np.any(m_z):
            f_vals[iz] = 1.0
            f_errs[iz] = 0.0
            continue
        d_ang_mpc = max((z_val * C_KMS / h0) / (1.0 + z_val), 1.0)
        sub_xyz = h_xyz[m_z]
        sub_cos_r = np.cos(np.minimum(r_excl_kpc[m_z] / (d_ang_mpc * 1000.0), math.pi - 1e-4))

        excluded = np.zeros(n_pts, dtype=bool)
        chunk = 400
        for i0 in range(0, len(sub_xyz), chunk):
            i1 = min(i0 + chunk, len(sub_xyz))
            dots = p_xyz @ sub_xyz[i0:i1].T
            excluded |= np.any(dots >= sub_cos_r[None, i0:i1], axis=1)
        f_iso = float(1.0 - np.mean(excluded))
        f_vals[iz] = f_iso
        f_errs[iz] = math.sqrt(max(f_iso * (1.0 - f_iso), 0.0) / n_pts)
    return f_vals, f_errs


def fetch_desi_completeness_patch_hosts(cache_pq: Path, h0: float = 70.0) -> pd.DataFrame:
    """Fetch DESI DR1 z <= 0.055 massive (M_r <= -19.5) galaxies in a clean 900 deg^2 NGC patch."""
    if cache_pq.exists():
        return pd.read_parquet(cache_pq)
    cache_pq.parent.mkdir(parents=True, exist_ok=True)
    # Clean high-latitude DESI NGC patch: RA in [150, 210] deg, Dec in [10, 30] deg (~1,130 deg^2)
    ra_min, ra_max, dec_min, dec_max = 150.0, 210.0, 10.0, 30.0
    logger.info(
        "Querying LSDB DESI DR1 zcat in clean NGC patch RA=[%.0f,%.0f], Dec=[%.0f,%.0f] "
        "for 2MRS completeness sensitivity...",
        ra_min,
        ra_max,
        dec_min,
        dec_max,
    )
    t0 = time.time()
    cat = lsdb.open_catalog(
        LSDB_HATS_URLS["desi_dr1_zcat"],
        columns=[
            "TARGETID",
            "TARGET_RA",
            "TARGET_DEC",
            "Z",
            "ZWARN",
            "SPECTYPE",
            "ZCAT_PRIMARY",
            "FLUX_R",
            "FLUX_G",
        ],
        search_filter=lsdb.BoxSearch(ra=(ra_min, ra_max), dec=(dec_min, dec_max)),
    )
    sub = cat.query("ZCAT_PRIMARY == True and ZWARN == 0 and Z > 0.001 and Z <= 0.055").compute()
    sub = sub[sub["SPECTYPE"].astype(str) == "GALAXY"].copy()
    z_arr = pd.to_numeric(sub["Z"], errors="coerce").to_numpy(dtype=float)
    fl_r = pd.to_numeric(sub["FLUX_R"], errors="coerce").to_numpy(dtype=float)
    fl_g = pd.to_numeric(sub["FLUX_G"], errors="coerce").to_numpy(dtype=float)
    d_mpc = np.maximum(z_arr * C_KMS / h0, 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        r_mag = np.where(fl_r > 0, 22.5 - 2.5 * np.log10(fl_r), np.nan)
        g_mag = np.where(fl_g > 0, 22.5 - 2.5 * np.log10(fl_g), np.nan)
    mr_abs = r_mag - 5.0 * np.log10(d_mpc) - 25.0
    gr = np.clip(np.where(np.isfinite(g_mag - r_mag), g_mag - r_mag, 0.65), 0.1, 1.1)
    # Bell+03 r-band Chabrier stellar mass: log(M/L_r) = -0.306 + 1.097*(g-r) - 0.09
    log_lr = 0.4 * (4.65 - mr_abs)
    log_mstar = log_lr + (-0.306 + 1.097 * gr - 0.09)
    r_vir_kpc = np.clip(220.0 * (10.0 ** ((log_mstar - 10.7) / 3.0)), 80.0, 1400.0)

    keep = np.isfinite(mr_abs) & ((mr_abs <= -19.5) | (log_mstar >= 9.7))
    out = pd.DataFrame(
        {
            "host_name": "DESI_" + sub["TARGETID"].astype(str).to_numpy()[keep],
            "host_source": "DESI_DR1",
            "ra_deg": sub["TARGET_RA"].to_numpy(dtype=float)[keep],
            "dec_deg": sub["TARGET_DEC"].to_numpy(dtype=float)[keep],
            "z_host": z_arr[keep],
            "mr_abs": mr_abs[keep],
            "log_mstar": log_mstar[keep],
            "r_vir_kpc": r_vir_kpc[keep],
        }
    )
    out.to_parquet(cache_pq, index=False)
    logger.info(
        "Saved %d DESI DR1 massive hosts (M_r <= -19.5 or logM* >= 9.7) in %.1fs.",
        len(out),
        time.time() - t0,
    )
    return out


def measure_2mrs_completeness_sensitivity(
    hosts_cat: pd.DataFrame,
    desi_patch_hosts: pd.DataFrame,
    z_grid: np.ndarray,
    *,
    rng: np.random.Generator,
    h0: float = 70.0,
) -> pd.DataFrame:
    """Measure 2MRS K_s <= 11.75 incompleteness impact using DESI M_r <= -19.5 + local host LF."""
    # Inner buffer [154, 206] x [13, 27] deg avoids patch boundary edge effects (>= 3 deg margin)
    n_pts = 15000
    ra_p = rng.uniform(154.0, 206.0, size=n_pts)
    sin_dec = rng.uniform(math.sin(math.radians(13.0)), math.sin(math.radians(27.0)), size=n_pts)
    dec_p = np.rad2deg(np.arcsin(sin_dec))

    # Subset 2MRS+Stage7B hosts to patch + 4 deg buffer
    h_buf = hosts_cat[
        hosts_cat["ra_deg"].between(148.0, 212.0) & hosts_cat["dec_deg"].between(8.0, 32.0)
    ].copy()
    # Combine 2MRS+Stage7B with DESI massive hosts (logM* >= 9.7)
    d_m97 = desi_patch_hosts[desi_patch_hosts["log_mstar"] >= 9.7].copy()
    d_mr195 = desi_patch_hosts[desi_patch_hosts["mr_abs"] <= -19.5].copy()
    h_plus_m97 = pd.concat(
        [
            h_buf[["ra_deg", "dec_deg", "z_host", "r_vir_kpc"]],
            d_m97[["ra_deg", "dec_deg", "z_host", "r_vir_kpc"]],
        ],
        ignore_index=True,
    )
    h_plus_mr195 = pd.concat(
        [
            h_buf[["ra_deg", "dec_deg", "z_host", "r_vir_kpc"]],
            d_mr195[["ra_deg", "dec_deg", "z_host", "r_vir_kpc"]],
        ],
        ignore_index=True,
    )

    f_cat_1000, _ = evaluate_mc_3d_lonely_fraction(
        ra_p, dec_p, z_grid, h_buf, dv_kms=1000.0, r_tier_kpc=500.0, rvir_mult=1.5, h0=h0
    )
    f_m97_1000, _ = evaluate_mc_3d_lonely_fraction(
        ra_p, dec_p, z_grid, h_plus_m97, dv_kms=1000.0, r_tier_kpc=500.0, rvir_mult=1.5, h0=h0
    )
    f_mr195_1000, _ = evaluate_mc_3d_lonely_fraction(
        ra_p, dec_p, z_grid, h_plus_mr195, dv_kms=1000.0, r_tier_kpc=500.0, rvir_mult=1.5, h0=h0
    )

    f_cat_4500, _ = evaluate_mc_3d_lonely_fraction(
        ra_p, dec_p, z_grid, h_buf, dv_kms=4500.0, r_tier_kpc=500.0, rvir_mult=1.5, h0=h0
    )
    f_m97_4500, _ = evaluate_mc_3d_lonely_fraction(
        ra_p, dec_p, z_grid, h_plus_m97, dv_kms=4500.0, r_tier_kpc=500.0, rvir_mult=1.5, h0=h0
    )
    f_mr195_4500, _ = evaluate_mc_3d_lonely_fraction(
        ra_p, dec_p, z_grid, h_plus_mr195, dv_kms=4500.0, r_tier_kpc=500.0, rvir_mult=1.5, h0=h0
    )

    # Also compute analytical 2MRS K_s = 11.75 stellar-mass completeness limit at each z
    d_mpc = np.maximum(z_grid * C_KMS / h0, 1.0)
    mk_lim = 11.75 - 5.0 * np.log10(d_mpc) - 25.0
    log_mstar_lim_2mrs = 0.4 * (3.28 - mk_lim) + math.log10(0.6)

    return pd.DataFrame(
        {
            "z": np.round(z_grid, 5),
            "d_mpc": np.round(d_mpc, 2),
            "twomrs_mk_lim": np.round(mk_lim, 2),
            "twomrs_log_mstar_lim": np.round(log_mstar_lim_2mrs, 2),
            "f_patch_2mrs_dv1000": np.round(f_cat_1000, 4),
            "f_patch_2mrs_plus_desi_m97_dv1000": np.round(f_m97_1000, 4),
            "f_patch_2mrs_plus_desi_mr195_dv1000": np.round(f_mr195_1000, 4),
            "ratio_true_over_cat_m97_dv1000": np.round(
                f_m97_1000 / np.maximum(f_cat_1000, 1e-6), 4
            ),
            "ratio_true_over_cat_mr195_dv1000": np.round(
                f_mr195_1000 / np.maximum(f_cat_1000, 1e-6), 4
            ),
            "f_patch_2mrs_dv4500": np.round(f_cat_4500, 4),
            "f_patch_2mrs_plus_desi_m97_dv4500": np.round(f_m97_4500, 4),
            "f_patch_2mrs_plus_desi_mr195_dv4500": np.round(f_mr195_4500, 4),
            "ratio_true_over_cat_m97_dv4500": np.round(
                f_m97_4500 / np.maximum(f_cat_4500, 1e-6), 4
            ),
            "ratio_true_over_cat_mr195_dv4500": np.round(
                f_mr195_4500 / np.maximum(f_cat_4500, 1e-6), 4
            ),
        }
    )


def make_fig01(vol_df: pd.DataFrame, sens_df: pd.DataFrame, areas_df: pd.DataFrame) -> Path:
    """Create publication-grade 2-panel figure of f_lonely_3D(z) and 2MRS completeness."""
    use_paper_style()
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN, 3.65), constrained_layout=True)

    z = vol_df["z"].to_numpy()
    # Panel (a): f_lonely_3D(z) across footprints and velocity windows
    ax = axes[0]
    ax.plot(
        z,
        vol_df["f_euclid_strict_tiera_dv4500"],
        color=PALETTE["vermilion"],
        lw=2.0,
        label=r"Track 2 Euclid ($|\Delta v|\le 4{,}500$, Tier A)",
    )
    ax.plot(
        z,
        vol_df["f_euclid_strict_tierab_dv4500"],
        color=PALETTE["vermilion"],
        lw=1.3,
        ls="--",
        label=r"Track 2 Euclid ($|\Delta v|\le 4{,}500$, Tier A+B)",
    )
    ax.plot(
        z,
        vol_df["f_euclid_strict_tiera_dv1000"],
        color=PALETTE["ochre"],
        lw=1.7,
        ls="-.",
        label=r"Euclid ($|\Delta v|\le 1{,}000$, Tier A)",
    )
    ax.plot(
        z,
        vol_df["f_desi_primary_tiera_dv1000"],
        color=PALETTE["blue"],
        lw=2.0,
        label=r"Track 1 DESI ($|\Delta v|\le 1{,}000$, Tier A)",
    )
    ax.axvline(40.0 * 70.0 / C_KMS, color=PALETTE["grey"], ls=":", lw=1.1)
    ax.text(
        40.0 * 70.0 / C_KMS + 0.0007,
        0.53,
        r"$40\,\mathrm{Mpc}$" + "\n(2-D mask)",
        fontsize=9.0,
        color="#566573",
        ha="left",
        va="center",
    )
    ax.set_xlim(0.002, 0.0355)
    ax.set_ylim(0.10, 1.04)
    ax.set_xlabel(r"Redshift $z$")
    ax.set_ylabel(r"3-D lonely volume fraction $f_{\mathrm{lonely,3D}}(z)$")
    ax.set_title(r"Monte Carlo 3-D Lonely Volume Fraction", fontsize=9.8, pad=5)
    ax.legend(frameon=False, fontsize=9.0, loc="lower right")
    add_panel_label(ax, "(a)", loc="upper left", pill=True)

    # Panel (b): 2MRS K_s <= 11.75 completeness sensitivity vs DESI M_r <= -19.5 / log M* >= 9.7
    ax = axes[1]
    zs = sens_df["z"].to_numpy()
    ax.plot(
        zs,
        sens_df["f_patch_2mrs_dv1000"],
        color=PALETTE["blue"],
        lw=1.8,
        label=r"2MRS+S7B only ($|\Delta v|\le 1{,}000$)",
    )
    ax.plot(
        zs,
        sens_df["f_patch_2mrs_plus_desi_m97_dv1000"],
        color=PALETTE["blue"],
        lw=1.5,
        ls="--",
        label=r"+ DESI $\log M_*\ge 9.7$ ($|\Delta v|\le 1{,}000$)",
    )
    ax.plot(
        zs,
        sens_df["f_patch_2mrs_dv4500"],
        color=PALETTE["vermilion"],
        lw=1.8,
        label=r"2MRS+S7B only ($|\Delta v|\le 4{,}500$)",
    )
    ax.plot(
        zs,
        sens_df["f_patch_2mrs_plus_desi_m97_dv4500"],
        color=PALETTE["vermilion"],
        lw=1.5,
        ls="--",
        label=r"+ DESI $\log M_*\ge 9.7$ ($|\Delta v|\le 4{,}500$)",
    )
    ax.fill_between(
        zs,
        sens_df["f_patch_2mrs_plus_desi_m97_dv4500"],
        sens_df["f_patch_2mrs_dv4500"],
        color=PALETTE["vermilion"],
        alpha=0.14,
    )
    ax.fill_between(
        zs,
        sens_df["f_patch_2mrs_plus_desi_m97_dv1000"],
        sens_df["f_patch_2mrs_dv1000"],
        color=PALETTE["blue"],
        alpha=0.12,
    )
    ax.set_xlim(0.002, 0.0355)
    ax.set_ylim(0.10, 1.04)
    ax.set_xlabel(r"Redshift $z$")
    ax.set_ylabel(r"Patch $f_{\mathrm{lonely,3D}}(z)$ (Tier A)")
    ax.set_title(r"2MRS $K_s\le 11.75$ Completeness Sensitivity", fontsize=9.8, pad=5)
    ax.legend(frameon=False, fontsize=9.0, loc="lower right")
    add_panel_label(ax, "(b)", loc="upper left", pill=True)

    # Suppress unused parameter lint cleanly while keeping signature informative
    _ = areas_df

    out_png = FIG_DIR / "fig01_s10ab_areas_and_3d_volume_fraction.png"
    save_png(fig, out_png, dpi=300)
    plt.close(fig)
    logger.info("Saved Stage 10A/10B figure to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    S10_DIR.mkdir(parents=True, exist_ok=True)

    cfg = yaml.safe_load(CFG_PATH.read_text(encoding="utf-8"))
    h0 = float(cfg["cosmology"]["h0_kms_mpc"])
    cosmo = FlatLambdaCDM(H0=h0, Om0=float(cfg["cosmology"]["omega_m"]))

    # Phase 10A: Exact sky areas
    areas_df, mocs = compute_exact_areas(cfg)
    areas_csv = REC_DIR / "s10a_exact_sky_areas.csv"
    areas_df.to_csv(areas_csv, index=False)

    # Phase 10B: Monte Carlo 3-D lonely volume filling fraction f_lonely_3D(z)
    hosts_all = pd.read_parquet(HOSTS_3D_PQ)
    min_logm = float(cfg["isolation_3d"]["min_host_log_mstar"])
    hosts = hosts_all[hosts_all["log_mstar"] >= min_logm].copy().reset_index(drop=True)
    logger.info("Loaded %d massive hosts (log M* >= %.1f) for 3-D MC.", len(hosts), min_logm)

    rng = np.random.default_rng(int(cfg["isolation_3d"]["mc_seed"]))
    n_mc = int(cfg["isolation_3d"]["mc_points_per_z_bin"])
    z_grid = np.linspace(
        float(cfg["ce_definition"]["z_min"]),
        float(cfg["ce_definition"]["z_max"]),
        int(cfg["isolation_3d"]["mc_z_bins"]),
    )

    ra_e_s, dec_e_s = sample_uniform_in_moc(mocs["euclid_strict"], n_mc, rng)
    ra_e_p, dec_e_p = sample_uniform_in_moc(mocs["euclid_primary"], n_mc, rng)
    ra_d_p, dec_d_p = sample_uniform_in_moc(mocs["desi_bright_primary"], n_mc, rng)

    t0 = time.time()
    f_es_a_4500, e_es_a_4500 = evaluate_mc_3d_lonely_fraction(
        ra_e_s, dec_e_s, z_grid, hosts, dv_kms=4500.0, r_tier_kpc=500.0, rvir_mult=1.5, h0=h0
    )
    f_es_ab_4500, _ = evaluate_mc_3d_lonely_fraction(
        ra_e_s, dec_e_s, z_grid, hosts, dv_kms=4500.0, r_tier_kpc=300.0, rvir_mult=1.0, h0=h0
    )
    f_es_a_1000, _ = evaluate_mc_3d_lonely_fraction(
        ra_e_s, dec_e_s, z_grid, hosts, dv_kms=1000.0, r_tier_kpc=500.0, rvir_mult=1.5, h0=h0
    )
    f_ep_a_4500, _ = evaluate_mc_3d_lonely_fraction(
        ra_e_p, dec_e_p, z_grid, hosts, dv_kms=4500.0, r_tier_kpc=500.0, rvir_mult=1.5, h0=h0
    )
    f_dp_a_1000, e_dp_a_1000 = evaluate_mc_3d_lonely_fraction(
        ra_d_p, dec_d_p, z_grid, hosts, dv_kms=1000.0, r_tier_kpc=500.0, rvir_mult=1.5, h0=h0
    )
    f_dp_ab_1000, _ = evaluate_mc_3d_lonely_fraction(
        ra_d_p, dec_d_p, z_grid, hosts, dv_kms=1000.0, r_tier_kpc=300.0, rvir_mult=1.0, h0=h0
    )
    logger.info("Completed 6 vectorized MC f_lonely_3D(z) curves in %.1fs.", time.time() - t0)

    # Comoving differential volume dV_c / (dz dOmega) in Mpc^3 sr^-1
    dv_dz_dsr = cosmo.differential_comoving_volume(z_grid).to_value(u.Mpc**3 / u.sr)
    d_lum_mpc = cosmo.luminosity_distance(z_grid).to_value(u.Mpc)
    d_ang_mpc = cosmo.angular_diameter_distance(z_grid).to_value(u.Mpc)

    vol_df = pd.DataFrame(
        {
            "z": np.round(z_grid, 5),
            "d_lum_mpc": np.round(d_lum_mpc, 2),
            "d_ang_mpc": np.round(d_ang_mpc, 2),
            "dv_dz_dsr_mpc3": np.round(dv_dz_dsr, 1),
            "f_euclid_strict_tiera_dv4500": np.round(f_es_a_4500, 4),
            "err_euclid_strict_tiera_dv4500": np.round(e_es_a_4500, 4),
            "f_euclid_strict_tierab_dv4500": np.round(f_es_ab_4500, 4),
            "f_euclid_strict_tiera_dv1000": np.round(f_es_a_1000, 4),
            "f_euclid_primary_tiera_dv4500": np.round(f_ep_a_4500, 4),
            "f_desi_primary_tiera_dv1000": np.round(f_dp_a_1000, 4),
            "err_desi_primary_tiera_dv1000": np.round(e_dp_a_1000, 4),
            "f_desi_primary_tierab_dv1000": np.round(f_dp_ab_1000, 4),
        }
    )
    vol_csv = REC_DIR / "s10b_lonely_3d_volume_fraction.csv"
    vol_df.to_csv(vol_csv, index=False)

    # Phase 10B-2: 2MRS completeness sensitivity via clean DESI DR1 patch
    desi_patch_pq = S10_DIR / "s10b_desi_patch_hosts_z0p05.parquet"
    desi_patch_hosts = fetch_desi_completeness_patch_hosts(desi_patch_pq, h0=h0)
    sens_df = measure_2mrs_completeness_sensitivity(hosts, desi_patch_hosts, z_grid, rng=rng, h0=h0)
    sens_csv = REC_DIR / "s10b_2mrs_completeness_sensitivity.csv"
    sens_df.to_csv(sens_csv, index=False)

    # Compute volume-weighted mean f_lonely_3D across z in [0.002, 0.035]
    w_vol = dv_dz_dsr
    f_bar_euc_4500 = float(np.trapezoid(f_es_a_4500 * w_vol, z_grid) / np.trapezoid(w_vol, z_grid))
    f_bar_euc_ab_4500 = float(
        np.trapezoid(f_es_ab_4500 * w_vol, z_grid) / np.trapezoid(w_vol, z_grid)
    )
    f_bar_euc_1000 = float(np.trapezoid(f_es_a_1000 * w_vol, z_grid) / np.trapezoid(w_vol, z_grid))
    f_bar_desi_1000 = float(np.trapezoid(f_dp_a_1000 * w_vol, z_grid) / np.trapezoid(w_vol, z_grid))
    r_bar_2mrs_4500 = float(
        np.trapezoid(sens_df["ratio_true_over_cat_m97_dv4500"].to_numpy() * w_vol, z_grid)
        / np.trapezoid(w_vol, z_grid)
    )
    r_bar_2mrs_1000 = float(
        np.trapezoid(sens_df["ratio_true_over_cat_m97_dv1000"].to_numpy() * w_vol, z_grid)
        / np.trapezoid(w_vol, z_grid)
    )
    v_full_sky_z35 = float(4.0 * math.pi * np.trapezoid(w_vol, z_grid))

    fig_path = make_fig01(vol_df, sens_df, areas_df)

    print("\n=== STAGE 10A EXACT SKY AREAS ===")
    print(areas_df.to_string(index=False))
    print(f"\nFull-sky comoving volume (z in [0.002, 0.035]): {v_full_sky_z35:,.0f} Mpc^3")
    print(
        f"Volume-weighted <f_lonely_3D>: "
        f"Euclid strict Tier A (dv<=4500) = {f_bar_euc_4500:.4f} | "
        f"Tier A+B (dv<=4500) = {f_bar_euc_ab_4500:.4f} | "
        f"Euclid strict Tier A (dv<=1000) = {f_bar_euc_1000:.4f} | "
        f"DESI primary Tier A (dv<=1000) = {f_bar_desi_1000:.4f}"
    )
    print(
        f"2MRS incompleteness volume-weighted ratio (2MRS+DESI logM*>=9.7 / 2MRS-only): "
        f"dv<=4500 = {r_bar_2mrs_4500:.4f} | dv<=1000 = {r_bar_2mrs_1000:.4f}"
    )
    print("\n=== STAGE 10B 3-D VOLUME FRACTION & 2MRS SENSITIVITY (SELECTED REDSHIFTS) ===")
    print(vol_df.iloc[::2].to_string(index=False))
    print("\n=== 2MRS COMPLETENESS SENSITIVITY TABLE ===")
    print(sens_df.iloc[::2].to_string(index=False))

    record_outputs(
        outputs=[areas_csv, vol_csv, sens_csv, desi_patch_pq, fig_path],
        inputs=[CFG_PATH, MASK_PQ, SWEEP_PQ, HOSTS_3D_PQ],
    )


if __name__ == "__main__":
    main()
