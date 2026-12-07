"""Local-volume massive-galaxy isolation physics and HEALPix sky-mask utilities (Stage 3).

Provides:
- Moster et al. (2013) $z = 0$ SHMR inversion ($M_* \\to M_{200} \\to R_{200}$),
- Parsers for local Kourkchi & Tully (2017) group/galaxy catalogs and VizieR CfA TSV downloads
  (HECATE ``J/MNRAS/506/1896/hecate`` and Harris 2010 MW globular clusters ``VII/202/catalog``),
- Fast vectorized HEALPix (``cdshealpix`` nested) bitmask construction and Legacy DR10.1 MOC
  intersection.
"""

from __future__ import annotations

import gzip
import math
from io import StringIO
from pathlib import Path
from typing import Any

import cdshealpix.nested as hp_nested
import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord

# Mask bit assignments for the Stage 3 HEALPix lonely-sky bitmask (uint16)
MASK_BIT_GALACTIC_PLANE = 1 << 0  # |b| < 25 deg
MASK_BIT_MAGELLANIC = 1 << 1  # LMC (15 deg), SMC (10 deg)
MASK_BIT_MW_GCS = 1 << 2  # Harris (2010) MW globular clusters
MASK_BIT_LOCAL_GROUP = 1 << 3  # M31, M33, and Local Group dwarfs
MASK_BIT_NEARBY_CLUSTERS = 1 << 4  # Virgo (12 deg), Fornax (5 deg), Cen A (5 deg)
MASK_BIT_GALAXY_HALOS = 1 << 5  # Massive galaxies (D <= D_buf, M* or L_Ks >= 0.1 MW)
MASK_BIT_KT_GROUPS = 1 << 6  # Kourkchi & Tully (2017) massive groups (log M_K >= 11.5)


def _moster2013_log_mstar(log_mh: np.ndarray) -> np.ndarray:
    """Moster et al. (2013) z=0 SHMR: log10(M_*/Msun) as a function of log10(M_h/Msun)."""
    log_m1 = 11.590
    n_norm = 0.0351
    beta = 1.376
    gamma = 0.608
    ratio = 10.0 ** (log_mh - log_m1)
    frac = 2.0 * n_norm / (ratio ** (-beta) + ratio**gamma)
    return log_mh + np.log10(frac)


# Precompute monotonic interpolation grid for Moster (2013) inversion over log M_h in [10.0, 15.0]
_LOG_MH_GRID = np.linspace(10.0, 15.0, 5001)
_LOG_MSTAR_GRID = _moster2013_log_mstar(_LOG_MH_GRID)


def stellar_mass_to_halo_r200_kpc(
    log_mstar: np.ndarray,
    h0_km_s_mpc: float = 70.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Invert Moster (2013) SHMR to estimate ``(log10_m200_msun, r200_kpc)``.

    Uses critical density $\\rho_{\\mathrm{crit}} = 3 H_0^2 / (8 \\pi G)$ and
    $R_{200} = (3 M_{200} / (4 \\pi \\cdot 200 \\rho_{\\mathrm{crit}}))^{1/3}$.
    At $M_* = 5\\times 10^{10}\\,M_\\odot$ (Milky Way), yields $\\log M_{200} \\approx 12.23$
    and $R_{200} \\approx 248\\,\\mathrm{kpc}$.
    """
    arr = np.asarray(log_mstar, dtype=np.float64)
    clipped = np.clip(arr, float(_LOG_MSTAR_GRID[0]), float(_LOG_MSTAR_GRID[-1]))
    log_m200 = np.where(np.isfinite(arr), np.interp(clipped, _LOG_MSTAR_GRID, _LOG_MH_GRID), np.nan)

    # Critical density in Msun / kpc^3: rho_c = 2.77536627e2 * h^2 Msun / kpc^3
    h = h0_km_s_mpc / 100.0
    rho_crit_msun_kpc3 = 277.536627 * (h**2)
    m200 = np.where(np.isfinite(log_m200), 10.0 ** np.clip(log_m200, 9.0, 15.5), np.nan)
    r200_kpc = np.where(
        np.isfinite(m200),
        (3.0 * m200 / (4.0 * math.pi * 200.0 * rho_crit_msun_kpc3)) ** (1.0 / 3.0),
        np.nan,
    )
    return log_m200, r200_kpc


def parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse a VizieR ``asu-tsv`` response into a clean pandas DataFrame."""
    data_lines = [line for line in text.splitlines() if not line.startswith("#") and line.strip()]
    if len(data_lines) < 4:
        return pd.DataFrame()
    header = [c.strip() for c in data_lines[0].split("\t")]
    # Skip unit line (index 1) and dashed separator line (index 2)
    body = "\n".join(data_lines[3:])
    df = pd.read_csv(
        StringIO(body),
        sep="\t",
        names=header,
        na_values=["", " ", "   ", "---"],
        skipinitialspace=True,
        low_memory=False,
    )
    for col in df.select_dtypes(include=["object"]).columns:
        df[col] = df[col].astype(str).str.strip().replace({"nan": ""})
    return df


def fetch_vizier_cfa_tsv(
    source: str,
    out_cols: str,
    extra_params: dict[str, Any] | None = None,
    timeout_sec: int = 90,
) -> pd.DataFrame:
    """Download a VizieR catalog table via the fast CfA mirror."""
    params: dict[str, Any] = {
        "-source": source,
        "-out": out_cols,
        "-out.max": "unlimited",
    }
    if extra_params:
        params.update(extra_params)
    resp = requests.get(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        params=params,
        timeout=timeout_sec,
    )
    resp.raise_for_status()
    return parse_vizier_tsv(resp.text)


def load_kourkchi_tully_2017(kt_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Parse Kourkchi & Tully (2017) fixed-width ``table2.dat.gz`` and ``table3.dat.gz``."""
    # Byte positions from ReadMe (0-indexed half-open slices)
    t2_specs = [
        (0, 7),
        (8, 15),
        (16, 19),
        (20, 28),
        (29, 37),
        (56, 61),
        (62, 67),
        (68, 72),
        (73, 77),
        (82, 87),
        (99, 104),
        (105, 110),
        (111, 117),
    ]
    t2_names = [
        "pgc1",
        "pgc1_assoc",
        "n_mem",
        "glon",
        "glat",
        "ksmag",
        "log_lk",
        "hrv",
        "vls",
        "dist_mpc",
        "r2t_mpc",
        "rg_mpc",
        "log_mk",
    ]
    with gzip.open(kt_dir / "table2.dat.gz", "rt", encoding="utf-8") as fh:
        groups = pd.read_fwf(fh, colspecs=t2_specs, names=t2_names)

    # Convert group Galactic (glon, glat) to ICRS (ra, dec)
    g_coord = SkyCoord(
        l=pd.to_numeric(groups["glon"], errors="coerce").to_numpy() * u.deg,
        b=pd.to_numeric(groups["glat"], errors="coerce").to_numpy() * u.deg,
        frame="galactic",
    ).icrs
    groups["ra_deg"] = g_coord.ra.deg
    groups["dec_deg"] = g_coord.dec.deg

    t3_specs = [
        (0, 7),
        (8, 36),
        (37, 45),
        (46, 54),
        (96, 101),
        (102, 107),
        (108, 113),
        (114, 118),
        (119, 123),
        (124, 130),
        (134, 141),
    ]
    t3_names = [
        "pgc",
        "name",
        "ra_deg",
        "dec_deg",
        "bmag",
        "ksmag",
        "log_lk",
        "hrv",
        "vls",
        "dist_mpc",
        "pgc1",
    ]
    with gzip.open(kt_dir / "table3.dat.gz", "rt", encoding="utf-8") as fh:
        galaxies = pd.read_fwf(fh, colspecs=t3_specs, names=t3_names)
    galaxies["name"] = galaxies["name"].fillna("").astype(str).str.strip()

    # Fill missing individual galaxy distances with group distance, then V_LS / 70 Hubble flow
    grp_dist = groups.set_index("pgc1")["dist_mpc"].to_dict()
    dist_g = pd.to_numeric(galaxies["dist_mpc"], errors="coerce")
    dist_from_grp = galaxies["pgc1"].map(grp_dist)
    vls = pd.to_numeric(galaxies["vls"], errors="coerce")
    dist_hubble = np.where(vls > 150.0, vls / 70.0, np.nan)
    galaxies["dist_best_mpc"] = dist_g.fillna(dist_from_grp).fillna(
        pd.Series(dist_hubble, index=galaxies.index)
    )
    return groups, galaxies


def mark_cones_on_healpix(
    mask_bits: np.ndarray,
    bit_value: int,
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    radius_deg: np.ndarray,
    order: int = 8,
) -> int:
    """Set ``bit_value`` on all nested HEALPix pixels overlapping the specified sky cones."""
    ra_arr = np.asarray(ra_deg, dtype=np.float64)
    dec_arr = np.asarray(dec_deg, dtype=np.float64)
    rad_arr = np.asarray(radius_deg, dtype=np.float64)
    before = int((mask_bits & bit_value != 0).sum())
    for ra_i, dec_i, r_i in zip(ra_arr, dec_arr, rad_arr, strict=True):
        if not (np.isfinite(ra_i) and np.isfinite(dec_i) and np.isfinite(r_i) and r_i > 0):
            continue
        ipix, _, _ = hp_nested.cone_search(
            lon=ra_i * u.deg,
            lat=dec_i * u.deg,
            radius=r_i * u.deg,
            depth=order,
            flat=True,
        )
        if len(ipix):
            mask_bits[ipix] |= bit_value
    after = int((mask_bits & bit_value != 0).sum())
    return after - before
