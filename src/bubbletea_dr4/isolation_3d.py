"""Stage 9 3-D Host-Isolation Engine for Lonely M32-Like Compact Ellipticals (z <= 0.05).

Combines:
  1. Cleaned Stage 7B local host atlas (D <= 50 Mpc, removing rare HECATE dwarf M* outliers),
  2. All-sky 2MASS Redshift Survey (2MRS; Huchra et al. 2012, K_s <= 11.75, complete for
     massive galaxies out to z ~ 0.04-0.05),
and evaluates exact projected physical separation R_proj (kpc) and line-of-sight velocity /
photo-z consistency against every brighter/more-massive galaxy (M_K <= -21.5 or brighter by
>= 1.0 mag) within 1.5 Mpc projected.

Isolation tiers (following Chilingarian & Zolotukhin 2015 and Kim et al. 2020):
  - ``TierA_Strictly_Isolated``: no massive host within 500 kpc projected at matching z
  - ``TierB_Loose_Field``: nearest massive host in 300-500 kpc projected (runaway/flyby regime)
  - ``Bound_Satellite_or_Cluster``: massive host within < 300 kpc projected at matching z
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord

C_KMS = 299792.458
H0_DEFAULT = 70.0


def clean_stage7b_hecate_outliers(hosts: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Identify and remove egregious HECATE dwarf-galaxy M* overestimates from Stage 7B.

    Flags galaxies where ``log_mstar >= 10.5`` is physically inconsistent with either:
      - missing 2MASS K_s photometry AND tiny optical radius ``r_opt_kpc < 3.5 kpc``, or
      - a >0.75 dex excess of ``log_mstar`` above 2MASS ``log_lk`` (M*/L_K > 5.6),
      - or ``Irregular_Dwarf`` / ``Unknown`` morphology with ``log_mstar >= 10.8`` and no K_s.
    """
    df = hosts.copy()
    r_opt_kpc = (
        df["r_opt_arcmin"].to_numpy(dtype=float)
        * (np.pi / 10800.0)
        * (df["dist_mpc"].to_numpy(dtype=float) * 1000.0)
    )
    df["r_opt_kpc"] = r_opt_kpc

    no_k = df["kmag"].isna()
    tiny_high_m = no_k & (df["log_mstar"] >= 10.5) & (df["r_opt_kpc"] < 3.5)
    huge_ml = df["log_lk"].notna() & ((df["log_mstar"] - df["log_lk"]) > 0.75)
    dwarf_no_k = (
        no_k
        & (df["log_mstar"] >= 10.8)
        & df["morph_class"].astype(str).isin(["Irregular_Dwarf", "Unknown"])
    )
    bad = tiny_high_m | huge_ml | dwarf_no_k
    return df[~bad].copy().reset_index(drop=True), df[bad].copy().reset_index(drop=True)


def build_unified_3d_host_catalog(
    s7b_clean: pd.DataFrame,
    twomrs: pd.DataFrame,
    *,
    h0: float = H0_DEFAULT,
    max_z: float = 0.065,
    max_mk_host: float = -21.0,
) -> pd.DataFrame:
    """Merge cleaned Stage 7B (D <= 50 Mpc) and 2MRS (z <= max_z) into one 3-D host table."""
    # 1. Stage 7B hosts (massive enough to host/strip a cE: log_mstar >= 9.5 or m_k <= -21.0)
    s7 = s7b_clean[(s7b_clean["log_mstar"] >= 9.5) | (s7b_clean["m_k_abs"] <= max_mk_host)].copy()
    s7_out = pd.DataFrame(
        {
            "host_name": s7["name"].astype(str),
            "host_source": "Stage7B_Clean",
            "ra_deg": s7["ra_deg"].to_numpy(dtype=float),
            "dec_deg": s7["dec_deg"].to_numpy(dtype=float),
            "dist_mpc": s7["dist_mpc"].to_numpy(dtype=float),
            "z_host": np.where(
                s7["hrv_kms"].notna() & (s7["hrv_kms"] > -500.0),
                s7["hrv_kms"].to_numpy(dtype=float) / C_KMS,
                s7["dist_mpc"].to_numpy(dtype=float) * h0 / C_KMS,
            ),
            "m_k_abs": s7["m_k_abs"].to_numpy(dtype=float),
            "log_mstar": s7["log_mstar"].to_numpy(dtype=float),
            "r_vir_kpc": s7["r_vir_kpc"].to_numpy(dtype=float),
        }
    )

    # 2. 2MRS galaxies up to max_z with valid redshift & K_s
    tm = twomrs.copy()
    z_tm = pd.to_numeric(tm["cz"], errors="coerce").to_numpy(dtype=float) / C_KMS
    kmag = pd.to_numeric(tm["k_mag"], errors="coerce").to_numpy(dtype=float)
    ok = np.isfinite(z_tm) & (z_tm > 0.0005) & (z_tm <= max_z) & np.isfinite(kmag)
    tm = tm[ok].copy().reset_index(drop=True)
    z_ok = z_tm[ok]
    k_ok = kmag[ok]
    d_mpc = np.maximum(z_ok * C_KMS / h0, 1.0)
    mk_abs = k_ok - 5.0 * np.log10(d_mpc) - 25.0
    # Empirical K-band stellar mass (M*/L_K ~ 0.6 Msun/Lsun, M_K,sun = 3.28)
    log_lk = 0.4 * (3.28 - mk_abs)
    log_mstar = log_lk + np.log10(0.6)
    # Approximate R_vir scaling for massive 2MRS hosts
    r_vir_kpc = np.clip(220.0 * (10.0 ** ((log_mstar - 10.7) / 3.0)), 80.0, 1400.0)

    keep_m = mk_abs <= max_mk_host
    tm_out = pd.DataFrame(
        {
            "host_name": ("2MRS " + tm["id"].astype(str).str.strip()).to_numpy()[keep_m],
            "host_source": "2MRS",
            "ra_deg": pd.to_numeric(tm["ra_deg"], errors="coerce").to_numpy(dtype=float)[keep_m],
            "dec_deg": pd.to_numeric(tm["dec_deg"], errors="coerce").to_numpy(dtype=float)[keep_m],
            "dist_mpc": d_mpc[keep_m],
            "z_host": z_ok[keep_m],
            "m_k_abs": mk_abs[keep_m],
            "log_mstar": log_mstar[keep_m],
            "r_vir_kpc": r_vir_kpc[keep_m],
        }
    )

    # Deduplicate 2MRS entries already present in Stage 7B (within 25")
    if len(s7_out) > 0 and len(tm_out) > 0:
        c_s7 = SkyCoord(s7_out["ra_deg"].to_numpy() * u.deg, s7_out["dec_deg"].to_numpy() * u.deg)
        c_tm = SkyCoord(tm_out["ra_deg"].to_numpy() * u.deg, tm_out["dec_deg"].to_numpy() * u.deg)
        _, sep, _ = c_tm.match_to_catalog_sky(c_s7)
        tm_out = tm_out[sep.arcsec > 25.0].copy()

    unified = pd.concat([s7_out, tm_out], ignore_index=True)
    unified = unified.dropna(subset=["ra_deg", "dec_deg", "z_host"]).reset_index(drop=True)
    return unified


def evaluate_3d_isolation(
    targets: pd.DataFrame,
    hosts_3d: pd.DataFrame,
    *,
    ra_col: str = "ra",
    dec_col: str = "dec",
    z_col: str = "z_use",
    z_err_col: str | None = None,
    dv_kms: float = 1000.0,
    self_match_arcsec: float = 8.0,
    r_tier_a_kpc: float = 500.0,
    r_tier_b_kpc: float = 300.0,
    max_search_mpc: float = 2.0,
    min_host_log_mstar: float = 9.7,
    h0: float = H0_DEFAULT,
) -> pd.DataFrame:
    """Compute exact 3-D projected separation and isolation tier for every candidate.

    For each target at redshift ``z`` (distance ``D_A = D_L / (1+z)^2`` approximated closely by
    ``c*z/H0`` at ``z <= 0.05``):
      - Selects all hosts with ``log_mstar >= min_host_log_mstar`` matching the redshift window
        ``|z_host - z| <= max(dv_kms / c, 2.0 * z_err)``, excluding self-matches within
        ``self_match_arcsec``.
      - Computes projected separation ``R_proj = theta_rad * D_A * 1000 kpc`` and counts hosts
        within 300 kpc, 500 kpc, and 1,000 kpc.
      - Classifies as ``TierA_Strictly_Isolated`` (``R_min >= r_tier_a_kpc``),
        ``TierB_Loose_Field`` (``r_tier_b_kpc <= R_min < r_tier_a_kpc``), or
        ``Bound_Satellite_or_Cluster`` (``R_min < r_tier_b_kpc``).
    """
    h_use = hosts_3d[hosts_3d["log_mstar"] >= min_host_log_mstar].reset_index(drop=True)
    h_ra = np.deg2rad(h_use["ra_deg"].to_numpy(dtype=float))
    h_dec = np.deg2rad(h_use["dec_deg"].to_numpy(dtype=float))
    h_cos_dec = np.cos(h_dec)
    h_x = h_cos_dec * np.cos(h_ra)
    h_y = h_cos_dec * np.sin(h_ra)
    h_z_vec = np.sin(h_dec)
    h_z = h_use["z_host"].to_numpy(dtype=float)
    h_names = h_use["host_name"].astype(str).to_numpy()
    h_logm = h_use["log_mstar"].to_numpy(dtype=float)
    h_rvir = h_use["r_vir_kpc"].to_numpy(dtype=float)

    rows: list[dict[str, Any]] = []
    for _idx, r in targets.iterrows():
        ra_r = float(np.deg2rad(r[ra_col]))
        dec_r = float(np.deg2rad(r[dec_col]))
        z_t = float(r[z_col]) if pd.notna(r.get(z_col)) else np.nan
        z_err = float(r[z_err_col]) if (z_err_col and pd.notna(r.get(z_err_col))) else 0.0

        if not np.isfinite(z_t) or z_t <= 0.0:
            rows.append(
                {
                    "iso3d_nearest_host": "",
                    "iso3d_nearest_log_mstar": np.nan,
                    "iso3d_nearest_rproj_kpc": np.nan,
                    "iso3d_nearest_rvir_ratio": np.nan,
                    "iso3d_nearest_dv_kms": np.nan,
                    "iso3d_n_hosts_300kpc": 0,
                    "iso3d_n_hosts_500kpc": 0,
                    "iso3d_n_hosts_1000kpc": 0,
                    "iso3d_tier": "Unknown_NoRedshift",
                }
            )
            continue

        d_mpc = max((z_t * C_KMS / h0) / (1.0 + z_t), 1.0)
        dz_tol = max(dv_kms / C_KMS, 2.0 * max(z_err, 0.0))
        m_z = np.abs(h_z - z_t) <= dz_tol

        if not np.any(m_z):
            rows.append(
                {
                    "iso3d_nearest_host": "None_within_dz",
                    "iso3d_nearest_log_mstar": np.nan,
                    "iso3d_nearest_rproj_kpc": 9999.0,
                    "iso3d_nearest_rvir_ratio": 99.0,
                    "iso3d_nearest_dv_kms": np.nan,
                    "iso3d_n_hosts_300kpc": 0,
                    "iso3d_n_hosts_500kpc": 0,
                    "iso3d_n_hosts_1000kpc": 0,
                    "iso3d_tier": "TierA_Strictly_Isolated",
                }
            )
            continue

        tx = np.cos(dec_r) * np.cos(ra_r)
        ty = np.cos(dec_r) * np.sin(ra_r)
        tz = np.sin(dec_r)
        dots = np.clip(h_x[m_z] * tx + h_y[m_z] * ty + h_z_vec[m_z] * tz, -1.0, 1.0)
        sep_rad = np.arccos(dots)
        sep_arcsec = sep_rad * 206264.806247
        rproj_kpc = sep_rad * d_mpc * 1000.0

        # Exclude self-match if the candidate itself is listed in 2MRS/Stage 7B
        not_self = sep_arcsec > self_match_arcsec
        if not np.any(not_self):
            rows.append(
                {
                    "iso3d_nearest_host": "None_non_self",
                    "iso3d_nearest_log_mstar": np.nan,
                    "iso3d_nearest_rproj_kpc": 9999.0,
                    "iso3d_nearest_rvir_ratio": 99.0,
                    "iso3d_nearest_dv_kms": np.nan,
                    "iso3d_n_hosts_300kpc": 0,
                    "iso3d_n_hosts_500kpc": 0,
                    "iso3d_n_hosts_1000kpc": 0,
                    "iso3d_tier": "TierA_Strictly_Isolated",
                }
            )
            continue

        rproj_v = rproj_kpc[not_self]
        names_v = h_names[m_z][not_self]
        logm_v = h_logm[m_z][not_self]
        rvir_v = h_rvir[m_z][not_self]
        dv_v = (h_z[m_z][not_self] - z_t) * C_KMS

        imin = int(np.argmin(rproj_v))
        rmin = float(rproj_v[imin])
        rvir_rat = rmin / max(float(rvir_v[imin]), 50.0)
        n300 = int(np.sum(rproj_v < r_tier_b_kpc))
        n500 = int(np.sum(rproj_v < r_tier_a_kpc))
        n1000 = int(np.sum(rproj_v < 1000.0))

        if rmin >= r_tier_a_kpc and rvir_rat >= 1.5:
            tier = "TierA_Strictly_Isolated"
        elif rmin >= r_tier_b_kpc and rvir_rat >= 1.0:
            tier = "TierB_Loose_Field"
        else:
            tier = "Bound_Satellite_or_Cluster"

        rows.append(
            {
                "iso3d_nearest_host": str(names_v[imin]),
                "iso3d_nearest_log_mstar": round(float(logm_v[imin]), 2),
                "iso3d_nearest_rproj_kpc": round(min(rmin, max_search_mpc * 5000.0), 1),
                "iso3d_nearest_rvir_ratio": round(rvir_rat, 2),
                "iso3d_nearest_dv_kms": round(float(dv_v[imin]), 1),
                "iso3d_n_hosts_300kpc": n300,
                "iso3d_n_hosts_500kpc": n500,
                "iso3d_n_hosts_1000kpc": n1000,
                "iso3d_tier": tier,
            }
        )

    return pd.DataFrame(rows, index=targets.index)
