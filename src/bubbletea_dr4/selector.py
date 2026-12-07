"""First-principles layered Gaia DR4 + Legacy Survey DR10.1 (+ unWISE) UCD selector.

All thresholds are parameterized via YAML (see ``config/runs/s02_selector/selector_v1.yaml``)
and grounded in Gaia DR4 window/LSF physics and local ($z \\approx 0$) old-stellar-population
SEDs rather than black-box ML on biased literature catalogs.

Nested selector options supported for Stage 2 ablation:
- ``option_a``: L0 + core Gaia DR4 astrometry/flux-excess extension + zero-loss DR4 NSS/motion veto.
- ``option_b``: ``option_a`` + null-safe DR4 SEAPipe ``sea_power_ratio`` compact-extension corridor.
- ``option_b_strict``: ``option_a`` + hard ``sea_env_flag in {2, 3}`` (ablation diagnostic).
- ``option_c``: ``option_b`` + null-safe DR4 ``spurious_signal`` scan-angle galaxy ceiling.
- ``option_d``: ``option_c`` + Legacy DR10.1/unWISE morphology, optical SSP, and mid-IR gate.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import yaml


def _num(df: pd.DataFrame, col: str) -> np.ndarray:
    """Safely extract a float64 numpy array of length ``len(df)`` (NaN if column absent)."""
    if col not in df.columns:
        return np.full(len(df), np.nan, dtype=np.float64)
    return pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=np.float64, na_value=np.nan)


def _bool(df: pd.DataFrame, col: str, default: bool = False) -> np.ndarray:
    """Safely extract a boolean numpy array of length ``len(df)``."""
    if col not in df.columns:
        return np.full(len(df), default, dtype=bool)
    return df[col].fillna(default).astype(bool).to_numpy(dtype=bool)


def load_selector_config(path: Path) -> dict[str, Any]:
    """Load selector YAML configuration."""
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def evaluate_selector_layers(
    df: pd.DataFrame,
    cfg: dict[str, Any],
) -> pd.DataFrame:
    """Compute boolean diagnostic masks for every physical layer and Options A–D.

    Returns a DataFrame indexed identically to ``df`` containing layer flags and
    nested option pass booleans.
    """
    n = len(df)
    out = pd.DataFrame(index=df.index)

    l0_cfg = cfg["l0_photometry"]
    l1_cfg = cfg["l1_gaia_extension"]
    l2_cfg = cfg["l2_non_star_nss"]
    sea_cfg = cfg["l1b_seapipe"]
    spur_cfg = cfg["l1c_spurious_signal"]
    l3_cfg = cfg["l3_legacy_wise"]

    # --- Layer L0: Photometric range & reliable G photometry ---
    g_mag = _num(df, "g_mag_v35")
    bp_rp = _num(df, "bp_rp_v35")
    unrel_g = _bool(df, "unreliable_g_photometry", default=False)
    pass_l0 = (
        np.isfinite(g_mag)
        & (g_mag >= float(l0_cfg["g_mag_min"]))
        & (g_mag <= float(l0_cfg["g_mag_max"]))
        & (~unrel_g)
        & np.isfinite(bp_rp)
        & (bp_rp >= float(l0_cfg["bp_rp_min"]))
        & (bp_rp <= float(l0_cfg["bp_rp_max"]))
    )

    # --- Layer L1: Core Gaia DR4 extension (AL PSF departure + BP/RP-vs-G aperture excess) ---
    gof_al = _num(df, "astrometric_gof_al")
    aen = _num(df, "astrometric_excess_noise")
    d_exf = _num(df, "flux_excess_delta")

    pass_l1_astro_ext = (np.isfinite(gof_al) & (gof_al >= float(l1_cfg["gof_al_min"]))) | (
        np.isfinite(aen) & (aen >= float(l1_cfg["aen_mas_min"]))
    )
    pass_l1_exf_floor = np.isfinite(d_exf) & (d_exf >= float(l1_cfg["flux_excess_delta_min"]))
    pass_l1_exf_ceil = np.isfinite(d_exf) & (d_exf <= float(l1_cfg["flux_excess_delta_max"]))
    pass_l1 = pass_l1_astro_ext & pass_l1_exf_floor & pass_l1_exf_ceil

    # --- Layer L2: Zero-loss DR4 NSS veto + structure-aware zero-motion consistency ---
    is_nss = _bool(df, "is_nss_any", default=False)
    astro_sig = _num(df, "astro_zero_sig")
    pm_sig = _num(df, "pm_zero_sig")
    plx_sig = _num(df, "abs_parallax_sig")
    # 2p sources (where astro_zero_sig is NaN) remain eligible to avoid DR3 2p missingness bias
    has_6p_motion = np.isfinite(astro_sig)
    pass_zero_motion = (~has_6p_motion) | (
        (astro_sig <= float(l2_cfg["astro_zero_sig_max"]))
        & (np.isnan(pm_sig) | (pm_sig <= float(l2_cfg["pm_zero_sig_max"])))
        & (np.isnan(plx_sig) | (plx_sig <= float(l2_cfg["parallax_sig_max"])))
    )
    pass_l2 = (~is_nss) & pass_zero_motion

    # --- Layer L1b: New Gaia DR4 SEAPipe (null-safe corridor + strict ablation flag) ---
    sea_pr = _num(df, "sea_power_ratio")
    sea_flag = _num(df, "sea_env_flag")
    has_sea_pr = np.isfinite(sea_pr)
    pass_sea_corridor = (~has_sea_pr) | (
        (sea_pr >= float(sea_cfg["sea_power_ratio_min"]))
        & (sea_pr <= float(sea_cfg["sea_power_ratio_max"]))
    )
    pass_sea_strict = np.isin(sea_flag, [2.0, 3.0])

    # --- Layer L1c: New Gaia DR4 spurious_signal scan-angle modulation ceiling (null-safe) ---
    corr_exf = _num(df, "phot_g_corr_exf")
    corr_ipd = _num(df, "phot_g_corr_ipd")
    pass_spurious = (
        np.isnan(corr_exf) | (np.abs(corr_exf) <= float(spur_cfg["abs_phot_g_corr_exf_max"]))
    ) & (np.isnan(corr_ipd) | (np.abs(corr_ipd) <= float(spur_cfg["abs_phot_g_corr_ipd_max"])))

    # --- Layer L3: Legacy Survey DR10.1 + forced unWISE morphology & old-SSP SED gate ---
    ls_sep = _num(df, "ls_sep_arcsec")
    ls_has_match = np.isfinite(ls_sep) & (ls_sep <= float(l3_cfg["legacy_sep_max_arcsec"]))

    maskbits = np.nan_to_num(_num(df, "ls_maskbits"), nan=0.0).astype(np.int64)
    bad_mask = int(l3_cfg["forbidden_maskbits_bitmask"])
    pass_ls_mask = (maskbits & bad_mask) == 0

    shape_r = _num(df, "ls_shape_r")
    pass_ls_compact = np.isnan(shape_r) | (shape_r <= float(l3_cfg["shape_r_max_arcsec"]))

    g_r = _num(df, "ls_g_minus_r")
    g_z = _num(df, "ls_g_minus_z")
    z_w1 = _num(df, "ls_z_minus_w1_ab")
    w1_w2 = _num(df, "ls_w1_minus_w2_vega")
    w2_snr = _num(df, "ls_w2_snr")

    # Optical SSP colors: require finite g-r (91% UCD cov); g-z checked when finite
    pass_ls_opt_color = (
        np.isfinite(g_r)
        & (g_r >= float(l3_cfg["g_minus_r_min"]))
        & (g_r <= float(l3_cfg["g_minus_r_max"]))
        & (
            np.isnan(g_z)
            | ((g_z >= float(l3_cfg["g_minus_z_min"])) & (g_z <= float(l3_cfg["g_minus_z_max"])))
        )
    )

    # Mid-IR AGN & z>0.01 background galaxy rejection (null-safe on W1/W2 SNR)
    # A physical hot-dust AGN cannot have a pure old-stellar z-W1 < -0.50 color;
    # conditioning W1-W2 > 0.50 on (z-W1 missing or > -0.50) avoids 6.5" W2 host-light blends.
    pass_wise_z_w1 = np.isnan(z_w1) | (z_w1 <= float(l3_cfg["z_minus_w1_ab_max"]))
    z_w1_not_pure_stellar = np.isnan(z_w1) | (
        z_w1 > float(l3_cfg["z_minus_w1_stellar_override_max"])
    )
    has_solid_w2 = (
        np.isfinite(w1_w2)
        & np.isfinite(w2_snr)
        & (w2_snr >= float(l3_cfg["w2_snr_min_for_agn_veto"]))
        & z_w1_not_pure_stellar
    )
    pass_wise_agn = (~has_solid_w2) | (w1_w2 <= float(l3_cfg["w1_minus_w2_vega_max"]))

    pass_l3 = (
        ls_has_match
        & pass_ls_mask
        & pass_ls_compact
        & pass_ls_opt_color
        & pass_wise_z_w1
        & pass_wise_agn
    )

    # Store atomic diagnostics
    out["pass_l0"] = pass_l0
    out["pass_l1_astro_ext"] = pass_l1_astro_ext
    out["pass_l1_exf_floor"] = pass_l1_exf_floor
    out["pass_l1_exf_ceil"] = pass_l1_exf_ceil
    out["pass_l1"] = pass_l1
    out["pass_l2_non_nss"] = ~is_nss
    out["pass_l2_zero_motion"] = pass_zero_motion
    out["pass_l2"] = pass_l2
    out["pass_l1b_sea_corridor"] = pass_sea_corridor
    out["pass_l1b_sea_strict"] = pass_sea_strict
    out["pass_l1c_spurious"] = pass_spurious
    out["pass_l3_match"] = ls_has_match
    out["pass_l3_maskbits"] = pass_ls_mask
    out["pass_l3_compact"] = pass_ls_compact
    out["pass_l3_opt_color"] = pass_ls_opt_color
    out["pass_l3_wise_z_w1"] = pass_wise_z_w1
    out["pass_l3_wise_agn"] = pass_wise_agn
    out["pass_l3"] = pass_l3

    # Nested selector options A–D
    # Option C adds spurious_signal for Gaia-only searches (outside Legacy DR10.1),
    # whereas Option D combines Option B (DR4 core + NSS + SEAPipe) with Legacy/unWISE L3
    # so nearby large-theta_e UCDs (e.g., Cen A at 3.8 Mpc) are NOT clipped by scan-angle cuts.
    opt_a = pass_l0 & pass_l1 & pass_l2
    opt_b = opt_a & pass_sea_corridor
    opt_b_strict = opt_a & pass_sea_strict
    opt_c = opt_b & pass_spurious
    opt_d = opt_b & pass_l3

    out["pass_option_a"] = opt_a
    out["pass_option_b"] = opt_b
    out["pass_option_b_strict"] = opt_b_strict
    out["pass_option_c"] = opt_c
    out["pass_option_d"] = opt_d
    assert len(out) == n
    return out
