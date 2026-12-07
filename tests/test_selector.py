"""Unit tests for the first-principles Gaia DR4 + Legacy/unWISE UCD selector."""

from __future__ import annotations

import numpy as np
import pandas as pd

from bubbletea_dr4.config import CONFIG_DIR
from bubbletea_dr4.selector import evaluate_selector_layers, load_selector_config


def _base_ucd_row() -> dict[str, object]:
    return {
        "g_mag_v35": 20.1,
        "bp_rp_v35": 1.25,
        "unreliable_g_photometry": False,
        "astrometric_gof_al": 14.5,
        "astrometric_excess_noise": 5.2,
        "flux_excess_delta": 1.55,
        "is_nss_any": False,
        "astro_zero_sig": 1.4,
        "pm_zero_sig": 1.2,
        "abs_parallax_sig": 0.6,
        "sea_power_ratio": 2.05,
        "sea_env_flag": 2.0,
        "phot_g_corr_exf": 0.30,
        "phot_g_corr_ipd": -0.10,
        "ls_sep_arcsec": 0.12,
        "ls_maskbits": 0,
        "ls_shape_r": 0.22,
        "ls_g_minus_r": 0.62,
        "ls_g_minus_z": 1.02,
        "ls_z_minus_w1_ab": -0.85,
        "ls_w1_minus_w2_vega": -0.05,
        "ls_w2_snr": 5.0,
    }


def test_selector_physical_cases() -> None:
    """Verify canonical UCD passes while stars, NSS, QSOs, and big galaxies fail."""
    cfg = load_selector_config(CONFIG_DIR / "runs" / "s02_selector" / "selector_v1.yaml")

    ucd_6p = _base_ucd_row()

    ucd_2p_no_sea = _base_ucd_row()
    ucd_2p_no_sea["astro_zero_sig"] = np.nan
    ucd_2p_no_sea["pm_zero_sig"] = np.nan
    ucd_2p_no_sea["abs_parallax_sig"] = np.nan
    ucd_2p_no_sea["sea_power_ratio"] = np.nan
    ucd_2p_no_sea["sea_env_flag"] = np.nan
    ucd_2p_no_sea["ls_w2_snr"] = 1.2
    ucd_2p_no_sea["ls_w1_minus_w2_vega"] = 0.95  # noisy faint W2 must NOT veto

    moving_star = _base_ucd_row()
    moving_star["astro_zero_sig"] = 18.0
    moving_star["pm_zero_sig"] = 18.0

    nss_binary = _base_ucd_row()
    nss_binary["is_nss_any"] = True

    qso = _base_ucd_row()
    qso["ls_z_minus_w1_ab"] = 0.65
    qso["ls_w1_minus_w2_vega"] = 1.05
    qso["ls_w2_snr"] = 25.0

    big_galaxy = _base_ucd_row()
    big_galaxy["flux_excess_delta"] = 18.5
    big_galaxy["phot_g_corr_exf"] = 0.94
    big_galaxy["ls_shape_r"] = 1.45

    nearby_ucd = _base_ucd_row()
    nearby_ucd["g_mag_v35"] = 18.4
    nearby_ucd["flux_excess_delta"] = 10.2
    nearby_ucd["phot_g_corr_exf"] = 0.92
    nearby_ucd["ls_z_minus_w1_ab"] = -0.95
    nearby_ucd["ls_w1_minus_w2_vega"] = 0.85
    nearby_ucd["ls_w2_snr"] = 8.0

    df = pd.DataFrame([ucd_6p, ucd_2p_no_sea, moving_star, nss_binary, qso, big_galaxy, nearby_ucd])
    res = evaluate_selector_layers(df, cfg)

    assert bool(res.loc[0, "pass_option_d"]) is True
    assert bool(res.loc[1, "pass_option_d"]) is True
    assert bool(res.loc[1, "pass_option_b_strict"]) is False
    assert bool(res.loc[2, "pass_option_a"]) is False
    assert bool(res.loc[3, "pass_option_a"]) is False
    assert bool(res.loc[4, "pass_option_d"]) is False
    assert bool(res.loc[5, "pass_option_a"]) is False
    assert bool(res.loc[5, "pass_l1c_spurious"]) is False
    assert bool(res.loc[5, "pass_l3_compact"]) is False
    assert bool(res.loc[6, "pass_option_c"]) is False
    assert bool(res.loc[6, "pass_option_d"]) is True
