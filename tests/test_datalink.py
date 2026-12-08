"""Unit tests for Gaia DR4 DataLink EPOCH_ASTROMETRY static-extension vs. PM model fits."""

from __future__ import annotations

import numpy as np
import pandas as pd

from bubbletea_dr4.datalink import fit_epoch_astrometry_models


def test_epoch_astrometry_separates_static_ucd_from_moving_star() -> None:
    """Verify M2 (scan-angle) wins for a static extended UCD while M1/M3 catches a moving star."""
    rng = np.random.default_rng(7)
    n = 180
    dt = rng.uniform(-2.6, 2.6, n)
    psi_deg = rng.uniform(0.0, 360.0, n)
    psi = np.radians(psi_deg)
    fplx = np.sin(2.0 * np.pi * dt)
    sig = np.full(n, 0.8)
    tid = np.repeat(np.arange(20), 9)

    # Case A: Static extended UCD with 6 mas cos(2*psi) scan-angle structure, ZERO proper motion
    w_ucd = (
        1.5 * np.sin(psi)
        - 1.0 * np.cos(psi)
        + 6.0 * np.cos(2 * psi)
        - 3.5 * np.sin(2 * psi)
        + rng.normal(0.0, 0.8, n)
    )
    af_ucd = pd.DataFrame(
        {
            "dt_yr": dt,
            "psi_deg": psi_deg,
            "w_mas": w_ucd,
            "sig_mas": sig,
            "f_plx": fplx,
            "used_al": np.ones(n, dtype=bool),
            "transit_id": tid,
        }
    )
    res_ucd = fit_epoch_astrometry_models(af_ucd)
    assert res_ucd["epoch_fit_ok"] is True
    assert res_ucd["epoch_static_consistent"] is True
    assert res_ucd["epoch_scan_dominates_pm"] is True
    assert res_ucd["delta_bic_m2_minus_m1"] < -50.0
    assert abs(res_ucd["harm2_amp_mas"] - np.hypot(6.0, 3.5)) < 0.8

    # Case B: Moving star with 4 mas/yr proper motion, NO scan-angle harmonics
    w_star = (
        0.5 * np.sin(psi)
        + 0.2 * np.cos(psi)
        + 3.5 * dt * np.sin(psi)
        - 2.0 * dt * np.cos(psi)
        + rng.normal(0.0, 0.8, n)
    )
    af_star = pd.DataFrame(
        {
            "dt_yr": dt,
            "psi_deg": psi_deg,
            "w_mas": w_star,
            "sig_mas": sig,
            "f_plx": fplx,
            "used_al": np.ones(n, dtype=bool),
            "transit_id": tid,
        }
    )
    res_star = fit_epoch_astrometry_models(af_star)
    assert res_star["epoch_fit_ok"] is True
    assert res_star["epoch_static_consistent"] is False
    assert res_star["pm_m3_sig_inflated"] > 10.0
    assert res_star["delta_bic_m2_minus_m1"] > 50.0
