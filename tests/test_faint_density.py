"""Unit tests for Stage 8B faint (G <= 21.5) lonely-UCD volume space-density integration."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "s08_faint_census"))

from compute_s08b_faint_space_density import (  # noqa: E402
    DEG2_PER_SR,
    effective_volume_faint_mpc3,
    garwood_poisson_ci,
)


def test_garwood_poisson_ci_exact_benchmarks() -> None:
    """Verify exact Garwood Poisson CI values for N=0 and N=3."""
    lo0, hi0, ul0 = garwood_poisson_ci(0, 0.95)
    assert lo0 == 0.0
    assert math.isclose(ul0, -math.log(0.05), rel_tol=1e-6)
    assert hi0 > ul0

    lo3, hi3, ul3 = garwood_poisson_ci(3, 0.95)
    assert 0.60 < lo3 < 0.65
    assert 7.70 < ul3 < 7.80
    assert 8.70 < hi3 < 8.85

    with pytest.raises(ValueError):
        garwood_poisson_ci(-1, 0.95)


def test_effective_volume_faint_analytic_limit() -> None:
    """Unit efficiency and full-horizon luminosity must recover exact Euclidean cone volume."""
    area_deg2 = 1670.2
    omega_sr = area_deg2 / DEG2_PER_SR
    g_mid = np.array([17.0, 21.5])
    p_unit = np.array([1.0, 1.0])

    # M_G = -12.0 reaches d_lim = 50.1 Mpc > d_max = 30.0 Mpc
    v_eff, v_geom, d_h = effective_volume_faint_mpc3(
        -12.0, area_deg2, g_mid, p_unit, extra_eff=1.0, d_min_mpc=0.5, d_max_mpc=30.0, g_lim=21.5
    )
    expected = omega_sr * (30.0**3 - 0.5**3) / 3.0
    assert math.isclose(d_h, 30.0, rel_tol=1e-6)
    assert math.isclose(v_geom, expected, rel_tol=1e-6)
    assert math.isclose(v_eff, expected, rel_tol=1e-4)

    # Half efficiency must halve V_eff while keeping V_geom identical
    v_eff_half, v_geom_half, _ = effective_volume_faint_mpc3(
        -12.0, area_deg2, g_mid, p_unit, extra_eff=0.5, d_min_mpc=0.5, d_max_mpc=30.0, g_lim=21.5
    )
    assert math.isclose(v_geom_half, v_geom, rel_tol=1e-9)
    assert math.isclose(v_eff_half, 0.5 * v_eff, rel_tol=1e-6)


def test_effective_volume_faint_depth_gain_over_bright() -> None:
    """Extending G_lim from 20.0 to 21.5 must expand faint (M_G=-9.5) geometric volume by ~8x."""
    g_mid = np.array([17.0, 21.5])
    p_unit = np.array([1.0, 1.0])
    _, v_bright, d_bright = effective_volume_faint_mpc3(
        -9.5, 1670.2, g_mid, p_unit, d_max_mpc=30.0, g_lim=20.0
    )
    _, v_faint, d_faint = effective_volume_faint_mpc3(
        -9.5, 1670.2, g_mid, p_unit, d_max_mpc=30.0, g_lim=21.5
    )
    assert math.isclose(d_faint / d_bright, 10.0 ** (1.5 / 5.0), rel_tol=1e-5)
    assert v_faint / v_bright > 7.9
