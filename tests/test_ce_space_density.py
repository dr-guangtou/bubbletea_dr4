"""Unit tests for Stage 10 lonely cE space-density & completeness pipeline."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "s10_ce_space_density"))

from compute_s10d_lonely_ce_space_density import (  # noqa: E402
    baldry12_smf_integral,
    garwood_poisson_ci,
    posterior_weighted_ci,
)


def test_garwood_poisson_ci_exact_limits() -> None:
    lo0, hi0, ul0 = garwood_poisson_ci(0, 0.95)
    assert lo0 == 0.0
    assert np.isclose(ul0, 2.9957, atol=1e-3)
    assert hi0 > ul0

    lo5, hi5, ul5 = garwood_poisson_ci(5, 0.95)
    assert 1.60 < lo5 < 1.65
    assert 11.60 < hi5 < 11.70
    assert lo5 < 5.0 < ul5 < hi5


def test_posterior_weighted_ci_brackets_sum_p() -> None:
    probs = np.array([0.700, 0.438, 0.399, 0.378, 0.267])
    mu, lo, hi = posterior_weighted_ci(probs, n_mc=20000, cl=0.95, seed=42)
    assert np.isclose(mu, np.sum(probs), atol=1e-6)
    assert 0.0 < lo < mu < hi


def test_baldry12_smf_integral_physical_range() -> None:
    phi_8_9p5 = baldry12_smf_integral(8.0, 9.5)
    phi_8p8_9p5 = baldry12_smf_integral(8.8, 9.5)
    assert 0.020 < phi_8_9p5 < 0.030
    assert 0.005 < phi_8p8_9p5 < 0.010
    assert phi_8_9p5 > phi_8p8_9p5


def test_stage10_records_integrity_and_track_agreement() -> None:
    rec_dir = REPO_ROOT / "records" / "s10_ce_space_density"
    areas = pd.read_csv(rec_dir / "s10a_exact_sky_areas.csv")
    vol = pd.read_csv(rec_dir / "s10b_lonely_3d_volume_fraction.csv")
    summary = pd.read_csv(rec_dir / "s10d_lonely_ce_space_density_summary.csv")
    sens = pd.read_csv(rec_dir / "s10d_space_density_sensitivity_matrix.csv")

    assert len(areas) >= 25
    assert (vol["f_euclid_strict_tiera_dv4500"].between(0.0, 1.0)).all()
    assert (vol["f_desi_primary_tiera_dv1000"].between(0.0, 1.0)).all()

    s_map = summary.set_index("estimate_id")
    # Track 2 Posterior-weighted and Poisson full-box estimates must agree within 15%
    phi_po = float(s_map.loc["t2_full_post_5", "phi_mpc3"])
    phi_p5 = float(s_map.loc["t2_full_poisson_5", "phi_mpc3"])
    assert 0.85 <= (phi_po / phi_p5) <= 1.15

    # Track 2 vs Track 1 at M_V <= -17.0 must agree within a factor of 2.5
    phi_t2_17 = float(s_map.loc["t2_lum_mv17_post_1", "phi_mpc3"])
    phi_t1_z35 = float(s_map.loc["t1_spec_corr_z35", "phi_mpc3"])
    assert 0.4 <= (phi_t2_17 / phi_t1_z35) <= 2.5

    # Sensitivity matrix must have no NaNs and finite positive densities
    assert sens["phi_post_mpc3"].notna().all()
    assert (sens["phi_post_mpc3"] > 0.0).all()
