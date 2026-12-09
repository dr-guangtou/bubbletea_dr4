"""Unit tests for Stage 6 filter curve construction, P(z) calibration, and photo-z metrics."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "s06_photoz_structure"))

from build_s06b_filter_curves import (  # noqa: E402
    build_gaussian_lvf_curve,
    build_tophat_curve,
    format_eazy_filter_block,
)
from run_s06b_eazy_photoz import (  # noqa: E402
    calibrate_posterior_gamma,
    compute_metrics,
    deredden_factor,
    pdf_from_lnp,
    summarize_pdf_table,
)


def test_gaussian_lvf_and_tophat_filter_curves() -> None:
    """Gaussian LVF and top-hat filter curves preserve pivot wavelength and zero-padded ends."""
    wave_a, trans = build_gaussian_lvf_curve(center_um=1.60, bandwidth_um=0.04, n_pts=41)
    assert trans[0] == 0.0 and trans[-1] == 0.0
    assert np.isclose(np.max(trans), 1.0)
    lam_c = float(np.trapezoid(wave_a * trans, wave_a) / np.trapezoid(trans, wave_a))
    assert abs(lam_c - 16000.0) < 1.0

    wt, tt = build_tophat_curve(500.0, 570.0)
    assert tt[0] == 0.0 and tt[-1] == 0.0
    blk = format_eazy_filter_block("TEST_FILT", wave_a, trans)
    assert blk.splitlines()[0].strip().startswith("41 TEST_FILT")


def test_deredden_factor_monotonic_with_wavelength() -> None:
    """Galactic extinction dereddening is larger in optical than MIR and unity at E(B-V)=0."""
    assert np.isclose(deredden_factor(0.5, 0.0), 1.0)
    f_opt = deredden_factor(0.48, 0.05)
    f_nir = deredden_factor(1.77, 0.05)
    f_mir = deredden_factor(3.40, 0.05)
    assert f_opt > f_nir > f_mir > 1.0


def test_pz_calibration_and_summary_metrics() -> None:
    """Temperature scaling gamma widens over-confident P(z) to match empirical coverage."""
    zgrid = np.linspace(0.0, 0.5, 251)
    rng = np.random.default_rng(123)
    n_obj = 60
    z_true = rng.uniform(0.04, 0.25, size=n_obj)
    # True scatter is 0.03, but raw likelihood assumes sigma = 0.01 (over-confident 3x)
    z_obs = np.clip(z_true + rng.normal(0.0, 0.03, size=n_obj), 0.0, 0.5)
    lnp = -0.5 * ((zgrid[None, :] - z_obs[:, None]) / 0.01) ** 2

    pdf_raw = pdf_from_lnp(zgrid, lnp, gamma=1.0)
    assert np.allclose(np.trapezoid(pdf_raw, zgrid, axis=1), 1.0, atol=1e-3)

    gamma, info = calibrate_posterior_gamma(zgrid, lnp, z_true, np.ones(n_obj, dtype=bool))
    assert gamma > 3.0
    assert info["cov68_raw"] < 0.45
    assert 0.55 <= info["cov68_cal"] <= 0.85

    base = pd.DataFrame(
        {
            "source_id": [str(i) for i in range(n_obj)],
            "group": "Ctrl",
            "sample_role": "control_galaxy",
            "z_spec": z_true,
        }
    )
    df_cal = summarize_pdf_table(base, zgrid, lnp, gamma=gamma, prefix="cal")
    m = compute_metrics(
        df_cal["cal_zmed"].to_numpy(),
        z_true,
        df_cal["cal_z16"].to_numpy(),
        df_cal["cal_z84"].to_numpy(),
        df_cal["cal_z025"].to_numpy(),
        df_cal["cal_z975"].to_numpy(),
    )
    assert m["n"] == n_obj
    assert m["sigma_nmad"] < 0.06
    assert 0.55 <= m["cov68"] <= 0.85
