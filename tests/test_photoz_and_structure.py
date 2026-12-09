"""Unit tests for Stage 6 filter curves, P(z) calibration, 2-D VIS fits, and (M_V, R_e, z)."""

from __future__ import annotations

import sys
from pathlib import Path

import astrophot as ap
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "s06_photoz_structure"))

from analyze_s06d_mag_size_redshift import eval_mv_and_re_pc  # noqa: E402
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
from run_s06c_2d_structure_fits import (  # noqa: E402
    PIX_SCALE,
    decompose_psf_3gauss,
    fit_single_stamp,
    prepare_vis_stamp,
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


def test_euclid_mer_flag_masking_and_psf_3gauss() -> None:
    """High informational MER FLAG bits (e.g. 2^18, 2^24) stay unmasked; bits 0..3 are masked."""
    sci = np.full((101, 101), 0.1, dtype=float)
    rms = np.full((101, 101), 0.05, dtype=float)
    flg = np.full((101, 101), (1 << 24) | (1 << 18), dtype=np.int32)
    flg[30, 30] = 2  # HOT/BAD pixel (bit 1)
    _, _, mask, _, _ = prepare_vis_stamp(sci, rms, flg)
    assert int(np.sum(~mask)) > 2500
    assert bool(mask[5, 5])  # (30-25, 30-25) is masked

    # Synthetic 21x21 circular Gaussian PSF (FWHM ~ 0.20" -> sigma ~ 0.85 px)
    yy, xx = np.mgrid[:21, :21]
    psf = np.exp(-0.5 * ((xx - 10) ** 2 + (yy - 10) ** 2) / (0.85**2))
    psf /= float(np.sum(psf))
    sigs, amps = decompose_psf_3gauss(psf)
    assert np.isclose(np.sum(amps), 1.0, atol=1e-4)
    assert np.all(sigs > 0.3)


def test_2d_vis_fit_recovers_synthetic_sersic_and_respects_n_bounds() -> None:
    """AstroPhot low-n Sersic enforces 0.5 <= n <= 1.5 and recovers R_e=0.15\" accurately."""
    yy, xx = np.mgrid[:21, :21]
    psf = np.exp(-0.5 * ((xx - 10) ** 2 + (yy - 10) ** 2) / (0.85**2))
    psf /= float(np.sum(psf))
    var = np.full((51, 51), 0.04**2, dtype=float)
    dummy = ap.image.TargetImage(
        data=np.zeros((51, 51)), pixelscale=PIX_SCALE, variance=var, psf=psf
    )
    m_true = ap.models.SersicGalaxy(
        name="t",
        target=dummy,
        center=[2.55, 2.55],
        q=0.92,
        PA=0.4,
        n=1.0,
        Re=0.15,
        Ie=1.0,
        psf=dummy.psf,
    )
    raw = m_true().data.detach().cpu().numpy()
    truth = raw * (250.0 / float(np.sum(raw)))
    rng = np.random.default_rng(7)
    obs = truth + rng.normal(0.0, 0.04, size=truth.shape)
    res = fit_single_stamp(obs, var, np.zeros((51, 51), dtype=bool), psf, run_imcascade=True)
    assert 0.5 <= res["n_low_n"] <= 1.5001
    assert abs(res["re_low_n"] - 0.15) < 0.015
    assert abs(res["re_mge"] - 0.15) < 0.020
    assert res["dbic_low_n"] > 100.0


def test_eval_mv_and_re_pc_cosmology_scaling() -> None:
    """Rest-frame M_V(z) and physical R_e(z) [pc] follow exact distance modulus and D_A scaling."""
    sed_wls = np.array([0.45, 0.55, 0.70, 1.10])
    sed_mags = np.array([20.0, 20.0, 20.0, 20.0])  # Flat f_nu spectrum (constant AB mag)
    mv, re_pc = eval_mv_and_re_pc(np.array([0.0045, 0.15]), 0.10, sed_wls, sed_mags)
    # At z=0.0045 (D~20 Mpc), 0.10" ~ 9.7 pc and M_V ~ 20 - 31.5 = -11.5
    assert 7.0 < re_pc[0] < 12.0
    assert -12.0 < mv[0] < -11.0
    # At z=0.15 (D_A ~ 558 Mpc -> 2.7 kpc/arcsec), 0.10" ~ 270 pc and M_V ~ -19.2
    assert 240.0 < re_pc[1] < 300.0
    assert -20.0 < mv[1] < -18.5
