"""Unit tests for Stage 7A (order-6 Gaia density/dust mask) and 7B (D<=50 Mpc local host atlas)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "s07_allsky_census"))

from build_s07a_gaia_density_and_dust_mask import (  # noqa: E402
    N_PIX_ORD6,
    PIX_AREA_DEG2,
    sample_sfd_ebv_galactic,
)
from build_s07b_local_host_atlas import dm_to_mpc, morph_class_from_t  # noqa: E402


def test_order6_geometry_and_sfd_extinction_poles() -> None:
    """Order-6 HEALPix area sums to full sky and SFD98 is low at Galactic poles vs plane."""
    assert N_PIX_ORD6 == 49152
    assert abs(N_PIX_ORD6 * PIX_AREA_DEG2 - 41252.96125) < 1e-2
    ebv = sample_sfd_ebv_galactic(np.array([0.0, 0.0, 0.0]), np.array([89.0, -89.0, 0.0]))
    assert np.all(np.isfinite(ebv))
    assert ebv[0] < 0.05 and ebv[1] < 0.05
    assert ebv[2] > 5.0  # Galactic Center has extreme extinction


def test_host_atlas_distance_and_morphology_helpers() -> None:
    """Distance modulus conversion and Hubble T-type mapping behave accurately."""
    d = dm_to_mpc(np.array([30.0, 31.51, 33.01]))
    assert np.isclose(d[0], 10.0, rtol=1e-4)
    assert 19.9 < d[1] < 20.2
    assert 39.8 < d[2] < 40.2
    assert morph_class_from_t(-5.0) == "Elliptical"
    assert morph_class_from_t(-1.5) == "Lenticular_S0"
    assert morph_class_from_t(3.0) == "Spiral"
    assert morph_class_from_t(9.5) == "Irregular_Dwarf"
    assert morph_class_from_t(np.nan) == "Unknown"


def test_gaia_scorer_kinematic_penalty_and_json_roundtrip(tmp_path: Path) -> None:
    """Kinematic penalty leaves 2p & <=2sigma untouched and frozen scorer round-trips cleanly."""
    import pandas as pd

    from bubbletea_dr4.gaia_scorer import (
        MultiTierGaiaScorer,
        compute_analytic_kinematic_penalty,
    )

    df_kin = pd.DataFrame({"astro_zero_sig": [np.nan, 0.5, 2.0, 4.0, 6.0]})
    pen = compute_analytic_kinematic_penalty(df_kin)
    assert pen[0] == 0.0 and pen[1] == 0.0 and pen[2] == 0.0
    assert pen[3] < 0.0 and pen[4] < pen[3]

    frozen = REPO_ROOT / "config" / "runs" / "s07_allsky_census" / "s07c_gaia_scorer_v1_1.json"
    if frozen.exists():
        scorer = MultiTierGaiaScorer.load_json(frozen)
        assert scorer.tau_tier1 > scorer.tau_tier2
        assert set(scorer.heads.keys()) == {"vs_star", "vs_qso", "vs_galaxy"}
        # Verify v1.1 contains zero missingness-bonus shortcut flags
        for head in scorer.heads.values():
            assert "sea_missing" not in head.features
            assert "aen_missing" not in head.features
            assert "spur_missing" not in head.features
            assert "g_centered" not in head.features
        # Synthetic UCD vs unresolved star vs extended galaxy check
        synth = pd.DataFrame(
            [
                # UCD-like
                {
                    "g_mag_v35": 20.5,
                    "bp_rp_v35": 1.18,
                    "is_nss_any": False,
                    "unreliable_g_photometry": False,
                    "astro_zero_sig": 1.0,
                    "astrometric_gof_al": 12.0,
                    "astrometric_excess_noise": 6.5,
                    "flux_excess_delta": 1.5,
                    "flux_excess_bp_rp_g": 2.7,
                    "sea_power_ratio": 2.0,
                    "sea_power_fraction": 0.28,
                    "phot_g_corr_exf": 0.25,
                    "phot_g_corr_ipd": 0.02,
                    "phot_g_scanangle_ampl2": 0.06,
                    "phot_variable_score": 0.05,
                },
                # Unresolved star
                {
                    "g_mag_v35": 20.5,
                    "bp_rp_v35": 0.90,
                    "is_nss_any": False,
                    "unreliable_g_photometry": False,
                    "astro_zero_sig": 1.0,
                    "astrometric_gof_al": 0.3,
                    "astrometric_excess_noise": 0.0,
                    "flux_excess_delta": 0.02,
                    "flux_excess_bp_rp_g": 1.22,
                    "sea_power_ratio": 1.5,
                    "sea_power_fraction": 0.05,
                    "phot_g_corr_exf": 0.05,
                    "phot_g_corr_ipd": 0.0,
                    "phot_g_scanangle_ampl2": 0.04,
                    "phot_variable_score": 0.01,
                },
                # Background z>0.01 compact galaxy
                {
                    "g_mag_v35": 20.5,
                    "bp_rp_v35": 1.55,
                    "is_nss_any": False,
                    "unreliable_g_photometry": False,
                    "astro_zero_sig": 1.5,
                    "astrometric_gof_al": 22.0,
                    "astrometric_excess_noise": 10.0,
                    "flux_excess_delta": 8.5,
                    "flux_excess_bp_rp_g": 9.8,
                    "sea_power_ratio": 2.5,
                    "sea_power_fraction": 0.55,
                    "phot_g_corr_exf": 0.80,
                    "phot_g_corr_ipd": 0.60,
                    "phot_g_scanangle_ampl2": 0.25,
                    "phot_variable_score": 0.99,
                },
            ]
        )
        res = scorer.score_dataframe(synth)
        assert res["s_ucd"].iloc[0] > res["s_ucd"].iloc[1]
        assert res["s_ucd"].iloc[0] > res["s_ucd"].iloc[2]
        assert res["gaia_ucd_tier"].iloc[0] == "Tier_1_HighProb"
        assert res["dominant_contaminant"].iloc[2] == "GALAXY"
        out_copy = tmp_path / "copy.json"
        scorer.save_json(out_copy)
        reloaded = MultiTierGaiaScorer.load_json(out_copy)
        res2 = reloaded.score_dataframe(synth)
        assert np.allclose(res["s_ucd"], res2["s_ucd"])


def test_gaia_scorer_v1_2_zero_loss_qso_veto() -> None:
    """v1.2+ Gaia QSO veto catches AGN/vari_agn/DSC/faint-QSOC without flagging UCDs."""
    import pandas as pd

    from bubbletea_dr4.gaia_scorer import QSO_VETO_DEFAULTS, compute_gaia_qso_veto_mask

    df = pd.DataFrame(
        [
            # Clean UCD (even if z_qsoc > 0.6, large flux_excess_delta protects it!)
            {
                "phot_variable_best_class": "",
                "qso_variability": np.nan,
                "classprob_dsc_combmod_quasar": 0.05,
                "redshift_qsoc": 1.2,
                "flux_excess_delta": 1.5,
            },
            # Variable AGN
            {
                "phot_variable_best_class": "AGN",
                "qso_variability": np.nan,
                "classprob_dsc_combmod_quasar": 0.10,
                "redshift_qsoc": np.nan,
                "flux_excess_delta": 1.8,
            },
            # vari_agn table member
            {
                "phot_variable_best_class": "",
                "qso_variability": 0.92,
                "classprob_dsc_combmod_quasar": 0.20,
                "redshift_qsoc": np.nan,
                "flux_excess_delta": 1.6,
            },
            # High-confidence DSC quasar
            {
                "phot_variable_best_class": "",
                "qso_variability": np.nan,
                "classprob_dsc_combmod_quasar": 0.95,
                "redshift_qsoc": np.nan,
                "flux_excess_delta": 1.4,
            },
            # Faint high-z PSF QSO caught by faint QSOC guard
            {
                "phot_variable_best_class": "",
                "qso_variability": np.nan,
                "classprob_dsc_combmod_quasar": 0.25,
                "redshift_qsoc": 1.8,
                "flux_excess_delta": 0.45,
            },
        ]
    )
    core, plus = compute_gaia_qso_veto_mask(df, QSO_VETO_DEFAULTS)
    assert core.tolist() == [False, True, True, True, False]
    assert plus.tolist() == [False, True, True, True, True]
