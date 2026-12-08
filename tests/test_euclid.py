"""Unit tests for Euclid DR1 feature derivation, stellar locus calibration, and Option E."""

from __future__ import annotations

import numpy as np
import pandas as pd
import yaml

from bubbletea_dr4.config import CONFIG_DIR
from bubbletea_dr4.euclid import (
    calibrate_euclid_stellar_locus,
    compute_euclid_ucd_features,
    evaluate_option_e,
)


def _load_option_e_cfg() -> dict:
    return yaml.safe_load(
        (CONFIG_DIR / "runs" / "s04_lonely_search" / "selector_euclid_v1.yaml").read_text(
            encoding="utf-8"
        )
    )


def test_euclid_features_and_option_e_discrimination() -> None:
    """Verify Option E retains static compact UCDs and rejects stars, binaries, and galaxies."""
    rng = np.random.default_rng(42)
    n_stars = 200
    ra_s = np.full(n_stars, 60.0)
    dec_s = np.full(n_stars, -30.0)
    pmra = rng.normal(0.0, 5.0, n_stars)
    pmdec = rng.normal(0.0, 5.0, n_stars)
    dt = 2025.06 - 2017.50
    dra_deg = (pmra * dt + rng.normal(2.0, 5.0, n_stars)) / (3.6e6 * np.cos(np.radians(-30.0)))
    ddec_deg = (pmdec * dt + rng.normal(-1.0, 5.0, n_stars)) / 3.6e6
    stars = pd.DataFrame(
        {
            "ra": ra_s,
            "dec": dec_s,
            "ra_euclid": ra_s + dra_deg,
            "dec_euclid": dec_s + ddec_deg,
            "pmra": pmra,
            "pmdec": pmdec,
            "g_mag_v35": rng.uniform(17.5, 21.0, n_stars),
            "flux_detection_total_euclid": 10.0
            ** (-0.4 * (rng.uniform(17.5, 21.0, n_stars) - 23.9)),
            "mumax_minus_mag_euclid": rng.normal(-2.95, 0.08, n_stars),
        }
    )
    stars = compute_euclid_ucd_features(stars)
    locus = calibrate_euclid_stellar_locus(stars)
    assert locus["n_cal_stars"] == n_stars
    assert -2.85 < locus["global_mumax_p99"] < -2.60
    assert abs(locus["frame_offset_ra_mas"] - 2.0) < 3.0

    # Synthetic candidate suite:
    # 0: True compact UCD (resolved VIS, round, zero displacement, passive NISP) -> PASS
    # 1: Unresolved star (mumax_minus_mag = -2.95) -> REJECT (point_star)
    # 2: Moving star/binary (marginally resolved -2.2, 80 mas displacement) -> REJECT (displaced)
    # 3: Resolved background galaxy (mumax_minus_mag = -0.30, Re = 1.4") -> REJECT (resolved_galaxy)
    # 4: Elongated edge-on disk (ellipticity = 0.72) -> REJECT (elongated)
    # 5: Extreme red dusty AGN (J-H = 1.5) -> REJECT (nisp_color_outlier)
    cand = pd.DataFrame(
        {
            "euclid_object_id": ["1001", "1002", "1003", "1004", "1005", "1006"],
            "ra": [60.0] * 6,
            "dec": [-30.0] * 6,
            "ra_euclid": [
                60.0,
                60.0,
                60.0 + 80.0 / (3.6e6 * np.cos(np.radians(-30.0))),
                60.0,
                60.0,
                60.0,
            ],
            "dec_euclid": [-30.0] * 6,
            "g_mag_v35": [19.2, 19.2, 19.2, 19.2, 19.2, 19.2],
            "flux_detection_total_euclid": [100.0] * 6,
            "vis_det_euclid": [1, 1, 1, 1, 1, 1],
            "spurious_prob_euclid": [0.01] * 6,
            "mumax_minus_mag_euclid": [-2.10, -2.95, -2.20, -0.30, -1.80, -2.05],
            "ellipticity_euclid": [0.15, 0.05, 0.12, 0.25, 0.72, 0.15],
            "sersic_sersic_vis_radius": [0.18, 0.02, 0.10, 1.40, 0.35, 0.18],
            "flux_y_templfit_euclid": [140.0, 140.0, 140.0, 140.0, 140.0, 140.0],
            "flux_vis_to_y_templfit_euclid": [100.0] * 6,
            "flux_j_templfit_euclid": [160.0, 160.0, 160.0, 160.0, 160.0, 160.0],
            "flux_vis_to_j_templfit_euclid": [100.0] * 6,
            "flux_h_templfit_euclid": [175.0, 175.0, 175.0, 175.0, 175.0, 640.0],
            "flux_vis_to_h_templfit_euclid": [100.0] * 6,
        }
    )
    cand = compute_euclid_ucd_features(cand)
    out = evaluate_option_e(cand, locus, _load_option_e_cfg())
    assert list(out["pass_option_e"]) == [True, False, False, False, False, False]
    assert list(out["euclid_diagnostic_class"]) == [
        "option_e_ucd_candidate",
        "euclid_point_star_or_qso",
        "euclid_displaced_moving_star",
        "euclid_resolved_galaxy",
        "euclid_elongated_disk_or_blend",
        "euclid_nisp_color_outlier",
    ]
