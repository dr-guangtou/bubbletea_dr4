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
