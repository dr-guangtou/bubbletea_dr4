"""Unit tests for Stage 3 local-volume isolation physics and HEALPix masking."""

from __future__ import annotations

import numpy as np

from bubbletea_dr4.isolation import (
    MASK_BIT_GALAXY_HALOS,
    mark_cones_on_healpix,
    parse_vizier_tsv,
    stellar_mass_to_halo_r200_kpc,
)


def test_moster2013_shmr_milky_way_scale() -> None:
    """Milky Way stellar mass (5e10 Msun) must map to M200 ~ 1-2e12 Msun and R200 ~ 220-270 kpc."""
    log_m200, r200 = stellar_mass_to_halo_r200_kpc(np.array([9.7, 10.7, 11.3]))
    assert np.all(np.isfinite(log_m200))
    assert np.all(np.isfinite(r200))
    # Monotonic increase with stellar mass
    assert log_m200[0] < log_m200[1] < log_m200[2]
    assert 12.0 <= log_m200[1] <= 12.4
    assert 215.0 <= r200[1] <= 275.0


def test_parse_vizier_tsv_and_healpix_cone() -> None:
    """Verify VizieR TSV parser and nested HEALPix cone marking."""
    tsv = "# comment\nPGC\tRAJ2000\tDEJ2000\n \tdeg\tdeg\n---\t---\t---\n100\t180.0\t20.0\n"
    df = parse_vizier_tsv(tsv)
    assert len(df) == 1
    assert float(df.loc[0, "RAJ2000"]) == 180.0

    # Order 8 (786,432 pixels; ~0.0525 deg^2/pixel): 5-deg cone ~ 78.5 deg^2 (+ ~5 deg^2 rim)
    order = 8
    mask = np.zeros(12 * (4**order), dtype=np.uint16)
    n_marked = mark_cones_on_healpix(
        mask,
        MASK_BIT_GALAXY_HALOS,
        np.array([180.0]),
        np.array([20.0]),
        np.array([5.0]),
        order=order,
    )
    area_marked = n_marked * (41252.96125 / len(mask))
    assert 78.0 <= area_marked <= 88.0
