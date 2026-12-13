"""Unit tests for Stage 9 3-D host-isolation engine and HECATE outlier cleaning."""

from __future__ import annotations

import numpy as np
import pandas as pd

from bubbletea_dr4.isolation_3d import (
    clean_stage7b_hecate_outliers,
    evaluate_3d_isolation,
)


def test_clean_stage7b_hecate_outliers_catches_dwarf_mstar_bugs() -> None:
    """Bogus HECATE dwarf M* overestimates must be removed while real giants stay intact."""
    df = pd.DataFrame(
        [
            {
                "name": "M87",
                "dist_mpc": 16.5,
                "kmag": 5.8,
                "log_lk": 11.4,
                "log_mstar": 11.4,
                "r_opt_arcmin": 4.2,
                "morph_class": "Elliptical",
            },
            {
                "name": "SDSS J122728.76+202210.1",
                "dist_mpc": 4.05,
                "kmag": np.nan,
                "log_lk": np.nan,
                "log_mstar": 11.53,
                "r_opt_arcmin": 0.42,
                "morph_class": "Elliptical",
            },
            {
                "name": "UGC 08936",
                "dist_mpc": 31.3,
                "kmag": np.nan,
                "log_lk": 8.37,
                "log_mstar": 11.14,
                "r_opt_arcmin": 0.60,
                "morph_class": "Irregular_Dwarf",
            },
        ]
    )
    clean, removed = clean_stage7b_hecate_outliers(df)
    assert list(clean["name"]) == ["M87"]
    assert set(removed["name"]) == {"SDSS J122728.76+202210.1", "UGC 08936"}


def test_evaluate_3d_isolation_separates_bound_loose_and_isolated() -> None:
    """Exact projected kpc and velocity window must classify satellites vs lonely cEs."""
    # Place a massive host at RA=150.0, Dec=0.0, z=0.020 (D_A ~ 84.0 Mpc -> 1 deg ~ 1,466 kpc)
    hosts = pd.DataFrame(
        [
            {
                "host_name": "BigHost",
                "host_source": "2MRS",
                "ra_deg": 150.0,
                "dec_deg": 0.0,
                "dist_mpc": 85.7,
                "z_host": 0.0200,
                "m_k_abs": -24.5,
                "log_mstar": 10.9,
                "r_vir_kpc": 260.0,
            }
        ]
    )
    targets = pd.DataFrame(
        [
            # 0.08 deg (~117 kpc) at same z -> Bound satellite
            {"ra": 150.08, "dec": 0.0, "z_use": 0.0202},
            # 0.27 deg (~396 kpc) at same z -> Tier B loose field (300-500 kpc)
            {"ra": 150.27, "dec": 0.0, "z_use": 0.0201},
            # 0.60 deg (~880 kpc) at same z -> Tier A strictly isolated
            {"ra": 150.60, "dec": 0.0, "z_use": 0.0200},
            # 0.05 deg projected BUT at z=0.032 (dv = +3600 km/s) -> Tier A strictly isolated!
            {"ra": 150.05, "dec": 0.0, "z_use": 0.0320},
        ]
    )
    res = evaluate_3d_isolation(targets, hosts)
    assert list(res["iso3d_tier"]) == [
        "Bound_Satellite_or_Cluster",
        "TierB_Loose_Field",
        "TierA_Strictly_Isolated",
        "TierA_Strictly_Isolated",
    ]
    assert res.iloc[0]["iso3d_n_hosts_300kpc"] == 1
    assert res.iloc[1]["iso3d_n_hosts_500kpc"] == 1
    assert res.iloc[2]["iso3d_n_hosts_500kpc"] == 0
    assert res.iloc[3]["iso3d_n_hosts_1000kpc"] == 0
