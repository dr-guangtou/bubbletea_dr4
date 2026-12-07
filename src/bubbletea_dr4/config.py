"""Centralized path and catalog configuration for BubbleTea DR4."""

from __future__ import annotations

import os
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
CONFIG_DIR = PROJECT_ROOT / "config"
DOCS_DIR = PROJECT_ROOT / "docs"
FIGURES_DIR = PROJECT_ROOT / "figures"
RECORDS_DIR = PROJECT_ROOT / "records"

# External bulk data storage (outside git; 100 MB hard repo limit)
STORAGE_DIR = Path(
    os.environ.get("BUBBLETEA_DR4_DATA", str(Path.home() / "data" / "gaia" / "storage"))
).expanduser()

RAW_STORAGE_DIR = STORAGE_DIR / "raw"
BENCHMARK_STORAGE_DIR = STORAGE_DIR / "benchmarks"
CATALOG_STORAGE_DIR = STORAGE_DIR / "catalogs"
CUTOUT_STORAGE_DIR = STORAGE_DIR / "cutouts"
CACHE_STORAGE_DIR = STORAGE_DIR / "cache"
MANIFESTS_STORAGE_DIR = STORAGE_DIR / "manifests"
QA_STORAGE_DIR = STORAGE_DIR / "qa"

# Read-only reference repositories on this machine (configurable via env vars)
LEGACY_BUBBLETEA_DIR = Path(
    os.environ.get(
        "BUBBLETEA_LEGACY_REPO",
        str(Path.home() / "Dropbox" / "work" / "project" / "bubbletea"),
    )
).expanduser()

GAIA_FUN_DIR = Path(
    os.environ.get(
        "GAIA_FUN_REPO",
        str(Path.home() / "Dropbox" / "work" / "project" / "otters" / "gaia_fun"),
    )
).expanduser()

# Verified live LSDB HATS catalog endpoints (verified 2026-12-07)
LSDB_HATS_URLS: dict[str, str] = {
    "gaia_dr4": "https://data.lsdb.io/hats/gaia_dr4",
    "gaia_dr4_all_source": "https://data.lsdb.io/hats/gaia_dr4_all_source",
    "gaia_dr4_dr3_neighbourhood": "https://data.lsdb.io/hats/gaia_dr4_dr3_neighbourhood",
    "gaia_dr4_nss_two_body_orbit": "https://data.lsdb.io/hats/gaia_dr4_nss_two_body_orbit",
    "gaia_dr4_nss_acceleration_astro": "https://data.lsdb.io/hats/gaia_dr4_nss_acceleration_astro",
    "gaia_dr4_nss_resolved_pair": "https://data.lsdb.io/hats/gaia_dr4_nss_resolved_pair",
    "gaia_dr4_nss_multiple_orbits": "https://data.lsdb.io/hats/gaia_dr4_nss_multiple_orbits",
    "gaia_dr4_vari_summary": "https://data.lsdb.io/hats/gaia_dr4_vari_summary",
    "gaia_dr4_vari_classifier_result": "https://data.lsdb.io/hats/gaia_dr4_vari_classifier_result",
    "gaia_dr4_xp_mean_spectrum": "https://data.lsdb.io/hats/gaia_dr4_xp_continuous_mean_spectrum",
    "legacysurvey_dr10_1": "https://data.lsdb.io/hats/legacysurvey_dr10.1",
    "desi_dr1_zcat": "https://data.lsdb.io/hats/desi/desi_dr1_zcat_2026-10",
    "sdss_dr18_specphotoall": "https://data.lsdb.io/hats/sdss_dr18_specphotoall",
    "wise": "https://data.lsdb.io/hats/wise",
}

ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap"
ESA_GAIA_LOGIN_URL = "https://gea.esac.esa.int/tap-server/login"
ESA_GAIA_DATALINK_URL = "https://gea.esac.esa.int/data-server/data"
LEGACY_CUTOUT_URL = "https://www.legacysurvey.org/viewer/cutout.jpg"
