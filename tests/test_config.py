"""Basic sanity tests for BubbleTea DR4 configuration."""

from bubbletea_dr4.config import (
    ESA_GAIA_TAP_URL,
    LSDB_HATS_URLS,
    PROJECT_ROOT,
    STORAGE_DIR,
)


def test_core_paths_and_urls() -> None:
    assert PROJECT_ROOT.exists()
    assert STORAGE_DIR.name == "storage"
    assert "gaia_dr4" in LSDB_HATS_URLS
    assert "gaia_dr4_all_source" in LSDB_HATS_URLS
    assert "legacysurvey_dr10_1" in LSDB_HATS_URLS
    assert ESA_GAIA_TAP_URL.startswith("https://gea.esac.esa.int/")
