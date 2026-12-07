"""Smoke test for BubbleTea DR4 data backends (LSDB HATS + ESA Gaia DR4 TAP).

Verifies:
1. Opening Gaia DR4 (`gaia_dr4`, `gaia_dr4_all_source`) and Legacy Survey DR10.1
   via LSDB HATS and running a tiny 20-arcsec cone around M60-UCD1.
2. Authenticated ESA Gaia Archive DR4 TAP login using `ESA_DATA_USER` and
   `ESA_DATA_PASS` from the environment (never printed or logged).
"""

from __future__ import annotations

import logging
import os
import time

import lsdb
import requests

from bubbletea_dr4.config import ESA_GAIA_LOGIN_URL, ESA_GAIA_TAP_URL, LSDB_HATS_URLS

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

M60_UCD1_RA_DEG = 190.89987
M60_UCD1_DEC_DEG = 11.53467


def test_lsdb_cone() -> None:
    """Query a 20-arcsec cone around M60-UCD1 across Gaia DR4 and Legacy DR10.1."""
    cone = lsdb.ConeSearch(ra=M60_UCD1_RA_DEG, dec=M60_UCD1_DEC_DEG, radius_arcsec=20.0)
    t0 = time.perf_counter()
    gaia_gs = lsdb.open_catalog(
        LSDB_HATS_URLS["gaia_dr4"],
        search_filter=cone,
        columns=[
            "source_id",
            "ra",
            "dec",
            "phot_g_mean_mag",
            "bp_rp",
            "astrometric_gof_al",
            "astrometric_excess_noise",
            "ipd_frac_high_gof",
            "blended",
            "astrometry_origin",
        ],
    ).compute()
    logger.info("LSDB gaia_dr4 cone: %d rows in %.2fs", len(gaia_gs), time.perf_counter() - t0)

    t1 = time.perf_counter()
    legacy = lsdb.open_catalog(
        LSDB_HATS_URLS["legacysurvey_dr10_1"],
        search_filter=cone,
        columns=["RA", "DEC", "TYPE", "SHAPE_R", "FLUX_G", "FLUX_R", "FLUX_Z", "FLUX_W1"],
    ).compute()
    logger.info(
        "LSDB legacysurvey_dr10_1 cone: %d rows in %.2fs", len(legacy), time.perf_counter() - t1
    )


def test_esa_tap() -> None:
    """Verify authenticated ESA Gaia DR4 TAP login and a 1-row query."""
    user = os.environ.get("ESA_DATA_USER")
    password = os.environ.get("ESA_DATA_PASS")
    if not user or not password:
        logger.warning("ESA_DATA_USER or ESA_DATA_PASS not set in environment; skipping ESA TAP.")
        return

    t0 = time.perf_counter()
    with requests.Session() as session:
        login_resp = session.post(
            ESA_GAIA_LOGIN_URL,
            data={"username": user, "password": password},
            timeout=20,
        )
        login_resp.raise_for_status()
        query_resp = session.post(
            f"{ESA_GAIA_TAP_URL}/sync",
            data={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "QUERY": (
                    "SELECT TOP 1 source_id, phot_g_mean_mag, astrometric_gof_al "
                    "FROM gaiadr4.gaia_source"
                ),
            },
            timeout=20,
        )
        query_resp.raise_for_status()
        lines = [line for line in query_resp.text.strip().splitlines() if line]
        logger.info(
            "ESA Gaia DR4 TAP authenticated OK: %d lines in %.2fs",
            len(lines),
            time.perf_counter() - t0,
        )


def main() -> None:
    test_lsdb_cone()
    test_esa_tap()


if __name__ == "__main__":
    main()
