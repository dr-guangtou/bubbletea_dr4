"""Phase 7C.1: Build and independently vet a non-Gaia-selected faint UCD anchor sample.

Addresses the bright/large spectroscopic UCD training bias without Gaia circularity:
  - Strictly excludes Gaia-selected candidates (Voggel+2020) as primary discovery sources,
    while retaining an ``also_in_voggel2020`` diagnostic flag for objects independently
    discovered in optical/HST/NIR imaging (Liu+2020/2015 NGVS Virgo, Dumont+2022 Cen A,
    Fahrion+2019 & Saifollahi+2021 Fornax, Blakeslee+2008).
  - Strictly disjoint from the 285 spectroscopic confirmed UCDs in Stage 1.
  - Vets every DR4-matched candidate using strictly NON-Gaia morphology/SED/spectroscopic
    evidence (Legacy Survey DR10.1 + unWISE, Euclid DR1 MER/VIS+NISP in Fornax, DESI DR1,
    and SDSS DR18) plus kinematic zero-motion consistency (no Gaia extension circularity).

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07c1_non_gaia_candidates_dr4_v1.parquet``
  - ``records/s07_allsky_census/s07c1_faint_ucd_anchor_summary.csv``
"""

from __future__ import annotations

import concurrent.futures
import io
import json
import logging
import sqlite3
import time

import cdshealpix
import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord

from bubbletea_dr4.access import (
    ESAGaiaClient,
    check_storage_budget,
    crossmatch_points_to_lsdb,
)
from bubbletea_dr4.config import (
    BENCHMARK_STORAGE_DIR,
    LEGACY_BUBBLETEA_DIR,
    RECORDS_DIR,
    STORAGE_DIR,
)
from bubbletea_dr4.euclid import (
    crossmatch_points_to_euclid_hats,
    fetch_euclid_morphology_by_ids,
)
from bubbletea_dr4.features import (
    apply_stellar_flux_excess_locus,
    compute_dr4_derived_features,
    compute_legacy_wise_features,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07c1_faint_anchor")

S07_DIR = STORAGE_DIR / "s07_allsky"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
UCD_DB_PATH = LEGACY_BUBBLETEA_DIR / "data" / "literature" / "database" / "ucd_reference_v2.db"
LOCUS_JSON = RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json"

NON_GAIA_BIBCODES = (
    "2020ApJS..250...17L",  # Liu+2020 NGVS Virgo (CFHT/HST)
    "2015ApJ...812...34L",  # Liu+2015 NGVS Virgo (CFHT/HST)
    "2022ApJ...929..147D",  # Dumont+2022 Cen A (PISCeS/Magellan/HST)
    "2019A&A...625A..50F",  # Fahrion+2019 Fornax (VST/HST)
    "2021MNRAS.504.3580S",  # Saifollahi+2021 Fornax (VST/FDS)
    "2008AJ....136.2295B",  # Blakeslee+2008 Fornax/Virgo (HST)
    "2011ApJ...737...86C",  # Chiboucas+2011 Coma (HST)
)

LEGACY_COLS = [
    "RA",
    "DEC",
    "TYPE",
    "SHAPE_R",
    "SERSIC",
    "FRACFLUX_R",
    "MASKBITS",
    "FLUX_G",
    "FLUX_R",
    "FLUX_I",
    "FLUX_Z",
    "FLUX_W1",
    "FLUX_W2",
    "FLUX_IVAR_G",
    "FLUX_IVAR_R",
    "FLUX_IVAR_I",
    "FLUX_IVAR_Z",
    "FLUX_IVAR_W1",
    "FLUX_IVAR_W2",
    "MW_TRANSMISSION_G",
    "MW_TRANSMISSION_R",
    "MW_TRANSMISSION_I",
    "MW_TRANSMISSION_Z",
    "MW_TRANSMISSION_W1",
    "MW_TRANSMISSION_W2",
]


def load_non_gaia_candidates() -> pd.DataFrame:
    """Query non-Gaia-selected UCD candidates from ucd_reference_v2.db."""
    conn = sqlite3.connect(UCD_DB_PATH)
    bib_sql = ", ".join(f"'{b}'" for b in NON_GAIA_BIBCODES)
    q = f"""
    SELECT co.canonical_object_id, co.adopted_ra AS lit_ra, co.adopted_dec AS lit_dec,
           oc.classification_state,
           lr.original_name, lr.host_galaxy, lr.distance_mpc, p.bibcode
    FROM canonical_objects co
    JOIN object_classifications oc ON co.canonical_object_id = oc.canonical_object_id
    JOIN object_record_associations ora ON co.canonical_object_id = ora.canonical_object_id
    JOIN literature_records lr ON ora.record_id = lr.record_id
    JOIN datasets d ON lr.dataset_id = d.dataset_id
    JOIN publications p ON d.publication_id = p.publication_id
    WHERE oc.classification_state = 'candidate' AND p.bibcode IN ({bib_sql})
    """
    raw = pd.read_sql(q, conn)

    # Flag any canonical object that ALSO appears in Voggel+2020 (for sensitivity check)
    qv = """
    SELECT DISTINCT ora.canonical_object_id
    FROM object_record_associations ora
    JOIN literature_records lr ON ora.record_id = lr.record_id
    JOIN datasets d ON lr.dataset_id = d.dataset_id
    JOIN publications p ON d.publication_id = p.publication_id
    WHERE p.bibcode = '2020ApJ...899..140V'
    """
    voggel_ids = set(pd.read_sql(qv, conn)["canonical_object_id"].astype(str))
    conn.close()

    # Aggregate multiple records per canonical_object_id
    agg = (
        raw.sort_values(["canonical_object_id", "bibcode"])
        .groupby("canonical_object_id", as_index=False)
        .agg(
            lit_ra=("lit_ra", "first"),
            lit_dec=("lit_dec", "first"),
            original_name=("original_name", "first"),
            host_galaxy=("host_galaxy", lambda s: s.dropna().iloc[0] if len(s.dropna()) else ""),
            distance_mpc=("distance_mpc", "median"),
            primary_bibcode=("bibcode", "first"),
            all_bibcodes=("bibcode", lambda s: ";".join(sorted(set(s.astype(str))))),
        )
    )
    agg["canonical_object_id"] = agg["canonical_object_id"].astype(str)
    agg["also_in_voggel2020"] = agg["canonical_object_id"].isin(voggel_ids)
    logger.info(
        "Loaded %d unique non-Gaia-selected candidate objects (%d also listed in Voggel+2020).",
        len(agg),
        int(agg["also_in_voggel2020"].sum()),
    )
    return agg


def match_points_to_esa_dr4(
    cands: pd.DataFrame,
    esa: ESAGaiaClient,
    radius_arcsec: float = 1.0,
    pix_batch_size: int = 40,
) -> pd.DataFrame:
    """Fast primary-key ESA Gaia DR4 positional match via order-12 source_id ranges."""
    all_ipix12: set[int] = set()
    for r in cands.itertuples(index=False):
        pix = cdshealpix.cone_search(
            float(r.lit_ra) * u.deg,
            float(r.lit_dec) * u.deg,
            (radius_arcsec + 2.0) * u.arcsec,
            depth=12,
        )[0]
        for p in pix:
            all_ipix12.add(int(p))
    sorted_pix = sorted(all_ipix12)
    logger.info(
        "Order-12 primary-key lookup covers %d unique pixels for %d candidates.",
        len(sorted_pix),
        len(cands),
    )

    shift = 35
    frames: list[pd.DataFrame] = []
    for i0 in range(0, len(sorted_pix), pix_batch_size):
        batch = sorted_pix[i0 : i0 + pix_batch_size]
        clauses = [f"(source_id BETWEEN {p << shift} AND {((p + 1) << shift) - 1})" for p in batch]
        adql = (
            "SELECT source_id, ra, dec, phot_g_mean_mag "
            "FROM gaiadr4.gaia_source "
            f"WHERE {' OR '.join(clauses)}"
        )
        chunk = esa.query_sync(adql)
        if not chunk.empty:
            frames.append(chunk)
        if (i0 // pix_batch_size) % 5 == 0 or i0 + pix_batch_size >= len(sorted_pix):
            logger.info(
                "ESA DR4 order-12 batch %d-%d / %d -> %d rows",
                i0 + 1,
                min(i0 + pix_batch_size, len(sorted_pix)),
                len(sorted_pix),
                len(chunk),
            )
    if not frames:
        return pd.DataFrame()
    dr4_pos = (
        pd.concat(frames, ignore_index=True)
        .drop_duplicates(subset=["source_id"])
        .reset_index(drop=True)
    )
    dr4_pos["source_id"] = dr4_pos["source_id"].astype(str)

    c_lit = SkyCoord(
        ra=cands["lit_ra"].to_numpy(dtype=float) * u.deg,
        dec=cands["lit_dec"].to_numpy(dtype=float) * u.deg,
    )
    c_dr4 = SkyCoord(
        ra=dr4_pos["ra"].to_numpy(dtype=float) * u.deg,
        dec=dr4_pos["dec"].to_numpy(dtype=float) * u.deg,
    )
    idx, sep2d, _ = c_lit.match_to_catalog_sky(c_dr4)
    sep_arcsec = sep2d.arcsec
    ok = sep_arcsec <= radius_arcsec
    matched = cands.loc[ok].reset_index(drop=True).copy()
    matched["dr4_match_sep_arcsec"] = sep_arcsec[ok]
    matched["source_id"] = dr4_pos["source_id"].iloc[idx[ok]].to_numpy(dtype=str)
    return matched


NOIRLAB_TAP_SYNC = "https://datalab.noirlab.edu/tap/sync"


def crossmatch_noirlab_legacy_dr10(
    pts: pd.DataFrame,
    radius_arcsec: float = 1.2,
    batch_size: int = 25,
    max_workers: int = 4,
) -> pd.DataFrame:
    """Fast Q3C-indexed NOIRLab Data Lab TAP cross-match to ls_dr10.tractor."""
    if pts.empty:
        return pd.DataFrame()
    rad_deg = (radius_arcsec + 0.3) / 3600.0
    cols_sql = ", ".join(c.lower() for c in LEGACY_COLS)
    batches = [pts.iloc[i : i + batch_size] for i in range(0, len(pts), batch_size)]

    def _run_batch(sub: pd.DataFrame) -> pd.DataFrame:
        clauses = [
            f"q3c_radial_query(ra, dec, {float(r.ra):.7f}, {float(r.dec):.7f}, {rad_deg:.7f}) = 't'"
            for r in sub.itertuples(index=False)
        ]
        adql = f"SELECT {cols_sql} FROM ls_dr10.tractor WHERE {' OR '.join(clauses)}"
        for attempt in range(4):
            try:
                resp = requests.post(
                    NOIRLAB_TAP_SYNC,
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                    timeout=90,
                )
                resp.raise_for_status()
                text = resp.text.strip()
                if not text or text.startswith("<?xml"):
                    raise RuntimeError(f"NOIRLab TAP error: {text[:180]}")
                return pd.read_csv(io.StringIO(text))
            except Exception as exc:  # noqa: BLE001
                if attempt == 3:
                    logger.warning("NOIRLab batch failed after retries: %s", exc)
                    return pd.DataFrame()
                time.sleep(2.0 * (attempt + 1))
        return pd.DataFrame()

    frames: list[pd.DataFrame] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        for res in ex.map(_run_batch, batches):
            if not res.empty:
                frames.append(res)
    if not frames:
        return pd.DataFrame()

    raw_ls = (
        pd.concat(frames, ignore_index=True)
        .drop_duplicates(subset=["ra", "dec"])
        .reset_index(drop=True)
    )
    # Rename columns to UPPERCASE so compute_legacy_wise_features recognizes them cleanly
    raw_ls = raw_ls.rename(
        columns={c.lower(): c.upper() for c in LEGACY_COLS if c.lower() in raw_ls.columns}
    )
    c_pt = SkyCoord(
        ra=pts["ra"].to_numpy(dtype=float) * u.deg, dec=pts["dec"].to_numpy(dtype=float) * u.deg
    )
    c_ls = SkyCoord(
        ra=raw_ls["RA"].to_numpy(dtype=float) * u.deg,
        dec=raw_ls["DEC"].to_numpy(dtype=float) * u.deg,
    )
    idx, sep2d, _ = c_pt.match_to_catalog_sky(c_ls)
    sep = sep2d.arcsec
    ok = sep <= radius_arcsec
    matched = pd.DataFrame(
        {"source_id": pts["source_id"].astype(str).to_numpy()[ok], "ls_sep_arcsec": sep[ok]}
    )
    ls_part = raw_ls.iloc[idx[ok]].reset_index(drop=True)
    return pd.concat([matched, ls_part], axis=1)


def main() -> None:
    check_storage_budget()
    S07_DIR.mkdir(parents=True, exist_ok=True)
    REC_DIR.mkdir(parents=True, exist_ok=True)

    dr4_ckpt = S07_DIR / "s07c1_dr4_matched_ckpt.parquet"
    if dr4_ckpt.exists():
        df = pd.read_parquet(dr4_ckpt)
        df["source_id"] = df["source_id"].astype(str)
        logger.info("Loaded cached DR4 checkpoint %s (%d rows).", dr4_ckpt.name, len(df))
    else:
        cands = load_non_gaia_candidates()

        # Load confirmed spectroscopic UCD DR4 source_ids to guarantee 100% disjointness
        conf_dr4 = pd.read_parquet(
            BENCHMARK_STORAGE_DIR / "s01_confirmed_ucds_dr4_v1.parquet", columns=["source_id"]
        )
        conf_sids = set(conf_dr4["source_id"].astype(str))

        # Step 1: Match non-Gaia candidates directly to ESA Gaia DR4 via order-12 primary-key ranges
        esa = ESAGaiaClient(timeout_sec=120)
        gmatch = match_points_to_esa_dr4(cands, esa, radius_arcsec=1.0, pix_batch_size=40)
        if gmatch.empty:
            raise RuntimeError("No Gaia DR4 matches found for non-Gaia candidate pool!")

        # Exclude any overlap with Stage 1 confirmed spectroscopic UCDs and deduplicate by source_id
        before_disj = len(gmatch)
        gmatch = gmatch[~gmatch["source_id"].isin(conf_sids)].copy()
        gmatch = (
            gmatch.sort_values("dr4_match_sep_arcsec")
            .drop_duplicates(subset=["source_id"])
            .reset_index(drop=True)
        )
        logger.info(
            "Gaia DR4 matches: %d raw -> %d unique disjoint from 285 confirmed UCDs.",
            before_disj,
            len(gmatch),
        )

        # Step 2: Fetch full multi-table Gaia DR4 feature vector for matched source_ids
        dr4_full = esa.fetch_dr4_by_source_ids(gmatch["source_id"].tolist(), chunk_size=350)
        dr4_full["source_id"] = dr4_full["source_id"].astype(str)
        df = gmatch.merge(dr4_full, on="source_id", how="inner")

        # Compute standardized DR4 derived features + color-corrected flux excess
        df = compute_dr4_derived_features(df)
        locus = json.loads(LOCUS_JSON.read_text(encoding="utf-8"))
        df = apply_stellar_flux_excess_locus(df, locus)
        df.to_parquet(dr4_ckpt, index=False)
        logger.info("Saved DR4 checkpoint %s (%d rows).", dr4_ckpt.name, len(df))

    # Step 3: Strictly NON-Gaia vetting — Legacy DR10.1 + unWISE via Q3C-indexed NOIRLab TAP
    logger.info(
        "Cross-matching %d candidates to Legacy Survey DR10.1 + unWISE (NOIRLab TAP)...", len(df)
    )
    pts = df[["source_id", "ra", "dec"]].copy()
    ls_m = crossmatch_noirlab_legacy_dr10(pts, radius_arcsec=1.2, batch_size=25, max_workers=4)
    if not ls_m.empty:
        ls_m["source_id"] = ls_m["source_id"].astype(str)
        ls_m = ls_m.sort_values("ls_sep_arcsec").drop_duplicates(subset=["source_id"])
        ls_m = compute_legacy_wise_features(ls_m, suffix="")
        ls_keep = ["source_id", "ls_sep_arcsec"] + [
            c for c in ls_m.columns if c.startswith("ls_") and c != "ls_sep_arcsec"
        ]
        df = df.merge(ls_m[ls_keep], on="source_id", how="left")
        logger.info("Legacy DR10 matched %d / %d non-Gaia candidates.", len(ls_m), len(df))
    else:
        df["ls_sep_arcsec"] = np.nan

    # Step 4: Strictly NON-Gaia vetting — Euclid DR1 MER + Morphology (captures Fornax!)
    logger.info("Cross-matching candidates against Euclid DR1 MER + Morphology...")
    euc_m = crossmatch_points_to_euclid_hats(
        pts,
        ra_col="ra",
        dec_col="dec",
        radius_arcsec=0.80,
        batch_size=35,
        max_workers=4,
    )
    if not euc_m.empty and "source_id" in euc_m.columns:
        euc_m["source_id"] = euc_m["source_id"].astype(str)
        euc_m = euc_m.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
        if "object_id" in euc_m.columns:
            morph = fetch_euclid_morphology_by_ids(
                euc_m["object_id"].dropna().astype(str).tolist(), batch_size=120
            )
            if not morph.empty:
                morph["object_id"] = morph["object_id"].astype(str)
                euc_m["object_id"] = euc_m["object_id"].astype(str)
                euc_m = euc_m.merge(morph, on="object_id", how="left", suffixes=("", "_morph"))
        rename_euc = {}
        for col in euc_m.columns:
            if col != "source_id" and not col.startswith("euc_"):
                rename_euc[col] = f"euc_{col}"
        euc_m = euc_m.rename(columns=rename_euc)
        df = df.merge(euc_m, on="source_id", how="left")
        logger.info("Euclid DR1 matched %d non-Gaia candidates (Fornax/South).", len(euc_m))
    else:
        df["euc_object_id"] = pd.Series(pd.NA, index=df.index, dtype="string")

    # Step 5: Spectroscopic contamination veto via DESI DR1 & SDSS DR18
    for cat_key, cols, prefix in [
        ("desi_dr1_zcat", ["TARGETID", "Z", "SPECTYPE", "ZWARN", "SUBTYPE"], "desi"),
        ("sdss_dr18_specphotoall", ["z", "class", "subclass", "zWarning"], "sdss"),
    ]:
        logger.info("Cross-matching against %s...", cat_key)
        try:
            sm = crossmatch_points_to_lsdb(
                pts,
                catalog_key=cat_key,
                columns=cols,
                ra_col="ra",
                dec_col="dec",
                radius_arcsec=1.5,
                suffixes=("", f"_{prefix}"),
            )
            if not sm.empty:
                sm["source_id"] = sm["source_id"].astype(str)
                dcol = [c for c in sm.columns if c.startswith("_dist_arcsec")]
                if dcol:
                    sm = sm.rename(columns={dcol[0]: f"{prefix}_sep_arcsec"})
                sm = sm.sort_values(f"{prefix}_sep_arcsec").drop_duplicates(subset=["source_id"])
                keep_s = ["source_id", f"{prefix}_sep_arcsec"]
                for orig_c in cols:
                    if orig_c in ("ra", "dec"):
                        continue
                    c_in = f"{orig_c}_{prefix}" if f"{orig_c}_{prefix}" in sm.columns else orig_c
                    if c_in in sm.columns:
                        new_name = f"{prefix}_{orig_c.lower()}"
                        sm = sm.rename(columns={c_in: new_name})
                        keep_s.append(new_name)
                df = df.merge(sm[keep_s], on="source_id", how="left")
        except Exception as exc:  # noqa: BLE001
            logger.warning("Crossmatch %s skipped due to error: %s", cat_key, exc)

    # Step 6: Evaluate strictly NON-Gaia vetting criteria (ZERO Gaia extension features used!)
    n = len(df)
    g_mag = pd.to_numeric(df["g_mag_v35"], errors="coerce").to_numpy(dtype=float)
    is_nss = df["is_nss_any"].fillna(False).astype(bool).to_numpy()
    unrel_g = df["unreliable_g_photometry"].fillna(False).astype(bool).to_numpy()
    astro_sig = pd.to_numeric(df["astro_zero_sig"], errors="coerce").to_numpy(dtype=float)
    pass_kinematic = (~is_nss) & (~unrel_g) & (np.isnan(astro_sig) | (astro_sig <= 4.5))

    # Spectroscopic background/QSO veto (local z < 0.012 GALAXY is a confirmed local UCD)
    desi_z = pd.to_numeric(
        df.get("desi_z", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    desi_zw = pd.to_numeric(
        df.get("desi_zwarn", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    desi_st = (
        df.get("desi_spectype", pd.Series("", index=df.index))
        .fillna("")
        .astype(str)
        .str.upper()
        .to_numpy()
    )
    sdss_z = pd.to_numeric(
        df.get("sdss_z", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    sdss_zw = pd.to_numeric(
        df.get("sdss_zwarning", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    sdss_cl = (
        df.get("sdss_class", pd.Series("", index=df.index))
        .fillna("")
        .astype(str)
        .str.upper()
        .to_numpy()
    )

    spec_bg_veto = (
        (desi_zw == 0) & ((desi_st == "QSO") | ((desi_st == "GALAXY") & (desi_z > 0.012)))
    ) | ((sdss_zw == 0) & ((sdss_cl == "QSO") | ((sdss_cl == "GALAXY") & (sdss_z > 0.012))))
    spec_local_confirmed = (
        (desi_zw == 0) & (desi_st == "GALAXY") & (desi_z >= 0.0008) & (desi_z <= 0.012)
    ) | ((sdss_zw == 0) & (sdss_cl == "GALAXY") & (sdss_z >= 0.0008) & (sdss_z <= 0.012))

    # Legacy DR10.1 + unWISE compact old-SSP check (for Virgo/Fornax/north-south overlap)
    ls_sep = pd.to_numeric(
        df.get("ls_sep_arcsec", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_has = np.isfinite(ls_sep) & (ls_sep <= 1.2)
    ls_sr = pd.to_numeric(
        df.get("ls_shape_r", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_gr = pd.to_numeric(
        df.get("ls_g_minus_r", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_zw1 = pd.to_numeric(
        df.get("ls_z_minus_w1_ab", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_w12 = pd.to_numeric(
        df.get("ls_w1_minus_w2_vega", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_w2s = pd.to_numeric(
        df.get("ls_w2_snr", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)

    pass_ls_vet = (
        ls_has
        & (np.isnan(ls_sr) | (ls_sr <= 1.2))
        & (np.isnan(ls_gr) | ((ls_gr >= 0.35) & (ls_gr <= 1.15)))
        & (np.isnan(ls_zw1) | (ls_zw1 <= 0.45))
        & (
            ~(
                np.isfinite(ls_w12)
                & np.isfinite(ls_w2s)
                & (ls_w2s >= 5.0)
                & (ls_w12 > 0.50)
                & (np.isnan(ls_zw1) | (ls_zw1 > -0.50))
            )
        )
    )

    # Euclid DR1 VIS + NISP check (captures Fornax candidates with 0.1" resolution!)
    euc_re = pd.to_numeric(
        df.get("euc_sersic_sersic_vis_radius", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_fwhm = pd.to_numeric(
        df.get("euc_fwhm", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_ell = pd.to_numeric(
        df.get("euc_ellipticity", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_has = df.get("euc_object_id", pd.Series(pd.NA, index=df.index)).notna().to_numpy()
    pass_euc_vet = (
        euc_has
        & (
            (np.isfinite(euc_re) & (euc_re >= 0.06) & (euc_re <= 1.5))
            | (np.isfinite(euc_fwhm) & (euc_fwhm >= 0.19) & (euc_fwhm <= 1.8))
        )
        & (np.isnan(euc_ell) | (euc_ell <= 0.45))
    )

    # Note: Dumont+2022 Cen A is south of Legacy DR10.1 (Dec ~ -43 deg, some outside DR10.1);
    # Dumont+2022 already applied PISCeS/Magellan + HST + NIR color + host proximity selection.
    is_dumont_cena = df["primary_bibcode"].astype(str).eq("2022ApJ...929..147D").to_numpy()
    pass_non_gaia_morph_sed = pass_euc_vet | pass_ls_vet | (is_dumont_cena & (~ls_has))

    # Final vetted non-Gaia anchor tag (14.0 <= G <= 21.5)
    vetted = (
        np.isfinite(g_mag)
        & (g_mag >= 14.0)
        & (g_mag <= 21.5)
        & pass_kinematic
        & (~spec_bg_veto)
        & pass_non_gaia_morph_sed
    )
    vet_tier = np.where(
        ~vetted,
        "rejected_or_unvetted",
        np.where(
            spec_local_confirmed,
            "newly_spec_local_confirmed",
            np.where(
                pass_euc_vet,
                "euclid_vetted",
                np.where(pass_ls_vet, "legacy_host_vetted", "pisces_cena_host_vetted"),
            ),
        ),
    )

    df["pass_kinematic_vet"] = pass_kinematic
    df["spec_bg_veto"] = spec_bg_veto
    df["spec_local_confirmed"] = spec_local_confirmed
    df["pass_legacy_vet"] = pass_ls_vet
    df["pass_euclid_vet"] = pass_euc_vet
    df["is_vetted_non_gaia_cand"] = vetted
    df["vet_tier"] = vet_tier
    assert len(df) == n

    out_pq = S07_DIR / "s07c1_non_gaia_candidates_dr4_v1.parquet"
    df.to_parquet(out_pq, index=False)

    # Build clean per-bibcode summary CSV
    rows = []
    for bib, grp in df.groupby("primary_bibcode"):
        v = grp["is_vetted_non_gaia_cand"]
        gv = grp.loc[v, "g_mag_v35"]
        rows.append(
            {
                "primary_bibcode": str(bib),
                "n_dr4_matched": int(len(grp)),
                "n_spec_bg_veto": int(grp["spec_bg_veto"].sum()),
                "n_spec_local_new": int(grp["spec_local_confirmed"].sum()),
                "n_kinematic_pass": int(grp["pass_kinematic_vet"].sum()),
                "n_euclid_vetted": int((v & grp["pass_euclid_vet"]).sum()),
                "n_legacy_vetted": int((v & grp["pass_legacy_vet"]).sum()),
                "n_vetted_total": int(v.sum()),
                "n_vetted_no_voggel_overlap": int((v & (~grp["also_in_voggel2020"])).sum()),
                "n_vetted_g_gt_20": int((v & (grp["g_mag_v35"] > 20.0)).sum()),
                "n_vetted_g_gt_20p5": int((v & (grp["g_mag_v35"] > 20.5)).sum()),
                "med_g_vetted": float(gv.median()) if len(gv) else np.nan,
            }
        )
    sum_df = pd.DataFrame(rows).sort_values("n_vetted_total", ascending=False)
    sum_csv = REC_DIR / "s07c1_faint_ucd_anchor_summary.csv"
    sum_df.to_csv(sum_csv, index=False)

    record_outputs(
        outputs=[out_pq, sum_csv],
        inputs=[UCD_DB_PATH, BENCHMARK_STORAGE_DIR / "s01_confirmed_ucds_dr4_v1.parquet"],
    )

    logger.info("Phase 7C.1 Faint UCD Anchor Summary:\n%s", sum_df.to_string(index=False))
    logger.info(
        "TOTAL vetted_non_gaia_cand: %d (zero-Voggel: %d; G>20.0: %d; "
        "G>20.5: %d; newly DESI/SDSS local-z: %d)",
        int(df["is_vetted_non_gaia_cand"].sum()),
        int((df["is_vetted_non_gaia_cand"] & (~df["also_in_voggel2020"])).sum()),
        int((df["is_vetted_non_gaia_cand"] & (df["g_mag_v35"] > 20.0)).sum()),
        int((df["is_vetted_non_gaia_cand"] & (df["g_mag_v35"] > 20.5)).sum()),
        int(df["spec_local_confirmed"].sum()),
    )


if __name__ == "__main__":
    main()
