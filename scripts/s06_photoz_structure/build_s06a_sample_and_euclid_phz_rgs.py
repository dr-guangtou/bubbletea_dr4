"""Build the Stage 6A master sample and audit Euclid DR1 PHZ and NISP RGS spectra.

Curates a 39-object Euclid DR1 + SPHEREx + Gaia DR4 XP sample:
  - 12 bright Gold lonely-UCD candidates (8 South + 4 North, e <= 0.18)
  - 1 Silver lonely-UCD candidate (South)
  - 8 confirmed Fornax UCDs (z = 0.0046)
  - 12 stratified DESI DR1 / SDSS DR18 compact galaxies (z = 0.005-0.35, outside NEP Deep)
  - 6 clean Milky Way K/M calibration stars (18.5 <= G <= 20.0, 1.0 <= BP-RP <= 2.0)

Queries Euclid DR1 TAP by primary-key ``object_id`` for MER fluxes/errors, official PHZ
photo-z PDFs (601 bins), PHZ classifications, SPE grism redshifts/classifications, and
downloads 1-D NISP Red Grism (RGS, 1.21-1.89 um) spectra via ESA DataLink. Also attaches
Legacy DR10 / Pan-STARRS1 optical photometry, AllWISE W1/W2, and SFD/SF11 E(B-V).

Outputs (under ``~/data/gaia/storage/s06_photoz/``):
  - ``s06a_master_sample_v1.parquet``
  - ``s06a_euclid_phz_spe_v1.parquet``
  - ``s06a_euclid_phz_pdf_v1.npz``
  - ``s06a_euclid_rgs_summary_v1.parquet``
  - ``euclid_rgs/SPECTRA_RGS_<source_id>.fits``
"""

from __future__ import annotations

import io
import logging
import time
import zipfile

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table

from bubbletea_dr4.config import STORAGE_DIR

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s06a_sample_euclid")

S06_DIR = STORAGE_DIR / "s06_photoz"
RGS_DIR = S06_DIR / "euclid_rgs"
EUCLID_TAP_SYNC = "https://eas.esac.esa.int/tap-server/tap/sync"
EUCLID_DATALINK = "https://eas.esac.esa.int/sas-dd/data"
IRSA_TAP_SYNC = "https://irsa.ipac.caltech.edu/TAP/sync"
MAST_PS1_CONE = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"
NOIRLAB_TAP_SYNC = "https://datalab.noirlab.edu/tap/sync"


def tap_csv(url: str, adql: str, *, timeout: int = 120, retries: int = 4) -> pd.DataFrame:
    """Execute a synchronous TAP ADQL query returning a DataFrame."""
    for attempt in range(retries):
        try:
            resp = requests.post(
                url,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                headers={"Connection": "close"},
                timeout=timeout,
            )
            if resp.status_code == 200 and resp.text.strip():
                return pd.read_csv(io.StringIO(resp.text))
            logger.warning("TAP %s HTTP %d (attempt %d)", url, resp.status_code, attempt + 1)
        except Exception as exc:  # noqa: BLE001
            logger.warning("TAP %s error (attempt %d): %s", url, attempt + 1, str(exc)[:120])
        time.sleep(2.5 * (attempt + 1))
    return pd.DataFrame()


def tap_votable_table(url: str, adql: str, *, timeout: int = 180, retries: int = 4) -> Table:
    """Execute a synchronous TAP ADQL query returning an Astropy Table (preserves array cols)."""
    for attempt in range(retries):
        try:
            resp = requests.post(
                url,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "QUERY": adql},
                headers={"Connection": "close"},
                timeout=timeout,
            )
            if resp.status_code == 200 and len(resp.content) > 100:
                return Table.read(io.BytesIO(resp.content), format="votable")
            logger.warning("TAP VOT %s HTTP %d (attempt %d)", url, resp.status_code, attempt + 1)
        except Exception as exc:  # noqa: BLE001
            logger.warning("TAP VOT %s error (attempt %d): %s", url, attempt + 1, str(exc)[:120])
        time.sleep(3.0 * (attempt + 1))
    return Table()


def curate_master_sample() -> pd.DataFrame:
    """Assemble the 39-object Stage 6A sample from verified local Stage 4/5 catalogs."""
    t5 = pd.read_parquet(STORAGE_DIR / "s05_spherex" / "s05d_targets_and_controls_v1.parquet")
    t5["source_id"] = t5["source_id"].astype(str)

    # 1. Science targets: 12 bright Gold + 1 Silver
    sci = t5[t5["group"].isin(["Gold_South", "Gold_North", "Silver_South"])].copy()
    sci["spec_z_true"] = np.nan
    sci["spec_class_true"] = "CANDIDATE"
    sci["sample_role"] = "science"

    # Attach euclid_object_id for science targets from Stage 4B/5C MER tables
    mer_s = pd.read_parquet(STORAGE_DIR / "s04_bright" / "s04b_bright_euclid_mer_v1.parquet")
    mer_s["source_id"] = mer_s["source_id"].astype(str)
    nb = pd.read_parquet(STORAGE_DIR / "s05_euclid_north" / "s05c_euclid_north_bright_v1.parquet")
    nb["source_id"] = nb["source_id"].astype(str)
    id_map: dict[str, int] = {}
    for df_m in (mer_s, nb):
        col_id = "object_id_euclid" if "object_id_euclid" in df_m.columns else "euclid_object_id"
        for sid, oid in zip(df_m["source_id"], df_m[col_id], strict=False):
            if pd.notna(oid):
                id_map[str(sid)] = int(oid)
    sci["euclid_object_id"] = sci["source_id"].map(id_map)

    # 2. Confirmed Fornax UCDs (8 total, including Stage 5D control 4860287422830497664)
    ucd_all = pd.read_parquet(
        STORAGE_DIR / "s04_pilot" / "s04a_fornax_ucd_euclid_benchmark_v1.parquet"
    )
    ucd_all["source_id"] = ucd_all["source_id"].astype(str)
    ucd_clean = ucd_all[
        ucd_all["object_id_euclid"].notna()
        & (ucd_all["euclid_vis_det"] == 1)
        & (ucd_all["g_mag_v35"] >= 19.0)
        & (ucd_all["g_mag_v35"] <= 20.6)
        & (ucd_all["euclid_ellipticity"] <= 0.25)
    ].copy()
    # Keep 4860287422830497664 first, then 7 evenly spaced in magnitude with good Legacy/Euclid data
    ucd_clean["is_s05d"] = ucd_clean["source_id"] == "4860287422830497664"
    ucd_clean = ucd_clean.sort_values(
        ["is_s05d", "euclid_ie_mag"], ascending=[False, True]
    ).reset_index(drop=True)
    # Pick 4860287422830497664 + 7 others spread across brightness/size
    keep_ucd_idx = [0]
    rem_idx = list(range(1, len(ucd_clean)))
    pick_step = np.linspace(0, len(rem_idx) - 1, 7).round().astype(int)
    for k in pick_step:
        keep_ucd_idx.append(rem_idx[int(k)])
    ucd_sel = ucd_clean.iloc[keep_ucd_idx].copy()
    ucd_rows = pd.DataFrame(
        {
            "source_id": ucd_sel["source_id"].values,
            "group": "Control_FornaxUCD",
            "sample_role": "control_ucd",
            "ra": ucd_sel["ra"].astype(float).values,
            "dec": ucd_sel["dec"].astype(float).values,
            "g_mag_v35": ucd_sel["g_mag_v35"].astype(float).values,
            "bp_rp": ucd_sel["bp_rp"].astype(float).values,
            "euclid_object_id": ucd_sel["object_id_euclid"].astype("int64").values,
            "euclid_ie_mag": ucd_sel["euclid_ie_mag"].astype(float).values,
            "euclid_ie_minus_ye": ucd_sel["euclid_ie_minus_ye"].astype(float).values,
            "euclid_ye_minus_je": ucd_sel["euclid_ye_minus_je"].astype(float).values,
            "euclid_je_minus_he": ucd_sel["euclid_je_minus_he"].astype(float).values,
            "euclid_sersic_re_arcsec": ucd_sel["euclid_sersic_re_arcsec"].astype(float).values,
            "euclid_ellipticity": ucd_sel["euclid_ellipticity"].astype(float).values,
            "spec_z_true": np.where(
                ucd_sel["lit_rv_kms"].notna(),
                ucd_sel["lit_rv_kms"].astype(float) / 299792.458,
                0.0046,
            ),
            "spec_class_true": "UCD",
            "lit_re_arcsec": ucd_sel["re_arcsec"].astype(float).values,
            "lit_dist_mpc": ucd_sel["distance_mpc"].astype(float).values,
            "ebv_sfd": ucd_sel["EBV_ls"].astype(float).values,
        }
    )

    # 3. Stratified DESI/SDSS compact galaxies in Euclid-North (12 total, outside NEP Deep)
    gal_pool = nb[
        (nb["spec_class_best"] == "GALAXY")
        & nb["spec_z_best"].notna()
        & (nb["spec_z_best"] > 0.004)
        & (nb["spec_z_best"] <= 0.35)
        & nb["object_id_euclid"].notna()
        & (nb["euclid_vis_det"] == 1)
        & (nb["euclid_ellipticity"] <= 0.35)
        & (nb["euclid_sersic_re_arcsec"] <= 1.2)
        & ~((nb["ra"] > 250.0) & (nb["dec"] > 58.0))  # exclude NEP Deep (>3000 SPHEREx exp)
    ].copy()
    # Always include our Stage 5D control 1682168780937040128 (z=0.1038)
    s05d_gal_sid = "1682168780937040128"
    z_bins = [
        ("z_0p005_0p05", 0.004, 0.05, 3),
        ("z_0p05_0p10", 0.05, 0.10, 3),
        ("z_0p10_0p20", 0.10, 0.20, 3),
        ("z_0p20_0p35", 0.20, 0.35, 3),
    ]
    picked_gals = []
    for _bname, zlo, zhi, n_want in z_bins:
        sub = gal_pool[(gal_pool["spec_z_best"] >= zlo) & (gal_pool["spec_z_best"] < zhi)].copy()
        # Prefer compact, low-ellipticity galaxies closest to UCD-like morphology
        sub["is_s05d"] = sub["source_id"] == s05d_gal_sid
        sub = sub.sort_values(
            ["is_s05d", "euclid_sersic_re_arcsec", "euclid_ellipticity"],
            ascending=[False, True, True],
        )
        # Keep unique objects spread slightly in redshift within bin
        chosen = []
        if (sub["is_s05d"]).any():
            chosen.append(sub[sub["is_s05d"]].iloc[0])
            sub = sub[~sub["is_s05d"]]
        sub_top = sub.head(max(n_want * 4, 12)).sort_values("spec_z_best")
        n_rem = n_want - len(chosen)
        if n_rem > 0 and len(sub_top) > 0:
            idxs = np.linspace(0, len(sub_top) - 1, min(n_rem, len(sub_top))).round().astype(int)
            for idx in idxs:
                chosen.append(sub_top.iloc[int(idx)])
        picked_gals.extend(chosen)

    gal_sel = pd.DataFrame(picked_gals).drop_duplicates("source_id").reset_index(drop=True)
    gal_rows = pd.DataFrame(
        {
            "source_id": gal_sel["source_id"].values,
            "group": "Control_SpecGal",
            "sample_role": "control_galaxy",
            "ra": gal_sel["ra"].astype(float).values,
            "dec": gal_sel["dec"].astype(float).values,
            "g_mag_v35": gal_sel["g_mag_v35"].astype(float).values,
            "bp_rp": gal_sel["bp_rp"].astype(float).values,
            "euclid_object_id": gal_sel["object_id_euclid"].astype("int64").values,
            "euclid_ie_mag": gal_sel["euclid_ie_mag"].astype(float).values,
            "euclid_ie_minus_ye": gal_sel["euclid_ie_minus_ye"].astype(float).values,
            "euclid_ye_minus_je": gal_sel["euclid_ye_minus_je"].astype(float).values,
            "euclid_je_minus_he": gal_sel["euclid_je_minus_he"].astype(float).values,
            "euclid_sersic_re_arcsec": gal_sel["euclid_sersic_re_arcsec"].astype(float).values,
            "euclid_ellipticity": gal_sel["euclid_ellipticity"].astype(float).values,
            "spec_z_true": gal_sel["spec_z_best"].astype(float).values,
            "spec_class_true": "GALAXY",
            "lit_re_arcsec": np.nan,
            "lit_dist_mpc": np.nan,
            "ebv_sfd": np.nan,
        }
    )

    # 4. Clean Milky Way K/M calibration stars (6 total, UCD-like G and BP-RP colors)
    cs_g = pd.read_parquet(STORAGE_DIR / "s04_pilot" / "s04a_pilot_calibration_stars_v1.parquet")
    cs_m = pd.read_parquet(STORAGE_DIR / "s04_pilot" / "s04a_cal_stars_euclid_mer_v1.parquet")
    cs_g["source_id"] = cs_g["source_id"].astype(str)
    cs_m["source_id"] = cs_m["source_id"].astype(str)
    cs = cs_g.merge(cs_m, on="source_id", suffixes=("", "_mer"))
    cs["pm_tot"] = np.hypot(cs["pmra"].fillna(0.0), cs["pmdec"].fillna(0.0))
    cs_clean = cs[
        (cs["phot_g_mean_mag"] >= 18.6)
        & (cs["phot_g_mean_mag"] <= 19.9)
        & (cs["bp_rp"] >= 1.05)
        & (cs["bp_rp"] <= 2.10)
        & (cs["ruwe"] < 1.15)
        & (~cs["blended"].fillna(False))
        & (cs["pm_tot"] > 5.0)
        & cs["object_id_euclid"].notna()
        & (cs["vis_det_euclid"] == 1)
        & (cs["flux_detection_total_euclid"] > 0)
        & (cs["flux_h_templfit_euclid"] > 0)
    ].sort_values("bp_rp")
    star_idxs = np.linspace(0, len(cs_clean) - 1, 6).round().astype(int)
    st_sel = cs_clean.iloc[star_idxs].copy().reset_index(drop=True)
    ie_st = 23.9 - 2.5 * np.log10(st_sel["flux_detection_total_euclid"].astype(float))
    ye_st = 23.9 - 2.5 * np.log10(st_sel["flux_y_templfit_euclid"].astype(float))
    je_st = 23.9 - 2.5 * np.log10(st_sel["flux_j_templfit_euclid"].astype(float))
    he_st = 23.9 - 2.5 * np.log10(st_sel["flux_h_templfit_euclid"].astype(float))
    star_rows = pd.DataFrame(
        {
            "source_id": st_sel["source_id"].values,
            "group": "Control_MWStar",
            "sample_role": "control_star",
            "ra": st_sel["ra"].astype(float).values,
            "dec": st_sel["dec"].astype(float).values,
            "g_mag_v35": st_sel["phot_g_mean_mag"].astype(float).values,
            "bp_rp": st_sel["bp_rp"].astype(float).values,
            "euclid_object_id": st_sel["object_id_euclid"].astype("int64").values,
            "euclid_ie_mag": ie_st.values,
            "euclid_ie_minus_ye": (ie_st - ye_st).values,
            "euclid_ye_minus_je": (ye_st - je_st).values,
            "euclid_je_minus_he": (je_st - he_st).values,
            "euclid_sersic_re_arcsec": 0.0,
            "euclid_ellipticity": st_sel["ellipticity_euclid"].astype(float).values,
            "spec_z_true": 0.0,
            "spec_class_true": "STAR",
            "lit_re_arcsec": 0.0,
            "lit_dist_mpc": 0.0,
            "ebv_sfd": np.nan,
        }
    )

    # Combine science + controls into uniform schema
    sci_rows = pd.DataFrame(
        {
            "source_id": sci["source_id"].values,
            "group": sci["group"].values,
            "sample_role": sci["sample_role"].values,
            "ra": sci["ra"].astype(float).values,
            "dec": sci["dec"].astype(float).values,
            "g_mag_v35": sci["g_mag_v35"].astype(float).values,
            "bp_rp": sci["bp_rp"].astype(float).values,
            "euclid_object_id": sci["euclid_object_id"].astype("int64").values,
            "euclid_ie_mag": sci["euclid_ie_mag"].astype(float).values,
            "euclid_ie_minus_ye": sci["euclid_ie_minus_ye"].astype(float).values,
            "euclid_ye_minus_je": sci["euclid_ye_minus_je"].astype(float).values,
            "euclid_je_minus_he": sci["euclid_je_minus_he"].astype(float).values,
            "euclid_sersic_re_arcsec": sci["euclid_sersic_re_arcsec"].astype(float).values,
            "euclid_ellipticity": sci["euclid_ellipticity"].astype(float).values,
            "spec_z_true": np.nan,
            "spec_class_true": "CANDIDATE",
            "lit_re_arcsec": np.nan,
            "lit_dist_mpc": np.nan,
            "ebv_sfd": np.nan,
        }
    )

    master = pd.concat([sci_rows, ucd_rows, gal_rows, star_rows], ignore_index=True)
    master = master.drop_duplicates("source_id").reset_index(drop=True)
    logger.info(
        "Curated %d master objects: %s",
        len(master),
        master["group"].value_counts().to_dict(),
    )
    return master


def query_euclid_mer_phz_spe(master: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    """Query Euclid DR1 MER exact fluxes, PHZ PDFs/classes, and SPE redshifts by object_id."""
    oid_list = ", ".join(str(int(x)) for x in master["euclid_object_id"].dropna().unique())

    # 1. Exact MER photometry (uJy) + errors
    logger.info("Querying Euclid DR1 MER exact fluxes for %d objects...", len(master))
    adql_mer = f"""
    SELECT object_id, tile_index, right_ascension, declination,
           flux_detection_total, fluxerr_detection_total,
           flux_vis_2fwhm_aper, fluxerr_vis_2fwhm_aper,
           flux_y_2fwhm_aper, fluxerr_y_2fwhm_aper,
           flux_j_2fwhm_aper, fluxerr_j_2fwhm_aper,
           flux_h_2fwhm_aper, fluxerr_h_2fwhm_aper,
           flux_y_templfit, fluxerr_y_templfit,
           flux_j_templfit, fluxerr_j_templfit,
           flux_h_templfit, fluxerr_h_templfit,
           flux_vis_sersic, fluxerr_vis_sersic,
           point_like_prob, spurious_prob, det_quality_flag
    FROM dr1.mer_catalogue_wide_survey
    WHERE object_id IN ({oid_list})
    """
    df_mer = tap_csv(EUCLID_TAP_SYNC, adql_mer)
    logger.info("  MER rows returned: %d", len(df_mer))

    # 2. Official Euclid DR1 PHZ photo-z + 601-bin PDF (VOTable preserves array columns!)
    logger.info("Querying Euclid DR1 PHZ photo-z + 601-bin PDFs...")
    adql_phz = f"""
    SELECT object_id, phz_median, phz_mode_1, phz_mode_1_area,
           phz_70_int, phz_90_int, phz_95_int, phz_flags, best_chi2,
           phz_pdf
    FROM dr1.phz_photo_z_wide
    WHERE object_id IN ({oid_list})
    """
    tbl_phz = tap_votable_table(EUCLID_TAP_SYNC, adql_phz)
    phz_rows = []
    pdf_dict: dict[str, np.ndarray] = {}
    for row in tbl_phz:
        oid = int(row["object_id"])
        p70 = np.asarray(row["phz_70_int"], dtype=float).ravel()
        p95 = np.asarray(row["phz_95_int"], dtype=float).ravel()
        pdf = np.asarray(row["phz_pdf"], dtype=float).ravel()
        if pdf.size == 601:
            pdf_dict[str(oid)] = pdf
        phz_rows.append(
            {
                "object_id": oid,
                "phz_median": float(row["phz_median"])
                if np.isfinite(row["phz_median"])
                else np.nan,
                "phz_mode_1": float(row["phz_mode_1"])
                if np.isfinite(row["phz_mode_1"])
                else np.nan,
                "phz_70_lo": float(p70[0]) if p70.size >= 2 else np.nan,
                "phz_70_hi": float(p70[1]) if p70.size >= 2 else np.nan,
                "phz_95_lo": float(p95[0]) if p95.size >= 2 else np.nan,
                "phz_95_hi": float(p95[1]) if p95.size >= 2 else np.nan,
                "phz_flags": int(row["phz_flags"]) if np.isfinite(row["phz_flags"]) else -1,
                "phz_best_chi2": (
                    float(row["best_chi2"]) if np.isfinite(row["best_chi2"]) else np.nan
                ),
            }
        )
    df_phz = pd.DataFrame(phz_rows)
    logger.info("  PHZ rows returned: %d (PDFs: %d)", len(df_phz), len(pdf_dict))

    # 3. Euclid DR1 PHZ classification
    adql_cls = f"""
    SELECT object_id, phz_classification, phz_star_prob, phz_gal_prob,
           phz_qso_prob, phz_glob_cl_prob
    FROM dr1.phz_classification_wide
    WHERE object_id IN ({oid_list})
    """
    df_cls = tap_csv(EUCLID_TAP_SYNC, adql_cls)
    logger.info("  PHZ class rows returned: %d", len(df_cls))

    # 4. Euclid DR1 NISP Red Grism SPE redshifts + classification + spectra_source_wide
    adql_spe = f"""
    SELECT object_id, spe_z, spe_z_err, spe_z_prob, spe_z_rel,
           spe_cont_snr, spe_z_reduced_chi2, spe_subclass
    FROM dr1.spectro_z_spe_galaxy_candidates_wide
    WHERE object_id IN ({oid_list}) AND spe_rank = 0
    """
    df_spe = tap_csv(EUCLID_TAP_SYNC, adql_spe)
    if not df_spe.empty:
        df_spe = df_spe.drop_duplicates("object_id")

    adql_scls = f"""
    SELECT object_id, spe_class, spe_gal_prob, spe_star_prob, spe_qso_prob
    FROM dr1.spectro_z_spe_classification_wide
    WHERE object_id IN ({oid_list})
    """
    df_scls = tap_csv(EUCLID_TAP_SYNC, adql_scls)
    if not df_scls.empty:
        df_scls = df_scls.drop_duplicates("object_id")

    adql_ss = f"""
    SELECT source_id AS object_id, file_name AS rgs_file_name, dith_num AS rgs_dith_num
    FROM dr1.spectra_source_wide
    WHERE source_id IN ({oid_list})
    """
    df_ss = tap_csv(EUCLID_TAP_SYNC, adql_ss)
    if not df_ss.empty:
        df_ss = df_ss.drop_duplicates("object_id")
    logger.info(
        "  SPE rows: %d | SPE class: %d | spectra_source: %d",
        len(df_spe),
        len(df_scls),
        len(df_ss),
    )

    out = master[["source_id", "euclid_object_id"]].rename(
        columns={"euclid_object_id": "object_id"}
    )
    for sub in (df_mer, df_phz, df_cls, df_spe, df_scls, df_ss):
        if not sub.empty and "object_id" in sub.columns:
            sub = sub.drop_duplicates("object_id")
            out = out.merge(sub, on="object_id", how="left")
    return out, pdf_dict


def download_euclid_rgs_spectra(euclid_df: pd.DataFrame, master: pd.DataFrame) -> pd.DataFrame:
    """Download 1-D Euclid NISP RGS spectra via ESA DataLink for science + key controls."""
    RGS_DIR.mkdir(parents=True, exist_ok=True)
    m = master[["source_id", "group", "sample_role", "euclid_object_id", "spec_z_true"]].merge(
        euclid_df[["source_id", "rgs_file_name", "spe_z", "spe_z_prob", "spe_class"]],
        on="source_id",
        how="left",
    )
    # Download RGS for all 13 science targets + up to 4 UCDs + 6 galaxies + 2 stars
    want_sids = set(m[m["sample_role"] == "science"]["source_id"])
    for role, nmax in [("control_ucd", 4), ("control_galaxy", 6), ("control_star", 2)]:
        sub = m[(m["sample_role"] == role) & m["rgs_file_name"].notna()].head(nmax)
        want_sids.update(sub["source_id"].tolist())

    rows = []
    for r in m.itertuples():
        sid = str(r.source_id)
        oid = int(r.euclid_object_id) if pd.notna(r.euclid_object_id) else None
        if sid not in want_sids or oid is None:
            continue
        out_fits = RGS_DIR / f"SPECTRA_RGS_{sid}.fits"
        if not out_fits.exists():
            params = {
                "ID": str(oid),
                "RELEASE": "dr1",
                "RETRIEVAL_TYPE": "SPECTRA_RGS",
                "USE_ZIP_ALWAYS": "true",
                "TAPCLIENT": "BUBBLETEA_DR4",
            }
            ok = False
            for attempt in range(3):
                try:
                    resp = requests.get(
                        EUCLID_DATALINK,
                        params=params,
                        headers={"Connection": "close"},
                        timeout=90,
                    )
                    if resp.status_code == 200 and len(resp.content) > 200:
                        if resp.content[:2] == b"PK":
                            with zipfile.ZipFile(io.BytesIO(resp.content)) as zf:
                                fits_names = [n for n in zf.namelist() if n.endswith(".fits")]
                                if fits_names:
                                    out_fits.write_bytes(zf.read(fits_names[0]))
                                    ok = True
                                    break
                        elif resp.content.startswith(b"SIMPLE"):
                            out_fits.write_bytes(resp.content)
                            ok = True
                            break
                except Exception as exc:  # noqa: BLE001
                    logger.warning(
                        "RGS fetch %s attempt %d error: %s", sid, attempt + 1, str(exc)[:80]
                    )
                time.sleep(2.0 * (attempt + 1))
            if not ok:
                logger.warning("[%s] No RGS FITS returned for euclid_id=%s", sid, oid)
                continue

        # Parse RGS 1-D spectrum QA metrics
        try:
            with fits.open(out_fits) as hdul:
                tbl = Table(hdul[1].data)
            wl_um = np.asarray(tbl["WAVELENGTH"], dtype=float) / 1e4
            sig = np.asarray(tbl["SIGNAL"], dtype=float)
            var = np.asarray(tbl["VAR"], dtype=float)
            mask = np.asarray(tbl["MASK"], dtype=int)
            ndith = np.asarray(tbl["NDITH"], dtype=int)
            good = (
                ((mask & (1 | 64)) == 0)
                & (ndith > 0)
                & np.isfinite(sig)
                & np.isfinite(var)
                & (var > 0)
            )
            err = np.sqrt(np.where(var > 0, var, np.nan))
            snr_pix = sig[good] / err[good]
            # Convert f_lambda (1e-16 erg/s/cm2/A) to f_nu (uJy) for direct check vs Euclid/SPHEREx:
            # f_nu [uJy] = 3.33564e4 * (lambda_um)^2 * (f_lambda / 1e-16) * 1e-16?
            # f_nu[uJy] = 3.33564e4 * (wl_um^2 * 1e8) * (sig * 1e-16) * 1e6
            #           = 333.564095 * wl_um^2 * sig
            f_ujy = 333.564095 * (wl_um**2) * sig
            # Weighted mean in 1.25-1.50 um vs 1.60-1.85 um
            b_lo = good & (wl_um >= 1.25) & (wl_um <= 1.50)
            b_hi = good & (wl_um >= 1.60) & (wl_um <= 1.85)
            f_lo = float(np.nanmedian(f_ujy[b_lo])) if b_lo.any() else np.nan
            f_hi = float(np.nanmedian(f_ujy[b_hi])) if b_hi.any() else np.nan
            # Max single-bin emission-line S/N above rolling continuum
            if good.sum() >= 30:
                cont = pd.Series(sig[good]).rolling(25, center=True, min_periods=5).median().values
                line_snr = (sig[good] - cont) / err[good]
                max_line_snr = float(np.nanmax(line_snr))
                wl_max_line = float(wl_um[good][int(np.nanargmax(line_snr))])
            else:
                max_line_snr, wl_max_line = np.nan, np.nan
            rows.append(
                {
                    "source_id": sid,
                    "group": r.group,
                    "euclid_object_id": oid,
                    "rgs_n_good": int(good.sum()),
                    "rgs_n_tot": int(len(wl_um)),
                    "rgs_med_snr_pix": float(np.nanmedian(snr_pix)) if good.any() else np.nan,
                    "rgs_f_1p37_ujy": f_lo,
                    "rgs_f_1p72_ujy": f_hi,
                    "rgs_max_line_snr": max_line_snr,
                    "rgs_wl_max_line_um": wl_max_line,
                    "spe_z": float(r.spe_z) if pd.notna(r.spe_z) else np.nan,
                    "spe_z_prob": float(r.spe_z_prob) if pd.notna(r.spe_z_prob) else np.nan,
                    "spe_class": str(r.spe_class) if pd.notna(r.spe_class) else "",
                }
            )
            logger.info(
                "  [RGS %s] good=%d/%d med_SNR=%.2f F(1.37)=%.1f F(1.72)=%.1f "
                "maxLineSNR=%.1f@%.3fum",
                sid,
                int(good.sum()),
                len(wl_um),
                float(np.nanmedian(snr_pix)) if good.any() else 0.0,
                f_lo,
                f_hi,
                max_line_snr if np.isfinite(max_line_snr) else 0.0,
                wl_max_line if np.isfinite(wl_max_line) else 0.0,
            )
        except Exception as exc:  # noqa: BLE001
            logger.warning("[%s] RGS parse error: %s", sid, exc)
    return pd.DataFrame(rows)


def attach_optical_wise_ebv(master: pd.DataFrame) -> pd.DataFrame:
    """Attach Legacy DR10, Pan-STARRS1, AllWISE W1/W2, and SFD E(B-V) for all 39 objects."""
    df = master.copy()
    # Initialize optical/WISE flux columns in uJy (+ errors in uJy)
    for b in ("ls_g", "ls_r", "ls_i", "ls_z", "ps1_g", "ps1_r", "ps1_i", "ps1_z", "ps1_y"):
        df[f"f_{b}_ujy"] = np.nan
        df[f"e_{b}_ujy"] = np.nan
    for b in ("w1", "w2"):
        df[f"f_{b}_ujy"] = np.nan
        df[f"e_{b}_ujy"] = np.nan
    df["ebv_sf11"] = np.where(df["ebv_sfd"].notna(), 0.86 * df["ebv_sfd"], np.nan)

    # 1. Attach Legacy DR10 fluxes/EBV from local Stage 4/5 tables first (instant, zero network!)
    logger.info("Attaching Legacy DR10 optical fluxes from local Stage 4/5 tables...")
    local_ls: dict[str, dict[str, float]] = {}
    for p_rel in (
        "s04_pilot/s04a_fornax_ucd_euclid_benchmark_v1.parquet",
        "s04_bright/s04b_bright_l3_full_dr4_v1.parquet",
        "s04_bright/s04b_bright_option_d_v1.parquet",
        "s05_spherex/s05d_targets_and_controls_v1.parquet",
    ):
        p_full = STORAGE_DIR / p_rel
        if not p_full.exists():
            continue
        loc = pd.read_parquet(p_full)
        loc["source_id"] = loc["source_id"].astype(str)
        for lr in loc.itertuples():
            sid = str(lr.source_id)
            rec = local_ls.setdefault(sid, {})
            # Exact Tractor nanomaggy fluxes + ivars if present
            for b, bup in (("g", "G"), ("r", "R"), ("i", "I"), ("z", "Z")):
                fl = getattr(lr, f"FLUX_{bup}_ls", getattr(lr, f"FLUX_{bup}", np.nan))
                iv = getattr(lr, f"FLUX_IVAR_{bup}_ls", getattr(lr, f"FLUX_IVAR_{bup}", np.nan))
                if pd.notna(fl) and pd.notna(iv) and float(iv) > 0:
                    rec[f"f_{b}"] = float(fl) * 3.631
                    rec[f"e_{b}"] = (1.0 / np.sqrt(float(iv))) * 3.631
                elif f"f_{b}" not in rec:
                    mg = getattr(lr, f"ls_{b}_mag", getattr(lr, f"ls_{b}_ab", np.nan))
                    if pd.notna(mg) and 10.0 < float(mg) < 25.0:
                        f_ujy = 10.0 ** ((23.9 - float(mg)) / 2.5)
                        rec[f"f_{b}"] = f_ujy
                        rec[f"e_{b}"] = f_ujy * 0.03
            ebv_v = getattr(lr, "EBV_ls", getattr(lr, "EBV", np.nan))
            if pd.notna(ebv_v) and float(ebv_v) >= 0:
                rec["ebv_sfd"] = float(ebv_v)

    for i, r in df.iterrows():
        sid = str(r.source_id)
        ra, dec = float(r.ra), float(r.dec)
        if sid in local_ls:
            rec = local_ls[sid]
            for b in ("g", "r", "i", "z"):
                if f"f_{b}" in rec:
                    df.at[i, f"f_ls_{b}_ujy"] = rec[f"f_{b}"]
                    df.at[i, f"e_ls_{b}_ujy"] = rec[f"e_{b}"]
            if "ebv_sfd" in rec:
                df.at[i, "ebv_sfd"] = rec["ebv_sfd"]
                df.at[i, "ebv_sf11"] = 0.86 * rec["ebv_sfd"]
        elif dec < 32.0:
            # Fallback to Legacy Survey viewer catalog JSON for the 6 calibration stars
            try:
                eps = 3.0 / 3600.0
                cosd = max(np.cos(np.deg2rad(dec)), 0.1)
                resp = requests.get(
                    "https://www.legacysurvey.org/viewer/cat.json",
                    params={
                        "ralo": ra - eps / cosd,
                        "rahi": ra + eps / cosd,
                        "declo": dec - eps,
                        "dechi": dec + eps,
                        "layer": "ls-dr10",
                    },
                    headers={"Connection": "close"},
                    timeout=20,
                )
                if resp.status_code == 200:
                    js = resp.json()
                    rd_list = js.get("rd", [])
                    fl_list = js.get("fluxes", [])
                    if rd_list and fl_list:
                        c0_ls = SkyCoord(ra * u.deg, dec * u.deg)
                        c1_ls = SkyCoord(
                            [p[0] for p in rd_list] * u.deg,
                            [p[1] for p in rd_list] * u.deg,
                        )
                        j_best = int(np.argmin(c0_ls.separation(c1_ls).arcsec))
                        fdict = fl_list[j_best]
                        for b in ("g", "r", "i", "z"):
                            if b in fdict and float(fdict[b]) > 0:
                                f_ujy = float(fdict[b]) * 3.631
                                df.at[i, f"f_ls_{b}_ujy"] = f_ujy
                                df.at[i, f"e_ls_{b}_ujy"] = f_ujy * 0.03
            except Exception:  # noqa: BLE001
                pass

        # 2. Query Pan-STARRS1 DR2 mean photometry for Northern/equatorial targets (dec > -28)
        if dec > -28.0:
            try:
                resp = requests.get(
                    MAST_PS1_CONE,
                    params={"ra": ra, "dec": dec, "radius": 2.0 / 3600.0},
                    headers={"Connection": "close"},
                    timeout=30,
                )
                if resp.status_code == 200 and len(resp.text.splitlines()) > 1:
                    ps = pd.read_csv(io.StringIO(resp.text))
                    c0 = SkyCoord(ra * u.deg, dec * u.deg)
                    c1 = SkyCoord(ps["raMean"].values * u.deg, ps["decMean"].values * u.deg)
                    ps["sep"] = c0.separation(c1).arcsec
                    p0 = ps.sort_values("sep").iloc[0]
                    for b in ("g", "r", "i", "z", "y"):
                        # Use Kron mag for extended/compact systems (fallback to PSF mag for stars)
                        col_m = (
                            f"{b}MeanPSFMag"
                            if r.sample_role == "control_star"
                            else f"{b}MeanKronMag"
                        )
                        col_e = col_m + "Err"
                        mag = float(p0.get(col_m, -999))
                        err = float(p0.get(col_e, -999))
                        if not (10.0 < mag < 24.0):
                            mag = float(p0.get(f"{b}MeanPSFMag", -999))
                            err = float(p0.get(f"{b}MeanPSFMagErr", -999))
                        if 10.0 < mag < 24.0:
                            f_ujy = 10.0 ** ((23.9 - mag) / 2.5)
                            e_mag = max(err, 0.02) if (0.0 < err < 1.0) else 0.05
                            df.at[i, f"f_ps1_{b}_ujy"] = f_ujy
                            df.at[i, f"e_ps1_{b}_ujy"] = f_ujy * (np.log(10.0) / 2.5) * e_mag
            except Exception:  # noqa: BLE001
                pass

        # 3. Query AllWISE W1/W2 (Vega -> AB uJy: W1_AB = W1_Vega + 2.699, W2_AB = W2_Vega + 3.339)
        r_w_deg = 3.0 / 3600.0
        adql_w = f"""
        SELECT TOP 1 ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro
        FROM allwise_p3as_psd
        WHERE CONTAINS(
            POINT('ICRS', ra, dec),
            CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {r_w_deg:.6f})
        ) = 1
        """
        rw = tap_csv(IRSA_TAP_SYNC, adql_w, timeout=30, retries=2)
        if not rw.empty:
            w0 = rw.iloc[0]
            for b, off in (("w1", 2.699), ("w2", 3.339)):
                m_v = float(w0.get(f"{b}mpro", np.nan))
                s_v = float(w0.get(f"{b}sigmpro", np.nan))
                if np.isfinite(m_v) and 5.0 < m_v < 20.0:
                    m_ab = m_v + off
                    f_ujy = 10.0 ** ((23.9 - m_ab) / 2.5)
                    e_m = max(s_v, 0.03) if (np.isfinite(s_v) and s_v > 0) else 0.10
                    df.at[i, f"f_{b}_ujy"] = f_ujy
                    df.at[i, f"e_{b}_ujy"] = f_ujy * (np.log(10.0) / 2.5) * e_m

        # 4. Fallback SFD E(B-V) via IRSA dust API if still missing (high-dec North targets)
        if pd.isna(df.at[i, "ebv_sf11"]):
            try:
                r_dust = requests.get(
                    "https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust",
                    params={"locstr": f"{ra:.5f} {dec:.5f} eq j2000"},
                    headers={"Connection": "close"},
                    timeout=20,
                )
                if r_dust.status_code == 200 and "<meanValueSandF>" in r_dust.text:
                    seg = r_dust.text.split("<meanValueSandF>")[1].split("</meanValueSandF>")[0]
                    val = float(seg.strip().split()[0])
                    df.at[i, "ebv_sf11"] = val
                    df.at[i, "ebv_sfd"] = val / 0.86
            except Exception:  # noqa: BLE001
                df.at[i, "ebv_sf11"] = 0.02

    logger.info(
        "Photometry attached: Legacy=%d, PS1=%d, AllWISE=%d, E(B-V)=%d/%d",
        int(df["f_ls_r_ujy"].notna().sum()),
        int(df["f_ps1_r_ujy"].notna().sum()),
        int(df["f_w1_ujy"].notna().sum()),
        int(df["ebv_sf11"].notna().sum()),
        len(df),
    )
    return df


def main() -> None:
    S06_DIR.mkdir(parents=True, exist_ok=True)
    master = curate_master_sample()
    euc_pq = S06_DIR / "s06a_euclid_phz_spe_v1.parquet"
    pdf_npz = S06_DIR / "s06a_euclid_phz_pdf_v1.npz"
    if euc_pq.exists() and pdf_npz.exists():
        euclid_df = pd.read_parquet(euc_pq)
        euclid_df["source_id"] = euclid_df["source_id"].astype(str)
        logger.info("Loaded cached %s (%d rows).", euc_pq.name, len(euclid_df))
    else:
        euclid_df, pdf_dict = query_euclid_mer_phz_spe(master)
        euclid_df.to_parquet(euc_pq, index=False)
        np.savez_compressed(pdf_npz, **pdf_dict)
        logger.info("Saved Euclid PHZ/SPE table + %d PDFs.", len(pdf_dict))

    rgs_df = download_euclid_rgs_spectra(euclid_df, master)
    rgs_df.to_parquet(S06_DIR / "s06a_euclid_rgs_summary_v1.parquet", index=False)
    logger.info("Saved %d RGS spectrum summaries.", len(rgs_df))

    master_full = attach_optical_wise_ebv(master)
    # Merge key Euclid MER exact fluxes + PHZ/SPE summaries right into master_full
    keep_euc = [
        "source_id",
        "tile_index",
        "flux_detection_total",
        "fluxerr_detection_total",
        "flux_vis_2fwhm_aper",
        "fluxerr_vis_2fwhm_aper",
        "flux_y_2fwhm_aper",
        "fluxerr_y_2fwhm_aper",
        "flux_j_2fwhm_aper",
        "fluxerr_j_2fwhm_aper",
        "flux_h_2fwhm_aper",
        "fluxerr_h_2fwhm_aper",
        "flux_y_templfit",
        "fluxerr_y_templfit",
        "flux_j_templfit",
        "fluxerr_j_templfit",
        "flux_h_templfit",
        "fluxerr_h_templfit",
        "phz_median",
        "phz_70_lo",
        "phz_70_hi",
        "phz_95_lo",
        "phz_95_hi",
        "phz_flags",
        "phz_classification",
        "phz_star_prob",
        "phz_gal_prob",
        "phz_qso_prob",
        "phz_glob_cl_prob",
        "spe_z",
        "spe_z_prob",
        "spe_z_rel",
        "spe_cont_snr",
        "spe_class",
    ]
    keep_euc = [c for c in keep_euc if c in euclid_df.columns]
    master_full = master_full.merge(euclid_df[keep_euc], on="source_id", how="left")
    master_full.to_parquet(S06_DIR / "s06a_master_sample_v1.parquet", index=False)
    logger.info("Saved s06a_master_sample_v1.parquet (%d rows).", len(master_full))


if __name__ == "__main__":
    main()
