"""Phase 7B: Unified non-redshift-prioritized local-volume host galaxy atlas (D <= 50 Mpc).

Combines four authoritative local-Universe galaxy catalogs into a permanent, dual-use master
host atlas (for both Stage 7 lonely-sky exclusion trade-offs and future host-centered UCD /
compact-satellite searches):
  1. LVG — Updated Nearby Galaxy Catalog (Karachentsev et al. 2013, VizieR J/AJ/145/101/catalog;
     D <= 15 Mpc gold-standard TRGB/Cepheid distances, morphology, and tidal index Theta_1).
  2. Cosmicflows-4 (Tully et al. 2023, VizieR J/ApJ/944/94/table2; homogenized non-redshift
     distances from TRGB, Cepheids, masers, SBF, SN Ia/II, TF, FP, plus 1PGC group IDs).
  3. HECATE v1.1 (Kovlakas et al. 2021, VizieR J/MNRAS/506/1896/hecate; D <= 55 Mpc,
     homogeneous 2MASS K_s / WISE stellar masses, optical sizes, morphology, and Ndist flags).
  4. Kourkchi & Tully (2017) local galaxy and group catalog (V_LS < 3500 km/s; group R2t & logM_K).

Distance priority hierarchy (strictly preferring non-redshift distances):
  1. Cosmicflows-4 primary/direct indicators (TRGB > Cepheid > Maser > SBF > SN Ia > combined CF4)
  2. LVG (Karachentsev+13) for D <= 12 Mpc when absent from CF4
  3. Kourkchi & Tully (2017) non-redshift distance
  4. HECATE v1.1 (distinguishing Ndist >= 1 redshift-independent vs flow-model distance)

When Phase 7A's order-6 extragalactic mask (`s07a_order6_gaia_density_dust_v1.parquet`) is present,
also evaluates the full 3-D sky-area trade-off matrix across (D_max, logM_min, R_excl) and
generates the decision figure `fig02_s07b_host_atlas_and_tradeoff.png`.

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07b_local_host_atlas_d50mpc_v1.parquet``
  - ``records/s07_allsky_census/s07b_host_atlas_summary.csv``
  - ``records/s07_allsky_census/s07b_exclusion_tradeoff_matrix.csv``
  - ``figures/s07_allsky_census/fig02_s07b_host_atlas_and_tradeoff.png``
"""

from __future__ import annotations

import logging
import math
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord

from bubbletea_dr4.config import FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.isolation import (
    fetch_vizier_cfa_tsv,
    load_kourkchi_tully_2017,
    stellar_mass_to_halo_r200_kpc,
)
from bubbletea_dr4.plotting import add_panel_label, save_png, use_paper_style

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07b_hosts")

S07_DIR = STORAGE_DIR / "s07_allsky"
RAW_DIR = STORAGE_DIR / "raw"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
FIG_DIR = FIGURES_DIR / "s07_allsky_census"
KT2017_LOCAL_DIR = (
    Path.home()
    / "Dropbox"
    / "work"
    / "data"
    / "bubbletea"
    / "environment_reference"
    / "kourkchi2017"
)

FULL_SKY_DEG2 = 4.0 * math.pi * (180.0 / math.pi) ** 2
ORDER = 6
N_PIX_ORD6 = 12 * (4**ORDER)
PIX_AREA_DEG2 = FULL_SKY_DEG2 / N_PIX_ORD6
M_K_SUN = 3.28  # 2MASS Ks solar absolute magnitude (Vega)
ML_K_FALLBACK = 0.60  # Standard K-band M*/L_K [Msun/Lsun] fallback (Bell+03 / Moster+13)


def dm_to_mpc(dm: np.ndarray | pd.Series) -> np.ndarray:
    """Convert distance modulus DM to Mpc."""
    vals = np.asarray(pd.to_numeric(dm, errors="coerce"), dtype=float)
    return np.where(np.isfinite(vals), 10.0 ** ((vals - 25.0) / 5.0), np.nan)


def morph_class_from_t(t_val: float) -> str:
    """Map de Vaucouleurs Hubble T-type to plain morphological class."""
    if not np.isfinite(t_val):
        return "Unknown"
    if t_val <= -3.0:
        return "Elliptical"
    if t_val < 0.0:
        return "Lenticular_S0"
    if t_val < 8.5:
        return "Spiral"
    return "Irregular_Dwarf"


def fetch_or_load_raw_host_tables() -> tuple[
    pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame
]:
    """Download/cache HECATE (D<=55 Mpc), Cosmicflows-4 (DM<=33.8), LVG, and KT2017."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)

    hec_pq = RAW_DIR / "hecate_v1_1_d55mpc.parquet"
    if hec_pq.exists():
        hec = pd.read_parquet(hec_pq)
    else:
        logger.info("Fetching HECATE v1.1 (D <= 55 Mpc) via VizieR CfA...")
        hec = fetch_vizier_cfa_tsv(
            source="J/MNRAS/506/1896/hecate",
            out_cols=(
                "PGC,HyperLEDA,NED,RAJ2000,DEJ2000,MajAxis,MinAxis,PA,t,i,"
                "HRV,Vvir,Ndist,Fdist,D,Dl68,Dh68,Kmag,W1mag,logLK,logMtot,logMGSW"
            ),
            extra_params={"D": "<=55"},
            timeout_sec=180,
        )
        hec.to_parquet(hec_pq, index=False)
        logger.info("Saved %d HECATE D<=55 Mpc rows.", len(hec))

    cf4_pq = RAW_DIR / "cosmicflows4_d58mpc.parquet"
    if cf4_pq.exists():
        cf4 = pd.read_parquet(cf4_pq)
    else:
        logger.info("Fetching Cosmicflows-4 (DM <= 33.8, ~58 Mpc) via VizieR CfA...")
        cf4 = fetch_vizier_cfa_tsv(
            source="J/ApJ/944/94/table2",
            out_cols=(
                "PGC,1PGC,T17,Vcmb,DM,e_DM,DMsnIa,DMtf,DMfp,DMsbf,DMsnII,"
                "DMtrgb,DMceph,DMmas,RAJ2000,DEJ2000"
            ),
            extra_params={"DM": "<=33.8"},
            timeout_sec=120,
        )
        cf4.to_parquet(cf4_pq, index=False)
        logger.info("Saved %d Cosmicflows-4 rows.", len(cf4))

    lvg_pq = RAW_DIR / "lvg_karachentsev2013.parquet"
    if lvg_pq.exists():
        lvg = pd.read_parquet(lvg_pq)
    else:
        logger.info("Fetching LVG (Karachentsev+2013, J/AJ/145/101/catalog) via VizieR CfA...")
        lvg = fetch_vizier_cfa_tsv(
            source="J/AJ/145/101/catalog",
            out_cols="Name,RAJ2000,DEJ2000,a26,Kmag,TT,HRV,Dist,A26,Ti1,NEDname",
            timeout_sec=120,
        )
        lvg.to_parquet(lvg_pq, index=False)
        logger.info("Saved %d LVG rows.", len(lvg))

    kt_groups, kt_gals = load_kourkchi_tully_2017(KT2017_LOCAL_DIR)
    logger.info(
        "Loaded raw catalogs: HECATE=%d, CF4=%d, LVG=%d, KT17_gals=%d, KT17_groups=%d.",
        len(hec),
        len(cf4),
        len(lvg),
        len(kt_gals),
        len(kt_groups),
    )
    return hec, cf4, lvg, kt_groups, kt_gals


def _cf4_best_method(row: pd.Series) -> str:
    """Identify the highest-precision non-redshift method present in Cosmicflows-4."""
    for col, lbl in (
        ("DMtrgb", "CF4_TRGB"),
        ("DMceph", "CF4_Cepheid"),
        ("DMmas", "CF4_Maser"),
        ("DMsbf", "CF4_SBF"),
        ("DMsnIa", "CF4_SNIa"),
        ("DMsnII", "CF4_SNII"),
        ("DMtf", "CF4_TF"),
        ("DMfp", "CF4_FP"),
    ):
        v = pd.to_numeric(row.get(col, np.nan), errors="coerce")
        if np.isfinite(v) and v > 0:
            return lbl
    return "CF4_Combined"


def build_unified_host_atlas(
    hec: pd.DataFrame,
    cf4: pd.DataFrame,
    lvg: pd.DataFrame,
    kt_groups: pd.DataFrame,
    kt_gals: pd.DataFrame,
    *,
    d_max_mpc: float = 50.0,
    log_m_min: float = 8.5,
) -> pd.DataFrame:
    """Build deduplicated, non-redshift-prioritized D <= 50 Mpc local host galaxy atlas."""
    # 1. Start from HECATE as homogeneous photometric/morphological backbone (keyed by PGC)
    h = pd.DataFrame(
        {
            "pgc": pd.to_numeric(hec["PGC"], errors="coerce"),
            "name": hec["NED"]
            .replace("", np.nan)
            .fillna(hec["HyperLEDA"])
            .fillna("")
            .astype(str)
            .str.strip(),
            "ra_deg": pd.to_numeric(hec["RAJ2000"], errors="coerce"),
            "dec_deg": pd.to_numeric(hec["DEJ2000"], errors="coerce"),
            "dist_hec_mpc": pd.to_numeric(hec["D"], errors="coerce"),
            "hec_ndist": pd.to_numeric(hec["Ndist"], errors="coerce").fillna(0).astype(int),
            "kmag": pd.to_numeric(hec["Kmag"], errors="coerce"),
            "log_lk_hec": pd.to_numeric(hec["logLK"], errors="coerce"),
            "log_m_hec": pd.to_numeric(hec["logMtot"], errors="coerce").fillna(
                pd.to_numeric(hec["logMGSW"], errors="coerce")
            ),
            "r_opt_arcmin": pd.to_numeric(hec["MajAxis"], errors="coerce"),
            "axis_ratio": pd.to_numeric(hec["MinAxis"], errors="coerce")
            / np.maximum(pd.to_numeric(hec["MajAxis"], errors="coerce"), 1e-4),
            "t_morph": pd.to_numeric(hec["t"], errors="coerce"),
            "hrv_kms": pd.to_numeric(hec["HRV"], errors="coerce"),
        }
    )
    h = h[h["ra_deg"].notna() & h["dec_deg"].notna()].copy()
    h["pgc_int"] = h["pgc"].fillna(-1).astype(np.int64)

    # 2. Index Cosmicflows-4 by PGC (strictly non-redshift distances + 1PGC group ID!)
    c4 = pd.DataFrame(
        {
            "pgc_int": pd.to_numeric(cf4["PGC"], errors="coerce").fillna(-1).astype(np.int64),
            "group_pgc_cf4": pd.to_numeric(cf4["1PGC"], errors="coerce")
            .fillna(-1)
            .astype(np.int64),
            "dist_cf4_mpc": dm_to_mpc(cf4["DM"]),
            "e_dm_cf4": pd.to_numeric(cf4["e_DM"], errors="coerce"),
            "dist_cf4_method": cf4.apply(_cf4_best_method, axis=1),
            "ra_cf4": pd.to_numeric(cf4["RAJ2000"], errors="coerce"),
            "dec_cf4": pd.to_numeric(cf4["DEJ2000"], errors="coerce"),
        }
    )
    c4 = c4[(c4["pgc_int"] > 0) & c4["dist_cf4_mpc"].notna()].drop_duplicates("pgc_int")

    # 3. Index Kourkchi & Tully (2017) galaxies & groups by PGC
    kt_g = kt_gals.copy()
    kt_pgc_col = next(c for c in kt_g.columns if c.lower() == "pgc")
    kt_g["pgc_int"] = pd.to_numeric(kt_g[kt_pgc_col], errors="coerce").fillna(-1).astype(np.int64)
    kt_d_col = next((c for c in kt_g.columns if c.lower() in ("dist", "d_mpc", "dist_mpc")), None)
    kt_mk_col = next(
        (c for c in kt_g.columns if "loglk" in c.lower() or "log_lk" in c.lower()), None
    )
    kt_k_col = next((c for c in kt_g.columns if c.lower() in ("ks", "kmag", "k_s")), None)
    kt_grp_col = next(
        (
            c
            for c in kt_g.columns
            if "pgc1" in c.lower() or "nest" in c.lower() or "group" in c.lower()
        ),
        None,
    )
    kt_sub = pd.DataFrame({"pgc_int": kt_g["pgc_int"]})
    kt_sub["dist_kt_mpc"] = pd.to_numeric(kt_g[kt_d_col], errors="coerce") if kt_d_col else np.nan
    kt_sub["log_lk_kt"] = pd.to_numeric(kt_g[kt_mk_col], errors="coerce") if kt_mk_col else np.nan
    kt_sub["kmag_kt"] = pd.to_numeric(kt_g[kt_k_col], errors="coerce") if kt_k_col else np.nan
    kt_sub["group_pgc_kt"] = (
        pd.to_numeric(kt_g[kt_grp_col], errors="coerce").fillna(-1).astype(np.int64)
        if kt_grp_col
        else -1
    )
    kt_sub = kt_sub[kt_sub["pgc_int"] > 0].drop_duplicates("pgc_int")

    # Merge HECATE + CF4 + KT17 on PGC
    m = h.merge(
        c4[["pgc_int", "group_pgc_cf4", "dist_cf4_mpc", "e_dm_cf4", "dist_cf4_method"]],
        on="pgc_int",
        how="left",
    ).merge(kt_sub, on="pgc_int", how="left")

    # Add unique KT17 galaxies missing from HECATE (via PGC)
    existing_pgc = set(m["pgc_int"][m["pgc_int"] > 0])
    ra_kt_col = next(c for c in kt_g.columns if c.lower() in ("ra", "ra_deg", "raj2000"))
    dec_kt_col = next(c for c in kt_g.columns if c.lower() in ("dec", "dec_deg", "dej2000"))
    extra_kt = kt_g[(kt_g["pgc_int"] > 0) & (~kt_g["pgc_int"].isin(existing_pgc))].copy()
    if not extra_kt.empty:
        ek = pd.DataFrame(
            {
                "pgc": extra_kt["pgc_int"].astype(float),
                "pgc_int": extra_kt["pgc_int"],
                "name": extra_kt.get("Name", "PGC" + extra_kt["pgc_int"].astype(str)).astype(str),
                "ra_deg": pd.to_numeric(extra_kt[ra_kt_col], errors="coerce"),
                "dec_deg": pd.to_numeric(extra_kt[dec_kt_col], errors="coerce"),
                "dist_hec_mpc": np.nan,
                "hec_ndist": 0,
                "kmag": pd.to_numeric(extra_kt[kt_k_col], errors="coerce") if kt_k_col else np.nan,
                "log_lk_hec": np.nan,
                "log_m_hec": np.nan,
                "r_opt_arcmin": np.nan,
                "axis_ratio": np.nan,
                "t_morph": pd.to_numeric(extra_kt.get("T", np.nan), errors="coerce"),
                "hrv_kms": pd.to_numeric(extra_kt.get("Vls", np.nan), errors="coerce"),
            }
        )
        ek = ek.merge(
            c4[["pgc_int", "group_pgc_cf4", "dist_cf4_mpc", "e_dm_cf4", "dist_cf4_method"]],
            on="pgc_int",
            how="left",
        ).merge(kt_sub, on="pgc_int", how="left")
        m = pd.concat([m, ek[ek["ra_deg"].notna() & ek["dec_deg"].notna()]], ignore_index=True)

    # 4. Sky-match LVG (Karachentsev+2013, D <= 15 Mpc) within 60" for TRGB distances & Theta1
    lv = pd.DataFrame(
        {
            "lvg_name": lvg["Name"].astype(str).str.strip(),
            "ra_lvg": pd.to_numeric(lvg["RAJ2000"], errors="coerce"),
            "dec_lvg": pd.to_numeric(lvg["DEJ2000"], errors="coerce"),
            "dist_lvg_mpc": pd.to_numeric(lvg["Dist"], errors="coerce"),
            "kmag_lvg": pd.to_numeric(lvg["Kmag"], errors="coerce"),
            "a26_arcmin_lvg": pd.to_numeric(lvg["a26"], errors="coerce"),
            "t_lvg": pd.to_numeric(lvg["TT"], errors="coerce"),
            "theta1_lvg": pd.to_numeric(lvg["Ti1"], errors="coerce"),
        }
    )
    lv = lv[lv["ra_lvg"].notna() & lv["dec_lvg"].notna() & lv["dist_lvg_mpc"].notna()].reset_index(
        drop=True
    )
    sc_m = SkyCoord(ra=m["ra_deg"].to_numpy() * u.deg, dec=m["dec_deg"].to_numpy() * u.deg)
    sc_lv = SkyCoord(ra=lv["ra_lvg"].to_numpy() * u.deg, dec=lv["dec_lvg"].to_numpy() * u.deg)
    idx_m, sep_m, _ = sc_lv.match_to_catalog_sky(sc_m)

    m["dist_lvg_mpc"] = np.nan
    m["theta1_env"] = np.nan
    matched_lv = set()
    for i_lv, (i_m, sep_arcsec) in enumerate(zip(idx_m, sep_m.arcsec, strict=False)):
        if sep_arcsec <= 60.0:
            matched_lv.add(i_lv)
            if pd.isna(m.at[i_m, "dist_lvg_mpc"]):
                m.at[i_m, "dist_lvg_mpc"] = lv.at[i_lv, "dist_lvg_mpc"]
                m.at[i_m, "theta1_env"] = lv.at[i_lv, "theta1_lvg"]
            if pd.isna(m.at[i_m, "kmag"]) and pd.notna(lv.at[i_lv, "kmag_lvg"]):
                m.at[i_m, "kmag"] = lv.at[i_lv, "kmag_lvg"]
            if pd.isna(m.at[i_m, "r_opt_arcmin"]) and pd.notna(lv.at[i_lv, "a26_arcmin_lvg"]):
                m.at[i_m, "r_opt_arcmin"] = 0.5 * lv.at[i_lv, "a26_arcmin_lvg"]
            if pd.isna(m.at[i_m, "t_morph"]) and pd.notna(lv.at[i_lv, "t_lvg"]):
                m.at[i_m, "t_morph"] = lv.at[i_lv, "t_lvg"]

    # Append unmatched bright LVG galaxies (e.g., nearby Local Group/LVG dwarfs missing PGC)
    unm_lv = lv.loc[[i for i in range(len(lv)) if i not in matched_lv]].copy()
    if not unm_lv.empty:
        add_lv = pd.DataFrame(
            {
                "pgc": np.nan,
                "pgc_int": -1,
                "name": unm_lv["lvg_name"],
                "ra_deg": unm_lv["ra_lvg"],
                "dec_deg": unm_lv["dec_lvg"],
                "dist_lvg_mpc": unm_lv["dist_lvg_mpc"],
                "kmag": unm_lv["kmag_lvg"],
                "r_opt_arcmin": 0.5 * unm_lv["a26_arcmin_lvg"],
                "t_morph": unm_lv["t_lvg"],
                "theta1_env": unm_lv["theta1_lvg"],
                "hec_ndist": 0,
            }
        )
        m = pd.concat([m, add_lv], ignore_index=True)

    # 5. Apply strict non-redshift distance priority hierarchy!
    dist_adopted = np.full(len(m), np.nan, dtype=float)
    dist_method = np.full(len(m), "Unknown", dtype=object)
    is_non_z = np.zeros(len(m), dtype=bool)

    d_cf4 = m["dist_cf4_mpc"].to_numpy(dtype=float)
    d_lvg = m["dist_lvg_mpc"].to_numpy(dtype=float)
    d_kt = m["dist_kt_mpc"].to_numpy(dtype=float)
    d_hec = m["dist_hec_mpc"].to_numpy(dtype=float)
    hec_nd = m["hec_ndist"].fillna(0).to_numpy(dtype=int)
    cf4_m = m["dist_cf4_method"].fillna("CF4_Combined").astype(str).to_numpy()

    # Priority 1: LVG for very nearby D <= 11 Mpc (gold TRGB/Cepheid)
    p1 = np.isfinite(d_lvg) & (d_lvg > 0.05) & (d_lvg <= 11.0)
    dist_adopted[p1] = d_lvg[p1]
    dist_method[p1] = "LVG_TRGB_Direct"
    is_non_z[p1] = True

    # Priority 2: Cosmicflows-4 non-redshift distance
    p2 = (~np.isfinite(dist_adopted)) & np.isfinite(d_cf4) & (d_cf4 > 0.05)
    dist_adopted[p2] = d_cf4[p2]
    dist_method[p2] = cf4_m[p2]
    is_non_z[p2] = True

    # Priority 3: LVG for D > 11 Mpc
    p3 = (~np.isfinite(dist_adopted)) & np.isfinite(d_lvg) & (d_lvg > 0.05)
    dist_adopted[p3] = d_lvg[p3]
    dist_method[p3] = "LVG_Direct"
    is_non_z[p3] = True

    # Priority 4: Kourkchi & Tully (2017)
    p4 = (~np.isfinite(dist_adopted)) & np.isfinite(d_kt) & (d_kt > 0.05)
    dist_adopted[p4] = d_kt[p4]
    dist_method[p4] = "KT2017_Direct_or_Group"
    is_non_z[p4] = True

    # Priority 5: HECATE v1.1 (flag whether Ndist >= 1 non-redshift or flow model)
    p5 = (~np.isfinite(dist_adopted)) & np.isfinite(d_hec) & (d_hec > 0.05)
    dist_adopted[p5] = d_hec[p5]
    dist_method[p5] = np.where(hec_nd[p5] >= 1, "HECATE_Direct", "HECATE_Flow")
    is_non_z[p5] = hec_nd[p5] >= 1

    m["dist_mpc"] = dist_adopted
    m["dist_method"] = dist_method
    m["is_non_redshift_dist"] = is_non_z

    # Filter to D <= d_max_mpc (strictly positive, finite)
    m = m[np.isfinite(m["dist_mpc"]) & (m["dist_mpc"] > 0.05) & (m["dist_mpc"] <= d_max_mpc)].copy()

    # 6. Harmonize K-band luminosity and stellar mass at the ADOPTED distance!
    kmag = m["kmag"].fillna(m.get("kmag_kt", np.nan)).to_numpy(dtype=float)
    dm_ad = 5.0 * np.log10(m["dist_mpc"].to_numpy(dtype=float) * 1e6 / 10.0)
    m_k_abs = kmag - dm_ad
    log_lk_from_k = 0.4 * (M_K_SUN - m_k_abs)

    # Rescale HECATE logLK & logM by (D_adopted / D_hec)^2 when both exist
    d_scale_dex = np.where(
        np.isfinite(m["dist_hec_mpc"]) & (m["dist_hec_mpc"] > 0.05),
        2.0 * np.log10(m["dist_mpc"] / m["dist_hec_mpc"]),
        0.0,
    )
    log_lk_hec_corr = m["log_lk_hec"].to_numpy(dtype=float) + d_scale_dex
    log_m_hec_corr = m["log_m_hec"].to_numpy(dtype=float) + d_scale_dex

    log_lk = np.where(np.isfinite(log_lk_from_k), log_lk_from_k, log_lk_hec_corr)
    log_lk = np.where(np.isfinite(log_lk), log_lk, m["log_lk_kt"].to_numpy(dtype=float))

    log_mstar = np.where(
        np.isfinite(log_m_hec_corr),
        log_m_hec_corr,
        log_lk + math.log10(ML_K_FALLBACK),
    )
    m["m_k_abs"] = m_k_abs
    m["log_lk"] = log_lk
    m["log_mstar"] = log_mstar

    # Keep hosts down to log_m_min (8.5 -> LMC/SMC-scale and above!)
    m = m[np.isfinite(m["log_mstar"]) & (m["log_mstar"] >= log_m_min)].copy()

    # Compute halo (log_m200, R_200 [kpc]) via vectorized Moster+13 SHMR
    log_m200, r200_kpc = stellar_mass_to_halo_r200_kpc(m["log_mstar"].to_numpy(dtype=float))
    m["log_m200"] = log_m200
    m["r_vir_kpc"] = r200_kpc
    m["r_vir_deg"] = np.rad2deg(r200_kpc / (m["dist_mpc"].to_numpy(dtype=float) * 1000.0))
    m["morph_class"] = [morph_class_from_t(float(t)) for t in m["t_morph"]]

    # Group membership & environment richness (from CF4 1PGC or KT17)
    grp_id = np.where(
        m["group_pgc_cf4"].fillna(-1).to_numpy(dtype=np.int64) > 0,
        m["group_pgc_cf4"].fillna(-1).to_numpy(dtype=np.int64),
        m["group_pgc_kt"].fillna(-1).to_numpy(dtype=np.int64),
    )
    m["group_pgc"] = grp_id
    grp_cnt = pd.Series(grp_id[grp_id > 0]).value_counts()
    m["n_group_members"] = [int(grp_cnt.get(g, 1)) if g > 0 else 1 for g in grp_id]

    # Spatial deduplication within 45" for any residual PGC-less duplicates (keep highest log_mstar)
    m = m.sort_values(["log_mstar", "is_non_redshift_dist"], ascending=[False, False]).reset_index(
        drop=True
    )
    sc_all = SkyCoord(ra=m["ra_deg"].to_numpy() * u.deg, dec=m["dec_deg"].to_numpy() * u.deg)
    keep_dedup = np.ones(len(m), dtype=bool)
    i1, i2, _, _ = sc_all.search_around_sky(sc_all, 45.0 * u.arcsec)
    for a, b in zip(i1, i2, strict=False):
        if (
            a < b
            and keep_dedup[a]
            and keep_dedup[b]
            and (
                abs(m.at[a, "dist_mpc"] - m.at[b, "dist_mpc"]) / max(m.at[a, "dist_mpc"], 1.0)
                < 0.35
            )
        ):
            keep_dedup[b] = False
    m = m[keep_dedup].reset_index(drop=True)

    keep_cols = [
        "pgc_int",
        "name",
        "ra_deg",
        "dec_deg",
        "dist_mpc",
        "dist_method",
        "is_non_redshift_dist",
        "kmag",
        "m_k_abs",
        "log_lk",
        "log_mstar",
        "r_opt_arcmin",
        "axis_ratio",
        "log_m200",
        "r_vir_kpc",
        "r_vir_deg",
        "t_morph",
        "morph_class",
        "group_pgc",
        "n_group_members",
        "theta1_env",
        "hrv_kms",
    ]
    return m[keep_cols].copy()


def compute_tradeoff_matrix_and_figure(hosts: pd.DataFrame) -> pd.DataFrame | None:
    """Evaluate 3-D sky-area trade-off across (D_max, logM_min, R_excl) on Phase 7A clean sky."""
    s7a_pq = S07_DIR / "s07a_order6_gaia_density_dust_v1.parquet"
    if not s7a_pq.exists():
        logger.warning(
            "Phase 7A mask %s not yet present; skipping trade-off matrix for now.", s7a_pq
        )
        return None

    sky = pd.read_parquet(s7a_pq)
    clean_base = sky["is_clean_extragal_rec"].to_numpy(dtype=bool)
    clean_area_base = float(clean_base.sum()) * PIX_AREA_DEG2
    ra_p = np.deg2rad(sky["ra_deg"].to_numpy(dtype=float))
    dec_p = np.deg2rad(sky["dec_deg"].to_numpy(dtype=float))
    # Unit 3-D vectors for ultra-fast exact angular separation on order-6 pixels!
    pix_xyz = np.column_stack(
        [np.cos(dec_p) * np.cos(ra_p), np.cos(dec_p) * np.sin(ra_p), np.sin(dec_p)]
    )

    # Only check clean_base pixels for massive speedup (~25,000 pixels vs 49,152)
    xyz_c = pix_xyz[clean_base]
    n_clean = len(xyz_c)

    # Also evaluate overlap with Legacy DR10.1 (from Stage 3 order-8 mask degraded to order-6)
    leg_ord6 = np.zeros(N_PIX_ORD6, dtype=bool)
    s3_pq = STORAGE_DIR / "isolation" / "s03_lonely_sky_mask_order8_v1.parquet"
    if s3_pq.exists():
        s3 = pd.read_parquet(s3_pq, columns=["ipix", "in_legacy_dr10_1"])
        leg_ip6 = np.unique(
            s3.loc[s3["in_legacy_dr10_1"].astype(bool), "ipix"].to_numpy(dtype=np.int64) >> 4
        )
        leg_ord6[leg_ip6] = True
    leg_c = leg_ord6[clean_base]

    # Precompute host unit vectors
    ra_h = np.deg2rad(hosts["ra_deg"].to_numpy(dtype=float))
    dec_h = np.deg2rad(hosts["dec_deg"].to_numpy(dtype=float))
    h_xyz = np.column_stack(
        [np.cos(dec_h) * np.cos(ra_h), np.cos(dec_h) * np.sin(ra_h), np.sin(dec_h)]
    )
    h_d = hosts["dist_mpc"].to_numpy(dtype=float)
    h_m = hosts["log_mstar"].to_numpy(dtype=float)
    h_rv = hosts["r_vir_kpc"].to_numpy(dtype=float)

    def _masked_mask(sel: np.ndarray, r_kpc_arr: np.ndarray) -> np.ndarray:
        """Return boolean array over clean_base pixels masked by selected hosts."""
        if not np.any(sel):
            return np.zeros(n_clean, dtype=bool)
        idx = np.where(sel)[0]
        r_rad = np.minimum(r_kpc_arr[idx] / (h_d[idx] * 1000.0), np.deg2rad(25.0))
        cos_r = np.cos(r_rad)
        masked = np.zeros(n_clean, dtype=bool)
        # Process in chunks of 400 hosts for low RAM
        for i0 in range(0, len(idx), 400):
            sl = slice(i0, min(i0 + 400, len(idx)))
            dots = xyz_c @ h_xyz[idx[sl]].T
            masked |= np.any(dots >= cos_r[None, sl], axis=1)
        return masked

    rows = []
    d_grid = [20.0, 25.0, 30.0, 40.0, 50.0]
    m_grid = [8.5, 9.0, 9.5, 9.7, 10.0]
    r_rules = [
        ("max(150kpc,1.0Rvir)", np.maximum(150.0, 1.0 * h_rv)),
        ("max(200kpc,1.0Rvir)", np.maximum(200.0, 1.0 * h_rv)),
        ("max(200kpc,1.5Rvir)", np.maximum(200.0, 1.5 * h_rv)),
    ]

    for r_lbl, r_arr in r_rules:
        for d_cut in d_grid:
            for m_cut in m_grid:
                sel = (h_d <= d_cut) & (h_m >= m_cut)
                n_hosts = int(sel.sum())
                n_nonz = int((sel & hosts["is_non_redshift_dist"].to_numpy(dtype=bool)).sum())
                masked = _masked_mask(sel, r_arr)
                rem = ~masked
                rem_area = float(rem.sum()) * PIX_AREA_DEG2
                rem_leg = float((rem & leg_c).sum()) * PIX_AREA_DEG2
                host_zone_area = float(masked.sum()) * PIX_AREA_DEG2
                rows.append(
                    {
                        "r_excl_rule": r_lbl,
                        "d_max_mpc": d_cut,
                        "log_mstar_min": m_cut,
                        "n_hosts": n_hosts,
                        "n_non_redshift_hosts": n_nonz,
                        "non_z_frac_pct": 100.0 * n_nonz / max(n_hosts, 1),
                        "clean_base_deg2": clean_area_base,
                        "host_exclusion_deg2": host_zone_area,
                        "lonely_sky_deg2": rem_area,
                        "lonely_frac_of_clean_pct": 100.0 * rem_area / max(clean_area_base, 1.0),
                        "lonely_legacy_deg2": rem_leg,
                    }
                )
    tdf = pd.DataFrame(rows)
    REC_DIR.mkdir(parents=True, exist_ok=True)
    tdf.to_csv(REC_DIR / "s07b_exclusion_tradeoff_matrix.csv", index=False)

    # Plot 2x2 diagnostic figure: (a) Distance vs logM* colored by non-z method,
    # (b) Sky-area trade-off curves vs (D_max, logM_min), (c) Morphology & distance-method bars,
    # (d) Mollweide map comparing clean sky vs D<=40 Mpc, logM>=9.5 host zones!
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    use_paper_style()
    fig = plt.figure(figsize=(13.0, 9.2))
    gs = gridspec.GridSpec(2, 2, wspace=0.25, hspace=0.30)

    # (a) Local host atlas D vs logM*
    ax1 = fig.add_subplot(gs[0, 0])
    nz = hosts["is_non_redshift_dist"].to_numpy(dtype=bool)
    ax1.scatter(
        hosts.loc[~nz, "dist_mpc"],
        hosts.loc[~nz, "log_mstar"],
        s=4,
        alpha=0.25,
        color="#969696",
        label=f"Flow dist ($N={int((~nz).sum()):,}$)",
        rasterized=True,
    )
    ax1.scatter(
        hosts.loc[nz, "dist_mpc"],
        hosts.loc[nz, "log_mstar"],
        s=6,
        alpha=0.45,
        color="#2b83ba",
        label=f"Non-$z$ dist ($N={int(nz.sum()):,}$)",
        rasterized=True,
    )
    for lm_ref, col_r, txt_r in [
        (9.7, "#d7191c", r"Stage 3 ($0.1\,M_{\rm MW}$)"),
        (9.0, "#1b9e77", r"LMC-scale ($10^{9.0}\,M_\odot$)"),
    ]:
        ax1.axhline(lm_ref, color=col_r, ls="--", lw=1.2, label=txt_r)
    ax1.axvline(30.0, color="#666666", ls=":", lw=1.1)
    ax1.axvline(40.0, color="#000000", ls="-.", lw=1.2)
    ax1.set_xlim(0.0, 51.0)
    ax1.set_ylim(8.4, 11.7)
    ax1.set_xlabel(r"Adopted distance $D$ [Mpc]")
    ax1.set_ylabel(r"Stellar mass $\log_{10}(M_* / M_\odot)$")
    ax1.legend(loc="lower right", fontsize=9.0, frameon=True)
    add_panel_label(ax1, "(a)")

    # (b) Lonely-sky area vs D_max for logM_min curves (max(200 kpc, 1.0 R_vir))
    ax2 = fig.add_subplot(gs[0, 1])
    sub_r = tdf[tdf["r_excl_rule"] == "max(200kpc,1.0Rvir)"]
    cols_m = {8.5: "#d7191c", 9.0: "#fdae61", 9.5: "#1b9e77", 9.7: "#2b83ba", 10.0: "#7570b3"}
    for m_cut in m_grid:
        sm = sub_r[sub_r["log_mstar_min"] == m_cut]
        ax2.plot(
            sm["d_max_mpc"],
            sm["lonely_sky_deg2"] / 1e3,
            "o-",
            color=cols_m[m_cut],
            lw=1.8,
            ms=5.5,
            label=rf"$\log M_* \ge {m_cut:.1f}$",
        )
    # Dashed line for 1.5 R_vir at logM >= 9.5
    sm15 = tdf[(tdf["r_excl_rule"] == "max(200kpc,1.5Rvir)") & (tdf["log_mstar_min"] == 9.5)]
    ax2.plot(
        sm15["d_max_mpc"],
        sm15["lonely_sky_deg2"] / 1e3,
        "s--",
        color="#1b9e77",
        lw=1.3,
        ms=4.5,
        label=r"$\log M_* \ge 9.5$ ($1.5\,R_{\rm vir}$)",
    )
    ax2.axhline(
        clean_area_base / 1e3,
        color="#555555",
        ls=":",
        lw=1.0,
        label=rf"Base clean sky ({clean_area_base / 1e3:.1f}k)",
    )
    ax2.set_xlim(18.0, 52.0)
    ax2.set_ylim(0.0, clean_area_base / 1e3 * 1.08)
    ax2.set_xlabel(r"Host exclusion horizon $D_{\max}$ [Mpc]")
    ax2.set_ylabel(r"Remaining lonely sky [$10^3\,\mathrm{deg}^2$]")
    ax2.legend(loc="lower left", ncol=2, fontsize=9.0, frameon=True)
    add_panel_label(ax2, "(b)")

    # (c) Non-redshift distance completeness vs D_max for logM >= 9.5
    ax3 = fig.add_subplot(gs[1, 0])
    for m_cut, col in [(9.0, "#fdae61"), (9.5, "#1b9e77"), (9.7, "#2b83ba"), (10.0, "#7570b3")]:
        sm = sub_r[sub_r["log_mstar_min"] == m_cut]
        ax3.plot(
            sm["d_max_mpc"],
            sm["non_z_frac_pct"],
            "o-",
            color=col,
            lw=1.8,
            ms=5.5,
            label=rf"$\log M_* \ge {m_cut:.1f}$",
        )
    ax3.set_xlim(18.0, 52.0)
    ax3.set_ylim(0.0, 102.0)
    ax3.set_xlabel(r"Distance horizon $D_{\max}$ [Mpc]")
    ax3.set_ylabel(r"Non-redshift distance fraction [\%]")
    ax3.legend(loc="lower left", fontsize=9.0, frameon=True)
    add_panel_label(ax3, "(c)")

    # (d) Mollweide map of conservative example: D<=40 Mpc, logM>=9.5, max(200kpc, 1 Rvir)
    ax4 = fig.add_subplot(gs[1, 1], projection="mollweide")
    sel_ex = (h_d <= 40.0) & (h_m >= 9.5)
    ex_masked_c = _masked_mask(sel_ex, np.maximum(200.0, 1.0 * h_rv))
    ex_code = np.zeros(N_PIX_ORD6, dtype=int)  # 0=Galactic/dust masked
    ex_code[clean_base] = 1  # 1=lonely sky
    c_idx = np.where(clean_base)[0]
    ex_code[c_idx[ex_masked_c]] = 2  # 2=host exclusion zones (future host search!)
    l_rad = np.deg2rad(((sky["gal_l_deg"].to_numpy() + 180.0) % 360.0) - 180.0)
    b_rad = np.deg2rad(sky["gal_b_deg"].to_numpy())
    cmap_d = plt.cm.colors.ListedColormap(["#d9d9d9", "#2b83ba", "#e6550d"])
    ax4.scatter(-l_rad, b_rad, c=ex_code, s=0.9, cmap=cmap_d, vmin=-0.5, vmax=2.5, rasterized=True)
    ax4.grid(True, alpha=0.3, lw=0.5)
    ax4.set_xticklabels([])
    lonely_ex = float((~ex_masked_c).sum()) * PIX_AREA_DEG2
    ax4.set_title(
        rf"Example ($D\le 40$, $\log M_*\ge 9.5$): ${lonely_ex:,.0f}\,\mathrm{{deg}}^2$ lonely",
        fontsize=9.5,
        pad=12,
    )
    from matplotlib.patches import Patch

    ax4.legend(
        handles=[
            Patch(facecolor="#2b83ba", label="Lonely sky"),
            Patch(facecolor="#e6550d", label="Host zones (future UCD search)"),
            Patch(facecolor="#d9d9d9", label="MW / dust / LMC / GC"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=2,
        fontsize=9.0,
        frameon=True,
    )
    add_panel_label(ax4, "(d)")

    save_png(fig, FIG_DIR / "fig02_s07b_host_atlas_and_tradeoff.png", dpi=220)
    plt.close(fig)
    logger.info("Saved fig02_s07b_host_atlas_and_tradeoff.png")
    return tdf


def main() -> None:
    S07_DIR.mkdir(parents=True, exist_ok=True)
    REC_DIR.mkdir(parents=True, exist_ok=True)
    hec, cf4, lvg, kt_groups, kt_gals = fetch_or_load_raw_host_tables()
    hosts = build_unified_host_atlas(
        hec, cf4, lvg, kt_groups, kt_gals, d_max_mpc=50.0, log_m_min=8.5
    )
    out_pq = S07_DIR / "s07b_local_host_atlas_d50mpc_v1.parquet"
    hosts.to_parquet(out_pq, index=False)
    logger.info(
        "Saved unified D<=50 Mpc local host atlas: %d galaxies (%.1f%% non-z) -> %s",
        len(hosts),
        100.0 * hosts["is_non_redshift_dist"].mean(),
        out_pq,
    )

    # Summary table by distance shell & mass bin
    sum_rows = []
    for d_lo, d_hi in [(0, 15), (15, 25), (25, 30), (30, 40), (40, 50)]:
        sub = hosts[(hosts["dist_mpc"] > d_lo) & (hosts["dist_mpc"] <= d_hi)]
        sum_rows.append(
            {
                "d_shell_mpc": f"{d_lo}-{d_hi}",
                "n_all_m85": len(sub),
                "n_m90": int((sub["log_mstar"] >= 9.0).sum()),
                "n_m95": int((sub["log_mstar"] >= 9.5).sum()),
                "n_m97": int((sub["log_mstar"] >= 9.7).sum()),
                "n_m100": int((sub["log_mstar"] >= 10.0).sum()),
                "non_z_pct_all": 100.0 * sub["is_non_redshift_dist"].mean() if len(sub) else 0.0,
                "non_z_pct_m95": 100.0
                * sub.loc[sub["log_mstar"] >= 9.5, "is_non_redshift_dist"].mean()
                if (sub["log_mstar"] >= 9.5).any()
                else 0.0,
            }
        )
    pd.DataFrame(sum_rows).to_csv(REC_DIR / "s07b_host_atlas_summary.csv", index=False)

    compute_tradeoff_matrix_and_figure(hosts)


if __name__ == "__main__":
    main()
