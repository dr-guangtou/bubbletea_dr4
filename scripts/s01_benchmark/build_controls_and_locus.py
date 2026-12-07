"""Stage 1B: Calibrate DR4 stellar flux-excess locus and build matched DR4 + Legacy controls.

Produces:
1. Empirical DR4 stellar `(F_BP + F_RP) / F_G` color locus (50,000 clean high-latitude stars).
2. Four matched DR4 + Legacy DR10.1 (+ forced unWISE) contaminant control cohorts:
   - `desi_star`: DESI DR1 spectroscopically confirmed stars (stratified across G)
   - `gaia_dr4_nss`: Gaia DR4 Non-Single Stars (`non_single_star > 0`, |b| > 25 deg)
   - `desi_qso`: DESI DR1 spectroscopically confirmed QSOs
   - `desi_galaxy`: DESI DR1 spectroscopically confirmed galaxies (z > 0.01), with
     compact (`SHAPE_R < 2.5"`) flag preserved
3. Unified benchmark master table (`s01_dr4_benchmark_master_v1.parquet`) combining
   Stage 1A confirmed UCDs with all four control cohorts and calibrated DR4 flux excess.
"""

from __future__ import annotations

import json
import logging
from typing import Any

import lsdb
import numpy as np
import pandas as pd
import yaml
from astropy import units as u
from astropy.coordinates import SkyCoord

from bubbletea_dr4.access import (
    ESAGaiaClient,
    check_storage_budget,
    crossmatch_points_to_lsdb,
    open_lsdb_with_retry,
)
from bubbletea_dr4.config import (
    BENCHMARK_STORAGE_DIR,
    CONFIG_DIR,
    RECORDS_DIR,
)
from bubbletea_dr4.features import (
    apply_stellar_flux_excess_locus,
    compute_dr4_derived_features,
    compute_legacy_wise_features,
    fit_stellar_flux_excess_locus,
    save_json,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

LEGACY_COLS = [
    "RA",
    "DEC",
    "TYPE",
    "SHAPE_R",
    "SHAPE_E1",
    "SHAPE_E2",
    "SERSIC",
    "EBV",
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
    "FRACFLUX_R",
    "MASKBITS",
    "PSFSIZE_R",
]


def _stratified_sample(
    df: pd.DataFrame,
    mag_col: str,
    n_target: int,
    rng: np.random.Generator,
    bins: tuple[float, ...] = (14.5, 17.0, 18.5, 19.5, 20.5, 21.5),
) -> pd.DataFrame:
    """Draw a reproducible G-magnitude-stratified sample up to ``n_target`` rows."""
    if len(df) <= n_target:
        return df.reset_index(drop=True)
    mags = pd.to_numeric(df[mag_col], errors="coerce")
    valid = df[mags.between(bins[0], bins[-1])].copy()
    if len(valid) <= n_target:
        return valid.reset_index(drop=True)

    n_bins = len(bins) - 1
    per_bin = max(n_target // n_bins, 1)
    chosen: list[pd.DataFrame] = []
    remaining: list[pd.DataFrame] = []
    for lo, hi in zip(bins[:-1], bins[1:], strict=True):
        sub = valid[(valid[mag_col] >= lo) & (valid[mag_col] < hi)]
        if len(sub) <= per_bin:
            chosen.append(sub)
        else:
            idx = rng.choice(len(sub), size=per_bin, replace=False)
            mask = np.zeros(len(sub), dtype=bool)
            mask[idx] = True
            chosen.append(sub.iloc[mask])
            remaining.append(sub.iloc[~mask])

    out = pd.concat(chosen, ignore_index=True)
    if len(out) < n_target and remaining:
        pool = pd.concat(remaining, ignore_index=True)
        need = min(n_target - len(out), len(pool))
        extra_idx = rng.choice(len(pool), size=need, replace=False)
        out = pd.concat([out, pool.iloc[extra_idx]], ignore_index=True)
    return out.reset_index(drop=True)


def calibrate_dr4_stellar_locus(
    esa: ESAGaiaClient,
    cfg: dict[str, Any],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Query clean high-latitude DR4 stars and calibrate ``(F_BP + F_RP) / F_G`` vs ``bp_rp``."""
    loc_cfg = cfg["stellar_locus"]
    gof_max = float(loc_cfg["gof_al_max"])
    adql = f"""
    SELECT TOP {int(loc_cfg["n_target_stars"])}
        gs.source_id,
        gs.ra,
        gs.dec,
        gs.b,
        gs.phot_g_mean_mag,
        gs.phot_bp_mean_mag,
        gs.phot_rp_mean_mag,
        gs.bp_rp,
        gs.phot_g_mean_flux,
        gs.phot_bp_mean_flux,
        gs.phot_rp_mean_flux,
        gs.astrometric_gof_al,
        gs.astrometric_excess_noise,
        gs.ruwe,
        gs.ipd_frac_high_gof,
        gs.blended,
        asa.sea_env_flag
    FROM gaiadr4.gaia_source AS gs
    JOIN gaiadr4.all_source_astrometry AS asa ON gs.source_id = asa.source_id
    WHERE ABS(gs.b) > {float(loc_cfg["abs_gal_lat_min_deg"])}
      AND gs.phot_g_mean_mag BETWEEN {float(loc_cfg["g_mag_min"])} AND {float(loc_cfg["g_mag_max"])}
      AND gs.astrometric_params = 95
      AND gs.astrometric_gof_al BETWEEN -{gof_max} AND {gof_max}
      AND gs.blended = 0
      AND asa.sea_env_flag = 0
      AND gs.phot_g_mean_flux > 0
      AND gs.phot_bp_mean_flux > 0
      AND gs.phot_rp_mean_flux > 0
      AND gs.random_index < 2500000
    """
    logger.info("Querying clean high-latitude DR4 calibration stars via ESA async TAP...")
    stars_df = esa.query_async(adql)
    stars_df = compute_dr4_derived_features(stars_df)
    locus = fit_stellar_flux_excess_locus(stars_df)

    # Check magnitude-bin residual stability
    stars_cal = apply_stellar_flux_excess_locus(stars_df, locus)
    mag_bins = [(13.0, 17.0), (17.0, 19.0), (19.0, 20.5), (20.5, 21.0)]
    mag_checks: list[dict[str, float | int | str]] = []
    for lo, hi in mag_bins:
        sub = stars_cal[stars_cal["g_mag_v35"].between(lo, hi)]["flux_excess_delta"].dropna()
        med = float(np.median(sub)) if len(sub) else np.nan
        mad = float(1.4826 * np.median(np.abs(sub - med))) if len(sub) else np.nan
        mag_checks.append(
            {
                "g_bin": f"{lo:.1f}-{hi:.1f}",
                "n_stars": int(len(sub)),
                "median_delta_e": med,
                "mad_sigma_delta_e": mad,
            }
        )
    locus["magnitude_stability"] = mag_checks
    logger.info(
        "DR4 stellar flux-excess locus fitted on %d stars (poly RMS=%.5f); mag checks: %s",
        locus["n_calibration_stars"],
        locus["poly_rms_residual"],
        mag_checks,
    )
    return stars_cal, locus


def fetch_desi_controls(cfg: dict[str, Any], rng: np.random.Generator) -> pd.DataFrame:
    """Pull DESI DR1 STAR, QSO, and z>0.01 GALAXY controls in clean high-|b| NGC sky."""
    ctrl_cfg = cfg["controls"]
    # Clean North Galactic Cap strip (|b| ~ 75-86 deg) with Legacy DR10.1 + DESI DR1 overlap
    box = lsdb.BoxSearch(ra=[178.0, 202.0], dec=[20.0, 30.0])
    desi_cols = [
        "TARGETID",
        "TARGET_RA",
        "TARGET_DEC",
        "Z",
        "ZWARN",
        "SPECTYPE",
        "SUBTYPE",
        "DELTACHI2",
        "ZCAT_PRIMARY",
    ]
    gaia_cols = ["source_id", "ra", "dec", "phot_g_mean_mag"]

    logger.info("Loading DESI DR1 zcat and Gaia DR4 in NGC strip (RA 178-202, Dec 20-30)...")
    desi_cat = open_lsdb_with_retry("desi_dr1_zcat", columns=desi_cols, search_filter=box)
    gaia_cat = open_lsdb_with_retry("gaia_dr4", columns=gaia_cols, search_filter=box)

    matched = desi_cat.crossmatch(
        gaia_cat,
        radius_arcsec=1.0,
        n_neighbors=1,
        suffixes=("_desi", "_dr4"),
    ).compute()
    df = pd.DataFrame(matched).reset_index(drop=True)
    logger.info("DESI x Gaia DR4 NGC strip returned %d raw matches", len(df))

    # Normalize column names
    def _pick(name: str) -> str:
        for cand in (name, f"{name}_desi", f"{name}_dr4"):
            if cand in df.columns:
                return cand
        raise KeyError(f"Missing expected column {name}; available={list(df.columns)[:20]}")

    zwarn_col = _pick("ZWARN")
    zprim_col = _pick("ZCAT_PRIMARY")
    dchi2_col = _pick("DELTACHI2")
    stype_col = _pick("SPECTYPE")
    z_col = _pick("Z")
    sid_col = _pick("source_id")
    gmag_col = _pick("phot_g_mean_mag")
    tid_col = _pick("TARGETID")
    subt_col = _pick("SUBTYPE")

    clean_mask = (
        (pd.to_numeric(df[zwarn_col], errors="coerce") == 0)
        & (df[zprim_col].astype(str).str.lower().isin(["true", "1"]))
        & (pd.to_numeric(df[dchi2_col], errors="coerce") > 40.0)
        & pd.to_numeric(df[gmag_col], errors="coerce").between(
            float(ctrl_cfg["g_mag_min"]), float(ctrl_cfg["g_mag_max"])
        )
    )
    clean = df[clean_mask].copy()
    clean["source_id"] = clean[sid_col].astype(str)
    clean["g_mag_tmp"] = pd.to_numeric(clean[gmag_col], errors="coerce")
    clean["spec_z"] = pd.to_numeric(clean[z_col], errors="coerce")
    clean["spectype"] = clean[stype_col].astype(str).str.strip().str.upper()
    clean["spec_subtype"] = clean[subt_col].astype(str).str.strip()
    clean["spec_targetid"] = clean[tid_col].astype(str)
    clean = clean.drop_duplicates(subset=["source_id"]).reset_index(drop=True)

    stars = _stratified_sample(
        clean[clean["spectype"] == "STAR"],
        "g_mag_tmp",
        int(ctrl_cfg["n_stars_target"]),
        rng,
    )
    stars["cohort"] = "desi_star"

    qsos = _stratified_sample(
        clean[(clean["spectype"] == "QSO") & (clean["spec_z"] > 0.05)],
        "g_mag_tmp",
        int(ctrl_cfg["n_qsos_target"]),
        rng,
    )
    qsos["cohort"] = "desi_qso"

    gals = _stratified_sample(
        clean[
            (clean["spectype"] == "GALAXY")
            & (clean["spec_z"] > float(ctrl_cfg["compact_galaxy_z_min"]))
        ],
        "g_mag_tmp",
        int(ctrl_cfg["n_compact_galaxies_target"]),
        rng,
    )
    gals["cohort"] = "desi_galaxy"

    keep = ["source_id", "cohort", "spec_z", "spectype", "spec_subtype", "spec_targetid"]
    out = pd.concat([stars[keep], qsos[keep], gals[keep]], ignore_index=True)
    logger.info("Sampled DESI controls:\n%s", out["cohort"].value_counts().to_string())
    return out


def fetch_nss_controls(cfg: dict[str, Any], rng: np.random.Generator) -> pd.DataFrame:
    """Pull high-latitude Gaia DR4 Non-Single Star controls via LSDB HATS in the NGC footprint."""
    ctrl_cfg = cfg["controls"]
    n_nss = int(ctrl_cfg["n_nss_target"])
    box = lsdb.BoxSearch(ra=[178.0, 202.0], dec=[20.0, 30.0])

    logger.info("Querying DR4 NSS controls via LSDB HATS (two_body_orbit + acceleration_astro)...")
    dfs: list[pd.DataFrame] = []
    for subname, url_key in [
        ("two_body_orbit", "gaia_dr4_nss_two_body_orbit"),
        ("acceleration_astro", "gaia_dr4_nss_acceleration_astro"),
        ("resolved_pair", "gaia_dr4_nss_resolved_pair"),
    ]:
        try:
            cat = open_lsdb_with_retry(
                url_key,
                search_filter=box,
                columns=["source_id"],
            )
            sub = pd.DataFrame(cat.compute()).reset_index(drop=True)
            sub["source_id"] = sub["source_id"].astype(str)
            sub["spec_subtype"] = subname
            dfs.append(sub[["source_id", "spec_subtype"]])
            logger.info("  LSDB %s in NGC box: %d rows", subname, len(sub))
        except Exception as exc:
            logger.warning("  LSDB %s skipped (%s)", subname, exc)

    combined = pd.concat(dfs, ignore_index=True).drop_duplicates(subset=["source_id"])
    # Balance across available NSS types up to n_nss
    per_type = max(1, n_nss // max(1, combined["spec_subtype"].nunique()))
    parts: list[pd.DataFrame] = []
    for _, grp in combined.groupby("spec_subtype"):
        k = min(len(grp), per_type)
        idx = rng.choice(len(grp), size=k, replace=False)
        parts.append(grp.iloc[idx])
    df = pd.concat(parts, ignore_index=True)
    if len(df) < n_nss and len(combined) > len(df):
        rem = combined[~combined["source_id"].isin(df["source_id"])]
        extra = min(n_nss - len(df), len(rem))
        idx = rng.choice(len(rem), size=extra, replace=False)
        df = pd.concat([df, rem.iloc[idx]], ignore_index=True)
    df["cohort"] = "gaia_dr4_nss"
    df["spec_z"] = np.nan
    df["spectype"] = "NSS"
    df["spec_targetid"] = ""
    logger.info(
        "Sampled %d DR4 NSS control IDs across %s",
        len(df),
        df["spec_subtype"].value_counts().to_dict(),
    )
    return df[["source_id", "cohort", "spec_z", "spectype", "spec_subtype", "spec_targetid"]]


def main() -> None:
    cfg_path = CONFIG_DIR / "runs" / "s01_benchmark" / "s01_v1.yaml"
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    check_storage_budget(max_gb=float(cfg["storage_cap_gb"]))
    rng = np.random.default_rng(int(cfg["controls"]["random_seed"]))

    esa = ESAGaiaClient(timeout_sec=120)

    # 1. Calibrate DR4 stellar flux-excess locus (reuse cached calibration if already built)
    stars_cal_out = BENCHMARK_STORAGE_DIR / "s01_dr4_locus_stars_v1.parquet"
    locus_csv = RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.csv"
    locus_json = RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json"
    if stars_cal_out.exists() and locus_json.exists():
        logger.info("Reusing cached DR4 stellar flux-excess locus from %s", locus_json)
        locus = json.loads(locus_json.read_text(encoding="utf-8"))
    else:
        stars_cal, locus = calibrate_dr4_stellar_locus(esa, cfg)
        stars_cal.to_parquet(stars_cal_out, index=False)
        pd.DataFrame(
            {
                "bp_rp_center": locus["color_centers"],
                "median_flux_excess": locus["median_flux_excess"],
                "mad_sigma_flux_excess": locus["mad_sigma_flux_excess"],
                "n_stars": locus["bin_counts"],
            }
        ).to_csv(locus_csv, index=False)
        save_json(locus, locus_json)

    # 2. Fetch DESI + DR4 NSS control IDs
    desi_ctrl = fetch_desi_controls(cfg, rng)
    nss_ctrl = fetch_nss_controls(cfg, rng)
    ctrl_ids = pd.concat([desi_ctrl, nss_ctrl], ignore_index=True).drop_duplicates(
        subset=["source_id"]
    )

    # 3. Fetch full 82-col DR4 features for all controls (with checkpoint)
    ckpt_path = BENCHMARK_STORAGE_DIR / "s01_dr4_controls_esa_ckpt_v1.parquet"
    if ckpt_path.exists():
        logger.info("Reusing ESA DR4 control checkpoint from %s", ckpt_path)
        ctrl_merged = pd.read_parquet(ckpt_path)
        ctrl_merged["source_id"] = ctrl_merged["source_id"].astype(str)
    else:
        dr4_ctrl = esa.fetch_dr4_by_source_ids(ctrl_ids["source_id"].tolist(), chunk_size=400)
        dr4_ctrl = compute_dr4_derived_features(dr4_ctrl)
        ctrl_merged = ctrl_ids.merge(dr4_ctrl, on="source_id", how="inner")
        ctrl_merged.to_parquet(ckpt_path, index=False)

    # 4. Cross-match controls to Legacy Survey DR10.1 (+ forced unWISE) in RA chunks for stability
    ls_parts: list[pd.DataFrame] = []
    ra_edges = np.linspace(177.9, 202.1, 7)
    for lo, hi in zip(ra_edges[:-1], ra_edges[1:], strict=True):
        sub_pts = ctrl_merged[(ctrl_merged["ra"] >= lo) & (ctrl_merged["ra"] < hi)][
            ["source_id", "ra", "dec"]
        ]
        if sub_pts.empty:
            continue
        logger.info(
            "Cross-matching %d controls in RA [%.1f, %.1f) to Legacy DR10.1...",
            len(sub_pts),
            lo,
            hi,
        )
        part = crossmatch_points_to_lsdb(
            sub_pts,
            catalog_key="legacysurvey_dr10_1",
            columns=LEGACY_COLS,
            ra_col="ra",
            dec_col="dec",
            radius_arcsec=float(cfg["legacy_match_radius_arcsec"]),
            suffixes=("", "_ls"),
        )
        if not part.empty:
            ls_parts.append(part)
    ls_ctrl = pd.concat(ls_parts, ignore_index=True) if ls_parts else pd.DataFrame()
    if not ls_ctrl.empty:
        ra_ls = "RA_ls" if "RA_ls" in ls_ctrl.columns else "RA"
        dec_ls = "DEC_ls" if "DEC_ls" in ls_ctrl.columns else "DEC"
        c_g = SkyCoord(ls_ctrl["ra"].to_numpy() * u.deg, ls_ctrl["dec"].to_numpy() * u.deg)
        c_l = SkyCoord(ls_ctrl[ra_ls].to_numpy() * u.deg, ls_ctrl[dec_ls].to_numpy() * u.deg)
        ls_ctrl["ls_sep_arcsec"] = c_g.separation(c_l).arcsec
        ls_best = ls_ctrl.sort_values("ls_sep_arcsec").drop_duplicates("source_id")
        ls_keep = [c for c in ls_best.columns if c not in {"ra", "dec", "_dist_arcsec"}]
        ctrl_merged = ctrl_merged.merge(ls_best[ls_keep], on="source_id", how="left")
        ctrl_merged = compute_legacy_wise_features(ctrl_merged, suffix="_ls")
    else:
        ctrl_merged["ls_sep_arcsec"] = np.nan

    # Flag compact background galaxies explicitly
    r_max = float(cfg["controls"]["compact_galaxy_shape_r_max_arcsec"])
    ctrl_merged["is_compact_galaxy"] = (ctrl_merged["cohort"] == "desi_galaxy") & (
        (ctrl_merged["ls_type"] == "PSF") | (ctrl_merged["ls_shape_r"] <= r_max)
    )

    # 5. Load Stage 1A confirmed UCDs, apply calibrated locus to BOTH UCDs and controls
    ucd_path = BENCHMARK_STORAGE_DIR / "s01_confirmed_ucds_dr4_v1.parquet"
    ucd_df = pd.read_parquet(ucd_path)
    ucd_df["source_id"] = ucd_df["source_id"].astype(str)
    ucd_df["cohort"] = "confirmed_ucd"
    ucd_df["spec_z"] = pd.to_numeric(ucd_df.get("lit_rv_kms"), errors="coerce") / 299792.458
    ucd_df["spectype"] = "UCD"
    ucd_df["spec_subtype"] = ucd_df["host_galaxy"].fillna("")
    ucd_df["spec_targetid"] = ucd_df["canonical_object_id"].astype(str)
    ucd_df["is_compact_galaxy"] = False

    ucd_df = apply_stellar_flux_excess_locus(ucd_df, locus)
    ctrl_merged = apply_stellar_flux_excess_locus(ctrl_merged, locus)

    # Save updated confirmed UCDs (now with calibrated flux_excess_delta/z) + unified master
    ucd_df.to_parquet(ucd_path, index=False)
    ctrl_out = BENCHMARK_STORAGE_DIR / "s01_dr4_controls_v1.parquet"
    ctrl_merged.to_parquet(ctrl_out, index=False)

    # Unify on shared columns + UCD metadata
    master = pd.concat([ucd_df, ctrl_merged], ignore_index=True, sort=False)
    master_out = BENCHMARK_STORAGE_DIR / "s01_dr4_benchmark_master_v1.parquet"
    master.to_parquet(master_out, index=False)

    # Write cohort counts summary
    cohort_summary = (
        master.groupby("cohort")
        .agg(
            n_total=("source_id", "count"),
            n_unique_dr4=("source_id", "nunique"),
            n_legacy_match=("ls_sep_arcsec", lambda s: int(s.notna().sum())),
            n_6p=("is_6p", "sum"),
            n_2p=("is_2p", "sum"),
            median_g=("g_mag_v35", "median"),
            median_gof_al=("astrometric_gof_al", "median"),
            median_aen=("astrometric_excess_noise", "median"),
            median_flux_excess_delta=("flux_excess_delta", "median"),
            frac_ipd_high_gof_gt0=(
                "ipd_frac_high_gof",
                lambda s: float((pd.to_numeric(s, errors="coerce") > 0).mean()),
            ),
            frac_sea_extended=(
                "sea_env_flag",
                lambda s: float(s.isin([2, 3]).mean()),
            ),
            frac_nss=("is_nss_any", "mean"),
        )
        .reset_index()
    )
    cohort_csv = RECORDS_DIR / "s01_benchmark" / "s01_cohort_feature_summary.csv"
    cohort_summary.to_csv(cohort_csv, index=False)

    record_outputs(
        outputs=[stars_cal_out, locus_csv, locus_json, ucd_path, ctrl_out, master_out, cohort_csv],
        inputs=[cfg_path, "esa_tap:gaiadr4", "lsdb:desi_dr1_zcat", "lsdb:legacysurvey_dr10_1"],
    )
    check_storage_budget(max_gb=float(cfg["storage_cap_gb"]))
    logger.info("Stage 1B complete! Cohort summary:\n%s", cohort_summary.to_string(index=False))


if __name__ == "__main__":
    main()
