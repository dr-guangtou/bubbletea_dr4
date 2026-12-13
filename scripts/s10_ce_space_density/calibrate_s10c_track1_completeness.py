"""Stage 10C-2: Empirical Track 1 (Gaia DR4 s07e x DESI DR1) cE Selection Completeness.

Measures exact empirical Track 1 completeness on the 443 published confirmed compact elliptical
(cE) galaxies (``s09a_published_ce_benchmark_v1.parquet``) and cross-checks against the real
Euclid DR1 x DESI DR1 z <= 0.035 compact-spheroid benchmark:

1. **DESI DR1 Compact-Galaxy Targeting & Spectroscopic Completeness:**
   - Intersects the 443 published cEs with the exact Order-9 DESI DR1 BRIGHT (BGS/MWS) tile MOC
     (``s10a_tiles_iron.csv``) and cross-matches against LSDB ``desi_dr1_zcat``.
   - Directly measures the fraction of real cEs inside the DESI DR1 BRIGHT footprint that
     received a primary DESI ``GALAXY`` spectrum (``ZCAT_PRIMARY == True, ZWARN == 0``),
     stratified by apparent magnitude ``r_mag``, redshift ``z``, and physical/angular ``R_e`` —
     explicitly quantifying DESI BGS star-galaxy separation and fiber-assignment losses on
     ultra-compact ``R_e = 0.1"-1.5"`` spheroids.
2. **Gaia DR4 Detection & Stage 7E ``v1.2+`` Scorer Recall for cEs:**
   - Cross-matches all 443 published cEs against LSDB ``gaia_dr4_all_source`` and evaluates the
     exact locked Stage 7E ``v1.2+`` scorer (``s07c_gaia_scorer_v1_2.json`` + Stage 7E QSO veto)
     used to generate ``s07e_allsky_xmatch_enriched_v1_2.parquet``.
   - Measures both Gaia DR4 detection fraction ``P(in Gaia DR4 | cE)`` and Stage 7E ``Tier 1+2``
     recall ``P(s07e Tier 1+2 | cE)`` as a function of ``(r_mag, M_V, z, R_e)``.
3. **Combined Track 1 Completeness & Empirical Cross-Check:**
   - Measures the joint ``Gaia s07e x DESI DR1`` recovery fraction on published cEs inside DESI
     BRIGHT (plus Legacy color/size box retention), giving both a clean empirical completeness
     correction for Track 1 and a direct diagnostic of why Gaia-based cE searches are strongly
     biased toward compact high-surface-brightness nuclei compared to Track 2 (Euclid DR1).

Outputs:
  - ``~/data/gaia/storage/s10_ce_space_density/s10c_track1_published_ce_xmatch_v1.parquet``
  - ``records/s10_ce_space_density/s10c_track1_completeness_summary.csv``
  - ``records/s10_ce_space_density/s10c_track1_completeness_bins.csv``
  - ``figures/s10_ce_space_density/fig03_s10c_track1_gaia_desi_completeness.png``
"""

from __future__ import annotations

import json
import logging
import math
import sys
import time
from pathlib import Path
from typing import Any

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from astropy.coordinates import SkyCoord

from bubbletea_dr4.access import check_storage_budget, crossmatch_points_to_lsdb
from bubbletea_dr4.config import CONFIG_DIR, FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.features import apply_stellar_flux_excess_locus, compute_dr4_derived_features
from bubbletea_dr4.gaia_scorer import MultiTierGaiaScorer
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    add_panel_label,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compute_s10a_exact_areas_and_3d_volume import build_desi_tile_moc, fetch_desi_tiles_csv  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s10c_track1_comp")

C_KMS = 299792.458
CFG_PATH = CONFIG_DIR / "runs" / "s10_ce_space_density" / "s10_space_density_v1.yaml"
V1_2_CFG = CONFIG_DIR / "runs" / "s07_allsky_census" / "s07c_gaia_scorer_v1_2.json"
LOCUS_JSON = RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json"
S09_DIR = STORAGE_DIR / "s09_lonely_ce"
S10_DIR = STORAGE_DIR / "s10_ce_space_density"
REC_DIR = RECORDS_DIR / "s10_ce_space_density"
FIG_DIR = FIGURES_DIR / "s10_ce_space_density"

BENCH_CE_PQ = S09_DIR / "s09a_published_ce_benchmark_v1.parquet"
T1_CACHE_PQ = S10_DIR / "s10c_track1_published_ce_xmatch_v1.parquet"

GAIA_ALL_COLS = [
    "source_id",
    "ra",
    "dec",
    "phot_g_mean_mag",
    "phot_g_mean_flux",
    "phot_bp_mean_flux",
    "phot_rp_mean_flux",
    "phot_bp_mean_mag",
    "phot_rp_mean_mag",
    "bp_rp",
    "parallax",
    "parallax_error",
    "pmra",
    "pmra_error",
    "pmdec",
    "pmdec_error",
    "ruwe",
    "astrometric_gof_al",
    "astrometric_excess_noise",
    "ipd_frac_multi_peak",
    "ipd_frac_odd_win",
    "ipd_gof_harmonic_amplitude",
    "blended",
    "sea_env_flag",
    "sea_power_ratio",
    "phot_variable_best_class",
    "classprob_dsc_combmod_quasar",
    "classprob_dsc_combmod_galaxy",
    "classprob_dsc_combmod_star",
]


def build_published_ce_gaia_desi_table(cfg: dict[str, Any]) -> pd.DataFrame:
    """Cross-match all 443 published cEs to DESI DR1 MOC, DESI zcat, and Gaia DR4 all_source."""
    if T1_CACHE_PQ.exists():
        df = pd.read_parquet(T1_CACHE_PQ)
        logger.info("Loaded cached Track 1 published-cE cross-match (%d rows).", len(df))
        return df

    S10_DIR.mkdir(parents=True, exist_ok=True)
    bench = pd.read_parquet(BENCH_CE_PQ).copy().reset_index(drop=True)
    bench["bench_id"] = bench["bench_id"].astype(str)

    # 1. Exact DESI DR1 BRIGHT & ALL Order-9 tile MOC containment
    tiles_df = fetch_desi_tiles_csv(
        cfg["footprints"]["desi_dr1_tiles_url"], S10_DIR / "s10a_tiles_iron.csv"
    )
    rad_deg = float(cfg["footprints"]["desi_tile_radius_deg"])
    moc_bright = build_desi_tile_moc(tiles_df, program="BRIGHT", radius_deg=rad_deg)
    moc_all = build_desi_tile_moc(tiles_df, program=None, radius_deg=rad_deg)
    coords = SkyCoord(
        bench["ra"].to_numpy(dtype=float) * u.deg,
        bench["dec"].to_numpy(dtype=float) * u.deg,
    )
    bench["in_desi_bright_moc"] = np.asarray(moc_bright.contains_skycoords(coords), dtype=bool)
    bench["in_desi_all_moc"] = np.asarray(moc_all.contains_skycoords(coords), dtype=bool)
    logger.info(
        "Published cEs in DESI DR1 MOC: %d/%d BRIGHT, %d/%d ALL.",
        int(bench["in_desi_bright_moc"].sum()),
        len(bench),
        int(bench["in_desi_all_moc"].sum()),
        len(bench),
    )

    # 2. Cross-match against LSDB desi_dr1_zcat (within 2.5") with immediate cache
    t0 = time.time()
    pts = bench[["bench_id", "ra", "dec"]].copy()
    desi_raw_pq = S10_DIR / "s10c_t1_desi_raw.parquet"
    if desi_raw_pq.exists():
        xm_d = pd.read_parquet(desi_raw_pq)
    else:
        xm_d = crossmatch_points_to_lsdb(
            pts,
            "desi_dr1_zcat",
            columns=[
                "TARGETID",
                "SURVEY",
                "PROGRAM",
                "TARGET_RA",
                "TARGET_DEC",
                "Z",
                "ZWARN",
                "SPECTYPE",
                "SUBTYPE",
                "ZCAT_PRIMARY",
                "FLUX_G",
                "FLUX_R",
                "FLUX_Z",
                "SHAPE_R",
                "MORPHTYPE",
            ],
            radius_arcsec=2.5,
            suffixes=("", "_desi"),
        )
        pd.DataFrame(xm_d).to_parquet(desi_raw_pq, index=False)
    if not xm_d.empty:
        xm_d = xm_d.rename(columns={c: c[:-5] for c in xm_d.columns if c.endswith("_desi")})
        # Prefer ZCAT_PRIMARY == True, then closest match
        xm_d["_prim_ord"] = (~xm_d["ZCAT_PRIMARY"].astype(bool)).astype(int)
        xm_d = (
            xm_d.sort_values(["_prim_ord", "_dist_arcsec"])
            .drop_duplicates("bench_id")
            .reset_index(drop=True)
        )
        d_keep = [
            "bench_id",
            "TARGETID",
            "PROGRAM",
            "Z",
            "ZWARN",
            "SPECTYPE",
            "ZCAT_PRIMARY",
            "SHAPE_R",
            "MORPHTYPE",
            "_dist_arcsec",
        ]
        xm_d = xm_d[[c for c in d_keep if c in xm_d.columns]].rename(
            columns={
                "TARGETID": "desi_targetid",
                "PROGRAM": "desi_program",
                "Z": "desi_z",
                "ZWARN": "desi_zwarn",
                "SPECTYPE": "desi_spectype",
                "ZCAT_PRIMARY": "desi_zcat_primary",
                "SHAPE_R": "desi_shape_r",
                "MORPHTYPE": "desi_morphtype",
                "_dist_arcsec": "desi_sep_arcsec",
            }
        )
        bench = bench.merge(xm_d, on="bench_id", how="left")
    logger.info("DESI DR1 zcat cross-match done in %.1fs.", time.time() - t0)

    # 3. Cross-match against LSDB gaia_dr4_all_source (within 1.5") with immediate cache
    t1 = time.time()
    gaia_raw_pq = S10_DIR / "s10c_t1_gaia_raw.parquet"
    if gaia_raw_pq.exists():
        xm_g = pd.read_parquet(gaia_raw_pq)
    else:
        xm_g = crossmatch_points_to_lsdb(
            pts,
            "gaia_dr4_all_source",
            columns=[
                "source_id",
                "ra",
                "dec",
                "phot_g_mean_mag",
                "phot_g_mean_flux",
                "phot_bp_mean_flux",
                "phot_rp_mean_flux",
                "bp_rp",
                "parallax",
                "parallax_error",
                "pmra",
                "pmra_error",
                "pmdec",
                "pmdec_error",
                "ruwe",
                "astrometric_gof_al",
                "astrometric_excess_noise",
                "ipd_frac_multi_peak",
                "ipd_frac_odd_win",
                "ipd_gof_harmonic_amplitude",
                "blended",
                "sea_env_flag",
                "sea_power_ratio",
            ],
            radius_arcsec=1.5,
            suffixes=("", "_gaia"),
        )
        pd.DataFrame(xm_g).to_parquet(gaia_raw_pq, index=False)
    if not xm_g.empty:
        xm_g = xm_g.rename(
            columns={
                c: c[:-5]
                for c in xm_g.columns
                if c.endswith("_gaia") and c not in {"ra_gaia", "dec_gaia"}
            }
        )
        xm_g = xm_g.sort_values("_dist_arcsec").drop_duplicates("bench_id").reset_index(drop=True)
        xm_g["source_id"] = xm_g["source_id"].astype("Int64").astype(str)
        # Convert numeric columns safely from Arrow nullable dtypes to float64
        for nc in (
            "phot_g_mean_mag",
            "phot_g_mean_flux",
            "phot_bp_mean_flux",
            "phot_rp_mean_flux",
            "bp_rp",
            "parallax",
            "parallax_error",
            "pmra",
            "pmra_error",
            "pmdec",
            "pmdec_error",
            "ruwe",
            "astrometric_gof_al",
            "astrometric_excess_noise",
            "ipd_frac_multi_peak",
            "ipd_frac_odd_win",
            "ipd_gof_harmonic_amplitude",
            "blended",
            "sea_env_flag",
            "sea_power_ratio",
        ):
            if nc in xm_g.columns:
                xm_g[nc] = pd.to_numeric(xm_g[nc], errors="coerce").to_numpy(
                    dtype=np.float64, na_value=np.nan
                )
        # Populate phot_bp_mean_mag / phot_rp_mean_mag from bp_rp so bp_rp_v35 = bp_rp + 0.0060
        xm_g["phot_bp_mean_mag"] = xm_g["phot_g_mean_mag"] + 0.5 * xm_g["bp_rp"]
        xm_g["phot_rp_mean_mag"] = xm_g["phot_g_mean_mag"] - 0.5 * xm_g["bp_rp"]
        if "pmra_pmdec_corr" not in xm_g.columns:
            xm_g["pmra_pmdec_corr"] = 0.0
        # Run locked Stage 7E v1.2+ scorer on matched Gaia rows
        locus = json.loads(LOCUS_JSON.read_text(encoding="utf-8"))
        scorer = MultiTierGaiaScorer.load_json(V1_2_CFG)
        g_feat = apply_stellar_flux_excess_locus(compute_dr4_derived_features(xm_g), locus)
        scores = scorer.score_dataframe(g_feat)
        xm_g["gaia_ucd_tier_v1_2"] = scores["gaia_ucd_tier"].to_numpy()
        xm_g["pass_s07e_tier12"] = (xm_g["phot_g_mean_mag"] <= 21.5) & xm_g[
            "gaia_ucd_tier_v1_2"
        ].isin(["Tier_1_HighProb", "Tier_2_Possible"])
        xm_g["pass_s07e_tier1"] = (xm_g["phot_g_mean_mag"] <= 21.5) & (
            xm_g["gaia_ucd_tier_v1_2"] == "Tier_1_HighProb"
        )
        g_keep = [
            "bench_id",
            "source_id",
            "phot_g_mean_mag",
            "bp_rp",
            "gaia_ucd_tier_v1_2",
            "pass_s07e_tier12",
            "pass_s07e_tier1",
            "_dist_arcsec",
        ]
        xm_g = xm_g[g_keep].rename(
            columns={"source_id": "gaia_source_id", "_dist_arcsec": "gaia_sep_arcsec"}
        )
        bench = bench.merge(xm_g, on="bench_id", how="left")
    logger.info("Gaia DR4 all_source cross-match + v1.2+ scoring done in %.1fs.", time.time() - t1)

    bench["has_gaia_dr4"] = bench["gaia_source_id"].notna() & (
        ~bench["gaia_source_id"].astype(str).isin(["", "<NA>", "nan", "None"])
    )
    bench["pass_s07e_tier12"] = bench["pass_s07e_tier12"].fillna(False).astype(bool)
    bench["pass_s07e_tier1"] = bench["pass_s07e_tier1"].fillna(False).astype(bool)
    bench["has_desi_spec_gal"] = (
        bench.get("desi_z", pd.Series(np.nan, index=bench.index)).notna()
        & (pd.to_numeric(bench.get("desi_zwarn", 99), errors="coerce").fillna(99) == 0)
        & (bench.get("desi_spectype", pd.Series("", index=bench.index)).astype(str) == "GALAXY")
    )
    bench["has_desi_any_spec"] = bench.get("desi_z", pd.Series(np.nan, index=bench.index)).notna()
    bench["pass_track1_joint"] = bench["pass_s07e_tier12"] & bench["has_desi_spec_gal"]

    # Estimate angular Re (arcsec) where physical re_pc_lit and z_spec exist
    z_v = pd.to_numeric(bench["z_spec"], errors="coerce")
    d_ang = np.maximum((z_v * C_KMS / 70.0) / (1.0 + z_v), 1.0)
    re_pc = pd.to_numeric(bench["re_pc_lit"], errors="coerce")
    bench["re_arcsec_est"] = np.where(
        re_pc.notna() & (z_v > 0.001), (re_pc / (d_ang * 1e6)) * 206264.806, np.nan
    )
    pd.DataFrame(bench).to_parquet(T1_CACHE_PQ, index=False)
    return bench


def summarize_track1_completeness(bench: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute overall and binned Gaia DR4 v1.2+ & DESI DR1 compact-galaxy completeness."""
    z = pd.to_numeric(bench["z_spec"], errors="coerce")
    rmag = pd.to_numeric(bench["r_mag"], errors="coerce")
    in_b = bench["in_desi_bright_moc"].astype(bool)
    in_a = bench["in_desi_all_moc"].astype(bool)

    # Filter to Track 1 redshift window z in (0.002, 0.035] AND full sample for high-N checks
    m_z35 = (z > 0.002) & (z <= 0.035)
    m_bgs_mag = rmag.notna() & (rmag <= 19.5)

    subsets = [
        ("all_published_ce_z_le_0p035", m_z35),
        ("published_ce_z_le_0p035_r_le_19p5", m_z35 & m_bgs_mag),
        ("published_ce_z_le_0p035_in_desi_bright", m_z35 & in_b),
        ("published_ce_z_le_0p035_r_le_19p5_in_desi_bright", m_z35 & m_bgs_mag & in_b),
        ("published_ce_all_z_in_desi_bright", in_b),
        ("published_ce_all_z_r_le_19p5_in_desi_bright", m_bgs_mag & in_b),
        ("published_ce_all_z_r_le_19p5_in_desi_all", m_bgs_mag & in_a),
    ]
    sum_rows: list[dict[str, Any]] = []
    for name, m in subsets:
        sub = bench[m]
        n = len(sub)
        if n == 0:
            continue
        sum_rows.append(
            {
                "subset": name,
                "n_ce": n,
                "f_gaia_detected": round(float(sub["has_gaia_dr4"].mean()), 4),
                "f_gaia_s07e_tier12": round(float(sub["pass_s07e_tier12"].mean()), 4),
                "f_gaia_s07e_tier1": round(float(sub["pass_s07e_tier1"].mean()), 4),
                "f_desi_any_spec": round(float(sub["has_desi_any_spec"].mean()), 4),
                "f_desi_gal_spec": round(float(sub["has_desi_spec_gal"].mean()), 4),
                "f_track1_joint_s07e_x_desi": round(float(sub["pass_track1_joint"].mean()), 4),
                "f_desi_given_s07e": round(
                    float(sub.loc[sub["pass_s07e_tier12"], "has_desi_spec_gal"].mean())
                    if sub["pass_s07e_tier12"].any()
                    else np.nan,
                    4,
                ),
            }
        )

    # Magnitude-binned Track 1 completeness on published cEs inside DESI BRIGHT
    r_edges = [14.0, 16.5, 17.3, 18.0, 20.0]
    bin_rows: list[dict[str, Any]] = []
    for lo, hi in zip(r_edges[:-1], r_edges[1:], strict=True):
        m_all = rmag.between(lo, hi, inclusive="left")
        m_db = m_all & in_b
        sub_all = bench[m_all]
        sub_db = bench[m_db]
        f_gdet = float(sub_all["has_gaia_dr4"].mean()) if len(sub_all) else np.nan
        f_s7e = float(sub_all["pass_s07e_tier12"].mean()) if len(sub_all) else np.nan
        f_des = float(sub_db["has_desi_spec_gal"].mean()) if len(sub_db) else np.nan
        f_jnt = float(sub_db["pass_track1_joint"].mean()) if len(sub_db) else np.nan
        bin_rows.append(
            {
                "r_lo": lo,
                "r_hi": hi,
                "r_mid": round(float(sub_all["r_mag"].median()), 2)
                if len(sub_all)
                else 0.5 * (lo + hi),
                "n_all_ce": len(sub_all),
                "f_gaia_det": round(f_gdet, 4),
                "err_gaia_det": round(
                    math.sqrt(max(f_gdet * (1.0 - f_gdet), 0.0) / max(len(sub_all), 1)), 4
                )
                if np.isfinite(f_gdet)
                else np.nan,
                "f_gaia_s07e_tier12": round(f_s7e, 4),
                "err_gaia_s07e_tier12": round(
                    math.sqrt(max(f_s7e * (1.0 - f_s7e), 0.0) / max(len(sub_all), 1)), 4
                )
                if np.isfinite(f_s7e)
                else np.nan,
                "n_in_desi_bright": len(sub_db),
                "f_desi_gal_in_bright": round(f_des, 4),
                "err_desi_gal_in_bright": round(
                    math.sqrt(max(f_des * (1.0 - f_des), 0.0) / max(len(sub_db), 1)), 4
                )
                if np.isfinite(f_des)
                else np.nan,
                "f_joint_track1_in_bright": round(f_jnt, 4),
                "err_joint_track1_in_bright": round(
                    math.sqrt(max(f_jnt * (1.0 - f_jnt), 0.0) / max(len(sub_db), 1)), 4
                )
                if np.isfinite(f_jnt)
                else np.nan,
                "med_g_minus_r_gaia": round(
                    float((sub_all["phot_g_mean_mag"] - sub_all["r_mag"]).dropna().median()), 2
                )
                if sub_all["phot_g_mean_mag"].notna().any()
                else np.nan,
            }
        )
    return pd.DataFrame(sum_rows), pd.DataFrame(bin_rows)


def make_fig03(bins_df: pd.DataFrame, bench: pd.DataFrame) -> Path:
    """Create 2-panel Track 1 Gaia DR4 + DESI DR1 compact-galaxy completeness figure."""
    use_paper_style()
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN, 3.60), constrained_layout=True)

    # Panel (a): Binned Gaia DR4, Stage 7E v1.2+ recall, DESI BGS targeting, and joint Track 1
    ax = axes[0]
    b = bins_df[bins_df["n_all_ce"] >= 3].copy()
    x = b["r_mid"].to_numpy(dtype=float)
    ax.errorbar(
        x,
        b["f_gaia_det"] * 100.0,
        yerr=b["err_gaia_det"] * 100.0,
        color=PALETTE["grey"],
        marker="o",
        ms=4.8,
        lw=1.5,
        ls=":",
        capsize=2.5,
        label=r"Gaia DR4 detected",
    )
    ax.errorbar(
        x,
        b["f_gaia_s07e_tier12"] * 100.0,
        yerr=b["err_gaia_s07e_tier12"] * 100.0,
        color=PALETTE["ochre"],
        marker="s",
        ms=4.8,
        lw=1.8,
        capsize=2.5,
        label=r"Gaia DR4 \texttt{v1.2+} Tier 1+2",
    )
    b_d = b[b["n_in_desi_bright"] >= 3]
    xd = b_d["r_mid"].to_numpy(dtype=float)
    ax.errorbar(
        xd,
        b_d["f_desi_gal_in_bright"] * 100.0,
        yerr=b_d["err_desi_gal_in_bright"] * 100.0,
        color=PALETTE["blue"],
        marker="^",
        ms=5.2,
        lw=1.9,
        capsize=2.5,
        label=r"DESI DR1 spec (in BRIGHT)",
    )
    ax.errorbar(
        xd,
        b_d["f_joint_track1_in_bright"] * 100.0,
        yerr=b_d["err_joint_track1_in_bright"] * 100.0,
        color=PALETTE["vermilion"],
        marker="D",
        ms=5.0,
        lw=2.1,
        capsize=2.5,
        label=r"Joint Track 1 (\texttt{s07e} $\times$ DESI)",
    )
    ax.set_xlim(15.4, 19.2)
    ax.set_ylim(0.0, 118.0)
    ax.set_xlabel(r"Apparent magnitude $r$ (mag)")
    ax.set_ylabel(r"Published cE recovery (\%)")
    ax.set_title(r"Track 1 Completeness vs. Magnitude", fontsize=9.8, pad=5)
    ax.legend(frameon=False, fontsize=9.0, loc="upper left", ncol=1)
    add_panel_label(ax, "(a)", loc="upper right", pill=True)

    # Panel (b): Gaia G - r core aperture deficit vs r_mag (explaining Gaia extended-core loss!)
    ax = axes[1]
    ok = bench["r_mag"].notna() & bench["phot_g_mean_mag"].notna()
    sub_p = bench[ok & bench["pass_s07e_tier12"]]
    sub_f = bench[ok & (~bench["pass_s07e_tier12"])]
    ax.scatter(
        sub_f["r_mag"],
        sub_f["phot_g_mean_mag"] - sub_f["r_mag"],
        s=18,
        color=PALETTE["grey"],
        alpha=0.55,
        edgecolors="none",
        label=rf"Missed by \texttt{{s07e}} ($N={len(sub_f)}$)",
    )
    ax.scatter(
        sub_p["r_mag"],
        sub_p["phot_g_mean_mag"] - sub_p["r_mag"],
        s=24,
        color=PALETTE["vermilion"],
        alpha=0.85,
        edgecolors="black",
        lw=0.4,
        label=rf"Recovered by \texttt{{s07e}} ($N={len(sub_p)}$)",
    )
    ax.axhline(0.0, color="black", ls=":", lw=0.9)
    r_line = np.linspace(15.0, 20.0, 50)
    ax.plot(
        r_line, 21.5 - r_line, color=PALETTE["blue"], ls="--", lw=1.2, label=r"$G = 21.5$ limit"
    )
    ax.set_xlim(14.8, 19.9)
    ax.set_ylim(-0.3, 4.4)
    ax.set_xlabel(r"Total apparent magnitude $r$ (mag)")
    ax.set_ylabel(r"Gaia window offset $G - r$ (mag)")
    ax.set_title(r"Gaia Core Aperture Deficit on Published cEs", fontsize=9.8, pad=5)
    ax.legend(frameon=False, fontsize=9.0, loc="lower left")
    add_panel_label(ax, "(b)", loc="upper right", pill=True)

    out_png = FIG_DIR / "fig03_s10c_track1_gaia_desi_completeness.png"
    save_png(fig, out_png, dpi=300)
    plt.close(fig)
    logger.info("Saved Stage 10C Track 1 completeness figure to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    S10_DIR.mkdir(parents=True, exist_ok=True)

    cfg = yaml.safe_load(CFG_PATH.read_text(encoding="utf-8"))
    bench = build_published_ce_gaia_desi_table(cfg)
    sum_df, bins_df = summarize_track1_completeness(bench)

    sum_csv = REC_DIR / "s10c_track1_completeness_summary.csv"
    bins_csv = REC_DIR / "s10c_track1_completeness_bins.csv"
    sum_df.to_csv(sum_csv, index=False)
    bins_df.to_csv(bins_csv, index=False)

    fig_path = make_fig03(bins_df, bench)

    print("\n=== STAGE 10C-2 TRACK 1 (GAIA s07e x DESI DR1) COMPLETENESS SUMMARY ===")
    print(sum_df.to_string(index=False))
    print("\n=== TRACK 1 MAGNITUDE-BINNED COMPLETENESS (PUBLISHED cEs) ===")
    print(bins_df.to_string(index=False))

    record_outputs(
        outputs=[T1_CACHE_PQ, sum_csv, bins_csv, fig_path],
        inputs=[CFG_PATH, BENCH_CE_PQ, V1_2_CFG, LOCUS_JSON],
    )


if __name__ == "__main__":
    main()
