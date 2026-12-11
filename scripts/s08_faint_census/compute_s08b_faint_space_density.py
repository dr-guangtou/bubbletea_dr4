"""Stage 8B: Faint (G <= 21.5) Lonely-UCD Volume Space-Density Constraint Across Euclid DR1.

Extends Stage 5B's bright (G <= 20.0, D < 18 Mpc) lonely-UCD constraint by 1.5 mag deeper
in apparent luminosity (G <= 21.5) and out to the locked Stage 7B host-atlas horizon
(D <= 30 Mpc) across the 1,670.2 deg^2 strict 1.5 R_vir Euclid DR1 lonely sky (1,809.5 deg^2
primary 1.0 R_vir):

1. Measures exact surveyed solid angles directly from ``s07b_locked_lonely_mask_ord6_v1.parquet``,
   separating Euclid-South (1,326.1 deg^2 strict, where Legacy DR10 SSP color cuts apply) from
   Euclid-North (344.1 deg^2 strict, no Legacy color cut).
2. Measures empirical Gaia DR4 ``v1.2+`` completeness P_Gaia(G) directly on confirmed DR4 UCDs
   (``s01_confirmed_ucds_dr4_v1.parquet``) + zero-Voggel vetted faint UCDs
   (``s07c1_non_gaia_candidates_dr4_v1.parquet``), using the 100% exhaustive survey mode:
     - ``Tier 1 + Tier 2`` for ``G <= 20.5`` (100% cross-matched & broadband EAZY screened),
     - ``Tier 1`` for ``20.5 < G <= 21.5`` (100% cross-matched & broadband EAZY screened).
   (Faint ``20.5 < G <= 21.5`` Tier 2 candidates from the 9.0% audit subsample are logged
   separately without sampling-weight extrapolation.)
3. Folds in every measured downstream efficiency explicitly:
     - Euclid DR1 MER match efficiency inside the Euclid MOC (measured on ``s07e``),
     - Stage 4A Fornax ``Option E_core`` retention (40/43 = 93.0%),
     - Legacy DR10 SSP color-box recall on Legacy-covered confirmed DR4 UCDs (South only),
     - Conservative EAZY + VIS resolution verification recall on unblended resolved Fornax
       UCD controls (``s06d``).
4. Reads the final verified Stage 7F-3B + Stage 8A-3B premier local-UCD finalist census and
   computes exact Garwood 95% Poisson upper limits, two-sided 95% detection brackets,
   P_UCD-weighted expected densities, and N=0 spectroscopic confirmation floors across
   M_G in [-12.5, -8.5] for both D <= 30 Mpc and D <= 18 Mpc (apples-to-apples with Stage 5B).

Outputs:
  - ``records/s08_faint_census/s08b_faint_space_density_constraints.csv``
  - ``records/s08_faint_census/s08b_completeness_and_efficiency_budget.csv``
  - ``figures/s08_faint_census/fig03_s08b_faint_space_density_constraint.png``
"""

from __future__ import annotations

import json
import logging
import math
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import CONFIG_DIR, FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.features import (
    apply_stellar_flux_excess_locus,
    compute_dr4_derived_features,
    compute_legacy_wise_features,
)
from bubbletea_dr4.gaia_scorer import MultiTierGaiaScorer
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    add_panel_label,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s08b_faint_density")

DEG2_PER_SR = (180.0 / math.pi) ** 2
SKY_DEG2 = 4.0 * math.pi * DEG2_PER_SR

S07_DIR = STORAGE_DIR / "s07_allsky"
S08_DIR = STORAGE_DIR / "s08_faint_census"
S06_DIR = STORAGE_DIR / "s06_photoz"
REC_DIR = RECORDS_DIR / "s08_faint_census"
FIG_DIR = FIGURES_DIR / "s08_faint_census"

V1_2_CFG = CONFIG_DIR / "runs" / "s07_allsky_census" / "s07c_gaia_scorer_v1_2.json"
MASK_PQ = S07_DIR / "s07b_locked_lonely_mask_ord6_v1.parquet"
S07E_PQ = S07_DIR / "s07e_allsky_xmatch_enriched_v1_2.parquet"
S07F_TOP3_PQ = S07_DIR / "s07f_3b_top3_fulldepth_comparison_v1.parquet"
S08A_UNIFIED_PQ = S08_DIR / "s08a_3b_expanded_unified_v1.parquet"
S06D_PQ = S06_DIR / "s06d_unified_assessment_v1.parquet"
S05B_CSV = RECORDS_DIR / "s05_verification" / "s05b_space_density_constraints.csv"


def garwood_poisson_ci(n_obs: int, cl: float = 0.95) -> tuple[float, float, float]:
    """Return exact Garwood Poisson (lo_2sided, hi_2sided, ul_1sided) at confidence level cl."""
    if n_obs < 0:
        raise ValueError(f"n_obs must be nonnegative, got {n_obs}")
    alpha = 1.0 - cl
    lo = 0.0 if n_obs == 0 else 0.5 * float(chi2.ppf(alpha / 2.0, 2 * n_obs))
    hi_2 = 0.5 * float(chi2.ppf(1.0 - alpha / 2.0, 2 * (n_obs + 1)))
    ul_1 = 0.5 * float(chi2.ppf(cl, 2 * (n_obs + 1)))
    return lo, hi_2, ul_1


def effective_volume_faint_mpc3(
    m_g_abs: float,
    area_deg2: float,
    g_mid: np.ndarray,
    p_gaia_g: np.ndarray,
    *,
    extra_eff: float = 1.0,
    d_min_mpc: float = 0.5,
    d_max_mpc: float = 30.0,
    g_lim: float = 21.5,
    n_grid: int = 500,
) -> tuple[float, float, float]:
    """Integrate V_eff = Omega * int (extra_eff * P_Gaia(G(D))) * D^2 dD over [d_min, d_hi].

    Returns ``(v_eff_mpc3, v_geom_mpc3, d_horizon_mpc)``.
    """
    omega_sr = area_deg2 / DEG2_PER_SR
    d_lim = 10.0 ** ((g_lim - m_g_abs - 25.0) / 5.0)
    d_hi = min(d_max_mpc, d_lim)
    if d_hi <= d_min_mpc or area_deg2 <= 0.0 or extra_eff <= 0.0:
        return 0.0, 0.0, float(max(d_hi, 0.0))
    d_grid = np.linspace(d_min_mpc, d_hi, n_grid)
    g_app = m_g_abs + 5.0 * np.log10(d_grid) + 25.0
    p_det = extra_eff * np.interp(np.clip(g_app, g_mid[0], g_mid[-1]), g_mid, p_gaia_g)
    v_eff = float(omega_sr * np.trapezoid(p_det * (d_grid**2), d_grid))
    v_geom = float(omega_sr * (d_hi**3 - d_min_mpc**3) / 3.0)
    return v_eff, v_geom, float(d_hi)


def measure_locked_areas() -> dict[str, float]:
    """Measure exact order-6 HEALPix locked lonely-sky areas (all-sky and Euclid DR1)."""
    mask = pd.read_parquet(MASK_PQ)
    pix_deg2 = SKY_DEG2 / float(12 * (4**6))
    in_n = mask["in_euclid_dr1_north"].astype(bool)
    in_s = mask["in_euclid_dr1_south"].astype(bool)
    in_euc = in_n | in_s
    p1 = mask["is_lonely_primary"].astype(bool)
    s15 = mask["is_lonely_strict_1p5rvir"].astype(bool)
    return {
        "allsky_primary_deg2": float(p1.sum()) * pix_deg2,
        "allsky_strict_deg2": float(s15.sum()) * pix_deg2,
        "euclid_primary_deg2": float((p1 & in_euc).sum()) * pix_deg2,
        "euclid_strict_deg2": float((s15 & in_euc).sum()) * pix_deg2,
        "euclid_south_strict_deg2": float((s15 & in_s).sum()) * pix_deg2,
        "euclid_north_strict_deg2": float((s15 & in_n).sum()) * pix_deg2,
        "euclid_south_primary_deg2": float((p1 & in_s).sum()) * pix_deg2,
        "euclid_north_primary_deg2": float((p1 & in_n).sum()) * pix_deg2,
    }


def measure_empirical_completeness() -> tuple[pd.DataFrame, dict[str, float]]:
    """Measure Gaia v1.2+ P_det(G) to G=21.5 and every downstream pipeline efficiency factor."""
    locus = json.loads(
        (RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json").read_text(
            encoding="utf-8"
        )
    )
    scorer = MultiTierGaiaScorer.load_json(V1_2_CFG)

    # Confirmed DR4 UCDs
    b1 = pd.read_parquet(STORAGE_DIR / "benchmarks" / "s01_confirmed_ucds_dr4_v1.parquet")
    b1 = b1[b1["source_id"].notna()].copy()
    b1_f = compute_legacy_wise_features(
        apply_stellar_flux_excess_locus(compute_dr4_derived_features(b1), locus)
    )
    b1_f["tier_v1_2"] = scorer.score_dataframe(b1_f)["gaia_ucd_tier"]
    b1_f["sample_src"] = "confirmed_spec_ucd"

    # Zero-Voggel vetted faint UCDs (extends cleanly to G=21.5)
    b2 = pd.read_parquet(S07_DIR / "s07c1_non_gaia_candidates_dr4_v1.parquet")
    b2v = b2[b2["is_vetted_non_gaia_cand"].astype(bool)].copy()
    b2_f = compute_legacy_wise_features(
        apply_stellar_flux_excess_locus(compute_dr4_derived_features(b2v), locus)
    )
    b2_f["tier_v1_2"] = scorer.score_dataframe(b2_f)["gaia_ucd_tier"]
    b2_f["sample_src"] = "vetted_faint_ucd"

    comb = pd.concat(
        [
            b1_f,
            b2_f[~b2_f["source_id"].astype(str).isin(set(b1_f["source_id"].astype(str)))],
        ],
        ignore_index=True,
    )

    # Bin edges aligned with the exhaustive Tier 1+2 (G <= 20.5) vs Tier 1 (20.5 < G <= 21.5) split
    edges = np.array([17.0, 19.0, 19.8, 20.5, 20.85, 21.15, 21.50])
    bin_rows: list[dict[str, Any]] = []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        sub = comb[(comb["phot_g_mean_mag"] >= lo) & (comb["phot_g_mean_mag"] < hi)]
        n_tot = len(sub)
        n_t1 = int((sub["tier_v1_2"] == "Tier_1_HighProb").sum())
        n_t12 = int(sub["tier_v1_2"].isin(["Tier_1_HighProb", "Tier_2_Possible"]).sum())
        p_t1 = n_t1 / max(n_tot, 1)
        p_t12 = n_t12 / max(n_tot, 1)
        # Exhaustive mode uses Tier 1+2 for G <= 20.5, Tier 1 only for 20.5 < G <= 21.5
        p_exh = p_t12 if hi <= 20.501 else p_t1
        bin_rows.append(
            {
                "g_lo": float(lo),
                "g_hi": float(hi),
                "g_mid": float(sub["phot_g_mean_mag"].median()) if n_tot else 0.5 * (lo + hi),
                "n_ucd_bin": n_tot,
                "n_tier1": n_t1,
                "n_tier1_plus_2": n_t12,
                "p_tier1": round(p_t1, 4),
                "p_tier1_plus_2": round(p_t12, 4),
                "p_exhaustive_euclid": round(p_exh, 4),
            }
        )
    bins_df = pd.DataFrame(bin_rows)

    # Downstream efficiencies measured directly from data:
    # 1. Euclid DR1 MER match efficiency inside Euclid MOC (Tier 1 in s07e)
    s7e = pd.read_parquet(S07E_PQ)
    in_euc = s7e["in_euclid_dr1_north"].astype(bool) | s7e["in_euclid_dr1_south"].astype(bool)
    t1_euc = s7e[in_euc & (s7e["gaia_ucd_tier_v1_2"] == "Tier_1_HighProb")]
    eff_mer_match = float(t1_euc["euclid_object_id"].notna().mean())

    # 2. Fornax Option E_core recall (Stage 4A)
    fornax_df = pd.read_csv(
        RECORDS_DIR / "s04_lonely_search" / "s04a_fornax_ucd_euclid_benchmark.csv"
    )
    euc_opt_e = fornax_df[fornax_df["pass_option_e"].fillna(False)]
    eff_ecore = (
        float(euc_opt_e["pass_option_e_core"].mean()) if not euc_opt_e.empty else 40.0 / 43.0
    )

    # 3. Legacy DR10 SSP color-box recall (South only) on confirmed DR4 UCDs
    has_ls = b1_f["ls_type"].notna() & (~b1_f["ls_type"].astype(str).isin(["", "None", "nan"]))
    ls_sub = b1_f[has_ls]
    m_leg = (
        ls_sub["ls_g_minus_r"].between(0.40, 0.95)
        & ls_sub["ls_r_minus_z"].between(0.25, 0.75)
        & (ls_sub["ls_z_minus_w1_ab"].isna() | (ls_sub["ls_z_minus_w1_ab"] <= 0.15))
        & (ls_sub["ls_w1_minus_w2_vega"].isna() | (ls_sub["ls_w1_minus_w2_vega"] <= 0.35))
    )
    eff_legacy_ssp = float(m_leg.mean())

    # 4. EAZY + VIS-resolved verification recall on unblended VIS-resolved Fornax UCD controls
    s6d = pd.read_parquet(S06D_PQ)
    ctrl_ucd = s6d[s6d["group"] == "Control_FornaxUCD"]
    # Exclude 2 cluster-core NGC 1399 WISE-blended controls (z_med > 0.30) and 1 unresolved
    unblended_res = ctrl_ucd[
        (ctrl_ucd["z_cal_med"] < 0.20) & (ctrl_ucd["re_adopted_arcsec"] >= 0.060)
    ]
    eff_eazy_vis = (
        float((unblended_res["prob_local_ucd"] >= 0.15).mean()) if len(unblended_res) else 0.80
    )

    effs = {
        "eff_mer_match": round(eff_mer_match, 4),
        "eff_ecore": round(eff_ecore, 4),
        "eff_legacy_ssp_south": round(eff_legacy_ssp, 4),
        "eff_eazy_vis_verify": round(eff_eazy_vis, 4),
        "eff_south_conservative": round(
            eff_mer_match * eff_ecore * eff_legacy_ssp * eff_eazy_vis, 4
        ),
        "eff_north_conservative": round(eff_mer_match * eff_ecore * 1.0 * eff_eazy_vis, 4),
        "eff_baseline_ecore_only": round(eff_ecore, 4),
    }
    return bins_df, effs


def gather_verified_exhaustive_census() -> dict[str, Any]:
    """Gather all verified premier local-UCD finalists in the 100% exhaustive Euclid census."""
    top3_7f = pd.read_parquet(S07F_TOP3_PQ)
    top3_7f["source_id"] = top3_7f["source_id"].astype(str)
    s8a = pd.read_parquet(S08A_UNIFIED_PQ)
    s8a["source_id"] = s8a["source_id"].astype(str)

    # Exhaustive Tier 1 (G <= 21.5) + Tier 2 (G <= 20.5) premier finalists (p_ucd_box >= 0.15)
    t1_7f_ids = top3_7f["source_id"].tolist()
    p_ucd_7f = top3_7f["full_p_ucd_box"].to_numpy(dtype=float)

    s8a_exh_new = s8a[
        (s8a["s08a_verdict"] == "Top_Local_UCD_Finalist")
        & (s8a["stage8a_origin"] != "Tier2_faint_20p5_21p5")
        & (~s8a["source_id"].isin(set(t1_7f_ids)))
    ]
    s8a_t2_audit_new = s8a[
        (s8a["s08a_verdict"] == "Top_Local_UCD_Finalist")
        & (s8a["stage8a_origin"] == "Tier2_faint_20p5_21p5")
    ]

    all_exh_p_ucd = np.concatenate([p_ucd_7f, s8a_exh_new["p_ucd_box"].to_numpy(dtype=float)])
    all_exh_ids = t1_7f_ids + s8a_exh_new["source_id"].tolist()

    return {
        "n_premier_exhaustive": int(len(all_exh_ids)),
        "premier_exhaustive_ids": all_exh_ids,
        "sum_p_ucd_exhaustive": float(np.sum(all_exh_p_ucd)),
        "n_tier2_faint_audit_new": int(len(s8a_t2_audit_new)),
        "tier2_faint_audit_ids": s8a_t2_audit_new["source_id"].tolist(),
        "sum_p_ucd_t2_audit": float(s8a_t2_audit_new["p_ucd_box"].sum())
        if len(s8a_t2_audit_new)
        else 0.0,
    }


def make_fig03(
    mg_fine: np.ndarray,
    curves: dict[str, np.ndarray],
    areas: dict[str, float],
    census: dict[str, Any],
    n_gal_ref: float,
    s05b_df: pd.DataFrame,
) -> Path:
    """Create publication-grade 2-panel Stage 8B faint space-density constraint figure."""
    use_paper_style()
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN * 1.45, 4.4), constrained_layout=True)

    # Panel (a): Effective surveyed volume V_eff(M_G)
    ax = axes[0]
    ax.plot(
        mg_fine,
        curves["vgeom_euc_d30"],
        color=PALETTE["grey"],
        ls="--",
        lw=1.2,
        label=r"Euclid geometric ($1{,}670\,\mathrm{deg}^2$, $D\le 30$\,Mpc)",
    )
    ax.plot(
        mg_fine,
        curves["veff_euc_cons_d30"],
        color=PALETTE["vermilion"],
        lw=2.1,
        label=r"Euclid $G\le 21.5$ $V_{\mathrm{eff}}$ (full pipeline, $D\le 30$\,Mpc)",
    )
    ax.plot(
        mg_fine,
        curves["veff_euc_cons_d18"],
        color=PALETTE["ochre"],
        lw=1.6,
        ls="-.",
        label=r"Euclid $G\le 21.5$ $V_{\mathrm{eff}}$ ($D\le 18$\,Mpc)",
    )
    ax.plot(
        mg_fine,
        curves["veff_allsky_d30"],
        color=PALETTE["blue"],
        lw=1.6,
        ls=":",
        label=r"All-sky $G\le 21.5$ $V_{\mathrm{eff}}$ ($20{,}057\,\mathrm{deg}^2$)",
    )
    # Overlay Stage 5B bright G <= 20.0 Euclid strict V_eff for direct comparison
    ax.plot(
        s05b_df["m_g_abs"],
        s05b_df["v_eff_euclid_strict_mpc3"],
        color="#34495E",
        marker="o",
        markersize=4.5,
        lw=1.3,
        ls="--",
        label=r"Stage 5B Euclid $G\le 20.0$ ($D\le 18$\,Mpc)",
    )
    ax.axvline(-11.28, color="#1E8449", ls=":", lw=1.2)
    ax.text(-11.35, 7.0e4, "M60-UCD1", fontsize=9.0, color="#1E8449", va="top", ha="left")
    ax.set_yscale("log")
    ax.set_ylim(5.0, 2.0e5)
    ax.set_xlim(-8.8, -12.6)
    ax.set_xlabel(r"Absolute Gaia magnitude $M_G$ (mag)")
    ax.set_ylabel(r"Effective surveyed volume $V_{\mathrm{eff}}$ ($\mathrm{Mpc}^3$)")
    ax.set_title(r"Faint ($G \le 21.5$) vs. Bright ($G \le 20.0$) Surveyed Volume", fontsize=10.5)
    ax.legend(frameon=True, framealpha=0.92, fontsize=9.0, loc="lower right")
    add_panel_label(ax, "(a)", loc="upper left", pill=True)

    # Panel (b): Space-density constraints & detection bracket
    ax = axes[1]
    n_p = census["n_premier_exhaustive"]
    sum_p = census["sum_p_ucd_exhaustive"]
    lo_p, hi_p, ul95_p = garwood_poisson_ci(n_p, 0.95)
    _, _, ul95_0 = garwood_poisson_ci(0, 0.95)

    veff_d30 = np.maximum(curves["veff_euc_cons_d30"], 1e-6)
    veff_all = np.maximum(curves["veff_allsky_d30"], 1e-6)

    # Shaded 95% two-sided Garwood detection band if all N_premier finalists are confirmed UCDs
    if n_p > 0:
        ax.fill_between(
            mg_fine,
            lo_p / veff_d30,
            hi_p / veff_d30,
            color="#FADBD8",
            alpha=0.55,
            zorder=2,
            label=rf"Euclid 95\% CI if $N={n_p}$ confirmed",
        )
        ax.plot(
            mg_fine,
            sum_p / veff_d30,
            color="#8E44AD",
            lw=1.7,
            ls="-.",
            zorder=4,
            label=rf"$P_{{\mathrm{{UCD}}}}$-weighted expected ($\sum P={sum_p:.2f}$)",
        )
    ax.plot(
        mg_fine,
        ul95_p / veff_d30,
        color=PALETTE["vermilion"],
        lw=2.1,
        zorder=5,
        label=rf"Euclid $G\le 21.5$ 95\% UL ($N={n_p}$, $D\le 30$\,Mpc)",
    )
    ax.plot(
        mg_fine,
        ul95_0 / veff_d30,
        color=PALETTE["ochre"],
        lw=1.5,
        ls="--",
        zorder=4,
        label=r"Euclid $G\le 21.5$ floor ($N=0$, 95\% UL)",
    )
    ax.plot(
        mg_fine,
        ul95_0 / veff_all,
        color=PALETTE["blue"],
        lw=1.6,
        ls=":",
        zorder=4,
        label=r"All-sky $G\le 21.5$ floor ($N=0$, 95\% UL)",
    )
    # Overlay Stage 5B bright G <= 20.0 Euclid Gold 95% UL
    ax.plot(
        s05b_df["m_g_abs"],
        s05b_df["ul95_euclid_gold_strict_mpc3"],
        color="#34495E",
        marker="o",
        markersize=4.5,
        lw=1.3,
        ls="--",
        label=r"Stage 5B Euclid $G\le 20.0$ 95\% UL (Gold $N=10$)",
    )

    ax.axhline(n_gal_ref, color=PALETTE["grey"], ls="-.", lw=1.1)
    ax.text(
        -12.50,
        n_gal_ref * 1.25,
        r"Local $M_* \ge 0.1\,M_{*,\mathrm{MW}}$ galaxies",
        fontsize=9.0,
        color="#566573",
        ha="right",
    )
    ax.set_yscale("log")
    ax.set_ylim(4e-5, 12.0)
    ax.set_xlim(-8.8, -12.6)
    ax.set_xlabel(r"Absolute Gaia magnitude $M_G$ (mag)")
    ax.set_ylabel(r"Lonely UCD space density $n_{\mathrm{lonely}}$ ($\mathrm{Mpc}^{-3}$)")
    ax.set_title(r"Faint ($G \le 21.5$, $D \le 30$\,Mpc) Space-Density Constraint", fontsize=10.5)
    ax.legend(frameon=True, framealpha=0.92, fontsize=9.0, loc="upper right")
    add_panel_label(ax, "(b)", loc="lower left", pill=True)

    out_png = FIG_DIR / "fig03_s08b_faint_space_density_constraint.png"
    save_png(fig, out_png, dpi=250)
    plt.close(fig)
    logger.info("Saved Stage 8B space-density figure to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    areas = measure_locked_areas()
    bins_df, effs = measure_empirical_completeness()
    census = gather_verified_exhaustive_census()
    s05b_df = pd.read_csv(S05B_CSV)

    g_mid = bins_df["g_mid"].to_numpy(dtype=float)
    p_exh = bins_df["p_exhaustive_euclid"].to_numpy(dtype=float)

    # Save empirical completeness & efficiency budget table
    budget_rows = bins_df.to_dict(orient="records")
    for k, v in effs.items():
        budget_rows.append(
            {"g_lo": np.nan, "g_hi": np.nan, "g_mid": np.nan, "metric": k, "value": v}
        )
    for k, v in areas.items():
        budget_rows.append(
            {"g_lo": np.nan, "g_hi": np.nan, "g_mid": np.nan, "metric": k, "value": round(v, 2)}
        )
    budget_csv = REC_DIR / "s08b_completeness_and_efficiency_budget.csv"
    pd.DataFrame(budget_rows).to_csv(budget_csv, index=False)

    n_p = census["n_premier_exhaustive"]
    sum_p = census["sum_p_ucd_exhaustive"]
    lo_p, hi_p, ul95_p = garwood_poisson_ci(n_p, 0.95)
    _, _, ul95_0 = garwood_poisson_ci(0, 0.95)

    def _euclid_veff(
        mg: float, d_max: float, conservative: bool = True
    ) -> tuple[float, float, float]:
        e_s = effs["eff_south_conservative"] if conservative else effs["eff_baseline_ecore_only"]
        e_n = effs["eff_north_conservative"] if conservative else effs["eff_baseline_ecore_only"]
        vs, vgs, d_h = effective_volume_faint_mpc3(
            mg, areas["euclid_south_strict_deg2"], g_mid, p_exh, extra_eff=e_s, d_max_mpc=d_max
        )
        vn, vgn, _ = effective_volume_faint_mpc3(
            mg, areas["euclid_north_strict_deg2"], g_mid, p_exh, extra_eff=e_n, d_max_mpc=d_max
        )
        return vs + vn, vgs + vgn, d_h

    mg_grid = np.array([-12.5, -12.0, -11.5, -11.28, -11.0, -10.5, -10.0, -9.5, -9.0])
    rows: list[dict[str, Any]] = []
    for mg in mg_grid:
        veff_c30, vgeom_30, dh_30 = _euclid_veff(float(mg), 30.0, conservative=True)
        veff_b30, _, _ = _euclid_veff(float(mg), 30.0, conservative=False)
        veff_c18, vgeom_18, dh_18 = _euclid_veff(float(mg), 18.0, conservative=True)
        veff_all30, _, _ = effective_volume_faint_mpc3(
            float(mg),
            areas["allsky_strict_deg2"],
            g_mid,
            p_exh,
            extra_eff=effs["eff_south_conservative"],
            d_max_mpc=30.0,
        )
        rows.append(
            {
                "m_g_abs": float(mg),
                "d_horizon_d30_mpc": round(dh_30, 2),
                "v_geom_euclid_strict_d30_mpc3": round(vgeom_30, 1),
                "v_eff_euclid_cons_d30_mpc3": round(veff_c30, 1),
                "v_eff_euclid_base_d30_mpc3": round(veff_b30, 1),
                "v_eff_euclid_cons_d18_mpc3": round(veff_c18, 1),
                "v_eff_allsky_cons_d30_mpc3": round(veff_all30, 1),
                "n_premier_exhaustive": n_p,
                "sum_p_ucd_exhaustive": round(sum_p, 3),
                "ul95_euclid_premier_d30_mpc3": ul95_p / max(veff_c30, 1e-6),
                "ci95_euclid_premier_lo_d30_mpc3": lo_p / max(veff_c30, 1e-6),
                "ci95_euclid_premier_hi_d30_mpc3": hi_p / max(veff_c30, 1e-6),
                "expected_pucd_density_d30_mpc3": sum_p / max(veff_c30, 1e-6),
                "ul95_euclid_floor_n0_d30_mpc3": ul95_0 / max(veff_c30, 1e-6),
                "ul95_euclid_premier_d18_mpc3": ul95_p / max(veff_c18, 1e-6),
                "ul95_allsky_floor_n0_d30_mpc3": ul95_0 / max(veff_all30, 1e-6),
            }
        )

    res_df = pd.DataFrame(rows)
    out_csv = REC_DIR / "s08b_faint_space_density_constraints.csv"
    res_df.to_csv(out_csv, index=False)

    # Fine grid for publication figure
    mg_fine = np.linspace(-12.5, -8.8, 120)
    curves = {
        "vgeom_euc_d30": np.array([_euclid_veff(float(m), 30.0, True)[1] for m in mg_fine]),
        "veff_euc_cons_d30": np.array([_euclid_veff(float(m), 30.0, True)[0] for m in mg_fine]),
        "veff_euc_cons_d18": np.array([_euclid_veff(float(m), 18.0, True)[0] for m in mg_fine]),
        "veff_allsky_d30": np.array(
            [
                effective_volume_faint_mpc3(
                    float(m),
                    areas["allsky_strict_deg2"],
                    g_mid,
                    p_exh,
                    extra_eff=effs["eff_south_conservative"],
                    d_max_mpc=30.0,
                )[0]
                for m in mg_fine
            ]
        ),
    }

    gal_d30 = pd.read_parquet(STORAGE_DIR / "isolation" / "s03_massive_galaxies_d30mpc_v1.parquet")
    n_gal_ref = len(gal_d30) / ((4.0 / 3.0) * math.pi * (30.0**3))
    fig_path = make_fig03(mg_fine, curves, areas, census, n_gal_ref, s05b_df)

    print("\n=== STAGE 8B FAINT (G <= 21.5) SPACE-DENSITY SUMMARY ===")
    print("Locked strict 1.5 R_vir areas:", {k: round(v, 1) for k, v in areas.items()})
    print("Measured efficiency budget:", effs)
    print("Verified exhaustive premier census:", census)
    print("\nEmpirical Gaia v1.2+ completeness bins:")
    print(bins_df.to_string(index=False))
    print("\nSpace-density constraints (M_G, D_lim, V_eff_d30, UL95_premier, E[P_UCD]/V, UL95_N0):")
    print(
        res_df[
            [
                "m_g_abs",
                "d_horizon_d30_mpc",
                "v_eff_euclid_cons_d30_mpc3",
                "ul95_euclid_premier_d30_mpc3",
                "expected_pucd_density_d30_mpc3",
                "ul95_euclid_floor_n0_d30_mpc3",
            ]
        ].to_string(index=False)
    )

    record_outputs(
        outputs=[out_csv, budget_csv, fig_path],
        inputs=[MASK_PQ, S07E_PQ, S07F_TOP3_PQ, S08A_UNIFIED_PQ, S05B_CSV],
    )


if __name__ == "__main__":
    main()
