"""Phase 7C.2: Train, calibrate, ablate, and validate the transparent multi-tier Gaia-only scorer.

Evaluates four controlled model variants via 5-fold stratified cross-validation on Stage 1's
spectroscopic benchmark (285 confirmed UCDs, 1,500 DESI compact galaxies, 1,500 DESI QSOs,
1,496 clean DESI stars [excluding 4 known Redrock-misclassified M64 halo clusters], and
1,499 DR4 non-single stars) PLUS Phase 7C.1's independently vetted non-Gaia-selected faint
UCD candidates:
  - ``M1_spec_only_physics``: confirmed UCDs only, pure DR4 physical observables (no DSC).
  - ``M2_spec_plus_vetted_physics``: confirmed UCDs (w=1.0) + strict zero-Voggel vetted
    non-Gaia candidates (w=0.5), pure DR4 physical observables (no DSC).
  - ``M3_spec_only_plus_dsc``: M1 + Gaia DR4 DSC probabilities.
  - ``M4_spec_plus_vetted_plus_dsc``: M2 + Gaia DR4 DSC probabilities.

Also benchmarks directly against Stage 2's hard binary Gaia-only ``Option C`` and ``Option B``,
calibrates flexible multi-tier bands (``Tier_1_HighProb``, ``Tier_2_Possible``, ``Tier_3_LowProb``)
strictly on out-of-fold CV scores, validates on live host positive controls (Cen A, M104, M60)
using Gaia DR4 data alone, and saves the human-auditable JSON scorer artifact and diagnostic figure.

Outputs:
  - ``config/runs/s07_allsky_census/s07c_gaia_scorer_v1.json``
  - ``records/s07_allsky_census/s07c2_scorer_ablation_cv.csv``
  - ``records/s07_allsky_census/s07c2_scorer_mag_stratified.csv``
  - ``records/s07_allsky_census/s07c2_feature_weights.csv``
  - ``records/s07_allsky_census/s07c2_host_controls_gaia_only.csv``
  - ``figures/s07_allsky_census/fig03_s07c_gaia_scorer_calibration.png``
"""

from __future__ import annotations

import logging
import math

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord
from scipy.stats import rankdata

from bubbletea_dr4.config import (
    BENCHMARK_STORAGE_DIR,
    CONFIG_DIR,
    FIGURES_DIR,
    RECORDS_DIR,
    STORAGE_DIR,
)
from bubbletea_dr4.gaia_scorer import (
    MultiTierGaiaScorer,
    compute_gaia_prefilter_mask,
    compute_sql_retrieval_floor_mask,
    fit_multi_tier_scorer,
)
from bubbletea_dr4.plotting import add_panel_label, save_png, use_paper_style
from bubbletea_dr4.provenance import record_outputs
from bubbletea_dr4.selector import evaluate_selector_layers, load_selector_config

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07c2_scorer")

S07_DIR = STORAGE_DIR / "s07_allsky"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
FIG_DIR = FIGURES_DIR / "s07_allsky_census"
CFG_OUT_DIR = CONFIG_DIR / "runs" / "s07_allsky_census"

# 4 Redrock-misclassified M64 halo clusters/UCDs inside the DESI STAR benchmark (Stage 2 finding)
M64_MISLABELED_DESI_STAR_IDS = {
    "3942876120572138368",
    "3942876459873892736",
    "3942879797063434752",
    "3942895224587019520",
}

HOST_CONTROLS = [
    ("Cen_A", "s02_host_cen_a_raw_v1.parquet", 201.365063, -43.019112, 3.80, 15.0, 45.0, 90.0),
    ("M104", "s02_host_m104_raw_v1.parquet", 189.997633, -11.623054, 9.55, 10.0, 45.0, 80.0),
    ("M60", "s02_host_m60_raw_v1.parquet", 190.916700, 11.552611, 16.46, 15.0, 60.0, 110.0),
]


def _roc_auc(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact tie-aware Mann-Whitney ROC-AUC in pure NumPy/SciPy."""
    y = np.asarray(y_true, dtype=int)
    s = np.asarray(scores, dtype=float)
    ok = np.isfinite(s)
    y, s = y[ok], s[ok]
    n_pos = int((y == 1).sum())
    n_neg = int((y == 0).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(s)
    return float((ranks[y == 1].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def _stratified_kfold_indices(labels: np.ndarray, n_splits: int = 5, seed: int = 42) -> np.ndarray:
    """Deterministic stratified fold assignments (0..n_splits-1)."""
    rng = np.random.default_rng(seed)
    folds = np.zeros(len(labels), dtype=int)
    for cls in np.unique(labels):
        idx = np.where(labels == cls)[0].copy()
        rng.shuffle(idx)
        folds[idx] = np.arange(len(idx)) % n_splits
    return folds


def _prepare_training_pool(
    bench: pd.DataFrame,
    vetted: pd.DataFrame | None = None,
    *,
    use_vetted: bool = False,
    vetted_weight: float = 0.5,
) -> tuple[pd.DataFrame, np.ndarray]:
    """Assemble training DataFrame for the 3 pairwise heads.

    For UCD, QSO, and GALAXY: keep pre-filter survivors (14<=G<=21.5, 0.4<=bp_rp<=2.2,
    not NSS, reliable G, zero-motion <= 6 sigma or 2p).
    For STAR: keep ALL clean spectroscopic DESI stars in 14<=G<=21.5 and 0.4<=bp_rp<=2.2
    (excluding the 4 M64 halo clusters and NSS) regardless of proper motion, so S_vs_Star_morph
    learns zero-motion-invariant stellar PSF/flux-excess physics across ~1,000 stars without
    overfitting to the 73 low-PM stars!
    """
    b = bench.copy()
    b["source_id"] = b["source_id"].astype(str)
    b = b[~((b["spectype"] == "STAR") & (b["source_id"].isin(M64_MISLABELED_DESI_STAR_IDS)))].copy()

    pref = compute_gaia_prefilter_mask(b)
    g = pd.to_numeric(b["g_mag_v35"], errors="coerce")
    bprp = pd.to_numeric(b["bp_rp_v35"], errors="coerce")
    nss = b["is_nss_any"].fillna(False).astype(bool)
    ug = b["unreliable_g_photometry"].fillna(False).astype(bool)
    star_morph_ok = (
        (b["spectype"] == "STAR")
        & (~nss)
        & (~ug)
        & (g >= 14.0)
        & (g <= 21.5)
        & (bprp >= 0.40)
        & (bprp <= 2.20)
    )
    keep = ((b["spectype"].isin(["UCD", "QSO", "GALAXY"])) & pref) | star_morph_ok
    tdf = b.loc[keep].copy()
    tdf["train_class"] = tdf["spectype"].astype(str)
    tdf["is_confirmed_spec"] = True
    weights = np.ones(len(tdf), dtype=np.float64)

    if use_vetted and vetted is not None and not vetted.empty:
        v_sub = vetted.loc[
            vetted["is_vetted_non_gaia_cand"].astype(bool)
            & (~vetted["also_in_voggel2020"].astype(bool))
            & compute_gaia_prefilter_mask(vetted)
        ].copy()
        if not v_sub.empty:
            v_sub["train_class"] = "UCD"
            v_sub["is_confirmed_spec"] = False
            common_cols = [c for c in tdf.columns if c in v_sub.columns]
            tdf = pd.concat([tdf[common_cols], v_sub[common_cols]], ignore_index=True)
            weights = np.concatenate(
                [weights, np.full(len(v_sub), vetted_weight, dtype=np.float64)]
            )
    return tdf.reset_index(drop=True), weights


def run_5fold_cv(
    bench: pd.DataFrame,
    vetted: pd.DataFrame,
    *,
    model_id: str,
    use_vetted: bool,
    include_dsc: bool,
    c_reg: float = 0.5,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute strictly out-of-fold CV scores on ``bench`` and held-out ``vetted`` candidates."""
    b = bench.copy()
    b["source_id"] = b["source_id"].astype(str)
    b_clean = b[
        ~((b["spectype"] == "STAR") & (b["source_id"].isin(M64_MISLABELED_DESI_STAR_IDS)))
    ].reset_index(drop=True)

    # Strict 5-fold stratified split on spectroscopic benchmark
    bench_folds = _stratified_kfold_indices(
        b_clean["spectype"].to_numpy(dtype=str), n_splits=5, seed=42
    )
    oof_bench = pd.DataFrame(index=b_clean.index)
    for col in ["s_vs_star", "s_vs_qso", "s_vs_galaxy", "s_ucd", "p_ucd_balanced"]:
        oof_bench[col] = np.nan
    oof_bench["pass_gaia_prefilter"] = compute_gaia_prefilter_mask(b_clean)
    oof_bench["pass_sql_floor"] = compute_sql_retrieval_floor_mask(b_clean)

    # Also 5-fold split on strict zero-Voggel vetted candidates (always scored out-of-fold)
    v_strict = vetted.loc[
        vetted["is_vetted_non_gaia_cand"].astype(bool)
        & (~vetted["also_in_voggel2020"].astype(bool))
    ].reset_index(drop=True)
    v_fold_ids = np.arange(len(v_strict)) % 5
    rng = np.random.default_rng(42)
    rng.shuffle(v_fold_ids)

    oof_vetted = pd.DataFrame(index=v_strict.index)
    for col in ["s_vs_star", "s_vs_qso", "s_vs_galaxy", "s_ucd", "p_ucd_balanced"]:
        oof_vetted[col] = np.nan
    oof_vetted["pass_gaia_prefilter"] = compute_gaia_prefilter_mask(v_strict)
    oof_vetted["pass_sql_floor"] = compute_sql_retrieval_floor_mask(v_strict)

    for fold_idx in range(5):
        tr_idx = np.where(bench_folds != fold_idx)[0]
        va_idx = np.where(bench_folds == fold_idx)[0]
        tr_bench = b_clean.iloc[tr_idx]
        va_bench = b_clean.iloc[va_idx]
        tr_vet = v_strict.iloc[v_fold_ids != fold_idx] if use_vetted else None
        va_vet = v_strict.iloc[v_fold_ids == fold_idx]

        train_df, w = _prepare_training_pool(tr_bench, tr_vet, use_vetted=use_vetted)
        scorer = fit_multi_tier_scorer(
            train_df,
            model_id=f"{model_id}_f{fold_idx}",
            include_dsc=include_dsc,
            c_reg=c_reg,
            sample_weight=w,
        )
        sc_va = scorer.score_dataframe(va_bench)
        for col in ["s_vs_star", "s_vs_qso", "s_vs_galaxy", "s_ucd", "p_ucd_balanced"]:
            oof_bench.loc[va_idx, col] = sc_va[col].to_numpy()

        if not va_vet.empty:
            sc_vv = scorer.score_dataframe(va_vet)
            for col in ["s_vs_star", "s_vs_qso", "s_vs_galaxy", "s_ucd", "p_ucd_balanced"]:
                oof_vetted.loc[v_fold_ids == fold_idx, col] = sc_vv[col].to_numpy()

    oof_bench = pd.concat(
        [
            b_clean[["source_id", "spectype", "g_mag_v35", "bp_rp_v35", "flux_excess_delta"]],
            oof_bench,
        ],
        axis=1,
    )
    oof_vetted = pd.concat(
        [
            v_strict[
                [
                    "source_id",
                    "primary_bibcode",
                    "vet_tier",
                    "g_mag_v35",
                    "bp_rp_v35",
                    "flux_excess_delta",
                ]
            ],
            oof_vetted,
        ],
        axis=1,
    )
    return oof_bench, oof_vetted


def calibrate_tier_thresholds(oof_bench: pd.DataFrame) -> tuple[float, float]:
    """Calibrate (tau_tier1, tau_tier2) strictly on out-of-fold confirmed UCDs.

    - ``tau_tier1``: targets ~70% recall among pre-filter-passing confirmed UCDs (high-purity core).
    - ``tau_tier2``: targets ~90% cumulative recall among pre-filter-passing confirmed UCDs
      (marginal/faint/compact buffer).
    """
    ucd_ok = oof_bench.loc[
        (oof_bench["spectype"] == "UCD") & oof_bench["pass_gaia_prefilter"], "s_ucd"
    ].to_numpy(dtype=float)
    tau_tier1 = float(np.nanquantile(ucd_ok, 0.30))  # 70% recall among pre-filter UCDs
    tau_tier2 = float(np.nanquantile(ucd_ok, 0.10))  # 90% recall among pre-filter UCDs
    return round(tau_tier1, 3), round(tau_tier2, 3)


def summarize_oof_model(
    model_id: str,
    oof_bench: pd.DataFrame,
    oof_vetted: pd.DataFrame,
    tau1: float,
    tau2: float,
) -> dict[str, float | str]:
    """Compute exact out-of-fold recall, leakage, and ROC-AUC metrics."""
    pref = oof_bench["pass_gaia_prefilter"].to_numpy(dtype=bool)
    s = oof_bench["s_ucd"].to_numpy(dtype=float)
    sp = oof_bench["spectype"].to_numpy(dtype=str)

    t1 = pref & (s >= tau1)
    t12 = pref & (s >= tau2)

    def _rate(cls: str, mask: np.ndarray) -> float:
        m = sp == cls
        return 100.0 * float((m & mask).sum()) / max(int(m.sum()), 1)

    # ROC-AUC among pre-filter survivors: UCD vs all contaminants combined & vs GALAXY alone
    sub_all = oof_bench.loc[pref & (oof_bench["spectype"].isin(["UCD", "STAR", "QSO", "GALAXY"]))]
    auc_all = _roc_auc(
        (sub_all["spectype"] == "UCD").to_numpy(dtype=int), sub_all["s_ucd"].to_numpy(dtype=float)
    )
    sub_gal = oof_bench.loc[pref & (oof_bench["spectype"].isin(["UCD", "GALAXY"]))]
    auc_gal = _roc_auc(
        (sub_gal["spectype"] == "UCD").to_numpy(dtype=int), sub_gal["s_ucd"].to_numpy(dtype=float)
    )

    # Vetted faint non-Gaia UCD recall (strict zero-Voggel out-of-fold!)
    v_pref = oof_vetted["pass_gaia_prefilter"].to_numpy(dtype=bool)
    v_s = oof_vetted["s_ucd"].to_numpy(dtype=float)
    v_g = oof_vetted["g_mag_v35"].to_numpy(dtype=float)
    v_faint = v_g > 20.5

    return {
        "model_id": model_id,
        "tau_tier1": tau1,
        "tau_tier2": tau2,
        "auc_ucd_vs_all_pref": round(auc_all, 4),
        "auc_ucd_vs_gal_pref": round(auc_gal, 4),
        "t1_ucd_recall_all_pct": round(_rate("UCD", t1), 2),
        "t12_ucd_recall_all_pct": round(_rate("UCD", t12), 2),
        "t1_gal_leak_all_pct": round(_rate("GALAXY", t1), 2),
        "t12_gal_leak_all_pct": round(_rate("GALAXY", t12), 2),
        "t1_qso_leak_all_pct": round(_rate("QSO", t1), 2),
        "t12_qso_leak_all_pct": round(_rate("QSO", t12), 2),
        "t1_star_leak_all_pct": round(_rate("STAR", t1), 2),
        "t12_star_leak_all_pct": round(_rate("STAR", t12), 2),
        "t1_nss_leak_all_pct": round(_rate("NSS", t1), 2),
        "t1_vetted_recall_pct": round(100.0 * float((v_pref & (v_s >= tau1)).mean()), 2),
        "t12_vetted_recall_pct": round(100.0 * float((v_pref & (v_s >= tau2)).mean()), 2),
        "t12_vetted_faint_g20p5_pct": round(
            100.0 * float(((v_pref & (v_s >= tau2))[v_faint]).mean()), 2
        )
        if np.any(v_faint)
        else np.nan,
    }


def evaluate_host_positive_controls(scorer: MultiTierGaiaScorer) -> pd.DataFrame:
    """Validate Gaia-only multi-tier scorer on live Cen A, M104, and M60 radial overdensities."""
    rows = []
    for name, fname, ra0, dec0, d_mpc, r_in_kpc, r_mid_kpc, r_out_kpc in HOST_CONTROLS:
        fpath = STORAGE_DIR / "controls" / fname
        if not fpath.exists():
            continue
        df = pd.read_parquet(fpath)
        sc = scorer.score_dataframe(df)
        c0 = SkyCoord(ra=ra0 * u.deg, dec=dec0 * u.deg)
        c_src = SkyCoord(
            ra=pd.to_numeric(df["ra"], errors="coerce").to_numpy(dtype=float) * u.deg,
            dec=pd.to_numeric(df["dec"], errors="coerce").to_numpy(dtype=float) * u.deg,
        )
        sep_deg = c0.separation(c_src).deg
        sep_kpc = np.deg2rad(sep_deg) * d_mpc * 1000.0

        inner = (sep_kpc >= r_in_kpc) & (sep_kpc < r_mid_kpc)
        outer = (sep_kpc >= r_mid_kpc) & (sep_kpc <= r_out_kpc)
        area_in = math.pi * (r_mid_kpc**2 - r_in_kpc**2) / ((d_mpc * 1000.0 * math.pi / 180.0) ** 2)
        area_out = (
            math.pi * (r_out_kpc**2 - r_mid_kpc**2) / ((d_mpc * 1000.0 * math.pi / 180.0) ** 2)
        )

        for label, mask in [
            ("Tier_1_HighProb", sc["gaia_ucd_tier"] == "Tier_1_HighProb"),
            ("Tier_1_plus_2", sc["gaia_ucd_tier"].isin(["Tier_1_HighProb", "Tier_2_Possible"])),
        ]:
            m_arr = mask.to_numpy(dtype=bool)
            n_in = int((m_arr & inner).sum())
            n_out = int((m_arr & outer).sum())
            dens_in = n_in / area_in
            dens_out = n_out / area_out
            exp_in = dens_out * area_in
            # Poisson significance of inner excess over outer annulus
            sigma_exc = (n_in - exp_in) / math.sqrt(
                max(exp_in + (area_in / area_out) ** 2 * n_out, 1.0)
            )
            rows.append(
                {
                    "host": name,
                    "d_mpc": d_mpc,
                    "tier_set": label,
                    "r_inner_kpc": f"{r_in_kpc:.0f}-{r_mid_kpc:.0f}",
                    "r_outer_kpc": f"{r_mid_kpc:.0f}-{r_out_kpc:.0f}",
                    "n_inner": n_in,
                    "n_outer": n_out,
                    "dens_inner_deg2": round(dens_in, 2),
                    "dens_outer_deg2": round(dens_out, 2),
                    "ratio_in_over_out": round(dens_in / max(dens_out, 0.01), 2),
                    "excess_sigma": round(sigma_exc, 2),
                }
            )
    return pd.DataFrame(rows)


def main() -> None:
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    CFG_OUT_DIR.mkdir(parents=True, exist_ok=True)

    bench = pd.read_parquet(BENCHMARK_STORAGE_DIR / "s01_dr4_benchmark_unique_v1.parquet")
    vetted = pd.read_parquet(S07_DIR / "s07c1_non_gaia_candidates_dr4_v1.parquet")

    # Stage 2 hard-cut Gaia-only baseline (Option B & Option C)
    sel_cfg = load_selector_config(CONFIG_DIR / "runs" / "s02_selector" / "selector_v1.yaml")
    b_clean = bench[
        ~(
            (bench["spectype"] == "STAR")
            & (bench["source_id"].astype(str).isin(M64_MISLABELED_DESI_STAR_IDS))
        )
    ].reset_index(drop=True)
    layers_b = evaluate_selector_layers(b_clean, sel_cfg)
    v_strict = vetted.loc[
        vetted["is_vetted_non_gaia_cand"].astype(bool)
        & (~vetted["also_in_voggel2020"].astype(bool))
    ].reset_index(drop=True)
    layers_v = evaluate_selector_layers(v_strict, sel_cfg)

    # Check SQL retrieval floor recall on confirmed UCDs & vetted faint UCDs
    sql_b = compute_sql_retrieval_floor_mask(b_clean) & compute_gaia_prefilter_mask(b_clean)
    sql_v = compute_sql_retrieval_floor_mask(v_strict) & compute_gaia_prefilter_mask(v_strict)
    ucd_pref = (b_clean["spectype"] == "UCD") & compute_gaia_prefilter_mask(b_clean)
    v_pref = compute_gaia_prefilter_mask(v_strict)
    logger.info(
        "SQL retrieval floor recall (pre-filter survivors): Confirmed UCD=%.2f%% (%d/%d), "
        "Vetted non-Gaia=%.2f%% (%d/%d)",
        100.0 * (sql_b & (b_clean["spectype"] == "UCD")).sum() / max(int(ucd_pref.sum()), 1),
        int((sql_b & (b_clean["spectype"] == "UCD")).sum()),
        int(ucd_pref.sum()),
        100.0 * sql_v.sum() / max(int(v_pref.sum()), 1),
        int(sql_v.sum()),
        int(v_pref.sum()),
    )

    # Run 4-way 5-fold CV ablation
    variants = [
        ("M1_spec_only_physics", False, False),
        ("M2_spec_plus_vetted_physics", True, False),
        ("M3_spec_only_plus_dsc", False, True),
        ("M4_spec_plus_vetted_plus_dsc", True, True),
    ]
    ablation_rows = []
    oof_store: dict[str, tuple[pd.DataFrame, pd.DataFrame, float, float]] = {}

    for mid, use_v, inc_d in variants:
        oof_b, oof_v = run_5fold_cv(
            bench, vetted, model_id=mid, use_vetted=use_v, include_dsc=inc_d
        )
        tau1, tau2 = calibrate_tier_thresholds(oof_b)
        row = summarize_oof_model(mid, oof_b, oof_v, tau1, tau2)
        ablation_rows.append(row)
        oof_store[mid] = (oof_b, oof_v, tau1, tau2)

    # Append Stage 2 hard binary Gaia-only baselines (Option B & Option C) for direct comparison
    for opt_name, col in [
        ("Baseline_Stage2_OptionB_GaiaOnly", "pass_option_b"),
        ("Baseline_Stage2_OptionC_GaiaOnly", "pass_option_c"),
    ]:
        m_b = layers_b[col].to_numpy(dtype=bool)
        m_v = layers_v[col].to_numpy(dtype=bool)
        sp = b_clean["spectype"].to_numpy(dtype=str)
        vf = v_strict["g_mag_v35"].to_numpy(dtype=float) > 20.5
        ablation_rows.append(
            {
                "model_id": opt_name,
                "tau_tier1": np.nan,
                "tau_tier2": np.nan,
                "auc_ucd_vs_all_pref": np.nan,
                "auc_ucd_vs_gal_pref": np.nan,
                "t1_ucd_recall_all_pct": round(
                    100.0 * float((m_b & (sp == "UCD")).sum()) / max(int((sp == "UCD").sum()), 1), 2
                ),
                "t12_ucd_recall_all_pct": np.nan,
                "t1_gal_leak_all_pct": round(
                    100.0
                    * float((m_b & (sp == "GALAXY")).sum())
                    / max(int((sp == "GALAXY").sum()), 1),
                    2,
                ),
                "t12_gal_leak_all_pct": np.nan,
                "t1_qso_leak_all_pct": round(
                    100.0 * float((m_b & (sp == "QSO")).sum()) / max(int((sp == "QSO").sum()), 1), 2
                ),
                "t12_qso_leak_all_pct": np.nan,
                "t1_star_leak_all_pct": round(
                    100.0 * float((m_b & (sp == "STAR")).sum()) / max(int((sp == "STAR").sum()), 1),
                    2,
                ),
                "t12_star_leak_all_pct": np.nan,
                "t1_nss_leak_all_pct": round(
                    100.0 * float((m_b & (sp == "NSS")).sum()) / max(int((sp == "NSS").sum()), 1), 2
                ),
                "t1_vetted_recall_pct": round(100.0 * float(m_v.mean()), 2),
                "t12_vetted_recall_pct": np.nan,
                "t12_vetted_faint_g20p5_pct": round(100.0 * float(m_v[vf].mean()), 2)
                if np.any(vf)
                else np.nan,
            }
        )

    ab_df = pd.DataFrame(ablation_rows)
    ab_csv = REC_DIR / "s07c2_scorer_ablation_cv.csv"
    ab_df.to_csv(ab_csv, index=False)
    logger.info("Phase 7C.2 5-Fold CV Ablation:\n%s", ab_df.to_string(index=False))

    # Select our primary transparent physics-only model: M2_spec_plus_vetted_physics
    # (pure DR4 physics, zero DSC hidden priors, anchored to both confirmed + non-Gaia faint UCDs)
    chosen_id = "M2_spec_plus_vetted_physics"
    oof_b_best, oof_v_best, tau1_best, tau2_best = oof_store[chosen_id]

    # Fit final production scorer on full training pool with CV-calibrated thresholds
    train_full, w_full = _prepare_training_pool(bench, vetted, use_vetted=True, vetted_weight=0.5)
    final_scorer = fit_multi_tier_scorer(
        train_full,
        model_id="s07c_gaia_scorer_v1_1",
        include_dsc=False,
        c_reg=0.5,
        tau_tier1=tau1_best,
        tau_tier2=tau2_best,
        sample_weight=w_full,
        metadata={
            "source_variant": chosen_id,
            "version": "v1.1_no_missingness_bonus",
            "n_confirmed_ucd_train": int(
                (train_full["train_class"].eq("UCD") & train_full["is_confirmed_spec"]).sum()
            ),
            "n_vetted_non_gaia_ucd_train": int(
                (train_full["train_class"].eq("UCD") & (~train_full["is_confirmed_spec"])).sum()
            ),
            "n_star_train": int(train_full["train_class"].eq("STAR").sum()),
            "n_qso_train": int(train_full["train_class"].eq("QSO").sum()),
            "n_galaxy_train": int(train_full["train_class"].eq("GALAXY").sum()),
            "vetted_sample_weight": 0.5,
            "note": (
                "Thresholds calibrated strictly on 5-fold out-of-fold confirmed UCDs. "
                "v1.1 removes sea_missing/aen_missing/spur_missing bonus flags."
            ),
        },
    )
    scorer_json = CFG_OUT_DIR / "s07c_gaia_scorer_v1_1.json"
    final_scorer.save_json(scorer_json)

    # Export transparent standardized weights table
    w_rows = []
    for hname, head in final_scorer.heads.items():
        for fname, coef, mu, sd in zip(
            head.features, head.coef, head.mean, head.scale, strict=True
        ):
            w_rows.append(
                {
                    "head": hname,
                    "feature": fname,
                    "std_coef": round(float(coef), 4),
                    "mean": round(float(mu), 4),
                    "scale": round(float(sd), 4),
                }
            )
    w_df = pd.DataFrame(w_rows)
    w_csv = REC_DIR / "s07c2_feature_weights.csv"
    w_df.to_csv(w_csv, index=False)

    # Magnitude-stratified out-of-fold recall & leakage table
    mag_bins = [
        (14.0, 20.0, "14.0-20.0"),
        (20.0, 20.5, "20.0-20.5"),
        (20.5, 21.0, "20.5-21.0"),
        (21.0, 21.5, "21.0-21.5"),
    ]
    mag_rows = []
    for lo, hi, lbl in mag_bins:
        mb = (oof_b_best["g_mag_v35"] >= lo) & (oof_b_best["g_mag_v35"] < hi)
        mv = (oof_v_best["g_mag_v35"] >= lo) & (oof_v_best["g_mag_v35"] < hi)
        opt_c_b = layers_b["pass_option_c"].to_numpy(dtype=bool)
        opt_c_v = layers_v["pass_option_c"].to_numpy(dtype=bool)
        row_m: dict[str, object] = {"g_bin": lbl}
        for cls in ["UCD", "GALAXY", "QSO", "STAR"]:
            sub_m = mb & (oof_b_best["spectype"] == cls)
            n_c = int(sub_m.sum())
            p_m = oof_b_best["pass_gaia_prefilter"].to_numpy(dtype=bool)
            s_m = oof_b_best["s_ucd"].to_numpy(dtype=float)
            row_m[f"n_{cls.lower()}"] = n_c
            row_m[f"t1_{cls.lower()}_pct"] = round(
                100.0 * float((sub_m & p_m & (s_m >= tau1_best)).sum()) / max(n_c, 1), 1
            )
            row_m[f"t12_{cls.lower()}_pct"] = round(
                100.0 * float((sub_m & p_m & (s_m >= tau2_best)).sum()) / max(n_c, 1), 1
            )
            if cls == "UCD":
                row_m["optc_ucd_pct"] = round(
                    100.0 * float((sub_m & opt_c_b).sum()) / max(n_c, 1), 1
                )
        nv = int(mv.sum())
        vp = oof_v_best["pass_gaia_prefilter"].to_numpy(dtype=bool)
        vs = oof_v_best["s_ucd"].to_numpy(dtype=float)
        row_m["n_vetted"] = nv
        row_m["t1_vetted_pct"] = (
            round(100.0 * float((mv & vp & (vs >= tau1_best)).sum()) / max(nv, 1), 1)
            if nv
            else np.nan
        )
        row_m["t12_vetted_pct"] = (
            round(100.0 * float((mv & vp & (vs >= tau2_best)).sum()) / max(nv, 1), 1)
            if nv
            else np.nan
        )
        row_m["optc_vetted_pct"] = (
            round(100.0 * float((mv & opt_c_v).sum()) / max(nv, 1), 1) if nv else np.nan
        )
        mag_rows.append(row_m)
    mag_df = pd.DataFrame(mag_rows)
    mag_csv = REC_DIR / "s07c2_scorer_mag_stratified.csv"
    mag_df.to_csv(mag_csv, index=False)
    logger.info(
        "Magnitude-Stratified Out-of-Fold Recall & Leakage:\n%s", mag_df.to_string(index=False)
    )

    # Validate Gaia-only scorer on live Cen A, M104, and M60 host positive controls
    hc_df = evaluate_host_positive_controls(final_scorer)
    hc_csv = REC_DIR / "s07c2_host_controls_gaia_only.csv"
    hc_df.to_csv(hc_csv, index=False)
    logger.info(
        "Live Host Positive Controls (Gaia-Only Multi-Tier):\n%s", hc_df.to_string(index=False)
    )

    # Plot 2x2 publication-grade calibration & transparency figure
    use_paper_style()
    fig = plt.figure(figsize=(14.2, 10.4))
    gs = gridspec.GridSpec(2, 2, wspace=0.28, hspace=0.34)

    # (a) Out-of-fold S_UCD distributions & Tier 1 / Tier 2 / Tier 3 bands
    ax1 = fig.add_subplot(gs[0, 0])
    bins = np.linspace(-8.0, 7.0, 42)
    pref_b = oof_b_best["pass_gaia_prefilter"].to_numpy(dtype=bool)
    for cls, color, lbl in [
        ("UCD", "#0072B2", "Confirmed UCD"),
        ("GALAXY", "#D55E00", "DESI Galaxy ($z>0.01$)"),
        ("QSO", "#CC79A7", "DESI QSO"),
        ("STAR", "#009E73", "DESI Star (low-PM)"),
    ]:
        vals = oof_b_best.loc[pref_b & (oof_b_best["spectype"] == cls), "s_ucd"].to_numpy(
            dtype=float
        )
        vals = np.clip(vals[np.isfinite(vals)], -7.9, 6.9)
        ax1.hist(
            vals,
            bins=bins,
            density=True,
            histtype="step",
            lw=2.0,
            color=color,
            label=f"{lbl} ($N={len(vals)}$)",
        )
    v_vals = oof_v_best.loc[oof_v_best["pass_gaia_prefilter"], "s_ucd"].to_numpy(dtype=float)
    v_vals = np.clip(v_vals[np.isfinite(v_vals)], -7.9, 6.9)
    ax1.hist(
        v_vals,
        bins=bins,
        density=True,
        histtype="step",
        lw=1.7,
        ls="--",
        color="#56B4E9",
        label=f"Vetted non-Gaia ($N={len(v_vals)}$)",
    )

    ax1.axvspan(tau1_best, 7.0, color="#0072B2", alpha=0.08)
    ax1.axvspan(tau2_best, tau1_best, color="#E69F00", alpha=0.10)
    ax1.axvline(tau1_best, color="#0072B2", ls="-", lw=1.5)
    ax1.axvline(tau2_best, color="#E69F00", ls="--", lw=1.5)
    ax1.text(
        tau1_best + 0.15,
        ax1.get_ylim()[1] * 0.90,
        "Tier 1",
        color="#0072B2",
        fontsize=9.5,
        fontweight="bold",
    )
    ax1.text(
        (tau1_best + tau2_best) / 2.0,
        ax1.get_ylim()[1] * 0.80,
        "Tier 2",
        color="#B87600",
        fontsize=9.5,
        fontweight="bold",
        ha="center",
    )
    ax1.set_xlabel(r"Combined Gaia-only balanced log-odds $S_{\mathrm{UCD}}$")
    ax1.set_ylabel("Normalized density")
    ax1.set_title("Out-of-fold score separation and flexible tiers")
    ax1.set_ylim(0, ax1.get_ylim()[1] * 1.18)
    ax1.legend(fontsize=9.0, loc="upper left", bbox_to_anchor=(0.0, 0.90), frameon=True)
    add_panel_label(ax1, "(a)")

    # (b) Magnitude-stratified recall comparison: Option C hard cut vs Tier 1 vs Tier 1+2
    ax2 = fig.add_subplot(gs[0, 1])
    x = np.arange(len(mag_df))
    w = 0.18
    ax2.bar(
        x - 1.5 * w,
        mag_df["optc_ucd_pct"],
        width=w,
        color="#999999",
        label="Option C hard cut (Spec)",
    )
    ax2.bar(
        x - 0.5 * w, mag_df["t1_ucd_pct"], width=w, color="#0072B2", label="Tier 1 HighProb (Spec)"
    )
    ax2.bar(x + 0.5 * w, mag_df["t12_ucd_pct"], width=w, color="#56B4E9", label="Tier 1+2 (Spec)")
    ax2.bar(
        x + 1.5 * w,
        mag_df["t12_vetted_pct"],
        width=w,
        color="#E69F00",
        label="Tier 1+2 (Vetted non-Gaia)",
    )
    ax2.plot(
        x, mag_df["t1_galaxy_pct"], "o-", color="#D55E00", lw=1.6, ms=5, label="Tier 1 Galaxy leak"
    )
    ax2.plot(
        x,
        mag_df["t12_galaxy_pct"],
        "s--",
        color="#D55E00",
        lw=1.3,
        ms=4.5,
        alpha=0.75,
        label="Tier 1+2 Galaxy leak",
    )
    ax2.set_xticks(x)
    ax2.set_xticklabels(mag_df["g_bin"])
    ax2.set_ylim(0, 122)
    ax2.set_xlabel(r"Gaia $G_{\mathrm{v3.5}}$ magnitude bin")
    ax2.set_ylabel("Out-of-fold rate (\\%)")
    ax2.set_title("Faint-end recovery vs. galaxy leakage")
    ax2.legend(fontsize=9.0, loc="upper center", ncol=2, frameon=True)
    add_panel_label(ax2, "(b)")

    # (c) 2-D physical sub-score plane: S_vs_Galaxy vs min(S_vs_Star, S_vs_QSO)
    ax3 = fig.add_subplot(gs[1, 0])
    for cls, color, ms, alpha in [
        ("GALAXY", "#D55E00", 8, 0.25),
        ("QSO", "#CC79A7", 8, 0.25),
        ("STAR", "#009E73", 14, 0.55),
        ("UCD", "#0072B2", 18, 0.80),
    ]:
        sub = oof_b_best.loc[pref_b & (oof_b_best["spectype"] == cls)]
        sx = np.clip(np.minimum(sub["s_vs_star"], sub["s_vs_qso"]), -10, 12)
        sy = np.clip(sub["s_vs_galaxy"], -10, 10)
        ax3.scatter(sx, sy, s=ms, alpha=alpha, color=color, label=cls, rasterized=True)
    # Contours of constant S_UCD = tau1 and tau2 (approximate 2-D locus with S_star=S_qso)
    xg = np.linspace(-8, 12, 200)
    yg = np.linspace(-8, 10, 200)
    XX, YY = np.meshgrid(xg, yg)
    ZZ = -np.log((2.0 * np.exp(-XX) + np.exp(-YY)) / 3.0)
    ax3.contour(
        XX,
        YY,
        ZZ,
        levels=[tau2_best, tau1_best],
        colors=["#E69F00", "#0072B2"],
        linestyles=["--", "-"],
        linewidths=1.6,
    )
    ax3.axhline(0, color="0.5", ls=":", lw=0.8)
    ax3.axvline(0, color="0.5", ls=":", lw=0.8)
    ax3.set_xlim(-8, 12)
    ax3.set_ylim(-8, 8)
    ax3.set_xlabel(r"Point-source rejection: $\min(S_{\mathrm{vs\,Star}}, S_{\mathrm{vs\,QSO}})$")
    ax3.set_ylabel(r"Extended-galaxy rejection: $S_{\mathrm{vs\,Galaxy}}$")
    ax3.set_title("Interpretable 2-D physical bottleneck plane")
    ax3.legend(fontsize=9.2, loc="lower right", frameon=True)
    add_panel_label(ax3, "(c)")

    # (d) Top standardized feature weights across the 3 physics heads
    ax4 = fig.add_subplot(gs[1, 1])
    top_feats = [
        "log_exf",
        "log_gof",
        "log_aen",
        "abs_corr_ipd",
        "abs_corr_exf",
        "vari_score",
        "bp_rp",
        "ssp_color_dev",
        "sea_pr",
        "sea_pf",
        "log_scan_ampl2",
    ]
    pivot = (
        w_df.pivot(index="feature", columns="head", values="std_coef")
        .reindex(top_feats)
        .fillna(0.0)
    )
    y_pos = np.arange(len(top_feats))
    h = 0.25
    ax4.barh(y_pos + h, pivot["vs_star"], height=h, color="#009E73", label="vs. Star")
    ax4.barh(y_pos, pivot["vs_qso"], height=h, color="#CC79A7", label="vs. QSO")
    ax4.barh(y_pos - h, pivot["vs_galaxy"], height=h, color="#D55E00", label="vs. Galaxy")
    ax4.axvline(0.0, color="k", lw=0.8)
    ax4.set_xlim(-3.5, 2.8)
    ax4.set_yticks(y_pos)
    ax4.set_yticklabels([f.replace("_", r"\_") for f in top_feats], fontsize=9.2)
    ax4.invert_yaxis()
    ax4.set_xlabel("Standardized L2 logistic weight (positive = favors UCD)")
    ax4.set_title("Auditable physical feature weights per head")
    ax4.legend(fontsize=9.2, loc="lower right", frameon=True)
    add_panel_label(ax4, "(d)", loc="upper right")

    fig_path = FIG_DIR / "fig03_s07c_gaia_scorer_calibration.png"
    save_png(fig, fig_path)

    record_outputs(
        outputs=[scorer_json, ab_csv, mag_csv, w_csv, hc_csv, fig_path],
        inputs=[
            BENCHMARK_STORAGE_DIR / "s01_dr4_benchmark_unique_v1.parquet",
            S07_DIR / "s07c1_non_gaia_candidates_dr4_v1.parquet",
        ],
    )
    logger.info("Saved frozen scorer artifact to %s and figure to %s", scorer_json, fig_path)


if __name__ == "__main__":
    main()
