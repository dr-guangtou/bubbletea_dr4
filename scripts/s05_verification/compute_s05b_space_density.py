"""Stage 5B: Bright (G <= 20.0) Lonely-UCD Space-Density Constraint (D < 18 Mpc).

Combines:
- Exact Stage 3 primary & strict lonely-sky solid angles (14,850.2 deg^2 and 13,503.7 deg^2)
  plus exact Euclid DR1 MER MOC overlap (primary & strict),
- Empirical Stage 2 Option D detection efficiency P_det(G) measured strictly on confirmed DR4
  UCDs within Legacy DR10.1 coverage, combined with measured Stage 4A Fornax Option E_core
  recall (40/43 = 93.0%) and Stage 5A EPOCH_ASTROMETRY static recall (11/12 = 91.7%),
- Exhaustive Stage 5A verified yields inside the Euclid DR1 overlap (10 Gold strict,
  11 Gold+Silver primary) and full-footprint sensitivity floor (N=0 across 14,850.2 deg^2),
to compute exact Garwood Poisson 95% upper limits on the local (D < 18 Mpc) comoving number
density of isolated "lonely" UCDs as a function of M_G, and generates a 2-panel figure.
"""

from __future__ import annotations

import json
import logging
import math
from pathlib import Path

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from mocpy import MOC
from scipy.stats import chi2

from bubbletea_dr4.config import CONFIG_DIR, FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.features import (
    apply_stellar_flux_excess_locus,
    compute_dr4_derived_features,
    compute_legacy_wise_features,
)
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    add_panel_label,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs
from bubbletea_dr4.selector import evaluate_selector_layers, load_selector_config

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

DEG2_PER_SR = (180.0 / math.pi) ** 2
SKY_DEG2 = 4.0 * math.pi * DEG2_PER_SR


def garwood_poisson_ci(n_obs: int, cl: float = 0.95) -> tuple[float, float, float]:
    """Exact Garwood Poisson lower, upper (two-sided), and one-sided upper limit."""
    alpha_2 = 1.0 - cl
    lo = 0.0 if n_obs == 0 else 0.5 * float(chi2.ppf(alpha_2 / 2.0, 2 * n_obs))
    hi_2 = 0.5 * float(chi2.ppf(1.0 - alpha_2 / 2.0, 2 * (n_obs + 1)))
    hi_1 = 0.5 * float(chi2.ppf(cl, 2 * (n_obs + 1)))
    return lo, hi_2, hi_1


def measure_stage2_recall_curve() -> tuple[np.ndarray, np.ndarray, float]:
    """Compute empirical Stage 2 Option D recall vs G on Legacy-covered confirmed UCDs."""
    bench = pd.read_parquet(STORAGE_DIR / "benchmarks" / "s01_confirmed_ucds_dr4_v1.parquet")
    bench = bench[bench["source_id"].notna()].copy()
    locus = json.loads(
        (RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json").read_text(
            encoding="utf-8"
        )
    )
    sel_cfg = load_selector_config(CONFIG_DIR / "runs" / "s02_selector" / "selector_v1.yaml")
    feat = compute_legacy_wise_features(
        apply_stellar_flux_excess_locus(compute_dr4_derived_features(bench), locus)
    )
    flags = evaluate_selector_layers(feat, sel_cfg)
    ev = pd.concat([feat, flags], axis=1)
    has_ls = ev["ls_type"].notna() & (ev["ls_type"].astype(str) != "")
    cov = ev[has_ls].copy()
    bright = cov[cov["g_mag_v35"] <= 20.0]
    p_bright = float(bright["pass_option_d"].mean()) if not bright.empty else 0.78

    edges = np.array([15.0, 17.5, 18.5, 19.2, 20.0, 20.8, 21.6])
    g_mid, rec = [], []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        sub = cov[(cov["g_mag_v35"] >= lo) & (cov["g_mag_v35"] < hi)]
        if len(sub) >= 5:
            g_mid.append(float(sub["g_mag_v35"].median()))
            rec.append(float(sub["pass_option_d"].mean()))
    return np.asarray(g_mid, dtype=np.float64), np.asarray(rec, dtype=np.float64), p_bright


def measure_euclid_overlap_areas() -> tuple[float, float, float, float]:
    """Compute exact Euclid DR1 MER MOC overlap with Stage 3 South (DR10.1) & North lonely sky."""
    cfg_path = CONFIG_DIR / "runs" / "s04_lonely_search" / "s04b_full_bright_v1.yaml"
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    moc_mer = MOC.from_fits(Path(cfg["footprint"]["euclid_moc_fits"]).expanduser())
    mask = pd.read_parquet(STORAGE_DIR / "isolation" / "s03_lonely_sky_mask_order8_v1.parquet")
    in_euc = np.asarray(
        moc_mer.contains_lonlat(
            mask["ra_deg"].to_numpy(dtype=np.float64) * u.deg,
            mask["dec_deg"].to_numpy(dtype=np.float64) * u.deg,
        ),
        dtype=bool,
    )
    pix_deg2 = SKY_DEG2 / float(12 * (4**8))
    em = mask[in_euc]
    south_p = em[em["is_lonely_primary"]]
    north_p = em[(em["dec_deg"] >= 30.0) & (em["mask_bits_d30_1rvir"] == 0)]
    area_south_prim = float(len(south_p)) * pix_deg2
    area_south_strict = float(south_p["is_lonely_strict"].sum()) * pix_deg2
    area_north_prim = float(len(north_p)) * pix_deg2
    area_north_strict = float((north_p["mask_bits_d30_1p5rvir"] == 0).sum()) * pix_deg2
    return area_south_prim, area_south_strict, area_north_prim, area_north_strict


def effective_volume_mpc3(
    m_g_abs: float,
    area_deg2: float,
    g_mid: np.ndarray,
    rec_g: np.ndarray,
    *,
    extra_eff: float = 1.0,
    d_min_mpc: float = 0.5,
    d_max_mpc: float = 18.0,
    g_lim: float = 20.0,
    n_grid: int = 400,
) -> tuple[float, float]:
    """Integrate V_eff = Omega * int (extra_eff * P_det(G(D))) * D^2 dD over [d_min, d_hi]."""
    omega_sr = area_deg2 / DEG2_PER_SR
    d_lim = 10.0 ** ((g_lim - m_g_abs - 25.0) / 5.0)
    d_hi = min(d_max_mpc, d_lim)
    if d_hi <= d_min_mpc:
        return 0.0, 0.0
    d_grid = np.linspace(d_min_mpc, d_hi, n_grid)
    g_app = m_g_abs + 5.0 * np.log10(d_grid) + 25.0
    p_det = extra_eff * np.interp(np.clip(g_app, g_mid[0], g_mid[-1]), g_mid, rec_g)
    v_eff = float(omega_sr * np.trapezoid(p_det * (d_grid**2), d_grid))
    v_geom = float(omega_sr * (d_hi**3 - d_min_mpc**3) / 3.0)
    return v_eff, v_geom


def main() -> None:
    rec_dir = RECORDS_DIR / "s05_verification"
    rec_dir.mkdir(parents=True, exist_ok=True)

    # 1. Exact Stage 3 & Euclid DR1 overlap sky areas
    s3_csv = RECORDS_DIR / "s03_isolation" / "s03_sky_mask_budget.csv"
    s3_cov = pd.read_csv(s3_csv)
    area_primary = float(
        s3_cov.loc[s3_cov["variant_id"] == "primary_d30_1rvir", "legacy_area_deg2"].iloc[0]
    )
    area_strict = float(
        s3_cov.loc[s3_cov["variant_id"] == "sens_d30_1p5rvir", "legacy_area_deg2"].iloc[0]
    )
    area_s_prim, area_s_strict, area_n_prim, area_n_strict = measure_euclid_overlap_areas()
    area_euc_prim = area_s_prim + area_n_prim
    area_euc_strict = area_s_strict + area_n_strict

    # 2. Empirical end-to-end recall factors from Stage 2, Stage 4A Fornax, Stage 5A calibration
    g_mid, rec_g, p_bright = measure_stage2_recall_curve()
    fornax_df = pd.read_csv(
        RECORDS_DIR / "s04_lonely_search" / "s04a_fornax_ucd_euclid_benchmark.csv"
    )
    euc_opt_e = fornax_df[fornax_df["pass_option_e"].fillna(False)]
    eff_e_core = (
        float(euc_opt_e["pass_option_e_core"].mean()) if not euc_opt_e.empty else 40.0 / 43.0
    )
    cal_df = pd.read_csv(rec_dir / "s05a_epoch_astrometry_calibration.csv")
    cal_ucd = cal_df[(cal_df["cal_group"] == "confirmed_ucd") & cal_df["epoch_fit_ok"]]
    eff_epoch = (
        float(cal_ucd["epoch_static_consistent"].mean()) if not cal_ucd.empty else 11.0 / 12.0
    )
    eff_euc_total = eff_e_core * eff_epoch

    # 3. Exhaustive All-Euclid (South + North) verified yields from Stage 5A & 5C (e <= 0.18)
    s5_csv = rec_dir / "s05a_bright_lonely_shortlist.csv"
    s5 = pd.read_csv(s5_csv)
    euc_s5 = s5[s5["in_euclid_dr1"].fillna(False)]
    n_gold_south = int(((euc_s5["s05_tier"] == "Gold") & (euc_s5["is_lonely_strict"])).sum())
    n_gs_south = int(euc_s5["s05_tier"].isin(["Gold", "Silver"]).sum())

    s5c_csv = rec_dir / "s05c_euclid_north_option_e_core_candidates.csv"
    if s5c_csv.exists():
        s5c = pd.read_csv(s5c_csv)
        n_gold_north = int(((s5c["s05c_tier"] == "Gold") & (s5c["is_lonely_strict_north"])).sum())
        n_gs_north = int(s5c["s05c_tier"].isin(["Gold", "Silver"]).sum())
    else:
        n_gold_north, n_gs_north = 0, 0
    n_gold_euc_strict = n_gold_south + n_gold_north
    n_gs_euc_primary = n_gs_south + n_gs_north

    logger.info(
        "Empirical recall: Option D (G<=20)=%.1f%%, Option E_core=%.1f%%, EPOCH=%.1f%% | "
        "Areas: full=%.1f/%.1f deg^2, All-Euclid=%.1f/%.1f deg^2 (S=%.1f + N=%.1f strict) | "
        "All-Euclid Gold=%d (S=%d + N=%d), G+S=%d",
        100.0 * p_bright,
        100.0 * eff_e_core,
        100.0 * eff_epoch,
        area_primary,
        area_strict,
        area_euc_prim,
        area_euc_strict,
        area_s_strict,
        area_n_strict,
        n_gold_euc_strict,
        n_gold_south,
        n_gold_north,
        n_gs_euc_primary,
    )

    # 4. Evaluate effective volume and Garwood 95% Poisson upper limits across M_G
    mg_grid = np.array([-12.0, -11.5, -11.0, -10.5, -10.0, -9.5, -9.0])
    _, _, ul95_zero = garwood_poisson_ci(0, 0.95)
    lo_g, hi_g, ul95_g = garwood_poisson_ci(n_gold_euc_strict, 0.95)
    _, _, ul95_gs = garwood_poisson_ci(n_gs_euc_primary, 0.95)

    rows = []
    for mg in mg_grid:
        d_lim = min(18.0, 10.0 ** ((20.0 - mg - 25.0) / 5.0))
        veff_full_p, vgeom_full_p = effective_volume_mpc3(
            mg, area_primary, g_mid, rec_g, extra_eff=eff_epoch
        )
        veff_full_s, _ = effective_volume_mpc3(mg, area_strict, g_mid, rec_g, extra_eff=eff_epoch)
        veff_euc_s, vgeom_euc_s = effective_volume_mpc3(
            mg, area_euc_strict, g_mid, rec_g, extra_eff=eff_euc_total
        )
        veff_euc_p, _ = effective_volume_mpc3(
            mg, area_euc_prim, g_mid, rec_g, extra_eff=eff_euc_total
        )

        rows.append(
            {
                "m_g_abs": float(mg),
                "d_horizon_mpc": float(d_lim),
                "v_geom_full_primary_mpc3": float(vgeom_full_p),
                "v_eff_full_primary_mpc3": float(veff_full_p),
                "v_eff_full_strict_mpc3": float(veff_full_s),
                "v_geom_euclid_strict_mpc3": float(vgeom_euc_s),
                "v_eff_euclid_strict_mpc3": float(veff_euc_s),
                "v_eff_euclid_primary_mpc3": float(veff_euc_p),
                "n_gold_euclid_strict": n_gold_euc_strict,
                "n_gs_euclid_primary": n_gs_euc_primary,
                "ul95_euclid_gold_strict_mpc3": ul95_g / max(veff_euc_s, 1e-6),
                "ul95_euclid_gs_primary_mpc3": ul95_gs / max(veff_euc_p, 1e-6),
                "ci95_euclid_gold_lo_mpc3": lo_g / max(veff_euc_s, 1e-6),
                "ci95_euclid_gold_hi_mpc3": hi_g / max(veff_euc_s, 1e-6),
                "ul95_euclid_floor_n0_mpc3": ul95_zero / max(veff_euc_s, 1e-6),
                "ul95_full_sky_floor_n0_mpc3": ul95_zero / max(veff_full_p, 1e-6),
            }
        )

    res_df = pd.DataFrame(rows)
    out_csv = rec_dir / "s05b_space_density_constraints.csv"
    res_df.to_csv(out_csv, index=False)
    logger.info(
        "Space-density constraints "
        "(M_G, D_lim, V_eff_full, V_eff_euc, UL95_euc_Gold, UL95_full_N0):\n%s",
        res_df[
            [
                "m_g_abs",
                "d_horizon_mpc",
                "v_eff_full_primary_mpc3",
                "v_eff_euclid_strict_mpc3",
                "ul95_euclid_gold_strict_mpc3",
                "ul95_full_sky_floor_n0_mpc3",
            ]
        ].to_string(index=False),
    )

    # 5. Publication 2-panel figure
    use_paper_style()
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN, 3.20), constrained_layout=True)

    mg_fine = np.linspace(-12.2, -9.0, 120)
    vgeom_full_f = np.array(
        [effective_volume_mpc3(m, area_primary, g_mid, rec_g)[1] for m in mg_fine]
    )
    veff_full_f = np.array(
        [
            effective_volume_mpc3(m, area_primary, g_mid, rec_g, extra_eff=eff_epoch)[0]
            for m in mg_fine
        ]
    )
    veff_euc_s_f = np.array(
        [
            effective_volume_mpc3(m, area_euc_strict, g_mid, rec_g, extra_eff=eff_euc_total)[0]
            for m in mg_fine
        ]
    )

    # Panel (a): Effective surveyed volume vs M_G
    ax = axes[0]
    ax.plot(
        mg_fine,
        vgeom_full_f,
        color=PALETTE["grey"],
        ls="--",
        lw=1.2,
        label=r"Geometric ($14{,}850\;\mathrm{deg}^2$)",
    )
    ax.plot(
        mg_fine,
        veff_full_f,
        color=PALETTE["blue"],
        lw=1.8,
        label=r"Full lonely sky $V_{\rm eff}$",
    )
    ax.plot(
        mg_fine,
        veff_euc_s_f,
        color=PALETTE["vermilion"],
        lw=1.6,
        ls="-.",
        label=f"All-Euclid strict ({area_euc_strict:,.0f} $\\mathrm{{deg}}^2$)",
    )
    ax.axvline(-11.28, color=PALETTE["ochre"], ls=":", lw=1.1)
    ax.text(
        -11.20,
        1100.0,
        "M60-UCD1",
        fontsize=9.0,
        color=PALETTE["ochre"],
        va="bottom",
        ha="right",
    )
    ax.set_yscale("log")
    ax.set_ylim(5.0, 1.5e4)
    ax.set_xlabel(r"Absolute Gaia magnitude $M_G$ (mag)")
    ax.set_ylabel(r"Surveyed volume $D < 18\;\mathrm{Mpc}$ ($\mathrm{Mpc}^3$)")
    ax.set_title(r"Bright ($G \le 20.0$) Lonely-Sky Volume")
    ax.invert_xaxis()
    ax.legend(frameon=False, fontsize=9.0, loc="lower left")
    add_panel_label(ax, "(a)")

    # Panel (b): Exhaustive Euclid 95% UL vs. sensitivity floors and local galaxy benchmark
    ax = axes[1]
    gal_d30 = pd.read_parquet(STORAGE_DIR / "isolation" / "s03_massive_galaxies_d30mpc_v1.parquet")
    n_gal_ref = len(gal_d30) / ((4.0 / 3.0) * math.pi * (30.0**3))

    ax.plot(
        mg_fine,
        ul95_g / np.maximum(veff_euc_s_f, 1e-3),
        color=PALETTE["vermilion"],
        lw=1.9,
        label=f"All-Euclid 95\\% UL: Gold ($N={n_gold_euc_strict}$)",
    )
    ax.plot(
        mg_fine,
        ul95_zero / np.maximum(veff_euc_s_f, 1e-3),
        color=PALETTE["ochre"],
        lw=1.4,
        ls="--",
        label=r"Euclid floor ($N=0$, 95\% UL)",
    )
    ax.plot(
        mg_fine,
        ul95_zero / np.maximum(veff_full_f, 1e-3),
        color=PALETTE["blue"],
        lw=1.6,
        ls=":",
        label=r"Full-sky floor ($N=0$, 95\% UL)",
    )
    ax.axhline(n_gal_ref, color=PALETTE["grey"], ls="-.", lw=1.0)
    ax.text(
        -12.15,
        n_gal_ref * 1.25,
        r"Local $M_* \ge 0.1\,M_{*,\mathrm{MW}}$ galaxies",
        fontsize=9.0,
        color=PALETTE["grey"],
        ha="right",
    )
    ax.set_yscale("log")
    ax.set_ylim(2e-4, 5.0)
    ax.set_xlabel(r"Absolute Gaia magnitude $M_G$ (mag)")
    ax.set_ylabel(r"Lonely UCD density $n_{\mathrm{lonely}}$ ($\mathrm{Mpc}^{-3}$)")
    ax.set_title(r"$D < 18\;\mathrm{Mpc}$ Number-Density Constraint")
    ax.invert_xaxis()
    ax.legend(frameon=False, fontsize=9.0, loc="upper right")
    add_panel_label(ax, "(b)")

    out_png = FIGURES_DIR / "s05_verification" / "fig03_s05b_space_density_constraint.png"
    fig_meta = save_png(fig, out_png, dpi=300)

    record_outputs(
        outputs=[out_csv, Path(str(fig_meta["png_path"]))],
        inputs=[s5_csv, s3_csv],
    )


if __name__ == "__main__":
    main()
