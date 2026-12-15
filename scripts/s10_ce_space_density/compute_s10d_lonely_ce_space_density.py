"""Stage 10D: Lonely M32-Like cE Volume Space Density, Cross-Check & Literature Comparison.

Integrates the exact fine-resolution sky areas (Stage 10A), Monte Carlo 3-D lonely volume
filling fractions f_lonely_3D(z) (Stage 10B), and empirically calibrated Track 2 (Euclid DR1 +
SPHEREx) and Track 1 (Gaia DR4 s07e x DESI DR1) end-to-end completeness functions (Stage 10C)
to compute exact Poisson and Posterior-probability-weighted lonely cE volume number densities
across z in [0.002, 0.035]:

1. Track 2 Flagship (Euclid DR1 MER + 102-Ch SPHEREx, I_E <= 19.5):
   - Headline baseline: Order-8 verified swept VIS+NISP strict 1.5 R_vir area (1,605.20 deg^2)
     + Tier A 3-D isolation (>= 500 kpc & >= 1.5 R_vir, |dv| <= 4,500 km/s).
   - Evaluates both PI-approved census definitions:
       (a) Full Stage 9 cE box (-19.5 <= M_V <= -14.0, 80 <= R_e <= 650 pc):
           N = 5 Gold+Silver (sum P_cE = 2.183), N = 4 Gold (sum P_cE = 1.916), and all-20
           SPHEREx spheroids (sum P_cE = 2.431).
       (b) Luminous M32-like Passive+PSB sub-box (-19.5 <= M_V <= -15.5, (g-r)_0 >= 0.35):
           N = 2 Gold (sum P_cE = 1.099), plus Luminous All-Color (M_V <= -15.5, N = 4,
           sum P_cE = 1.805) and Track-1-matched Luminous (M_V <= -17.0, N = 1, P_cE = 0.399).
2. Track 1 Independent Cross-Check (All-Sky Gaia DR4 s07e x DESI DR1, M_V <= -17.0):
   - Headline baseline: Order-9 DESI DR1 BRIGHT x is_lonely_primary (8,869.34 deg^2),
     Tier A 3-D isolation (|dv| <= 1,000 km/s), N = 6 spec-confirmed lonely cEs.
   - Reports both the model-free spectroscopic lower bound and empirical completeness-corrected
     density (using both z <= 0.035 published cE recall 9.72% and r = 16.5-18.0 bin recall 19.3%),
     plus strict 1.5 R_vir (7,679.71 deg^2, N = 4).
3. Full Sensitivity Matrix & Literature Context:
   - Benchmarks cleanly against Baldry et al. (2012) local GAMA galaxy SMF in the identical
     stellar-mass range, local massive galaxies (Stage 3/8B), Chilingarian & Zolotukhin (2015)
     and Kim et al. (2020) SDSS all-environment & isolated raw lower bounds, local massive
     compact relics, and Stage 8B faint lonely UCD 95% upper limits.

Outputs:
  - ``records/s10_ce_space_density/s10d_lonely_ce_space_density_summary.csv``
  - ``records/s10_ce_space_density/s10d_space_density_sensitivity_matrix.csv``
  - ``records/s10_ce_space_density/s10d_effective_volume_by_mv.csv``
  - ``records/s10_ce_space_density/s10d_literature_benchmarks.csv``
  - ``figures/s10_ce_space_density/fig04_s10d_lonely_ce_space_density.png``
"""

from __future__ import annotations

import logging
import math
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from scipy.stats import chi2

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import CONFIG_DIR, FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    add_panel_label,
    audit_figure_fonts,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s10d_density")

C_KMS = 299792.458
DEG2_PER_SR = (180.0 / math.pi) ** 2

CFG_PATH = CONFIG_DIR / "runs" / "s10_ce_space_density" / "s10_space_density_v1.yaml"
REC_S09 = RECORDS_DIR / "s09_lonely_ce"
REC_S10 = RECORDS_DIR / "s10_ce_space_density"
FIG_S10 = FIGURES_DIR / "s10_ce_space_density"

AREAS_CSV = REC_S10 / "s10a_exact_sky_areas.csv"
VOL_CSV = REC_S10 / "s10b_lonely_3d_volume_fraction.csv"
SENS_2MRS_CSV = REC_S10 / "s10b_2mrs_completeness_sensitivity.csv"
T2_CUTS_CSV = REC_S10 / "s10c_track2_cut_by_cut_completeness.csv"
T2_MOCK_CSV = REC_S10 / "s10c_track2_eazy_vis_mock_grid.csv"
CE_PRIOR_CSV = REC_S10 / "s10c_published_ce_size_color_prior.csv"
T1_SUM_CSV = REC_S10 / "s10c_track1_completeness_summary.csv"
T1_BINS_CSV = REC_S10 / "s10c_track1_completeness_bins.csv"
FINAL_CE_CSV = REC_S09 / "s09_final_lonely_ce_catalog.csv"
T2_ALL20_CSV = REC_S09 / "s09d_2_track2_102ch_eazy_assessment.csv"


def garwood_poisson_ci(n_obs: int, cl: float = 0.95) -> tuple[float, float, float]:
    """Return exact Garwood Poisson (lo_2sided, hi_2sided, ul_1sided) at confidence level cl."""
    if n_obs < 0:
        raise ValueError(f"n_obs must be nonnegative, got {n_obs}")
    alpha = 1.0 - cl
    lo = 0.0 if n_obs == 0 else 0.5 * float(chi2.ppf(alpha / 2.0, 2 * n_obs))
    hi_2 = 0.5 * float(chi2.ppf(1.0 - alpha / 2.0, 2 * (n_obs + 1)))
    ul_1 = 0.5 * float(chi2.ppf(cl, 2 * (n_obs + 1)))
    return lo, hi_2, ul_1


def posterior_weighted_ci(
    probs: np.ndarray, *, n_mc: int = 40000, cl: float = 0.95, seed: int = 20261213
) -> tuple[float, float, float]:
    """Compute exact hierarchical Poisson + Poisson-binomial (mean, lo, hi) on expected count N.

    Models each candidate i as an independent Bernoulli(p_i) indicator for membership in the cE
    box (z <= 0.035), and combines classification variance with the conjugate Gamma(N_true + 1, 1)
    Poisson rate posterior for each realized integer count N_true = sum_i Bern(p_i).
    """
    p = np.clip(np.asarray(probs, dtype=np.float64), 0.0, 1.0)
    rng = np.random.default_rng(seed)
    # Draw N_true from Poisson-binomial(p)
    u_draws = rng.random((n_mc, len(p)))
    n_true = np.sum(u_draws < p[None, :], axis=1)
    # Given integer count N_true, Jeffreys/Garwood rate lambda ~ Gamma(N_true + 0.5, 1.0)
    lam = rng.gamma(shape=n_true + 0.5, scale=1.0)
    alpha = 1.0 - cl
    lo = float(np.quantile(lam, alpha / 2.0))
    hi = float(np.quantile(lam, 1.0 - alpha / 2.0))
    return float(np.sum(p)), lo, hi


def baldry12_smf_integral(log_m_lo: float, log_m_hi: float) -> float:
    """Integrate Baldry et al. (2012, MNRAS 421, 621; H0=70) total local double-Schechter GSMF."""
    log_mstar = 10.66
    phi1, a1 = 3.96e-3, -0.35
    phi2, a2 = 0.79e-3, -1.47
    lm = np.linspace(log_m_lo, log_m_hi, 2000)
    ratio = 10.0 ** (lm - log_mstar)
    phi_lm = (
        math.log(10.0)
        * np.exp(-ratio)
        * (phi1 * (ratio ** (a1 + 1.0)) + phi2 * (ratio ** (a2 + 1.0)))
    )
    return float(np.trapezoid(phi_lm, lm))


def build_track2_mer_efficiency(
    ie_mag: np.ndarray,
    re_arcsec: np.ndarray,
    cut_df: pd.DataFrame,
    prior_df: pd.DataFrame,
    *,
    is_south: bool = True,
) -> np.ndarray:
    """Evaluate empirical Euclid MER + PHZ + Gaia + Color + VIS-2D efficiency vs (I_E, theta_e)."""
    r_all = cut_df[cut_df["subset"] == "true_ce_high_n_z0p045_all_ie"].iloc[0]
    r_mid = cut_df[cut_df["subset"] == "true_ce_high_n_z0p045_ie_16p5_18p0"].iloc[0]
    r_fnt = cut_df[cut_df["subset"] == "true_ce_high_n_z0p045_ie_18p0_19p5"].iloc[0]
    r_cmp = cut_df[cut_df["subset"] == "true_ce_high_n_re_le_0p85"].iloc[0]
    r_ext = cut_df[cut_df["subset"] == "true_ce_high_n_re_gt_0p85"].iloc[0]
    p_map = dict(zip(prior_df["metric"], prior_df["value"], strict=True))

    # Fixed near-unity gates measured on the 17 resolved high-n Euclid x DESI cEs
    f_fixed = (
        float(r_all["f_unsat_bit256"])
        * float(r_all["f_spurious0"])
        * float(r_all["f_ell_le_0p35"])
        * float(r_all["f_semimajor_2_20px"])
        * float(r_all["f_ye_he_box"])
        * float(r_all["f_vis_sersic_c13"])
        * float(r_all["f_gaia_veto"])
        * float(
            p_map["f_pass_decam_gr_0p30_1p05"] if is_south else p_map["f_pass_ps1_gr_0p25_1p10"]
        )
    )

    # Smooth angular-size dependence of mumax_minus_mag in [-2.35, -0.25]:
    # 1.000 for theta_e <= 0.85" (11/11), falling to 0.1667 for theta_e > 0.85" (1/6)
    f_mm_cmp = float(r_cmp["f_mumax_box"])
    f_mm_ext = float(r_ext["f_mumax_box"])
    f_mm = np.interp(re_arcsec, [0.06, 0.78, 1.02, 2.50], [f_mm_cmp, f_mm_cmp, f_mm_ext, f_mm_ext])
    # Zero out outside s09c_2 VIS Sersic hard limits [0.06", 2.50"] (except I_E <= 16.5)
    in_re_box = (re_arcsec >= 0.06) & ((re_arcsec <= 2.50) | (ie_mag <= 16.5))

    # Empirical Euclid PHZ gate retention by apparent magnitude I_E
    f_phz_mid = float(r_mid["f_phz_gate"])
    f_phz_fnt = float(r_fnt["f_phz_gate"])
    f_phz = np.where(ie_mag <= 16.5, 1.0, np.where(ie_mag <= 18.0, f_phz_mid, f_phz_fnt))

    return np.where(in_re_box, f_fixed * f_mm * f_phz, 0.0)


def interp_eazy_spx_recovery(
    z_arr: np.ndarray,
    ie_arr: np.ndarray,
    re_pc: float,
    mock_df: pd.DataFrame,
    *,
    metric_col: str,
    pop_weights: dict[str, float],
) -> np.ndarray:
    """Bilinearly interpolate EAZY -> 102-ch SPHEREx recovery over (z, I_E) for (R_e, pop)."""
    re_grid = np.sort(mock_df["re_pc_true"].unique())
    z_grid = np.sort(mock_df["z_true"].unique())
    ie_grid = np.sort(mock_df["ie_mag"].unique())

    # Interpolate in R_e first (linear between grid nodes)
    re_c = float(np.clip(re_pc, re_grid[0], re_grid[-1]))
    hi_i = int(np.searchsorted(re_grid, re_c, side="right"))
    hi_i = min(max(hi_i, 1), len(re_grid) - 1)
    lo_i = hi_i - 1
    t_re = (re_c - re_grid[lo_i]) / max(re_grid[hi_i] - re_grid[lo_i], 1e-6)

    out = np.zeros_like(z_arr, dtype=np.float64)
    w_sum = sum(pop_weights.values())
    for pop_name, w_p in pop_weights.items():
        if w_p <= 0.0:
            continue
        sub = mock_df[mock_df["pop"] == pop_name]
        # Build 2-D table (nz, nie) at re_lo and re_hi
        tables = []
        for rv in (re_grid[lo_i], re_grid[hi_i]):
            sr = sub[sub["re_pc_true"] == rv]
            piv = sr.pivot(index="z_true", columns="ie_mag", values=metric_col).reindex(
                index=z_grid, columns=ie_grid
            )
            tables.append(piv.to_numpy(dtype=np.float64))
        tab = (1.0 - t_re) * tables[0] + t_re * tables[1]

        # Vectorized bilinear interpolation in (z, I_E)
        zc = np.clip(z_arr, z_grid[0], z_grid[-1])
        iec = np.clip(ie_arr, ie_grid[0], ie_grid[-1])
        iz1 = np.clip(np.searchsorted(z_grid, zc, side="right"), 1, len(z_grid) - 1)
        iz0 = iz1 - 1
        tz = (zc - z_grid[iz0]) / np.maximum(z_grid[iz1] - z_grid[iz0], 1e-9)

        ii1 = np.clip(np.searchsorted(ie_grid, iec, side="right"), 1, len(ie_grid) - 1)
        ii0 = ii1 - 1
        ti = (iec - ie_grid[ii0]) / np.maximum(ie_grid[ii1] - ie_grid[ii0], 1e-9)

        val = (
            (1.0 - tz) * (1.0 - ti) * tab[iz0, ii0]
            + (1.0 - tz) * ti * tab[iz0, ii1]
            + tz * (1.0 - ti) * tab[iz1, ii0]
            + tz * ti * tab[iz1, ii1]
        )
        out += (w_p / w_sum) * val
    return out


def compute_track2_veff(
    mv_abs: float,
    area_south_deg2: float,
    area_north_deg2: float,
    vol_df: pd.DataFrame,
    cut_df: pd.DataFrame,
    mock_df: pd.DataFrame,
    prior_df: pd.DataFrame,
    *,
    f3d_col: str,
    metric_col: str,
    pop_weights: dict[str, float],
    re_prior_nodes: list[tuple[float, float]],
    extra_f3d_mult: np.ndarray | None = None,
    ie_lim: float = 19.5,
    v_minus_ie: float = 0.35,
    n_z: int = 220,
) -> tuple[float, float, float]:
    """Integrate V_eff(M_V) and V_geom_lonely(M_V) for Track 2 across z in [0.002, 0.035].

    Returns ``(v_eff_mpc3, v_geom_lonely_mpc3, z_horizon)``.
    """
    z_nodes = vol_df["z"].to_numpy(dtype=float)
    z_fine = np.linspace(float(z_nodes[0]), float(z_nodes[-1]), n_z)
    dv_dsr = np.interp(z_fine, z_nodes, vol_df["dv_dz_dsr_mpc3"].to_numpy(dtype=float))
    d_lum = np.interp(z_fine, z_nodes, vol_df["d_lum_mpc"].to_numpy(dtype=float))
    d_ang = np.interp(z_fine, z_nodes, vol_df["d_ang_mpc"].to_numpy(dtype=float))
    f3d = np.interp(z_fine, z_nodes, vol_df[f3d_col].to_numpy(dtype=float))
    if extra_f3d_mult is not None:
        f3d = f3d * np.interp(z_fine, z_nodes, extra_f3d_mult)

    # Apparent I_E(z) = (M_V - (V - I_E)) + 5 log10(D_L) + 25
    ie_z = (mv_abs - v_minus_ie) + 5.0 * np.log10(np.maximum(d_lum, 0.1)) + 25.0
    vis_ok = ie_z <= ie_lim
    if not np.any(vis_ok):
        return 0.0, 0.0, 0.0
    z_hor = float(z_fine[vis_ok][-1])

    omega_s = area_south_deg2 / DEG2_PER_SR
    omega_n = area_north_deg2 / DEG2_PER_SR
    v_geom = float((omega_s + omega_n) * np.trapezoid(np.where(vis_ok, dv_dsr * f3d, 0.0), z_fine))

    # Integrate weighted over physical R_e prior nodes (re_pc, weight)
    v_eff = 0.0
    w_tot = sum(w for _, w in re_prior_nodes)
    for re_pc, w_re in re_prior_nodes:
        re_arc = (re_pc / (np.maximum(d_ang, 0.1) * 1e6)) * 206264.806
        eff_mer_s = build_track2_mer_efficiency(ie_z, re_arc, cut_df, prior_df, is_south=True)
        eff_mer_n = build_track2_mer_efficiency(ie_z, re_arc, cut_df, prior_df, is_south=False)
        eff_eazy = interp_eazy_spx_recovery(
            z_fine, ie_z, re_pc, mock_df, metric_col=metric_col, pop_weights=pop_weights
        )
        integrand = np.where(
            vis_ok,
            dv_dsr * f3d * (omega_s * eff_mer_s + omega_n * eff_mer_n) * eff_eazy,
            0.0,
        )
        v_eff += (w_re / w_tot) * float(np.trapezoid(integrand, z_fine))
    return v_eff, v_geom, z_hor


def compute_track1_veff(
    mv_abs: float,
    area_deg2: float,
    vol_df: pd.DataFrame,
    *,
    f3d_col: str,
    eff_joint: float,
    r_lim: float = 18.2,
    v_minus_r: float = 0.25,
    n_z: int = 220,
) -> tuple[float, float, float]:
    """Integrate Track 1 (Gaia s07e x DESI DR1) geometric and effective volume."""
    z_nodes = vol_df["z"].to_numpy(dtype=float)
    z_fine = np.linspace(float(z_nodes[0]), float(z_nodes[-1]), n_z)
    dv_dsr = np.interp(z_fine, z_nodes, vol_df["dv_dz_dsr_mpc3"].to_numpy(dtype=float))
    d_lum = np.interp(z_fine, z_nodes, vol_df["d_lum_mpc"].to_numpy(dtype=float))
    f3d = np.interp(z_fine, z_nodes, vol_df[f3d_col].to_numpy(dtype=float))

    r_z = (mv_abs - v_minus_r) + 5.0 * np.log10(np.maximum(d_lum, 0.1)) + 25.0
    vis_ok = r_z <= r_lim
    if not np.any(vis_ok):
        return 0.0, 0.0, 0.0
    z_hor = float(z_fine[vis_ok][-1])
    omega = area_deg2 / DEG2_PER_SR
    v_geom = float(omega * np.trapezoid(np.where(vis_ok, dv_dsr * f3d, 0.0), z_fine))
    return v_geom * eff_joint, v_geom, z_hor


def make_fig04(
    mv_df: pd.DataFrame,
    summary_df: pd.DataFrame,
    lit_df: pd.DataFrame,
) -> Path:
    """Create 2-panel Stage 10D volume & lonely cE space-density comparison figure."""
    use_paper_style()
    fig, axes = plt.subplots(
        1,
        2,
        figsize=(AA_DOUBLE_COL_IN * 1.06, 4.05),
        gridspec_kw={"width_ratios": [1.12, 1.0]},
        constrained_layout=True,
    )

    # Panel (a): Effective surveyed volume V_eff(M_V)
    ax = axes[0]
    mv = mv_df["mv_abs"].to_numpy()
    ax.plot(
        mv,
        mv_df["v_geom_track1_mpc3"],
        color=PALETTE["blue"],
        ls=":",
        lw=1.3,
        label=r"Track 1 geom.\ ($8{,}869\,\mathrm{deg}^2$)",
    )
    ax.plot(
        mv,
        mv_df["v_eff_track1_emp_mpc3"],
        color=PALETTE["blue"],
        lw=1.9,
        label=r"Track 1 $V_{\mathrm{eff}}$ (DESI$\times$Gaia)",
    )
    ax.plot(
        mv,
        mv_df["v_geom_track2_mpc3"],
        color=PALETTE["vermilion"],
        ls=":",
        lw=1.3,
        label=r"Track 2 geom.\ ($1{,}605\,\mathrm{deg}^2$)",
    )
    ax.plot(
        mv,
        mv_df["v_eff_track2_gs_m32_mpc3"],
        color=PALETTE["ochre"],
        ls="--",
        lw=1.6,
        label=r"Track 2 $V_{\mathrm{eff}}$ (M32, $120$\,pc)",
    )
    ax.plot(
        mv,
        mv_df["v_eff_track2_gs_prior_mpc3"],
        color=PALETTE["vermilion"],
        lw=2.0,
        label=r"Track 2 $V_{\mathrm{eff}}$ (emp.\ $R_e$)",
    )
    ax.plot(
        mv,
        mv_df["v_eff_track2_post_prior_mpc3"],
        color="#7D3C98",
        ls="-.",
        lw=1.6,
        label=r"Track 2 $V_{\mathrm{eff,post}}$ ($\mathbb{E}[P_{\mathrm{cE}}]$)",
    )
    ax.axvline(-16.4, color="#1E8449", ls=":", lw=1.1)
    ax.text(-16.25, 2.2e6, "M32", fontsize=9.0, color="#1E8449", ha="left", va="top")
    ax.set_yscale("log")
    ax.set_xlim(-19.6, -13.9)
    ax.set_ylim(1.2e2, 5.5e6)
    ax.set_xlabel(r"Absolute magnitude $M_V$ (mag)")
    ax.set_ylabel(r"Surveyed lonely volume ($\mathrm{Mpc}^3$)")
    ax.set_title(r"Effective Lonely Volume ($z \le 0.035$)", fontsize=9.6, pad=5)
    ax.legend(frameon=False, fontsize=9.0, loc="lower left")
    add_panel_label(ax, "(a)", loc="upper right", pill=True)

    # Panel (b): Lonely cE space density comparison vs Track 1 & literature benchmarks
    ax = axes[1]

    def _row(key: str) -> pd.Series:
        return summary_df[summary_df["estimate_id"] == key].iloc[0]

    plot_entries = [
        ("t2_full_post_5", r"Track 2 Full Box ($\sum P$, 5)", "#7D3C98", "P", True),
        ("t2_full_poisson_5", r"Track 2 Full Box ($N=5$)", PALETTE["vermilion"], "o", True),
        ("t2_lum_pas_psb_post_2", r"Track 2 Pas+PSB ($\sum P$, 2)", PALETTE["ochre"], "s", True),
        (
            "t2_lum_mv17_post_1",
            r"Track 2 $M_V\le -17$ ($\sum P$, 1)",
            PALETTE["vermilion"],
            "^",
            False,
        ),
        ("t1_spec_corr_z35", r"Track 1 DESI ($N=6$, $z\le0.035$)", PALETTE["blue"], "D", True),
        ("t1_spec_corr_rbin", r"Track 1 DESI ($N=6$, $r$-bin)", PALETTE["blue"], "d", False),
        ("t1_raw_floor", r"Track 1 raw spec floor ($N=6$)", "#5D6D7E", ">", False),
    ]

    y_idx = np.arange(len(plot_entries))[::-1]
    for yp, (eid, _lbl, col, mk, filled) in zip(y_idx, plot_entries, strict=True):
        r = _row(eid)
        val = float(r["phi_mpc3"])
        lo = float(r["phi_ci95_lo_mpc3"])
        hi = float(r["phi_ci95_hi_mpc3"])
        mfc = col if filled else "white"
        ax.errorbar(
            val,
            yp,
            xerr=[[max(val - lo, 0.0)], [max(hi - val, 0.0)]],
            fmt=mk,
            color=col,
            mfc=mfc,
            ms=5.8,
            lw=1.7 if eid != "t1_raw_floor" else 1.4,
            capsize=3.0 if eid != "t1_raw_floor" else 2.5,
            zorder=6,
        )

    lit_map = dict(zip(lit_df["benchmark_id"], lit_df["phi_mpc3"], strict=True))
    ax.axvline(lit_map["chil15_sdss_iso_raw"], color="#7F8C8D", ls=":", lw=1.1, zorder=2)
    ax.text(
        lit_map["chil15_sdss_iso_raw"] * 0.78,
        0.55,
        r"Chil+15 iso.",
        fontsize=9.0,
        color="#566573",
        rotation=90,
        ha="right",
        va="bottom",
    )
    ax.axvline(lit_map["chil15_sdss_all_raw"], color="#1E8449", ls="--", lw=1.2, zorder=2)
    ax.text(
        lit_map["chil15_sdss_all_raw"] * 1.25,
        -0.45,
        r"Chil+15 all",
        fontsize=9.0,
        color="#1E8449",
        rotation=90,
        ha="left",
        va="bottom",
    )
    ax.axvline(lit_map["baldry12_gama_m8_9p5"], color="#2C3E50", ls="-.", lw=1.2, zorder=2)
    ax.text(
        lit_map["baldry12_gama_m8_9p5"] * 0.78,
        -0.45,
        r"GAMA $10^{8\text{--}9.5}M_\odot$",
        fontsize=9.0,
        color="#2C3E50",
        rotation=90,
        ha="right",
        va="bottom",
    )

    ax.set_xscale("log")
    ax.set_xlim(3.5e-7, 1.8e-1)
    ax.set_ylim(-0.65, len(plot_entries) - 0.15)
    ax.set_yticks(y_idx)
    ax.set_yticklabels([x[1] for x in plot_entries], fontsize=9.0)
    ax.set_xlabel(r"Volume space density $\Phi_{\mathrm{lonely,cE}}$ ($\mathrm{Mpc}^{-3}$)")
    ax.set_title(r"Lonely cE Density vs. Literature ($z\le 0.035$)", fontsize=9.6, pad=5)
    add_panel_label(ax, "(b)", loc="upper left", pill=True)

    # Audit minimum font floor (>= 9.0 pt) before saving
    audit_figure_fonts(fig)
    out_png = FIG_S10 / "fig04_s10d_lonely_ce_space_density.png"
    save_png(fig, out_png, dpi=300)
    plt.close(fig)
    logger.info("Saved Stage 10D space-density figure to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_S10.mkdir(parents=True, exist_ok=True)
    FIG_S10.mkdir(parents=True, exist_ok=True)

    _ = yaml.safe_load(CFG_PATH.read_text(encoding="utf-8"))
    areas_df = pd.read_csv(AREAS_CSV)
    vol_df = pd.read_csv(VOL_CSV)
    sens_2mrs = pd.read_csv(SENS_2MRS_CSV)
    cut_df = pd.read_csv(T2_CUTS_CSV)
    mock_df = pd.read_csv(T2_MOCK_CSV)
    prior_df = pd.read_csv(CE_PRIOR_CSV)
    t1_sum = pd.read_csv(T1_SUM_CSV)
    t1_bins = pd.read_csv(T1_BINS_CSV)
    final_cat = pd.read_csv(FINAL_CE_CSV)
    t2_all20 = pd.read_csv(T2_ALL20_CSV)

    # Exact surveyed areas from Stage 10A
    def _area(region: str, res: str) -> float:
        m = (areas_df["region"] == region) & (areas_df["resolution"] == res)
        return float(areas_df.loc[m, "area_deg2"].iloc[0])

    # Track 2 headline: Order-8 verified swept VIS+NISP strict 1.5 R_vir (1,605.20 deg^2),
    # split North/South using the exact Order-9 MOC South/North ratio (79.40% S / 20.60% N)
    a_t2_ord8_strict = _area("euclid_dr1_lonely_strict_1p5rvir", "Order-8_s09c1_sources")
    a_t2_ord9_strict = _area("euclid_dr1_lonely_strict_1p5rvir", "Order-9_MOC")
    a_t2_ord9_strict_s = _area("euclid_dr1_lonely_strict_south", "Order-9_MOC")
    a_t2_ord9_strict_n = _area("euclid_dr1_lonely_strict_north", "Order-9_MOC")
    f_south = a_t2_ord9_strict_s / a_t2_ord9_strict
    f_north = a_t2_ord9_strict_n / a_t2_ord9_strict
    a_t2_s_base = a_t2_ord8_strict * f_south
    a_t2_n_base = a_t2_ord8_strict * f_north
    a_t2_ord8_prim = _area("euclid_dr1_lonely_primary_1p0rvir", "Order-8_s09c1_sources")
    a_t2_ord6_prim = _area("euclid_dr1_lonely_primary_1p0rvir", "Order-6_raster")

    # Track 1 headline: Order-9 DESI BRIGHT x is_lonely_primary (8,869.34 deg^2)
    a_t1_prim = _area("desi_dr1_bright_lonely_primary", "Order-9_tile_MOC")
    a_t1_strict = _area("desi_dr1_bright_lonely_strict", "Order-9_tile_MOC")

    # Empirical cE physical radius prior from 443 published cEs (p25=210, p50=330, p75=440 pc)
    # Represented by 4 quadrature nodes matching the published quartiles + M32 compact tail
    re_prior_emp = [(120.0, 0.20), (250.0, 0.35), (420.0, 0.35), (580.0, 0.10)]
    re_prior_m32 = [(120.0, 1.0)]
    re_prior_mid = [(250.0, 1.0)]
    re_prior_large = [(420.0, 1.0)]

    # Fiducial stellar population mix (matching Stage 9 Track 1 50% Passive / 50% PSB split:
    # 50% Quenched_PSB, 30% Passive_Mid, 20% Passive_Old)
    pop_fid = {"Quenched_PSB": 0.50, "Passive_Mid": 0.30, "Passive_Old": 0.20}
    pop_pas_only = {"Quenched_PSB": 0.0, "Passive_Mid": 0.60, "Passive_Old": 0.40}
    pop_psb_only = {"Quenched_PSB": 1.0, "Passive_Mid": 0.0, "Passive_Old": 0.0}

    # Track 1 empirical joint completeness values from Stage 10C-2
    eff_t1_z35 = float(
        t1_sum.loc[
            t1_sum["subset"] == "published_ce_z_le_0p035_r_le_19p5_in_desi_bright",
            "f_track1_joint_s07e_x_desi",
        ].iloc[0]
    )
    # Exact r-bin completeness across r in [16.5, 18.0] (where all 6 Track 1 discoveries live)
    b_r = t1_bins[t1_bins["r_lo"].isin([16.5, 17.3])]
    eff_t1_rbin = float(
        np.sum(b_r["n_in_desi_bright"] * b_r["f_joint_track1_in_bright"])
        / np.sum(b_r["n_in_desi_bright"])
    )

    # 1. Compute V_eff(M_V) curve across M_V in [-19.5, -14.0]
    mv_grid = np.linspace(-19.5, -14.0, 23)
    mv_rows: list[dict[str, Any]] = []
    for mv in mv_grid:
        v_gs_p, v_g2, z_h2 = compute_track2_veff(
            float(mv),
            a_t2_s_base,
            a_t2_n_base,
            vol_df,
            cut_df,
            mock_df,
            prior_df,
            f3d_col="f_euclid_strict_tiera_dv4500",
            metric_col="f_e2e_gold_silver",
            pop_weights=pop_fid,
            re_prior_nodes=re_prior_emp,
        )
        v_gold_p, _, _ = compute_track2_veff(
            float(mv),
            a_t2_s_base,
            a_t2_n_base,
            vol_df,
            cut_df,
            mock_df,
            prior_df,
            f3d_col="f_euclid_strict_tiera_dv4500",
            metric_col="f_e2e_gold",
            pop_weights=pop_fid,
            re_prior_nodes=re_prior_emp,
        )
        v_post_p, _, _ = compute_track2_veff(
            float(mv),
            a_t2_s_base,
            a_t2_n_base,
            vol_df,
            cut_df,
            mock_df,
            prior_df,
            f3d_col="f_euclid_strict_tiera_dv4500",
            metric_col="mean_p_ce_box",
            pop_weights=pop_fid,
            re_prior_nodes=re_prior_emp,
        )
        v_gs_m32, _, _ = compute_track2_veff(
            float(mv),
            a_t2_s_base,
            a_t2_n_base,
            vol_df,
            cut_df,
            mock_df,
            prior_df,
            f3d_col="f_euclid_strict_tiera_dv4500",
            metric_col="f_e2e_gold_silver",
            pop_weights=pop_fid,
            re_prior_nodes=re_prior_m32,
        )
        v_t1_emp, v_g1, z_h1 = compute_track1_veff(
            float(mv),
            a_t1_prim,
            vol_df,
            f3d_col="f_desi_primary_tiera_dv1000",
            eff_joint=eff_t1_z35,
            r_lim=18.2,
        )
        mv_rows.append(
            {
                "mv_abs": round(float(mv), 2),
                "z_horizon_track2": round(z_h2, 4),
                "v_geom_track2_mpc3": round(v_g2, 1),
                "v_eff_track2_gs_prior_mpc3": round(v_gs_p, 1),
                "v_eff_track2_gold_prior_mpc3": round(v_gold_p, 1),
                "v_eff_track2_post_prior_mpc3": round(v_post_p, 1),
                "v_eff_track2_gs_m32_mpc3": round(v_gs_m32, 1),
                "z_horizon_track1": round(z_h1, 4),
                "v_geom_track1_mpc3": round(v_g1, 1),
                "v_eff_track1_emp_mpc3": round(v_t1_emp, 1),
            }
        )
    mv_df = pd.DataFrame(mv_rows)
    mv_csv = REC_S10 / "s10d_effective_volume_by_mv.csv"
    mv_df.to_csv(mv_csv, index=False)

    # 2. Extract exact Stage 9 candidate subsets & Posterior probabilities
    t2_cat = final_cat[final_cat["discovery_track"] == "Track2_EuclidDR1_SPHEREx"].copy()
    t1_cat = final_cat[final_cat["discovery_track"] == "Track1_AllSky_SpecConfirmed"].copy()

    p_t2_5 = t2_cat["p_ce_box_z0p035"].to_numpy(dtype=float)
    p_t2_gold4 = t2_cat.loc[
        t2_cat["s09_tier"] == "Track2_Gold_Lonely_cE", "p_ce_box_z0p035"
    ].to_numpy(dtype=float)
    p_t2_all20 = t2_all20["p_ce_box_z0p035"].fillna(0.0).to_numpy(dtype=float)
    t2_lum_all = t2_cat[t2_cat["mv_abs"] <= -15.5]
    p_t2_lum4 = t2_lum_all["p_ce_box_z0p035"].to_numpy(dtype=float)
    t2_lum_pp = t2_cat[(t2_cat["mv_abs"] <= -15.5) & (t2_cat["g_minus_r"] >= 0.35)]
    p_t2_lum_pp2 = t2_lum_pp["p_ce_box_z0p035"].to_numpy(dtype=float)
    t2_mv17 = t2_cat[t2_cat["mv_abs"] <= -17.0]
    p_t2_mv17_1 = t2_mv17["p_ce_box_z0p035"].to_numpy(dtype=float)

    # Helper to compute V_eff at a fiducial M_V (plus per-object 1/V_eff Schmidt check)
    def _veff_at_mv(
        mv_ref: float,
        a_s: float,
        a_n: float,
        f3d_col: str,
        metric_col: str,
        pop_w: dict[str, float],
        re_nodes: list[tuple[float, float]],
        f3d_mult: np.ndarray | None = None,
    ) -> tuple[float, float]:
        ve, vg, _ = compute_track2_veff(
            mv_ref,
            a_s,
            a_n,
            vol_df,
            cut_df,
            mock_df,
            prior_df,
            f3d_col=f3d_col,
            metric_col=metric_col,
            pop_weights=pop_w,
            re_prior_nodes=re_nodes,
            extra_f3d_mult=f3d_mult,
        )
        return ve, vg

    # Representative M_V values for volume-complete integration:
    # - Full box (-19.5 to -14.0): M32 fiducial M_V = -16.4 (reaches z=0.035 at I_E=19.5),
    #   plus per-object Schmidt 1/V_eff sum across all 5 discoveries.
    # - Luminous sub-box (M_V <= -15.5): M_V = -16.5; Track-1-matched: M_V = -17.7.
    ve_gs_m32box, vg_t2_base = _veff_at_mv(
        -16.4,
        a_t2_s_base,
        a_t2_n_base,
        "f_euclid_strict_tiera_dv4500",
        "f_e2e_gold_silver",
        pop_fid,
        re_prior_emp,
    )
    ve_gold_m32box, _ = _veff_at_mv(
        -16.4,
        a_t2_s_base,
        a_t2_n_base,
        "f_euclid_strict_tiera_dv4500",
        "f_e2e_gold",
        pop_fid,
        re_prior_emp,
    )
    ve_post_m32box, _ = _veff_at_mv(
        -16.4,
        a_t2_s_base,
        a_t2_n_base,
        "f_euclid_strict_tiera_dv4500",
        "mean_p_ce_box",
        pop_fid,
        re_prior_emp,
    )
    ve_post_lum, vg_t2_lum = _veff_at_mv(
        -16.5,
        a_t2_s_base,
        a_t2_n_base,
        "f_euclid_strict_tiera_dv4500",
        "mean_p_ce_box",
        pop_fid,
        re_prior_emp,
    )
    ve_gs_lum, _ = _veff_at_mv(
        -16.5,
        a_t2_s_base,
        a_t2_n_base,
        "f_euclid_strict_tiera_dv4500",
        "f_e2e_gold_silver",
        pop_fid,
        re_prior_emp,
    )
    ve_post_mv17, vg_t2_mv17 = _veff_at_mv(
        -17.7,
        a_t2_s_base,
        a_t2_n_base,
        "f_euclid_strict_tiera_dv4500",
        "mean_p_ce_box",
        pop_fid,
        re_prior_emp,
    )
    ve_gs_mv17, _ = _veff_at_mv(
        -17.7,
        a_t2_s_base,
        a_t2_n_base,
        "f_euclid_strict_tiera_dv4500",
        "f_e2e_gold_silver",
        pop_fid,
        re_prior_emp,
    )

    # Exact Schmidt 1/V_eff sum for the 5 Track 2 discoveries (using each object's own M_V!)
    schmidt_n = 0.0
    schmidt_post = 0.0
    for r in t2_cat.itertuples():
        ve_i_gs, _ = _veff_at_mv(
            float(r.mv_abs),
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tiera_dv4500",
            "f_e2e_gold_silver",
            pop_fid,
            re_prior_emp,
        )
        ve_i_po, _ = _veff_at_mv(
            float(r.mv_abs),
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tiera_dv4500",
            "mean_p_ce_box",
            pop_fid,
            re_prior_emp,
        )
        if ve_i_gs > 0:
            schmidt_n += 1.0 / ve_i_gs
        if ve_i_po > 0:
            schmidt_post += float(r.p_ce_box_z0p035) / ve_i_po

    # Track 1 volumes at M_V = -17.7 (median of 6 Track 1 discoveries)
    ve_t1_z35, vg_t1_base, _ = compute_track1_veff(
        -17.7,
        a_t1_prim,
        vol_df,
        f3d_col="f_desi_primary_tiera_dv1000",
        eff_joint=eff_t1_z35,
        r_lim=18.2,
    )
    ve_t1_rbin, _, _ = compute_track1_veff(
        -17.7,
        a_t1_prim,
        vol_df,
        f3d_col="f_desi_primary_tiera_dv1000",
        eff_joint=eff_t1_rbin,
        r_lim=18.2,
    )
    ve_t1_strict, vg_t1_strict, _ = compute_track1_veff(
        -17.7,
        a_t1_strict,
        vol_df,
        f3d_col="f_desi_primary_tiera_dv1000",
        eff_joint=eff_t1_z35,
        r_lim=18.2,
    )

    # Assemble primary summary table
    def _add_poisson_row(
        eid: str, track: str, box: str, n_obs: int, v_eff: float, v_geom: float, note: str
    ) -> dict[str, Any]:
        lo, hi, ul = garwood_poisson_ci(n_obs, 0.95)
        return {
            "estimate_id": eid,
            "track": track,
            "ce_box": box,
            "estimator": "Poisson_Garwood",
            "n_or_sum_p": float(n_obs),
            "v_geom_lonely_mpc3": round(v_geom, 1),
            "v_eff_mpc3": round(v_eff, 1),
            "eff_mean": round(v_eff / max(v_geom, 1.0), 4),
            "phi_mpc3": n_obs / max(v_eff, 1.0),
            "phi_ci95_lo_mpc3": lo / max(v_eff, 1.0),
            "phi_ci95_hi_mpc3": hi / max(v_eff, 1.0),
            "phi_ul95_mpc3": ul / max(v_eff, 1.0),
            "notes": note,
        }

    def _add_post_row(
        eid: str, track: str, box: str, probs: np.ndarray, v_eff: float, v_geom: float, note: str
    ) -> dict[str, Any]:
        mu, lo, hi = posterior_weighted_ci(probs, cl=0.95)
        return {
            "estimate_id": eid,
            "track": track,
            "ce_box": box,
            "estimator": "Posterior_Weighted",
            "n_or_sum_p": round(mu, 4),
            "v_geom_lonely_mpc3": round(v_geom, 1),
            "v_eff_mpc3": round(v_eff, 1),
            "eff_mean": round(v_eff / max(v_geom, 1.0), 4),
            "phi_mpc3": mu / max(v_eff, 1.0),
            "phi_ci95_lo_mpc3": lo / max(v_eff, 1.0),
            "phi_ci95_hi_mpc3": hi / max(v_eff, 1.0),
            "phi_ul95_mpc3": hi / max(v_eff, 1.0),
            "notes": note,
        }

    summary_rows = [
        _add_post_row(
            "t2_full_post_5",
            "Track2_Euclid_SPHEREx",
            "Full_Box_-19.5_to_-14.0",
            p_t2_5,
            ve_post_m32box,
            vg_t2_base,
            "HEADLINE Track 2 Posterior-weighted (5 G+S, Order-8 strict 1,605 deg2, Tier A)",
        ),
        _add_poisson_row(
            "t2_full_poisson_5",
            "Track2_Euclid_SPHEREx",
            "Full_Box_-19.5_to_-14.0",
            len(p_t2_5),
            ve_gs_m32box,
            vg_t2_base,
            "HEADLINE Track 2 Poisson (N=5 Gold+Silver, Order-8 strict 1,605 deg2, Tier A)",
        ),
        _add_poisson_row(
            "t2_full_poisson_gold4",
            "Track2_Euclid_SPHEREx",
            "Full_Box_-19.5_to_-14.0",
            len(p_t2_gold4),
            ve_gold_m32box,
            vg_t2_base,
            "Track 2 Gold-only Poisson (N=4 Gold, P_cE >= 0.30)",
        ),
        _add_post_row(
            "t2_full_post_all20",
            "Track2_Euclid_SPHEREx",
            "Full_Box_-19.5_to_-14.0",
            p_t2_all20,
            ve_post_m32box,
            vg_t2_base,
            "Track 2 All-20 SPHEREx spheroids Posterior-weighted (includes tail 0.248)",
        ),
        _add_poisson_row(
            "t2_full_raw_floor",
            "Track2_Euclid_SPHEREx",
            "Full_Box_-19.5_to_-14.0",
            len(p_t2_5),
            vg_t2_base,
            vg_t2_base,
            "Track 2 model-free raw geometric lower bound (completeness=1.0, N=5)",
        ),
        _add_post_row(
            "t2_lum_all_post_4",
            "Track2_Euclid_SPHEREx",
            "Luminous_M_V_le_-15.5_AllColor",
            p_t2_lum4,
            ve_post_lum,
            vg_t2_lum,
            "Luminous M_V <= -15.5 all-color Posterior-weighted (N=4, excl. UCD-boundary 4966044)",
        ),
        _add_poisson_row(
            "t2_lum_all_poisson_4",
            "Track2_Euclid_SPHEREx",
            "Luminous_M_V_le_-15.5_AllColor",
            len(p_t2_lum4),
            ve_gs_lum,
            vg_t2_lum,
            "Luminous M_V <= -15.5 all-color Poisson (N=4)",
        ),
        _add_post_row(
            "t2_lum_pas_psb_post_2",
            "Track2_Euclid_SPHEREx",
            "Luminous_M_V_le_-15.5_PasPSB",
            p_t2_lum_pp2,
            ve_post_lum,
            vg_t2_lum,
            "HEADLINE Literature Sub-Box: M_V <= -15.5 & g-r >= 0.35 Posterior-weighted (N=2 Gold)",
        ),
        _add_poisson_row(
            "t2_lum_pas_psb_poisson_2",
            "Track2_Euclid_SPHEREx",
            "Luminous_M_V_le_-15.5_PasPSB",
            len(p_t2_lum_pp2),
            ve_gs_lum,
            vg_t2_lum,
            "HEADLINE Literature Sub-Box: M_V <= -15.5 & g-r >= 0.35 Poisson (N=2 Gold)",
        ),
        _add_post_row(
            "t2_lum_mv17_post_1",
            "Track2_Euclid_SPHEREx",
            "Track1_Matched_M_V_le_-17.0",
            p_t2_mv17_1,
            ve_post_mv17,
            vg_t2_mv17,
            "Track-1-matched M_V <= -17.0 Posterior-weighted (N=1: 4864771196888575744)",
        ),
        _add_poisson_row(
            "t2_lum_mv17_poisson_1",
            "Track2_Euclid_SPHEREx",
            "Track1_Matched_M_V_le_-17.0",
            len(p_t2_mv17_1),
            ve_gs_mv17,
            vg_t2_mv17,
            "Track-1-matched M_V <= -17.0 Poisson (N=1)",
        ),
        _add_poisson_row(
            "t1_raw_floor",
            "Track1_Gaia_DESI",
            "Track1_Spec_M_V_le_-17.0",
            len(t1_cat),
            vg_t1_base,
            vg_t1_base,
            "Track 1 model-free spectroscopic lower bound (N=6, DESI BRIGHT x primary 8,869 deg2)",
        ),
        _add_poisson_row(
            "t1_spec_corr_z35",
            "Track1_Gaia_DESI",
            "Track1_Spec_M_V_le_-17.0",
            len(t1_cat),
            ve_t1_z35,
            vg_t1_base,
            f"Track 1 corrected using z<=0.035 published cE recall ({eff_t1_z35 * 100:.2f}%)",
        ),
        _add_poisson_row(
            "t1_spec_corr_rbin",
            "Track1_Gaia_DESI",
            "Track1_Spec_M_V_le_-17.0",
            len(t1_cat),
            ve_t1_rbin,
            vg_t1_base,
            f"Track 1 corrected using r=16.5-18.0 bin recall ({eff_t1_rbin * 100:.2f}%)",
        ),
        _add_poisson_row(
            "t1_strict_1p5rvir_corr",
            "Track1_Gaia_DESI",
            "Track1_Spec_M_V_le_-17.0",
            4,
            ve_t1_strict,
            vg_t1_strict,
            "Track 1 strict 1.5 R_vir sensitivity (N=4 in 7,680 deg2, z<=0.035 recall)",
        ),
    ]
    # Add exact Schmidt 1/V_eff sensitivity note row
    summary_rows.append(
        {
            "estimate_id": "t2_full_schmidt_1_over_veff_post",
            "track": "Track2_Euclid_SPHEREx",
            "ce_box": "Full_Box_-19.5_to_-14.0",
            "estimator": "Schmidt_1_over_Veff_Post",
            "n_or_sum_p": round(float(np.sum(p_t2_5)), 4),
            "v_geom_lonely_mpc3": round(vg_t2_base, 1),
            "v_eff_mpc3": round(float(np.sum(p_t2_5)) / max(schmidt_post, 1e-12), 1),
            "eff_mean": round(
                (float(np.sum(p_t2_5)) / max(schmidt_post, 1e-12)) / max(vg_t2_base, 1.0), 4
            ),
            "phi_mpc3": schmidt_post,
            "phi_ci95_lo_mpc3": np.nan,
            "phi_ci95_hi_mpc3": np.nan,
            "phi_ul95_mpc3": np.nan,
            "notes": (
                "Per-object Schmidt sum(P_i / V_eff(M_V,i)) including faint M_V=-14.10 object"
            ),
        }
    )
    summary_df = pd.DataFrame(summary_rows)
    sum_csv = REC_S10 / "s10d_lonely_ce_space_density_summary.csv"
    summary_df.to_csv(sum_csv, index=False)

    # 3. Comprehensive sensitivity matrix (perturbing one assumption around Track 2 baseline)
    r_2mrs_4500 = sens_2mrs["ratio_true_over_cat_m97_dv4500"].to_numpy(dtype=float)
    sens_cases = [
        (
            "baseline_ord8_strict_tiera_emp_re",
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tiera_dv4500",
            pop_fid,
            re_prior_emp,
            None,
        ),
        (
            "area_ord9_moc_strict_1673deg2",
            a_t2_ord9_strict_s,
            a_t2_ord9_strict_n,
            "f_euclid_strict_tiera_dv4500",
            pop_fid,
            re_prior_emp,
            None,
        ),
        (
            "area_ord8_primary_1739deg2",
            a_t2_ord8_prim * f_south,
            a_t2_ord8_prim * f_north,
            "f_euclid_primary_tiera_dv4500",
            pop_fid,
            re_prior_emp,
            None,
        ),
        (
            "area_ord6_primary_1810deg2",
            a_t2_ord6_prim * f_south,
            a_t2_ord6_prim * f_north,
            "f_euclid_primary_tiera_dv4500",
            pop_fid,
            re_prior_emp,
            None,
        ),
        (
            "iso_tier_ab_ge_300kpc",
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tierab_dv4500",
            pop_fid,
            re_prior_emp,
            None,
        ),
        (
            "iso_dv1000_spec_equivalent",
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tiera_dv1000",
            pop_fid,
            re_prior_emp,
            None,
        ),
        (
            "iso_2mrs_plus_desi_m97_corrected",
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tiera_dv4500",
            pop_fid,
            re_prior_emp,
            r_2mrs_4500,
        ),
        (
            "radius_m32_compact_120pc",
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tiera_dv4500",
            pop_fid,
            re_prior_m32,
            None,
        ),
        (
            "radius_median_250pc",
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tiera_dv4500",
            pop_fid,
            re_prior_mid,
            None,
        ),
        (
            "radius_extended_420pc",
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tiera_dv4500",
            pop_fid,
            re_prior_large,
            None,
        ),
        (
            "pop_100pct_passive",
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tiera_dv4500",
            pop_pas_only,
            re_prior_emp,
            None,
        ),
        (
            "pop_100pct_quenched_psb",
            a_t2_s_base,
            a_t2_n_base,
            "f_euclid_strict_tiera_dv4500",
            pop_psb_only,
            re_prior_emp,
            None,
        ),
    ]
    base_phi_post = float(np.sum(p_t2_5)) / ve_post_m32box
    sens_rows: list[dict[str, Any]] = []
    for cname, as_, an_, fcol, pw, rn, fm in sens_cases:
        ve_po, vg_c = _veff_at_mv(-16.4, as_, an_, fcol, "mean_p_ce_box", pw, rn, fm)
        ve_gs, _ = _veff_at_mv(-16.4, as_, an_, fcol, "f_e2e_gold_silver", pw, rn, fm)
        phi_po = float(np.sum(p_t2_5)) / max(ve_po, 1.0)
        phi_gs = float(len(p_t2_5)) / max(ve_gs, 1.0)
        sens_rows.append(
            {
                "case": cname,
                "area_deg2": round(as_ + an_, 2),
                "v_geom_lonely_mpc3": round(vg_c, 1),
                "v_eff_post_mpc3": round(ve_po, 1),
                "v_eff_gs_mpc3": round(ve_gs, 1),
                "phi_post_mpc3": phi_po,
                "phi_poisson5_mpc3": phi_gs,
                "ratio_vs_baseline": round(phi_po / base_phi_post, 3),
            }
        )
    sens_df = pd.DataFrame(sens_rows)
    sens_csv = REC_S10 / "s10d_space_density_sensitivity_matrix.csv"
    sens_df.to_csv(sens_csv, index=False)

    # 4. Verified Literature Benchmarks Table
    # Comoving volume of SDSS (~8,000 deg^2) at z in [0.002, 0.035]
    v_full_z35 = float(
        4.0
        * math.pi
        * np.trapezoid(
            vol_df["dv_dz_dsr_mpc3"].to_numpy(dtype=float), vol_df["z"].to_numpy(dtype=float)
        )
    )
    v_sdss_z35 = v_full_z35 * (8000.0 / (4.0 * math.pi * DEG2_PER_SR))
    gal_d30 = pd.read_parquet(STORAGE_DIR / "isolation" / "s03_massive_galaxies_d30mpc_v1.parquet")
    phi_massive = len(gal_d30) / ((4.0 / 3.0) * math.pi * (30.0**3))
    phi_gama_8_9p5 = baldry12_smf_integral(8.0, 9.5)
    phi_gama_8p8_9p5 = baldry12_smf_integral(8.8, 9.5)
    s8b = pd.read_csv(RECORDS_DIR / "s08_faint_census" / "s08b_faint_space_density_constraints.csv")
    phi_ucd_ul95 = float(
        s8b.loc[np.isclose(s8b["m_g_abs"], -11.28), "ul95_euclid_premier_d30_mpc3"].iloc[0]
    )

    lit_rows = [
        {
            "benchmark_id": "baldry12_gama_m8_9p5",
            "population": "All local field galaxies (8.0 <= log M* <= 9.5)",
            "phi_mpc3": phi_gama_8_9p5,
            "type": "Completeness-corrected SMF integral",
            "source": "Baldry et al. (2012, MNRAS 421, 621; H0=70 double-Schechter)",
        },
        {
            "benchmark_id": "baldry12_gama_m8p8_9p5",
            "population": "All local field galaxies (8.8 <= log M* <= 9.5, Track 1 mass range)",
            "phi_mpc3": phi_gama_8p8_9p5,
            "type": "Completeness-corrected SMF integral",
            "source": "Baldry et al. (2012, MNRAS 421, 621; H0=70 double-Schechter)",
        },
        {
            "benchmark_id": "local_massive_galaxies_d30",
            "population": "Local massive galaxies (log M* >= 9.5, D <= 30 Mpc)",
            "phi_mpc3": phi_massive,
            "type": "Volume-complete local atlas",
            "source": "Stage 3/8B HECATE+KT17 (N=1,734 in D<=30 Mpc)",
        },
        {
            "benchmark_id": "s8b_lonely_ucd_ul95",
            "population": "Lonely UCDs (M_G = -11.28, D <= 30 Mpc, 95% UL)",
            "phi_mpc3": phi_ucd_ul95,
            "type": "95% Poisson upper limit",
            "source": "Stage 8B Euclid DR1+SPHEREx (E033)",
        },
        {
            "benchmark_id": "chil15_sdss_all_raw",
            "population": "Published all-env cEs (z <= 0.035, N=70 in SDSS ~8,000 deg2)",
            "phi_mpc3": 70.0 / v_sdss_z35,
            "type": "Raw spectroscopic lower bound (clusters+groups+field)",
            "source": "Chilingarian & Zolotukhin (2015, Science 348, 418; s09a benchmark)",
        },
        {
            "benchmark_id": "kim20_sdss_all_raw",
            "population": "Published all-env cEs (z <= 0.035, N=39 in SDSS ~8,000 deg2)",
            "phi_mpc3": 39.0 / v_sdss_z35,
            "type": "Raw spectroscopic lower bound",
            "source": "Kim et al. (2020, ApJ 905, 166; s09a benchmark)",
        },
        {
            "benchmark_id": "chil15_sdss_iso_raw",
            "population": "Published isolated cEs (d_proj >= 500 kpc, z <= 0.035, N=4 in SDSS)",
            "phi_mpc3": 4.0 / v_sdss_z35,
            "type": "Raw spectroscopic lower bound (isolated)",
            "source": "Chilingarian & Zolotukhin (2015, Science 348, 418; s09a benchmark)",
        },
        {
            "benchmark_id": "local_massive_relics_yildirim17",
            "population": "Local massive compact relics (log M* >= 10.5, R_e < 2 kpc)",
            "phi_mpc3": 2.5e-6,
            "type": "Local lower limit (HETMGS)",
            "source": "Yildirim et al. (2017, MNRAS 468, 4216) / Ferre-Mateu et al. (2017)",
        },
    ]
    lit_df = pd.DataFrame(lit_rows)
    lit_csv = REC_S10 / "s10d_literature_benchmarks.csv"
    lit_df.to_csv(lit_csv, index=False)

    fig_path = make_fig04(mv_df, summary_df, lit_df)

    print("\n=== STAGE 10D LONELY cE SPACE-DENSITY SUMMARY ===")
    disp_cols = [
        "estimate_id",
        "estimator",
        "n_or_sum_p",
        "v_eff_mpc3",
        "eff_mean",
        "phi_mpc3",
        "phi_ci95_lo_mpc3",
        "phi_ci95_hi_mpc3",
    ]
    print(summary_df[disp_cols].to_string(index=False))
    print("\n=== STAGE 10D SENSITIVITY MATRIX (TRACK 2 BASELINE) ===")
    print(sens_df.to_string(index=False))
    print("\n=== VERIFIED LITERATURE BENCHMARKS ===")
    print(lit_df[["benchmark_id", "population", "phi_mpc3", "type"]].to_string(index=False))

    # Print key physical ratios for the scientific synthesis!
    phi_t2_po = float(
        summary_df.loc[summary_df["estimate_id"] == "t2_full_post_5", "phi_mpc3"].iloc[0]
    )
    phi_t2_pp = float(
        summary_df.loc[summary_df["estimate_id"] == "t2_lum_pas_psb_post_2", "phi_mpc3"].iloc[0]
    )
    phi_t2_17 = float(
        summary_df.loc[summary_df["estimate_id"] == "t2_lum_mv17_post_1", "phi_mpc3"].iloc[0]
    )
    phi_t1_z35 = float(
        summary_df.loc[summary_df["estimate_id"] == "t1_spec_corr_z35", "phi_mpc3"].iloc[0]
    )
    phi_t1_rbin = float(
        summary_df.loc[summary_df["estimate_id"] == "t1_spec_corr_rbin", "phi_mpc3"].iloc[0]
    )
    print("\n=== KEY ASTROPHYSICAL RATIOS ===")
    print(
        f"Track 2 Full Box (Post) / GAMA 10^(8-9.5) Msun  = {phi_t2_po / phi_gama_8_9p5 * 100:.3f}%"
    )
    print(
        f"Track 2 Pas+PSB / GAMA 10^(8-9.5) Msun          = {phi_t2_pp / phi_gama_8_9p5 * 100:.3f}%"
    )
    print(f"Track 2 (M_V<=-17) / Track 1 (z<=0.035 recall)  = {phi_t2_17 / phi_t1_z35:.2f}x")
    print(f"Track 2 (M_V<=-17) / Track 1 (r-bin recall)     = {phi_t2_17 / phi_t1_rbin:.2f}x")
    print(
        f"Track 1 (z<=0.035) / GAMA 10^(8.8-9.5) Msun  = {phi_t1_z35 / phi_gama_8p8_9p5 * 100:.3f}%"
    )

    record_outputs(
        outputs=[sum_csv, sens_csv, mv_csv, lit_csv, fig_path],
        inputs=[
            CFG_PATH,
            AREAS_CSV,
            VOL_CSV,
            SENS_2MRS_CSV,
            T2_CUTS_CSV,
            T2_MOCK_CSV,
            CE_PRIOR_CSV,
            T1_SUM_CSV,
            T1_BINS_CSV,
            FINAL_CE_CSV,
            T2_ALL20_CSV,
        ],
    )


if __name__ == "__main__":
    main()
