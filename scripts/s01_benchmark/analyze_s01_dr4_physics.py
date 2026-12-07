"""Stage 1C: Quantitative Gaia DR4 + Legacy/WISE physics audit and publication figures.

Reads `s01_dr4_benchmark_master_v1.parquet` and `s01_dr4_locus_stars_v1.parquet`,
computes feature-by-cohort coverage, medians, IQRs, and ROC AUCs, and generates three
300 dpi LaTeX + Crameri PNG figures with strict >= 9.0 pt font-floor verification.
"""

from __future__ import annotations

import json
import logging

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

from bubbletea_dr4.config import BENCHMARK_STORAGE_DIR, FIGURES_DIR, RECORDS_DIR
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    CRAMERI_MAPS,
    PALETTE,
    add_panel_label,
    open_marker_kwargs,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

AUDIT_FEATURES = [
    ("astrometric_gof_al", "DR4 GoF AL ($z_R$)"),
    ("astrometric_excess_noise", "DR4 AEN ($\\epsilon_R$, mas)"),
    ("ruwe", "DR4 RUWE"),
    ("flux_excess_delta", "DR4 $\\Delta E^*$"),
    ("flux_excess_z", "DR4 $Z_E$"),
    ("ipd_frac_high_gof", "DR4 IPD high-GoF (\\%)"),
    ("ipd_gof_harmonic_amplitude", "DR4 IPD harmonic amp."),
    ("ipd_frac_multi_peak", "DR4 IPD multi-peak (\\%)"),
    ("ipd_frac_odd_win", "DR4 IPD odd-win (\\%)"),
    ("sea_power_ratio", "SEAPipe power ratio"),
    ("sea_power_fraction", "SEAPipe power frac."),
    ("phot_g_corr_ipd", "Spurious $|r(G,\\mathrm{IPD})|$"),
    ("phot_g_corr_exf", "Spurious $|r(G,\\mathrm{ExF})|$"),
    ("phot_g_scanangle_ampl2", "Phot. $2\\psi$ amp."),
    ("astro_scanangle_ampl3", "Astro. $3\\psi$ amp."),
    ("abs_parallax_sig", "$|\\varpi_{\\mathrm{corr}}|/\\sigma_\\varpi$"),
    ("pm_zero_sig", "2D PM zero-sig $S_\\mu$"),
    ("astro_zero_sig", "Max astro zero-sig"),
    ("classprob_dsc_combmod_galaxy", "DSC $P(\\mathrm{galaxy})$"),
    ("ls_shape_r", "Legacy $R_{\\mathrm{shape}}$ ($''$)"),
    ("ls_sersic", "Legacy Sersic $n$"),
    ("ls_g_minus_r", "Legacy $(g-r)_0$"),
    ("ls_r_minus_z", "Legacy $(r-z)_0$"),
    ("ls_g_minus_z", "Legacy $(g-z)_0$"),
    ("ls_z_minus_w1_ab", "Legacy $(z-W1)_{\\mathrm{AB}}$"),
    ("ls_w1_minus_w2_vega", "unWISE $(W1-W2)_{\\mathrm{Vega}}$"),
]


def _roc_auc_mann_whitney(pos: np.ndarray, neg: np.ndarray) -> float:
    """Compute exact Mann-Whitney U ROC AUC = P(pos > neg) + 0.5 P(pos == neg)."""
    if len(pos) < 5 or len(neg) < 5:
        return float("nan")
    all_vals = np.concatenate([pos, neg])
    order = np.argsort(all_vals, kind="mergesort")
    ranks = np.empty(len(all_vals), dtype=np.float64)
    sorted_vals = all_vals[order]
    # Average ranks for ties
    i = 0
    n = len(sorted_vals)
    while i < n:
        j = i + 1
        while j < n and sorted_vals[j] == sorted_vals[i]:
            j += 1
        avg_rank = 0.5 * (i + j - 1) + 1.0
        ranks[order[i:j]] = avg_rank
        i = j
    n_pos = len(pos)
    n_neg = len(neg)
    u_pos = float(np.sum(ranks[:n_pos]) - n_pos * (n_pos + 1) / 2.0)
    return u_pos / (n_pos * n_neg)


def _feature_array(df: pd.DataFrame, col: str) -> np.ndarray:
    vals = pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=np.float64, na_value=np.nan)
    if col in {"phot_g_corr_ipd", "phot_g_corr_exf"}:
        vals = np.abs(vals)
    return vals


def compute_separation_table(master: pd.DataFrame) -> pd.DataFrame:
    """Compute per-feature coverage, quantiles, and ROC AUC vs each control cohort."""
    ucd = master[master["cohort"] == "confirmed_ucd"]
    cohorts = {
        "desi_star": master[master["cohort"] == "desi_star"],
        "gaia_dr4_nss": master[master["cohort"] == "gaia_dr4_nss"],
        "desi_qso": master[master["cohort"] == "desi_qso"],
        "desi_galaxy_compact": master[master["is_compact_galaxy"].fillna(False)],
        "desi_galaxy_all": master[master["cohort"] == "desi_galaxy"],
    }
    rows: list[dict[str, object]] = []
    for col, _ in AUDIT_FEATURES:
        if col not in master.columns:
            continue
        u_vals = _feature_array(ucd, col)
        u_fin = u_vals[np.isfinite(u_vals)]
        u_cov = float(len(u_fin) / max(len(ucd), 1))
        u_med = float(np.median(u_fin)) if len(u_fin) else np.nan
        u_q25, u_q75 = np.percentile(u_fin, [25, 75]) if len(u_fin) else (np.nan, np.nan)
        for cname, cdf in cohorts.items():
            c_vals = _feature_array(cdf, col)
            c_fin = c_vals[np.isfinite(c_vals)]
            c_cov = float(len(c_fin) / max(len(cdf), 1))
            c_med = float(np.median(c_fin)) if len(c_fin) else np.nan
            auc_raw = _roc_auc_mann_whitney(u_fin, c_fin)
            auc_disp = max(auc_raw, 1.0 - auc_raw) if np.isfinite(auc_raw) else np.nan
            direction = "higher" if (np.isfinite(auc_raw) and auc_raw >= 0.5) else "lower"
            rows.append(
                {
                    "feature": col,
                    "control_cohort": cname,
                    "ucd_n_finite": int(len(u_fin)),
                    "ucd_coverage": round(u_cov, 4),
                    "ucd_median": u_med,
                    "ucd_q25": float(u_q25),
                    "ucd_q75": float(u_q75),
                    "ctrl_n_finite": int(len(c_fin)),
                    "ctrl_coverage": round(c_cov, 4),
                    "ctrl_median": c_med,
                    "auc_raw": round(auc_raw, 4) if np.isfinite(auc_raw) else np.nan,
                    "auc_display": round(auc_disp, 4) if np.isfinite(auc_disp) else np.nan,
                    "ucd_direction": direction,
                }
            )
    return pd.DataFrame(rows)


def make_fig01_flux_excess_locus(
    stars_cal: pd.DataFrame,
    locus: dict,
    master: pd.DataFrame,
) -> dict[str, object]:
    """Generate Fig 1: DR4 empirical stellar flux-excess locus and calibrated Delta E* vs G."""
    use_paper_style(dpi=300)
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN, 3.25))
    plt.subplots_adjust(wspace=0.28)

    # Panel (a): 50k clean DR4 stars 2D density + median locus + confirmed UCDs
    ax = axes[0]
    x_s = pd.to_numeric(stars_cal["bp_rp_v35"], errors="coerce").to_numpy()
    y_s = pd.to_numeric(stars_cal["flux_excess_bp_rp_g"], errors="coerce").to_numpy()
    ok = (
        np.isfinite(x_s) & np.isfinite(y_s) & (x_s > -0.4) & (x_s < 3.6) & (y_s > 0.9) & (y_s < 4.5)
    )
    hb = ax.hist2d(
        x_s[ok],
        y_s[ok],
        bins=[70, 70],
        range=[[-0.3, 3.4], [1.0, 4.2]],
        cmap=CRAMERI_MAPS["seq_density"],
        norm=LogNorm(vmin=1),
        zorder=1,
    )
    cbar = fig.colorbar(hb[3], ax=ax, pad=0.02, aspect=26)
    cbar.set_label(r"Clean DR4 stars / bin", fontsize=9.2)
    cbar.ax.tick_params(labelsize=9.0)

    cx = np.asarray(locus["color_centers"])
    cm = np.asarray(locus["median_flux_excess"])
    cs = np.asarray(locus["mad_sigma_flux_excess"])
    ax.plot(cx, cm, color="black", lw=1.6, label=r"DR4 stellar median", zorder=4)
    ax.plot(
        cx,
        cm + 3.0 * cs,
        color="black",
        ls="--",
        lw=1.0,
        label=r"$+3\sigma_{\mathrm{MAD}}$",
        zorder=4,
    )

    ucd = master[master["cohort"] == "confirmed_ucd"]
    ax.plot(
        ucd["bp_rp_v35"],
        ucd["flux_excess_bp_rp_g"],
        ls="none",
        **open_marker_kwargs("vermilion", marker="o", markersize=3.8, fill_blend=0.25, zorder=6),
        label=rf"Confirmed UCDs ($N={int(ucd['flux_excess_bp_rp_g'].notna().sum())}$)",
    )
    ax.set_xlim(-0.3, 3.4)
    ax.set_ylim(1.0, 4.2)
    ax.set_xlabel(r"Gaia DR4 $(G_{\mathrm{BP}} - G_{\mathrm{RP}})_{\mathrm{v3.5}}$ (mag)")
    ax.set_ylabel(r"$(F_{\mathrm{BP}} + F_{\mathrm{RP}}) / F_G$")
    ax.legend(
        loc="upper right",
        fontsize=9.0,
        frameon=True,
        facecolor="white",
        framealpha=0.88,
        edgecolor="none",
    )
    add_panel_label(ax, "(a)", loc="lower right")

    # Panel (b): Calibrated Delta E* vs G magnitude across cohorts
    ax = axes[1]
    styles = [
        ("desi_star", "DESI stars", "grey", ".", 3.2, 0.35, 2),
        ("desi_qso", "DESI QSOs", "teal", "^", 3.4, 0.45, 3),
        ("desi_galaxy_compact", "Compact $z>0.01$ gal.", "magenta", "s", 3.3, 0.40, 4),
        ("confirmed_ucd", "Confirmed UCDs", "vermilion", "o", 4.2, 0.90, 6),
    ]
    for key, lbl, col, mk, ms, alpha, zo in styles:
        sub = (
            master[master["is_compact_galaxy"].fillna(False)]
            if key == "desi_galaxy_compact"
            else master[master["cohort"] == key]
        )
        gx = pd.to_numeric(sub["g_mag_v35"], errors="coerce")
        dy = pd.to_numeric(sub["flux_excess_delta"], errors="coerce")
        m = np.isfinite(gx) & np.isfinite(dy)
        if key == "confirmed_ucd":
            ax.plot(
                gx[m],
                np.clip(dy[m], -0.45, 4.9),
                ls="none",
                **open_marker_kwargs(col, marker=mk, markersize=ms, fill_blend=0.25, zorder=zo),
                label=lbl,
            )
        else:
            ax.scatter(
                gx[m],
                np.clip(dy[m], -0.45, 4.9),
                s=ms**2,
                marker=mk,
                color=PALETTE[col],
                alpha=alpha,
                edgecolors="none",
                label=lbl,
                zorder=zo,
                rasterized=True,
            )
    ax.axhline(0.0, color="black", ls=":", lw=0.9, zorder=1)
    ax.set_xlim(14.5, 21.6)
    ax.set_ylim(-0.5, 5.0)
    ax.set_xlabel(r"Gaia DR4 $G_{\mathrm{v3.5}}$ (mag)")
    ax.set_ylabel(r"Calibrated flux excess $\Delta E^*$")
    ax.legend(
        loc="upper left",
        fontsize=9.0,
        markerscale=1.2,
        frameon=True,
        facecolor="white",
        framealpha=0.88,
        edgecolor="none",
    )
    add_panel_label(ax, "(b)", loc="lower left")

    out_png = FIGURES_DIR / "s01_benchmark" / "fig01_dr4_flux_excess_locus.png"
    return save_png(fig, out_png, dpi=300)


def make_fig02_dr4_new_indicators(master: pd.DataFrame) -> dict[str, object]:
    """Generate Fig 2: 2x2 audit of Gaia DR4 astrometry, SEAPipe/IPD, spurious signal & motion."""
    use_paper_style(dpi=300)
    fig, axes = plt.subplots(2, 2, figsize=(AA_DOUBLE_COL_IN, 6.2))
    plt.subplots_adjust(wspace=0.42, hspace=0.33, top=0.90)

    cohorts_plot = [
        ("desi_star", "DESI stars", "grey", ".", 3.0, 0.30, 2),
        ("gaia_dr4_nss", "DR4 NSS", "ochre", "d", 3.0, 0.35, 3),
        ("desi_qso", "DESI QSOs", "teal", "^", 3.2, 0.45, 4),
        ("desi_galaxy_compact", "Compact gal.", "magenta", "s", 3.2, 0.35, 5),
        ("confirmed_ucd", "Conf. UCDs", "vermilion", "o", 4.0, 0.90, 7),
    ]

    def _subset(key: str) -> pd.DataFrame:
        if key == "desi_galaxy_compact":
            return master[master["is_compact_galaxy"].fillna(False)]
        return master[master["cohort"] == key]

    # (a) astrometric_gof_al vs astrometric_excess_noise
    ax = axes[0, 0]
    for key, lbl, col, mk, ms, alpha, zo in cohorts_plot:
        sub = _subset(key)
        x = np.clip(pd.to_numeric(sub["astrometric_gof_al"], errors="coerce"), -4.0, 250.0)
        y = np.clip(pd.to_numeric(sub["astrometric_excess_noise"], errors="coerce"), 0.0, 40.0)
        m = np.isfinite(x) & np.isfinite(y)
        if key == "confirmed_ucd":
            ax.plot(
                np.log1p(np.maximum(x[m], 0.0)),
                np.log1p(y[m]),
                ls="none",
                **open_marker_kwargs(col, marker=mk, markersize=ms, fill_blend=0.25, zorder=zo),
                label=lbl,
            )
        else:
            ax.scatter(
                np.log1p(np.maximum(x[m], 0.0)),
                np.log1p(y[m]),
                s=ms**2,
                marker=mk,
                color=PALETTE[col],
                alpha=alpha,
                edgecolors="none",
                label=lbl,
                zorder=zo,
                rasterized=True,
            )
    ax.axvline(np.log1p(3.0), color="black", ls="--", lw=0.9)
    ax.set_xlabel(r"$\ln(1 + \max(0, z_R))$ [DR4 $\texttt{astrometric\_gof\_al}$]")
    ax.set_ylabel(r"$\ln(1 + \epsilon_R/\mathrm{mas})$ [DR4 AEN]")
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.52, 0.99),
        ncol=5,
        fontsize=9.0,
        frameon=False,
        markerscale=1.3,
        handletextpad=0.3,
        columnspacing=0.9,
    )
    add_panel_label(ax, "(a)", loc="lower right")

    # (b) Fraction triggering key new DR4 indicators across cohorts
    ax = axes[0, 1]
    flags = [
        (r"$z_R > 3$", lambda d: pd.to_numeric(d["astrometric_gof_al"], errors="coerce") > 3.0),
        (
            r"$\Delta E^* > 0.3$",
            lambda d: pd.to_numeric(d["flux_excess_delta"], errors="coerce") > 0.3,
        ),
        (r"SEAPipe ext.", lambda d: d["sea_env_flag"].isin([2, 3])),
        (
            r"IPD hi-GoF",
            lambda d: pd.to_numeric(d["ipd_frac_high_gof"], errors="coerce") > 0,
        ),
        (r"Gal. cand.", lambda d: d["in_galaxy_candidates"].fillna(False)),
        (r"DR4 NSS", lambda d: d["is_nss_any"].fillna(False)),
    ]
    y_idx = np.arange(len(flags))
    bar_h = 0.15
    bar_cohorts = [
        ("confirmed_ucd", "Conf. UCDs", "vermilion", -2),
        ("desi_galaxy_compact", "Compact gal.", "magenta", -1),
        ("desi_qso", "DESI QSOs", "teal", 0),
        ("gaia_dr4_nss", "DR4 NSS", "ochre", 1),
        ("desi_star", "DESI stars", "grey", 2),
    ]
    for key, lbl, col, offset in bar_cohorts:
        sub = _subset(key)
        fracs = [100.0 * float(fn(sub).mean()) if len(sub) else 0.0 for _, fn in flags]
        ax.barh(
            y_idx + offset * bar_h, fracs, height=bar_h, color=PALETTE[col], label=lbl, alpha=0.88
        )
    ax.set_yticks(y_idx)
    ax.set_yticklabels([f[0] for f in flags], fontsize=9.0)
    ax.set_xlim(0, 108)
    ax.set_xlabel(r"Cohort fraction (\%)")
    add_panel_label(ax, "(b)", loc="lower right")

    # (c) New DR4 spurious_signal |phot_g_corr_exf| vs GoF AL
    ax = axes[1, 0]
    for key, lbl, col, mk, ms, alpha, zo in cohorts_plot:
        if key == "gaia_dr4_nss":
            continue
        sub = _subset(key)
        x = np.log1p(np.maximum(pd.to_numeric(sub["astrometric_gof_al"], errors="coerce"), 0.0))
        y = np.abs(pd.to_numeric(sub["phot_g_corr_exf"], errors="coerce"))
        m = np.isfinite(x) & np.isfinite(y)
        if key == "confirmed_ucd":
            ax.plot(
                x[m],
                y[m],
                ls="none",
                **open_marker_kwargs(col, marker=mk, markersize=ms, fill_blend=0.25, zorder=zo),
                label=lbl,
            )
        else:
            ax.scatter(
                x[m],
                y[m],
                s=ms**2,
                marker=mk,
                color=PALETTE[col],
                alpha=alpha,
                edgecolors="none",
                zorder=zo,
                rasterized=True,
            )
    ax.set_xlim(-0.1, 5.6)
    ax.set_ylim(-0.02, 1.04)
    ax.set_xlabel(r"$\ln(1 + \max(0, z_R))$ [DR4 $\texttt{astrometric\_gof\_al}$]")
    ax.set_ylabel(r"$|\texttt{phot\_g\_corr\_exf}|$ [scan-angle]")
    add_panel_label(ax, "(c)", loc="upper left")

    # (d) Astrometric zero-significance vs GoF AL (spurious extended-source motion regime)
    ax = axes[1, 1]
    for key, _lbl, col, mk, ms, alpha, zo in cohorts_plot:
        sub = _subset(key)
        x = np.log1p(np.maximum(pd.to_numeric(sub["astrometric_gof_al"], errors="coerce"), 0.0))
        y = np.log1p(np.clip(pd.to_numeric(sub["astro_zero_sig"], errors="coerce"), 0.0, 500.0))
        m = np.isfinite(x) & np.isfinite(y)
        if key == "confirmed_ucd":
            ax.plot(
                x[m],
                y[m],
                ls="none",
                **open_marker_kwargs(col, marker=mk, markersize=ms, fill_blend=0.25, zorder=zo),
            )
        else:
            ax.scatter(
                x[m],
                y[m],
                s=ms**2,
                marker=mk,
                color=PALETTE[col],
                alpha=alpha,
                edgecolors="none",
                zorder=zo,
                rasterized=True,
            )
    ax.axhline(np.log1p(3.0), color="black", ls="--", lw=0.9, label=r"$3\sigma$")
    ax.axhline(np.log1p(5.0), color="black", ls=":", lw=0.9, label=r"$5\sigma$")
    ax.set_xlim(-0.1, 5.6)
    ax.set_ylim(-0.1, 6.4)
    ax.set_xlabel(r"$\ln(1 + \max(0, z_R))$ [DR4 $\texttt{astrometric\_gof\_al}$]")
    ax.set_ylabel(r"$\ln(1 + S_{\mathrm{astro}})$ [6p sources]")
    ax.legend(loc="upper right", fontsize=9.0)
    add_panel_label(ax, "(d)", loc="lower right")

    out_png = FIGURES_DIR / "s01_benchmark" / "fig02_dr4_new_extension_indicators.png"
    return save_png(fig, out_png, dpi=300)


def make_fig03_legacy_wise_and_size(master: pd.DataFrame) -> dict[str, object]:
    """Generate Fig 3: Legacy DR10.1 + unWISE optical-IR separation and UCD angular-size physics."""
    use_paper_style(dpi=300)
    fig, axes = plt.subplots(2, 2, figsize=(AA_DOUBLE_COL_IN, 5.7))
    plt.subplots_adjust(wspace=0.30, hspace=0.32)

    cohorts_plot = [
        ("desi_star", "DESI stars", "grey", ".", 3.0, 0.30, 2),
        ("desi_qso", "DESI QSOs", "teal", "^", 3.2, 0.45, 3),
        ("desi_galaxy_compact", "Compact $z>0.01$ gal.", "magenta", "s", 3.2, 0.35, 4),
        ("confirmed_ucd", "Confirmed UCDs", "vermilion", "o", 4.1, 0.90, 6),
    ]

    def _subset(key: str) -> pd.DataFrame:
        if key == "desi_galaxy_compact":
            return master[master["is_compact_galaxy"].fillna(False)]
        return master[master["cohort"] == key]

    # (a) Optical-NIR (g-z)_0 vs (z-W1)_AB
    ax = axes[0, 0]
    for key, lbl, col, mk, ms, alpha, zo in cohorts_plot:
        sub = _subset(key)
        x = pd.to_numeric(sub["ls_g_minus_z"], errors="coerce")
        y = pd.to_numeric(sub["ls_z_minus_w1_ab"], errors="coerce")
        m = np.isfinite(x) & np.isfinite(y)
        if key == "confirmed_ucd":
            ax.plot(
                x[m],
                y[m],
                ls="none",
                **open_marker_kwargs(col, marker=mk, markersize=ms, fill_blend=0.25, zorder=zo),
                label=lbl,
            )
        else:
            ax.scatter(
                x[m],
                y[m],
                s=ms**2,
                marker=mk,
                color=PALETTE[col],
                alpha=alpha,
                edgecolors="none",
                label=lbl,
                zorder=zo,
                rasterized=True,
            )
    ax.set_xlim(-0.2, 3.6)
    ax.set_ylim(-2.5, 3.0)
    ax.set_xlabel(r"Legacy $(g - z)_0$ (AB mag)")
    ax.set_ylabel(r"Legacy/unWISE $(z - W1)_0$ (AB mag)")
    ax.legend(
        loc="lower right",
        fontsize=9.0,
        markerscale=1.2,
        frameon=True,
        facecolor="white",
        framealpha=0.88,
        edgecolor="none",
    )
    add_panel_label(ax, "(a)", loc="upper right")

    # (b) unWISE W1-W2 (Vega) vs Legacy (g-r)_0
    ax = axes[0, 1]
    for key, _lbl, col, mk, ms, alpha, zo in cohorts_plot:
        sub = _subset(key)
        x = pd.to_numeric(sub["ls_g_minus_r"], errors="coerce")
        y = pd.to_numeric(sub["ls_w1_minus_w2_vega"], errors="coerce")
        m = np.isfinite(x) & np.isfinite(y)
        if key == "confirmed_ucd":
            ax.plot(
                x[m],
                y[m],
                ls="none",
                **open_marker_kwargs(col, marker=mk, markersize=ms, fill_blend=0.25, zorder=zo),
            )
        else:
            ax.scatter(
                x[m],
                y[m],
                s=ms**2,
                marker=mk,
                color=PALETTE[col],
                alpha=alpha,
                edgecolors="none",
                zorder=zo,
                rasterized=True,
            )
    ax.axhline(0.5, color="black", ls="--", lw=0.9, label=r"AGN cut $W1-W2=0.5$")
    ax.set_xlim(-0.2, 1.9)
    ax.set_ylim(-1.0, 2.2)
    ax.set_xlabel(r"Legacy $(g - r)_0$ (AB mag)")
    ax.set_ylabel(r"unWISE $(W1 - W2)_{\mathrm{Vega}}$ (mag)")
    ax.legend(loc="upper right", fontsize=9.0)
    add_panel_label(ax, "(b)", loc="lower right")

    # (c) Legacy Tractor SHAPE_R distribution: confirmed UCDs vs DESI galaxies
    ax = axes[1, 0]
    for key, lbl, col, ls in [
        ("confirmed_ucd", "Confirmed UCDs", "vermilion", "-"),
        ("desi_galaxy", "All DESI $z>0.01$ gal.", "magenta", "--"),
        ("desi_star", "DESI stars", "grey", ":"),
    ]:
        sub = master[master["cohort"] == key]
        sr = pd.to_numeric(sub["ls_shape_r"], errors="coerce").fillna(0.0)
        sr = np.clip(sr[sub["ls_sep_arcsec"].notna()], 0.0, 5.0)
        ax.hist(
            sr,
            bins=25,
            range=(0.0, 5.0),
            density=True,
            histtype="step",
            lw=1.6,
            ls=ls,
            color=PALETTE[col],
            label=lbl,
        )
    ax.set_xlabel(r"Legacy Tractor $\texttt{SHAPE\_R}$ ($''$; $\texttt{PSF}=0$)")
    ax.set_ylabel(r"Probability density")
    ax.legend(loc="upper right", fontsize=9.0)
    add_panel_label(ax, "(c)", loc="lower right")

    # (d) Physical angular size theta_e vs Gaia DR4 GoF AL for confirmed UCDs
    ax = axes[1, 1]
    ucd = master[master["cohort"] == "confirmed_ucd"]
    th = pd.to_numeric(ucd["re_arcsec"], errors="coerce")
    gof = pd.to_numeric(ucd["astrometric_gof_al"], errors="coerce")
    gmag = pd.to_numeric(ucd["g_mag_v35"], errors="coerce")
    m = np.isfinite(th) & (th > 0) & np.isfinite(gof) & np.isfinite(gmag)
    sc = ax.scatter(
        th[m],
        np.maximum(gof[m], 0.1),
        c=gmag[m],
        cmap=CRAMERI_MAPS["seq_intensity_r"],
        s=26,
        edgecolors="black",
        linewidths=0.4,
        vmin=17.5,
        vmax=21.5,
        zorder=5,
    )
    cbar = fig.colorbar(sc, ax=ax, pad=0.02, aspect=26)
    cbar.set_label(r"Gaia DR4 $G_{\mathrm{v3.5}}$", fontsize=9.2)
    cbar.ax.tick_params(labelsize=9.0)
    ax.axvline(0.18, color="black", ls="--", lw=0.9, label=r"Gaia AL PSF ($0.18''$)")
    ax.axhline(3.0, color="0.35", ls=":", lw=0.9)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([0.15, 0.20, 0.30, 0.40, 0.50])
    ax.set_xticklabels(["0.15", "0.20", "0.30", "0.40", "0.50"])
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel(r"Published UCD half-light radius $\theta_e$ ($''$)")
    ax.set_ylabel(r"Gaia DR4 $\texttt{astrometric\_gof\_al}$ ($z_R$)")
    ax.legend(loc="lower right", fontsize=9.0)
    add_panel_label(ax, "(d)", loc="upper left")

    out_png = FIGURES_DIR / "s01_benchmark" / "fig03_legacy_wise_and_size_physics.png"
    return save_png(fig, out_png, dpi=300)


def deduplicate_master_by_source_id(master: pd.DataFrame) -> pd.DataFrame:
    """Enforce strictly one physical Gaia DR4 source per cohort (preferring smallest sep)."""
    parts: list[pd.DataFrame] = []
    for cohort, grp in master.groupby("cohort", sort=False):
        if cohort == "confirmed_ucd":
            # Coalesce re_pc, re_arcsec, distance_mpc across merged literature duplicates
            g = grp.sort_values("dr4_sep_arcsec", na_position="last").copy()
            re_pc_map = g.groupby("source_id")["re_pc"].median()
            re_arc_map = g.groupby("source_id")["re_arcsec"].median()
            dist_map = g.groupby("source_id")["distance_mpc"].median()
            g = g.drop_duplicates(subset=["source_id"], keep="first").copy()
            g["re_pc"] = g["source_id"].map(re_pc_map)
            g["re_arcsec"] = g["source_id"].map(re_arc_map)
            g["distance_mpc"] = g["source_id"].map(dist_map)
            # Keep clean counterpart matches <= 1.0 arcsec
            g = g[pd.to_numeric(g["dr4_sep_arcsec"], errors="coerce") <= 1.0].copy()
            parts.append(g)
        else:
            parts.append(grp.drop_duplicates(subset=["source_id"], keep="first"))
    return pd.concat(parts, ignore_index=True)


def main() -> None:
    master_path = BENCHMARK_STORAGE_DIR / "s01_dr4_benchmark_master_v1.parquet"
    stars_path = BENCHMARK_STORAGE_DIR / "s01_dr4_locus_stars_v1.parquet"
    locus_path = RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json"

    raw_master = pd.read_parquet(master_path)
    master = deduplicate_master_by_source_id(raw_master)
    dedup_path = BENCHMARK_STORAGE_DIR / "s01_dr4_benchmark_unique_v1.parquet"
    master.to_parquet(dedup_path, index=False)
    logger.info(
        'Deduplicated benchmark by unique source_id (UCD sep <= 1.0"): %s',
        master["cohort"].value_counts().to_dict(),
    )
    stars_cal = pd.read_parquet(stars_path)
    locus = json.loads(locus_path.read_text(encoding="utf-8"))

    sep_df = compute_separation_table(master)
    sep_csv = RECORDS_DIR / "s01_benchmark" / "s01_dr4_feature_separation.csv"
    sep_df.to_csv(sep_csv, index=False)

    f1 = make_fig01_flux_excess_locus(stars_cal, locus, master)
    f2 = make_fig02_dr4_new_indicators(master)
    f3 = make_fig03_legacy_wise_and_size(master)

    record_outputs(
        outputs=[
            dedup_path,
            sep_csv,
            FIGURES_DIR / "s01_benchmark" / "fig01_dr4_flux_excess_locus.png",
            FIGURES_DIR / "s01_benchmark" / "fig02_dr4_new_extension_indicators.png",
            FIGURES_DIR / "s01_benchmark" / "fig03_legacy_wise_and_size_physics.png",
        ],
        inputs=[master_path, stars_path, locus_path],
    )
    logger.info("Stage 1C figures generated: %s", [f1["png_path"], f2["png_path"], f3["png_path"]])

    # Print top discriminating features per cohort
    for cname in ("desi_star", "gaia_dr4_nss", "desi_qso", "desi_galaxy_compact"):
        top = (
            sep_df[sep_df["control_cohort"] == cname]
            .sort_values("auc_display", ascending=False)
            .head(8)[
                [
                    "feature",
                    "auc_display",
                    "ucd_direction",
                    "ucd_coverage",
                    "ucd_median",
                    "ctrl_median",
                ]
            ]
        )
        logger.info(
            "\n=== Top DR4 + Legacy features: UCD vs %s ===\n%s", cname, top.to_string(index=False)
        )


if __name__ == "__main__":
    main()
