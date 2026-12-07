"""Stage 2A: First-principles selector ablation (Options A–D) on the Stage 1 DR4 benchmark.

Evaluates nested physical selector configurations defined in
``config/runs/s02_selector/selector_v1.yaml`` against the deduplicated Stage 1 benchmark
(285 unique spectroscopically confirmed Gaia DR4 UCDs vs. DESI stars, DR4 NSS, DESI QSOs,
and DESI z > 0.01 galaxies).

Outputs:
- ``records/s02_selector/s02_ablation_summary.csv``
- ``records/s02_selector/s02_layer_attrition.csv``
- ``records/s02_selector/s02_recall_stratified.csv``
- ``figures/s02_selector/fig01_selector_ablation_tradeoff.png``
- ``figures/s02_selector/fig02_ucd_recall_physics.png``
"""

from __future__ import annotations

import logging

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from bubbletea_dr4.config import (
    BENCHMARK_STORAGE_DIR,
    CONFIG_DIR,
    FIGURES_DIR,
    RECORDS_DIR,
)
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    add_panel_label,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.selector import evaluate_selector_layers, load_selector_config

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)


def _wilson_ci(k: int, n: int, z: float = 1.0) -> tuple[float, float, float]:
    """Compute binomial proportion and Wilson 1-sigma (68%) asymmetric error bar."""
    if n <= 0:
        return np.nan, np.nan, np.nan
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return p, max(0.0, center - half), min(1.0, center + half)


def compute_ablation_tables(
    master: pd.DataFrame,
    flags: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Compute option-level ablation, layer-by-layer attrition, and stratified UCD recall."""
    df = pd.concat([master.reset_index(drop=True), flags.reset_index(drop=True)], axis=1)

    cohorts: list[tuple[str, pd.Series]] = [
        ("confirmed_ucd_all", df["cohort"] == "confirmed_ucd"),
        (
            "confirmed_ucd_legacy_cov",
            (df["cohort"] == "confirmed_ucd") & df["ls_sep_arcsec"].notna(),
        ),
        ("desi_star", df["cohort"] == "desi_star"),
        ("gaia_dr4_nss", df["cohort"] == "gaia_dr4_nss"),
        ("desi_qso", df["cohort"] == "desi_qso"),
        ("desi_galaxy_compact", df["is_compact_galaxy"].fillna(False)),
        ("desi_galaxy_all", df["cohort"] == "desi_galaxy"),
    ]

    options = [
        ("option_a", "Option A (DR4 core + NSS)", "pass_option_a"),
        ("option_b", "Option B (+ SEAPipe corr.)", "pass_option_b"),
        ("option_b_strict", "Option B-strict (SEAPipe req.)", "pass_option_b_strict"),
        ("option_c", "Option C (+ spurious_signal)", "pass_option_c"),
        ("option_d", "Option D (+ Legacy/unWISE)", "pass_option_d"),
    ]

    ablation_rows: list[dict[str, object]] = []
    for opt_key, opt_label, col in options:
        row: dict[str, object] = {"option": opt_key, "label": opt_label}
        for cname, cmask in cohorts:
            n_tot = int(cmask.sum())
            n_pass = int((cmask & df[col]).sum())
            row[f"{cname}_n_pass"] = n_pass
            row[f"{cname}_n_total"] = n_tot
            row[f"{cname}_rate"] = n_pass / n_tot if n_tot > 0 else np.nan
        ablation_rows.append(row)
    ablation_df = pd.DataFrame(ablation_rows)

    # Sequential attrition along the Option D chain
    chain: list[tuple[str, str, pd.Series]] = [
        ("S0_all", "All benchmark sources", pd.Series(True, index=df.index)),
        ("S1_l0", "L0: $G\\in[14,21.5]$, $BP{-}RP$", df["pass_l0"]),
        ("S2_l1", "+ L1: DR4 GoF/AEN & $\\Delta E^*$", df["pass_l0"] & df["pass_l1"]),
        (
            "S3_l2",
            "+ L2: Non-NSS & $\\le 5\\sigma$ motion (Opt. A)",
            df["pass_option_a"],
        ),
        ("S4_sea", "+ L1b: SEAPipe corridor (Opt. B)", df["pass_option_b"]),
        (
            "S5_ls_shape",
            "+ L3a: Legacy match, mask, SHAPE\\_R",
            df["pass_option_b"]
            & df["pass_l3_match"]
            & df["pass_l3_maskbits"]
            & df["pass_l3_compact"],
        ),
        (
            "S6_ls_opt",
            "+ L3b: Legacy $(g{-}r, g{-}z)$ SSP",
            df["pass_option_b"]
            & df["pass_l3_match"]
            & df["pass_l3_maskbits"]
            & df["pass_l3_compact"]
            & df["pass_l3_opt_color"],
        ),
        ("S7_opt_d", "+ L3c: unWISE $z{-}W1$, $W1{-}W2$ (Opt. D)", df["pass_option_d"]),
    ]
    attr_rows: list[dict[str, object]] = []
    for step_id, step_label, smask in chain:
        r: dict[str, object] = {"step_id": step_id, "step_label": step_label}
        for cname, cmask in cohorts:
            n_tot = int(cmask.sum())
            n_pass = int((cmask & smask).sum())
            r[f"{cname}_n"] = n_pass
            r[f"{cname}_frac"] = n_pass / n_tot if n_tot > 0 else np.nan
        attr_rows.append(r)
    attrition_df = pd.DataFrame(attr_rows)

    # Stratified UCD recall by G magnitude, angular size theta_e, and physical R_e
    ucd = df[df["cohort"] == "confirmed_ucd"].copy()
    strat_rows: list[dict[str, object]] = []

    g_bins = [
        ("G_mag", "<19.5", (14.0, 19.5)),
        ("G_mag", "19.5-20.5", (19.5, 20.5)),
        ("G_mag", "20.5-21.0", (20.5, 21.0)),
        ("G_mag", "21.0-21.5", (21.0, 21.5)),
    ]
    g_vals = pd.to_numeric(ucd["g_mag_v35"], errors="coerce")
    for axis, bname, (lo, hi) in g_bins:
        sub = ucd[(g_vals >= lo) & (g_vals < hi)]
        for opt_key in ("option_a", "option_c", "option_d"):
            k = int(sub[f"pass_{opt_key}"].sum())
            n = len(sub)
            p, plo, phi = _wilson_ci(k, n)
            strat_rows.append(
                {
                    "strat_axis": axis,
                    "bin_label": bname,
                    "bin_center": 0.5 * (lo + hi),
                    "option": opt_key,
                    "n_pass": k,
                    "n_total": n,
                    "recall": p,
                    "ci_lo": plo,
                    "ci_hi": phi,
                }
            )

    th_vals = pd.to_numeric(ucd["re_arcsec"], errors="coerce")
    th_bins = [
        ("theta_e_arcsec", '<0.16"', (0.0, 0.16)),
        ("theta_e_arcsec", '0.16-0.22"', (0.16, 0.22)),
        ("theta_e_arcsec", '0.22-0.35"', (0.22, 0.35)),
        ("theta_e_arcsec", '>0.35"', (0.35, 5.0)),
    ]
    for axis, bname, (lo, hi) in th_bins:
        sub = ucd[(th_vals >= lo) & (th_vals < hi)]
        for opt_key in ("option_a", "option_c", "option_d"):
            k = int(sub[f"pass_{opt_key}"].sum())
            n = len(sub)
            p, plo, phi = _wilson_ci(k, n)
            strat_rows.append(
                {
                    "strat_axis": axis,
                    "bin_label": bname,
                    "bin_center": float(np.median(th_vals[(th_vals >= lo) & (th_vals < hi)]))
                    if n > 0
                    else np.nan,
                    "option": opt_key,
                    "n_pass": k,
                    "n_total": n,
                    "recall": p,
                    "ci_lo": plo,
                    "ci_hi": phi,
                }
            )

    re_vals = pd.to_numeric(ucd["re_pc"], errors="coerce")
    re_bins = [
        ("re_pc", "<15 pc", (0.0, 15.0)),
        ("re_pc", "15-30 pc", (15.0, 30.0)),
        ("re_pc", ">30 pc", (30.0, 500.0)),
    ]
    for axis, bname, (lo, hi) in re_bins:
        sub = ucd[(re_vals >= lo) & (re_vals < hi)]
        for opt_key in ("option_a", "option_c", "option_d"):
            k = int(sub[f"pass_{opt_key}"].sum())
            n = len(sub)
            p, plo, phi = _wilson_ci(k, n)
            strat_rows.append(
                {
                    "strat_axis": axis,
                    "bin_label": bname,
                    "bin_center": float(np.median(re_vals[(re_vals >= lo) & (re_vals < hi)]))
                    if n > 0
                    else np.nan,
                    "option": opt_key,
                    "n_pass": k,
                    "n_total": n,
                    "recall": p,
                    "ci_lo": plo,
                    "ci_hi": phi,
                }
            )

    strat_df = pd.DataFrame(strat_rows)
    return ablation_df, attrition_df, strat_df


def make_fig01_ablation(ablation_df: pd.DataFrame, attrition_df: pd.DataFrame) -> dict[str, object]:
    """Generate Fig 1: Option A-D recall/contamination trade-off and sequential layer attrition."""
    use_paper_style(dpi=300)
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN, 3.5))
    plt.subplots_adjust(wspace=0.34, top=0.84, bottom=0.19)

    # Panel (a): Grouped bar chart of UCD recall vs contaminant retention across Options A-D
    ax = axes[0]
    plot_opts = ["option_a", "option_b", "option_b_strict", "option_c", "option_d"]
    opt_names = [
        "A\n(DR4)",
        "B\n(+SEA)",
        "B*\n(req.)",
        "C\n(+Spur)",
        "D\n(+LS)",
    ]
    sub = ablation_df.set_index("option").loc[plot_opts]
    x = np.arange(len(plot_opts))
    w = 0.16

    bars_spec = [
        ("confirmed_ucd_all_rate", "Confirmed UCDs", "vermilion", -2),
        ("desi_galaxy_compact_rate", "Compact $z>0.01$ gal.", "magenta", -1),
        ("desi_qso_rate", "DESI QSOs", "teal", 0),
        ("desi_star_rate", "DESI stars", "grey", 1),
        ("gaia_dr4_nss_rate", "DR4 NSS", "ochre", 2),
    ]
    for col, lbl, cname, offset in bars_spec:
        vals = 100.0 * sub[col].to_numpy(dtype=float)
        ax.bar(x + offset * w, vals, width=w, color=PALETTE[cname], label=lbl, alpha=0.90)

    ax.set_xticks(x)
    ax.set_xticklabels(opt_names, fontsize=9.0)
    ax.set_ylim(0, 100)
    ax.set_ylabel(r"Passing fraction (\%)")
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.51, 0.99),
        ncol=5,
        fontsize=9.0,
        frameon=False,
        handletextpad=0.35,
        columnspacing=0.9,
    )
    add_panel_label(ax, "(a)", loc="upper right")

    # Panel (b): Log-scale sequential attrition along Option D chain
    ax = axes[1]
    sx = np.arange(len(attrition_df))
    step_short = [
        "All",
        "L0",
        "L1",
        "L2\n(A)",
        "SEA\n(B)",
        "LS\nshp",
        "LS\nopt",
        "WISE\n(D)",
    ]
    curves = [
        ("confirmed_ucd_all_frac", "vermilion", "o", "-", 1.8),
        ("desi_galaxy_compact_frac", "magenta", "s", "--", 1.5),
        ("desi_qso_frac", "teal", "^", "-.", 1.4),
        ("desi_star_frac", "grey", "d", ":", 1.4),
        ("gaia_dr4_nss_frac", "ochre", "v", ":", 1.3),
    ]
    floor_pct = 0.05  # display floor for exact 0% points on log scale
    for col, cname, mk, ls, lw in curves:
        vals = 100.0 * attrition_df[col].to_numpy(dtype=float)
        ax.plot(
            sx,
            np.maximum(vals, floor_pct),
            color=PALETTE[cname],
            marker=mk,
            markersize=4.0,
            ls=ls,
            lw=lw,
        )
    ax.axhline(floor_pct, color="0.5", ls=":", lw=0.8)
    ax.text(0.15, 0.064, r"Exact $0\%$ floor", fontsize=9.0, color="0.35")
    ax.set_yscale("log")
    ax.set_ylim(0.035, 160)
    ax.set_xticks(sx)
    ax.set_xticklabels(step_short, fontsize=9.0)
    ax.set_ylabel(r"Surviving fraction (\%; log scale)")
    add_panel_label(ax, "(b)", loc="upper right")

    out_png = FIGURES_DIR / "s02_selector" / "fig01_selector_ablation_tradeoff.png"
    return save_png(fig, out_png, dpi=300)


def make_fig02_recall_physics(strat_df: pd.DataFrame) -> dict[str, object]:
    """Generate Fig 2: UCD recall vs G magnitude and published angular half-light radius."""
    use_paper_style(dpi=300)
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN, 3.4))
    plt.subplots_adjust(wspace=0.28, top=0.84, bottom=0.18)

    opt_styles = [
        ("option_a", "Option A (DR4 core)", "blue", "o", -0.10),
        ("option_c", "Option C (Full DR4)", "teal", "s", 0.0),
        ("option_d", "Option D (DR4 + Legacy/unWISE)", "vermilion", "D", 0.10),
    ]

    for ax, axis_key, xlabel, plabel in [
        (axes[0], "G_mag", r"Gaia DR4 $G_{\mathrm{v3.5}}$ bin (mag)", "(a)"),
        (axes[1], "theta_e_arcsec", r"Published UCD half-light radius $\theta_e$ bin", "(b)"),
    ]:
        sub_all = strat_df[strat_df["strat_axis"] == axis_key]
        bin_order = list(dict.fromkeys(sub_all["bin_label"].tolist()))
        x_idx = np.arange(len(bin_order))

        for opt_key, lbl, cname, mk, dx in opt_styles:
            sub = sub_all[sub_all["option"] == opt_key].set_index("bin_label").loc[bin_order]
            y = 100.0 * sub["recall"].to_numpy(dtype=float)
            ylo = 100.0 * (sub["recall"] - sub["ci_lo"]).to_numpy(dtype=float)
            yhi = 100.0 * (sub["ci_hi"] - sub["recall"]).to_numpy(dtype=float)
            ax.errorbar(
                x_idx + dx,
                y,
                yerr=[ylo, yhi],
                fmt=mk,
                color=PALETTE[cname],
                markersize=5.0,
                lw=1.3,
                capsize=2.5,
                label=lbl,
            )

        # Annotate N_total per bin along bottom
        n_by_bin = (
            sub_all[sub_all["option"] == "option_a"]
            .set_index("bin_label")
            .loc[bin_order]["n_total"]
        )
        for i, n_val in enumerate(n_by_bin):
            ax.text(
                i, 5.0, rf"$N={int(n_val)}$", ha="center", va="bottom", fontsize=9.0, color="0.3"
            )

        ax.set_xticks(x_idx)
        fmt_labels = [
            b.replace("<", "$<$").replace(">", "$>$").replace('"', r"$''$") for b in bin_order
        ]
        ax.set_xticklabels(fmt_labels, fontsize=9.0)
        ax.set_ylim(0, 108)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(r"Confirmed UCD recall (\%)")
        add_panel_label(ax, plabel, loc="upper right")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.51, 0.99),
        ncol=3,
        fontsize=9.0,
        frameon=False,
        handletextpad=0.35,
        columnspacing=1.0,
    )

    out_png = FIGURES_DIR / "s02_selector" / "fig02_ucd_recall_physics.png"
    return save_png(fig, out_png, dpi=300)


def main() -> None:
    cfg_path = CONFIG_DIR / "runs" / "s02_selector" / "selector_v1.yaml"
    cfg = load_selector_config(cfg_path)

    master_path = BENCHMARK_STORAGE_DIR / "s01_dr4_benchmark_unique_v1.parquet"
    master = pd.read_parquet(master_path)
    flags = evaluate_selector_layers(master, cfg)

    ablation_df, attrition_df, strat_df = compute_ablation_tables(master, flags)

    rec_dir = RECORDS_DIR / "s02_selector"
    rec_dir.mkdir(parents=True, exist_ok=True)
    ablation_df.to_csv(rec_dir / "s02_ablation_summary.csv", index=False)
    attrition_df.to_csv(rec_dir / "s02_layer_attrition.csv", index=False)
    strat_df.to_csv(rec_dir / "s02_recall_stratified.csv", index=False)

    m1 = make_fig01_ablation(ablation_df, attrition_df)
    m2 = make_fig02_recall_physics(strat_df)
    logger.info("Stage 2A figures generated: %s", [m1, m2])

    # Print clean summary table
    cols_show = [
        "option",
        "confirmed_ucd_all_n_pass",
        "confirmed_ucd_all_rate",
        "confirmed_ucd_legacy_cov_rate",
        "desi_star_n_pass",
        "gaia_dr4_nss_n_pass",
        "desi_qso_n_pass",
        "desi_galaxy_compact_n_pass",
        "desi_galaxy_compact_rate",
    ]
    logger.info(
        "\n=== Stage 2A Ablation Summary ===\n%s", ablation_df[cols_show].to_string(index=False)
    )
    logger.info(
        "\n=== Sequential Attrition (UCD vs Compact Gal) ===\n%s",
        attrition_df[
            [
                "step_id",
                "confirmed_ucd_all_n",
                "confirmed_ucd_all_frac",
                "desi_star_n",
                "gaia_dr4_nss_n",
                "desi_qso_n",
                "desi_galaxy_compact_n",
                "desi_galaxy_compact_frac",
            ]
        ].to_string(index=False),
    )


if __name__ == "__main__":
    main()
