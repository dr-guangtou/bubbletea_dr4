"""Stage 8A-3B: 102-Ch NIR-Deblended SPHEREx + Euclid + Optical Flat-Prior EAZY & Fig 02.

Combines all 22 Stage 8A candidates (17 Tier 1 next-tier + 5 faint Tier 2) with the
13 medium-depth (96 D1-D4 exp) NIR-deblended SPHEREx extractions from Stage 8A-3A:
  - Runs calibrated ``EAZY_102ch_flat`` (``gamma_cal = 1.0``, ``apply_prior=False``)
    + PHOENIX stellar template comparison on all 13 VIS-clean, round finalists.
  - Integrates rest-frame ``(M_V(z), R_e(z))`` trajectories over ``p(z)`` to compute
    exact ``p_ucd_box`` (Posterior probability in UCD box: ``-14 <= M_V <= -9``,
    ``5 <= R_e <= 120 pc``) and ``p_ce_box``.
  - Classifies all 22 Stage 8A candidates and renders ``fig02_s08a_expanded_mv_re_and_seds.png``.

Outputs:
  - ``~/data/gaia/storage/s08_faint_census/s08a_3b_expanded_unified_v1.parquet``
  - ``records/s08_faint_census/s08a_expanded_euclid_spherex_assessment.csv``
  - ``figures/s08_faint_census/fig02_s08a_expanded_mv_re_and_seds.png``
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path
from typing import Any

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import FIGURES_DIR, PROJECT_ROOT, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import add_panel_label, save_png, use_paper_style
from bubbletea_dr4.provenance import record_outputs

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s06_photoz_structure"))
sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s07_allsky_census"))
from analyze_s06d_mag_size_redshift import eval_mv_and_re_pc  # noqa: E402
from run_s06b_eazy_photoz import (  # noqa: E402
    load_manifest,
    pdf_from_lnp,
    run_one_eazy_config,
    summarize_pdf_table,
)
from run_s07f_2c_102ch_eazy_and_mv_re import build_102ch_phot_table  # noqa: E402
from run_s07f_3b_top3_fulldepth_eazy_and_fig09 import measure_detector_snrs  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s08a_3b_eazy")

S08_DIR = STORAGE_DIR / "s08_faint_census"
S07_DIR = STORAGE_DIR / "s07_allsky"
S06_DIR = STORAGE_DIR / "s06_photoz"
S05_SPX_RESULTS = STORAGE_DIR / "s05_spherex" / "results"
REC_DIR = RECORDS_DIR / "s08_faint_census"
FIG_DIR = FIGURES_DIR / "s08_faint_census"

IN_VIS_PQ = S08_DIR / "s08a_2_vis_2d_assessment_v1.parquet"
S07F_TOP3_PQ = S07_DIR / "s07f_3b_top3_fulldepth_comparison_v1.parquet"
S07F_16_PQ = S07_DIR / "s07f_2c_finalists_16_unified_v1.parquet"
S06D_PQ = S06_DIR / "s06d_unified_assessment_v1.parquet"
OUT_PQ = S08_DIR / "s08a_3b_expanded_unified_v1.parquet"

# Visual rejections from Stage 8A-2 mosaic audit (fig01_s08a_nexttier_vis_mosaic.png)
BINARY_IDS = {"1700270354398322944"}
ELONGATED_IDS = {"4889188154687744000", "4839295924790425344"}
UNRESOLVED_IDS = {"4798916802640471936", "1713451226777216768"}


def make_fig02(
    unified_22: pd.DataFrame,
    s07f_16: pd.DataFrame,
    s06d: pd.DataFrame,
    zgrid: np.ndarray,
    pdf_map: dict[str, np.ndarray],
    sed_cache: dict[str, dict[str, Any]],
) -> Path:
    """Create 2x2 Stage 8A synthesis figure: (M_V, R_e), P_UCD ranking, and top SEDs."""
    use_paper_style()
    fig = plt.figure(figsize=(15.8, 11.2))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.05, 1.0], wspace=0.42, hspace=0.33, figure=fig)

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # Panel (a): (M_V, R_e) plane comparing Stage 6 controls, Phase 7F Top 3, and Stage 8A finalists
    ax_a.add_patch(
        plt.Rectangle(
            (-14.0, 5.0),
            5.0,
            115.0,
            facecolor="#D4EFDF",
            edgecolor="#1E8449",
            linewidth=1.5,
            linestyle="--",
            alpha=0.55,
            zorder=1,
            label=r"Local UCD box ($-14\le M_V\le -9$, $5\text{--}120$\,pc)",
        )
    )
    ax_a.add_patch(
        plt.Rectangle(
            (-19.5, 100.0),
            5.5,
            500.0,
            facecolor="#FCF3CF",
            edgecolor="#B7950B",
            linewidth=1.2,
            linestyle=":",
            alpha=0.50,
            zorder=1,
            label=r"cE box ($-19.5\le M_V\le -14$, $100\text{--}600$\,pc)",
        )
    )

    ucd_ctrl = s06d[s06d["group"] == "Control_FornaxUCD"]
    ax_a.scatter(
        ucd_ctrl["mv_at_18mpc"],
        ucd_ctrl["re_pc_at_18mpc"],
        s=55,
        marker="D",
        color="#1E8449",
        edgecolors="black",
        linewidths=0.6,
        zorder=4,
        label=r"Fornax UCD controls ($N=8$)",
    )

    # Plot Phase 7F Top 3 premier finalists for reference
    top3_7f = s07f_16[s07f_16["s07f_verdict"] == "Top_Local_UCD_Finalist"]
    if len(top3_7f) > 0:
        ax_a.scatter(
            top3_7f["mv_zmed"],
            top3_7f["re_pc_zmed"],
            s=155,
            marker="*",
            color="#C0392B",
            edgecolors="black",
            linewidths=0.7,
            zorder=6,
            label=rf"Stage 7F Premier Local-UCD ($N={len(top3_7f)}$)",
        )

    spx_sub = unified_22[unified_22["spx102_zmed"].notna()].copy()
    new_ucd = spx_sub[spx_sub["s08a_verdict"] == "Top_Local_UCD_Finalist"]
    other_spx = spx_sub[spx_sub["s08a_verdict"] != "Top_Local_UCD_Finalist"]

    if len(other_spx) > 0:
        ax_a.scatter(
            other_spx["mv_at_zmed"],
            other_spx["re_pc_at_zmed"],
            s=62,
            marker="o",
            color="#2E86C1",
            edgecolors="black",
            linewidths=0.6,
            zorder=5,
            label=rf"Stage 8A $z\gtrsim 0.04$ compact galaxies ($N={len(other_spx)}$)",
        )
    if len(new_ucd) > 0:
        ax_a.scatter(
            new_ucd["mv_at_zmed"],
            new_ucd["re_pc_at_zmed"],
            s=175,
            marker="P",
            color="#8E44AD",
            edgecolors="black",
            linewidths=0.8,
            zorder=7,
            label=rf"Stage 8A New Local-UCD ($N={len(new_ucd)}$)",
        )
        for r in new_ucd.itertuples():
            sid_tail = str(r.source_id)[-6:]
            offs = (-52, 8) if sid_tail == "510592" else (10, -14)
            ax_a.annotate(
                rf"\texttt{{...{sid_tail}}}",
                (float(r.mv_at_zmed), float(r.re_pc_at_zmed)),
                xytext=offs,
                textcoords="offset points",
                fontsize=9.0,
                color="#4A235A",
                arrowprops={"arrowstyle": "-", "color": "#4A235A", "lw": 0.7},
            )

    ax_a.set_xlim(-22.5, -8.0)
    ax_a.set_ylim(3.0, 4500.0)
    ax_a.set_yscale("log")
    ax_a.set_xlabel(r"Rest-frame $M_V$ at $z_{\mathrm{med}}$ (mag)")
    ax_a.set_ylabel(r"Physical half-light radius $R_e$ at $z_{\mathrm{med}}$ (pc)")
    ax_a.set_title(
        r"Stage 8A Expanded $(M_V, R_e)$ Placement (102-ch NIR-Deblended)", fontsize=10.5
    )
    ax_a.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=9.0)
    add_panel_label(ax_a, "(a)", loc="upper left", pill=True)

    # Panel (b): Horizontal bar chart of Posterior probability in UCD box for all 13 SPHEREx targets
    rank = spx_sub.sort_values("p_ucd_box", ascending=True).reset_index(drop=True)
    y_pos = np.arange(len(rank))
    colors = [
        "#8E44AD" if v == "Top_Local_UCD_Finalist" else "#2E86C1" for v in rank["s08a_verdict"]
    ]
    ax_b.barh(
        y_pos, 100.0 * rank["p_ucd_box"], color=colors, edgecolor="black", linewidth=0.6, alpha=0.88
    )
    ax_b.axvline(
        15.0, color="#C0392B", linestyle="--", linewidth=1.3, label=r"Finalist threshold ($15\%$)"
    )
    ylabels = [
        (
            rf"[{'T2' if str(r.stage8a_origin).startswith('Tier2') else 'T1'}] "
            rf"\texttt{{...{str(r.source_id)[-6:]}}} ($z={r.spx102_zmed:.2f}$)"
        )
        for r in rank.itertuples()
    ]
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels(ylabels, fontsize=9.0)
    ax_b.set_xlabel(r"Posterior probability in UCD box, $P_{\mathrm{UCD}}$ (\%)")
    ax_b.set_xlim(0.0, max(35.0, float(100.0 * rank["p_ucd_box"].max()) + 8.0))
    ax_b.set_title(r"Stage 8A NIR-Deblended SPHEREx Ranking ($N=13$ VIS-Clean)", fontsize=10.5)
    ax_b.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=9.0)
    add_panel_label(ax_b, "(b)", loc="upper right", pill=True)

    # Panels (c) and (d): Top 2 highest-P_UCD Stage 8A SEDs (Optical + Euclid + SPHEREx)
    top2 = spx_sub.sort_values(["p_ucd_box", "spx102_p_lt_0p020"], ascending=False).head(2)
    for idx_p, (ax_s, (_, r)) in enumerate(zip((ax_c, ax_d), top2.iterrows(), strict=False)):
        sid = str(r["source_id"])
        sc = sed_cache[sid]
        # Rebin SPHEREx 102-ch into clean ~8-ch broad bins alongside raw faint points
        sw, sf, se = sc["spx_wls"], sc["spx_flx"], sc["spx_err"]
        if len(sw) > 0:
            ax_s.errorbar(
                sw,
                sf,
                yerr=se,
                fmt=".",
                color="#7F8C8D",
                alpha=0.35,
                markersize=3.5,
                elinewidth=0.6,
                zorder=2,
                label=r"SPHEREx 102-ch (NIR-deblended)",
            )
            edges = np.array([0.75, 1.05, 1.35, 1.65, 2.00, 2.42, 3.00, 3.82])
            bw, bf, be = [], [], []
            for lo, hi in zip(edges[:-1], edges[1:], strict=True):
                m = (sw >= lo) & (sw < hi) & np.isfinite(sf) & np.isfinite(se) & (se > 0)
                if np.sum(m) >= 2:
                    wt = 1.0 / (se[m] ** 2)
                    bw.append(float(np.mean(sw[m])))
                    bf.append(float(np.sum(wt * sf[m]) / np.sum(wt)))
                    be.append(float(1.0 / np.sqrt(np.sum(wt))))
            if bw:
                ax_s.errorbar(
                    bw,
                    bf,
                    yerr=be,
                    fmt="s",
                    color="#D35400",
                    markersize=6.0,
                    capsize=2.5,
                    elinewidth=1.2,
                    zorder=5,
                    label=r"SPHEREx broad bins (96 exp)",
                )
        ax_s.errorbar(
            sc["bb_wls"],
            sc["bb_flx"],
            yerr=sc["bb_err"],
            fmt="o",
            color="#1F618D",
            markersize=6.5,
            capsize=2.5,
            elinewidth=1.3,
            zorder=6,
            label=r"Optical + Euclid (+ unWISE)",
        )
        ax_s.set_xscale("log")
        ax_s.set_xlim(0.38, 4.9)
        ymax = max(float(np.nanpercentile(sc["bb_flx"], 95)) * 1.65, 25.0)
        ax_s.set_ylim(-5.0, ymax)
        ax_s.axhline(0.0, color="#95A5A6", linestyle=":", linewidth=0.9)
        ax_s.set_xlabel(r"Observed wavelength ($\mu\mathrm{m}$)")
        ax_s.set_ylabel(r"Dereddened flux $F_\nu$ ($\mu\mathrm{Jy}$)")
        tag = "Tier 2" if str(r["stage8a_origin"]).startswith("Tier2") else "Tier 1"
        ax_s.set_title(
            rf"Stage 8A \#{idx_p + 1} [{tag}]: \texttt{{...{sid[-6:]}}} "
            rf"($G={r['phot_g_mean_mag']:.2f}$, $z_{{\mathrm{{med}}}}={r['spx102_zmed']:.3f}$, "
            rf"$P_{{\mathrm{{UCD}}}}={100.0 * r['p_ucd_box']:.1f}\%$)",
            fontsize=9.8,
        )
        ax_s.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=9.0)
        add_panel_label(ax_s, "(c)" if idx_p == 0 else "(d)", loc="upper left", pill=True)

    fig.suptitle(
        r"Stage 8A Expanded Euclid DR1 + NIR-Deblended SPHEREx Verification "
        r"(Tier 1 Next-Tier + Tier 2)",
        fontsize=12.5,
        y=0.985,
    )
    out_png = FIG_DIR / "fig02_s08a_expanded_mv_re_and_seds.png"
    save_png(fig, out_png, dpi=220)
    plt.close(fig)
    logger.info("Saved Stage 8A synthesis figure to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    vis22 = pd.read_parquet(IN_VIS_PQ)
    vis22["source_id"] = vis22["source_id"].astype(str)
    s07f_16 = pd.read_parquet(S07F_16_PQ)
    s07f_16["source_id"] = s07f_16["source_id"].astype(str)
    s06d = pd.read_parquet(S06D_PQ)

    # Identify all 13 targets with Stage 8A-3A SPHEREx extractions
    has_spx = vis22["source_id"].apply(
        lambda sid: (S05_SPX_RESULTS / f"per_exposure_{sid}.parquet").exists()
    )
    sub_spx = (
        vis22[
            has_spx
            & vis22["vis_is_resolved"].astype(bool)
            & (vis22["vis_q_mge_star"] >= 0.65)
            & (vis22["eazy_cal_p_lt_0p020"] >= 0.08)
        ]
        .copy()
        .reset_index(drop=True)
    )
    logger.info(
        "Running calibrated 102-ch EAZY + PHOENIX on %d VIS-clean Stage 8A finalists.", len(sub_spx)
    )

    manifest = load_manifest()
    phot_df, band_to_fid, use_bands, sed_cache = build_102ch_phot_table(sub_spx, manifest)

    eazy_res_cache = S08_DIR / "s08a_3b_eazy102_res_v1.parquet"
    eazy_npz_cache = S08_DIR / "s08a_3b_eazy102_raw_v1.npz"
    if eazy_res_cache.exists() and eazy_npz_cache.exists():
        res_df = pd.read_parquet(eazy_res_cache)
        npz = np.load(eazy_npz_cache)
        zgrid = npz["zgrid"]
        lnp_clean = npz["lnp_clean"]
    else:
        res_df, zgrid, lnp_clean, _, _ = run_one_eazy_config(
            "s08a_3b_102ch_flat",
            phot_df,
            use_bands,
            band_to_fid,
            apply_prior=False,
            run_phoenix=True,
        )
        res_df.to_parquet(eazy_res_cache, index=False)
        np.savez_compressed(eazy_npz_cache, zgrid=zgrid, lnp_clean=lnp_clean)

    cal_df = summarize_pdf_table(
        phot_df[["source_id", "z_spec"]].copy(),
        zgrid,
        lnp_clean,
        gamma=1.0,
        prefix="spx102",
    ).drop(columns=["z_spec"])

    # Integrate rest-frame (M_V(z), R_e(z)) over p(z) for each SPHEREx finalist
    pdfs_all = pdf_from_lnp(zgrid, lnp_clean, gamma=1.0)
    dz = np.diff(zgrid)
    pdf_map: dict[str, np.ndarray] = {}
    phys_rows: list[dict[str, Any]] = []
    for idx_i, r in sub_spx.iterrows():
        sid = str(r["source_id"])
        pdf = pdfs_all[idx_i]
        pdf_map[sid] = pdf
        sc = sed_cache[sid]
        ord_bb = np.argsort(sc["bb_wls"])
        sed_wls = sc["bb_wls"][ord_bb]
        sed_mags = 23.9 - 2.5 * np.log10(np.maximum(sc["bb_flx"][ord_bb], 1e-6))

        re_arc = float(r["vis_re_mge_star"])
        mv_z, re_pc_z = eval_mv_and_re_pc(zgrid, re_arc, sed_wls, sed_mags)
        in_ucd = (mv_z >= -14.0) & (mv_z <= -9.0) & (re_pc_z >= 5.0) & (re_pc_z <= 120.0)
        in_ce = (mv_z >= -19.5) & (mv_z < -14.0) & (re_pc_z >= 100.0) & (re_pc_z <= 600.0)
        p_ucd = float(np.sum(0.5 * (pdf[:-1] * in_ucd[:-1] + pdf[1:] * in_ucd[1:]) * dz))
        p_ce = float(np.sum(0.5 * (pdf[:-1] * in_ce[:-1] + pdf[1:] * in_ce[1:]) * dz))

        zmed = float(cal_df.loc[cal_df["source_id"] == sid, "spx102_zmed"].iloc[0])
        mv_med, re_med = eval_mv_and_re_pc(np.array([max(zmed, 1e-4)]), re_arc, sed_wls, sed_mags)

        snr_info = measure_detector_snrs(S05_SPX_RESULTS / f"per_exposure_{sid}.parquet")
        phys_rows.append(
            {
                "source_id": sid,
                "spx_n_exp_used": snr_info["n_exp_used"],
                "spx_d2_snr": snr_info["D2_snr"],
                "spx_d3_snr": snr_info["D3_snr"],
                "spx_d4_snr": snr_info["D4_snr"],
                "spx_n_channels": int(sed_cache[sid]["n_spx_ch"]),
                "w1_blended_vs_spx": bool(sed_cache[sid]["w1_blended"]),
                "mv_at_zmed": round(float(mv_med[0]), 2),
                "re_pc_at_zmed": round(float(re_med[0]), 1),
                "p_ucd_box": round(p_ucd, 4),
                "p_ce_box": round(p_ce, 4),
            }
        )

    spx_merge = (
        res_df[["source_id", "dchi2_star_minus_gal", "phoenix_star_teff"]]
        .rename(
            columns={
                "dchi2_star_minus_gal": "spx102_dchi2_star",
                "phoenix_star_teff": "spx102_star_teff",
            }
        )
        .merge(cal_df, on="source_id", how="left")
        .merge(pd.DataFrame(phys_rows), on="source_id", how="left")
    )

    out = vis22.merge(spx_merge, on="source_id", how="left")

    # Classify all 22 Stage 8A candidates consistently with Phase 7F
    verdicts: list[str] = []
    for r in out.itertuples():
        sid = str(r.source_id)
        if sid in BINARY_IDS:
            verdicts.append("Resolved_Binary_Star")
        elif sid in UNRESOLVED_IDS or not bool(r.vis_is_resolved):
            verdicts.append("Unresolved_Star_or_PSF")
        elif sid in ELONGATED_IDS or float(r.vis_q_mge_star) < 0.65:
            verdicts.append("Extended_or_Elongated_Galaxy")
        elif pd.isna(r.spx102_zmed):
            verdicts.append("Low_Broadband_Local_Prob")
        elif float(r.spx102_dchi2_star) < 0.0:
            verdicts.append("Star_Preferred_102ch")
        elif float(r.p_ucd_box) >= 0.15 and float(r.vis_re_mge_star) >= 0.065:
            verdicts.append("Top_Local_UCD_Finalist")
        elif float(r.p_ucd_box) >= 0.05:
            verdicts.append("Marginal_Local_or_cE")
        else:
            verdicts.append("Compact_Galaxy_z0p04_0p50")
    out["s08a_verdict"] = verdicts
    out["source_id"] = out["source_id"].astype(str)
    out.to_parquet(OUT_PQ, index=False)

    csv_cols = [
        "source_id",
        "stage8a_origin",
        "s08a_verdict",
        "ra",
        "dec",
        "phot_g_mean_mag",
        "euclid_ie_mag",
        "vis_re_mge_star",
        "vis_q_mge_star",
        "vis_dbic_mge_star",
        "euclid_gaia_disp_mas",
        "eazy_cal_zmap",
        "eazy_cal_p_lt_0p020",
        "spx_n_exp_used",
        "spx_d2_snr",
        "spx_d3_snr",
        "spx_d4_snr",
        "w1_blended_vs_spx",
        "spx102_zmap",
        "spx102_zmed",
        "spx102_p_lt_0p020",
        "spx102_p_lt_0p050",
        "spx102_dchi2_star",
        "mv_at_zmed",
        "re_pc_at_zmed",
        "p_ucd_box",
        "p_ce_box",
        "nearest_host_name",
        "nearest_host_sep_rvir",
        "simbad_15m_gal_id",
    ]
    out_csv = REC_DIR / "s08a_expanded_euclid_spherex_assessment.csv"
    out[[c for c in csv_cols if c in out.columns]].sort_values(
        ["p_ucd_box", "eazy_cal_p_lt_0p020"], ascending=[False, False], na_position="last"
    ).to_csv(out_csv, index=False)

    fig_path = make_fig02(out, s07f_16, s06d, zgrid, pdf_map, sed_cache)

    print("\n=== STAGE 8A EXPANDED VERIFICATION SUMMARY (N=22) ===")
    print(out["s08a_verdict"].value_counts().to_string())
    show = [
        "source_id",
        "stage8a_origin",
        "s08a_verdict",
        "phot_g_mean_mag",
        "vis_re_mge_star",
        "vis_q_mge_star",
        "spx_n_exp_used",
        "spx102_zmap",
        "spx102_zmed",
        "spx102_p_lt_0p020",
        "spx102_dchi2_star",
        "mv_at_zmed",
        "re_pc_at_zmed",
        "p_ucd_box",
    ]
    print("\n=== ALL 13 NIR-DEBLENDED SPHEREx STAGE 8A FINALISTS ===")
    print(
        out[out["spx102_zmed"].notna()][show]
        .sort_values("p_ucd_box", ascending=False)
        .to_string(index=False)
    )

    record_outputs(outputs=[OUT_PQ, out_csv, fig_path], inputs=[IN_VIS_PQ, S07F_16_PQ, S06D_PQ])


if __name__ == "__main__":
    main()
