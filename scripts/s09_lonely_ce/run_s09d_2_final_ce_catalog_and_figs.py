"""Phase 9D-2: 102-Ch NIR-Deblended SPHEREx EAZY, Unified Lonely-cE Catalog & Synthesis Atlas.

Combines:
  - Track 1 (``s09b_track1_spec_lonely_ces_v1.parquet``): all-sky spectroscopically confirmed
    lonely passive & post-starburst cE discoveries (22,828 deg^2), and
  - Track 2 (``s09c_3_isolated_vis_2d_v1.parquet`` + 64-exp NIR-deblended SPHEREx 102-ch
    extractions from ``run_s09d_1_spherex_extract.py``): complete Euclid DR1 MER + Gaia DR4
    lonely-cE finalists across 1,809.5 deg^2.

Runs Stage 6B calibrated ``EAZY_102ch_flat`` (``gamma_cal = 1.0``, ``apply_prior=False``,
``run_phoenix=True``) on every SPHEREx-extracted Track 2 finalist, integrates rest-frame
``(M_V(z), R_e(z))`` trajectories over ``p(z)`` to compute exact ``p_ce_box`` (Posterior
probability in the M32-like cE box: ``-19.5 <= M_V <= -14.0``, ``80 <= R_e <= 600 pc``),
derives stellar mass ``log M_*``, effective surface mass density ``Sigma_*``, and passive vs.
post-starburst population class, and writes the unified final discovery catalog plus
``fig04_s09d_final_lonely_ce_atlas.png``.

Outputs:
  - ``~/data/gaia/storage/s09_lonely_ce/s09d_2_track2_102ch_eazy_v1.parquet``
  - ``records/s09_lonely_ce/s09_final_lonely_ce_catalog.csv``
  - ``figures/s09_lonely_ce/fig04_s09d_final_lonely_ce_atlas.png``
"""

from __future__ import annotations

import argparse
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

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s09d_2_final_ce")

S09_DIR = STORAGE_DIR / "s09_lonely_ce"
S06_DIR = STORAGE_DIR / "s06_photoz"
S05_SPX_RESULTS = STORAGE_DIR / "s05_spherex" / "results"
REC_DIR = RECORDS_DIR / "s09_lonely_ce"
FIG_DIR = FIGURES_DIR / "s09_lonely_ce"

TRACK1_PQ = S09_DIR / "s09b_track1_spec_lonely_ces_v1.parquet"
TRACK2_VIS_PQ = S09_DIR / "s09c_3_isolated_vis_2d_v1.parquet"
BENCH_CE_PQ = S09_DIR / "s09a_published_ce_benchmark_v1.parquet"
S06D_PQ = S06_DIR / "s06d_unified_assessment_v1.parquet"
OUT_T2_PQ = S09_DIR / "s09d_2_track2_102ch_eazy_v1.parquet"

G_NEWTON_PC_KMS = 4.30091e-3  # pc (km/s)^2 M_sun^-1


def estimate_stellar_mass_bell03(mv_abs: float, g_minus_r: float) -> float:
    """Estimate log10(M_* / M_sun) from rest-frame M_V and (g-r) via Bell+03 (Chabrier IMF)."""
    if not np.isfinite(mv_abs):
        return np.nan
    gr = float(np.clip(g_minus_r, 0.25, 0.95)) if np.isfinite(g_minus_r) else 0.65
    # Bell+03 Table 7: log10(M/L_V) = -0.628 + 1.305*(g-r) [diet Salpeter]; -0.09 -> Chabrier
    log_ml_v = -0.628 + 1.305 * gr - 0.09
    log_lv = 0.4 * (4.83 - mv_abs)
    return float(log_lv + log_ml_v)


def compute_ce_box_metrics(
    zgrid: np.ndarray,
    pz: np.ndarray,
    re_arcsec: float,
    sed_wls: np.ndarray,
    sed_mags: np.ndarray,
) -> dict[str, float]:
    """Integrate (M_V(z), R_e(z)) trajectory over p(z) for the cE and UCD boxes."""
    if not (len(sed_wls) >= 2 and np.isfinite(re_arcsec) and re_arcsec > 0):
        return {
            "p_ce_box_z0p035": np.nan,
            "p_ce_box_allz": np.nan,
            "p_ucd_box": np.nan,
            "p_z_le_0p035": np.nan,
            "mv_at_zmed": np.nan,
            "re_pc_at_zmed": np.nan,
        }
    mv_arr, re_arr = eval_mv_and_re_pc(zgrid, re_arcsec, sed_wls, sed_mags)
    m_z35 = zgrid <= 0.035
    m_ce = (mv_arr >= -19.5) & (mv_arr <= -14.0) & (re_arr >= 80.0) & (re_arr <= 650.0)
    m_ucd = (mv_arr >= -14.0) & (mv_arr <= -9.0) & (re_arr >= 5.0) & (re_arr <= 120.0)
    cdf = np.cumsum(0.5 * (pz[:-1] + pz[1:]) * np.diff(zgrid))
    cdf = np.concatenate([[0.0], cdf])
    zmed = float(np.interp(0.5, cdf / max(cdf[-1], 1e-12), zgrid))
    mv_med, re_med = eval_mv_and_re_pc(np.array([max(zmed, 0.002)]), re_arcsec, sed_wls, sed_mags)
    return {
        "p_ce_box_z0p035": float(np.trapezoid(pz[m_ce & m_z35], zgrid[m_ce & m_z35]))
        if np.any(m_ce & m_z35)
        else 0.0,
        "p_ce_box_allz": float(np.trapezoid(pz[m_ce], zgrid[m_ce])) if np.any(m_ce) else 0.0,
        "p_ucd_box": float(np.trapezoid(pz[m_ucd], zgrid[m_ucd])) if np.any(m_ucd) else 0.0,
        "p_z_le_0p035": float(np.trapezoid(pz[m_z35], zgrid[m_z35])) if np.any(m_z35) else 0.0,
        "mv_at_zmed": float(mv_med[0]),
        "re_pc_at_zmed": float(re_med[0]),
    }


def make_fig04(
    bench: pd.DataFrame,
    s06d: pd.DataFrame,
    t1_lonely: pd.DataFrame,
    t2_eazy: pd.DataFrame,
    sed_cache: dict[str, dict[str, Any]],
) -> Path:
    """Create 2x2 publication-grade Stage 9 Lonely cE discovery & census synthesis figure."""
    use_paper_style()
    fig = plt.figure(figsize=(16.0, 11.4))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.05, 1.0], wspace=0.34, hspace=0.34, figure=fig)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # --- Panel (a): (M_V, R_e) plane with literature cEs, M32, Fornax UCDs, Track 1 & Track 2 ---
    ax_a.add_patch(
        plt.Rectangle(
            (-19.5, 80.0),
            5.5,
            570.0,
            facecolor="#FCF3CF",
            edgecolor="#B7950B",
            lw=1.4,
            ls="--",
            alpha=0.55,
            zorder=1,
            label=r"M32-like cE box ($-19.5\le M_V\le -14$, $80\text{--}650$\,pc)",
        )
    )
    ax_a.add_patch(
        plt.Rectangle(
            (-14.0, 5.0),
            5.0,
            115.0,
            facecolor="#D4EFDF",
            edgecolor="#1E8449",
            lw=1.1,
            ls=":",
            alpha=0.50,
            zorder=1,
            label=r"Local UCD box ($-14\le M_V\le -9$, $5\text{--}120$\,pc)",
        )
    )
    b_ok = bench[
        bench["m_r_abs"].notna() & bench["re_pc_lit"].notna() & (bench["re_pc_lit"] > 10.0)
    ]
    ax_a.scatter(
        b_ok["m_r_abs"] + 0.25,
        b_ok["re_pc_lit"],
        s=18,
        color="#ABB2B9",
        alpha=0.55,
        edgecolors="none",
        zorder=2,
        label=rf"Published AIMSS cEs (Norris+14, $N={len(b_ok)}$)",
    )
    ucd_c = s06d[s06d["group"] == "Control_FornaxUCD"]
    ax_a.scatter(
        ucd_c["mv_at_18mpc"],
        ucd_c["re_pc_at_18mpc"],
        s=42,
        marker="D",
        color="#1E8449",
        edgecolors="black",
        lw=0.5,
        zorder=3,
        label=r"Fornax UCD controls ($N=8$)",
    )
    # Mark M32 explicitly
    ax_a.scatter(
        [-16.4], [110.0], s=140, marker="s", color="#1C2833", edgecolors="white", lw=0.9, zorder=6
    )
    ax_a.annotate(
        "M32",
        (-16.4, 110.0),
        xytext=(8, -12),
        textcoords="offset points",
        fontsize=9.2,
        fontweight="bold",
    )

    # Track 1 Spec-Confirmed Lonely cEs (Passive vs PSB)
    t1_pas = t1_lonely[t1_lonely["track1_class"] == "Passive_Lonely_cE"]
    t1_psb = t1_lonely[t1_lonely["track1_class"] == "PostStarburst_Lonely_cE"]
    if len(t1_pas) > 0:
        ax_a.scatter(
            t1_pas["mr_abs"] + 0.25,
            t1_pas["re_pc_ls"],
            s=155,
            marker="*",
            color="#C0392B",
            edgecolors="black",
            lw=0.7,
            zorder=7,
            label=rf"Track 1 Spec Passive Lonely cE ($N={len(t1_pas)}$)",
        )
    if len(t1_psb) > 0:
        ax_a.scatter(
            t1_psb["mr_abs"] + 0.20,
            t1_psb["re_pc_ls"],
            s=145,
            marker="^",
            color="#2980B9",
            edgecolors="black",
            lw=0.7,
            zorder=7,
            label=rf"Track 1 Spec Post-Starburst Lonely cE ($N={len(t1_psb)}$)",
        )

    # Track 2 Euclid + SPHEREx finalists
    t2_gold = t2_eazy[
        t2_eazy["s09_tier"].isin(["Track2_Gold_Lonely_cE", "Track2_Silver_Lonely_cE"])
    ]
    t2_other = t2_eazy[
        ~t2_eazy["s09_tier"].isin(["Track2_Gold_Lonely_cE", "Track2_Silver_Lonely_cE"])
    ]
    if len(t2_other) > 0:
        ax_a.scatter(
            t2_other["mv_at_zmed"],
            t2_other["re_pc_at_zmed"],
            s=52,
            marker="o",
            color="#7F8C8D",
            alpha=0.75,
            edgecolors="black",
            lw=0.5,
            zorder=5,
            label=rf"Track 2 background / higher-$z$ compact ($N={len(t2_other)}$)",
        )
    if len(t2_gold) > 0:
        ax_a.scatter(
            t2_gold["mv_at_zmed"],
            t2_gold["re_pc_at_zmed"],
            s=165,
            marker="P",
            color="#8E44AD",
            edgecolors="black",
            lw=0.8,
            zorder=8,
            label=rf"Track 2 Euclid+SPHEREx Lonely cE ($N={len(t2_gold)}$)",
        )

    ax_a.set_xlim(-22.0, -9.0)
    ax_a.set_ylim(5.0, 4500.0)
    ax_a.set_yscale("log")
    ax_a.set_xlabel(r"Rest-frame $M_V$ (mag)")
    ax_a.set_ylabel(r"Physical half-light radius $R_e$ (pc)")
    ax_a.set_title(r"Lonely M32-like cE Discoveries in $(M_V, R_e)$ Space", fontsize=10.5)
    ax_a.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=9.0)
    add_panel_label(ax_a, "(a)", loc="upper left", pill=True)

    # --- Panel (b): 3-D Host Separation vs Optical Color (g - r) ---
    b_iso = bench[bench["lit_dproj_kpc"].notna() & bench["g_minus_r"].notna()]
    ax_b.axhspan(500.0, 18000.0, color="#D4EFDF", alpha=0.35, zorder=0)
    ax_b.axhspan(300.0, 500.0, color="#FCF3CF", alpha=0.40, zorder=0)
    ax_b.axhline(
        500.0,
        color="#1E8449",
        ls="--",
        lw=1.2,
        label=r"Tier A Strictly Isolated ($R_{\mathrm{host}} \ge 500$\,kpc)",
    )
    ax_b.axhline(
        300.0, color="#B7950B", ls=":", lw=1.1, label=r"Tier B Loose-Field ($300\text{--}500$\,kpc)"
    )
    if len(b_iso) > 0:
        ax_b.scatter(
            b_iso["g_minus_r"],
            np.clip(b_iso["lit_dproj_kpc"], 5.0, 9000.0),
            s=22,
            color="#95A5A6",
            alpha=0.55,
            zorder=2,
            label=r"Published cEs (Chil+15, mostly $<300$\,kpc)",
        )
    if len(t1_pas) > 0:
        ax_b.scatter(
            t1_pas["ls_g_minus_r"],
            t1_pas["iso3d_nearest_rproj_kpc"],
            s=155,
            marker="*",
            color="#C0392B",
            edgecolors="black",
            lw=0.7,
            zorder=6,
            label=r"Track 1 Passive Lonely cEs",
        )
    if len(t1_psb) > 0:
        ax_b.scatter(
            t1_psb["ls_g_minus_r"],
            t1_psb["iso3d_nearest_rproj_kpc"],
            s=140,
            marker="^",
            color="#2980B9",
            edgecolors="black",
            lw=0.7,
            zorder=6,
            label=r"Track 1 Post-Starburst Lonely cEs",
        )
    if len(t2_gold) > 0:
        gr_t2 = t2_gold["ls_g_minus_r"].where(
            t2_gold["ls_g_minus_r"].notna(), t2_gold.get("ps1_g_minus_r")
        )
        ax_b.scatter(
            gr_t2.fillna(0.65),
            np.clip(t2_gold["r_iso_effective_kpc"], 5.0, 11000.0),
            s=155,
            marker="P",
            color="#8E44AD",
            edgecolors="black",
            lw=0.8,
            zorder=7,
            label=r"Track 2 Euclid+SPHEREx Lonely cEs",
        )
    ax_b.set_xlim(0.25, 1.05)
    ax_b.set_ylim(5.0, 18000.0)
    ax_b.set_yscale("log")
    ax_b.set_xlabel(r"Optical color $(g - r)_0$ (mag)")
    ax_b.set_ylabel(r"Nearest massive host $R_{\mathrm{host}}$ (kpc)")
    ax_b.set_title(r"3-D Massive-Host Isolation vs. Stellar Population Color", fontsize=10.5)
    ax_b.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=9.0)
    add_panel_label(ax_b, "(b)", loc="upper left", pill=True)

    # --- Panel (c): Ranked Posterior Probability in cE Box for Track 2 SPHEREx Finalists ---
    rank_df = (
        t2_eazy.sort_values(["p_ce_box_z0p035", "p_ce_box_allz"], ascending=True)
        .tail(15)
        .reset_index(drop=True)
    )
    y_pos = np.arange(len(rank_df))
    colors = [
        "#8E44AD"
        if t == "Track2_Gold_Lonely_cE"
        else ("#2E86C1" if t == "Track2_Silver_Lonely_cE" else "#95A5A6")
        for t in rank_df["s09_tier"]
    ]
    ax_c.barh(
        y_pos,
        rank_df["p_ce_box_z0p035"].fillna(0.0) * 100.0,
        color=colors,
        edgecolor="black",
        lw=0.6,
        height=0.68,
    )
    lbls = [
        rf"\texttt{{...{str(r.source_id)[-6:]}}} ($I_E={r.ie_mag:.1f}$, $z={r.spx102_zmed:.3f}$)"
        for r in rank_df.itertuples()
    ]
    ax_c.set_yticks(y_pos)
    ax_c.set_yticklabels(lbls, fontsize=9.0)
    ax_c.set_xlabel(r"Posterior probability in cE box ($z \le 0.035$) [\%]")
    ax_c.set_title(r"Track 2 102-Ch SPHEREx Ranked cE Probability", fontsize=10.5)
    ax_c.set_xlim(
        0.0, max(105.0, float(rank_df["p_ce_box_z0p035"].max() * 115.0) if len(rank_df) else 100.0)
    )
    ax_c.axvline(20.0, color="#8E44AD", ls="--", lw=1.0, alpha=0.8)
    add_panel_label(ax_c, "(c)", loc="lower right", pill=True)

    # --- Panel (d): Optical + Euclid + 102-Ch SPHEREx SEDs of Top Track 2 Finalists ---
    top_sids = (
        t2_eazy.sort_values(["p_ce_box_z0p035", "p_z_le_0p035"], ascending=False)["source_id"]
        .head(4)
        .tolist()
    )
    pal = ["#8E44AD", "#C0392B", "#1F618D", "#1E8449"]
    for idx_s, sid in enumerate(top_sids):
        sc = sed_cache.get(str(sid))
        if not sc:
            continue
        col = pal[idx_s % len(pal)]
        scale = 10.0 ** (0.65 * (len(top_sids) - 1 - idx_s))
        # Plot SPHEREx 102-ch binned into clean 14-bin visual points + broadband optical/Euclid
        sw, sf, se = sc["spx_wls"], sc["spx_flx"], sc["spx_err"]
        ok = np.isfinite(sw) & np.isfinite(sf) & np.isfinite(se) & (se > 0) & (sw <= 3.85)
        if np.any(ok):
            edges = np.geomspace(0.76, 3.80, 15)
            bw, bf, be = [], [], []
            for k in range(len(edges) - 1):
                m = ok & (sw >= edges[k]) & (sw < edges[k + 1])
                if np.sum(m) >= 1:
                    w = 1.0 / (se[m] ** 2)
                    bw.append(float(np.mean(sw[m])))
                    bf.append(float(np.sum(w * sf[m]) / np.sum(w)))
                    be.append(float(1.0 / np.sqrt(np.sum(w))))
            ax_d.errorbar(
                bw,
                np.maximum(np.array(bf), 1.0) * scale,
                yerr=np.array(be) * scale,
                fmt="o",
                ms=4.2,
                color=col,
                alpha=0.85,
                lw=0.9,
            )
        bb_w, bb_f, bb_e = sc["bb_wls"], sc["bb_flx"], sc["bb_err"]
        order_b = np.argsort(bb_w)
        bb_w, bb_f, bb_e = bb_w[order_b], bb_f[order_b], bb_e[order_b]
        row_s = t2_eazy[t2_eazy["source_id"] == str(sid)].iloc[0]
        ax_d.errorbar(
            bb_w,
            np.maximum(bb_f, 1.0) * scale,
            yerr=bb_e * scale,
            fmt="s-",
            ms=5.0,
            color=col,
            lw=1.1,
            label=(
                rf"\texttt{{...{str(sid)[-6:]}}} "
                rf"($z={row_s['spx102_zmed']:.3f}$, "
                rf"$P_{{\mathrm{{cE}}}}={row_s['p_ce_box_z0p035'] * 100:.0f}\%$)"
            ),
        )
    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.set_xlim(0.40, 4.2)
    ax_d.set_xlabel(r"Observed wavelength ($\mu$m)")
    ax_d.set_ylabel(r"Offset $F_\nu$ ($\mu$Jy, vertically shifted)")
    ax_d.set_title(r"Top Track 2 Optical + Euclid + NIR-Deblended SPHEREx SEDs", fontsize=10.5)
    ax_d.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=9.0)
    add_panel_label(ax_d, "(d)", loc="upper left", pill=True)

    fig.suptitle(
        r"Stage 9 Synthesis: All-Sky Spec-Confirmed (Track 1) \& "
        r"Euclid DR1 + SPHEREx (Track 2) Lonely M32-like cE Discoveries",
        fontsize=12.5,
        y=0.98,
    )
    out_png = FIG_DIR / "fig04_s09d_final_lonely_ce_atlas.png"
    save_png(fig, out_png, dpi=220)
    plt.close(fig)
    logger.info("Saved Stage 9 synthesis atlas to %s", out_png)
    return out_png


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--ids", type=str, default="", help="Optional comma-separated Track 2 SPHEREx source_ids."
    )
    args = parser.parse_args()

    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    t1 = pd.read_parquet(TRACK1_PQ)
    t1["source_id"] = t1["source_id"].astype(str)
    t2_vis = pd.read_parquet(TRACK2_VIS_PQ)
    t2_vis["source_id"] = t2_vis["source_id"].astype(str)
    bench = pd.read_parquet(BENCH_CE_PQ)
    s06d = pd.read_parquet(S06D_PQ)

    # Identify Track 2 finalists that have completed SPHEREx 102-ch extraction
    if args.ids.strip():
        keep_ids = {x.strip() for x in args.ids.split(",") if x.strip()}
        t2_sub = t2_vis[t2_vis["source_id"].isin(keep_ids)].copy().reset_index(drop=True)
    else:
        has_spx = [
            (S05_SPX_RESULTS / f"sed102_{sid}.parquet").exists()
            for sid in t2_vis["source_id"].astype(str)
        ]
        t2_sub = t2_vis[has_spx].copy().reset_index(drop=True)
    logger.info(
        "Running calibrated 102-ch SPHEREx + Optical + Euclid EAZY on %d Track 2 finalists...",
        len(t2_sub),
    )

    manifest = load_manifest()
    # Ensure build_102ch_phot_table sees expected Euclid flux/err columns
    for col in (
        "flux_detection_total",
        "fluxerr_detection_total",
        "flux_y_templfit",
        "fluxerr_y_templfit",
        "flux_j_templfit",
        "fluxerr_j_templfit",
        "flux_h_templfit",
        "fluxerr_h_templfit",
    ):
        if col not in t2_sub.columns:
            t2_sub[col] = np.nan

    phot_df, band_to_fid, use_bands, sed_cache = build_102ch_phot_table(t2_sub, manifest)
    eazy102_res_pq = S09_DIR / "s09d_2_eazy102_res_cache_v1.parquet"
    eazy102_npz = S09_DIR / "s09d_2_eazy102_raw_cache_v1.npz"
    if (
        eazy102_res_pq.exists()
        and eazy102_npz.exists()
        and len(pd.read_parquet(eazy102_res_pq)) == len(phot_df)
    ):
        res_df = pd.read_parquet(eazy102_res_pq)
        npz = np.load(eazy102_npz)
        zgrid, lnp_clean = npz["zgrid"], npz["lnp_clean"]
        logger.info("Loaded cached 102-ch EAZY fits for %d Track 2 finalists.", len(res_df))
    else:
        res_df, zgrid, lnp_clean, _, _ = run_one_eazy_config(
            "s09d_2_ce_102ch_flat",
            phot_df,
            use_bands,
            band_to_fid,
            apply_prior=False,
            run_phoenix=True,
        )
        res_df.to_parquet(eazy102_res_pq, index=False)
        np.savez_compressed(eazy102_npz, zgrid=zgrid, lnp_clean=lnp_clean)
    cal_df = summarize_pdf_table(
        phot_df[["source_id", "z_spec"]].copy(),
        zgrid,
        lnp_clean,
        gamma=1.0,
        prefix="spx102",
    ).drop(columns=["z_spec"])

    pz_all = pdf_from_lnp(zgrid, lnp_clean, gamma=1.0)
    box_rows: list[dict[str, Any]] = []
    for i, r in t2_sub.iterrows():
        pz = pz_all[i]
        sid = str(r["source_id"])
        sc = sed_cache[sid]
        bb_w = sc["bb_wls"]
        bb_f = sc["bb_flx"]
        ok_b = np.isfinite(bb_w) & np.isfinite(bb_f) & (bb_f > 0)
        ord_b = np.argsort(bb_w[ok_b])
        sed_wls = bb_w[ok_b][ord_b]
        sed_mags = 23.9 - 2.5 * np.log10(bb_f[ok_b][ord_b])
        re_arc = (
            float(r["vis_re_sersic_arcsec"])
            if pd.notna(r.get("vis_re_sersic_arcsec"))
            else float(r["semimajor_axis"]) * 0.1
        )
        bm = compute_ce_box_metrics(zgrid, pz, re_arc, sed_wls, sed_mags)
        # Override with exact spec-z if DESI-confirmed!
        if bool(r.get("is_desi_lowz_gal")) and pd.notna(r.get("desi_z")):
            zs = float(r["desi_z"])
            mv_s, re_s = eval_mv_and_re_pc(np.array([zs]), re_arc, sed_wls, sed_mags)
            bm["mv_at_zmed"] = float(mv_s[0])
            bm["re_pc_at_zmed"] = float(re_s[0])
            in_ce = (
                (-19.5 <= bm["mv_at_zmed"] <= -14.0)
                and (80.0 <= bm["re_pc_at_zmed"] <= 650.0)
                and (zs <= 0.035)
            )
            bm["p_ce_box_z0p035"] = 1.0 if in_ce else 0.0
            bm["p_z_le_0p035"] = 1.0 if zs <= 0.035 else 0.0
        gr = (
            float(r["ls_g_minus_r"])
            if pd.notna(r.get("ls_g_minus_r"))
            else float(r.get("ps1_g_minus_r", np.nan))
        )
        log_mstar = estimate_stellar_mass_bell03(bm["mv_at_zmed"], gr)
        re_pc = bm["re_pc_at_zmed"]
        sigma_star = (
            (10.0**log_mstar) / (2.0 * np.pi * (re_pc**2))
            if (np.isfinite(log_mstar) and np.isfinite(re_pc) and re_pc > 0)
            else np.nan
        )
        sig_v = (
            np.sqrt(G_NEWTON_PC_KMS * (10.0**log_mstar) / (5.0 * re_pc))
            if (np.isfinite(log_mstar) and np.isfinite(re_pc) and re_pc > 0)
            else np.nan
        )
        bm.update(
            {
                "source_id": str(r["source_id"]),
                "log_mstar_msun": round(log_mstar, 2) if np.isfinite(log_mstar) else np.nan,
                "sigma_star_msun_pc2": round(sigma_star, 1) if np.isfinite(sigma_star) else np.nan,
                "sigma_v_vir_kms": round(sig_v, 1) if np.isfinite(sig_v) else np.nan,
                "pop_class": (
                    "Passive_cE"
                    if (np.isfinite(gr) and gr >= 0.55)
                    else (
                        "PostStarburst_cE" if (np.isfinite(gr) and gr >= 0.35) else "Blue_Compact"
                    )
                ),
            }
        )
        box_rows.append(bm)

    res_df["source_id"] = res_df["source_id"].astype(str)
    cal_df["source_id"] = cal_df["source_id"].astype(str)
    t2_out = t2_sub.merge(
        res_df[
            [
                "source_id",
                "s09d_2_ce_102ch_flat_chi2_best",
                "phoenix_star_chi2",
                "dchi2_star_minus_gal",
            ]
        ].rename(
            columns={
                "s09d_2_ce_102ch_flat_chi2_best": "spx102_chi2_gal",
                "phoenix_star_chi2": "spx102_chi2_star",
                "dchi2_star_minus_gal": "spx102_dchi2_star",
            }
        ),
        on="source_id",
        how="left",
    )
    t2_out = t2_out.merge(cal_df, on="source_id", how="left")
    t2_out = t2_out.merge(pd.DataFrame(box_rows), on="source_id", how="left")

    # Classify Track 2 finalists into Gold / Silver / Higher-z Compact
    tiers: list[str] = []
    for r in t2_out.itertuples():
        non_star = bool(r.is_desi_lowz_gal) or (
            pd.notna(r.spx102_dchi2_star) and float(r.spx102_dchi2_star) > 5.0
        )
        pce = float(r.p_ce_box_z0p035) if pd.notna(r.p_ce_box_z0p035) else 0.0
        pz35 = float(r.p_z_le_0p035) if pd.notna(r.p_z_le_0p035) else 0.0
        if non_star and (pce >= 0.30 or (bool(r.is_desi_lowz_gal) and pce >= 0.50)):
            tiers.append("Track2_Gold_Lonely_cE")
        elif non_star and (
            pce >= 0.12 or (pz35 >= 0.25 and (-19.8 <= float(r.mv_at_zmed) <= -13.5))
        ):
            tiers.append("Track2_Silver_Lonely_cE")
        elif not non_star:
            tiers.append("Track2_Star_Rejected")
        else:
            tiers.append("Track2_HigherZ_Compact_Galaxy")
    t2_out["s09_tier"] = tiers
    t2_out.to_parquet(OUT_T2_PQ, index=False)

    # Assemble unified publication catalog (Track 1 Spec-Confirmed + Track 2 Gold/Silver)
    t1_lonely = t1[t1["track1_class"].isin(["Passive_Lonely_cE", "PostStarburst_Lonely_cE"])].copy()
    unified_rows: list[dict[str, Any]] = []
    for r in t1_lonely.itertuples():
        mv = float(r.mr_abs) + (0.25 if r.track1_class == "Passive_Lonely_cE" else 0.20)
        lm = estimate_stellar_mass_bell03(mv, float(r.ls_g_minus_r))
        re_pc = float(r.re_pc_ls)
        sig_s = (10.0**lm) / (2.0 * np.pi * (re_pc**2))
        sig_v = np.sqrt(G_NEWTON_PC_KMS * (10.0**lm) / (5.0 * re_pc))
        unified_rows.append(
            {
                "discovery_track": "Track1_AllSky_SpecConfirmed",
                "s09_tier": f"Track1_Confirmed_{r.track1_class}",
                "source_id": str(r.source_id),
                "euclid_object_id": "",
                "ra": round(float(r.ra), 6),
                "dec": round(float(r.dec), 6),
                "mag_r_or_ie": round(float(r.ls_r_ab), 2),
                "g_minus_r": round(float(r.ls_g_minus_r), 3),
                "z_best": round(float(r.z_use), 5),
                "z_type": "DESI_DR1_spec",
                "p_ce_box_z0p035": 1.0,
                "mv_abs": round(mv, 2),
                "re_arcsec": round(float(r.ls_shape_r), 3),
                "re_pc": round(re_pc, 1),
                "vis_n_sersic": np.nan,
                "vis_q": np.nan,
                "log_mstar_msun": round(lm, 2),
                "sigma_star_msun_pc2": round(sig_s, 1),
                "sigma_v_vir_kms": round(sig_v, 1),
                "spec_dn4000": r.spec_dn4000,
                "spec_ew_hdelta_a": r.spec_ew_hdelta_abs_a,
                "spec_ew_halpha_a": r.spec_ew_halpha_em_a,
                "r_host_kpc": round(float(r.iso3d_nearest_rproj_kpc), 1),
                "nearest_massive_host": str(r.iso3d_nearest_host),
                "pop_class": str(r.track1_class),
                "lit_ce_match": str(r.lit_ce_match),
            }
        )

    for r in t2_out[
        t2_out["s09_tier"].isin(["Track2_Gold_Lonely_cE", "Track2_Silver_Lonely_cE"])
    ].itertuples():
        gr = (
            float(r.ls_g_minus_r)
            if pd.notna(getattr(r, "ls_g_minus_r", np.nan))
            else float(getattr(r, "ps1_g_minus_r", np.nan))
        )
        z_best = float(r.desi_z) if bool(r.is_desi_lowz_gal) else float(r.spx102_zmed)
        unified_rows.append(
            {
                "discovery_track": "Track2_EuclidDR1_SPHEREx",
                "s09_tier": str(r.s09_tier),
                "source_id": str(r.source_id),
                "euclid_object_id": str(int(r.object_id)),
                "ra": round(float(r.ra), 6),
                "dec": round(float(r.dec), 6),
                "mag_r_or_ie": round(float(r.ie_mag), 2),
                "g_minus_r": round(gr, 3) if np.isfinite(gr) else np.nan,
                "z_best": round(z_best, 5),
                "z_type": "DESI_DR1_spec" if bool(r.is_desi_lowz_gal) else "SPHEREx102_Euclid_EAZY",
                "p_ce_box_z0p035": round(float(r.p_ce_box_z0p035), 3),
                "mv_abs": round(float(r.mv_at_zmed), 2),
                "re_arcsec": round(float(r.vis_re_sersic_arcsec), 3),
                "re_pc": round(float(r.re_pc_at_zmed), 1),
                "vis_n_sersic": round(float(r.vis_n_sersic), 2),
                "vis_q": round(float(r.vis_q_sersic), 2),
                "log_mstar_msun": r.log_mstar_msun,
                "sigma_star_msun_pc2": r.sigma_star_msun_pc2,
                "sigma_v_vir_kms": r.sigma_v_vir_kms,
                "spec_dn4000": np.nan,
                "spec_ew_hdelta_a": np.nan,
                "spec_ew_halpha_a": np.nan,
                "r_host_kpc": round(float(r.r_iso_effective_kpc), 1),
                "nearest_massive_host": str(r.iso3d_wide_host),
                "pop_class": str(r.pop_class),
                "lit_ce_match": str(r.lit_ce_match),
            }
        )

    final_cat = pd.DataFrame(unified_rows)
    out_csv = REC_DIR / "s09_final_lonely_ce_catalog.csv"
    final_cat.to_csv(out_csv, index=False)

    t2_csv = REC_DIR / "s09d_2_track2_102ch_eazy_assessment.csv"
    t2_cols = [
        "source_id",
        "object_id",
        "s09_tier",
        "pop_class",
        "ie_mag",
        "has_gaia_match",
        "is_desi_lowz_gal",
        "desi_z",
        "spx102_zmap",
        "spx102_zmed",
        "spx102_dchi2_star",
        "p_z_le_0p035",
        "p_ce_box_z0p035",
        "p_ce_box_allz",
        "mv_at_zmed",
        "vis_re_sersic_arcsec",
        "vis_n_sersic",
        "vis_q_sersic",
        "re_pc_at_zmed",
        "log_mstar_msun",
        "sigma_star_msun_pc2",
        "r_iso_effective_kpc",
        "lit_ce_match",
    ]
    t2_out[[c for c in t2_cols if c in t2_out.columns]].to_csv(t2_csv, index=False)

    fig_path = make_fig04(bench, s06d, t1_lonely, t2_out, sed_cache)
    print("\n=== PHASE 9D-2 FINAL TRACK 2 102-CH SPHEREx ASSESSMENT ===")
    print(t2_out["s09_tier"].value_counts().to_string())
    print("\n=== UNIFIED STAGE 9 LONELY cE DISCOVERY CATALOG ===")
    print(final_cat.to_string(index=False))

    record_outputs(
        outputs=[OUT_T2_PQ, out_csv, t2_csv, fig_path],
        inputs=[TRACK1_PQ, TRACK2_VIS_PQ, BENCH_CE_PQ],
    )


if __name__ == "__main__":
    main()
