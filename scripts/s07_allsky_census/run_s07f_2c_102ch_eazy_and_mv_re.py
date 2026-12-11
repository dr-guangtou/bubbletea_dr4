"""Phase 7F-2C: 102-Channel SPHEREx + Euclid + Optical Flat-Prior EAZY & (M_V, R_e, z) Assessment.

Combines:
  - Stage 7F-1 broadband EAZY screening across all 267 ``v1.2+`` strict ``Option E_core``
    + ``Tier_1_HighProb`` + ``1.5 R_vir`` lonely candidates,
  - Stage 7F-2A Euclid DR1 0.1" VIS 2-D ``AstroPhot`` + ``imcascade`` MGE structural
    modeling and visual/7-yr proper-motion audit of the top 16 brand-new finalists, and
  - Stage 7F-2B deblended 102-channel SPHEREx DR1 forced spectrophotometry (0.75-5.0 um)
    for the 9 visually clean, round, non-binary finalists.

Runs Stage 6B's calibrated ``EAZY_102ch_flat`` (``gamma_cal = 1.0``, ``apply_prior=False``)
+ PHOENIX stellar template chi2 comparison, integrates rest-frame ``(M_V(z), R_e(z))``
trajectories over ``p(z)``, classifies all 16 brand-new finalists, and generates the
publication-grade Phase 7F synthesis figure ``fig07_s07f_euclid_spherex_faint_ucd_hunt.png``.

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07f_2c_finalists_16_unified_v1.parquet``
  - ``records/s07_allsky_census/s07f_finalists_16_unified_assessment.csv``
  - ``figures/s07_allsky_census/fig07_s07f_euclid_spherex_faint_ucd_hunt.png``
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
from analyze_s06d_mag_size_redshift import eval_mv_and_re_pc  # noqa: E402
from run_s06b_eazy_photoz import (  # noqa: E402
    BAND_WL_UM,
    deredden_factor,
    load_manifest,
    pdf_from_lnp,
    run_one_eazy_config,
    summarize_pdf_table,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07f_2c_assess")

S07_DIR = STORAGE_DIR / "s07_allsky"
S06_DIR = STORAGE_DIR / "s06_photoz"
S05_SPX_RESULTS = STORAGE_DIR / "s05_spherex" / "results"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
FIG_DIR = FIGURES_DIR / "s07_allsky_census"

SCREEN_267_PQ = S07_DIR / "s07f_1_euclid_ecore_267_screen_v1.parquet"
VIS_16_PQ = S07_DIR / "s07f_2a_finalists_16_vis_astro_v1.parquet"
S06D_PQ = S06_DIR / "s06d_unified_assessment_v1.parquet"
OUT_PQ = S07_DIR / "s07f_2c_finalists_16_unified_v1.parquet"

CLEAN_ROUND_IDS: list[str] = [
    "4732041378702823680",
    "1129849082027862144",
    "5066960493199232640",
    "4746950928173784832",
    "1682395009750781952",
    "4833772420751989760",
    "4840935635927938944",
    "4772001513906650752",
    "4869836475159439744",
]
BINARY_STAR_IDS: set[str] = {
    "1436092581082701952",
    "2885865285839227136",
    "1702349251713843072",
}
ELONGATED_EXT_IDS: set[str] = {
    "5090832947926503552",
    "2909788292334386176",
    "4846943955874222336",
    "4925457087620273920",
}


def build_102ch_phot_table(
    sub_df: pd.DataFrame, manifest: dict[str, Any]
) -> tuple[pd.DataFrame, dict[str, int], list[str], dict[str, dict[str, Any]]]:
    """Assemble 117-band (Optical + Euclid + 102-ch SPHEREx + unblended WISE) AB uJy table."""
    std_ids = manifest["standard_ids"]
    spx_102 = manifest["spherex_102_channels"]
    sch_wls = np.array([c["wl_um"] for c in spx_102], dtype=float)

    base_bands = [
        "decam_g",
        "decam_r",
        "decam_i",
        "decam_z",
        "ps1_g",
        "ps1_r",
        "ps1_i",
        "ps1_z",
        "ps1_y",
        "euclid_vis",
        "euclid_y",
        "euclid_j",
        "euclid_h",
        "wise_w1",
        "wise_w2",
    ]
    use_bands = list(base_bands) + [c["name"] for c in spx_102]
    band_to_fid: dict[str, int] = {b: int(std_ids[b]) for b in base_bands}
    for crec in spx_102:
        band_to_fid[crec["name"]] = int(crec["filter_id"])

    rows: list[dict[str, Any]] = []
    sed_cache: dict[str, dict[str, Any]] = {}

    for idx_obj, r in sub_df.iterrows():
        sid = str(r["source_id"])
        ebv = float(r["ebv_sf11_med"]) if pd.notna(r.get("ebv_sf11_med")) else 0.02
        rd: dict[str, Any] = {
            "id": int(idx_obj) + 1,
            "source_id": sid,
            "group": "S07F_RoundFinalist",
            "sample_role": "candidate",
            "z_spec": -1.0,
        }
        for b in use_bands:
            rd[f"f_{b}"] = -99.0
            rd[f"e_{b}"] = -99.0

        bb_wls, bb_flx, bb_err = [], [], []
        # 1. Optical Legacy DR10 or PS1
        has_ls = bool(r["has_legacy_match"]) and pd.notna(r.get("ls_r_ab"))
        if has_ls:
            for b in ("g", "r", "i", "z"):
                mag = float(r.get(f"ls_{b}_ab", np.nan))
                snr = float(r.get(f"ls_{b}_snr", np.nan))
                if np.isfinite(mag) and 10.0 < mag < 26.0:
                    f_ujy = 10.0 ** ((23.9 - mag) / 2.5)
                    e_stat = (f_ujy / snr) if (np.isfinite(snr) and snr > 1.0) else (0.10 * f_ujy)
                    e_tot = float(np.hypot(e_stat, 0.03 * f_ujy))
                    rd[f"f_decam_{b}"] = f_ujy
                    rd[f"e_decam_{b}"] = e_tot
                    bb_wls.append(BAND_WL_UM[f"decam_{b}"])
                    bb_flx.append(f_ujy)
                    bb_err.append(e_tot)
        else:
            for b in ("g", "r", "i", "z", "y"):
                fl = float(r.get(f"f_ps1_{b}_ujy", np.nan))
                er = float(r.get(f"e_ps1_{b}_ujy", np.nan))
                if np.isfinite(fl) and fl > 0 and np.isfinite(er) and er > 0:
                    fac = deredden_factor(BAND_WL_UM[f"ps1_{b}"], ebv)
                    f_c = fl * fac
                    e_tot = float(np.hypot(er * fac, 0.03 * f_c))
                    rd[f"f_ps1_{b}"] = f_c
                    rd[f"e_ps1_{b}"] = e_tot
                    bb_wls.append(BAND_WL_UM[f"ps1_{b}"])
                    bb_flx.append(f_c)
                    bb_err.append(e_tot)

        # 2. Euclid DR1 VIS + NISP Y/J/H
        for bname, fc, ec in (
            ("euclid_vis", "flux_detection_total", "fluxerr_detection_total"),
            ("euclid_y", "flux_y_templfit", "fluxerr_y_templfit"),
            ("euclid_j", "flux_j_templfit", "fluxerr_j_templfit"),
            ("euclid_h", "flux_h_templfit", "fluxerr_h_templfit"),
        ):
            fl = float(r.get(fc, np.nan))
            er = float(r.get(ec, np.nan))
            if np.isfinite(fl) and fl > 0:
                fac = deredden_factor(BAND_WL_UM[bname], ebv)
                f_c = fl * fac
                e_raw = er * fac if (np.isfinite(er) and er > 0) else 0.03 * f_c
                e_tot = float(np.hypot(e_raw, 0.03 * f_c))
                rd[f"f_{bname}"] = f_c
                rd[f"e_{bname}"] = e_tot
                bb_wls.append(BAND_WL_UM[bname])
                bb_flx.append(f_c)
                bb_err.append(e_tot)

        # 3. Deblended 102-ch SPHEREx per-exposure spectrophotometry
        exp_pq = S05_SPX_RESULTS / f"per_exposure_{sid}.parquet"
        spx_wls, spx_flx, spx_err = [], [], []
        f_spx_3p3, e_spx_3p3 = np.nan, np.nan
        n_spx_ch = 0
        if exp_pq.exists():
            pe = pd.read_parquet(exp_pq)
            if "screen_reason" in pe.columns:
                sr = pe["screen_reason"].fillna("").astype(str).str.strip()
                pe = pe[sr == ""].copy()
            fl_col = "flux_model_ujy" if "flux_model_ujy" in pe.columns else "flux_ujy"
            er_col = "flux_model_err_ujy" if "flux_model_err_ujy" in pe.columns else "flux_err_ujy"
            pe = pe[
                np.isfinite(pe["cwave_um"])
                & np.isfinite(pe[fl_col])
                & np.isfinite(pe[er_col])
                & (pe[er_col] > 0)
            ].copy()
            if not pe.empty:
                cwave = pe["cwave_um"].to_numpy(dtype=float)
                fl_e = pe[fl_col].to_numpy(dtype=float)
                er_e = pe[er_col].to_numpy(dtype=float)
                nearest_ch = np.argmin(np.abs(cwave[:, None] - sch_wls[None, :]), axis=1)
                for ch_i, crec in enumerate(spx_102):
                    sel = (nearest_ch == ch_i) & (
                        np.abs(cwave - crec["wl_um"]) <= 1.2 * crec["bandwidth_um"]
                    )
                    if not np.any(sel):
                        continue
                    fx = fl_e[sel]
                    ex = er_e[sel]
                    w = 1.0 / (ex**2)
                    fm = float(np.sum(w * fx) / np.sum(w))
                    ef = float(1.0 / np.sqrt(np.sum(w)))
                    es = float(np.std(fx, ddof=1) / np.sqrt(len(fx))) if len(fx) >= 3 else 0.0
                    fac = deredden_factor(crec["wl_um"], ebv)
                    f_c = fm * fac
                    e_c = float(np.hypot(max(ef, es) * fac, 0.05 * max(abs(f_c), 5.0)))
                    rd[f"f_{crec['name']}"] = f_c
                    rd[f"e_{crec['name']}"] = e_c
                    spx_wls.append(float(crec["wl_um"]))
                    spx_flx.append(f_c)
                    spx_err.append(e_c)
                    n_spx_ch += 1

                # Compute 3.1-3.6 um reference for WISE blend check
                m33 = (cwave >= 3.1) & (cwave <= 3.6)
                if np.any(m33):
                    w33 = 1.0 / (er_e[m33] ** 2)
                    f_spx_3p3 = float(np.sum(w33 * fl_e[m33]) / np.sum(w33)) * deredden_factor(
                        3.35, ebv
                    )
                    e_spx_3p3 = float(1.0 / np.sqrt(np.sum(w33)))

        # 4. unWISE W1/W2 (include only if consistent with deblended SPHEREx 3.3 um)
        w1_blended = False
        if has_ls and pd.notna(r.get("ls_w1_ab")) and pd.notna(r.get("ls_w1_snr")):
            m_w1 = float(r["ls_w1_ab"])
            s_w1 = float(r["ls_w1_snr"])
            if 10.0 < m_w1 < 24.0 and s_w1 >= 3.0:
                f_w1 = 10.0 ** ((23.9 - m_w1) / 2.5)
                e_w1 = float(np.hypot(f_w1 / s_w1, 0.05 * f_w1))
                if np.isfinite(f_spx_3p3) and np.isfinite(e_spx_3p3):
                    diff_sig = (f_w1 - f_spx_3p3) / np.hypot(e_w1, max(e_spx_3p3, 1.0))
                    if diff_sig > 3.0 and (f_w1 / max(f_spx_3p3, 1.0) > 1.5):
                        w1_blended = True
                if not w1_blended:
                    rd["f_wise_w1"] = f_w1
                    rd["e_wise_w1"] = e_w1
                    bb_wls.append(BAND_WL_UM["wise_w1"])
                    bb_flx.append(f_w1)
                    bb_err.append(e_w1)
                    if pd.notna(r.get("ls_w2_ab")) and pd.notna(r.get("ls_w2_snr")):
                        m_w2 = float(r["ls_w2_ab"])
                        s_w2 = float(r["ls_w2_snr"])
                        if 10.0 < m_w2 < 24.0 and s_w2 >= 3.0:
                            f_w2 = 10.0 ** ((23.9 - m_w2) / 2.5)
                            e_w2 = float(np.hypot(f_w2 / s_w2, 0.05 * f_w2))
                            rd["f_wise_w2"] = f_w2
                            rd["e_wise_w2"] = e_w2
                            bb_wls.append(BAND_WL_UM["wise_w2"])
                            bb_flx.append(f_w2)
                            bb_err.append(e_w2)

        rd["n_spx_channels"] = n_spx_ch
        rd["w1_blended_vs_spx"] = w1_blended
        rows.append(rd)
        sed_cache[sid] = {
            "bb_wls": np.asarray(bb_wls, dtype=float),
            "bb_flx": np.asarray(bb_flx, dtype=float),
            "bb_err": np.asarray(bb_err, dtype=float),
            "spx_wls": np.asarray(spx_wls, dtype=float),
            "spx_flx": np.asarray(spx_flx, dtype=float),
            "spx_err": np.asarray(spx_err, dtype=float),
            "n_spx_ch": n_spx_ch,
            "w1_blended": w1_blended,
        }

    return pd.DataFrame(rows), band_to_fid, use_bands, sed_cache


def make_fig07(
    screen_267: pd.DataFrame,
    unified_16: pd.DataFrame,
    s06d: pd.DataFrame,
    zgrid: np.ndarray,
    pdf_map: dict[str, np.ndarray],
    sed_cache: dict[str, dict[str, Any]],
) -> Path:
    """Build 4-panel publication-grade synthesis figure for Phase 7F."""
    use_paper_style()
    fig = plt.figure(figsize=(15.2, 11.4))
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.0, 1.05], wspace=0.28, hspace=0.32, figure=fig)

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # Panel (a): Full 267-candidate Stage 7F-1 triage in z_EAZY vs G mag
    u_map = unified_16.set_index("source_id")
    is_top16 = screen_267["source_id"].isin(u_map.index)
    bg = screen_267[~is_top16]
    ax_a.scatter(
        bg["phot_g_mean_mag"],
        bg["eazy_cal_zmap"],
        s=20,
        color="#95A5A6",
        alpha=0.55,
        edgecolors="none",
        label=rf"Other $v1.2+$ strict $E_{{\mathrm{{core}}}}$ ($N={len(bg)}$)",
    )
    cat_styles = [
        ("Resolved_Binary_Star", "x", "#7F8C8D", 55, r"VIS-resolved binary star ($N=3$)"),
        ("Extended_or_Elongated_Galaxy", "s", "#E67E22", 48, r"Extended/elongated galaxy ($N=4$)"),
        ("Compact_Galaxy_z0p04_0p25", "o", "#2E86C1", 52, r"Round compact $z\gtrsim 0.04$ galaxy"),
        (
            "Top_Local_UCD_Finalist",
            "*",
            "#C0392B",
            155,
            r"Top local-UCD finalist ($P_{\mathrm{UCD}}\ge 0.15$)",
        ),
    ]
    for cname, mk, col, sz, lbl in cat_styles:
        sub = unified_16[unified_16["s07f_verdict"] == cname]
        if len(sub) == 0:
            continue
        z_show = np.where(sub["spx102_zmed"].notna(), sub["spx102_zmed"], sub["eazy_cal_zmap"])
        ax_a.scatter(
            sub["phot_g_mean_mag"],
            z_show,
            s=sz,
            marker=mk,
            color=col,
            edgecolors="black" if mk != "x" else None,
            linewidths=0.7 if mk != "x" else 1.4,
            zorder=6 if mk == "*" else 5,
            label=rf"{lbl} ($N={len(sub)}$)" if "N=" not in lbl else lbl,
        )
    ax_a.axhline(0.05, color="#1F2937", linestyle="--", linewidth=1.1)
    ax_a.set_xlim(18.9, 21.6)
    ax_a.set_ylim(-0.01, 0.52)
    ax_a.set_xlabel(r"Gaia DR4 $G$ magnitude")
    ax_a.set_ylabel(r"Flat-prior EAZY $z_{\mathrm{phot}}$ (102-ch where available)")
    ax_a.set_title(
        r"Stage 7F Triage of All 267 $v1.2+$ Strict $E_{\mathrm{core}}$ Lonely Candidates",
        fontsize=10.5,
    )
    ax_a.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=8.8 if False else 9.0)
    add_panel_label(ax_a, "(a)", loc="upper right", pill=True)

    # Panel (b): (M_V, R_e) physical-space plane (Posterior probability in UCD box)
    # Draw UCD box and cE box
    ax_b.add_patch(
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
    ax_b.add_patch(
        plt.Rectangle(
            (-19.5, 100.0),
            5.5,
            500.0,
            facecolor="#EBF5FB",
            edgecolor="#2471A3",
            linewidth=1.2,
            linestyle=":",
            alpha=0.45,
            zorder=1,
            label=r"cE / compact galaxy box",
        )
    )
    # Stage 6 reference controls (Fornax UCDs at true 18 Mpc + Stage 6 bright science compact gals)
    s6_ucd = s06d[s06d["sample_role"] == "control_ucd"]
    s6_sci = s06d[s06d["sample_role"] == "science"]
    ax_b.scatter(
        s6_ucd["mv_at_18mpc"],
        s6_ucd["re_pc_at_18mpc"],
        s=42,
        marker="^",
        color="#1E8449",
        edgecolors="black",
        linewidths=0.4,
        alpha=0.90,
        label=rf"Fornax UCD controls ($N={len(s6_ucd)}$)",
        zorder=4,
    )
    ax_b.scatter(
        s6_sci["mv_at_zmed"],
        s6_sci["re_pc_at_zmed"],
        s=36,
        marker="D",
        color="#7D3C98",
        alpha=0.72,
        label=rf"Stage 6 bright $G\le 20.05$ compact gals ($N={len(s6_sci)}$)",
        zorder=4,
    )
    # Plot the 9 Stage 7F-2C round SPHEREx-verified finalists with 68% z-trajectories
    round_df = unified_16[unified_16["source_id"].isin(CLEAN_ROUND_IDS)].copy()
    label_offsets = {
        "4732041378702823680": (20, -24),
        "4833772420751989760": (26, -12),
        "5066960493199232640": (-95, 18),
    }
    for _, r in round_df.iterrows():
        sid = str(r["source_id"])
        is_top = r["s07f_verdict"] == "Top_Local_UCD_Finalist"
        col = "#C0392B" if is_top else "#2E86C1"
        mk = "*" if is_top else "o"
        sz = 190 if is_top else 60
        ax_b.plot(
            [r["mv_z16"], r["mv_z84"]],
            [r["re_pc_z16"], r["re_pc_z84"]],
            color=col,
            linewidth=1.7 if is_top else 1.0,
            alpha=0.80,
            zorder=5,
        )
        ax_b.scatter(
            [r["mv_zmed"]],
            [r["re_pc_zmed"]],
            s=sz,
            marker=mk,
            color=col,
            edgecolors="black",
            linewidths=0.7,
            zorder=7 if is_top else 6,
        )
        if sid in label_offsets:
            dx, dy = label_offsets[sid]
            ax_b.annotate(
                rf"$\ldots${sid[-6:]} ($P_{{\mathrm{{UCD}}}}={r['p_ucd_box']:.2f}$)",
                xy=(r["mv_zmed"], r["re_pc_zmed"]),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=9.0,
                color="#7B241C",
                arrowprops={"arrowstyle": "-", "color": "#7B241C", "lw": 0.9},
                bbox={
                    "boxstyle": "round,pad=0.16",
                    "facecolor": "white",
                    "edgecolor": "#E6B0AA",
                    "alpha": 0.90,
                },
            )
    ax_b.set_yscale("log")
    ax_b.set_xlim(-22.5, -8.5)
    ax_b.set_ylim(4.0, 2800.0)
    ax_b.invert_xaxis()
    ax_b.set_xlabel(r"Rest-frame absolute magnitude $M_V$ (mag)")
    ax_b.set_ylabel(r"Physical half-light radius $R_e$ (pc)")
    ax_b.set_title(
        r"$(M_V, R_e)$ Trajectories (16--84\% $p(z)$) for 9 SPHEREx-Verified Finalists",
        fontsize=10.5,
    )
    ax_b.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=9.0)
    add_panel_label(ax_b, "(b)", loc="upper right", pill=True)

    # Panel (c): 102-ch SPHEREx + Optical + Euclid SEDs for top 5 round finalists
    top5 = round_df.sort_values(["p_ucd_box", "spx102_p_lt_0p020"], ascending=False).head(5)
    palette = ["#C0392B", "#1F618D", "#1E8449", "#8E44AD", "#D35400"]
    for idx_k, (_, r) in enumerate(top5.iterrows()):
        sid = str(r["source_id"])
        sc = sed_cache[sid]
        col = palette[idx_k % len(palette)]
        # Normalize each SED at Euclid I_E (~0.71 um) and apply clean vertical log offset
        ref_f = (
            float(r["flux_detection_total"]) if pd.notna(r.get("flux_detection_total")) else 25.0
        )
        scale = (10.0 ** (0.45 * (4 - idx_k))) / max(ref_f, 1.0)
        if len(sc["spx_wls"]) > 0:
            # Bin 102 channels into clean weighted 12-bin points for visual clarity + faint raw dots
            sw, sf, se = sc["spx_wls"], sc["spx_flx"], sc["spx_err"]
            pos = sf > 0
            ax_c.scatter(sw[pos], sf[pos] * scale, s=8, color=col, alpha=0.25, edgecolors="none")
            edges = np.geomspace(0.75, 4.9, 13)
            bw, bf, be = [], [], []
            for lo, hi in zip(edges[:-1], edges[1:], strict=True):
                m = (sw >= lo) & (sw < hi) & (se > 0)
                if m.sum() >= 2:
                    wt = 1.0 / (se[m] ** 2)
                    fm = float(np.sum(wt * sf[m]) / np.sum(wt))
                    em = float(1.0 / np.sqrt(np.sum(wt)))
                    if fm > 0:
                        bw.append(float(np.median(sw[m])))
                        bf.append(fm * scale)
                        be.append(em * scale)
            ax_c.errorbar(
                bw,
                bf,
                yerr=be,
                fmt="o",
                markersize=3.8,
                color=col,
                alpha=0.75,
                elinewidth=0.8,
                capsize=1.5,
            )
        ord_bb = np.argsort(sc["bb_wls"])
        lbl_c = (
            rf"$\ldots${sid[-6:]}: $z_{{102}}={r['spx102_zmed']:.3f}$, "
            rf"$P_{{\mathrm{{UCD}}}}={r['p_ucd_box']:.2f}$"
        )
        ax_c.errorbar(
            sc["bb_wls"][ord_bb],
            sc["bb_flx"][ord_bb] * scale,
            yerr=sc["bb_err"][ord_bb] * scale,
            fmt="s-",
            markersize=4.5,
            linewidth=1.1,
            color=col,
            label=lbl_c,
        )
    ax_c.set_xscale("log")
    ax_c.set_yscale("log")
    ax_c.set_xlim(0.38, 5.2)
    ax_c.set_xlabel(r"Observed wavelength ($\mu$m)")
    ax_c.set_ylabel(r"Normalized $f_\nu$ (offset for clarity)")
    ax_c.set_title(
        r"Optical + Euclid + 102-ch SPHEREx DR1 SEDs (Top 5 Round Finalists)", fontsize=10.5
    )
    ax_c.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=9.0)
    add_panel_label(ax_c, "(c)", loc="upper right", pill=True)

    # Panel (d): Calibrated 102-ch p(z) posteriors for the same top 5 round finalists
    for idx_k, (_, r) in enumerate(top5.iterrows()):
        sid = str(r["source_id"])
        col = palette[idx_k % len(palette)]
        pdf = pdf_map[sid]
        pdf_norm = pdf / max(float(np.max(pdf)), 1e-12)
        lbl_d = (
            rf"$\ldots${sid[-6:]} ($z_{{\mathrm{{MAP}}}}={r['spx102_zmap']:.3f}$, "
            rf"$P_{{<.02}}={r['spx102_p_lt_0p020']:.2f}$, "
            rf"$\Delta\chi^2_*={r['spx102_dchi2_star']:+.0f}$)"
        )
        ax_d.plot(
            zgrid,
            pdf_norm,
            color=col,
            linewidth=1.8 if idx_k == 0 else 1.35,
            label=lbl_d,
        )
    ax_d.axvspan(
        0.0, 0.02, color="#D4EFDF", alpha=0.55, label=r"Local volume ($z < 0.02$, $D < 88$\,Mpc)"
    )
    ax_d.set_xlim(0.0, 0.30)
    ax_d.set_ylim(0.0, 1.12)
    ax_d.set_xlabel(r"Redshift $z$ (flat-prior {\tt EAZY\_102ch\_flat})")
    ax_d.set_ylabel(r"Peak-normalized posterior $p(z)$")
    ax_d.set_title(
        r"102-ch SPHEREx Flat-Prior $p(z)$ \& Posterior Probability in UCD Box", fontsize=10.5
    )
    ax_d.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=9.0)
    add_panel_label(ax_d, "(d)", loc="upper left", pill=True)

    out_png = FIG_DIR / "fig07_s07f_euclid_spherex_faint_ucd_hunt.png"
    save_png(fig, out_png, dpi=300)
    plt.close(fig)
    logger.info("Saved figure %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    screen_267 = pd.read_parquet(SCREEN_267_PQ)
    screen_267["source_id"] = screen_267["source_id"].astype(str)
    vis_16 = pd.read_parquet(VIS_16_PQ)
    vis_16["source_id"] = vis_16["source_id"].astype(str)
    s06d = pd.read_parquet(S06D_PQ)

    round_df = vis_16[vis_16["source_id"].isin(CLEAN_ROUND_IDS)].copy().reset_index(drop=True)
    manifest = load_manifest()
    phot_102, band_to_fid, use_bands, sed_cache = build_102ch_phot_table(round_df, manifest)

    cache_res = S07_DIR / "s07f_2c_eazy102_res_v1.parquet"
    cache_npz = S07_DIR / "s07f_2c_eazy102_raw_v1.npz"
    if cache_res.exists() and cache_npz.exists():
        res_102 = pd.read_parquet(cache_res)
        npz_c = np.load(cache_npz)
        zgrid = npz_c["zgrid"]
        lnp_102 = npz_c["lnp_102"]
        logger.info("Loaded cached 102-ch EAZY fit for %d finalists.", len(res_102))
    else:
        logger.info(
            "Running calibrated EAZY_102ch_flat + PHOENIX on %d clean round finalists...",
            len(round_df),
        )
        res_102, zgrid, lnp_102, _, _ = run_one_eazy_config(
            "s07f_2c_102ch_flat",
            phot_102,
            use_bands,
            band_to_fid,
            apply_prior=False,
            run_phoenix=True,
        )
        res_102.to_parquet(cache_res, index=False)
        np.savez_compressed(cache_npz, zgrid=zgrid, lnp_102=lnp_102)
    cal_102 = summarize_pdf_table(
        phot_102[["source_id", "z_spec"]].copy(),
        zgrid,
        lnp_102,
        gamma=1.0,  # Exact Stage 6B calibrated temperature for eazy_102ch_flat
        prefix="spx102",
    ).drop(columns=["z_spec"])
    pdf_arr = pdf_from_lnp(zgrid, lnp_102, gamma=1.0)
    dz = np.diff(zgrid)

    pdf_map: dict[str, np.ndarray] = {}
    phys_rows: list[dict[str, Any]] = []
    for i, r in round_df.iterrows():
        sid = str(r["source_id"])
        pdf = pdf_arr[i]
        pdf_map[sid] = pdf
        sc = sed_cache[sid]
        ord_bb = np.argsort(sc["bb_wls"])
        sed_wls = sc["bb_wls"][ord_bb]
        sed_mags = 23.9 - 2.5 * np.log10(np.maximum(sc["bb_flx"][ord_bb], 1e-6))

        re_arcsec = float(r["vis_re_mge_star"])
        mv_grid, re_pc_grid = eval_mv_and_re_pc(zgrid, re_arcsec, sed_wls, sed_mags)
        in_ucd = (
            (mv_grid >= -14.0) & (mv_grid <= -9.0) & (re_pc_grid >= 5.0) & (re_pc_grid <= 120.0)
        )
        in_ce = (
            (mv_grid >= -19.5) & (mv_grid < -14.0) & (re_pc_grid >= 100.0) & (re_pc_grid <= 600.0)
        )
        p_ucd = float(np.sum(0.5 * (pdf[:-1] * in_ucd[:-1] + pdf[1:] * in_ucd[1:]) * dz))
        p_ce = float(np.sum(0.5 * (pdf[:-1] * in_ce[:-1] + pdf[1:] * in_ce[1:]) * dz))

        z16 = float(cal_102.at[i, "spx102_z16"])
        zmed = float(cal_102.at[i, "spx102_zmed"])
        z84 = float(cal_102.at[i, "spx102_z84"])
        mv_pts, re_pts = eval_mv_and_re_pc(np.array([z16, zmed, z84]), re_arcsec, sed_wls, sed_mags)

        phys_rows.append(
            {
                "source_id": sid,
                "n_spx_channels": int(sc["n_spx_ch"]),
                "w1_blended_vs_spx": bool(sc["w1_blended"]),
                "spx102_nusefilt": int(res_102.at[i, "s07f_2c_102ch_flat_nusefilt"]),
                "spx102_chi2_best": round(float(res_102.at[i, "s07f_2c_102ch_flat_chi2_best"]), 2),
                "spx102_dchi2_star": round(float(res_102.at[i, "dchi2_star_minus_gal"]), 2),
                "spx102_star_teff": float(res_102.at[i, "phoenix_star_teff"]),
                "mv_z16": round(float(mv_pts[0]), 2),
                "mv_zmed": round(float(mv_pts[1]), 2),
                "mv_z84": round(float(mv_pts[2]), 2),
                "re_pc_z16": round(float(re_pts[0]), 1),
                "re_pc_zmed": round(float(re_pts[1]), 1),
                "re_pc_z84": round(float(re_pts[2]), 1),
                "p_ucd_box": round(p_ucd, 4),
                "p_ce_box": round(p_ce, 4),
            }
        )

    phys_df = pd.DataFrame(phys_rows).merge(cal_102, on="source_id", how="left")
    unified = vis_16.merge(phys_df, on="source_id", how="left")

    def _classify(r: pd.Series) -> str:
        sid = str(r["source_id"])
        if sid in BINARY_STAR_IDS:
            return "Resolved_Binary_Star"
        if sid in ELONGATED_EXT_IDS:
            return "Extended_or_Elongated_Galaxy"
        if pd.notna(r["spx102_dchi2_star"]) and float(r["spx102_dchi2_star"]) < 0.0:
            return "Cool_Star_SED_Preferred"
        if (
            pd.notna(r["p_ucd_box"])
            and float(r["p_ucd_box"]) >= 0.15
            and float(r["vis_re_mge_star"]) >= 0.065
        ):
            return "Top_Local_UCD_Finalist"
        return "Compact_Galaxy_z0p04_0p25"

    unified["s07f_verdict"] = unified.apply(_classify, axis=1)
    unified.to_parquet(OUT_PQ, index=False)

    csv_cols = [
        "source_id",
        "ra",
        "dec",
        "s07f_verdict",
        "phot_g_mean_mag",
        "euclid_ie_mag",
        "euclid_ye_minus_he",
        "ls_g_minus_r",
        "ls_z_minus_w1_ab",
        "vis_re_mge_star",
        "vis_q_mge_star",
        "vis_dbic_mge_star",
        "euclid_gaia_disp_mas",
        "nearest_host_name",
        "nearest_host_sep_rvir",
        "eazy_cal_zmap",
        "eazy_cal_p_lt_0p020",
        "n_spx_channels",
        "spx102_zmap",
        "spx102_zmed",
        "spx102_z16",
        "spx102_z84",
        "spx102_p_lt_0p007",
        "spx102_p_lt_0p020",
        "spx102_p_lt_0p050",
        "spx102_dchi2_star",
        "mv_zmed",
        "re_pc_zmed",
        "p_ucd_box",
        "p_ce_box",
    ]
    out_csv = REC_DIR / "s07f_finalists_16_unified_assessment.csv"
    unified[csv_cols].to_csv(out_csv, index=False)

    fig_path = make_fig07(screen_267, unified, s06d, zgrid, pdf_map, sed_cache)

    print("\n=== PHASE 7F UNIFIED ASSESSMENT OF ALL 16 BRAND-NEW FINALISTS ===")
    show = [
        "source_id",
        "s07f_verdict",
        "phot_g_mean_mag",
        "vis_re_mge_star",
        "vis_q_mge_star",
        "euclid_gaia_disp_mas",
        "n_spx_channels",
        "spx102_zmap",
        "spx102_zmed",
        "spx102_p_lt_0p020",
        "spx102_dchi2_star",
        "mv_zmed",
        "re_pc_zmed",
        "p_ucd_box",
    ]
    print(unified[show].to_string(index=False))

    record_outputs(
        outputs=[OUT_PQ, out_csv, fig_path],
        inputs=[SCREEN_267_PQ, VIS_16_PQ, S06D_PQ],
    )


if __name__ == "__main__":
    main()
