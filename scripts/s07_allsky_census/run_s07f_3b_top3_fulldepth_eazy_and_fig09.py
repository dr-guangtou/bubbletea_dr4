"""Phase 7F-3B: Full-Depth (All D1-D6) SPHEREx 102-Ch EAZY Refit, Before/After Comparison & Fig 09.

Re-runs calibrated ``EAZY_102ch_flat`` (``gamma_cal = 1.0``, ``apply_prior=False``)
and PHOENIX stellar template chi2 comparison on the three premier faint local-UCD
finalists using their full-depth Option B SPHEREx stacks (481 + 384 + 417 exposures),
compares directly against the earlier 34-exposure pass (from ``_34exp_backup.parquet``),
updates ``s07f_finalists_16_unified_assessment.csv``, and generates the 3x3 full-depth
diagnostic figure ``fig09_s07f_top3_fulldepth_spherex_seds.png``.

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07f_3b_top3_fulldepth_comparison_v1.parquet``
  - ``records/s07_allsky_census/s07f_top3_fulldepth_spherex_comparison.csv``
  - ``figures/s07_allsky_census/fig09_s07f_top3_fulldepth_spherex_seds.png``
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
from astropy.io import fits

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import FIGURES_DIR, PROJECT_ROOT, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import add_panel_label, add_scale_bar, save_png, use_paper_style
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
from run_s06c_2d_structure_fits import prepare_vis_stamp  # noqa: E402
from run_s07f_2c_102ch_eazy_and_mv_re import build_102ch_phot_table  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07f_3b_fulldepth_eazy")

S07_DIR = STORAGE_DIR / "s07_allsky"
VIS_DIR = S07_DIR / "s07f_vis_bundles"
S05_SPX_RESULTS = STORAGE_DIR / "s05_spherex" / "results"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
FIG_DIR = FIGURES_DIR / "s07_allsky_census"

UNIFIED_16_PQ = S07_DIR / "s07f_2c_finalists_16_unified_v1.parquet"
OLD_102_NPZ = S07_DIR / "s07f_2c_eazy102_raw_v1.npz"
OLD_102_RES = S07_DIR / "s07f_2c_eazy102_res_v1.parquet"
OUT_PQ = S07_DIR / "s07f_3b_top3_fulldepth_comparison_v1.parquet"

TOP3_IDS: list[str] = [
    "4732041378702823680",
    "4833772420751989760",
    "5066960493199232640",
]

DET_BANDS: list[tuple[str, float, float]] = [
    ("D1", 0.75, 1.11),
    ("D2", 1.11, 1.64),
    ("D3", 1.64, 2.42),
    ("D4", 2.42, 3.82),
    ("D56", 3.82, 5.00),
]


def measure_detector_snrs(exp_pq: Path) -> dict[str, Any]:
    """Measure per-detector stacked flux and S/N from a SPHEREx per-exposure table."""
    pe = pd.read_parquet(exp_pq)
    if "screen_reason" in pe.columns:
        sr = pe["screen_reason"].fillna("").astype(str).str.strip()
        pe = pe[sr == ""].copy()
    if "reject_reason" in pe.columns:
        rr = pe["reject_reason"].fillna("").astype(str).str.strip()
        pe = pe[rr == ""].copy()
    fl = pe["flux_model_ujy"].to_numpy(dtype=float)
    er = pe["flux_model_err_ujy"].to_numpy(dtype=float)
    wl = pe["cwave_um"].to_numpy(dtype=float)
    ok = np.isfinite(fl) & np.isfinite(er) & (er > 0) & np.isfinite(wl)
    fl, er, wl = fl[ok], er[ok], wl[ok]
    out: dict[str, Any] = {"n_exp_used": int(len(fl))}
    for name, lo, hi in DET_BANDS:
        m = (wl >= lo) & (wl < hi)
        if not np.any(m):
            out[f"{name}_flux"] = np.nan
            out[f"{name}_err"] = np.nan
            out[f"{name}_snr"] = np.nan
            out[f"{name}_n"] = 0
            continue
        w = 1.0 / (er[m] ** 2)
        fm = float(np.sum(w * fl[m]) / np.sum(w))
        em = float(1.0 / np.sqrt(np.sum(w)))
        out[f"{name}_flux"] = round(fm, 1)
        out[f"{name}_err"] = round(em, 1)
        out[f"{name}_snr"] = round(fm / em, 1) if em > 0 else np.nan
        out[f"{name}_n"] = int(m.sum())
    return out


def make_fig09(
    top3_df: pd.DataFrame,
    comp_df: pd.DataFrame,
    zgrid: np.ndarray,
    pdf_new_map: dict[str, np.ndarray],
    pdf_old_map: dict[str, np.ndarray],
    sed_cache: dict[str, dict[str, Any]],
) -> Path:
    """Create 3x3 full-depth SPHEREx + Euclid VIS + before/after p(z) diagnostic figure."""
    use_paper_style()
    fig = plt.figure(figsize=(15.6, 12.6))
    gs = gridspec.GridSpec(
        3, 3, width_ratios=[1.0, 2.25, 1.25], wspace=0.22, hspace=0.34, figure=fig
    )

    comp_map = comp_df.set_index("source_id")
    panel_idx = 0
    letters = ["(a)", "(b)", "(c)", "(d)", "(e)", "(f)", "(g)", "(h)", "(i)"]

    for r_idx, (_, r) in enumerate(top3_df.iterrows()):
        sid = str(r["source_id"])
        cr = comp_map.loc[sid]
        sc = sed_cache[sid]

        # Col 0: Euclid DR1 0.1" VIS cutout
        ax_img = fig.add_subplot(gs[r_idx, 0])
        with fits.open(VIS_DIR / f"s07f_vis_bundle_{sid}.fits") as hdul:
            sci_101 = np.asarray(hdul["SCI"].data, dtype=np.float64)
            rms_101 = np.asarray(hdul["RMS"].data, dtype=np.float64)
            flg_101 = np.asarray(hdul["FLAG"].data, dtype=np.int32)
        sci, _, _, _, sky_rms = prepare_vis_stamp(sci_101, rms_101, flg_101)
        soft = max(2.0 * sky_rms, 1e-4)
        disp = np.arcsinh(sci / soft)
        vmin = np.arcsinh(-1.5 * sky_rms / soft)
        vmax = float(np.nanpercentile(disp, 99.7))
        ax_img.imshow(
            disp,
            origin="lower",
            cmap="magma",
            vmin=vmin,
            vmax=max(vmax, vmin + 1.0),
            extent=[-2.55, 2.55, -2.55, 2.55],
        )
        ax_img.plot(0.0, 0.0, "+", color="#00FFFF", markersize=7, markeredgewidth=0.9, alpha=0.85)
        add_scale_bar(ax_img, length_arcsec=1.0, location="lower left", on_dark=True, fontsize=9.0)
        ax_img.set_xticks([])
        ax_img.set_yticks([])
        ax_img.set_title(
            rf"\#{r_idx + 1}: \texttt{{...{sid[-6:]}}} ($G={r['phot_g_mean_mag']:.2f}$)",
            fontsize=10.0,
            pad=5,
        )
        ax_img.text(
            0.04,
            0.96,
            rf"$R_e={r['vis_re_mge_star']:.3f}''$, $q={r['vis_q_mge_star']:.2f}$"
            + "\n"
            + rf"$\Delta\theta_{{7\mathrm{{yr}}}}={r['euclid_gaia_disp_mas']:.1f}$\,mas",
            transform=ax_img.transAxes,
            ha="left",
            va="top",
            fontsize=9.0,
            color="white",
            bbox={
                "boxstyle": "round,pad=0.18",
                "facecolor": "black",
                "edgecolor": "none",
                "alpha": 0.68,
            },
        )
        add_panel_label(ax_img, letters[panel_idx], loc="upper right", on_dark=True, pill=True)
        panel_idx += 1

        # Col 1: Full-depth 0.4-5.0 um SED (Legacy + Euclid + full-depth SPHEREx)
        ax_sed = fig.add_subplot(gs[r_idx, 1])
        sw, sf, se = sc["spx_wls"], sc["spx_flx"], sc["spx_err"]
        # Plot individual 102-ch LVF points lightly
        ok_s = np.isfinite(sf) & np.isfinite(se) & (se > 0)
        ax_sed.errorbar(
            sw[ok_s],
            sf[ok_s],
            yerr=se[ok_s],
            fmt=".",
            color="#5DADE2",
            alpha=0.35,
            elinewidth=0.5,
            markersize=3.5,
            zorder=2,
            label=rf"102-ch SPHEREx LVFs ($N_{{\mathrm{{ch}}}}={int(cr['n_spx_channels_full'])}$)",
        )
        # Re-bin into 16 clean inverse-variance weighted medium bins across 0.75-4.9 um
        edges = np.geomspace(0.75, 4.95, 17)
        bw, bf, be = [], [], []
        for lo, hi in zip(edges[:-1], edges[1:], strict=True):
            m = ok_s & (sw >= lo) & (sw < hi)
            if m.sum() >= 2:
                wt = 1.0 / (se[m] ** 2)
                fm = float(np.sum(wt * sf[m]) / np.sum(wt))
                em = float(1.0 / np.sqrt(np.sum(wt)))
                bw.append(float(np.median(sw[m])))
                bf.append(fm)
                be.append(em)
        lbl_bin = (
            rf"Full-depth SPHEREx binned ($N_{{\mathrm{{exp}}}}={int(cr['full_n_exp_used'])}$)"
        )
        ax_sed.errorbar(
            bw,
            bf,
            yerr=be,
            fmt="o",
            color="#1B4F72",
            markerfacecolor="#2E86C1",
            markeredgecolor="#1B2631",
            markersize=5.2,
            elinewidth=1.2,
            capsize=2.0,
            zorder=5,
            label=lbl_bin,
        )
        # Plot Legacy DR10 + Euclid VIS/Y/J/H + unWISE broadband anchors
        ord_bb = np.argsort(sc["bb_wls"])
        ax_sed.errorbar(
            sc["bb_wls"][ord_bb],
            sc["bb_flx"][ord_bb],
            yerr=sc["bb_err"][ord_bb],
            fmt="s-",
            color="#C0392B",
            markerfacecolor="#E74C3C",
            markeredgecolor="black",
            markersize=5.5,
            linewidth=1.1,
            zorder=6,
            label=r"Legacy DR10 + Euclid VIS/NISP (+WISE)",
        )
        ax_sed.axhline(0.0, color="#7F8C8D", linestyle=":", linewidth=0.8)
        # Mark diagnostic rest-frame 1.6 um H- bump and 2.3 um CO break at z_med
        z_m = float(cr["full_zmed"])
        ax_sed.axvline(
            1.60 * (1.0 + z_m), color="#1E8449", linestyle="--", linewidth=0.95, alpha=0.8
        )
        ax_sed.axvline(
            2.30 * (1.0 + z_m), color="#884EA0", linestyle="--", linewidth=0.95, alpha=0.8
        )

        ymax = max(float(np.nanpercentile(sc["bb_flx"], 100)) * 1.65, 65.0)
        ymin = -0.18 * ymax
        ax_sed.set_xscale("log")
        ax_sed.set_xlim(0.38, 5.2)
        ax_sed.set_ylim(ymin, ymax)
        ax_sed.text(
            1.60 * (1.0 + z_m) * 1.03,
            ymax * 0.92,
            r"$1.6\,\mu$m H$^-$",
            color="#1E8449",
            fontsize=9.0,
            va="top",
        )
        ax_sed.text(
            2.30 * (1.0 + z_m) * 1.03,
            ymax * 0.92,
            r"$2.3\,\mu$m CO",
            color="#884EA0",
            fontsize=9.0,
            va="top",
        )
        snr_badge = (
            rf"Stacked S/N: D1={cr['full_D1_snr']:.1f}, D2={cr['full_D2_snr']:.1f}, "
            rf"D3={cr['full_D3_snr']:.1f}, D4={cr['full_D4_snr']:.1f}, "
            rf"D5--6={cr['full_D56_snr']:.1f}"
        )
        ax_sed.set_title(snr_badge, fontsize=9.5, pad=5)
        ax_sed.set_ylabel(r"$f_\nu$ ($\mu$Jy)")
        if r_idx == 0:
            ax_sed.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=9.0)
        if r_idx == 2:
            ax_sed.set_xlabel(r"Observed wavelength ($\mu$m)")
        add_panel_label(ax_sed, letters[panel_idx], loc="upper left", pill=True)
        panel_idx += 1

        # Col 2: Before (34 exp) vs After (full depth) calibrated p(z)
        ax_pz = fig.add_subplot(gs[r_idx, 2])
        p_old = pdf_old_map[sid]
        p_new = pdf_new_map[sid]
        lbl_old = (
            rf"34-exp ($z_{{\mathrm{{med}}}}={cr['old34_zmed']:.3f}$, "
            rf"$P_{{\mathrm{{UCD}}}}={cr['old34_p_ucd_box']:.2f}$)"
        )
        lbl_new = (
            rf"Full {int(cr['full_n_exp_used'])}-exp "
            rf"($z_{{\mathrm{{med}}}}={cr['full_zmed']:.3f}$, "
            rf"$P_{{\mathrm{{UCD}}}}={cr['full_p_ucd_box']:.2f}$)"
        )
        ax_pz.plot(
            zgrid,
            p_old / max(float(np.max(p_old)), 1e-12),
            color="#7F8C8D",
            linestyle="--",
            linewidth=1.4,
            label=lbl_old,
        )
        ax_pz.plot(
            zgrid,
            p_new / max(float(np.max(p_new)), 1e-12),
            color="#C0392B",
            linewidth=2.0,
            label=lbl_new,
        )
        ax_pz.axvspan(0.0, 0.02, color="#D4EFDF", alpha=0.55)
        ax_pz.set_xlim(0.0, 0.22)
        ax_pz.set_ylim(0.0, 1.15)
        pz_title = (
            rf"$z_{{\mathrm{{MAP}}}}={cr['full_zmap']:.3f}$, "
            rf"$P_{{<.02}}={cr['full_p_lt_0p020']:.2f}$, "
            rf"$\Delta\chi^2_*={cr['full_dchi2_star']:+.1f}$"
        )
        ax_pz.set_title(pz_title, fontsize=9.5, pad=5)
        ax_pz.set_ylabel(r"Normalized $p(z)$")
        if r_idx == 2:
            ax_pz.set_xlabel(r"Redshift $z$ ({\tt EAZY\_102ch\_flat})")
        ax_pz.legend(loc="upper right", frameon=True, framealpha=0.93, fontsize=9.0)
        add_panel_label(ax_pz, letters[panel_idx], loc="upper left", pill=True)
        panel_idx += 1

    fig.suptitle(
        r"Phase 7F-3: Full-Depth SPHEREx ($384\text{--}481$ Exposures) "
        r"Verification of Top 3 Faint Lonely-UCD Finalists",
        fontsize=12.5,
        y=0.975,
    )
    out_png = FIG_DIR / "fig09_s07f_top3_fulldepth_spherex_seds.png"
    save_png(fig, out_png, dpi=300)
    plt.close(fig)
    logger.info("Saved full-depth SED figure to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    u16 = pd.read_parquet(UNIFIED_16_PQ)
    u16["source_id"] = u16["source_id"].astype(str)
    top3 = u16[u16["source_id"].isin(TOP3_IDS)].copy()
    order_map = {sid: i for i, sid in enumerate(TOP3_IDS)}
    top3["_ord"] = top3["source_id"].map(order_map)
    top3 = top3.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)

    # Load old 34-exp EAZY posteriors for direct before/after plotting
    old_res = pd.read_parquet(OLD_102_RES)
    old_res["source_id"] = old_res["source_id"].astype(str)
    old_npz = np.load(OLD_102_NPZ)
    old_zgrid = old_npz["zgrid"]
    old_pdfs = pdf_from_lnp(old_zgrid, old_npz["lnp_102"], gamma=1.0)
    pdf_old_map = {
        str(old_res.at[i, "source_id"]): old_pdfs[i]
        for i in range(len(old_res))
        if str(old_res.at[i, "source_id"]) in TOP3_IDS
    }

    manifest = load_manifest()
    phot_full, band_to_fid, use_bands, sed_cache = build_102ch_phot_table(top3, manifest)

    cache_res = S07_DIR / "s07f_3b_eazy102_fulldepth_res_v1.parquet"
    cache_npz = S07_DIR / "s07f_3b_eazy102_fulldepth_raw_v1.npz"
    if cache_res.exists() and cache_npz.exists():
        res_full = pd.read_parquet(cache_res)
        npz_c = np.load(cache_npz)
        zgrid = npz_c["zgrid"]
        lnp_full = npz_c["lnp_full"]
        logger.info(
            "Loaded cached full-depth EAZY_102ch_flat results for %d targets.", len(res_full)
        )
    else:
        logger.info("Running calibrated full-depth EAZY_102ch_flat + PHOENIX on top 3 finalists...")
        res_full, zgrid, lnp_full, _, _ = run_one_eazy_config(
            "s07f_3b_fulldepth_102ch_flat",
            phot_full,
            use_bands,
            band_to_fid,
            apply_prior=False,
            run_phoenix=True,
        )
        res_full.to_parquet(cache_res, index=False)
        np.savez_compressed(cache_npz, zgrid=zgrid, lnp_full=lnp_full)

    cal_full = summarize_pdf_table(
        phot_full[["source_id", "z_spec"]].copy(),
        zgrid,
        lnp_full,
        gamma=1.0,
        prefix="full",
    ).drop(columns=["z_spec"])
    pdf_new = pdf_from_lnp(zgrid, lnp_full, gamma=1.0)
    dz = np.diff(zgrid)
    pdf_new_map: dict[str, np.ndarray] = {}

    rows: list[dict[str, Any]] = []
    for i, r in top3.iterrows():
        sid = str(r["source_id"])
        pdf = pdf_new[i]
        pdf_new_map[sid] = pdf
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

        z16 = float(cal_full.at[i, "full_z16"])
        zmed = float(cal_full.at[i, "full_zmed"])
        z84 = float(cal_full.at[i, "full_z84"])
        mv_pts, re_pts = eval_mv_and_re_pc(np.array([z16, zmed, z84]), re_arcsec, sed_wls, sed_mags)

        old_snr = measure_detector_snrs(
            S05_SPX_RESULTS / f"per_exposure_{sid}_34exp_backup.parquet"
        )
        new_snr = measure_detector_snrs(S05_SPX_RESULTS / f"per_exposure_{sid}.parquet")

        rec: dict[str, Any] = {
            "source_id": sid,
            "phot_g_mean_mag": round(float(r["phot_g_mean_mag"]), 3),
            "vis_re_mge_star": round(re_arcsec, 3),
            "vis_q_mge_star": round(float(r["vis_q_mge_star"]), 3),
            "euclid_gaia_disp_mas": round(float(r["euclid_gaia_disp_mas"]), 2),
            "old34_n_exp_used": old_snr["n_exp_used"],
            "full_n_exp_used": new_snr["n_exp_used"],
            "n_spx_channels_full": int(sc["n_spx_ch"]),
            "w1_blended_vs_spx_full": bool(sc["w1_blended"]),
            "old34_zmap": round(float(r["spx102_zmap"]), 4),
            "old34_zmed": round(float(r["spx102_zmed"]), 4),
            "old34_p_lt_0p020": round(float(r["spx102_p_lt_0p020"]), 4),
            "old34_p_ucd_box": round(float(r["p_ucd_box"]), 4),
            "old34_dchi2_star": round(float(r["spx102_dchi2_star"]), 2),
            "full_zmap": round(float(cal_full.at[i, "full_zmap"]), 4),
            "full_zmed": round(zmed, 4),
            "full_z16": round(z16, 4),
            "full_z84": round(z84, 4),
            "full_p_lt_0p007": round(float(cal_full.at[i, "full_p_lt_0p007"]), 4),
            "full_p_lt_0p020": round(float(cal_full.at[i, "full_p_lt_0p020"]), 4),
            "full_p_lt_0p050": round(float(cal_full.at[i, "full_p_lt_0p050"]), 4),
            "full_dchi2_star": round(float(res_full.at[i, "dchi2_star_minus_gal"]), 2),
            "full_mv_zmed": round(float(mv_pts[1]), 2),
            "full_re_pc_zmed": round(float(re_pts[1]), 1),
            "full_p_ucd_box": round(p_ucd, 4),
            "full_p_ce_box": round(p_ce, 4),
        }
        for dname, _, _ in DET_BANDS:
            rec[f"old34_{dname}_snr"] = old_snr[f"{dname}_snr"]
            rec[f"full_{dname}_flux"] = new_snr[f"{dname}_flux"]
            rec[f"full_{dname}_err"] = new_snr[f"{dname}_err"]
            rec[f"full_{dname}_snr"] = new_snr[f"{dname}_snr"]
        rows.append(rec)

    comp_df = pd.DataFrame(rows)
    comp_df.to_parquet(OUT_PQ, index=False)
    out_csv = REC_DIR / "s07f_top3_fulldepth_spherex_comparison.csv"
    comp_df.to_csv(out_csv, index=False)

    fig_path = make_fig09(top3, comp_df, zgrid, pdf_new_map, pdf_old_map, sed_cache)

    print("\n=== FULL-DEPTH SPHEREx OPTION B (BEFORE 34-EXP VS AFTER 384-481-EXP) ===")
    show = [
        "source_id",
        "old34_n_exp_used",
        "full_n_exp_used",
        "full_D2_snr",
        "full_D3_snr",
        "full_D4_snr",
        "old34_zmed",
        "full_zmap",
        "full_zmed",
        "full_p_lt_0p020",
        "full_dchi2_star",
        "full_mv_zmed",
        "full_re_pc_zmed",
        "full_p_ucd_box",
    ]
    print(comp_df[show].to_string(index=False))

    record_outputs(
        outputs=[OUT_PQ, out_csv, fig_path],
        inputs=[UNIFIED_16_PQ],
    )


if __name__ == "__main__":
    main()
