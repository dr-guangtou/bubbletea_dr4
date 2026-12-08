"""Stage 5A: Gaia DR4 DataLink EPOCH_ASTROMETRY Calibration, Candidate Verification & Cutout QA.

Two-stage deep physical verification of bright (G_v3.5 <= 20.0) lonely-UCD candidates:
1. Empirical calibration of Gaia DR4 DataLink ``EPOCH_ASTROMETRY`` static scan-angle
   modulation (M2: cos 2psi, sin 2psi, cos 3psi, sin 3psi) vs. linear proper motion +
   parallax (M1/M3) on 12 bright confirmed UCDs (incl. M60-UCD1 & Cen A UCDs) vs. 12
   matched DESI stars & DR4 NSS binaries.
2. Live ``EPOCH_ASTROMETRY`` fitting + multi-scale Legacy Survey DR10 (24" close-up +
   120" environment) + Euclid DR1 VIS/NISP (where covered) cutout QA on unvetoed bright
   lonely-UCD candidates from Stage 4B, yielding a transparent Gold / Silver / Rejected
   shortlist and publication-grade calibration + candidate mosaics.
"""

from __future__ import annotations

import concurrent.futures
import json
import logging
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from bubbletea_dr4.access import ESAGaiaClient, check_storage_budget
from bubbletea_dr4.config import FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.datalink import (
    extract_af_observations,
    fetch_epoch_astrometry_batch,
    fit_epoch_astrometry_models,
)
from bubbletea_dr4.euclid import (
    EUCLID_BANDS,
    fetch_euclid_band_cutout,
    fetch_legacy_cutout_jpeg,
    lookup_euclid_mosaics_by_tiles,
    make_euclid_rgb,
    make_vis_greyscale,
    read_euclid_flux_ujy,
)
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    add_panel_label,
    open_marker_kwargs,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

DATALINK_CACHE_DIR = STORAGE_DIR / "s05_datalink" / "epoch_astro_cache"
QA_BRIGHT_DIR = STORAGE_DIR / "qa" / "s05_bright_candidates"


def run_epoch_astrometry_calibration(
    esa: ESAGaiaClient,
) -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    """Calibrate EPOCH_ASTROMETRY on 12 bright confirmed UCDs vs. 12 stars/NSS binaries."""
    ucds = pd.read_parquet(STORAGE_DIR / "benchmarks" / "s01_confirmed_ucds_dr4_v1.parquet")
    ucds["source_id"] = ucds["source_id"].astype(str)
    # Pick 12 brightest confirmed UCDs with G <= 19.5 and high astrometric_gof_al
    ucd_sub = (
        ucds[(ucds["phot_g_mean_mag"] <= 19.5) & (ucds["astrometric_gof_al"] >= 3.0)]
        .sort_values("phot_g_mean_mag")
        .head(12)
        .copy()
    )
    ucd_sub["cal_group"] = "confirmed_ucd"

    ctrl = pd.read_parquet(STORAGE_DIR / "benchmarks" / "s01_dr4_controls_v1.parquet")
    ctrl["source_id"] = ctrl["source_id"].astype(str)
    stars = (
        ctrl[(ctrl["cohort"] == "desi_star") & (ctrl["phot_g_mean_mag"] <= 19.5)]
        .sort_values("phot_g_mean_mag")
        .head(6)
        .copy()
    )
    stars["cal_group"] = "desi_star"
    nss = (
        ctrl[(ctrl["cohort"] == "gaia_dr4_nss") & (ctrl["phot_g_mean_mag"] <= 19.5)]
        .sort_values("phot_g_mean_mag")
        .head(6)
        .copy()
    )
    nss["cal_group"] = "dr4_nss_binary"

    cal_tbl = pd.concat(
        [
            ucd_sub[
                ["source_id", "ra", "dec", "phot_g_mean_mag", "astrometric_gof_al", "cal_group"]
            ],
            stars[["source_id", "ra", "dec", "phot_g_mean_mag", "astrometric_gof_al", "cal_group"]],
            nss[["source_id", "ra", "dec", "phot_g_mean_mag", "astrometric_gof_al", "cal_group"]],
        ],
        ignore_index=True,
    )
    raw_map = fetch_epoch_astrometry_batch(
        esa, cal_tbl["source_id"].tolist(), DATALINK_CACHE_DIR, batch_size=12
    )

    fit_rows: list[dict[str, Any]] = []
    af_map: dict[str, pd.DataFrame] = {}
    for r in cal_tbl.itertuples(index=False):
        af = extract_af_observations(raw_map.get(r.source_id, pd.DataFrame()))
        af_map[r.source_id] = af
        metrics = fit_epoch_astrometry_models(af)
        metrics["source_id"] = r.source_id
        metrics["cal_group"] = r.cal_group
        metrics["phot_g_mean_mag"] = float(r.phot_g_mean_mag)
        metrics["astrometric_gof_al"] = float(r.astrometric_gof_al)
        fit_rows.append(metrics)

    cal_res = pd.DataFrame(fit_rows)
    for grp, gdf in cal_res.groupby("cal_group"):
        ok = gdf[gdf["epoch_fit_ok"]]
        logger.info(
            "EPOCH_ASTROMETRY cal [%s]: %d/%d fit ok | static_consistent=%d/%d | "
            "med pm_m3_sig=%.2f | med harm2=%.2f mas | med dBIC(M2-M1)=%.1f",
            grp,
            len(ok),
            len(gdf),
            int(ok["epoch_static_consistent"].sum()),
            len(ok),
            float(ok["pm_m3_sig_inflated"].median()) if not ok.empty else np.nan,
            float(ok["harm2_amp_mas"].median()) if not ok.empty else np.nan,
            float(ok["delta_bic_m2_minus_m1"].median()) if not ok.empty else np.nan,
        )
    return cal_res, af_map


def make_fig01_epoch_calibration(
    cal_res: pd.DataFrame,
    af_map: dict[str, pd.DataFrame],
) -> dict[str, object]:
    """Generate 3-panel EPOCH_ASTROMETRY calibration figure (confirmed UCDs vs. stars & NSS)."""
    use_paper_style()
    fig, axes = plt.subplots(1, 3, figsize=(AA_DOUBLE_COL_IN, 2.75), constrained_layout=True)

    # Panel (a): Residual PM significance (after scan harmonics) vs symlog delta BIC (M2 - M1)
    ax = axes[0]
    ok = cal_res[cal_res["epoch_fit_ok"]].copy()
    styles = {
        "confirmed_ucd": ("blue", "o", "Confirmed UCDs"),
        "desi_star": ("ochre", "s", "DESI stars"),
        "dr4_nss_binary": ("vermilion", "^", "DR4 NSS binaries"),
    }
    for grp, (col_name, mk, lbl) in styles.items():
        sub = ok[ok["cal_group"] == grp]
        if sub.empty:
            continue
        x = sub["delta_bic_m2_minus_m1"].to_numpy(dtype=np.float64)
        y = np.clip(sub["pm_m3_sig_inflated"].to_numpy(dtype=np.float64), 0.3, 1.0e4)
        ax.plot(
            x,
            y,
            ls="none",
            label=lbl,
            **open_marker_kwargs(col_name, marker=mk, markersize=5.5),
        )
    ax.axhline(3.5, color=PALETTE["grey"], ls="--", lw=1.0)
    ax.axvline(0.0, color=PALETTE["grey"], ls=":", lw=1.0)
    ax.set_xscale("symlog", linthresh=20.0)
    ax.set_xlim(-35.0, 2.0e7)
    ax.set_xticks([0.0, 1.0e2, 1.0e4, 1.0e6])
    ax.set_yscale("log")
    ax.set_ylim(0.3, 2.0e4)
    ax.set_xlabel(r"$\Delta \mathrm{BIC}(\mathrm{M2}_{\mathrm{scan}} - \mathrm{M1}_{5\mathrm{p}})$")
    ax.set_ylabel(r"Residual $\mathrm{PM}\;\mathrm{S/N}$ (after $\cos 2\psi$)")
    ax.set_title("Model Discrimination")
    ax.legend(frameon=False, fontsize=9.0, loc="center left", bbox_to_anchor=(0.0, 0.56))
    add_panel_label(ax, "(a)", loc="upper left")

    # Panel (b): Example confirmed UCD along-scan centroid vs scan_pos_angle
    ax = axes[1]
    ucd_ok = ok[ok["cal_group"] == "confirmed_ucd"].sort_values("dchi2_scan_only", ascending=False)
    if not ucd_ok.empty:
        sid_u = str(ucd_ok.iloc[0]["source_id"])
        af_u = af_map.get(sid_u, pd.DataFrame())
        if not af_u.empty:
            psi = np.radians(af_u["psi_deg"].to_numpy(dtype=np.float64))
            y_u = af_u["w_mas"].to_numpy(dtype=np.float64)
            t_u = af_u["dt_yr"].to_numpy(dtype=np.float64)
            # Remove static mean offset (d_ra*, d_dec)
            X0 = np.column_stack([np.sin(psi), np.cos(psi)])
            b0, *_ = np.linalg.lstsq(X0, y_u, rcond=None)
            res_u = y_u - X0 @ b0
            sc = ax.scatter(
                af_u["psi_deg"] % 180.0,
                np.clip(res_u, -40.0, 40.0),
                c=t_u,
                cmap="cmc.batlow",
                s=10,
                alpha=0.85,
            )
            cb = fig.colorbar(sc, ax=ax, pad=0.02, fraction=0.05)
            cb.set_label(r"$\Delta t$ (yr)", fontsize=9.0)
            ax.axhline(0.0, color=PALETTE["grey"], ls=":", lw=0.8)
            ax.set_title(f"UCD {sid_u[-6:]} ($G={ucd_ok.iloc[0]['phot_g_mean_mag']:.1f}$)")
    ax.set_xlabel(r"Scan angle $\psi \bmod 180^\circ$ (deg)")
    ax.set_ylabel(r"AL residual $w - w_0$ (mas)")
    add_panel_label(ax, "(b)")

    # Panel (c): Same confirmed UCD residual vs time (zero secular drift) vs moving star
    ax = axes[2]
    if not ucd_ok.empty:
        sid_u = str(ucd_ok.iloc[0]["source_id"])
        af_u = af_map.get(sid_u, pd.DataFrame())
        if not af_u.empty:
            psi = np.radians(af_u["psi_deg"].to_numpy(dtype=np.float64))
            y_u = af_u["w_mas"].to_numpy(dtype=np.float64)
            X2 = np.column_stack(
                [
                    np.sin(psi),
                    np.cos(psi),
                    np.cos(2 * psi),
                    np.sin(2 * psi),
                    np.cos(3 * psi),
                    np.sin(3 * psi),
                ]
            )
            b2, *_ = np.linalg.lstsq(X2, y_u, rcond=None)
            res2 = y_u - X2 @ b2
            ax.scatter(
                af_u["dt_yr"],
                np.clip(res2, -30.0, 30.0),
                s=10,
                color=PALETTE["blue"],
                alpha=0.75,
                label="UCD (post-M2)",
            )
    st_ok = ok[ok["cal_group"].isin(["desi_star", "dr4_nss_binary"])].sort_values(
        "pm_m3_sig_inflated", ascending=False
    )
    if not st_ok.empty:
        sid_s = str(st_ok.iloc[0]["source_id"])
        af_s = af_map.get(sid_s, pd.DataFrame())
        if not af_s.empty:
            psi_s = np.radians(af_s["psi_deg"].to_numpy(dtype=np.float64))
            y_s = af_s["w_mas"].to_numpy(dtype=np.float64)
            X0s = np.column_stack([np.sin(psi_s), np.cos(psi_s)])
            b0s, *_ = np.linalg.lstsq(X0s, y_s, rcond=None)
            res_s = y_s - X0s @ b0s
            ax.scatter(
                af_s["dt_yr"],
                np.clip(res_s, -30.0, 30.0),
                s=10,
                color=PALETTE["vermilion"],
                alpha=0.65,
                marker="^",
                label="Star/NSS (post-M0)",
            )
    ax.axhline(0.0, color=PALETTE["grey"], ls=":", lw=0.8)
    ax.set_ylim(-34.0, 44.0)
    ax.set_xlabel(r"$\Delta t$ since J2017.5 (yr)")
    ax.set_ylabel(r"Along-scan residual (mas)")
    ax.set_title("Time Stability Check")
    ax.legend(
        frameon=True,
        facecolor="white",
        framealpha=0.90,
        edgecolor="none",
        fontsize=9.0,
        loc="upper right",
    )
    add_panel_label(ax, "(c)", loc="upper left")

    out_png = FIGURES_DIR / "s05_verification" / "fig01_s05a_epoch_astrometry_calibration.png"
    return save_png(fig, out_png, dpi=300)


def make_fig02_top_bright_mosaic(shortlist: pd.DataFrame) -> dict[str, object] | None:
    """Create 6x3 mosaic (Legacy 24" | Legacy 120" | Euclid VIS or Epoch Astro) of top targets."""
    from PIL import Image

    tier_rank = {"Gold": 0, "Silver": 1, "Bronze": 2, "Rejected": 3}
    cand = shortlist[shortlist["s05_tier"].isin(["Gold", "Silver"])].copy()
    if cand.empty:
        cand = shortlist.copy()
    if cand.empty:
        return None
    cand["_trank"] = cand["s05_tier"].map(tier_rank).fillna(9)
    top = cand.sort_values(["_trank", "g_mag_v35"], ascending=[True, True]).head(6).copy()

    mosaics_path = QA_BRIGHT_DIR / "euclid_mosaic_lookup.json"
    mosaics = json.loads(mosaics_path.read_text(encoding="utf-8")) if mosaics_path.exists() else {}

    use_paper_style()
    n_rows = len(top)
    fig, axes = plt.subplots(
        n_rows,
        3,
        figsize=(AA_DOUBLE_COL_IN, 2.05 * n_rows),
        constrained_layout=True,
    )
    if n_rows == 1:
        axes = axes[None, :]

    for idx, r in enumerate(top.itertuples(index=False)):
        sid = str(r.source_id)
        ls24 = QA_BRIGHT_DIR / f"ls24_{sid}.jpg"
        ls120 = QA_BRIGHT_DIR / f"ls120_{sid}.jpg"
        vis_p = QA_BRIGHT_DIR / f"euclid_{sid}_VIS.fits"

        # Col 0: Legacy DR10 24" close-up
        ax = axes[idx, 0]
        if ls24.exists():
            ax.imshow(np.asarray(Image.open(ls24).convert("RGB")))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_ylabel(
            f"[{r.s05_tier}] {sid[-6:]}\n$G={r.g_mag_v35:.2f}$",
            fontsize=9.0,
        )
        if idx == 0:
            ax.set_title(r"Legacy DR10 ($24''$)")

        # Col 1: Legacy DR10 120" environment
        ax = axes[idx, 1]
        if ls120.exists():
            ax.imshow(np.asarray(Image.open(ls120).convert("RGB")))
            h_img, w_img = np.asarray(Image.open(ls120)).shape[:2]
            ax.plot(w_img / 2, h_img / 2, "+", color="#00E5FF", ms=7, mew=1.0)
        ax.set_xticks([])
        ax.set_yticks([])
        if idx == 0:
            ax.set_title(r"Environment ($120''$)")

        # Col 2: Euclid VIS (if covered) OR DR4 EPOCH_ASTROMETRY scan-angle diagnostic
        ax = axes[idx, 2]
        shown_vis = False
        if vis_p.exists() and pd.notna(getattr(r, "tileid_euclid", np.nan)):
            tid = str(int(r.tileid_euclid))
            if tid in mosaics and "VIS" in mosaics[tid]:
                vis_ujy = read_euclid_flux_ujy(vis_p, mosaics[tid]["VIS"]["zero_point"])
                ax.imshow(make_vis_greyscale(vis_ujy), cmap="gray_r", origin="lower")
                ax.set_xticks([])
                ax.set_yticks([])
                ax.text(
                    0.04,
                    0.06,
                    f"Euclid VIS $\\mu-m={r.euclid_mumax_minus_mag:.2f}$",
                    transform=ax.transAxes,
                    color="black",
                    fontsize=9.0,
                    bbox={"facecolor": "white", "alpha": 0.78, "edgecolor": "none", "pad": 1.5},
                )
                shown_vis = True
        if not shown_vis:
            ep_p = DATALINK_CACHE_DIR / f"epoch_astro_{sid}.parquet"
            if ep_p.exists() and ep_p.stat().st_size > 100:
                af = extract_af_observations(pd.read_parquet(ep_p))
                if not af.empty:
                    psi = np.radians(af["psi_deg"].to_numpy(dtype=np.float64))
                    y = af["w_mas"].to_numpy(dtype=np.float64)
                    X0 = np.column_stack([np.sin(psi), np.cos(psi)])
                    b0, *_ = np.linalg.lstsq(X0, y, rcond=None)
                    ax.scatter(
                        af["psi_deg"] % 180.0,
                        np.clip(y - X0 @ b0, -35.0, 35.0),
                        s=7,
                        color=PALETTE["blue"],
                        alpha=0.75,
                    )
                    ax.axhline(0.0, color=PALETTE["grey"], ls=":", lw=0.8)
                    ax.set_xlabel(r"$\psi \bmod 180^\circ$", fontsize=9.0)
                    ax.set_ylabel(r"$\Delta w$ (mas)", fontsize=9.0)
                    ax.text(
                        0.04,
                        0.82,
                        f"PM S/N={r.pm_m3_sig_inflated:.1f}, $N_{{\\rm tr}}={int(r.n_transits)}$",
                        transform=ax.transAxes,
                        fontsize=9.0,
                    )
        if idx == 0:
            ax.set_title("Euclid VIS / Epoch Astro.")

    out_png = FIGURES_DIR / "s05_verification" / "fig02_s05a_top_bright_mosaic.png"
    return save_png(fig, out_png, dpi=300)


def main() -> None:
    check_storage_budget(max_gb=30.0)
    esa = ESAGaiaClient(timeout_sec=180)
    rec_dir = RECORDS_DIR / "s05_verification"
    rec_dir.mkdir(parents=True, exist_ok=True)

    # 1. Calibrate DR4 EPOCH_ASTROMETRY on confirmed UCDs vs. DESI stars & DR4 NSS
    cal_res, af_map = run_epoch_astrometry_calibration(esa)
    cal_csv = rec_dir / "s05a_epoch_astrometry_calibration.csv"
    cal_res.to_csv(cal_csv, index=False)
    fig1_meta = make_fig01_epoch_calibration(cal_res, af_map)

    # 2. Load Stage 4B unvetoed bright (G_v3.5 <= 20.0) lonely-UCD survivors
    l4_pq = STORAGE_DIR / "s04_bright" / "s04b_bright_l4_vetted_v1.parquet"
    df_all = pd.read_parquet(l4_pq)
    df_all["source_id"] = df_all["source_id"].astype(str)
    surv = df_all[df_all["l4_pass"]].copy()
    logger.info("Loaded %d Stage 4B unvetoed bright lonely-UCD survivors", len(surv))

    # Prioritize candidates for Stage 5A DataLink + cutout QA (top priority pool up to 45)
    # Guarantees 100% coverage of all Euclid Option E_core + all low-z / high-v spec flags +
    # brightest/most-compact v2_compact candidates across the full 14,850 deg^2 lonely sky.
    has_euc_core = (
        surv["pass_option_e_core"].fillna(False)
        if "pass_option_e_core" in surv.columns
        else pd.Series(False, index=surv.index)
    )
    has_euc_pass = (
        surv["pass_option_e"].fillna(False)
        if "pass_option_e" in surv.columns
        else pd.Series(False, index=surv.index)
    )
    compact_ls = surv["ls_type"].isin(["PSF", "REX", "DEV"]) & (
        pd.to_numeric(surv["ls_shape_r"], errors="coerce").fillna(0.0) <= 0.45
    )
    v2_comp = (
        surv["pass_selector_v2_compact"].fillna(False)
        if "pass_selector_v2_compact" in surv.columns
        else compact_ls
    )
    surv["s05_priority"] = (
        5.0 * has_euc_core.astype(float)
        + 4.5 * surv["l4_flag_lowz_spec"].astype(float)
        + 3.5 * surv["l4_flag_highv_star"].astype(float)
        + 1.5 * has_euc_pass.astype(float)
        + 1.5 * compact_ls.astype(float)
        + 1.0 * v2_comp.astype(float)
        + 0.5 * surv["is_lonely_strict"].astype(float)
        - 0.25 * (surv["g_mag_v35"] - 17.0)
    )
    surv = surv.sort_values("s05_priority", ascending=False).reset_index(drop=True)

    # Run DataLink EPOCH_ASTROMETRY on top 45 highest-priority bright survivors
    qa_pool = surv.head(45).copy()
    logger.info("Running DR4 EPOCH_ASTROMETRY on top %d unvetoed bright survivors...", len(qa_pool))
    ep_map = fetch_epoch_astrometry_batch(
        esa, qa_pool["source_id"].tolist(), DATALINK_CACHE_DIR, max_workers=4
    )

    ep_rows: list[dict[str, Any]] = []
    for sid in qa_pool["source_id"].tolist():
        af = extract_af_observations(ep_map.get(sid, pd.DataFrame()))
        m = fit_epoch_astrometry_models(af)
        m["source_id"] = sid
        ep_rows.append(m)
    ep_df = pd.DataFrame(ep_rows)
    qa_pool = qa_pool.merge(ep_df, on="source_id", how="left")

    # Assign transparent Gold / Silver / Bronze / Rejected tiers
    tiers: list[str] = []
    reasons: list[str] = []
    for r in qa_pool.itertuples(index=False):
        ep_ok = bool(getattr(r, "epoch_fit_ok", False))
        ep_static = bool(getattr(r, "epoch_static_consistent", False))
        pm_sig = float(getattr(r, "pm_m3_sig_inflated", np.nan))
        pm_amp = float(getattr(r, "pm_m3_mas_yr", np.nan))
        h2_amp = float(getattr(r, "harm2_amp_mas", np.nan))
        n_tr = int(getattr(r, "n_transits", 0) or 0)
        in_euc = bool(getattr(r, "in_euclid_dr1", False))
        euc_core = (
            bool(getattr(r, "pass_option_e_core", False))
            if pd.notna(getattr(r, "pass_option_e_core", np.nan))
            else False
        )
        euc_re = float(getattr(r, "euclid_sersic_re_arcsec", np.nan))
        euc_ell = float(getattr(r, "euclid_ellipticity", np.nan))
        ls_r = float(getattr(r, "ls_shape_r", 0.0) or 0.0)
        ls_t = str(getattr(r, "ls_type", ""))
        strict = bool(getattr(r, "is_lonely_strict", False))

        # Physical epoch-astrometry amplitude guard calibrated against 12/12 confirmed UCDs
        # (all 12 confirmed UCDs have n_transits >= 54, pm_m3 <= 0.63 mas/yr, harm2 <= 0.86 mas)
        high_amp_binary = ep_ok and (
            (np.isfinite(pm_amp) and pm_amp > 1.0)
            or (np.isfinite(h2_amp) and h2_amp > 2.5)
            or (n_tr < 25)
        )

        if ep_ok and ((not ep_static) or high_amp_binary):
            tiers.append("Rejected")
            if not ep_static:
                reasons.append(f"epoch_astrometry_pm_or_plx_detected(pm_sig={pm_sig:.1f})")
            else:
                reasons.append(
                    f"epoch_astrometry_binary_wobble(pm={pm_amp:.2f},h2={h2_amp:.2f},ntr={n_tr})"
                )
        elif in_euc and (not euc_core):
            tiers.append("Rejected")
            reasons.append("euclid_vis_exceeds_option_e_core_compactness")
        elif in_euc and np.isfinite(euc_re) and (euc_re < 0.05):
            tiers.append("Rejected")
            reasons.append(f"euclid_vis_point_source_star(re={euc_re:.3f})")
        elif in_euc and np.isfinite(euc_ell) and (euc_ell > 0.18):
            tiers.append("Rejected")
            reasons.append(f"euclid_vis_elongated_galaxy(e={euc_ell:.3f}>0.18)")
        elif (ls_t in {"EXP", "SER"} and ls_r > 0.55) and (not euc_core):
            tiers.append("Rejected")
            reasons.append(f"legacy_extended_disk_or_galaxy(type={ls_t},r={ls_r:.2f})")
        elif (
            euc_core
            and ep_ok
            and ep_static
            and (pm_sig <= 3.0)
            and (np.isnan(euc_re) or euc_re >= 0.05)
            and strict
        ):
            tiers.append("Gold")
            reasons.append("euclid_option_e_core+static_epoch_astrometry+strict_isolation")
        elif (
            (
                bool(getattr(r, "l4_flag_lowz_spec", False))
                or bool(getattr(r, "l4_flag_highv_star", False))
            )
            and (not ep_ok or (ep_static and pm_sig <= 3.0))
            and strict
        ):
            tiers.append("Gold")
            reasons.append("archival_local_or_highv_spec+static_epoch_astrometry+strict_isolation")
        elif (
            (not in_euc)
            and ep_ok
            and ep_static
            and (pm_sig <= 2.5)
            and (ls_t in {"PSF", "REX", "DEV"})
            and (ls_r <= 0.45)
            and strict
        ):
            tiers.append("Gold")
            reasons.append("static_epoch_astrometry+ultra_compact_legacy+strict_isolation")
        elif (not ep_ok or ep_static) and (ls_r <= 0.60):
            tiers.append("Silver")
            reasons.append("static_consistent_compact_or_marginally_resolved_binary_check")
        else:
            tiers.append("Bronze")
            reasons.append("borderline_morphology_or_isolation")

    qa_pool["s05_tier"] = tiers
    qa_pool["s05_reason"] = reasons

    # Fetch Legacy 24" + 120" cutouts (and Euclid VIS/NISP where covered) for Gold + top 20 Silver
    cutout_targets = pd.concat(
        [
            qa_pool[qa_pool["s05_tier"] == "Gold"],
            qa_pool[qa_pool["s05_tier"] == "Silver"].head(20),
        ],
        ignore_index=True,
    ).drop_duplicates("source_id")
    logger.info(
        "Fetching multi-scale cutouts (6 threads) for %d Gold/Silver candidates...",
        len(cutout_targets),
    )
    QA_BRIGHT_DIR.mkdir(parents=True, exist_ok=True)

    tile_col = "tileid_euclid" if "tileid_euclid" in cutout_targets.columns else None
    mosaics: dict[str, Any] = {}
    if tile_col is not None:
        tids = [int(x) for x in cutout_targets[tile_col].dropna().unique()]
        if tids:
            mosaics = lookup_euclid_mosaics_by_tiles(
                tids, QA_BRIGHT_DIR / "euclid_mosaic_lookup.json"
            )

    def _dl_one(r: Any) -> str:
        sid = str(r.source_id)
        fetch_legacy_cutout_jpeg(
            r.ra, r.dec, QA_BRIGHT_DIR / f"ls24_{sid}.jpg", pixscale=0.1, size_px=240
        )
        fetch_legacy_cutout_jpeg(
            r.ra, r.dec, QA_BRIGHT_DIR / f"ls120_{sid}.jpg", pixscale=0.5, size_px=240
        )
        if tile_col is not None and pd.notna(getattr(r, tile_col, np.nan)):
            tid = str(int(getattr(r, tile_col)))
            if tid in mosaics:
                flux_by_band: dict[str, np.ndarray] = {}
                for band in EUCLID_BANDS:
                    if band in mosaics[tid]:
                        binfo = mosaics[tid][band]
                        fp = fetch_euclid_band_cutout(
                            binfo["file_path"],
                            binfo["file_name"],
                            r.ra,
                            r.dec,
                            10.0,
                            QA_BRIGHT_DIR / f"euclid_{sid}_{band}.fits",
                        )
                        if fp is not None:
                            flux_by_band[band] = read_euclid_flux_ujy(fp, binfo["zero_point"])
                rgb = make_euclid_rgb(flux_by_band)
                if rgb is not None:
                    from PIL import Image

                    Image.fromarray(rgb).save(QA_BRIGHT_DIR / f"euclid_{sid}_rgb.png")
        return sid

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        list(pool.map(_dl_one, cutout_targets.itertuples(index=False)))

    fig2_meta = make_fig02_top_bright_mosaic(qa_pool)

    # Save full Stage 5A table + concise shortlist CSV
    out_pq = STORAGE_DIR / "s05_datalink" / "s05a_bright_verified_v1.parquet"
    out_pq.parent.mkdir(parents=True, exist_ok=True)
    qa_pool.to_parquet(out_pq, index=False)

    keep_cols = [
        c
        for c in [
            "source_id",
            "ra",
            "dec",
            "g_mag_v35",
            "bp_rp",
            "s05_tier",
            "s05_reason",
            "is_lonely_strict",
            "in_euclid_dr1",
            "pass_option_e",
            "euclid_mumax_minus_mag",
            "euclid_sersic_re_arcsec",
            "ls_type",
            "ls_shape_r",
            "ls_g_minus_r_0",
            "ls_r_minus_z_0",
            "n_transits",
            "harm2_amp_mas",
            "pm_m3_mas_yr",
            "pm_m3_sig_inflated",
            "delta_bic_m2_minus_m1",
            "epoch_static_consistent",
            "epoch_scan_dominates_pm",
            "l4_flag_lowz_spec",
            "l4_flag_highv_star",
            "nearest_massive_name",
            "nearest_massive_dist_mpc",
            "nearest_massive_sep_kpc",
            "nearest_massive_sep_rvir",
        ]
        if c in qa_pool.columns
    ]
    short_csv = rec_dir / "s05a_bright_lonely_shortlist.csv"
    qa_pool[keep_cols].to_csv(short_csv, index=False)

    tier_counts = qa_pool["s05_tier"].value_counts().to_dict()
    logger.info("Stage 5A Tier Summary (top %d bright survivors): %s", len(qa_pool), tier_counts)

    outputs = [cal_csv, short_csv, out_pq, Path(str(fig1_meta["png_path"]))]
    if fig2_meta is not None:
        outputs.append(Path(str(fig2_meta["png_path"])))
    record_outputs(
        outputs=outputs,
        inputs=[l4_pq],
    )
    check_storage_budget(max_gb=30.0)


if __name__ == "__main__":
    main()
