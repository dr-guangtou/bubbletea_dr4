"""Generate publication figures for Stage 6 Phase 2 (Euclid VIS 2-D Fits & (M_V, R_e, z) Space).

Produces two visually audited PNG figures under ``figures/s06_photoz_structure/``:
  - ``fig04_s06c_euclid_vis_2d_fits.png``: 4x4 Euclid VIS 2-D modeling atlas (Data,
    AstroPhot Sersic model, Data-Model residual in sigma units, 1-D radial profile vs
    PSF/Sersic/MGE) plus 2 bottom calibration panels (synthetic injection resolution floor
    and AstroPhot Sersic vs imcascade MGE size comparison).
  - ``fig05_s06d_mag_size_redshift_space.png``: Centerpiece (M_V, R_e [pc], z) phase-space
    diagram tracing each Gold/Silver candidate's calibrated 68%/95% P(z) trajectory across
    GC/UCD, cE, compact-relic ("red nugget"), and normal ETG regimes, paired with regime
    probability bars.
"""

from __future__ import annotations

import logging

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from bubbletea_dr4.config import FIGURES_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import add_panel_label, save_png, use_paper_style

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s06_p2_figs")

S06_DIR = STORAGE_DIR / "s06_photoz"
FIG_OUT_DIR = FIGURES_DIR / "s06_photoz_structure"
PIX_SCALE = 0.1


def radial_profile(
    img: np.ndarray, mask: np.ndarray | None = None, r_max_px: int = 14
) -> tuple[np.ndarray, np.ndarray]:
    """Compute azimuthally averaged radial profile from stamp center."""
    ny, nx = img.shape
    cy, cx = ny // 2, nx // 2
    yy, xx = np.mgrid[:ny, :nx]
    rr = np.hypot(xx - cx, yy - cy)
    valid = np.isfinite(img) if mask is None else (np.isfinite(img) & (~mask.astype(bool)))
    edges = np.linspace(0.0, float(r_max_px), r_max_px + 1)
    r_mid = 0.5 * (edges[:-1] + edges[1:]) * PIX_SCALE
    prof = np.full(len(r_mid), np.nan)
    for i in range(len(r_mid)):
        sel = valid & (rr >= edges[i]) & (rr < edges[i + 1])
        if np.any(sel):
            prof[i] = float(np.nanmedian(img[sel]))
    return r_mid, prof


def make_fig04_vis_2d_fits() -> None:
    """4x4 Euclid VIS 2-D modeling atlas + 2 empirical PSF/resolution calibration panels."""
    fits_df = pd.read_parquet(S06_DIR / "s06c_2d_structure_fits_v1.parquet")
    fits_df["source_id"] = fits_df["source_id"].astype(str)
    inj_df = pd.read_parquet(S06_DIR / "s06c_injection_calibration_v1.parquet")
    mods = np.load(S06_DIR / "s06c_vis_2d_models_v1.npz")

    # Select 4 diagnostic archetypes: Fornax UCD, MW Star, Gold 481277..5040, Gold 143751..4336
    row_specs = [
        ("4860287422830497664", r"Ctrl UCD 48602..7664"),
        ("4873212418237053824", r"Ctrl MW Star 48732..3824"),
        ("4812772302714535040", r"Gold S 48127..5040"),
        ("1437517823030654336", r"Gold N 14375..4336"),
    ]
    row_by_sid = fits_df.set_index("source_id")

    fig = plt.figure(figsize=(12.2, 12.0))
    gs_outer = gridspec.GridSpec(2, 1, height_ratios=[1.85, 1.0], hspace=0.26)
    gs_top = gridspec.GridSpecFromSubplotSpec(
        4, 4, subplot_spec=gs_outer[0], width_ratios=[1.0, 1.0, 1.0, 1.45], wspace=0.20, hspace=0.30
    )
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_outer[1], wspace=0.24)

    col_titles = [
        r"Euclid VIS Data ($3.1''$)",
        r"AstroPhot S\'ersic Model",
        r"(Data $-$ Model) / $\sigma$",
        r"Azimuthal Profile vs.\ PSF",
    ]
    crop = slice(10, 41)  # 31x31 px = 3.1"x3.1"

    for r_i, (sid, r_lbl) in enumerate(row_specs):
        if f"{sid}_sci" not in mods:
            continue
        sci = mods[f"{sid}_sci"].astype(float)
        var = mods[f"{sid}_var"].astype(float)
        msk = mods[f"{sid}_mask"].astype(bool)
        m_pt = mods[f"{sid}_mod_pt_star"].astype(float)
        m_sr = mods[f"{sid}_mod_lown_star"].astype(float)
        m_mg = mods[f"{sid}_mod_mge_star"].astype(float)

        meta = row_by_sid.loc[sid]
        sci_c = sci[crop, crop]
        sr_c = m_sr[crop, crop]
        resid_sig = (sci[crop, crop] - m_sr[crop, crop]) / np.sqrt(
            np.maximum(var[crop, crop], 1e-8)
        )
        resid_sig = np.where(msk[crop, crop], np.nan, resid_sig)

        vmax = float(np.nanpercentile(sci_c, 99.6))
        ext = [-1.55, 1.55, -1.55, 1.55]

        # Col 0: Data
        ax0 = fig.add_subplot(gs_top[r_i, 0])
        ax0.imshow(
            np.arcsinh(sci_c / max(0.08 * vmax, 0.1)), origin="lower", cmap="magma", extent=ext
        )
        ax0.set_xticks([])
        ax0.set_yticks([])
        ax0.set_ylabel(r_lbl, fontsize=9.0, fontweight="bold")
        if r_i == 0:
            ax0.set_title(col_titles[0], fontsize=9.5)

        # Col 1: AstroPhot Sersic model
        ax1 = fig.add_subplot(gs_top[r_i, 1])
        ax1.imshow(
            np.arcsinh(sr_c / max(0.08 * vmax, 0.1)), origin="lower", cmap="magma", extent=ext
        )
        ax1.set_xticks([])
        ax1.set_yticks([])
        ax1.text(
            0.05,
            0.06,
            rf"$R_e={float(meta['re_adopted_arcsec']):.3f}''$",
            transform=ax1.transAxes,
            color="white",
            fontsize=9.0,
            bbox={"facecolor": "black", "alpha": 0.55, "edgecolor": "none", "pad": 1.5},
        )
        if r_i == 0:
            ax1.set_title(col_titles[1], fontsize=9.5)

        # Col 2: Residual in sigma units
        ax2 = fig.add_subplot(gs_top[r_i, 2])
        ax2.imshow(resid_sig, origin="lower", cmap="coolwarm", vmin=-5.0, vmax=5.0, extent=ext)
        ax2.set_xticks([])
        ax2.set_yticks([])
        ax2.text(
            0.05,
            0.06,
            rf"$\Delta\mathrm{{BIC}}={float(meta['star_dbic_low_n']):.0f}$",
            transform=ax2.transAxes,
            color="#111111",
            fontsize=9.0,
            bbox={"facecolor": "white", "alpha": 0.78, "edgecolor": "none", "pad": 1.5},
        )
        if r_i == 0:
            ax2.set_title(col_titles[2], fontsize=9.5)

        # Col 3: 1-D radial profile
        ax3 = fig.add_subplot(gs_top[r_i, 3])
        r_d, p_d = radial_profile(sci, msk, r_max_px=12)
        _, p_pt = radial_profile(m_pt, msk, r_max_px=12)
        _, p_sr = radial_profile(m_sr, msk, r_max_px=12)
        _, p_mg = radial_profile(m_mg, msk, r_max_px=12)
        peak = max(float(np.nanmax(p_d)), 1e-3)
        ax3.plot(
            r_d, np.maximum(p_d / peak, 3e-4), "ko", ms=3.8, label="VIS data" if r_i == 0 else None
        )
        ax3.plot(
            r_d,
            np.maximum(p_pt / peak, 3e-4),
            color="#7570b3",
            ls=":",
            lw=1.4,
            label="PSF fit" if r_i == 0 else None,
        )
        ax3.plot(
            r_d,
            np.maximum(p_sr / peak, 3e-4),
            color="#d95f02",
            ls="-",
            lw=1.4,
            label=r"S\'ersic" if r_i == 0 else None,
        )
        ax3.plot(
            r_d,
            np.maximum(p_mg / peak, 3e-4),
            color="#1b9e77",
            ls="--",
            lw=1.3,
            label="MGE" if r_i == 0 else None,
        )
        ax3.set_yscale("log")
        ax3.set_xlim(0.0, 1.15)
        ax3.set_ylim(1.5e-3, 1.8)
        ax3.set_ylabel(r"$I / I_0$", fontsize=9.0)
        if r_i == 0:
            ax3.set_title(col_titles[3], fontsize=9.5)
            ax3.legend(
                loc="upper right",
                fontsize=9.0,
                frameon=True,
                ncol=2,
                columnspacing=0.6,
                handlelength=1.4,
            )
        if r_i == 3:
            ax3.set_xlabel(r"Radius $r$ [arcsec]")

    # Bottom Left (e): Synthetic VIS injection resolution floor + real MW stars
    ax_e = fig.add_subplot(gs_bot[0, 0])
    ax_e.plot([0, 0.38], [0, 0.38], "k--", lw=1.0, alpha=0.65, label=r"$1:1$")
    for mag_v, col, mk in [(18.6, "#2b83ba", "o"), (19.5, "#f46d43", "s")]:
        sub = inj_df[inj_df["ie_mag_true"] == mag_v]
        g = sub.groupby("re_true_arcsec")["re_low_n"].agg(["median", "std"]).reset_index()
        ax_e.errorbar(
            g["re_true_arcsec"],
            g["median"],
            yerr=g["std"].fillna(0.0),
            fmt=mk,
            color=col,
            ms=6.0,
            lw=1.2,
            capsize=2.5,
            label=rf"Synth. $I_E={mag_v:.1f}$ (S\'ersic)",
        )
    # Also plot MGE median recovery for I_E=18.6
    g_mge = (
        inj_df[inj_df["ie_mag_true"] == 18.6]
        .groupby("re_true_arcsec")["re_mge"]
        .median()
        .reset_index()
    )
    ax_e.plot(
        g_mge["re_true_arcsec"],
        g_mge["re_mge"],
        color="#1b9e77",
        ls="--",
        lw=1.5,
        marker="^",
        ms=5.0,
        label=r"Synth. $I_E=18.6$ (MGE)",
    )
    # Overlay real MW stars at x=0
    mw = fits_df[fits_df["sample_role"] == "control_star"]
    ax_e.scatter(
        np.zeros(len(mw)),
        mw["re_adopted_arcsec"],
        marker="D",
        s=50,
        color="#7570b3",
        edgecolors="k",
        linewidths=0.6,
        zorder=5,
        label=rf"Real MW stars ($N={len(mw)}$)",
    )
    re_floor = max(0.065, 1.5 * float(mw["re_adopted_arcsec"].max())) if len(mw) > 0 else 0.065
    ax_e.axhspan(
        0.0, re_floor, color="#e0e0e0", alpha=0.5, label=rf"Unresolved floor ($<{re_floor:.3f}''$)"
    )
    ax_e.set_xlim(-0.02, 0.38)
    ax_e.set_ylim(-0.01, 0.40)
    ax_e.set_xlabel(r"True injected $R_e$ [arcsec]")
    ax_e.set_ylabel(r"Recovered VIS $R_e$ [arcsec]")
    ax_e.legend(loc="upper left", bbox_to_anchor=(0.0, 0.90), fontsize=9.0, frameon=True)
    add_panel_label(ax_e, "(e)")

    # Bottom Right (f): AstroPhot low-n Sersic vs imcascade MGE + GRID-PSF vs STAR-PSF check
    ax_f = fig.add_subplot(gs_bot[0, 1])
    ax_f.plot([0, 0.55], [0, 0.55], "k--", lw=1.0, alpha=0.6)
    ax_f.axvspan(0.0, re_floor, color="#e0e0e0", alpha=0.45)
    ax_f.axhspan(0.0, re_floor, color="#e0e0e0", alpha=0.45)
    styles = [
        ("control_star", "MW K/M stars", "#7570b3", "^", 60),
        ("control_ucd", "Fornax UCDs", "#2b83ba", "o", 55),
        ("control_galaxy", "DESI/SDSS gals", "#d95f02", "s", 55),
        ("science", "Bright Gold + Silver", "#e31a1c", "*", 130),
    ]
    for role, lbl, col, mk, sz in styles:
        sub = fits_df[fits_df["sample_role"] == role]
        ax_f.scatter(
            np.clip(sub["star_re_low_n"], 0.0, 0.52),
            np.clip(sub["star_re_mge"], 0.0, 0.52),
            s=sz,
            color=col,
            marker=mk,
            edgecolors="k",
            linewidths=0.55,
            label=lbl,
            zorder=4 if role == "science" else 3,
        )
    # Annotate 481277..5040 & 170830..4592 clearly in empty white space
    for sid_a, txt_a, xyt in [
        ("4812772302714535040", "48127..5040", (0.31, 0.04)),
        ("1708309536744574592", "17083..4592", (0.31, 0.14)),
    ]:
        if sid_a in row_by_sid.index:
            rr = row_by_sid.loc[sid_a]
            ax_f.annotate(
                txt_a,
                xy=(float(rr["star_re_low_n"]), float(rr["star_re_mge"])),
                xytext=xyt,
                fontsize=9.0,
                color="#a50f15",
                arrowprops={"arrowstyle": "->", "color": "#a50f15", "lw": 0.8},
            )
    med_g = float(fits_df["grid_fwhm_arcsec"].median())
    med_s = float(fits_df["star_fwhm_arcsec"].median())
    ax_f.text(
        0.97,
        0.04,
        r"Med.\ PSF FWHM:" + "\n" + rf"GRID $= {med_g:.3f}''$" + "\n" + rf"STAR $= {med_s:.3f}''$",
        transform=ax_f.transAxes,
        ha="right",
        va="bottom",
        fontsize=9.0,
        bbox={
            "boxstyle": "round,pad=0.3",
            "facecolor": "white",
            "alpha": 0.9,
            "edgecolor": "#cccccc",
        },
    )
    ax_f.set_xlim(-0.01, 0.54)
    ax_f.set_ylim(-0.01, 0.54)
    ax_f.set_xlabel(r"AstroPhot low-$n$ S\'ersic $R_e$ [arcsec] (STAR-PSF)")
    ax_f.set_ylabel(r"imcascade MGE $R_e$ [arcsec] (STAR-PSF)")
    ax_f.legend(loc="upper left", bbox_to_anchor=(0.0, 0.90), fontsize=9.0, frameon=True)
    add_panel_label(ax_f, "(f)")

    save_png(fig, FIG_OUT_DIR / "fig04_s06c_euclid_vis_2d_fits.png", dpi=220)
    plt.close(fig)
    logger.info("Saved fig04_s06c_euclid_vis_2d_fits.png")


def make_fig05_mag_size_redshift_space() -> None:
    """2-panel centerpiece (M_V, R_e [pc], z) phase-space diagram + regime probability bars."""
    df = pd.read_parquet(S06_DIR / "s06d_unified_assessment_v1.parquet")
    df["source_id"] = df["source_id"].astype(str)
    traj = np.load(S06_DIR / "s06d_mag_size_trajectories_v1.npz")
    zgrid = traj["zgrid"]

    fig = plt.figure(figsize=(13.2, 6.8))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.65, 1.0], wspace=0.28)

    # --- Panel (a): M_V vs log10(R_e [pc]) with physical regimes & P(z) trajectories ---
    ax = fig.add_subplot(gs[0, 0])

    # Shaded literature physical regimes (Norris+14 / Misgeld & Hilker 2011 / Ferre-Mateu+17)
    # 1. GCs & UCDs
    ax.add_patch(
        Rectangle(
            (-14.2, 5.0),
            6.2,
            135.0,
            facecolor="#a1d99b",
            alpha=0.24,
            edgecolor="#31a354",
            lw=1.0,
            ls="--",
        )
    )
    ax.text(-11.1, 7.2, r"\textbf{GCs / UCDs}", color="#006d2c", fontsize=9.5, ha="center")

    # 2. Compact Ellipticals (cE / M32-like)
    ax.add_patch(
        Rectangle(
            (-18.5, 100.0),
            4.3,
            550.0,
            facecolor="#9ecae1",
            alpha=0.22,
            edgecolor="#3182bd",
            lw=1.0,
            ls="--",
        )
    )
    ax.text(-16.3, 135.0, r"\textbf{cE (M32-like)}", color="#08519c", fontsize=9.5, ha="center")

    # 3. Massive Compact / Relic Galaxies ("Red Nuggets")
    ax.add_patch(
        Rectangle(
            (-24.2, 250.0),
            5.7,
            1750.0,
            facecolor="#fdae6b",
            alpha=0.26,
            edgecolor="#e6550d",
            lw=1.2,
            ls="-",
        )
    )
    ax.text(
        -22.1,
        1480.0,
        r"\textbf{Compact / Relic}" + "\n" + r"\textbf{(Red Nuggets)}",
        color="#a63603",
        fontsize=9.5,
        ha="center",
        va="center",
    )

    # 4. Normal Early-Type Galaxies
    ax.add_patch(
        Rectangle(
            (-24.2, 2000.0),
            5.7,
            9500.0,
            facecolor="#e0e0e0",
            alpha=0.35,
            edgecolor="#737373",
            lw=0.9,
            ls=":",
        )
    )
    ax.text(-21.3, 5500.0, r"Normal ETGs", color="#525252", fontsize=9.5, ha="center")

    # Plot spectroscopic controls at their true z_spec (Fornax UCDs + DESI/SDSS compact galaxies)
    for role, col, mk, lbl in [
        ("control_ucd", "#2b83ba", "o", "Fornax UCDs (at $D=20$ Mpc)"),
        ("control_galaxy", "#d95f02", "s", "DESI/SDSS compact gals ($z_{\\mathrm{spec}}$)"),
    ]:
        sub = df[
            (df["sample_role"] == role) & (df["vis_resolution_status"] != "Unresolved_StarLike")
        ]
        xs, ys = [], []
        for r in sub.itertuples():
            mv_g = traj[f"{r.source_id}_mv"]
            re_g = traj[f"{r.source_id}_re_pc"]
            if role == "control_ucd":
                # True Fornax distance D = 20 Mpc
                dm20 = 5.0 * np.log10(20.0e6 / 10.0)
                dm18 = 5.0 * np.log10(18.0e6 / 10.0)
                xs.append(float(r.mv_at_18mpc) - (dm20 - dm18))
                ys.append(float(r.re_pc_at_18mpc) * (20.0 / 18.0))
            else:
                zs = float(r.z_spec)
                xs.append(float(np.interp(zs, zgrid, mv_g)))
                ys.append(float(np.interp(zs, zgrid, re_g)))
        ax.scatter(
            xs, ys, s=52, color=col, marker=mk, edgecolors="k", linewidths=0.6, zorder=4, label=lbl
        )

    # Plot every resolved/marginally resolved Gold + Silver trajectory across 95% and 68% P(z)!
    sci = df[df["sample_role"] == "science"].sort_values("z_cal_med")
    cmap_sci = plt.cm.plasma(np.linspace(0.08, 0.85, len(sci)))
    for idx_s, r in enumerate(sci.itertuples()):
        sid = str(r.source_id)
        mv_g = traj[f"{sid}_mv"]
        re_g = traj[f"{sid}_re_pc"]
        col = cmap_sci[idx_s]
        is_unres = str(r.vis_resolution_status) == "Unresolved_StarLike"

        # Exact 2.5% - 97.5% calibrated P(z) trajectory (thin) + 16% - 84% (thick)
        m95 = (zgrid >= max(0.002, float(r.z_cal_025))) & (zgrid <= float(r.z_cal_975))
        m68 = (zgrid >= float(r.z_cal_16)) & (zgrid <= float(r.z_cal_84))
        ls_line = ":" if is_unres else "-"
        ax.plot(mv_g[m95], re_g[m95], color=col, lw=1.1, ls=ls_line, alpha=0.65, zorder=5)
        ax.plot(mv_g[m68], re_g[m68], color=col, lw=2.8, ls=ls_line, alpha=0.90, zorder=6)

        # Star at z_med, small dot at z_975 (upper allowed end), open diamond at D=18 Mpc
        mk_med = "v" if is_unres else "*"
        sz_med = 65 if is_unres else 125
        ax.scatter(
            [float(r.mv_at_zmed)],
            [float(r.re_pc_at_zmed)],
            s=sz_med,
            color=col,
            marker=mk_med,
            edgecolors="k",
            linewidths=0.6,
            zorder=7,
        )
        ax.scatter(
            [float(r.mv_at_z975)],
            [float(r.re_pc_at_z975)],
            s=22,
            color=col,
            marker="o",
            edgecolors="k",
            linewidths=0.4,
            zorder=7,
        )
        # Hypothetical D=18 Mpc position for the 3 lowest-z candidates
        if idx_s < 3:
            ax.scatter(
                [float(r.mv_at_18mpc)],
                [float(r.re_pc_at_18mpc)],
                s=36,
                facecolors="none",
                edgecolors=col,
                marker="D",
                linewidths=1.1,
                zorder=5,
            )

    # Annotate 4 hallmark science targets in completely non-overlapping white space
    ann_map = {
        "4872386788083378048": ("48723..8048\n($z=0.086$)", (-17.2, 2500.0)),
        "1437517823030654336": ("14375..4336\n(NEP, $z=0.14$)", (-15.8, 30.0)),
        "1708309536744574592": ("17083..4592\n(compact, $z=0.18$)", (-19.2, 42.0)),
        "4812772302714535040": ("48127..5040\n(core+halo, $z=0.36$)", (-22.6, 52.0)),
    }
    sci_by_id = sci.set_index("source_id")
    for sid_a, (txt_a, xyt) in ann_map.items():
        if sid_a in sci_by_id.index:
            rr = sci_by_id.loc[sid_a]
            ax.annotate(
                txt_a,
                xy=(float(rr["mv_at_zmed"]), float(rr["re_pc_at_zmed"])),
                xytext=xyt,
                fontsize=9.0,
                color="#222222",
                ha="center",
                arrowprops={"arrowstyle": "->", "color": "#444444", "lw": 0.8},
                bbox={
                    "boxstyle": "round,pad=0.2",
                    "facecolor": "white",
                    "alpha": 0.82,
                    "edgecolor": "none",
                },
            )

    ax.set_yscale("log")
    ax.set_xlim(-8.5, -24.6)  # Brighter to the right!
    ax.set_ylim(4.0, 14000.0)
    ax.set_xlabel(r"Rest-frame absolute magnitude $M_V$ [AB mag]")
    ax.set_ylabel(r"Physical half-light radius $R_e(z)$ [pc]")
    leg_a = [
        Line2D(
            [0],
            [0],
            marker="o",
            color="w",
            markerfacecolor="#2b83ba",
            markeredgecolor="k",
            ms=7,
            label="Fornax UCDs ($20$ Mpc)",
        ),
        Line2D(
            [0],
            [0],
            marker="s",
            color="w",
            markerfacecolor="#d95f02",
            markeredgecolor="k",
            ms=7,
            label="DESI/SDSS gals ($z_{\\mathrm{spec}}$)",
        ),
        Line2D(
            [0],
            [0],
            marker="*",
            color="#7e03a8",
            lw=2.5,
            markeredgecolor="k",
            ms=10,
            label="Gold/Silver 68\\% $P(z)$ ($z_{\\mathrm{med}}$)",
        ),
        Line2D(
            [0],
            [0],
            marker="o",
            color="#7e03a8",
            lw=1.0,
            markeredgecolor="k",
            ms=5,
            label="95\\% upper end ($z_{975}$)",
        ),
        Line2D(
            [0],
            [0],
            marker="D",
            color="w",
            markerfacecolor="none",
            markeredgecolor="#444444",
            ms=6,
            label="If at $D=18$ Mpc",
        ),
    ]
    ax.legend(
        handles=leg_a,
        loc="upper left",
        bbox_to_anchor=(0.0, 0.92),
        fontsize=9.0,
        frameon=True,
        framealpha=0.94,
    )
    add_panel_label(ax, "(a)")

    # --- Panel (b): Stacked posterior regime probabilities for all 13 Gold + Silver ---
    ax_b = fig.add_subplot(gs[0, 1])
    sci_ord = sci.sort_values("z_cal_med", ascending=False).reset_index(drop=True)
    y_pos = np.arange(len(sci_ord))
    p_ucd = sci_ord["prob_local_ucd"].to_numpy()
    p_ce = sci_ord["prob_ce"].to_numpy()
    p_rel = sci_ord["prob_compact_relic"].to_numpy()
    p_etg = sci_ord["prob_normal_etg"].to_numpy()
    p_oth = np.maximum(1.0 - (p_ucd + p_ce + p_rel + p_etg), 0.0)

    ax_b.barh(y_pos, p_ucd, color="#31a354", edgecolor="white", lw=0.4, label="Local UCD")
    ax_b.barh(y_pos, p_ce, left=p_ucd, color="#3182bd", edgecolor="white", lw=0.4, label="cE (M32)")
    ax_b.barh(
        y_pos,
        p_rel,
        left=p_ucd + p_ce,
        color="#e6550d",
        edgecolor="white",
        lw=0.4,
        label="Compact Relic",
    )
    ax_b.barh(
        y_pos,
        p_etg,
        left=p_ucd + p_ce + p_rel,
        color="#969696",
        edgecolor="white",
        lw=0.4,
        label="Normal ETG",
    )
    ax_b.barh(
        y_pos,
        p_oth,
        left=p_ucd + p_ce + p_rel + p_etg,
        color="#d9d9d9",
        edgecolor="white",
        lw=0.4,
        label="Other / Interm.",
    )

    ylabels = []
    for r in sci_ord.itertuples():
        sid = str(r.source_id)
        tag_r = (
            "R"
            if r.vis_resolution_status == "Resolved"
            else ("M" if r.vis_resolution_status == "Marginally_Resolved" else "U")
        )
        ylabels.append(f"{sid[:5]}..{sid[-4:]} [{tag_r}]")
        # Print z_med and Re_pc(z_med) right next to bar
        ax_b.text(
            1.02,
            y_pos[r.Index],
            rf"$z={float(r.z_cal_med):.2f}$, ${float(r.re_pc_at_zmed) / 1e3:.2f}$ kpc",
            va="center",
            ha="left",
            fontsize=9.0,
        )

    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels(ylabels, fontsize=9.0)
    ax_b.set_xlim(0.0, 1.72)
    ax_b.set_xticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax_b.set_xlabel(r"Posterior probability in $(M_V, R_e)$ regime")
    ax_b.legend(
        loc="lower center",
        bbox_to_anchor=(0.45, 1.01),
        ncol=2,
        fontsize=9.0,
        frameon=True,
    )
    add_panel_label(ax_b, "(b)", loc="upper right")

    save_png(fig, FIG_OUT_DIR / "fig05_s06d_mag_size_redshift_space.png", dpi=220)
    plt.close(fig)
    logger.info("Saved fig05_s06d_mag_size_redshift_space.png")


def main() -> None:
    FIG_OUT_DIR.mkdir(parents=True, exist_ok=True)
    use_paper_style()
    make_fig04_vis_2d_fits()
    make_fig05_mag_size_redshift_space()


if __name__ == "__main__":
    main()
