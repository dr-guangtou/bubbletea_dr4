"""Generate publication figures for Stage 6 Phase 1 (Filters/RGS, Photo-z Calibration, Gold P(z)).

Produces three visually audited PNG figures under ``figures/s06_photoz_structure/``:
  - ``fig01_s06a_filters_and_euclid_rgs.png``: Exact 102-ch SPHEREx LVF + Euclid/optical/XP
    filter atlas and Euclid DR1 NISP Red Grism (RGS) 1-D spectra audit.
  - ``fig02_s06b_photoz_calibration.png``: 4-panel photo-z trustworthiness & P(z) calibration
    diagnostic across Fornax UCDs, DESI/SDSS compact galaxies, MW stars, and 200 sdss48k galaxies.
  - ``fig03_s06b_gold_pz_posteriors.png``: Full calibrated vs. raw EAZY P(z) and Euclid DR1
    NNPZ phz_pdf posteriors for all 12 bright Gold + 1 Silver + 2 spectroscopic controls.
"""

from __future__ import annotations

import json
import logging

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits

from bubbletea_dr4.config import FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import add_panel_label, save_png, use_paper_style

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s06_figs")

S06_DIR = STORAGE_DIR / "s06_photoz"
RGS_DIR = S06_DIR / "euclid_rgs"
FILTER_RES = S06_DIR / "filters" / "s06b_filters.res"
FILTER_MANIFEST = S06_DIR / "filters" / "s06b_filter_manifest.json"
FIG_OUT_DIR = FIGURES_DIR / "s06_photoz_structure"
REC_DIR = RECORDS_DIR / "s06_photoz_structure"


def load_rgs_spectrum(sid: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Read Euclid NISP RGS FITS returning (wl_um, flux, err, good_mask)."""
    p = RGS_DIR / f"SPECTRA_RGS_{sid}.fits"
    with fits.open(p) as hdul:
        d = hdul[1].data
    wl = np.asarray(d["WAVELENGTH"], dtype=float) / 1e4
    sig = np.asarray(d["SIGNAL"], dtype=float)
    var = np.asarray(d["VAR"], dtype=float)
    mask = np.asarray(d["MASK"], dtype=int)
    ndith = np.asarray(d["NDITH"], dtype=int)
    good = ((mask & (1 | 64)) == 0) & (ndith > 0) & np.isfinite(sig) & (var > 0)
    err = np.sqrt(np.where(var > 0, var, np.nan))
    return wl, sig, err, good


def make_fig01_filters_and_rgs() -> None:
    """Plot exact filter response curves (top) + 4 Euclid NISP RGS spectra (bottom 2x2)."""
    import eazy.filters as ef

    manifest = json.loads(FILTER_MANIFEST.read_text(encoding="utf-8"))
    fres = ef.FilterFile(str(FILTER_RES))

    fig = plt.figure(figsize=(11.5, 8.6))
    gs = gridspec.GridSpec(3, 2, height_ratios=[1.25, 1.0, 1.0], hspace=0.42, wspace=0.22, top=0.90)

    # Panel (a): Filter response curves across 0.35 - 5.1 um
    ax_f = fig.add_subplot(gs[0, :])
    det_colors = {
        1: "#2b83ba",
        2: "#66c2a5",
        3: "#abdda4",
        4: "#fdae61",
        5: "#f46d43",
        6: "#d53e4f",
    }
    for crec in manifest["spherex_102_channels"]:
        fobj = fres.filters[int(crec["filter_id"]) - 1]
        w = fobj.wave / 1e4
        t = fobj.throughput / max(np.max(fobj.throughput), 1e-12)
        ax_f.plot(w, 0.55 * t, color=det_colors[int(crec["detector"])], lw=0.6, alpha=0.75)

    # Overlay Euclid VIS + Y/J/H, DECam g/r/z, WISE W1/W2
    bb_specs = [
        ("decam_g", r"DECam $g$", "#1f77b4", "--"),
        ("decam_r", r"DECam $r$", "#2ca02c", "--"),
        ("decam_z", r"DECam $z$", "#8c564b", "--"),
        ("euclid_vis", r"Euclid $I_E$", "#111111", "-"),
        ("euclid_y", r"Euclid $Y_E$", "#5e3c99", "-"),
        ("euclid_j", r"Euclid $J_E$", "#7b3294", "-"),
        ("euclid_h", r"Euclid $H_E$", "#c2a5cf", "-"),
        ("wise_w1", r"WISE $W1$", "#636363", ":"),
        ("wise_w2", r"WISE $W2$", "#969696", ":"),
    ]
    std_ids = manifest["standard_ids"]
    for key, lbl, col, ls in bb_specs:
        fobj = fres.filters[int(std_ids[key]) - 1]
        w = fobj.wave / 1e4
        t = fobj.throughput / max(np.max(fobj.throughput), 1e-12)
        ax_f.plot(w, t, color=col, ls=ls, lw=1.6, label=lbl)

    # Mark Gaia XP synthetic range & rest-frame stellar features
    ax_f.axvspan(0.40, 0.96, color="#fee08b", alpha=0.14, label=r"Gaia DR4 XP (8 bands)")
    for wl_feat, flbl in [(1.60, r"H$^-$ 1.6$\mu$m"), (2.29, r"CO 2.3$\mu$m")]:
        ax_f.axvline(wl_feat, color="#333333", ls="-.", lw=0.9, alpha=0.7)
        ax_f.text(wl_feat + 0.03, 1.03, flbl, fontsize=9.0, ha="left", va="bottom")

    ax_f.set_xscale("log")
    ax_f.set_xlim(0.36, 5.4)
    ax_f.set_ylim(0.0, 1.18)
    ax_f.set_xticks([0.4, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0])
    ax_f.xaxis.set_major_formatter(plt.ScalarFormatter())
    ax_f.xaxis.set_minor_formatter(plt.NullFormatter())
    ax_f.set_xlabel(r"Observed wavelength $\lambda$ [$\mu$m]")
    ax_f.set_ylabel(r"Norm. response $T(\lambda)$")
    ax_f.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.03),
        ncol=5,
        fontsize=9.0,
        frameon=True,
        framealpha=0.95,
    )
    ax_f.text(
        1.05,
        0.59,
        r"102 SPHEREx DR1 LVF channels (D1--D6, $R \approx 40$--$135$)",
        fontsize=9.0,
        color="#333333",
    )
    add_panel_label(ax_f, "(a)")

    # Bottom 2x2: Euclid DR1 NISP Red Grism (RGS) 1-D spectra
    rgs_panels = [
        (
            gs[1, 0],
            "1682168780937040128",
            r"SDSS Control $z=0.1038$ (SPE $z=1.155$, $P=0.9997$!)",
            [(1.2822 * 1.1038, r"Pa$\beta$ ($z=0.104$)")],
            "(b)",
        ),
        (
            gs[1, 1],
            "4860287422830497664",
            r"Fornax UCD Control $z=0.0046$ (SPE $z=0.913$, $P=0.83$)",
            [],
            "(c)",
        ),
        (
            gs[2, 0],
            "4812772302714535040",
            r"Gold South T1 \texttt{481277...5040} (smooth continuum)",
            [],
            "(d)",
        ),
        (
            gs[2, 1],
            "4872386788083378048",
            r"Gold South \texttt{487238...8048} (2-px feature @ 1.363 $\mu$m)",
            [(1.3629, r"1.363 $\mu$m (2 px)")],
            "(e)",
        ),
    ]

    for gcell, sid, title, marks, plbl in rgs_panels:
        ax = fig.add_subplot(gcell)
        wl, sig, err, good = load_rgs_spectrum(sid)
        shown = np.where(good, sig, np.nan)
        ax.fill_between(wl, shown - err, shown + err, color="#cccccc", lw=0, step="mid")
        ax.step(wl, shown, where="mid", color="#111111", lw=0.85)
        lo_y = float(np.nanpercentile(sig[good], 1.0)) * 0.85
        hi_y = float(np.nanpercentile(sig[good], 99.5)) * 1.25
        ax.set_xlim(1.20, 1.88)
        ax.set_ylim(min(0.0, lo_y), max(hi_y, 0.2))
        for w_m, m_txt in marks:
            ax.axvline(w_m, color="#d73027", ls="--", lw=1.0)
            ax.text(
                w_m + 0.015,
                ax.get_ylim()[1] * 0.90,
                m_txt,
                color="#d73027",
                fontsize=9.0,
                ha="left",
                va="top",
            )
        ax.set_title(title, fontsize=9.5, pad=4)
        ax.set_ylabel(r"$f_\lambda$ [$10^{-16}$ cgs]")
        if plbl in ("(d)", "(e)"):
            ax.set_xlabel(r"Observed wavelength [$\mu$m]")
        add_panel_label(ax, plbl)

    save_png(fig, FIG_OUT_DIR / "fig01_s06a_filters_and_euclid_rgs.png", dpi=220)
    plt.close(fig)
    logger.info("Saved fig01_s06a_filters_and_euclid_rgs.png")


def make_fig02_photoz_calibration() -> None:
    """4-panel photo-z trustworthiness, prior trap, PIT coverage, and star-separation audit."""
    res = pd.read_parquet(S06_DIR / "s06b_eazy_master_results_v1.parquet")
    s48 = pd.read_parquet(S06_DIR / "s06b_sdss48k_200_results_v1.parquet")
    abl = pd.read_csv(REC_DIR / "s06b_photoz_ablation_metrics.csv")
    cal_sum = json.loads((S06_DIR / "s06b_calibration_summary_v1.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.0))
    plt.subplots_adjust(hspace=0.33, wspace=0.25)

    # Panel (a): z_phot vs z_spec (EAZY calibrated 102-ch vs Euclid DR1 NNPZ PHZ)
    ax = axes[0, 0]
    ax.plot([0, 0.38], [0, 0.38], "k--", lw=1.0, alpha=0.6, label=r"$1:1$")
    ax.fill_between([0, 0.38], [0, 0.33], [0.05, 0.43], color="#dddddd", alpha=0.35)
    # 200 sdss48k galaxies (SPHEREx-only)
    ax.scatter(
        s48["z_spec"],
        s48["cal_zmed"],
        s=14,
        color="#9ecae1",
        alpha=0.55,
        edgecolors="none",
        label=r"SDSS48k SPHEREx-only ($N=200$)",
    )
    # Controls by class
    for role, lbl, col, mk in [
        ("control_ucd", r"Fornax UCDs ($z=0.0046$)", "#2b83ba", "o"),
        ("control_galaxy", r"DESI/SDSS compact gals", "#d95f02", "s"),
        ("control_star", r"MW K/M stars ($z=0$)", "#7570b3", "^"),
    ]:
        sub = res[res["sample_role"] == role]
        zs = sub["z_spec"].to_numpy()
        zm = sub["eazy_102ch_flat_cal_zmed"].to_numpy()
        zlo = np.maximum(zm - sub["eazy_102ch_flat_cal_z16"].to_numpy(), 0.0)
        zhi = np.maximum(sub["eazy_102ch_flat_cal_z84"].to_numpy() - zm, 0.0)
        ax.errorbar(
            zs,
            zm,
            yerr=[zlo, zhi],
            fmt=mk,
            color=col,
            ms=6.5,
            lw=1.1,
            capsize=2.0,
            markeredgecolor="k",
            markeredgewidth=0.5,
            label=lbl,
        )
    # Euclid DR1 official NNPZ PHZ on controls
    c_phz = res[res["sample_role"].isin(["control_ucd", "control_galaxy", "control_star"])]
    c_phz = c_phz[c_phz["phz_median"].notna()]
    ax.scatter(
        c_phz["z_spec"],
        c_phz["phz_median"],
        marker="x",
        s=45,
        color="#e31a1c",
        lw=1.4,
        zorder=5,
        label=r"Euclid DR1 PHZ (NNPZ)",
    )
    ax.set_xlim(-0.015, 0.34)
    ax.set_ylim(-0.015, 0.40)
    ax.set_xlabel(r"Spectroscopic redshift $z_{\mathrm{spec}}$")
    ax.set_ylabel(r"Photometric redshift $z_{\mathrm{phot}}$ (68\% CI)")
    ax.legend(loc="lower right", fontsize=9.0, frameon=True, framealpha=0.94)
    add_panel_label(ax, "(a)")

    # Panel (b): Filter & prior ablation (median bias on UCDs vs NMAD on compact galaxies)
    ax = axes[0, 1]
    order = [
        ("eazy_102ch_flat", "102-ch\n(flat)"),
        ("eazy_102ch_prior", "102-ch\n(H prior)"),
        ("eazy_binned_flat", "15-bin\n(flat)"),
        ("eazy_nospx_flat", "No SPX\n(flat)"),
        ("eazy_spxonly_flat", "SPX only\n(102-ch)"),
        ("euclid_dr1_phz_nnpz", "Euclid\nPHZ"),
    ]
    x = np.arange(len(order))
    w = 0.38
    ucd_bias = []
    gal_nmad = []
    for rkey, _ in order:
        ru = abl[(abl["run_name"] == rkey) & (abl["subset"] == "Fornax_UCDs")]
        rg = abl[(abl["run_name"] == rkey) & (abl["subset"] == "DESI_SDSS_CompactGals")]
        ucd_bias.append(float(ru["bias"].iloc[0]) if not ru.empty else np.nan)
        gal_nmad.append(float(rg["sigma_nmad"].iloc[0]) if not rg.empty else np.nan)
    b1 = ax.bar(
        x - w / 2,
        ucd_bias,
        width=w,
        color="#2b83ba",
        edgecolor="k",
        lw=0.6,
        label=r"Fornax UCD median $\Delta z$ bias",
    )
    b2 = ax.bar(
        x + w / 2,
        gal_nmad,
        width=w,
        color="#fdae61",
        edgecolor="k",
        lw=0.6,
        label=r"DESI/SDSS compact gal $\sigma_{\mathrm{NMAD}}$",
    )
    for b_idx, bars in enumerate((b1, b2)):
        for bar in bars:
            h = bar.get_height()
            if np.isfinite(h):
                x_txt = bar.get_x() + bar.get_width() / 2 + (-0.04 if b_idx == 0 else 0.04)
                ax.text(
                    x_txt,
                    h + 0.004,
                    f"{h:.2f}" if h >= 0.1 else f"{h:.3f}",
                    ha="center",
                    va="bottom",
                    fontsize=9.0,
                )
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in order], fontsize=9.0)
    ax.set_ylim(0.0, max(np.nanmax(ucd_bias + gal_nmad) * 1.32, 0.21))
    ax.set_ylabel(r"Redshift bias or $\sigma_{\mathrm{NMAD}}$")
    ax.legend(loc="upper left", bbox_to_anchor=(0.12, 0.99), fontsize=9.0, frameon=True)
    add_panel_label(ax, "(b)")

    # Panel (c): PIT histogram (Raw vs Calibrated gamma on 200 sdss48k galaxies)
    ax = axes[1, 0]
    bins = np.linspace(0.0, 1.0, 11)
    pit_raw = s48["sdss48k_spx102_flat_pit"].dropna().to_numpy()
    pit_cal = s48["cal_pit"].dropna().to_numpy()
    ax.hist(
        pit_raw,
        bins=bins,
        density=True,
        histtype="step",
        lw=1.8,
        ls="--",
        color="#d7191c",
        label=r"Raw EAZY $P(z)$ ($\gamma=1.0$)",
    )
    gam_s48 = cal_sum["sdss48k_200"]["gamma_info"]["gamma"]
    ax.hist(
        pit_cal,
        bins=bins,
        density=True,
        alpha=0.45,
        color="#2b83ba",
        edgecolor="#08519c",
        lw=1.2,
        label=rf"Calibrated $P_{{\mathrm{{cal}}}}(z)$ ($\gamma={gam_s48:.1f}$)",
    )
    ax.axhline(1.0, color="k", ls=":", lw=1.2, label="Ideal uniform PIT")
    m_raw = cal_sum["sdss48k_200"]["raw"]
    m_cal = cal_sum["sdss48k_200"]["calibrated"]
    txt_cov = (
        f"SDSS48k ($N={m_raw['n']}$, $z=0.03$--$0.06$):\n"
        f"Raw cov(68\\%/95\\%): {100 * m_raw['cov68']:.0f}\\% / {100 * m_raw['cov95']:.0f}\\%\n"
        f"Cal cov(68\\%/95\\%): {100 * m_cal['cov68']:.0f}\\% / {100 * m_cal['cov95']:.0f}\\%"
    )
    ax.text(
        0.50,
        0.94,
        txt_cov,
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=9.0,
        bbox={
            "boxstyle": "round,pad=0.35",
            "facecolor": "white",
            "alpha": 0.9,
            "edgecolor": "#bbbbbb",
        },
    )
    ax.set_xlim(0.0, 1.0)
    ax.set_xlabel(
        r"Probability Integral Transform $\mathrm{PIT} = \int_0^{z_{\mathrm{spec}}} P(z)\,dz$"
    )
    ax.set_ylabel("Density")
    ax.legend(loc="lower center", fontsize=9.0, frameon=True, framealpha=0.92)
    add_panel_label(ax, "(c)")

    # Panel (d): Calibrated P(z < 0.02) vs PHOENIX Star - EAZY Galaxy delta-chi2
    ax = axes[1, 1]
    styles = [
        ("control_ucd", "Fornax UCDs", "#2b83ba", "o", 55),
        ("control_galaxy", "DESI/SDSS compact gals", "#d95f02", "s", 55),
        ("control_star", "MW K/M stars", "#7570b3", "^", 65),
        ("science", "Bright Gold + Silver", "#e31a1c", "*", 130),
    ]
    for role, lbl, col, mk, sz in styles:
        sub = res[res["sample_role"] == role]
        x_p = sub["eazy_102ch_flat_cal_p_lt_0p020"].to_numpy()
        y_dc = np.clip(sub["dchi2_star_minus_gal"].to_numpy(), -150.0, 350.0)
        ax.scatter(
            x_p,
            y_dc,
            s=sz,
            color=col,
            marker=mk,
            edgecolors="k",
            linewidths=0.6,
            alpha=0.9,
            label=lbl,
            zorder=4 if role == "science" else 3,
        )
    ax.axhline(0.0, color="k", ls="--", lw=1.0, alpha=0.65)
    # Annotate 3 key diagnostic Gold targets cleanly without overlap
    annot_specs = [
        ("1437517823030654336", "143751..4336 (NEP)", (0.18, 92.0)),
        ("4872386788083378048", "487238..8048", (0.18, 178.0)),
        ("4812772302714535040", "481277..5040 (star-like)", (0.15, -55.0)),
    ]
    for sid_a, lbl_a, xy_t in annot_specs:
        sub_a = res[res["source_id"] == sid_a]
        if sub_a.empty:
            continue
        r = sub_a.iloc[0]
        xp = float(r["eazy_102ch_flat_cal_p_lt_0p020"])
        yd = float(np.clip(r["dchi2_star_minus_gal"], -150.0, 350.0))
        ax.annotate(
            lbl_a,
            xy=(xp, yd),
            xytext=xy_t,
            fontsize=9.0,
            color="#a50f15",
            arrowprops={"arrowstyle": "->", "color": "#a50f15", "lw": 0.8},
        )
    ax.set_xlim(-0.08, 1.04)
    ax.set_ylim(-170.0, 390.0)
    ax.set_xlabel(r"Calibrated low-$z$ posterior $P_{\mathrm{cal}}(z < 0.02)$")
    ax.set_ylabel(r"$\Delta\chi^2 = \chi^2_{\mathrm{PHOENIX\,star}} - \chi^2_{\mathrm{EAZY\,gal}}$")
    ax.legend(loc="upper right", fontsize=9.0, frameon=True, framealpha=0.92)
    add_panel_label(ax, "(d)", loc="lower right")

    save_png(fig, FIG_OUT_DIR / "fig02_s06b_photoz_calibration.png", dpi=220)
    plt.close(fig)
    logger.info("Saved fig02_s06b_photoz_calibration.png")


def make_fig03_gold_pz_posteriors() -> None:
    """3x5 grid of calibrated vs raw EAZY P(z) and Euclid phz_pdf for 13 science + 2 controls."""
    res = pd.read_parquet(S06_DIR / "s06b_eazy_master_results_v1.parquet")
    master = pd.read_parquet(S06_DIR / "s06a_master_sample_v1.parquet")
    master["source_id"] = master["source_id"].astype(str)
    res["source_id"] = res["source_id"].astype(str)
    oid_map = dict(zip(master["source_id"], master["euclid_object_id"], strict=False))

    grids = np.load(S06_DIR / "s06b_eazy_pz_grids_v1.npz")
    zgrid = grids["zgrid"]
    pdf_raw = grids["eazy_102ch_flat_pdf_raw"]
    pdf_cal = grids["eazy_102ch_flat_pdf_cal"]
    euc_pdfs = np.load(S06_DIR / "s06a_euclid_phz_pdf_v1.npz")
    z_euc = np.linspace(0.0, 6.0, 601)

    # Order: 2 controls first, then 13 science sorted by calibrated P(z < 0.02) descending
    ctrl_sids = ["4860287422830497664", "1682168780937040128"]
    sci_df = res[res["sample_role"] == "science"].sort_values(
        "eazy_102ch_flat_cal_p_lt_0p020", ascending=False
    )
    panel_sids = ctrl_sids + sci_df["source_id"].tolist()
    sid_to_idx = {str(s): i for i, s in enumerate(res["source_id"])}

    fig, axes = plt.subplots(3, 5, figsize=(13.5, 8.2), sharex=True)
    plt.subplots_adjust(hspace=0.40, wspace=0.18, top=0.90)

    for p_i, sid in enumerate(panel_sids[:15]):
        ax = axes[p_i // 5, p_i % 5]
        idx = sid_to_idx[sid]
        row = res.iloc[idx]
        pr = pdf_raw[idx]
        pc = pdf_cal[idx]
        # Normalize peak to 1 for visual comparison of shapes across panels
        ax.axvspan(
            0.0, 0.007, color="#a1d99b", alpha=0.45, label=r"$D<30$ Mpc" if p_i == 0 else None
        )
        ax.axvspan(
            0.007, 0.020, color="#e5f5e0", alpha=0.45, label=r"$z<0.02$" if p_i == 0 else None
        )
        ax.plot(
            zgrid,
            pr / max(np.max(pr), 1e-12),
            color="#969696",
            ls="--",
            lw=1.0,
            label=r"Raw EAZY $P(z)$" if p_i == 0 else None,
        )
        ax.fill_between(
            zgrid,
            0.0,
            pc / max(np.max(pc), 1e-12),
            color="#2b83ba",
            alpha=0.35,
        )
        ax.plot(
            zgrid,
            pc / max(np.max(pc), 1e-12),
            color="#08519c",
            lw=1.5,
            label=r"Calibrated EAZY $P_{\mathrm{cal}}(z)$" if p_i == 0 else None,
        )
        oid = str(int(oid_map[sid])) if sid in oid_map and pd.notna(oid_map[sid]) else ""
        if oid in euc_pdfs:
            ep = np.asarray(euc_pdfs[oid], dtype=float)
            if np.max(ep) > 0:
                ax.plot(
                    z_euc,
                    ep / np.max(ep),
                    color="#e31a1c",
                    ls=":",
                    lw=1.3,
                    label=r"Euclid DR1 PHZ $P(z)$" if p_i == 0 else None,
                )
        zs = float(row["z_spec"])
        if np.isfinite(zs) and zs >= 0:
            ax.axvline(
                zs,
                color="#111111",
                lw=1.3,
                ls="-",
                label=r"$z_{\mathrm{spec}}$" if p_i == 0 else None,
            )

        zmed = float(row["eazy_102ch_flat_cal_zmed"])
        sig68 = float(row["eazy_102ch_flat_cal_sig68"])
        p007 = float(row["eazy_102ch_flat_cal_p_lt_0p007"])
        p020 = float(row["eazy_102ch_flat_cal_p_lt_0p020"])
        grp_tag = {
            "Control_FornaxUCD": "Ctrl UCD",
            "Control_SpecGal": "Ctrl SDSS",
            "Gold_South": "Gold S",
            "Gold_North": "Gold N",
            "Silver_South": "Silver S",
        }.get(str(row["group"]), str(row["group"]))
        ax.set_title(f"{grp_tag} {sid[:5]}..{sid[-4:]}", fontsize=9.0, pad=3)
        lbl_stats = (
            f"$z={zmed:.3f}\\pm{sig68:.3f}$\n"
            f"$P(<0.007)={100 * p007:.0f}\\%$\n"
            f"$P(<0.02)={100 * p020:.0f}\\%$"
        )
        ax.text(
            0.96,
            0.94,
            lbl_stats,
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=9.0,
            bbox={
                "boxstyle": "round,pad=0.22",
                "facecolor": "white",
                "alpha": 0.85,
                "edgecolor": "none",
            },
        )
        ax.set_xlim(0.0, 0.72)
        ax.set_ylim(0.0, 1.15)
        ax.set_yticks([])
        if p_i >= 10:
            ax.set_xlabel(r"Redshift $z$")
        if p_i % 5 == 0:
            ax.set_ylabel(r"Norm. $P(z)$")

    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    leg_handles = [
        Patch(facecolor="#a1d99b", alpha=0.55, label=r"$D<30$ Mpc ($z<0.007$)"),
        Line2D([0], [0], color="#969696", ls="--", lw=1.1, label=r"Raw EAZY $P(z)$"),
        Line2D([0], [0], color="#08519c", lw=1.6, label=r"Calibrated EAZY $P_{\mathrm{cal}}(z)$"),
        Line2D([0], [0], color="#e31a1c", ls=":", lw=1.4, label=r"Euclid DR1 PHZ $P(z)$"),
        Line2D([0], [0], color="#111111", lw=1.4, label=r"True $z_{\mathrm{spec}}$"),
    ]
    fig.legend(
        handles=leg_handles,
        loc="upper center",
        ncol=5,
        fontsize=9.0,
        frameon=True,
        bbox_to_anchor=(0.5, 0.985),
    )
    save_png(fig, FIG_OUT_DIR / "fig03_s06b_gold_pz_posteriors.png", dpi=220)
    plt.close(fig)
    logger.info("Saved fig03_s06b_gold_pz_posteriors.png")


def main() -> None:
    FIG_OUT_DIR.mkdir(parents=True, exist_ok=True)
    use_paper_style()
    make_fig01_filters_and_rgs()
    make_fig02_photoz_calibration()
    make_fig03_gold_pz_posteriors()


if __name__ == "__main__":
    main()
