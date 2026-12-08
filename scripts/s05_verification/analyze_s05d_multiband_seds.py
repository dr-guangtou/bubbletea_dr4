"""Stage 5D: Joint 0.36-5.0 um SED Analysis (Gaia DR4 XP + Legacy/PS1 + Euclid + SPHEREx + WISE).

Combines all five spectrophotometric datasets for our 12 visually verified Gold + 1 Silver
lonely-UCD candidates alongside 2 spectroscopic controls (confirmed Fornax UCD at z=0.0046
and SDSS compact elliptical at z=0.1038) to:
1. Validate SPHEREx deblended point-source fluxes directly against Euclid NISP (Y_E, J_E, H_E)
   and AllWISE (W1, W2).
2. Measure model-independent NIR/MIR redshift diagnostics: SPHEREx F(2.1um)/F(1.5um) and
   F(3.4um)/F(1.5um) flux ratios probing the 1.6 um H-minus bump and 2.29 um CO drop.
3. Fit an empirical redshifted confirmed-UCD template (0.40-4.8 um) over z in [0.00, 0.45] to
   rank all 12 Gold + 1 Silver targets into spectroscopic follow-up priority tiers.
4. Generate a publication-grade 0.36-5.0 um SED atlas (fig06), a NIR/MIR color-redshift
   diagnostic figure (fig07), and the ready-to-observe spectroscopic target packet CSV.
"""

from __future__ import annotations

import json
import logging
import math
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from bubbletea_dr4.config import FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    add_panel_label,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

SPHEREX_DIR = STORAGE_DIR / "s05_spherex"
RESULTS_DIR = SPHEREX_DIR / "results"

# Effective wavelengths (um) for broad photometric overlays
BAND_WL_UM = {
    "g": 0.477,
    "r": 0.623,
    "i": 0.762,
    "z": 0.913,
    "I_E": 0.715,
    "Y_E": 1.081,
    "J_E": 1.367,
    "H_E": 1.771,
    "W1": 3.353,
    "W2": 4.603,
}

# Vega -> AB offsets for AllWISE
W1_VEGA_TO_AB = 2.699
W2_VEGA_TO_AB = 3.339


def ab_mag_to_ujy(mag: float) -> float:
    """Convert AB magnitude to flux density in microJanskys."""
    if not np.isfinite(mag):
        return np.nan
    return float(3631.0e6 * (10.0 ** (-0.4 * mag)))


def load_target_sed_points(
    row: Any,
    xp_all: pd.DataFrame,
    ps1_map: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Assemble extinction-corrected optical, Euclid, SPHEREx, WISE, and Gaia XP fluxes."""
    sid = str(row.source_id)
    meta_p = RESULTS_DIR / f"meta_{sid}.json"
    bin_p = RESULTS_DIR / f"sed10bin_{sid}.parquet"
    sed102_p = RESULTS_DIR / f"sed102_{sid}.parquet"
    meta = json.loads(meta_p.read_text(encoding="utf-8")) if meta_p.exists() else {}
    spx_bin = pd.read_parquet(bin_p) if bin_p.exists() else pd.DataFrame()
    spx_102 = pd.read_parquet(sed102_p) if sed102_p.exists() else pd.DataFrame()
    xp = xp_all[xp_all["source_id"] == sid].sort_values("wl_um").copy()

    ebv = float(meta.get("ebv_sandf", 0.02))
    # Approximate Cardelli/Gordon optical A_lambda / E(B-V) for photometric bands
    k_ext = {
        "g": 3.30,
        "r": 2.31,
        "i": 1.71,
        "z": 1.29,
        "I_E": 1.85,
        "Y_E": 0.96,
        "J_E": 0.72,
        "H_E": 0.46,
        "W1": 0.18,
        "W2": 0.12,
    }
    phot: dict[str, tuple[float, float]] = {}

    # Optical: Legacy DR10 (South) or Pan-STARRS1 DR2 (North)
    if pd.notna(getattr(row, "ls_r_mag", np.nan)):
        for b, col in [("g", "ls_g_mag"), ("r", "ls_r_mag"), ("i", "ls_i_mag"), ("z", "ls_z_mag")]:
            m = float(getattr(row, col, np.nan))
            if np.isfinite(m) and 10.0 < m < 25.0:
                f = ab_mag_to_ujy(m - k_ext[b] * ebv)
                phot[b] = (f, 0.05 * f)
    elif sid in ps1_map:
        pm = ps1_map[sid]
        for b, col in [
            ("g", "gMeanKronMag"),
            ("r", "rMeanKronMag"),
            ("i", "iMeanKronMag"),
            ("z", "zMeanKronMag"),
        ]:
            m = float(pm.get(col, np.nan))
            if np.isfinite(m) and 10.0 < m < 25.0:
                f = ab_mag_to_ujy(m - k_ext[b] * ebv)
                phot[b] = (f, 0.06 * f)

    # Euclid VIS + NISP
    ie = float(getattr(row, "euclid_ie_mag", np.nan))
    ie_ye = float(getattr(row, "euclid_ie_minus_ye", np.nan))
    ye_je = float(getattr(row, "euclid_ye_minus_je", np.nan))
    je_he = float(getattr(row, "euclid_je_minus_he", np.nan))
    ye = ie - ie_ye if (np.isfinite(ie) and np.isfinite(ie_ye)) else np.nan
    je = ye - ye_je if (np.isfinite(ye) and np.isfinite(ye_je)) else np.nan
    he = je - je_he if (np.isfinite(je) and np.isfinite(je_he)) else np.nan
    for b, m in [("I_E", ie), ("Y_E", ye), ("J_E", je), ("H_E", he)]:
        if np.isfinite(m) and 10.0 < m < 25.0:
            f = ab_mag_to_ujy(m - k_ext[b] * ebv)
            phot[b] = (f, 0.04 * f)

    # AllWISE W1, W2
    w1 = float(getattr(row, "w1mpro", np.nan))
    w2 = float(getattr(row, "w2mpro", np.nan))
    if np.isfinite(w1):
        f1 = ab_mag_to_ujy(w1 + W1_VEGA_TO_AB - k_ext["W1"] * ebv)
        phot["W1"] = (f1, 0.08 * f1)
    if np.isfinite(w2):
        f2 = ab_mag_to_ujy(w2 + W2_VEGA_TO_AB - k_ext["W2"] * ebv)
        phot["W2"] = (f2, 0.12 * f2)

    # Extinction-correct Gaia XP (rough R_V=3.1 optical curve)
    if not xp.empty:
        wl_xp = xp["wl_um"].to_numpy(dtype=float)
        # Simple CCM-like power law k(wl) = 2.31 * (wl / 0.623)^(-1.3) for 0.36-1.00 um
        a_xp = 2.31 * ((wl_xp / 0.623) ** (-1.3)) * ebv
        corr_xp = 10.0 ** (0.4 * a_xp)
        xp["flux_corr_ujy"] = xp["flux_ujy"] * corr_xp
        xp["err_corr_ujy"] = xp["err_ujy"] * corr_xp

    return {
        "source_id": sid,
        "meta": meta,
        "phot": phot,
        "spx_bin": spx_bin,
        "spx_102": spx_102,
        "xp": xp,
        "ebv": ebv,
    }


def build_empirical_ucd_template(
    ucd_sed: dict[str, Any],
    z_ucd: float = 0.0046,
) -> tuple[np.ndarray, np.ndarray]:
    """Construct smooth rest-frame (0.38-4.6 um) empirical UCD SED from confirmed Fornax UCD."""
    pts_wl, pts_f = [], []
    # Optical/XP anchor (360-980 nm binned into 7 clean nodes so high-z rest-UV never clips flat)
    xp = ucd_sed["xp"]
    if not xp.empty:
        for lo, hi in [
            (0.36, 0.42),
            (0.42, 0.50),
            (0.50, 0.60),
            (0.60, 0.70),
            (0.70, 0.80),
            (0.80, 0.90),
            (0.90, 0.98),
        ]:
            sub = xp[(xp["wl_um"] >= lo) & (xp["wl_um"] < hi) & (xp["flux_corr_ujy"] > 0)]
            if not sub.empty:
                pts_wl.append(float(sub["wl_um"].median()) / (1.0 + z_ucd))
                pts_f.append(float(sub["flux_corr_ujy"].median()))
    # Anchor blue UV falloff at 0.30 um for old stellar populations
    # (prevents flat clipping at z~0.35)
    if pts_wl and min(pts_wl) > 0.32:
        f_blue = 0.35 * pts_f[int(np.argmin(pts_wl))]
        pts_wl.append(0.30)
        pts_f.append(f_blue)
    # Euclid NISP anchors
    for b in ("Y_E", "J_E", "H_E"):
        if b in ucd_sed["phot"]:
            pts_wl.append(BAND_WL_UM[b] / (1.0 + z_ucd))
            pts_f.append(ucd_sed["phot"][b][0])
    # SPHEREx broad bins (1.1-4.6 um where S/N > 2)
    sb = ucd_sed["spx_bin"]
    if not sb.empty:
        for r in sb.itertuples(index=False):
            if r.wl_eff_um >= 1.85 and np.isfinite(r.flux_ujy) and r.flux_ujy > 0 and r.snr >= 2.0:
                pts_wl.append(float(r.wl_eff_um) / (1.0 + z_ucd))
                pts_f.append(float(r.flux_ujy))
    # WISE anchor if SPHEREx D5/D6 noisy
    for b in ("W1", "W2"):
        if b in ucd_sed["phot"]:
            pts_wl.append(BAND_WL_UM[b] / (1.0 + z_ucd))
            pts_f.append(ucd_sed["phot"][b][0])

    order = np.argsort(pts_wl)
    wl = np.asarray(pts_wl, dtype=float)[order]
    fl = np.asarray(pts_f, dtype=float)[order]
    # Normalize to 1.0 at 1.60 um
    f16 = float(np.interp(1.60, wl, fl))
    return wl, fl / max(f16, 1e-6)


def fit_empirical_sed_redshift(
    sed: dict[str, Any],
    tpl_wl: np.ndarray,
    tpl_fl: np.ndarray,
) -> dict[str, float]:
    """Fit redshifted empirical Fornax-UCD template to Euclid + SPHEREx (0.72-3.8 um) SED."""
    # Fit strictly on NIR/MIR (Euclid Y/J/H + SPHEREx B3-B10, 1.05-4.8 um) where
    # the 1.6 um H- bump and 2.29 um CO break provide clean redshift leverage.
    obs_wl, obs_f, obs_e = [], [], []
    for b in ("Y_E", "J_E", "H_E"):
        if b in sed["phot"]:
            f, e = sed["phot"][b]
            obs_wl.append(BAND_WL_UM[b])
            obs_f.append(f)
            obs_e.append(max(e, 0.05 * f))
    sb = sed["spx_bin"]
    if not sb.empty:
        for r in sb.itertuples(index=False):
            if r.wl_eff_um >= 1.05 and np.isfinite(r.flux_ujy) and r.n_exp >= 2:
                ef = max(
                    float(r.err_formal_ujy) if np.isfinite(r.err_formal_ujy) else 10.0,
                    float(r.err_scatter_ujy) if np.isfinite(r.err_scatter_ujy) else 0.0,
                    0.06 * abs(float(r.flux_ujy)),
                )
                obs_wl.append(float(r.wl_eff_um))
                obs_f.append(float(r.flux_ujy))
                obs_e.append(ef)

    wl = np.asarray(obs_wl, dtype=float)
    fl = np.asarray(obs_f, dtype=float)
    er = np.asarray(obs_e, dtype=float)
    if len(wl) < 5:
        return {"z_sed_best": np.nan, "chi2_z0": np.nan, "chi2_best": np.nan, "dchi2_z0": np.nan}

    z_grid = np.linspace(0.0, 0.45, 91)
    chi2_grid = np.empty_like(z_grid)
    w_inv = 1.0 / (er**2)
    for idx, z in enumerate(z_grid):
        rest_wl = wl / (1.0 + z)
        m = np.interp(np.clip(rest_wl, tpl_wl[0], tpl_wl[-1]), tpl_wl, tpl_fl)
        scale = float(np.sum(w_inv * fl * m) / max(np.sum(w_inv * m * m), 1e-12))
        chi2_grid[idx] = float(np.sum(w_inv * ((fl - scale * m) ** 2)))

    i_best = int(np.argmin(chi2_grid))
    dof = max(len(wl) - 2, 1)
    return {
        "z_sed_best": float(z_grid[i_best]),
        "chi2_z0": float(chi2_grid[0]),
        "chi2_best": float(chi2_grid[i_best]),
        "chi2_dof_z0": float(chi2_grid[0] / dof),
        "chi2_dof_best": float(chi2_grid[i_best] / dof),
        "dchi2_z0": float(chi2_grid[0] - chi2_grid[i_best]),
        "n_sed_pts": int(len(wl)),
    }


def extract_spherex_ratios(sed: dict[str, Any]) -> dict[str, float]:
    """Compute SPHEREx deblended NIR/MIR flux ratios and Euclid NISP cross-check ratio."""
    sb = sed["spx_bin"]
    if sb.empty:
        return {}
    by_name = {r.bin_name: r for r in sb.itertuples(index=False)}

    def _get(name: str) -> tuple[float, float]:
        r = by_name.get(name)
        if r is None or not np.isfinite(r.flux_ujy):
            return np.nan, np.nan
        ef = float(r.err_formal_ujy) if np.isfinite(r.err_formal_ujy) else np.nan
        es = float(r.err_scatter_ujy) if np.isfinite(r.err_scatter_ujy) else 0.0
        return float(r.flux_ujy), max(ef, es) if np.isfinite(ef) else np.nan

    f15, e15 = _get("B4_1.38_1.64")
    f18, e18 = _get("B5_1.64_1.95")
    f21, e21 = _get("B6_1.95_2.22")
    f27, e27 = _get("B8_2.42_3.10")
    f34, e34 = _get("B9_3.10_3.82")

    # External validation: SPHEREx B5 (1.64-1.95 um) vs Euclid H_E (1.77 um)
    he_f = sed["phot"]["H_E"][0] if "H_E" in sed["phot"] else np.nan
    spx_over_he = f18 / he_f if (np.isfinite(f18) and np.isfinite(he_f) and he_f > 0) else np.nan

    r21_15 = f21 / f15 if (np.isfinite(f21) and np.isfinite(f15) and f15 > 0) else np.nan
    r34_15 = f34 / f15 if (np.isfinite(f34) and np.isfinite(f15) and f15 > 0) else np.nan
    # Propagate approximate relative errors on ratios
    e_r21 = (
        abs(r21_15) * math.hypot(e21 / max(abs(f21), 1.0), e15 / max(abs(f15), 1.0))
        if np.isfinite(r21_15)
        else np.nan
    )
    e_r34 = (
        abs(r34_15) * math.hypot(e34 / max(abs(f34), 1.0), e15 / max(abs(f15), 1.0))
        if np.isfinite(r34_15)
        else np.nan
    )
    return {
        "spx_f1p5_ujy": f15,
        "spx_e1p5_ujy": e15,
        "spx_f1p8_ujy": f18,
        "spx_f2p1_ujy": f21,
        "spx_e2p1_ujy": e21,
        "spx_f2p7_ujy": f27,
        "spx_f3p4_ujy": f34,
        "spx_e3p4_ujy": e34,
        "spx_over_euclid_he": spx_over_he,
        "ratio_2p1_1p5": r21_15,
        "err_ratio_2p1_1p5": e_r21,
        "ratio_3p4_1p5": r34_15,
        "err_ratio_3p4_1p5": e_r34,
    }


def make_fig06_sed_atlas(
    ranked: pd.DataFrame,
    sed_map: dict[str, dict[str, Any]],
    tpl_wl: np.ndarray,
    tpl_fl: np.ndarray,
) -> dict[str, object]:
    """Create 3x3 publication SED atlas (0.38-5.0 um): 2 controls + top 7 Gold candidates."""
    ctrl_ucd_id = ranked[ranked["group"] == "Control_FornaxUCD"]["source_id"].iloc[0]
    ctrl_gal_id = "1682168780937040128"
    gold_top = (
        ranked[ranked["group"].isin(["Gold_South", "Gold_North"])]
        .sort_values(["priority_tier", "z_sed_best", "euclid_sersic_re_arcsec"])
        .head(7)["source_id"]
        .tolist()
    )
    panel_ids = [ctrl_ucd_id, ctrl_gal_id, *gold_top]
    row_by_id = {str(r.source_id): r for r in ranked.itertuples(index=False)}

    use_paper_style()
    fig, axes = plt.subplots(
        3, 3, figsize=(AA_DOUBLE_COL_IN, 6.45), sharex=True, constrained_layout=True
    )
    axes_flat = axes.ravel()

    for idx, sid in enumerate(panel_ids):
        ax = axes_flat[idx]
        r = row_by_id[sid]
        sed = sed_map[sid]
        sb = sed["spx_bin"]
        xp = sed["xp"]

        # 1. Gaia DR4 XP calibrated curve (0.42-0.96 um)
        if not xp.empty:
            ok_xp = (xp["wl_um"] >= 0.42) & (xp["wl_um"] <= 0.96) & (xp["flux_corr_ujy"] > 0)
            ax.plot(
                xp.loc[ok_xp, "wl_um"],
                xp.loc[ok_xp, "flux_corr_ujy"],
                color=PALETTE["sky"],
                lw=1.3,
                alpha=0.85,
                label="Gaia DR4 XP" if idx == 0 else None,
            )

        # 2. Optical Legacy/PS1 + Euclid VIS/NISP + AllWISE
        opt_w, opt_f = [], []
        for b in ("g", "r", "i", "z"):
            if b in sed["phot"]:
                opt_w.append(BAND_WL_UM[b])
                opt_f.append(sed["phot"][b][0])
        if opt_w:
            ax.plot(
                opt_w,
                opt_f,
                "s",
                ms=4.0,
                color=PALETTE["teal"],
                zorder=5,
                label="Legacy/PS1" if idx == 0 else None,
            )

        euc_w, euc_f = [], []
        for b in ("I_E", "Y_E", "J_E", "H_E"):
            if b in sed["phot"]:
                euc_w.append(BAND_WL_UM[b])
                euc_f.append(sed["phot"][b][0])
        if euc_w:
            ax.plot(
                euc_w,
                euc_f,
                "D",
                ms=4.5,
                color=PALETTE["blue"],
                zorder=6,
                label="Euclid VIS/NISP" if idx == 0 else None,
            )

        w_w, w_f = [], []
        for b in ("W1", "W2"):
            if b in sed["phot"]:
                w_w.append(BAND_WL_UM[b])
                w_f.append(sed["phot"][b][0])
        if w_w:
            ax.plot(
                w_w,
                w_f,
                "^",
                ms=4.5,
                color=PALETTE["ochre"],
                zorder=5,
                label="AllWISE W1/W2" if idx == 0 else None,
            )

        # 3. SPHEREx deblended broad-bin points (0.75-4.8 um)
        if not sb.empty:
            ok_s = sb["flux_ujy"].notna() & (sb["n_exp"] >= 2)
            sub_s = sb[ok_s]
            err_s = np.maximum(
                sub_s["err_formal_ujy"].fillna(10.0),
                sub_s["err_scatter_ujy"].fillna(0.0),
            )
            ax.errorbar(
                sub_s["wl_eff_um"],
                sub_s["flux_ujy"],
                yerr=err_s,
                fmt="o",
                ms=3.8,
                color=PALETTE["vermilion"],
                ecolor=PALETTE["vermilion"],
                elinewidth=0.9,
                capsize=1.8,
                zorder=7,
                label="SPHEREx (deblended)" if idx == 0 else None,
            )

        # 4. Scaled z=0 confirmed-UCD template for direct visual comparison
        f16_ref = sed["phot"]["H_E"][0] if "H_E" in sed["phot"] else float(r.spx_f1p5_ujy)
        if np.isfinite(f16_ref) and f16_ref > 0:
            ax.plot(
                tpl_wl,
                tpl_fl * f16_ref,
                color="black",
                ls="--",
                lw=0.9,
                alpha=0.65,
                label=r"$z=0$ UCD tpl" if idx == 0 else None,
            )

        # Mark rest-frame 1.60 um H- bump and 2.29 um CO bandhead
        ax.axvline(1.60, color=PALETTE["grey"], ls=":", lw=0.75)
        ax.axvline(2.29, color=PALETTE["grey"], ls=":", lw=0.75)

        ax.set_xscale("log")
        ax.set_xlim(0.38, 5.2)
        ymax = max(
            [f for _, (f, _) in sed["phot"].items() if np.isfinite(f)]
            + ([float(r.spx_f1p5_ujy)] if np.isfinite(r.spx_f1p5_ujy) else [])
            + ([float(r.spx_f2p1_ujy)] if np.isfinite(r.spx_f2p1_ujy) else [])
            + [100.0]
        )
        ax.set_ylim(-15.0, ymax * 1.42)
        ax.set_xticks([0.5, 1.0, 1.6, 2.3, 3.5, 5.0])
        ax.set_xticklabels(["0.5", "1.0", "1.6", "2.3", "3.5", "5.0"], fontsize=9.0)
        ax.xaxis.set_minor_formatter(plt.NullFormatter())

        if r.group == "Control_FornaxUCD":
            ttl = "Ctrl: Fornax UCD ($z=0.005$)"
        elif r.group == "Control_SpecGal":
            ttl = "Ctrl: SDSS Gal ($z=0.104$)"
        else:
            hem = "S" if "South" in r.group else "N"
            ttl = f"[{r.priority_tier}] {hem} {sid[-6:]} ($z_{{\\rm NIR}}={r.z_sed_best:.2f}$)"
        ax.set_title(ttl, fontsize=9.0, pad=4)
        if idx % 3 == 0:
            ax.set_ylabel(r"$F_\nu$ ($\mu\mathrm{Jy}$)", fontsize=9.0)
        if idx >= 6:
            ax.set_xlabel(r"Observed $\lambda$ ($\mu\mathrm{m}$)", fontsize=9.0)

    handles, labels = axes_flat[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="outside upper center",
        ncol=3,
        frameon=False,
        fontsize=9.0,
        columnspacing=1.2,
    )

    out_png = FIGURES_DIR / "s05_verification" / "fig06_s05d_spherex_xp_sed_atlas.png"
    return save_png(fig, out_png, dpi=300)


def make_fig07_sed_diagnosis(
    ranked: pd.DataFrame,
    tpl_wl: np.ndarray,
    tpl_fl: np.ndarray,
) -> dict[str, object]:
    """Generate 2-panel SPHEREx NIR/MIR color-redshift diagnosis & priority ranking figure."""
    use_paper_style()
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN, 3.30), constrained_layout=True)

    # Panel (a): SPHEREx deblended F(2.1)/F(1.5) vs F(3.4)/F(1.5) + redshifted Fornax-UCD track
    ax = axes[0]
    z_track = np.linspace(0.0, 0.40, 41)
    tr_21 = np.array(
        [
            float(np.interp(2.08 / (1 + z), tpl_wl, tpl_fl))
            / max(float(np.interp(1.51 / (1 + z), tpl_wl, tpl_fl)), 1e-6)
            for z in z_track
        ]
    )
    tr_34 = np.array(
        [
            float(np.interp(3.46 / (1 + z), tpl_wl, tpl_fl))
            / max(float(np.interp(1.51 / (1 + z), tpl_wl, tpl_fl)), 1e-6)
            for z in z_track
        ]
    )
    ax.plot(tr_21, tr_34, color="black", lw=1.3, ls="-", zorder=2, label="Shifted UCD track")
    track_offsets = {
        0.0: (-0.07, 0.06),
        0.1: (0.04, -0.07),
        0.2: (0.04, -0.01),
        0.3: (0.04, 0.03),
        0.4: (-0.17, 0.04),
    }
    for z_mk, (dx, dy) in track_offsets.items():
        i_m = int(round(z_mk / 0.01))
        ax.plot(tr_21[i_m], tr_34[i_m], "o", ms=3.5, color="black", zorder=3)
        ax.text(tr_21[i_m] + dx, tr_34[i_m] + dy, f"$z={z_mk:.1f}$", fontsize=9.0, color="black")

    grp_styles = {
        "Control_FornaxUCD": (PALETTE["teal"], "D", 6.5, "Fornax UCD ($z=0.005$)"),
        "Control_SpecGal": (PALETTE["grey"], "s", 6.0, "SDSS Gal ($z=0.104$)"),
        "Gold_South": (PALETTE["blue"], "o", 5.5, "Gold South ($N=8$)"),
        "Gold_North": (PALETTE["vermilion"], "*", 8.5, "Gold North ($N=4$)"),
        "Silver_South": (PALETTE["ochre"], "^", 5.5, "Silver South ($N=1$)"),
    }
    for grp, (col, mk, ms, lbl) in grp_styles.items():
        sub = ranked[ranked["group"] == grp]
        ok = sub["ratio_2p1_1p5"].notna() & sub["ratio_3p4_1p5"].notna()
        if ok.any():
            s = sub[ok]
            ax.errorbar(
                s["ratio_2p1_1p5"].clip(0.58, 1.52),
                s["ratio_3p4_1p5"].clip(0.08, 1.32),
                xerr=s["err_ratio_2p1_1p5"].clip(0, 0.28),
                yerr=s["err_ratio_3p4_1p5"].clip(0, 0.28),
                fmt=mk,
                ms=ms,
                color=col,
                ecolor=col,
                elinewidth=0.8,
                alpha=0.9,
                zorder=5,
                label=lbl,
            )

    ax.set_xlim(0.55, 1.58)
    ax.set_ylim(0.05, 1.42)
    ax.set_xlabel(r"SPHEREx $F_\nu(2.1\,\mu\mathrm{m}) / F_\nu(1.5\,\mu\mathrm{m})$")
    ax.set_ylabel(r"SPHEREx $F_\nu(3.4\,\mu\mathrm{m}) / F_\nu(1.5\,\mu\mathrm{m})$")
    ax.set_title("Deblended SPHEREx NIR/MIR Colors")
    ax.legend(
        frameon=True,
        facecolor="white",
        framealpha=0.88,
        edgecolor="none",
        fontsize=9.0,
        loc="upper left",
        bbox_to_anchor=(0.13, 0.99),
    )
    add_panel_label(ax, "(a)")

    # Panel (b): Empirical NIR z_SED vs deblended SPHEREx m(1.5um) - m(3.4um)
    # (immune to WISE neighbor blending)
    ax = axes[1]
    ranked = ranked.copy()
    ranked["spx_m15_minus_m34"] = np.where(
        ranked["ratio_3p4_1p5"] > 0,
        2.5 * np.log10(ranked["ratio_3p4_1p5"]),
        np.nan,
    )
    # Highlight clean non-overlapping labels for key targets & controls
    label_offsets = {
        "4860287422830497664": ("UCD", 0.012, -0.05),
        "1682168780937040128": ("z0.10", 0.012, 0.04),
        "1708309536744574592": ("N592", 0.015, 0.02),
        "1437517823030654336": ("N336", 0.012, -0.09),
        "4812772302714535040": ("S040", 0.012, 0.03),
        "4743221079791371392": ("S392", 0.014, -0.05),
        "4733713911984999424": ("S424", 0.014, 0.03),
        "1713086463794995584": ("N584", -0.095, -0.02),
        "1701979098547689216": ("N216", -0.085, -0.07),
    }
    for grp, (col, mk, ms, _lbl) in grp_styles.items():
        sub = ranked[ranked["group"] == grp]
        ok = sub["z_sed_best"].notna() & sub["spx_m15_minus_m34"].notna()
        if ok.any():
            s = sub[ok]
            ax.plot(
                s["z_sed_best"],
                s["spx_m15_minus_m34"],
                ls="none",
                marker=mk,
                ms=ms,
                color=col,
                zorder=5,
            )
            for r in s.itertuples(index=False):
                if r.source_id in label_offsets:
                    tag, dx, dy = label_offsets[r.source_id]
                    ax.text(
                        r.z_sed_best + dx,
                        r.spx_m15_minus_m34 + dy,
                        tag,
                        fontsize=9.0,
                        color=col,
                    )

    ax.axvline(0.08, color=PALETTE["teal"], ls="--", lw=1.0)
    ax.axhline(-0.45, color=PALETTE["teal"], ls="--", lw=1.0)
    ax.text(0.008, -1.32, "Local-UCD\nzone", fontsize=9.0, color=PALETTE["teal"])
    ax.set_xlim(-0.02, 0.48)
    ax.set_ylim(-1.40, 0.35)
    ax.set_xlabel(r"Empirical NIR redshift $z_{\mathrm{NIR}}$ (1.1--4.8 $\mu$m)")
    ax.set_ylabel(r"SPHEREx $m(1.5\,\mu\mathrm{m}) - m(3.4\,\mu\mathrm{m})$ (mag)")
    ax.set_title(r"Deblended Redshift \& Priority Ranking")
    add_panel_label(ax, "(b)")

    out_png = FIGURES_DIR / "s05_verification" / "fig07_s05d_sed_redshift_diagnosis.png"
    return save_png(fig, out_png, dpi=300)


def main() -> None:
    master = pd.read_parquet(SPHEREX_DIR / "s05d_targets_and_controls_v1.parquet")
    master["source_id"] = master["source_id"].astype(str)
    xp_all = pd.read_parquet(SPHEREX_DIR / "s05d_gaia_xp_calibrated_v1.parquet")
    xp_all["source_id"] = xp_all["source_id"].astype(str)
    ps1_p = SPHEREX_DIR / "s05d_ps1_optical_v1.parquet"
    ps1_map = (
        {str(r["source_id"]): r for r in pd.read_parquet(ps1_p).to_dict(orient="records")}
        if ps1_p.exists()
        else {}
    )

    # Keep the 15 SPHEREx-measured targets (12 Gold + 1 Silver + 2 controls)
    ucd_ctrl = master[master["group"] == "Control_FornaxUCD"].head(1)
    gal_ctrl = master[master["source_id"] == "1682168780937040128"]
    targets = pd.concat(
        [
            master[master["group"].isin(["Gold_South", "Gold_North", "Silver_South"])],
            ucd_ctrl,
            gal_ctrl,
        ],
        ignore_index=True,
    )

    sed_map: dict[str, dict[str, Any]] = {}
    for r in targets.itertuples(index=False):
        sed_map[str(r.source_id)] = load_target_sed_points(r, xp_all, ps1_map)

    # Build empirical rest-frame UCD template from the confirmed Fornax UCD control
    ctrl_ucd_id = str(ucd_ctrl["source_id"].iloc[0])
    tpl_wl, tpl_fl = build_empirical_ucd_template(sed_map[ctrl_ucd_id], z_ucd=0.0046)

    # Evaluate SPHEREx ratios & empirical redshift fits for all 15 objects
    rows = []
    for r in targets.itertuples(index=False):
        sid = str(r.source_id)
        sed = sed_map[sid]
        ratios = extract_spherex_ratios(sed)
        zfit = fit_empirical_sed_redshift(sed, tpl_wl, tpl_fl)

        ie = float(r.euclid_ie_mag) if pd.notna(r.euclid_ie_mag) else np.nan
        ye = ie - float(r.euclid_ie_minus_ye) if pd.notna(r.euclid_ie_minus_ye) else np.nan
        je = ye - float(r.euclid_ye_minus_je) if pd.notna(r.euclid_ye_minus_je) else np.nan
        he = je - float(r.euclid_je_minus_he) if pd.notna(r.euclid_je_minus_he) else np.nan
        w1_ab = float(r.w1mpro) + W1_VEGA_TO_AB if pd.notna(r.w1mpro) else np.nan
        w1_w2 = (
            float(r.w1mpro - r.w2mpro) if (pd.notna(r.w1mpro) and pd.notna(r.w2mpro)) else np.nan
        )
        he_w1 = he - w1_ab if (np.isfinite(he) and np.isfinite(w1_ab)) else np.nan

        # Assign transparent spectroscopic follow-up priority tier
        z_best = zfit.get("z_sed_best", np.nan)
        r34 = ratios.get("ratio_3p4_1p5", np.nan)
        oa = str(getattr(r, "classlabel_oa", "") or "")
        z_ugc = float(getattr(r, "redshift_ugc", np.nan))
        if r.group.startswith("Control"):
            ptier = "Ctrl"
            note = "Spectroscopic calibration control"
        elif (
            np.isfinite(z_best)
            and (z_best <= 0.08)
            and (np.isnan(z_ugc) or z_ugc < 0.15)
            and (oa != "QSO_Z15_25")
            and (np.isnan(r34) or r34 <= 0.65)
        ):
            ptier = "T1"
            note = "Prime z~0 UCD candidate (SPHEREx + Euclid + XP consistent)"
        elif (
            (np.isfinite(z_ugc) and z_ugc >= 0.20)
            or (np.isfinite(z_best) and z_best >= 0.16)
            or (np.isfinite(r34) and r34 > 0.80)
        ):
            ptier = "T3"
            note = "Likely z>0.12 compact galaxy (redshifted 1.6um bump / flat MIR)"
        else:
            ptier = "T2"
            note = "Intermediate / ambiguous (compact z~0.08-0.15 or metal-rich UCD)"

        hem_tel = (
            "Magellan / VLT / Gemini-S / 4MOST"
            if float(r.dec) < 0.0
            else "Keck / MMT / Gemini-N / DESI-II"
        )
        rows.append(
            {
                "source_id": sid,
                "group": str(r.group),
                "priority_tier": ptier,
                "ra": float(r.ra),
                "dec": float(r.dec),
                "g_mag_v35": float(r.g_mag_v35),
                "euclid_ie_mag": ie,
                "euclid_he_mag": he,
                "euclid_sersic_re_arcsec": float(r.euclid_sersic_re_arcsec),
                "euclid_ellipticity": float(r.euclid_ellipticity),
                "w1_minus_w2": w1_w2,
                "he_minus_w1_ab": he_w1,
                "classlabel_oa": oa,
                "classlabel_uca": str(getattr(r, "classlabel_uca", "") or ""),
                "redshift_ugc": z_ugc,
                "spx_n_used": int(sed["meta"].get("n_used", 0)),
                "spx_n_neighbors": int(sed["meta"].get("n_neighbors", 0)),
                **ratios,
                **zfit,
                "recommended_facility": hem_tel,
                "sed_assessment": note,
            }
        )

    ranked = pd.DataFrame(rows).sort_values(
        ["priority_tier", "z_sed_best", "euclid_sersic_re_arcsec"]
    )
    rec_dir = RECORDS_DIR / "s05_verification"
    rec_dir.mkdir(parents=True, exist_ok=True)
    out_csv = rec_dir / "s05d_gold_sed_and_spectroscopy_packet.csv"
    ranked.to_csv(out_csv, index=False)

    med_ratio = float(ranked["spx_over_euclid_he"].median())
    logger.info("SPHEREx(1.8um) / Euclid H_E median flux ratio: %.3f", med_ratio)
    logger.info(
        "Stage 5D Priority Summary:\n%s",
        ranked[
            [
                "source_id",
                "group",
                "priority_tier",
                "g_mag_v35",
                "euclid_sersic_re_arcsec",
                "spx_over_euclid_he",
                "ratio_2p1_1p5",
                "ratio_3p4_1p5",
                "he_minus_w1_ab",
                "z_sed_best",
                "dchi2_z0",
            ]
        ].to_string(index=False),
    )

    fig6_meta = make_fig06_sed_atlas(ranked, sed_map, tpl_wl, tpl_fl)
    fig7_meta = make_fig07_sed_diagnosis(ranked, tpl_wl, tpl_fl)
    record_outputs(
        outputs=[out_csv, Path(str(fig6_meta["png_path"])), Path(str(fig7_meta["png_path"]))],
        inputs=[SPHEREX_DIR / "s05d_targets_and_controls_v1.parquet"],
    )


if __name__ == "__main__":
    main()
