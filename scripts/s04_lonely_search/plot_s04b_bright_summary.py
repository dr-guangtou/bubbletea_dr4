"""Stage 4B Publication Figure: All-Sky Bright (G <= 20.0) Lonely-UCD Search & L4 Veto Breakdown.

Reads the Stage 4B L4-vetted bright catalog and L4 breakdown CSV to produce a 2-panel
publication figure:
- (a) Mollweide sky map of the 5,134 bright Option D survivors across 14,850.2 deg^2,
      highlighting unvetoed L4 survivors and the Euclid DR1 Option E_core compact shortlist.
- (b) Layer L4 archival veto disposition breakdown (DESI DR1, SIMBAD, SDSS DR18, SGA-2020,
      Euclid DR1 VIS/NISP, and remaining unvetoed candidates).
"""

from __future__ import annotations

import logging
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from bubbletea_dr4.config import FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

STATUS_LABELS = {
    "unvetoed_candidate": "Unvetoed L4\ncandidates",
    "veto_desi_dr1_spec": "DESI DR1\n($z$ / QSO / star)",
    "veto_simbad_known_contaminant": "SIMBAD known\ngal / QSO / star",
    "veto_euclid_vis_morphology_or_motion": "Euclid DR1 VIS\nresolved / motion",
    "veto_sga2020_galaxy_superposition": "SGA-2020 host\n($<1.5\\,R_{26}$)",
    "veto_sdss_dr18_spec": "SDSS DR18\n($z$ / QSO / star)",
}

STATUS_COLORS = {
    "unvetoed_candidate": PALETTE["blue"],
    "veto_desi_dr1_spec": PALETTE["vermilion"],
    "veto_simbad_known_contaminant": PALETTE["ochre"],
    "veto_euclid_vis_morphology_or_motion": PALETTE["teal"],
    "veto_sga2020_galaxy_superposition": PALETTE["magenta"],
    "veto_sdss_dr18_spec": PALETTE["sky"],
}


def wrap_ra_mollweide(ra_deg: np.ndarray) -> np.ndarray:
    """Wrap RA (deg) into [-pi, +pi] radians with RA increasing to the left."""
    ra_wrap = np.remainder(ra_deg + 180.0, 360.0) - 180.0
    return -np.radians(ra_wrap)


def main() -> None:
    in_pq = STORAGE_DIR / "s04_bright" / "s04b_bright_l4_vetted_v1.parquet"
    bd_csv = RECORDS_DIR / "s04_lonely_search" / "s04b_l4_veto_breakdown.csv"
    df = pd.read_parquet(in_pq)
    bd = pd.read_csv(bd_csv)

    use_paper_style()
    fig = plt.figure(figsize=(AA_DOUBLE_COL_IN, 3.45))
    gs = fig.add_gridspec(
        1, 2, width_ratios=[1.25, 1.0], wspace=0.56, left=0.03, right=0.98, top=0.89, bottom=0.19
    )

    # Panel (a): Mollweide sky distribution
    ax0 = fig.add_subplot(gs[0, 0], projection="mollweide")
    vetoed = df[~df["l4_pass"]]
    unv = df[df["l4_pass"]]
    euc_core = df[
        df["l4_pass"] & df.get("pass_option_e_core", pd.Series(False, index=df.index)).fillna(False)
    ]

    ax0.scatter(
        wrap_ra_mollweide(vetoed["ra"].to_numpy(dtype=float)),
        np.radians(vetoed["dec"].to_numpy(dtype=float)),
        s=2.0,
        c=PALETTE["grey"],
        alpha=0.35,
        rasterized=True,
        label=f"L4 vetoed ($N={len(vetoed):,}$)",
    )
    ax0.scatter(
        wrap_ra_mollweide(unv["ra"].to_numpy(dtype=float)),
        np.radians(unv["dec"].to_numpy(dtype=float)),
        s=3.5,
        c=PALETTE["blue"],
        alpha=0.55,
        rasterized=True,
        label=f"L4 unvetoed ($N={len(unv):,}$)",
    )
    if not euc_core.empty:
        ax0.scatter(
            wrap_ra_mollweide(euc_core["ra"].to_numpy(dtype=float)),
            np.radians(euc_core["dec"].to_numpy(dtype=float)),
            s=36.0,
            marker="*",
            c=PALETTE["vermilion"],
            edgecolors="black",
            linewidths=0.4,
            zorder=5,
            label=f"Euclid Option E$_{{\\rm core}}$ ($N={len(euc_core)}$)",
        )

    ax0.grid(True, color="#cccccc", lw=0.5, alpha=0.7)
    ax0.set_xticks(np.radians([-120.0, -60.0, 0.0, 60.0, 120.0]))
    ax0.set_xticklabels(
        [r"$120^\circ$", r"$60^\circ$", r"$0^\circ$", r"$300^\circ$", r"$240^\circ$"],
        fontsize=9.0,
    )
    ax0.tick_params(axis="y", labelsize=9.0)
    ax0.set_title(r"All-Sky Bright ($G \le 20.0$) Lonely-Sky Sweep", pad=10, fontsize=9.5)
    ax0.legend(
        frameon=True,
        facecolor="white",
        framealpha=0.92,
        edgecolor="#dddddd",
        fontsize=9.0,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.06),
        ncol=1,
        markerscale=1.4,
    )
    ax0.text(-0.04, 1.05, r"\textbf{(a)}", transform=ax0.transAxes, fontsize=9.5, va="bottom")

    # Panel (b): L4 veto breakdown horizontal bar chart
    ax1 = fig.add_subplot(gs[0, 1])
    bd_plot = bd.sort_values("count", ascending=True).reset_index(drop=True)
    y_pos = np.arange(len(bd_plot))
    labels = [STATUS_LABELS.get(s, s) for s in bd_plot["l4_status"]]
    colors = [STATUS_COLORS.get(s, PALETTE["grey"]) for s in bd_plot["l4_status"]]
    counts = bd_plot["count"].to_numpy(dtype=int)
    fracs = 100.0 * bd_plot["fraction"].to_numpy(dtype=float)

    bars = ax1.barh(y_pos, counts, color=colors, edgecolor="none", height=0.66)
    max_c = int(counts.max()) if len(counts) > 0 else 1
    ax1.set_xlim(0, max_c * 1.62)
    for bar, cnt, frac in zip(bars, counts, fracs, strict=True):
        ax1.text(
            cnt + max_c * 0.03,
            bar.get_y() + bar.get_height() / 2.0,
            f"{cnt:,} ({frac:.1f}\\%)",
            va="center",
            ha="left",
            fontsize=9.0,
        )
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=9.0)
    ax1.set_xlabel("Bright Option D candidates", fontsize=9.0)
    ax1.set_title(r"Layer L4 Archival Vetoes ($N=5{,}134$)", pad=10, fontsize=9.5)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.tick_params(which="both", top=False, right=False)
    ax1.text(-0.34, 1.04, r"\textbf{(b)}", transform=ax1.transAxes, fontsize=9.5, va="bottom")

    out_png = FIGURES_DIR / "s04_lonely_search" / "fig03_s04b_bright_allsky_summary.png"
    fig_meta = save_png(fig, out_png, dpi=300)
    logger.info("Saved Stage 4B summary figure -> %s", fig_meta["png_path"])
    record_outputs(outputs=[Path(str(fig_meta["png_path"]))], inputs=[in_pq, bd_csv])


if __name__ == "__main__":
    main()
