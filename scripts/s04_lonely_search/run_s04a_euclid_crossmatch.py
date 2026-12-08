"""Stage 4A (Part 2): Euclid DR1 MER + Morphology cross-match, Option D purity audit & Option E.

Runs on the Stage 4A Part 1 outputs (``s04a_pilot_option_d_v1.parquet`` and
``s04a_pilot_calibration_stars_v1.parquet``):
1. Cross-matches Option D pilot survivors + 1,500 local calibration stars to Euclid DR1
   ``mer_catalogue_wide_survey`` via anonymous IRSA S3 HATS (0.70" calibrated radius).
2. Fetches ``dr1.mer_morphology_wide_survey`` by ``object_id`` via ESA Euclid TAP.
3. Calibrates the local Euclid VIS ``mumax_minus_mag`` 99% stellar locus and 7.56-yr
   Gaia DR4 -> Euclid DR1 astrometric scatter on the 1,500 pilot stars.
4. Cross-matches pilot survivors against DESI DR1 (``desi_dr1_zcat``, 26.5 deg^2 4-way overlap)
   and SIMBAD TAP to measure archival ground-truth contamination.
5. Evaluates Euclid-enhanced ``Option E`` (``selector_euclid_v1.yaml``), decomposes Option D
   real-sky contaminants (moving faint stars / unresolved binaries vs. resolved z > 0.05
   galaxies vs. compact UCD-like objects), and fetches Euclid VIS + NISP + Legacy DR10 cutouts
   for all G <= 20.0 pilot survivors plus top faint Option E candidates!
"""

from __future__ import annotations

import concurrent.futures
import json
import logging
from pathlib import Path
from typing import Any

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import yaml
from astropy.coordinates import SkyCoord

from bubbletea_dr4.access import check_storage_budget, crossmatch_points_to_lsdb
from bubbletea_dr4.config import CONFIG_DIR, FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.euclid import (
    EUCLID_BANDS,
    calibrate_euclid_stellar_locus,
    compute_euclid_ucd_features,
    crossmatch_points_to_euclid_hats,
    evaluate_option_e,
    fetch_euclid_band_cutout,
    fetch_euclid_morphology_by_ids,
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

PILOT_STORAGE_DIR = STORAGE_DIR / "s04_pilot"
QA_PILOT_DIR = STORAGE_DIR / "qa" / "s04_euclid_pilot"


def crossmatch_simbad_batch(df: pd.DataFrame, radius_arcsec: float = 2.0) -> pd.DataFrame:
    """Query SIMBAD TAP for known IDs on a bounded candidate list (bright / Option E)."""
    if df.empty:
        return pd.DataFrame(
            columns=["source_id", "simbad_main_id", "simbad_otype", "simbad_rvz_redshift"]
        )
    # Query SIMBAD via simple cone-union chunks (50 coords per chunk, fast & reliable)
    rows_out: list[dict[str, Any]] = []
    rad_deg = radius_arcsec / 3600.0
    sub = df[["source_id", "ra", "dec"]].drop_duplicates("source_id").reset_index(drop=True)
    for start in range(0, len(sub), 40):
        chunk = sub.iloc[start : start + 40]
        conds = " OR ".join(
            f"CONTAINS(POINT('ICRS', ra, dec), "
            f"CIRCLE('ICRS', {r.ra:.6f}, {r.dec:.6f}, {rad_deg:.6f})) = 1"
            for r in chunk.itertuples(index=False)
        )
        adql = f"SELECT main_id, otype, ra, dec, rvz_redshift FROM basic WHERE {conds}"
        try:
            resp = requests.post(
                "https://simbad.harvard.edu/simbad/sim-tap/sync",
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
                timeout=30,
            )
            if resp.status_code != 200:
                continue
            data = resp.json().get("data", [])
            if not data:
                continue
            sim_df = pd.DataFrame(
                data,
                columns=["simbad_main_id", "simbad_otype", "s_ra", "s_dec", "simbad_rvz_redshift"],
            )
            c_q = SkyCoord(chunk["ra"].to_numpy() * u.deg, chunk["dec"].to_numpy() * u.deg)
            c_s = SkyCoord(sim_df["s_ra"].to_numpy() * u.deg, sim_df["s_dec"].to_numpy() * u.deg)
            idx, sep2d, _ = c_q.match_to_catalog_sky(c_s)
            for qi, (si, sep) in enumerate(zip(idx, sep2d.arcsec, strict=True)):
                if sep <= radius_arcsec:
                    rows_out.append(
                        {
                            "source_id": str(chunk.iloc[qi]["source_id"]),
                            "simbad_main_id": str(sim_df.iloc[si]["simbad_main_id"]),
                            "simbad_otype": str(sim_df.iloc[si]["simbad_otype"]),
                            "simbad_rvz_redshift": sim_df.iloc[si]["simbad_rvz_redshift"],
                            "simbad_sep_arcsec": float(sep),
                        }
                    )
        except Exception as exc:
            logger.warning("SIMBAD batch %d skipped (%s)", start, exc)
    return pd.DataFrame(rows_out)


def fetch_pilot_cutout_qa(
    pilot_df: pd.DataFrame,
    cfg: dict[str, Any],
) -> pd.DataFrame:
    """Fetch Euclid VIS+NISP and Legacy DR10 cutouts for all G<=20 + top faint Option E targets."""
    c_cfg = cfg["cutouts"]
    bright = pilot_df[
        (pilot_df["g_mag_v35"] <= float(c_cfg["bright_g_max"])) & pilot_df["euclid_has_match"]
    ].copy()
    faint_e = (
        pilot_df[(pilot_df["g_mag_v35"] > float(c_cfg["bright_g_max"])) & pilot_df["pass_option_e"]]
        .sort_values("g_mag_v35")
        .head(int(c_cfg["faint_top_n"]))
        .copy()
    )
    targets = pd.concat([bright, faint_e], ignore_index=True).drop_duplicates(subset=["source_id"])
    targets = targets.sort_values(
        ["pass_option_e", "g_mag_v35"], ascending=[False, True]
    ).reset_index(drop=True)
    logger.info(
        "Fetching Euclid VIS+NISP & Legacy cutouts for %d pilot targets "
        "(G<=20: %d, faint Option E: %d)",
        len(targets),
        len(bright),
        len(faint_e),
    )

    QA_PILOT_DIR.mkdir(parents=True, exist_ok=True)
    tile_col = "tileid_euclid" if "tileid_euclid" in targets.columns else "tileid"
    tile_ids = [
        int(x) for x in pd.to_numeric(targets[tile_col], errors="coerce").dropna().unique().tolist()
    ]
    mosaic_cache = QA_PILOT_DIR / "euclid_mosaic_lookup.json"
    mosaics = lookup_euclid_mosaics_by_tiles(tile_ids, mosaic_cache)

    half_arcsec = float(c_cfg["euclid_half_size_arcsec"])

    def _fetch_one(row: Any) -> dict[str, Any]:
        sid = str(row.source_id)
        ra = float(row.ra)
        dec = float(row.dec)
        tid = str(int(getattr(row, tile_col))) if pd.notna(getattr(row, tile_col)) else ""
        t_entry = mosaics.get(tid, {})
        obj_dir = QA_PILOT_DIR / sid
        # Full 4-band VIS+NISP for all Option E targets; VIS+Legacy for already-rejected galaxies
        bands_use = EUCLID_BANDS if bool(row.pass_option_e) else ("VIS",)

        vis_ok = False
        nisp_count = 0
        for band in bands_use:
            if band not in t_entry:
                continue
            p_out = obj_dir / f"{sid}_{band.lower()}.fits"
            got = fetch_euclid_band_cutout(
                t_entry[band]["file_path"],
                t_entry[band]["file_name"],
                ra,
                dec,
                half_arcsec,
                p_out,
            )
            if got is not None:
                if band == "VIS":
                    vis_ok = True
                else:
                    nisp_count += 1

        leg_close = fetch_legacy_cutout_jpeg(
            ra, dec, obj_dir / f"{sid}_legacy_close.jpg", pixscale=0.1, size_px=240
        )
        leg_wide = fetch_legacy_cutout_jpeg(
            ra, dec, obj_dir / f"{sid}_legacy_wide.jpg", pixscale=0.5, size_px=240
        )
        return {
            "source_id": sid,
            "ra": ra,
            "dec": dec,
            "g_mag_v35": float(row.g_mag_v35),
            "euclid_ie_mag": float(row.euclid_ie_mag) if pd.notna(row.euclid_ie_mag) else np.nan,
            "euclid_mumax_minus_mag": float(row.euclid_mumax_minus_mag)
            if pd.notna(row.euclid_mumax_minus_mag)
            else np.nan,
            "euclid_sersic_re_arcsec": float(row.euclid_sersic_re_arcsec)
            if pd.notna(row.euclid_sersic_re_arcsec)
            else np.nan,
            "euclid_ellipticity": float(row.euclid_ellipticity)
            if pd.notna(row.euclid_ellipticity)
            else np.nan,
            "pass_option_e": bool(row.pass_option_e),
            "euclid_diagnostic_class": str(row.euclid_diagnostic_class),
            "vis_cutout_ok": vis_ok,
            "nisp_bands_ok": nisp_count,
            "legacy_close_ok": leg_close is not None,
            "legacy_wide_ok": leg_wide is not None,
        }

    qa_rows: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(_fetch_one, row) for row in targets.itertuples(index=False)]
        for done, fut in enumerate(concurrent.futures.as_completed(futs), start=1):
            qa_rows.append(fut.result())
            if done % 25 == 0 or done == len(targets):
                logger.info("  Downloaded cutouts for %d / %d pilot targets", done, len(targets))

    qa_df = (
        pd.DataFrame(qa_rows)
        .sort_values(["pass_option_e", "g_mag_v35"], ascending=[False, True])
        .reset_index(drop=True)
    )
    qa_df.to_csv(QA_PILOT_DIR / "s04a_cutout_manifest.csv", index=False)
    return qa_df


def make_fig01_euclid_audit(
    pilot_df: pd.DataFrame,
    cal_stars: pd.DataFrame,
    euclid_locus: dict[str, Any],
) -> dict[str, object]:
    """Generate Stage 4A Fig 1: Euclid VIS compactness, 7.5-yr displacement, and NISP colors."""
    use_paper_style(dpi=300)
    fig, axes = plt.subplots(2, 2, figsize=(AA_DOUBLE_COL_IN, 6.4))
    plt.subplots_adjust(wspace=0.52, hspace=0.34, top=0.85)

    fornax_pq = PILOT_STORAGE_DIR / "s04a_fornax_ucd_euclid_benchmark_v1.parquet"
    fornax_df = pd.read_parquet(fornax_pq) if fornax_pq.exists() else pd.DataFrame()

    # Panel (a): Euclid I_E vs mumax_minus_mag (stars vs Option D vs Option E)
    ax = axes[0, 0]
    ax.scatter(
        cal_stars["euclid_ie_mag"],
        cal_stars["euclid_mumax_minus_mag"],
        s=5,
        color=PALETTE["grey"],
        alpha=0.35,
        edgecolors="none",
        label="Pilot clean stars",
        rasterized=True,
        zorder=2,
    )
    non_e = pilot_df[pilot_df["euclid_has_match"] & (~pilot_df["pass_option_e"])]
    opt_e = pilot_df[pilot_df["pass_option_e"]]
    ax.scatter(
        non_e["euclid_ie_mag"],
        non_e["euclid_mumax_minus_mag"],
        s=8,
        marker="s",
        color=PALETTE["magenta"],
        alpha=0.35,
        edgecolors="none",
        label="Option D (rejected by Euclid)",
        rasterized=True,
        zorder=3,
    )
    ax.plot(
        opt_e["euclid_ie_mag"],
        opt_e["euclid_mumax_minus_mag"],
        ls="none",
        **open_marker_kwargs("vermilion", marker="o", markersize=3.8, fill_blend=0.25, zorder=6),
        label=rf"Option E ($N={len(opt_e)}$)",
    )
    if not fornax_df.empty:
        ax.scatter(
            fornax_df["euclid_ie_mag"],
            fornax_df["euclid_mumax_minus_mag"],
            s=28,
            marker="*",
            color=PALETTE["blue"],
            edgecolors="white",
            linewidths=0.35,
            label=rf"Confirmed Fornax UCDs ($N={len(fornax_df)}$)",
            zorder=7,
        )
    ax.plot(
        euclid_locus["ie_centers"],
        euclid_locus["mumax_p99"],
        color="black",
        ls="--",
        lw=1.2,
        label=r"99\% VIS star locus",
        zorder=5,
    )
    ax.axhline(
        -1.60,
        color=PALETTE["blue"],
        ls="-.",
        lw=1.0,
        label=r"Option $\mathrm{E}_{\rm core}$ ceiling",
    )
    ax.axhline(-0.90, color="0.25", ls=":", lw=1.0)
    ax.set_xlim(17.0, 21.8)
    ax.set_ylim(-3.5, 0.8)
    ax.set_xlabel(r"Euclid VIS Kron $I_E$ (AB mag)")
    ax.set_ylabel(r"Euclid $\texttt{MUMAX\_MINUS\_MAG}$ (mag)")
    add_panel_label(ax, "(a)", loc="upper left")

    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.51, 0.99),
        ncol=2,
        fontsize=9.0,
        frameon=False,
        columnspacing=1.0,
    )

    # Panel (b): Diagnostic breakdown of Option D pilot survivors under Euclid VIS/NISP
    ax = axes[0, 1]
    order_cls = [
        ("option_e_ucd_candidate", "Option E cand.", "vermilion"),
        ("euclid_resolved_galaxy", "Resolved galaxy", "magenta"),
        ("euclid_elongated_disk_or_blend", "Elongated / blend", "blue"),
        ("euclid_point_star_or_qso", "VIS point source", "grey"),
        ("euclid_displaced_moving_star", "Displaced star", "ochre"),
        ("euclid_nisp_color_outlier", "NISP outlier", "teal"),
        ("no_euclid_match", "No MER match", "slate"),
    ]
    counts = pilot_df["euclid_diagnostic_class"].value_counts()
    tot = max(len(pilot_df), 1)
    y_pos = np.arange(len(order_cls))
    vals = [100.0 * float(counts.get(k, 0)) / tot for k, _, _ in order_cls]
    cols = [PALETTE.get(c, "#6e7b8b") for _, _, c in order_cls]
    bars = ax.barh(y_pos, vals, color=cols, alpha=0.88)
    for bar, v in zip(bars, vals, strict=True):
        ax.text(
            v + 1.0, bar.get_y() + bar.get_height() / 2.0, rf"{v:.1f}\%", va="center", fontsize=9.0
        )
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl, _ in order_cls], fontsize=9.0)
    ax.set_xlim(0, max(vals) * 1.25 + 8.0)
    ax.set_xlabel(r"Share of Option D pilot survivors (\%)")
    add_panel_label(ax, "(b)", loc="lower right")

    # Panel (c): 7.56-yr Gaia DR4 -> Euclid DR1 displacement vs VIS compactness
    ax = axes[1, 0]
    ax.scatter(
        non_e["euclid_mumax_minus_mag"],
        np.clip(non_e["euclid_disp_sig"], 0.0, 25.0),
        s=8,
        marker="s",
        color=PALETTE["magenta"],
        alpha=0.35,
        edgecolors="none",
        rasterized=True,
        zorder=3,
    )
    ax.plot(
        opt_e["euclid_mumax_minus_mag"],
        np.clip(opt_e["euclid_disp_sig"], 0.0, 25.0),
        ls="none",
        **open_marker_kwargs("vermilion", marker="o", markersize=3.8, fill_blend=0.25, zorder=6),
    )
    ax.axhline(4.5, color="black", ls="--", lw=0.9)
    ax.axvline(-1.80, color="0.35", ls=":", lw=0.9)
    ax.set_xlim(-3.3, 0.5)
    ax.set_ylim(-0.5, 26.0)
    ax.set_xlabel(r"Euclid $\texttt{MUMAX\_MINUS\_MAG}$ (mag)")
    ax.set_ylabel(r"7.5-yr Gaia--Euclid displacement ($\sigma$)")
    add_panel_label(ax, "(c)", loc="upper right")

    # Panel (d): Euclid NISP T-PHOT color-color (I_E - Y_E vs Y_E - H_E)
    ax = axes[1, 1]
    ax.scatter(
        cal_stars["euclid_ie_minus_ye"],
        cal_stars["euclid_ye_minus_je"] + cal_stars["euclid_je_minus_he"],
        s=5,
        color=PALETTE["grey"],
        alpha=0.30,
        edgecolors="none",
        rasterized=True,
        zorder=2,
    )
    ax.scatter(
        non_e["euclid_ie_minus_ye"],
        non_e["euclid_ye_minus_je"] + non_e["euclid_je_minus_he"],
        s=8,
        marker="s",
        color=PALETTE["magenta"],
        alpha=0.30,
        edgecolors="none",
        rasterized=True,
        zorder=3,
    )
    ax.plot(
        opt_e["euclid_ie_minus_ye"],
        opt_e["euclid_ye_minus_je"] + opt_e["euclid_je_minus_he"],
        ls="none",
        **open_marker_kwargs("vermilion", marker="o", markersize=3.8, fill_blend=0.25, zorder=6),
    )
    if not fornax_df.empty:
        ax.scatter(
            fornax_df["euclid_ie_minus_ye"],
            fornax_df["euclid_ye_minus_je"] + fornax_df["euclid_je_minus_he"],
            s=28,
            marker="*",
            color=PALETTE["blue"],
            edgecolors="white",
            linewidths=0.35,
            zorder=7,
        )
    ax.set_xlim(-0.4, 1.6)
    ax.set_ylim(-0.5, 1.4)
    ax.set_xlabel(r"Euclid $(I_E - Y_E)_{\mathrm{TPHOT}}$ (AB mag)")
    ax.set_ylabel(r"Euclid $(Y_E - H_E)_{\mathrm{TPHOT}}$ (AB mag)")
    add_panel_label(ax, "(d)", loc="upper left")

    out_png = FIGURES_DIR / "s04_lonely_search" / "fig01_s04a_euclid_pilot_audit.png"
    return save_png(fig, out_png, dpi=300)


def make_fig02_cutout_mosaic(
    qa_df: pd.DataFrame, pilot_df: pd.DataFrame
) -> dict[str, object] | None:
    """Generate a 6x3 mosaic (Legacy DR10 | Euclid VIS | Euclid RGB) of top Option E targets."""
    from PIL import Image

    mosaics = json.loads((QA_PILOT_DIR / "euclid_mosaic_lookup.json").read_text(encoding="utf-8"))
    core_ids = set(pilot_df.loc[pilot_df.get("pass_option_e_core", False), "source_id"].astype(str))
    top = (
        qa_df[qa_df["source_id"].astype(str).isin(core_ids) & qa_df["vis_cutout_ok"]]
        .sort_values("g_mag_v35")
        .head(6)
    )
    if len(top) < 6:
        top = (
            qa_df[qa_df["pass_option_e"] & qa_df["vis_cutout_ok"]].sort_values("g_mag_v35").head(6)
        )
    if top.empty:
        top = qa_df[qa_df["vis_cutout_ok"]].sort_values("g_mag_v35").head(6)
    if top.empty:
        return None

    tile_col = "tileid_euclid" if "tileid_euclid" in pilot_df.columns else "tileid"
    tile_map = pilot_df.set_index("source_id")[tile_col].to_dict()

    n_rows = len(top)
    use_paper_style(dpi=300)
    fig, axes = plt.subplots(n_rows, 3, figsize=(AA_DOUBLE_COL_IN, 1.55 * n_rows + 0.55))
    if n_rows == 1:
        axes = axes.reshape(1, 3)
    plt.subplots_adjust(wspace=0.06, hspace=0.20, top=0.93, bottom=0.03, left=0.14, right=0.98)

    col_titles = [
        r"Legacy DR10 ($24''$)",
        r"Euclid VIS $I_E$ ($24''$, $0.1''$/px)",
        r"Euclid RGB ($H / YJ / I_E$)",
    ]
    for j, ct in enumerate(col_titles):
        axes[0, j].set_title(ct, fontsize=9.2, pad=5)

    for i, row in enumerate(top.itertuples(index=False)):
        sid = str(row.source_id)
        obj_dir = QA_PILOT_DIR / sid
        tid = str(int(tile_map[sid])) if pd.notna(tile_map.get(sid)) else ""
        t_entry = mosaics.get(tid, {})

        # Col 0: Legacy DR10 close JPEG
        ax = axes[i, 0]
        leg_p = obj_dir / f"{sid}_legacy_close.jpg"
        if leg_p.exists():
            ax.imshow(np.asarray(Image.open(leg_p)), origin="upper")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_ylabel(
            rf"$G={row.g_mag_v35:.2f}$"
            + "\n"
            + rf"$I_E={row.euclid_ie_mag:.2f}$"
            + "\n"
            + rf"$R_e={row.euclid_sersic_re_arcsec:.2f}''$",
            fontsize=9.0,
            rotation=0,
            ha="right",
            va="center",
            labelpad=6,
        )

        # Col 1: Euclid VIS arcsinh greyscale
        ax = axes[i, 1]
        flux_map: dict[str, np.ndarray] = {}
        for band in EUCLID_BANDS:
            bp = obj_dir / f"{sid}_{band.lower()}.fits"
            if bp.exists() and band in t_entry:
                flux_map[band] = read_euclid_flux_ujy(bp, float(t_entry[band]["zero_point"]))
        if "VIS" in flux_map:
            ax.imshow(make_vis_greyscale(flux_map["VIS"]), cmap="gray_r", origin="lower")
            # 5-arcsec scale bar (50 px at 0.1"/px) in bottom-right
            ny, nx = flux_map["VIS"].shape
            ax.plot([nx - 62, nx - 12], [12, 12], color="#D55E00", lw=1.8)
            if i == 0:
                ax.text(
                    nx - 37, 20, r"$5''$", color="#D55E00", ha="center", va="bottom", fontsize=9.0
                )
        ax.set_xticks([])
        ax.set_yticks([])

        # Col 2: Euclid RGB
        ax = axes[i, 2]
        rgb = make_euclid_rgb(flux_map)
        if rgb is not None:
            ax.imshow(rgb, origin="lower")
        ax.set_xticks([])
        ax.set_yticks([])

    out_png = FIGURES_DIR / "s04_lonely_search" / "fig02_s04a_euclid_top_mosaic.png"
    return save_png(fig, out_png, dpi=300)


def main() -> None:
    cfg_path = CONFIG_DIR / "runs" / "s04_lonely_search" / "s04a_euclid_pilot_v1.yaml"
    ecfg_path = CONFIG_DIR / "runs" / "s04_lonely_search" / "selector_euclid_v1.yaml"
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    ecfg = yaml.safe_load(ecfg_path.read_text(encoding="utf-8"))
    check_storage_budget(max_gb=float(cfg["storage_cap_gb"]))

    pilot_opt_d = pd.read_parquet(PILOT_STORAGE_DIR / "s04a_pilot_option_d_v1.parquet")
    pilot_opt_d["source_id"] = pilot_opt_d["source_id"].astype(str)
    cal_stars = pd.read_parquet(PILOT_STORAGE_DIR / "s04a_pilot_calibration_stars_v1.parquet")
    cal_stars["source_id"] = cal_stars["source_id"].astype(str)

    # 1. Cross-match Option D pilot survivors + calibration stars to Euclid DR1 MER-wide (S3 HATS)
    mer_cand_ckpt = PILOT_STORAGE_DIR / "s04a_pilot_euclid_mer_v1.parquet"
    mer_star_ckpt = PILOT_STORAGE_DIR / "s04a_cal_stars_euclid_mer_v1.parquet"
    rad_e = float(cfg["selection"]["euclid_match_radius_arcsec"])

    if mer_cand_ckpt.exists():
        cand_mer = pd.read_parquet(mer_cand_ckpt)
        cand_mer["source_id"] = cand_mer["source_id"].astype(str)
    else:
        cand_mer = crossmatch_points_to_euclid_hats(
            pilot_opt_d[["source_id", "ra", "dec"]],
            radius_arcsec=rad_e,
            ra_chunk_deg=6.0,
        )
        cand_mer.to_parquet(mer_cand_ckpt, index=False)

    if mer_star_ckpt.exists():
        star_mer = pd.read_parquet(mer_star_ckpt)
        star_mer["source_id"] = star_mer["source_id"].astype(str)
    else:
        star_mer = crossmatch_points_to_euclid_hats(
            cal_stars[["source_id", "ra", "dec"]],
            radius_arcsec=rad_e,
            ra_chunk_deg=6.0,
        )
        star_mer.to_parquet(mer_star_ckpt, index=False)

    # Deduplicate best match per Gaia source_id
    def _merge_best_euclid(base: pd.DataFrame, matched: pd.DataFrame) -> pd.DataFrame:
        if matched.empty:
            out = base.copy()
            out["euclid_object_id"] = ""
            return out
        m = matched.sort_values("_dist_arcsec").drop_duplicates("source_id")
        keep = [c for c in m.columns if c not in {"ra", "dec"}]
        return base.merge(m[keep], on="source_id", how="left")

    pilot_e = _merge_best_euclid(pilot_opt_d, cand_mer)
    stars_e = _merge_best_euclid(cal_stars, star_mer)

    # 2. Fetch Euclid DR1 morphology (Sersic R_e, n, q, flux_radius) by object_id via ESA TAP
    morph_ckpt = PILOT_STORAGE_DIR / "s04a_pilot_euclid_morph_v1.parquet"
    morph_df = fetch_euclid_morphology_by_ids(
        pilot_e["euclid_object_id"].dropna().astype(str).tolist(),
        cache_path=morph_ckpt,
        batch_size=800,
    )
    pilot_e["euclid_object_id"] = pilot_e["euclid_object_id"].fillna("").astype(str)
    pilot_e = pilot_e.merge(morph_df, on="euclid_object_id", how="left")

    # 3. Compute Euclid features & calibrate local VIS star locus + 7.56-yr astrometric frame
    stars_e = compute_euclid_ucd_features(stars_e, suffix="_euclid")
    euclid_locus = calibrate_euclid_stellar_locus(stars_e)
    logger.info("Calibrated Euclid VIS stellar locus: %s", json.dumps(euclid_locus, indent=2))

    rec_dir = RECORDS_DIR / "s04_lonely_search"
    rec_dir.mkdir(parents=True, exist_ok=True)
    locus_json = rec_dir / "s04a_euclid_vis_stellar_locus.json"
    locus_json.write_text(json.dumps(euclid_locus, indent=2) + "\n", encoding="utf-8")

    pilot_e = compute_euclid_ucd_features(pilot_e, suffix="_euclid")
    pilot_e = evaluate_option_e(pilot_e, euclid_locus, ecfg)

    # 4. Cross-match against DESI DR1 (26.5 deg^2 4-way overlap) + SIMBAD (bright & Option E)
    desi_m = crossmatch_points_to_lsdb(
        pilot_e[["source_id", "ra", "dec"]],
        catalog_key="desi_dr1_zcat",
        columns=["TARGETID", "Z", "SPECTYPE", "SUBTYPE", "ZWARN", "ZCAT_PRIMARY", "DELTACHI2"],
        ra_col="ra",
        dec_col="dec",
        radius_arcsec=1.5,
        suffixes=("", "_desi"),
    )
    if not desi_m.empty:
        dm = desi_m.sort_values("_dist_arcsec").drop_duplicates("source_id")
        dm_keep = [c for c in dm.columns if c not in {"ra", "dec", "_dist_arcsec"}]
        pilot_e = pilot_e.merge(dm[dm_keep], on="source_id", how="left")

    sim_targets = pilot_e[(pilot_e["g_mag_v35"] <= 20.0) | pilot_e["pass_option_e"]]
    sim_df = crossmatch_simbad_batch(sim_targets, radius_arcsec=2.0)
    if not sim_df.empty:
        pilot_e = pilot_e.merge(sim_df, on="source_id", how="left")

    # Save enriched Euclid pilot master catalog
    pilot_out = PILOT_STORAGE_DIR / "s04a_pilot_euclid_enriched_v1.parquet"
    pilot_e.to_parquet(pilot_out, index=False)

    # Save diagnostic breakdown CSV & top Option E shortlist CSV
    diag_counts = (
        pilot_e["euclid_diagnostic_class"]
        .value_counts()
        .rename_axis("euclid_diagnostic_class")
        .reset_index(name="n_all_g21_5")
    )
    g20_counts = pilot_e[pilot_e["g_mag_v35"] <= 20.0]["euclid_diagnostic_class"].value_counts()
    diag_counts["frac_all_g21_5"] = diag_counts["n_all_g21_5"] / max(len(pilot_e), 1)
    diag_counts["n_bright_g20_0"] = (
        diag_counts["euclid_diagnostic_class"].map(g20_counts).fillna(0).astype(int)
    )
    diag_csv = rec_dir / "s04a_euclid_pilot_decomposition.csv"
    diag_counts.to_csv(diag_csv, index=False)

    # Save top Option E candidates table (committed small CSV for inspection)
    short_cols = [
        c
        for c in [
            "source_id",
            "ra",
            "dec",
            "g_mag_v35",
            "bp_rp_v35",
            "astrometric_gof_al",
            "flux_excess_delta",
            "astro_zero_sig",
            "sea_power_ratio",
            "ls_g_minus_r",
            "ls_g_minus_z",
            "ls_z_minus_w1_ab",
            "ls_shape_r",
            "euclid_ie_mag",
            "euclid_g_minus_ie",
            "euclid_mumax_minus_mag",
            "euclid_sersic_re_arcsec",
            "euclid_ellipticity",
            "euclid_disp_sig",
            "euclid_ie_minus_ye",
            "euclid_ye_minus_je",
            "euclid_je_minus_he",
            "is_lonely_strict",
            "SPECTYPE_desi",
            "Z_desi",
            "simbad_main_id",
            "simbad_otype",
        ]
        if c in pilot_e.columns
    ]
    opt_e_csv = rec_dir / "s04a_option_e_candidates_v1.csv"
    pilot_e[pilot_e["pass_option_e"]].sort_values("g_mag_v35")[short_cols].to_csv(
        opt_e_csv, index=False
    )

    # 5. Fetch Euclid VIS+NISP & Legacy DR10 cutouts for all G<=20 + top faint Option E
    qa_df = fetch_pilot_cutout_qa(pilot_e, cfg)

    # 6. Generate publication-grade Stage 4A figures
    m1 = make_fig01_euclid_audit(pilot_e, stars_e, euclid_locus)
    m2 = make_fig02_cutout_mosaic(qa_df, pilot_e)

    outs = [pilot_out, locus_json, diag_csv, opt_e_csv, Path(str(m1["png_path"]))]
    if m2 is not None:
        outs.append(Path(str(m2["png_path"])))
    record_outputs(
        outputs=outs,
        inputs=[cfg_path, ecfg_path, PILOT_STORAGE_DIR / "s04a_pilot_option_d_v1.parquet"],
    )
    check_storage_budget(max_gb=float(cfg["storage_cap_gb"]))

    logger.info(
        "\n=== Stage 4A Euclid Diagnostic Decomposition ===\n%s", diag_counts.to_string(index=False)
    )
    logger.info(
        "Option E survivors: total=%d (G<=20.0: %d, G<=20.5: %d, strict 1.5 R_vir: %d)",
        int(pilot_e["pass_option_e"].sum()),
        int((pilot_e["pass_option_e"] & (pilot_e["g_mag_v35"] <= 20.0)).sum()),
        int((pilot_e["pass_option_e"] & (pilot_e["g_mag_v35"] <= 20.5)).sum()),
        int((pilot_e["pass_option_e"] & pilot_e["is_lonely_strict"]).sum()),
    )


if __name__ == "__main__":
    main()
