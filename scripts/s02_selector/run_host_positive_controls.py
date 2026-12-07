"""Stage 2B: Live Gaia DR4 + Legacy DR10.1 positive-control stress tests on 3 nearby hosts.

Tests the frozen ``selector_v1.yaml`` (Options A–D) end-to-end on real sky cones around:
1. Centaurus A (NGC 5128, D = 3.8 Mpc)
2. Sombrero Galaxy (M104 / NGC 4594, D = 9.6 Mpc)
3. M60 (NGC 4649, D = 16.7 Mpc)

For each host, measures:
- Total raw Gaia DR4 sources (14 <= G <= 21.5) in the cone,
- Known spectroscopically confirmed UCD recovery (Option A, B, C, D),
- Concentric-annulus surface density profiles (deg^-2) with Gehrels Poisson 1-sigma bounds,
- Signed Observed - expected radial excess inside the galaxy search rings vs. outer local ring,
- Outer background-ring candidate surface density (deg^-2) to forecast Stage 4 full-sky volume.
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
from astropy import units as u
from astropy.coordinates import SkyCoord

from bubbletea_dr4.access import (
    DR4_FULL_FEATURE_COLUMNS_SQL,
    ESAGaiaClient,
    check_storage_budget,
    crossmatch_points_to_lsdb,
)
from bubbletea_dr4.config import (
    BENCHMARK_STORAGE_DIR,
    CONFIG_DIR,
    FIGURES_DIR,
    RECORDS_DIR,
    STORAGE_DIR,
)
from bubbletea_dr4.features import (
    apply_stellar_flux_excess_locus,
    compute_dr4_derived_features,
    compute_legacy_wise_features,
)
from bubbletea_dr4.plotting import (
    AA_DOUBLE_COL_IN,
    PALETTE,
    add_panel_label,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs
from bubbletea_dr4.selector import evaluate_selector_layers, load_selector_config

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

CONTROLS_STORAGE_DIR = STORAGE_DIR / "controls"

LEGACY_COLS = [
    "RA",
    "DEC",
    "TYPE",
    "SHAPE_R",
    "SERSIC",
    "FRACFLUX_R",
    "MASKBITS",
    "FLUX_G",
    "FLUX_R",
    "FLUX_I",
    "FLUX_Z",
    "FLUX_W1",
    "FLUX_W2",
    "FLUX_IVAR_G",
    "FLUX_IVAR_R",
    "FLUX_IVAR_I",
    "FLUX_IVAR_Z",
    "FLUX_IVAR_W1",
    "FLUX_IVAR_W2",
    "MW_TRANSMISSION_G",
    "MW_TRANSMISSION_R",
    "MW_TRANSMISSION_I",
    "MW_TRANSMISSION_Z",
    "MW_TRANSMISSION_W1",
    "MW_TRANSMISSION_W2",
]

HOSTS: list[dict[str, Any]] = [
    {
        "host_id": "cen_a",
        "label": "Centaurus A (NGC 5128)",
        "short_label": r"Cen A ($3.8\,\mathrm{Mpc}$)",
        "ra_deg": 201.365063,
        "dec_deg": -43.019112,
        "dist_mpc": 3.8,
        "r_max_deg": 1.38,
        "r_inner_kpc": 5.0,
        "search_outer_kpc": 60.0,
        "bg_ring_kpc": (60.0, 90.0),
        "radial_edges_kpc": [5.0, 12.0, 22.0, 35.0, 48.0, 60.0, 75.0, 90.0],
    },
    {
        "host_id": "m104",
        "label": "Sombrero (M104 / NGC 4594)",
        "short_label": r"M104 ($9.6\,\mathrm{Mpc}$)",
        "ra_deg": 189.997633,
        "dec_deg": -11.623054,
        "dist_mpc": 9.6,
        "r_max_deg": 0.90,
        "r_inner_kpc": 8.0,
        "search_outer_kpc": 100.0,
        "bg_ring_kpc": (100.0, 150.0),
        "radial_edges_kpc": [8.0, 18.0, 32.0, 50.0, 75.0, 100.0, 125.0, 150.0],
    },
    {
        "host_id": "m60",
        "label": "M60 (NGC 4649)",
        "short_label": r"M60 ($16.7\,\mathrm{Mpc}$)",
        "ra_deg": 190.916700,
        "dec_deg": 11.552556,
        "dist_mpc": 16.7,
        "r_max_deg": 0.55,
        "r_inner_kpc": 4.4,
        "search_outer_kpc": 100.0,
        "bg_ring_kpc": (100.0, 160.0),
        "radial_edges_kpc": [4.4, 15.0, 30.0, 50.0, 75.0, 100.0, 130.0, 160.0],
    },
]


def _gehrels_1sigma(n: int) -> tuple[float, float]:
    """Return asymmetric Gehrels (1986) 1-sigma Poisson lower/upper count uncertainties."""
    hi = (n + 1.0) + math.sqrt(n + 0.75) - n
    lo = (
        0.0
        if n <= 0
        else n - max(0.0, n * (1.0 - 1.0 / (9.0 * n) - 1.0 / (3.0 * math.sqrt(n))) ** 3)
    )
    return lo, hi


def kpc_per_deg(dist_mpc: float) -> float:
    """Projected physical kpc per degree at distance ``dist_mpc``."""
    return dist_mpc * 1000.0 * math.pi / 180.0


def fetch_host_cone_precandidates(
    esa: ESAGaiaClient,
    host: dict[str, Any],
) -> tuple[int, pd.DataFrame]:
    """Count raw Gaia DR4 sources and retrieve lossless L0+L1 pre-candidates via ESA TAP."""
    ra0 = float(host["ra_deg"])
    dec0 = float(host["dec_deg"])
    rad = float(host["r_max_deg"])

    count_adql = f"""
    SELECT COUNT(*) AS n_raw
    FROM gaiadr4.gaia_source AS gs
    WHERE 1 = CONTAINS(
        POINT('ICRS', gs.ra, gs.dec), CIRCLE('ICRS', {ra0:.6f}, {dec0:.6f}, {rad:.4f})
    )
      AND gs.phot_g_mean_mag BETWEEN 14.0 AND 21.55
    """
    cnt_df = esa.query_sync(count_adql)
    n_raw = int(cnt_df["n_raw"].iloc[0])
    logger.info(
        "[%s] Raw Gaia DR4 sources (14 <= G <= 21.55, R <= %.2f deg): %d",
        host["host_id"],
        rad,
        n_raw,
    )

    # Lossless server-side pre-filter:
    # - G in [13.9, 21.55] (allows v3.5 offset margin)
    # - BP-RP in [0.30, 2.10] (allows v3.5 offset margin)
    # - GoF_AL >= 2.8 OR AEN >= 1.9
    # - Raw (F_BP + F_RP) / F_G >= 1.50 (conservative lower bound below stellar locus + 0.30)
    pre_adql = f"""
    SELECT
        {DR4_FULL_FEATURE_COLUMNS_SQL}
    FROM gaiadr4.gaia_source AS gs
    LEFT JOIN gaiadr4.all_source_astrometry AS asa ON gs.source_id = asa.source_id
    LEFT JOIN gaiadr4.all_source_flags AS asf ON gs.source_id = asf.source_id
    LEFT JOIN gaiadr4.spurious_signal AS ss ON gs.source_id = ss.source_id
    LEFT JOIN gaiadr4.galaxy_candidates AS gc ON gs.source_id = gc.source_id
    LEFT JOIN gaiadr4.qso_candidates AS qc ON gs.source_id = qc.source_id
    LEFT JOIN gaiadr4.gaia_crf4 AS crf ON gs.source_id = crf.source_id
    LEFT JOIN gaiadr4.vari_agn AS va ON gs.source_id = va.source_id
    WHERE 1 = CONTAINS(
        POINT('ICRS', gs.ra, gs.dec), CIRCLE('ICRS', {ra0:.6f}, {dec0:.6f}, {rad:.4f})
    )
      AND gs.phot_g_mean_mag BETWEEN 13.90 AND 21.55
      AND (gs.phot_bp_mean_mag - gs.phot_rp_mean_mag) BETWEEN 0.30 AND 2.10
      AND (gs.astrometric_gof_al >= 2.8 OR gs.astrometric_excess_noise >= 1.9)
      AND gs.phot_g_mean_flux > 0
      AND ((gs.phot_bp_mean_flux + gs.phot_rp_mean_flux) / gs.phot_g_mean_flux) >= 1.50
    """
    df = esa.query_async(pre_adql)
    df["source_id"] = df["source_id"].astype(str)
    logger.info("[%s] Lossless DR4 L0+L1 pre-candidates fetched: %d", host["host_id"], len(df))
    return n_raw, df


def process_host(
    esa: ESAGaiaClient,
    host: dict[str, Any],
    locus: dict[str, Any],
    sel_cfg: dict[str, Any],
    known_ucds: pd.DataFrame,
) -> tuple[dict[str, Any], list[dict[str, Any]], pd.DataFrame]:
    """Run full DR4 + Legacy DR10.1 positive-control evaluation for one host galaxy."""
    hid = host["host_id"]
    ckpt = CONTROLS_STORAGE_DIR / f"s02_host_{hid}_raw_v1.parquet"
    meta_ckpt = CONTROLS_STORAGE_DIR / f"s02_host_{hid}_meta_v1.json"

    if ckpt.exists() and meta_ckpt.exists():
        logger.info("[%s] Reusing cached cone pre-candidates from %s", hid, ckpt)
        df = pd.read_parquet(ckpt)
        df["source_id"] = df["source_id"].astype(str)
        n_raw = int(json.loads(meta_ckpt.read_text(encoding="utf-8"))["n_raw_gaia"])
    else:
        n_raw, df = fetch_host_cone_precandidates(esa, host)
        df = compute_dr4_derived_features(df)
        df = apply_stellar_flux_excess_locus(df, locus)

        # Cross-match pre-candidates to Legacy Survey DR10.1
        if not df.empty:
            ls_df = crossmatch_points_to_lsdb(
                df[["source_id", "ra", "dec"]],
                catalog_key="legacysurvey_dr10_1",
                columns=LEGACY_COLS,
                ra_col="ra",
                dec_col="dec",
                radius_arcsec=float(sel_cfg["l3_legacy_wise"]["legacy_sep_max_arcsec"]),
                suffixes=("", "_ls"),
            )
            if not ls_df.empty:
                ra_ls = "RA_ls" if "RA_ls" in ls_df.columns else "RA"
                dec_ls = "DEC_ls" if "DEC_ls" in ls_df.columns else "DEC"
                c_g = SkyCoord(ls_df["ra"].to_numpy() * u.deg, ls_df["dec"].to_numpy() * u.deg)
                c_l = SkyCoord(ls_df[ra_ls].to_numpy() * u.deg, ls_df[dec_ls].to_numpy() * u.deg)
                ls_df["ls_sep_arcsec"] = c_g.separation(c_l).arcsec
                ls_best = ls_df.sort_values("ls_sep_arcsec").drop_duplicates("source_id")
                ls_keep = [c for c in ls_best.columns if c not in {"ra", "dec", "_dist_arcsec"}]
                df = df.merge(ls_best[ls_keep], on="source_id", how="left")
                df = compute_legacy_wise_features(df, suffix="_ls")
            else:
                df["ls_sep_arcsec"] = np.nan
        CONTROLS_STORAGE_DIR.mkdir(parents=True, exist_ok=True)
        df.to_parquet(ckpt, index=False)
        meta_ckpt.write_text(json.dumps({"n_raw_gaia": n_raw}, indent=2) + "\n", encoding="utf-8")

    # Projected distance from host center
    host_coord = SkyCoord(float(host["ra_deg"]) * u.deg, float(host["dec_deg"]) * u.deg)
    src_coord = SkyCoord(df["ra"].to_numpy() * u.deg, df["dec"].to_numpy() * u.deg)
    sep_deg = host_coord.separation(src_coord).deg
    kpc_deg = kpc_per_deg(float(host["dist_mpc"]))
    df["host_id"] = hid
    df["r_proj_deg"] = sep_deg
    df["r_proj_arcmin"] = sep_deg * 60.0
    df["r_proj_kpc"] = sep_deg * kpc_deg

    # Evaluate frozen selector_v1
    flags = evaluate_selector_layers(df, sel_cfg)
    for col in flags.columns:
        df[col] = flags[col].to_numpy()

    # Cross-identify known spectroscopically confirmed UCDs inside this host cone
    ucd_coords = SkyCoord(known_ucds["ra"].to_numpy() * u.deg, known_ucds["dec"].to_numpy() * u.deg)
    ucd_sep_deg = host_coord.separation(ucd_coords).deg
    ucd_r_kpc = ucd_sep_deg * kpc_deg
    in_host_known = known_ucds[
        (ucd_r_kpc >= float(host["r_inner_kpc"])) & (ucd_r_kpc <= float(host["search_outer_kpc"]))
    ].copy()
    known_sids = set(in_host_known["source_id"].astype(str))
    df["is_known_confirmed_ucd"] = df["source_id"].isin(known_sids)

    # Radial profiles for Option A, Option C, and Option D
    edges = [float(e) for e in host["radial_edges_kpc"]]
    radial_rows: list[dict[str, Any]] = []
    for opt_key in ("option_a", "option_c", "option_d"):
        pass_mask = df[f"pass_{opt_key}"].to_numpy(dtype=bool)
        for r_lo, r_hi in zip(edges[:-1], edges[1:], strict=True):
            in_ring = (df["r_proj_kpc"] >= r_lo) & (df["r_proj_kpc"] < r_hi)
            n_cand = int((in_ring & pass_mask).sum())
            n_known_rec = int((in_ring & pass_mask & df["is_known_confirmed_ucd"]).sum())
            deg_lo = r_lo / kpc_deg
            deg_hi = r_hi / kpc_deg
            area_deg2 = math.pi * (deg_hi**2 - deg_lo**2)
            lo_n, hi_n = _gehrels_1sigma(n_cand)
            radial_rows.append(
                {
                    "host_id": hid,
                    "host_label": host["label"],
                    "dist_mpc": float(host["dist_mpc"]),
                    "option": opt_key,
                    "r_lo_kpc": r_lo,
                    "r_hi_kpc": r_hi,
                    "r_mid_kpc": 0.5 * (r_lo + r_hi),
                    "area_deg2": area_deg2,
                    "n_candidates": n_cand,
                    "n_known_ucd_recovered": n_known_rec,
                    "density_deg2": n_cand / area_deg2,
                    "density_err_lo": lo_n / area_deg2,
                    "density_err_hi": hi_n / area_deg2,
                }
            )

    # Host-level summary: search rings vs local background ring
    r_in = float(host["r_inner_kpc"])
    r_out = float(host["search_outer_kpc"])
    bg_lo, bg_hi = float(host["bg_ring_kpc"][0]), float(host["bg_ring_kpc"][1])
    area_search = math.pi * ((r_out / kpc_deg) ** 2 - (r_in / kpc_deg) ** 2)
    area_bg = math.pi * ((bg_hi / kpc_deg) ** 2 - (bg_lo / kpc_deg) ** 2)

    in_search = (df["r_proj_kpc"] >= r_in) & (df["r_proj_kpc"] < r_out)
    in_bg = (df["r_proj_kpc"] >= bg_lo) & (df["r_proj_kpc"] < bg_hi)

    summary: dict[str, Any] = {
        "host_id": hid,
        "host_label": host["label"],
        "dist_mpc": float(host["dist_mpc"]),
        "r_inner_kpc": r_in,
        "r_search_outer_kpc": r_out,
        "bg_ring_kpc": f"{bg_lo:.0f}-{bg_hi:.0f}",
        "area_search_deg2": area_search,
        "area_bg_deg2": area_bg,
        "n_raw_gaia_14_21_5": n_raw,
        "n_precandidates": len(df),
        "legacy_match_frac_precand": float(df["ls_sep_arcsec"].notna().mean()) if len(df) else 0.0,
        "n_known_dr4_ucds_in_search": len(known_sids),
    }

    for opt_key in ("option_a", "option_b", "option_c", "option_d"):
        pm = df[f"pass_{opt_key}"].to_numpy(dtype=bool)
        n_obs = int((in_search & pm).sum())
        n_bg = int((in_bg & pm).sum())
        bg_dens = n_bg / area_bg
        n_exp = bg_dens * area_search
        excess = n_obs - n_exp  # signed Observed - expected
        # Poisson variance of Observed - alpha * N_bg
        alpha = area_search / area_bg
        err_excess = math.sqrt(max(n_obs, 1.0) + (alpha**2) * max(n_bg, 1.0))
        snr_excess = excess / err_excess if err_excess > 0 else np.nan
        n_known_pass = int((in_search & pm & df["is_known_confirmed_ucd"]).sum())

        summary[f"{opt_key}_n_search"] = n_obs
        summary[f"{opt_key}_n_bg"] = n_bg
        summary[f"{opt_key}_bg_density_deg2"] = bg_dens
        summary[f"{opt_key}_expected_bg_in_search"] = n_exp
        summary[f"{opt_key}_signed_excess"] = excess
        summary[f"{opt_key}_excess_err"] = err_excess
        summary[f"{opt_key}_excess_sigma"] = snr_excess
        summary[f"{opt_key}_known_ucd_recovered"] = n_known_pass

    return summary, radial_rows, df


def make_fig03_host_controls(
    radial_df: pd.DataFrame,
    summary_df: pd.DataFrame,
) -> dict[str, object]:
    """Generate Fig 3: 3-panel radial density profiles for Cen A, M104, and M60."""
    use_paper_style(dpi=300)
    fig, axes = plt.subplots(1, 3, figsize=(AA_DOUBLE_COL_IN, 3.55))
    plt.subplots_adjust(wspace=0.40, top=0.77, bottom=0.18)

    for idx, (ax, host) in enumerate(zip(axes, HOSTS, strict=True)):
        hid = host["host_id"]
        sub_r = radial_df[radial_df["host_id"] == hid]
        srow = summary_df[summary_df["host_id"] == hid].iloc[0]
        kpc_deg = kpc_per_deg(float(host["dist_mpc"]))

        # Plot Option A (DR4 core) vs Option D (DR4 + Legacy/unWISE)
        for opt_key, lbl, cname, mk, dx in [
            ("option_a", "Option A (DR4 core)", "blue", "s", -0.8),
            ("option_d", "Option D (DR4 + Legacy/unWISE)", "vermilion", "o", 0.8),
        ]:
            opt_r = sub_r[sub_r["option"] == opt_key].sort_values("r_mid_kpc")
            x = opt_r["r_mid_kpc"].to_numpy(dtype=float) + dx
            y = opt_r["density_deg2"].to_numpy(dtype=float)
            ylo = opt_r["density_err_lo"].to_numpy(dtype=float)
            yhi = opt_r["density_err_hi"].to_numpy(dtype=float)
            ax.errorbar(
                x,
                y,
                yerr=[ylo, yhi],
                fmt=mk,
                color=PALETTE[cname],
                markersize=4.3,
                lw=1.2,
                capsize=2.0,
                label=lbl,
                zorder=5 if opt_key == "option_d" else 4,
            )

        # Shade outer local background ring & mark Option D background density
        bg_lo, bg_hi = float(host["bg_ring_kpc"][0]), float(host["bg_ring_kpc"][1])
        ax.axvspan(bg_lo, bg_hi, color="0.90", alpha=0.65, zorder=1)
        bg_d = float(srow["option_d_bg_density_deg2"])
        ax.axhline(bg_d, color=PALETTE["vermilion"], ls="--", lw=0.9, zorder=2)

        # Modest y-limits fitting displayed densities & uncertainties (never forcing unsupported 0)
        y_max = float(
            np.nanmax(
                sub_r[sub_r["option"].isin(["option_a", "option_d"])]["density_deg2"]
                + sub_r[sub_r["option"].isin(["option_a", "option_d"])]["density_err_hi"]
            )
        )
        ax.set_ylim(-0.04 * y_max, 1.18 * y_max)
        ax.set_xlim(0.0, bg_hi * 1.03)
        ax.set_xlabel(r"Projected radius $R$ (kpc)")
        if idx == 0:
            ax.set_ylabel(r"Candidate density ($\mathrm{deg}^{-2}$)")

        # Top angular axis (arcmin)
        def _kpc_to_arcmin(r_kpc: np.ndarray, scale: float = kpc_deg) -> np.ndarray:
            return r_kpc / scale * 60.0

        def _arcmin_to_kpc(r_am: np.ndarray, scale: float = kpc_deg) -> np.ndarray:
            return r_am / 60.0 * scale

        secax = ax.secondary_xaxis("top", functions=(_kpc_to_arcmin, _arcmin_to_kpc))
        secax.set_xlabel(r"$R$ (arcmin)", fontsize=9.0)
        secax.tick_params(labelsize=9.0)

        # Concise quantitative readout (Option D signed excess + outer bg density)
        ex = float(srow["option_d_signed_excess"])
        ex_sig = float(srow["option_d_excess_sigma"])
        ax.text(
            0.96,
            0.94,
            f"{host['short_label']}\n"
            + rf"$\Delta N_D = {ex:+.1f}$"
            + "\n"
            + rf"(${ex_sig:+.1f}\sigma$)"
            + "\n"
            + rf"$\Sigma_{{\mathrm{{bg}}}} = {bg_d:.1f}\,\mathrm{{deg}}^{{-2}}$",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=9.0,
            bbox={"facecolor": "white", "alpha": 0.88, "edgecolor": "none", "pad": 1.8},
        )
        add_panel_label(ax, f"({chr(97 + idx)})", loc="lower left")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.51, 0.99),
        ncol=2,
        fontsize=9.0,
        frameon=False,
        handletextpad=0.35,
        columnspacing=1.2,
    )

    out_png = FIGURES_DIR / "s02_selector" / "fig03_host_positive_controls.png"
    return save_png(fig, out_png, dpi=300)


def main() -> None:
    check_storage_budget(max_gb=30.0)
    sel_cfg = load_selector_config(CONFIG_DIR / "runs" / "s02_selector" / "selector_v1.yaml")
    locus = json.loads(
        (RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json").read_text(
            encoding="utf-8"
        )
    )
    known_ucds = pd.read_parquet(BENCHMARK_STORAGE_DIR / "s01_confirmed_ucds_dr4_v1.parquet")
    known_ucds["source_id"] = known_ucds["source_id"].astype(str)
    known_ucds = known_ucds.sort_values("dr4_sep_arcsec").drop_duplicates("source_id")

    esa = ESAGaiaClient(timeout_sec=180)
    summaries: list[dict[str, Any]] = []
    all_radial: list[dict[str, Any]] = []
    all_cands: list[pd.DataFrame] = []

    for host in HOSTS:
        srow, rrows, df_host = process_host(esa, host, locus, sel_cfg, known_ucds)
        summaries.append(srow)
        all_radial.extend(rrows)
        all_cands.append(df_host)

    summary_df = pd.DataFrame(summaries)
    radial_df = pd.DataFrame(all_radial)
    cands_df = pd.concat(all_cands, ignore_index=True)

    CONTROLS_STORAGE_DIR.mkdir(parents=True, exist_ok=True)
    cands_out = CONTROLS_STORAGE_DIR / "s02_host_controls_candidates_v1.parquet"
    cands_df.to_parquet(cands_out, index=False)

    rec_dir = RECORDS_DIR / "s02_selector"
    rec_dir.mkdir(parents=True, exist_ok=True)
    sum_csv = rec_dir / "s02_host_controls_summary.csv"
    rad_csv = rec_dir / "s02_host_radial_profiles.csv"
    summary_df.to_csv(sum_csv, index=False)
    radial_df.to_csv(rad_csv, index=False)

    m3 = make_fig03_host_controls(radial_df, summary_df)
    record_outputs(
        outputs=[cands_out, sum_csv, rad_csv, Path(str(m3["png_path"]))],
        inputs=[
            CONFIG_DIR / "runs" / "s02_selector" / "selector_v1.yaml",
            RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json",
            BENCHMARK_STORAGE_DIR / "s01_confirmed_ucds_dr4_v1.parquet",
        ],
    )
    check_storage_budget(max_gb=30.0)

    show_cols = [
        "host_id",
        "dist_mpc",
        "n_raw_gaia_14_21_5",
        "n_known_dr4_ucds_in_search",
        "option_a_known_ucd_recovered",
        "option_d_known_ucd_recovered",
        "option_a_signed_excess",
        "option_a_excess_sigma",
        "option_d_signed_excess",
        "option_d_excess_sigma",
        "option_a_bg_density_deg2",
        "option_d_bg_density_deg2",
    ]
    logger.info(
        "\n=== Stage 2B Positive-Control Summary ===\n%s",
        summary_df[show_cols].to_string(index=False),
    )


if __name__ == "__main__":
    main()
