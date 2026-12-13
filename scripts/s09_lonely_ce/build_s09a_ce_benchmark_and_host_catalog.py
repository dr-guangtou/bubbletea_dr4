"""Phase 9A: Build Published cE Benchmark, Unified 3-D Host Catalog (z <= 0.06), & Calibrate Cuts.

1. Downloads and caches the all-sky 2MASS Redshift Survey (2MRS; Huchra et al. 2012,
   ``J/ApJS/199/26/table3``) via Harvard VizieR, cleans the Stage 7B HECATE dwarf M* outliers,
   and constructs the unified 3-D massive-host isolation catalog (``z <= 0.065``).
2. Downloads and caches published confirmed M32-like compact elliptical (cE) benchmarks:
   - Chilingarian & Zolotukhin (2015, Science 348, 418; ``J/other/Sci/348.418``),
   - Kim et al. (2020, ApJ 901, 134; ``J/ApJ/901/134``),
   - Norris et al. (2014, MNRAS 443, 1151; ``J/MNRAS/443/1151`` AIMSS cE/UCD compilation),
   plus our own 36 spec-confirmed red passive cE-box galaxies from Stage 7E.
3. Cross-matches published cEs against Euclid DR1 MER + PHZ (ESA Euclid TAP) and Legacy DR10
   to empirically calibrate the Track 2 Euclid MER compact-spheroid selection box and validates
   our 3-D isolation engine directly against Chilingarian & Zolotukhin (2015)'s ``dproj``.
4. Produces ``fig01_s09a_ce_benchmark_calibration.png``.

Outputs:
  - ``~/data/gaia/storage/s09_lonely_ce/s09a_unified_3d_hosts_z0p06_v1.parquet``
  - ``~/data/gaia/storage/s09_lonely_ce/s09a_published_ce_benchmark_v1.parquet``
  - ``records/s09_lonely_ce/s09a_hecate_outliers_cleaned.csv``
  - ``records/s09_lonely_ce/s09a_ce_benchmark_calibration_summary.csv``
  - ``figures/s09_lonely_ce/fig01_s09a_ce_benchmark_calibration.png``
"""

from __future__ import annotations

import io
import logging
import time
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.isolation_3d import (
    build_unified_3d_host_catalog,
    clean_stage7b_hecate_outliers,
    evaluate_3d_isolation,
)
from bubbletea_dr4.plotting import AA_DOUBLE_COL_IN, add_panel_label, save_png, use_paper_style
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s09a_benchmark")

S07_DIR = STORAGE_DIR / "s07_allsky"
S09_DIR = STORAGE_DIR / "s09_lonely_ce"
REC_DIR = RECORDS_DIR / "s09_lonely_ce"
FIG_DIR = FIGURES_DIR / "s09_lonely_ce"

VIZIER_HARVARD = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
EUCLID_TAP = "https://eas.esac.esa.int/tap-server/tap/sync"

S7B_ATLAS_PQ = S07_DIR / "s07b_local_host_atlas_d50mpc_v1.parquet"
S7E_PQ = S07_DIR / "s07e_allsky_xmatch_enriched_v1_2.parquet"
TWOMRS_PQ = S09_DIR / "s09a_2mrs_huchra12_v1.parquet"
HOSTS_3D_PQ = S09_DIR / "s09a_unified_3d_hosts_z0p06_v1.parquet"
BENCH_CE_PQ = S09_DIR / "s09a_published_ce_benchmark_v1.parquet"


def fetch_vizier_tsv(
    source: str,
    *,
    columns: list[str] | None = None,
    out_max: str = "unlimited",
    timeout: int = 120,
) -> pd.DataFrame:
    """Download a VizieR table from the Harvard mirror and parse cleanly into a DataFrame."""
    params: dict[str, str] = {
        "-source": source,
        "-out.max": out_max,
        "-out.add": "_RAJ2000,_DEJ2000",
    }
    if columns:
        params["-out"] = ",".join(columns)
    for attempt in range(1, 4):
        try:
            r = requests.get(VIZIER_HARVARD, params=params, timeout=timeout)
            r.raise_for_status()
            # Take the first data block (skip secondary reference tables in multi-table resources)
            blocks: list[list[str]] = []
            cur: list[str] = []
            for ln in r.text.splitlines():
                if ln.startswith("#") or not ln.strip():
                    if cur:
                        blocks.append(cur)
                        cur = []
                else:
                    cur.append(ln)
            if cur:
                blocks.append(cur)
            if not blocks or len(blocks[0]) < 4:
                raise ValueError(f"Empty VizieR response for {source}")
            b0 = blocks[0]
            # Line 0 = header, line 1 = units, line 2 = dashes, line 3+ = data
            tsv_txt = "\n".join([b0[0]] + b0[3:])
            df = pd.read_csv(io.StringIO(tsv_txt), sep="\t", low_memory=False)
            df.columns = [c.strip() for c in df.columns]
            return df
        except Exception as exc:  # noqa: BLE001
            logger.warning("VizieR %s attempt %d failed: %s", source, attempt, str(exc)[:100])
            time.sleep(3 * attempt)
    raise RuntimeError(f"Failed to download VizieR {source}")


def fetch_or_load_2mrs() -> pd.DataFrame:
    """Fetch all-sky 2MRS (Huchra et al. 2012, J/ApJS/199/26/table3, ~43,533 galaxies)."""
    if TWOMRS_PQ.exists():
        df = pd.read_parquet(TWOMRS_PQ)
        logger.info("Loaded cached 2MRS catalog: %d rows", len(df))
        return df

    logger.info("Downloading 2MRS (Huchra et al. 2012) from Harvard VizieR...")
    raw = fetch_vizier_tsv(
        "J/ApJS/199/26/table3",
        columns=["ID", "RAJ2000", "DEJ2000", "Kcmag", "Ktmag", "E(B-V)", "Riso", "type", "cz"],
        out_max="60000",
        timeout=180,
    )
    out = pd.DataFrame(
        {
            "id": raw["ID"].astype(str).str.strip(),
            "ra_deg": pd.to_numeric(raw["_RAJ2000"], errors="coerce"),
            "dec_deg": pd.to_numeric(raw["_DEJ2000"], errors="coerce"),
            "k_mag": pd.to_numeric(raw["Kcmag"], errors="coerce").fillna(
                pd.to_numeric(raw["Ktmag"], errors="coerce")
            ),
            "ebv": pd.to_numeric(raw["E(B-V)"], errors="coerce"),
            "r_iso_log_arcsec": pd.to_numeric(raw["Riso"], errors="coerce"),
            "morph_type": raw["type"].astype(str).str.strip(),
            "cz": pd.to_numeric(raw["cz"], errors="coerce"),
        }
    ).dropna(subset=["ra_deg", "dec_deg"])
    out.to_parquet(TWOMRS_PQ, index=False)
    logger.info("Saved 2MRS catalog (%d rows) to %s", len(out), TWOMRS_PQ)
    return out


def fetch_or_load_published_ces() -> pd.DataFrame:
    """Fetch Chilingarian+15, Kim+20, and Norris+14 cE benchmarks into one clean table."""
    if BENCH_CE_PQ.exists():
        df = pd.read_parquet(BENCH_CE_PQ)
        logger.info("Loaded cached published cE benchmark: %d rows", len(df))
        return df

    logger.info("Downloading published cE catalogs from Harvard VizieR...")
    c15 = fetch_vizier_tsv("J/other/Sci/348.418", out_max="500")
    k20 = fetch_vizier_tsv("J/ApJ/901/134", out_max="500")
    n14 = fetch_vizier_tsv("J/MNRAS/443/1151", out_max="2000")

    rows: list[dict[str, Any]] = []
    # 1. Chilingarian & Zolotukhin (2015, Science) — 195 confirmed cEs
    for _, r in c15.iterrows():
        ra = pd.to_numeric(r.get("_RAJ2000"), errors="coerce")
        dec = pd.to_numeric(r.get("_DEJ2000"), errors="coerce")
        if not (np.isfinite(ra) and np.isfinite(dec)):
            continue
        gmag = pd.to_numeric(r.get("gmag"), errors="coerce")
        rmag = pd.to_numeric(r.get("rmag"), errors="coerce")
        rows.append(
            {
                "bench_id": f"Chil15_{r.get('Plate', '')}_{r.get('Fiber', '')}",
                "bench_source": "Chilingarian2015_Sci",
                "ra": float(ra),
                "dec": float(dec),
                "z_spec": float(pd.to_numeric(r.get("z"), errors="coerce")),
                "g_mag": float(gmag) if np.isfinite(gmag) else np.nan,
                "r_mag": float(rmag) if np.isfinite(rmag) else np.nan,
                "g_minus_r": float(gmag - rmag)
                if (np.isfinite(gmag) and np.isfinite(rmag))
                else np.nan,
                "m_r_abs": float(pd.to_numeric(r.get("rMAG"), errors="coerce")),
                "re_pc_lit": np.nan,
                "sigma_kms": float(pd.to_numeric(r.get("sigma"), errors="coerce")),
                "age_gyr": float(pd.to_numeric(r.get("Age"), errors="coerce")),
                "lit_dproj_kpc": float(pd.to_numeric(r.get("dproj"), errors="coerce")),
            }
        )

    # 2. Kim et al. (2020, ApJ) — cEs in diverse environments
    for _, r in k20.iterrows():
        ra = pd.to_numeric(r.get("_RAJ2000"), errors="coerce")
        dec = pd.to_numeric(r.get("_DEJ2000"), errors="coerce")
        if not (np.isfinite(ra) and np.isfinite(dec)):
            continue
        gmag = pd.to_numeric(r.get("gmag"), errors="coerce")
        rmag = pd.to_numeric(r.get("rmag"), errors="coerce")
        rows.append(
            {
                "bench_id": f"Kim20_{str(r.get('SDSS', '')).strip()}",
                "bench_source": "Kim2020_ApJ",
                "ra": float(ra),
                "dec": float(dec),
                "z_spec": float(pd.to_numeric(r.get("z"), errors="coerce")),
                "g_mag": float(gmag) if np.isfinite(gmag) else np.nan,
                "r_mag": float(rmag) if np.isfinite(rmag) else np.nan,
                "g_minus_r": float(gmag - rmag)
                if (np.isfinite(gmag) and np.isfinite(rmag))
                else np.nan,
                "m_r_abs": np.nan,
                "re_pc_lit": np.nan,
                "sigma_kms": np.nan,
                "age_gyr": np.nan,
                "lit_dproj_kpc": float(pd.to_numeric(r.get("b"), errors="coerce")),
            }
        )

    # 3. Norris+14 AIMSS — filter strictly to cE-regime (-19.5<=M_V<=-14, 80<=Re<=600 pc)
    for _, r in n14.iterrows():
        ra = pd.to_numeric(r.get("_RAJ2000"), errors="coerce")
        dec = pd.to_numeric(r.get("_DEJ2000"), errors="coerce")
        vmag = pd.to_numeric(r.get("VMAG"), errors="coerce")
        re_pc = pd.to_numeric(r.get("Re"), errors="coerce")
        if not (np.isfinite(ra) and np.isfinite(dec) and np.isfinite(vmag) and np.isfinite(re_pc)):
            continue
        if (-19.5 <= vmag <= -14.0) and (80.0 <= re_pc <= 600.0):
            rows.append(
                {
                    "bench_id": f"Norris14_{str(r.get('Name', '')).strip()}",
                    "bench_source": "Norris2014_AIMSS_cE",
                    "ra": float(ra),
                    "dec": float(dec),
                    "z_spec": np.nan,
                    "g_mag": np.nan,
                    "r_mag": np.nan,
                    "g_minus_r": np.nan,
                    "m_r_abs": float(vmag) - 0.3,
                    "re_pc_lit": float(re_pc),
                    "sigma_kms": float(pd.to_numeric(r.get("sigma"), errors="coerce")),
                    "age_gyr": np.nan,
                    "lit_dproj_kpc": np.nan,
                }
            )

    bench = pd.DataFrame(rows)
    # Cross-match benchmark cEs against Euclid DR1 MER (if any fall inside DR1 footprint!)
    logger.info(
        "Published cE benchmark assembled: %d rows (%s). Checking Euclid DR1 MER overlap...",
        len(bench),
        bench["bench_source"].value_counts().to_dict(),
    )
    euc_rows: list[dict[str, Any]] = []
    # Query Euclid DR1 MER in fast spatial OR-clauses of 60 coordinates
    eps = 3.0 / 3600.0
    for i0 in range(0, len(bench), 60):
        chunk = bench.iloc[i0 : i0 + 60]
        conds = []
        for _idx, r in chunk.iterrows():
            cdec = max(np.cos(np.deg2rad(r["dec"])), 0.1)
            conds.append(
                f"(m.right_ascension BETWEEN {r['ra'] - eps / cdec:.5f} "
                f"AND {r['ra'] + eps / cdec:.5f} "
                f"AND m.declination BETWEEN {r['dec'] - eps:.5f} AND {r['dec'] + eps:.5f})"
            )
        adql = (
            "SELECT m.object_id, m.right_ascension, m.declination, "
            "m.flux_detection_total, m.flux_vis_1fwhm_aper, m.flux_vis_3fwhm_aper, "
            "m.flux_y_templfit, m.flux_h_templfit, m.semimajor_axis, m.ellipticity, "
            "m.mumax_minus_mag, m.point_like_flag, p.phz_median "
            "FROM dr1.mer_catalogue_wide_survey AS m "
            "LEFT JOIN dr1.phz_photo_z_wide AS p ON m.object_id = p.object_id "
            f"WHERE {' OR '.join(conds)}"
        )
        try:
            rr = requests.post(
                EUCLID_TAP,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=60,
            )
            if rr.status_code == 200 and len(rr.text.splitlines()) > 1:
                sub = pd.read_csv(io.StringIO(rr.text))
                for _, er in sub.iterrows():
                    seps = (
                        np.hypot(
                            (chunk["ra"].to_numpy() - er["right_ascension"])
                            * np.cos(np.deg2rad(er["declination"])),
                            chunk["dec"].to_numpy() - er["declination"],
                        )
                        * 3600.0
                    )
                    jmin = int(np.argmin(seps))
                    if seps[jmin] <= 3.0:
                        bid = str(chunk.iloc[jmin]["bench_id"])
                        euc_rows.append(
                            {
                                "bench_id": bid,
                                "euclid_object_id": int(er["object_id"]),
                                "euclid_ie_mag": 23.9
                                - 2.5 * np.log10(max(float(er["flux_detection_total"]), 1e-3)),
                                "euclid_ye_he": -2.5
                                * np.log10(
                                    max(float(er["flux_y_templfit"]), 1e-3)
                                    / max(float(er["flux_h_templfit"]), 1e-3)
                                )
                                if (
                                    pd.notna(er["flux_y_templfit"])
                                    and pd.notna(er["flux_h_templfit"])
                                )
                                else np.nan,
                                "euclid_semimajor_px": float(er["semimajor_axis"]),
                                "euclid_ellipticity": float(er["ellipticity"]),
                                "euclid_mumax_minus_mag": float(er["mumax_minus_mag"]),
                                "euclid_c13": float(er["flux_vis_1fwhm_aper"])
                                / max(float(er["flux_vis_3fwhm_aper"]), 1e-3)
                                if pd.notna(er["flux_vis_1fwhm_aper"])
                                else np.nan,
                                "euclid_phz_median": float(er["phz_median"])
                                if pd.notna(er["phz_median"])
                                else np.nan,
                            }
                        )
        except Exception as exc:  # noqa: BLE001
            logger.warning("Euclid benchmark batch %d warning: %s", i0, str(exc)[:100])

    if euc_rows:
        edf = pd.DataFrame(euc_rows).drop_duplicates("bench_id")
        bench = bench.merge(edf, on="bench_id", how="left")
    else:
        for col in (
            "euclid_object_id",
            "euclid_ie_mag",
            "euclid_ye_he",
            "euclid_semimajor_px",
            "euclid_ellipticity",
            "euclid_mumax_minus_mag",
            "euclid_c13",
            "euclid_phz_median",
        ):
            bench[col] = np.nan

    bench.to_parquet(BENCH_CE_PQ, index=False)
    logger.info(
        "Saved %d benchmark cEs (%d matched in Euclid DR1 MER) to %s",
        len(bench),
        int(bench["euclid_object_id"].notna().sum()),
        BENCH_CE_PQ,
    )
    return bench


def make_fig01(bench: pd.DataFrame, s7e_ce: pd.DataFrame, chil_iso: pd.DataFrame) -> Path:
    """Create 2-panel Phase 9A calibration figure: cE color-size locus & 3-D isolation check."""
    use_paper_style()
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN * 1.45, 4.4), constrained_layout=True)

    # Panel (a): Published cEs + Stage 7E spec cEs in (g - r) vs z_spec (highlighting passive & PSB)
    ax = axes[0]
    c15 = bench[bench["bench_source"] == "Chilingarian2015_Sci"].dropna(
        subset=["z_spec", "g_minus_r"]
    )
    k20 = bench[bench["bench_source"] == "Kim2020_ApJ"].dropna(subset=["z_spec", "g_minus_r"])
    ax.scatter(
        c15["z_spec"],
        c15["g_minus_r"],
        s=28,
        color="#2E86C1",
        alpha=0.65,
        edgecolors="none",
        label=rf"Chilingarian+15 cEs ($N={len(c15)}$)",
    )
    ax.scatter(
        k20["z_spec"],
        k20["g_minus_r"],
        s=22,
        marker="^",
        color="#8E44AD",
        alpha=0.55,
        edgecolors="none",
        label=rf"Kim+20 cEs ($N={len(k20)}$)",
    )
    ax.scatter(
        s7e_ce["z_use"],
        s7e_ce["ls_g_minus_r"],
        s=42,
        marker="s",
        color="#C0392B",
        edgecolors="black",
        linewidths=0.5,
        zorder=5,
        label=rf"Stage 7E spec cE-box ($N={len(s7e_ce)}$)",
    )
    ax.axhspan(
        0.55, 1.05, color="#FADBD8", alpha=0.30, zorder=0, label=r"Passive cE ($g-r \ge 0.55$)"
    )
    ax.axhspan(
        0.35,
        0.55,
        color="#D4EFDF",
        alpha=0.30,
        zorder=0,
        label=r"PSB / green-valley ($0.35\text{--}0.55$)",
    )
    ax.axvline(0.035, color="#1F2937", ls="--", lw=1.3, label=r"Stage 9 horizon ($z \le 0.035$)")
    ax.set_xlim(0.0, 0.09)
    ax.set_ylim(0.10, 1.15)
    ax.set_xlabel(r"Spectroscopic redshift $z_{\mathrm{spec}}$")
    ax.set_ylabel(r"Optical color $(g - r)_0$ (mag)")
    ax.set_title(r"cE Benchmark Color–Redshift Calibration", fontsize=10.5)
    ax.legend(frameon=True, framealpha=0.92, fontsize=9.0, loc="lower right")
    add_panel_label(ax, "(a)", loc="upper left", pill=True)

    # Panel (b): Validate our 3-D isolation engine (2MRS+Stage 7B) against Chilingarian+15 dproj!
    ax = axes[1]
    ok = chil_iso.dropna(subset=["lit_dproj_kpc", "iso3d_nearest_rproj_kpc"])
    ok = ok[
        (ok["lit_dproj_kpc"] > 0)
        & (ok["iso3d_nearest_rproj_kpc"] < 5000.0)
        & (ok["z_spec"] <= 0.04)
    ]
    ax.scatter(
        ok["lit_dproj_kpc"],
        ok["iso3d_nearest_rproj_kpc"],
        s=36,
        color="#1F618D",
        alpha=0.75,
        edgecolors="black",
        linewidths=0.4,
        label=rf"Chilingarian+15 ($z \le 0.04$, $N={len(ok)}$)",
    )
    ax.plot([10, 3000], [10, 3000], color="#7F8C8D", ls="--", lw=1.1, label=r"$1:1$ relation")
    ax.axvline(500.0, color="#C0392B", ls=":", lw=1.2)
    ax.axhline(500.0, color="#C0392B", ls=":", lw=1.2, label=r"Tier A isolated ($500$\,kpc)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(15.0, 3500.0)
    ax.set_ylim(15.0, 3500.0)
    ax.set_xlabel(r"Published Chilingarian+15 $d_{\mathrm{proj}}$ (kpc)")
    ax.set_ylabel(r"Stage 9 3-D Engine $R_{\mathrm{proj, min}}$ (kpc)")
    ax.set_title(r"3-D Host-Isolation Engine Validation (Stage 7B + 2MRS)", fontsize=10.5)
    ax.legend(frameon=True, framealpha=0.92, fontsize=9.0, loc="lower right")
    add_panel_label(ax, "(b)", loc="upper left", pill=True)

    out_png = FIG_DIR / "fig01_s09a_ce_benchmark_calibration.png"
    save_png(fig, out_png, dpi=240)
    plt.close(fig)
    logger.info("Saved Phase 9A calibration figure to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    S09_DIR.mkdir(parents=True, exist_ok=True)
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Clean Stage 7B HECATE outliers & build unified 3-D host catalog (Stage 7B + 2MRS)
    s7b = pd.read_parquet(S7B_ATLAS_PQ)
    s7b_clean, s7b_bad = clean_stage7b_hecate_outliers(s7b)
    bad_csv = REC_DIR / "s09a_hecate_outliers_cleaned.csv"
    s7b_bad[
        [
            "name",
            "ra_deg",
            "dec_deg",
            "dist_mpc",
            "kmag",
            "log_lk",
            "log_mstar",
            "r_opt_kpc",
            "morph_class",
        ]
    ].to_csv(bad_csv, index=False)
    logger.info(
        "Cleaned %d egregious HECATE dwarf M* outliers (kept %d Stage 7B hosts).",
        len(s7b_bad),
        len(s7b_clean),
    )

    twomrs = fetch_or_load_2mrs()
    hosts_3d = build_unified_3d_host_catalog(s7b_clean, twomrs)
    hosts_3d.to_parquet(HOSTS_3D_PQ, index=False)
    logger.info(
        "Unified 3-D host catalog (z <= 0.065): %d hosts (%s)",
        len(hosts_3d),
        hosts_3d["host_source"].value_counts().to_dict(),
    )

    # 2. Fetch published cE benchmark & validate 3-D isolation on Chilingarian+15
    bench = fetch_or_load_published_ces()
    c15 = bench[bench["bench_source"] == "Chilingarian2015_Sci"].copy()
    c15_iso = pd.concat(
        [
            c15.reset_index(drop=True),
            evaluate_3d_isolation(c15.reset_index(drop=True), hosts_3d, z_col="z_spec"),
        ],
        axis=1,
    )

    # 3. Extract Stage 7E spec-confirmed cE-box galaxies (z <= 0.05) for color calibration plot
    s7e = pd.read_parquet(S7E_PQ)
    z_sp = s7e["desi_z"].where(s7e["desi_z"].notna(), s7e["sdss_z"])
    is_g = (s7e["desi_spectype"].astype(str) == "GALAXY") | (
        s7e["sdss_class"].astype(str) == "GALAXY"
    )
    g_low = s7e[is_g & (z_sp > 0.002) & (z_sp <= 0.05)].copy()
    g_low["z_use"] = z_sp[g_low.index]
    g_low["d_mpc"] = g_low["z_use"] * 299792.458 / 70.0
    g_low["mg_abs"] = g_low["phot_g_mean_mag"] - 5.0 * np.log10(g_low["d_mpc"]) - 25.0
    g_low["re_pc_ls"] = g_low["ls_shape_r"] * (np.pi / 648000.0) * g_low["d_mpc"] * 1e6
    s7e_ce = g_low[
        (g_low["mg_abs"].between(-19.5, -14.0)) & (g_low["re_pc_ls"].between(80, 600))
    ].copy()

    # Calibration summary CSV
    c15_z035 = c15_iso[c15_iso["z_spec"] <= 0.035]
    c15_lit_iso = c15_z035[c15_z035["lit_dproj_kpc"] >= 500.0]
    euc_hits = bench[bench["euclid_object_id"].notna()]
    summary = pd.DataFrame(
        [
            {"metric": "stage7b_hecate_outliers_cleaned", "value": len(s7b_bad)},
            {"metric": "unified_3d_hosts_total_z0p065", "value": len(hosts_3d)},
            {
                "metric": "twomrs_hosts_added",
                "value": int((hosts_3d["host_source"] == "2MRS").sum()),
            },
            {"metric": "published_ce_benchmark_total", "value": len(bench)},
            {"metric": "published_ce_in_euclid_dr1", "value": len(euc_hits)},
            {"metric": "chil15_z_le_0p035_total", "value": len(c15_z035)},
            {
                "metric": "chil15_lit_iso_ge500kpc_recovered_tierA_or_B",
                "value": int(
                    c15_lit_iso["iso3d_tier"]
                    .isin(["TierA_Strictly_Isolated", "TierB_Loose_Field"])
                    .sum()
                ),
            },
            {"metric": "chil15_lit_iso_ge500kpc_total", "value": len(c15_lit_iso)},
            {
                "metric": "chil15_g_minus_r_p10_p90",
                "value": (
                    f"{c15['g_minus_r'].quantile(0.10):.2f}-{c15['g_minus_r'].quantile(0.90):.2f}"
                ),
            },
        ]
    )
    sum_csv = REC_DIR / "s09a_ce_benchmark_calibration_summary.csv"
    summary.to_csv(sum_csv, index=False)

    fig_path = make_fig01(bench, s7e_ce, c15_iso)
    print("\n=== PHASE 9A BENCHMARK & 3-D HOST CATALOG SUMMARY ===")
    print(summary.to_string(index=False))
    if len(euc_hits) > 0:
        print("\n=== PUBLISHED cEs INSIDE EUCLID DR1 MER ===")
        print(
            euc_hits[
                [
                    "bench_id",
                    "z_spec",
                    "g_minus_r",
                    "euclid_ie_mag",
                    "euclid_semimajor_px",
                    "euclid_ellipticity",
                    "euclid_mumax_minus_mag",
                    "euclid_ye_he",
                    "euclid_phz_median",
                ]
            ].to_string(index=False)
        )

    record_outputs(
        outputs=[HOSTS_3D_PQ, BENCH_CE_PQ, bad_csv, sum_csv, fig_path],
        inputs=[S7B_ATLAS_PQ, S7E_PQ],
    )


if __name__ == "__main__":
    main()
