"""Stage 5C: Bright (G <= 20.0) Euclid-North x DESI DR1 x SDSS DR18 Lonely-Sky Audit.

Explores the 351.8 deg^2 Northern Euclid DR1 lonely-sky footprint (Dec >= +30 deg,
outside DECam-South Legacy DR10.1), which overlaps 296.0 deg^2 of DESI DR1 and
97.7 deg^2 of the Euclid DR1 x DESI DR1 x SDSS DR18 triple overlap:

1. Queries Gaia DR4 L0+L1+L2 bright (14.0 <= G_v3.5 <= 20.0) candidates across the
   12 order-2 HEALPix tiles covering Euclid DR1 North lonely sky (reusing Stage 4B cache).
2. Cross-matches directly to Euclid DR1 MER-wide + mer_morphology_wide_survey via
   indexed 35-pt TAP batches and evaluates Option E & Option E_core (ellipticity <= 0.18).
3. Cross-matches ALL Euclid-North bright Gaia L0-L2 passers against DESI DR1, SDSS DR18,
   SIMBAD Harvard, SGA-2020, and Stage 3 massive halos to measure the exact spectroscopic
   ground-truth decomposition (galaxy redshifts, stars, QSOs) across Option E & E_core.
4. Fetches full DR4 multi-table flags (vari_summary / nss_two_body_orbit / astrophysical),
   DR4 DataLink EPOCH_ASTROMETRY, Euclid VIS cutouts, and Legacy DR9 North cutouts
   (layer=ls-dr9) for all unvetoed Option E_core survivors.
"""

from __future__ import annotations

import concurrent.futures
import json
import logging

# Reuse verified Stage 4B archival veto helpers cleanly
import sys
from pathlib import Path
from typing import Any

import astropy.units as u
import lsdb
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
import yaml
from mocpy import MOC

from bubbletea_dr4.access import (
    ESAGaiaClient,
    check_storage_budget,
    crossmatch_points_to_lsdb,
)
from bubbletea_dr4.config import (
    CONFIG_DIR,
    FIGURES_DIR,
    LEGACY_CUTOUT_URL,
    LSDB_HATS_URLS,
    RECORDS_DIR,
    STORAGE_DIR,
)
from bubbletea_dr4.datalink import (
    extract_af_observations,
    fetch_epoch_astrometry_batch,
    fit_epoch_astrometry_models,
)
from bubbletea_dr4.euclid import (
    compute_euclid_ucd_features,
    crossmatch_points_to_euclid_hats,
    evaluate_option_e,
    fetch_euclid_band_cutout,
    fetch_euclid_morphology_by_ids,
    lookup_euclid_mosaics_by_tiles,
    make_vis_greyscale,
    read_euclid_flux_ujy,
)
from bubbletea_dr4.features import (
    apply_stellar_flux_excess_locus,
    compute_dr4_derived_features,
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
from bubbletea_dr4.selector import evaluate_selector_layers, load_selector_config

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s04_lonely_search"))
from run_s04b_archival_vetoes import (  # noqa: E402
    C_KMS,
    SIMBAD_GAL_TYPES,
    SIMBAD_QSO_TYPES,
    SIMBAD_STAR_TYPES,
    compute_nearest_galaxy_audit,
    crossmatch_sdss_dr18_sql,
    crossmatch_simbad_upload,
)
from run_s04b_full_bright_search import _fetch_one_order2_tile  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

NORTH_DIR = STORAGE_DIR / "s05_euclid_north"
DATALINK_CACHE_DIR = STORAGE_DIR / "s05_datalink" / "epoch_astro_cache"
QA_NORTH_DIR = STORAGE_DIR / "qa" / "s05_euclid_north"
TILE_CKPT_DIR = STORAGE_DIR / "s04_bright" / "dr4_tiles_ord2"
SKY_DEG2 = 41252.96124941928
PIX8_DEG2 = SKY_DEG2 / float(12 * (4**8))


def fetch_legacy_dr9_cutout(
    ra_deg: float,
    dec_deg: float,
    out_path: Path,
    *,
    pixscale: float = 0.1,
    size_px: int = 240,
) -> Path | None:
    """Download Legacy Survey DR9 North (BASS+MzLS) JPEG cutout (cached, polite retry)."""
    import time

    if out_path.exists() and out_path.stat().st_size > 500:
        return out_path
    out_path.parent.mkdir(parents=True, exist_ok=True)
    params = {
        "ra": f"{ra_deg:.6f}",
        "dec": f"{dec_deg:.6f}",
        "layer": "ls-dr9",
        "pixscale": f"{pixscale:.3f}",
        "size": str(size_px),
    }
    for attempt in range(4):
        try:
            r = requests.get(LEGACY_CUTOUT_URL, params=params, timeout=30)
            if r.status_code == 200 and len(r.content) > 500:
                out_path.write_bytes(r.content)
                return out_path
        except Exception:  # noqa: BLE001
            pass
        time.sleep(0.8 * (attempt + 1))
    return None


def build_north_footprint_table(cfg: dict[str, Any]) -> pd.DataFrame:
    """Identify all Euclid DR1 North lonely pixels and tag DESI DR1 & SDSS DR18 overlap."""
    ckpt = NORTH_DIR / "s05c_north_footprint_pix8_v1.parquet"
    if ckpt.exists():
        return pd.read_parquet(ckpt)

    moc_mer = MOC.from_fits(Path(cfg["footprint"]["euclid_moc_fits"]).expanduser())
    mask = pd.read_parquet(STORAGE_DIR / "isolation" / "s03_lonely_sky_mask_order8_v1.parquet")
    in_euc = np.asarray(
        moc_mer.contains_lonlat(
            mask["ra_deg"].to_numpy(dtype=np.float64) * u.deg,
            mask["dec_deg"].to_numpy(dtype=np.float64) * u.deg,
        ),
        dtype=bool,
    )
    north = mask[in_euc & (mask["dec_deg"] >= 30.0) & (mask["mask_bits_d30_1rvir"] == 0)].copy()
    north["is_lonely_strict_north"] = north["mask_bits_d30_1p5rvir"] == 0

    # Exact DESI DR1 MOC overlap
    desi_cat = lsdb.open_catalog(LSDB_HATS_URLS["desi_dr1_zcat"])
    moc_desi = desi_cat.hc_structure.moc
    north["in_desi_dr1"] = np.asarray(
        moc_desi.contains_lonlat(
            north["ra_deg"].to_numpy(dtype=np.float64) * u.deg,
            north["dec_deg"].to_numpy(dtype=np.float64) * u.deg,
        ),
        dtype=bool,
    )

    # SDSS DR18 SpecObj 2-deg cell footprint
    sql = (
        "SELECT FLOOR(ra/2)*2 AS ra2, FLOOR(dec/2)*2 AS dec2, COUNT(*) AS n_spec "
        "FROM SpecObj WHERE dec >= 52 AND dec <= 80 AND ra >= 125 AND ra <= 286 "
        "GROUP BY FLOOR(ra/2)*2, FLOOR(dec/2)*2"
    )
    r = requests.get(
        "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch",
        params={"cmd": sql, "format": "json"},
        timeout=45,
    )
    rows = r.json()[0]["Rows"]
    sdss_cells = {(int(x["ra2"]), int(x["dec2"])) for x in rows}
    north["in_sdss_dr18"] = [
        (int(ra // 2) * 2, int(dec // 2) * 2) in sdss_cells
        for ra, dec in zip(north["ra_deg"], north["dec_deg"], strict=True)
    ]
    north["is_triple_overlap"] = north["in_desi_dr1"] & north["in_sdss_dr18"]

    NORTH_DIR.mkdir(parents=True, exist_ok=True)
    north.to_parquet(ckpt, index=False)
    return north


def make_fig04_north_audit(df: pd.DataFrame) -> dict[str, object]:
    """Generate 2-panel Euclid-North DESI+SDSS spectroscopic ground-truth audit figure."""
    use_paper_style()
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN, 3.15), constrained_layout=True)

    # Panel (a): Spectroscopic redshift histogram of DESI+SDSS matched bright candidates
    ax = axes[0]
    has_spec = df["spec_class_best"].notna()
    gals = df[has_spec & (df["spec_class_best"] == "GALAXY") & df["spec_z_best"].notna()].copy()
    gals_e = gals[gals["pass_option_e"].fillna(False)]
    gals_ec = gals[gals["pass_option_e_core"].fillna(False)]

    bins = np.linspace(0.0, 0.45, 24)
    ax.hist(
        gals["spec_z_best"].clip(0, 0.449),
        bins=bins,
        color=PALETTE["grey"],
        alpha=0.45,
        label=f"All Gaia L0–L2 + Euclid ($N={len(gals)}$)",
    )
    if not gals_e.empty:
        ax.hist(
            gals_e["spec_z_best"].clip(0, 0.449),
            bins=bins,
            color=PALETTE["blue"],
            alpha=0.72,
            label=f"Broad Option E ($N={len(gals_e)}$)",
        )
    if not gals_ec.empty:
        ax.hist(
            gals_ec["spec_z_best"].clip(0, 0.449),
            bins=bins,
            color=PALETTE["vermilion"],
            alpha=0.92,
            label=f"Option E$_{{\\rm core}}$ ($e\\le 0.18$, $N={len(gals_ec)}$)",
        )
    ax.axvline(0.01, color=PALETTE["teal"], ls="--", lw=1.2)
    ax.text(0.018, ax.get_ylim()[1] * 0.56, r"$z = 0.01$", fontsize=9.0, color=PALETTE["teal"])
    ax.set_xlabel(r"Spectroscopic redshift $z_{\mathrm{spec}}$ (DESI DR1 / SDSS DR18)")
    ax.set_ylabel("Bright ($G \\le 20.0$) matched galaxies")
    ax.set_title("Euclid-North Spectroscopic Redshifts")
    ax.legend(frameon=False, fontsize=9.0, loc="upper right")
    add_panel_label(ax, "(a)")

    # Panel (b): Euclid VIS compactness (MUMAX_MINUS_MAG) vs ellipticity
    ax = axes[1]
    euc = df[df["euclid_has_match"].fillna(False)].copy()
    # Overlay confirmed Fornax UCDs as empirical ground truth
    fornax = pd.read_csv(RECORDS_DIR / "s04_lonely_search" / "s04a_fornax_ucd_euclid_benchmark.csv")
    f_ok = fornax[fornax["pass_option_e"].fillna(False)]

    # Background DESI/SDSS confirmed galaxies
    g_euc = euc[(euc["spec_class_best"] == "GALAXY")]
    s_euc = euc[(euc["spec_class_best"] == "STAR")]
    u_ec = euc[euc["pass_option_e_core"].fillna(False) & euc["l4_pass"].fillna(False)]

    ax.scatter(
        g_euc["euclid_mumax_minus_mag"],
        g_euc["euclid_ellipticity"],
        s=10,
        c=PALETTE["grey"],
        alpha=0.45,
        rasterized=True,
        label=f"DESI/SDSS galaxies ($N={len(g_euc)}$)",
    )
    if not s_euc.empty:
        ax.scatter(
            s_euc["euclid_mumax_minus_mag"],
            s_euc["euclid_ellipticity"],
            s=18,
            marker="x",
            c=PALETTE["ochre"],
            alpha=0.85,
            label=f"DESI/SDSS stars ($N={len(s_euc)}$)",
        )
    ax.plot(
        f_ok["euclid_mumax_minus_mag"],
        f_ok["euclid_ellipticity"],
        ls="none",
        **open_marker_kwargs(PALETTE["teal"], marker="o", markersize=4.2),
        label=f"Fornax UCDs ($N={len(f_ok)}$)",
    )
    if not u_ec.empty:
        ax.scatter(
            u_ec["euclid_mumax_minus_mag"],
            u_ec["euclid_ellipticity"],
            s=42,
            marker="*",
            c=PALETTE["vermilion"],
            edgecolors="black",
            linewidths=0.4,
            zorder=6,
            label=f"North unvetoed E$_{{\\rm core}}$ ($N={len(u_ec)}$)",
        )
    # Draw Option E_core box (MUMAX <= -1.60, e <= 0.18)
    ax.axvline(-1.60, color=PALETTE["vermilion"], ls="--", lw=1.0)
    ax.axhline(0.18, color=PALETTE["vermilion"], ls="--", lw=1.0)
    ax.set_xlim(-3.25, 0.20)
    ax.set_ylim(-0.02, 0.72)
    ax.set_xlabel(r"Euclid VIS $\mu_{\max} - m_{\mathrm{VIS}}$ (mag)")
    ax.set_ylabel(r"Euclid VIS ellipticity $e = 1 - b/a$")
    ax.set_title(r"VIS Compactness vs. Ellipticity ($e \le 0.18$)")
    ax.legend(
        frameon=True,
        facecolor="white",
        framealpha=0.88,
        edgecolor="none",
        fontsize=9.0,
        loc="upper left",
        bbox_to_anchor=(0.13, 0.99),
    )
    add_panel_label(ax, "(b)")

    out_png = FIGURES_DIR / "s05_verification" / "fig04_s05c_euclid_north_spec_audit.png"
    return save_png(fig, out_png, dpi=300)


def make_fig05_north_mosaic(shortlist: pd.DataFrame) -> dict[str, object] | None:
    """Create Legacy DR9 North (24" | 120") + Euclid VIS mosaic for top North survivors."""
    from PIL import Image

    top = shortlist.head(6).copy()
    if top.empty:
        return None
    mosaics_path = QA_NORTH_DIR / "euclid_mosaic_lookup.json"
    mosaics = json.loads(mosaics_path.read_text(encoding="utf-8")) if mosaics_path.exists() else {}

    use_paper_style()
    n_rows = len(top)
    fig, axes = plt.subplots(
        n_rows, 3, figsize=(AA_DOUBLE_COL_IN, 2.05 * n_rows), constrained_layout=True
    )
    if n_rows == 1:
        axes = axes[None, :]

    for idx, r in enumerate(top.itertuples(index=False)):
        sid = str(r.source_id)
        ls24 = QA_NORTH_DIR / f"ls24_{sid}.jpg"
        ls120 = QA_NORTH_DIR / f"ls120_{sid}.jpg"
        vis_p = QA_NORTH_DIR / f"euclid_{sid}_VIS.fits"

        ax = axes[idx, 0]
        if ls24.exists():
            ax.imshow(np.asarray(Image.open(ls24).convert("RGB")))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_ylabel(f"[{r.s05c_tier}] {sid[-6:]}\n$G={r.g_mag_v35:.2f}$", fontsize=9.0)
        if idx == 0:
            ax.set_title(r"Legacy DR9 North ($24''$)")

        ax = axes[idx, 1]
        if ls120.exists():
            img = np.asarray(Image.open(ls120).convert("RGB"))
            ax.imshow(img)
            ax.plot(img.shape[1] / 2, img.shape[0] / 2, "+", color="#00E5FF", ms=7, mew=1.0)
        ax.set_xticks([])
        ax.set_yticks([])
        if idx == 0:
            ax.set_title(r"Environment ($120''$)")

        ax = axes[idx, 2]
        if vis_p.exists() and pd.notna(getattr(r, "tileid_euclid", np.nan)):
            tid = str(int(r.tileid_euclid))
            if tid in mosaics and "VIS" in mosaics[tid]:
                vis_ujy = read_euclid_flux_ujy(vis_p, mosaics[tid]["VIS"]["zero_point"])
                ax.imshow(make_vis_greyscale(vis_ujy), cmap="gray_r", origin="lower")
                ax.text(
                    0.04,
                    0.06,
                    f"$R_e={r.euclid_sersic_re_arcsec:.2f}''$, $e={r.euclid_ellipticity:.2f}$",
                    transform=ax.transAxes,
                    color="black",
                    fontsize=9.0,
                    bbox={"facecolor": "white", "alpha": 0.80, "edgecolor": "none", "pad": 1.5},
                )
        ax.set_xticks([])
        ax.set_yticks([])
        if idx == 0:
            ax.set_title(r"Euclid VIS ($10''$)")

    out_png = FIGURES_DIR / "s05_verification" / "fig05_s05c_euclid_north_gold_mosaic.png"
    return save_png(fig, out_png, dpi=300)


def main() -> None:
    check_storage_budget(max_gb=30.0)
    NORTH_DIR.mkdir(parents=True, exist_ok=True)
    rec_dir = RECORDS_DIR / "s05_verification"
    rec_dir.mkdir(parents=True, exist_ok=True)

    cfg_path = CONFIG_DIR / "runs" / "s04_lonely_search" / "s04b_full_bright_v1.yaml"
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    pre_cfg = cfg["gaia_dr4_prefilter"]
    sel_cfg = load_selector_config(CONFIG_DIR / "runs" / "s02_selector" / "selector_v1.yaml")
    euc_cfg = yaml.safe_load(
        (CONFIG_DIR / "runs" / "s04_lonely_search" / "selector_euclid_v1.yaml").read_text(
            encoding="utf-8"
        )
    )
    locus = json.loads(
        (RECORDS_DIR / "s01_benchmark" / "s01_dr4_stellar_flux_excess_locus.json").read_text(
            encoding="utf-8"
        )
    )
    euc_locus = json.loads(
        (RECORDS_DIR / "s04_lonely_search" / "s04a_euclid_vis_stellar_locus.json").read_text(
            encoding="utf-8"
        )
    )

    # 1. Exact Northern Euclid DR1 lonely footprint + DESI DR1 & SDSS DR18 overlap tags
    north_pix = build_north_footprint_table(cfg)
    pix_set = set(north_pix["ipix"].astype(np.int64).tolist())
    pix_meta = north_pix.set_index("ipix")[
        ["is_lonely_strict_north", "in_desi_dr1", "in_sdss_dr18", "is_triple_overlap"]
    ]
    ord2_tiles = sorted({int(p) >> 12 for p in pix_set})
    logger.info(
        "Euclid-North lonely footprint: %.2f deg^2 (strict=%.2f, DESI=%.2f, triple=%.2f deg^2) "
        "across %d order-2 DR4 tiles",
        len(north_pix) * PIX8_DEG2,
        int(north_pix["is_lonely_strict_north"].sum()) * PIX8_DEG2,
        int(north_pix["in_desi_dr1"].sum()) * PIX8_DEG2,
        int(north_pix["is_triple_overlap"].sum()) * PIX8_DEG2,
        len(ord2_tiles),
    )

    # 2. Fetch / reuse the 12 order-2 Gaia DR4 tiles & filter to exact Euclid-North L0+L1+L2
    g_max = float(pre_cfg["g_mag_max"])
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        futs = [pool.submit(_fetch_one_order2_tile, t, pre_cfg) for t in ord2_tiles]
        for fut in concurrent.futures.as_completed(futs):
            tid, nrows = fut.result()
            logger.info("DR4 ord2 tile %03d ready (%d raw rows)", tid, nrows)

    parts = []
    for tid in ord2_tiles:
        p = TILE_CKPT_DIR / f"dr4_ord2_{tid:03d}_g{g_max:.2f}.parquet"
        d = pd.read_parquet(p)
        if d.empty:
            continue
        ip8 = d["source_id"].astype(np.int64).to_numpy() >> 43
        keep = np.isin(ip8, list(pix_set))
        if keep.any():
            sub = d[keep].copy()
            sub["ipix8"] = ip8[keep]
            parts.append(sub)

    gaia = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    gaia["source_id"] = gaia["source_id"].astype(str)
    gaia = gaia.merge(pix_meta, left_on="ipix8", right_index=True, how="left")

    # Apply exact Stage 2 L0+L1+L2 on Gaia DR4
    feat = apply_stellar_flux_excess_locus(compute_dr4_derived_features(gaia), locus)
    # Add placeholder Legacy columns so evaluate_selector_layers runs cleanly for L0/L1/L2
    for col in (
        "ls_type",
        "ls_shape_r",
        "ls_g_mag",
        "ls_r_mag",
        "ls_z_mag",
        "ls_w1_mag",
        "ls_w2_mag",
    ):
        if col not in feat.columns:
            feat[col] = np.nan
    flags = evaluate_selector_layers(feat, sel_cfg)
    ev = pd.concat([feat, flags], axis=1)
    l012 = ev[
        ev["pass_l0"]
        & ev["pass_l1"]
        & ev["pass_l2"]
        & (ev["g_mag_v35"] >= 14.0)
        & (ev["g_mag_v35"] <= 20.0)
    ].copy()
    logger.info(
        "Euclid-North bright (14<=G<=20) Gaia L0+L1+L2 passers: %d (in DESI=%.0f, triple=%.0f)",
        len(l012),
        int(l012["in_desi_dr1"].sum()),
        int(l012["is_triple_overlap"].sum()),
    )

    # 3. Direct Euclid DR1 MER-wide + morphology cross-match on all bright L0-L2 passers
    euc_mer_ckpt = NORTH_DIR / "s05c_north_euclid_mer_v1.parquet"
    if euc_mer_ckpt.exists():
        euc_xm = pd.read_parquet(euc_mer_ckpt)
        euc_xm["source_id"] = euc_xm["source_id"].astype(str)
    else:
        euc_xm = crossmatch_points_to_euclid_hats(
            l012[["source_id", "ra", "dec"]],
            radius_arcsec=float(cfg["selection"]["euclid_match_radius_arcsec"]),
        )
        if not euc_xm.empty:
            euc_xm["source_id"] = euc_xm["source_id"].astype(str)
            euc_xm = euc_xm.drop_duplicates("source_id")
        euc_xm.to_parquet(euc_mer_ckpt, index=False)

    if not euc_xm.empty:
        morph_df = fetch_euclid_morphology_by_ids(
            euc_xm["object_id_euclid"].astype(str).tolist(),
            cache_path=NORTH_DIR / "s05c_north_euclid_morph_v1.parquet",
        )
        if not morph_df.empty:
            morph_df["object_id_euclid"] = morph_df["euclid_object_id"].astype(str)
            euc_xm["object_id_euclid"] = euc_xm["object_id_euclid"].astype(str)
            euc_xm = euc_xm.merge(
                morph_df.drop(columns=["euclid_object_id"], errors="ignore"),
                on="object_id_euclid",
                how="left",
            )
        df = l012.merge(
            euc_xm.drop(columns=["ra", "dec"], errors="ignore"),
            on="source_id",
            how="left",
        )
    else:
        df = l012.copy()

    df = compute_euclid_ucd_features(df)
    df = evaluate_option_e(df, euc_locus, euc_cfg)
    logger.info(
        "Euclid-North MER matched: %d / %d (%.1f%%) | Option E: %d | Option E_core (e<=0.18): %d",
        int(df["euclid_has_match"].fillna(False).sum()),
        len(df),
        100.0 * float(df["euclid_has_match"].fillna(False).mean()),
        int(df["pass_option_e"].fillna(False).sum()),
        int(df["pass_option_e_core"].fillna(False).sum()),
    )

    # 4. Spectroscopic & archival ground-truth audit (DESI DR1 + SDSS DR18 + SIMBAD + SGA-2020)
    desi_ckpt = NORTH_DIR / "s05c_north_desi_dr1_v1.parquet"
    if desi_ckpt.exists():
        desi_xm = pd.read_parquet(desi_ckpt)
        desi_xm["source_id"] = desi_xm["source_id"].astype(str)
    else:
        desi_xm = crossmatch_points_to_lsdb(
            df[["source_id", "ra", "dec"]],
            "desi_dr1_zcat",
            columns=["TARGETID", "Z", "ZWARN", "SPECTYPE", "SUBTYPE", "OBJTYPE"],
            radius_arcsec=2.0,
        )
        if not desi_xm.empty:
            desi_xm["source_id"] = desi_xm["source_id"].astype(str)
            desi_xm = desi_xm.drop_duplicates("source_id")
            rename_d = {
                c: (f"desi_{c[:-3].lower()}" if c.endswith("_ls") else f"desi_{c.lower()}")
                for c in desi_xm.columns
                if c not in {"source_id", "ra", "dec", "_dist_arcsec"}
            }
            desi_xm = desi_xm.rename(columns=rename_d)
        desi_xm.to_parquet(desi_ckpt, index=False)

    if not desi_xm.empty:
        keep_d = ["source_id", *[c for c in desi_xm.columns if c.startswith("desi_")]]
        df = df.merge(desi_xm[keep_d], on="source_id", how="left")
    else:
        for col in ("desi_spectype", "desi_z", "desi_zwarn"):
            df[col] = np.nan

    sdss_df = crossmatch_sdss_dr18_sql(
        df, radius_arcsec=2.0, cache_path=NORTH_DIR / "s05c_north_sdss_dr18_v1.parquet"
    )
    if not sdss_df.empty:
        df = df.merge(sdss_df, on="source_id", how="left")
    else:
        for col in ("sdss_specobjid", "sdss_class", "sdss_subclass", "sdss_z", "sdss_sep_arcsec"):
            df[col] = np.nan

    sim_df = crossmatch_simbad_upload(
        df, radius_arcsec=3.0, cache_path=NORTH_DIR / "s05c_north_simbad_v1.parquet"
    )
    if not sim_df.empty:
        df = df.merge(sim_df, on="source_id", how="left")
    else:
        for col in ("simbad_main_id", "simbad_otype", "simbad_z", "simbad_sep_arcsec"):
            df[col] = np.nan

    df = compute_nearest_galaxy_audit(df, Path(cfg["archival_vetoes"]["sga2020_fits"]).expanduser())

    # Combine DESI DR1 (priority) + SDSS DR18 into unified spec_class_best & spec_z_best
    desi_sp = df["desi_spectype"].fillna("").astype(str).str.upper()
    desi_z = pd.to_numeric(df["desi_z"], errors="coerce")
    desi_zw = pd.to_numeric(df["desi_zwarn"], errors="coerce").fillna(99)
    desi_ok = (desi_zw == 0) & desi_z.notna() & (desi_sp != "")

    sdss_cl = df["sdss_class"].fillna("").astype(str).str.upper()
    sdss_z = pd.to_numeric(df["sdss_z"], errors="coerce")
    sdss_ok = sdss_z.notna() & (sdss_cl != "") & ((sdss_cl != "GALAXY") | (sdss_z > 0.0001))

    df["spec_source_best"] = np.where(desi_ok, "DESI_DR1", np.where(sdss_ok, "SDSS_DR18", pd.NA))
    df["spec_class_best"] = np.where(desi_ok, desi_sp, np.where(sdss_ok, sdss_cl, pd.NA))
    df["spec_z_best"] = np.where(desi_ok, desi_z, np.where(sdss_ok, sdss_z, np.nan))

    # L4 veto flags (identical to Stage 4B)
    z_cut = float(cfg["archival_vetoes"]["extragalactic_z_veto_min"])
    v_keep = float(cfg["archival_vetoes"]["desi_high_velocity_star_preserve_kms"])
    veto_spec_gal = (df["spec_class_best"] == "GALAXY") & (df["spec_z_best"] >= z_cut)
    veto_spec_qso = df["spec_class_best"] == "QSO"
    veto_spec_star = (df["spec_class_best"] == "STAR") & (
        (df["spec_z_best"].abs() * C_KMS) <= v_keep
    )

    sim_ot = df["simbad_otype"].fillna("").astype(str).str.strip()
    sim_z = pd.to_numeric(df["simbad_z"], errors="coerce")
    veto_sim = (
        sim_ot.isin(SIMBAD_STAR_TYPES)
        | sim_ot.isin(SIMBAD_QSO_TYPES)
        | (sim_ot.isin(SIMBAD_GAL_TYPES) & (sim_z.isna() | (sim_z >= z_cut)))
    )
    sga_r26 = pd.to_numeric(df["nearest_sga_sep_r26"], errors="coerce")
    sga_z = pd.to_numeric(df["nearest_sga_z"], errors="coerce")
    veto_sga = sga_r26.notna() & (sga_r26 < 1.5) & (sga_z.isna() | (sga_z >= 0.005))
    df["l4_pass"] = ~(veto_spec_gal | veto_spec_qso | veto_spec_star | veto_sim | veto_sga)

    # 5. Fetch full DR4 multi-table flags + EPOCH_ASTROMETRY + cutouts on ALL Option E_core rows
    ec_df = df[df["pass_option_e_core"].fillna(False)].copy()
    logger.info(
        "Option E_core (e<=0.18) in Euclid-North: "
        "%d total | %d with DESI/SDSS spec | %d L4 unvetoed",
        len(ec_df),
        int(ec_df["spec_class_best"].notna().sum()),
        int(ec_df["l4_pass"].sum()),
    )

    esa = ESAGaiaClient(timeout_sec=180)
    if not ec_df.empty:
        # Check DR4 vari / nss flags via full multi-table lookup
        full_ckpt = NORTH_DIR / "s05c_north_ecore_full_dr4_v1.parquet"
        if full_ckpt.exists():
            full_dr4 = pd.read_parquet(full_ckpt)
            full_dr4["source_id"] = full_dr4["source_id"].astype(str)
        else:
            full_dr4 = esa.fetch_dr4_by_source_ids(ec_df["source_id"].tolist())
            full_dr4["source_id"] = full_dr4["source_id"].astype(str)
            full_dr4.to_parquet(full_ckpt, index=False)
        extra_cols = [
            c
            for c in (
                "phot_variable_flag",
                "phot_variable_best_class",
                "classprob_dsc_combmod_quasar",
                "in_qso_candidates",
                "redshift_qsoc",
                "non_single_star",
            )
            if c in full_dr4.columns
        ]
        if extra_cols:
            ec_df = ec_df.merge(full_dr4[["source_id", *extra_cols]], on="source_id", how="left")

        # Run DR4 DataLink EPOCH_ASTROMETRY on ALL Option E_core rows
        ep_map = fetch_epoch_astrometry_batch(
            esa, ec_df["source_id"].tolist(), DATALINK_CACHE_DIR, max_workers=4
        )
        ep_rows = []
        for sid in ec_df["source_id"].tolist():
            af = extract_af_observations(ep_map.get(sid, pd.DataFrame()))
            m = fit_epoch_astrometry_models(af)
            m["source_id"] = sid
            ep_rows.append(m)
        ec_df = ec_df.merge(pd.DataFrame(ep_rows), on="source_id", how="left")

        # Assign transparent s05c_tier matching Stage 2 L1 + Stage 5A physics
        tiers, reasons = [], []
        for r in ec_df.itertuples(index=False):
            ep_ok = bool(getattr(r, "epoch_fit_ok", False))
            ep_static = bool(getattr(r, "epoch_static_consistent", False))
            pm_sig = float(getattr(r, "pm_m3_sig_inflated", np.nan))
            pm_amp = float(getattr(r, "pm_m3_mas_yr", np.nan))
            h2_amp = float(getattr(r, "harm2_amp_mas", np.nan))
            n_tr = int(getattr(r, "n_transits", 0) or 0)
            euc_re = float(getattr(r, "euclid_sersic_re_arcsec", np.nan))
            euc_ell = float(getattr(r, "euclid_ellipticity", np.nan))
            strict = bool(getattr(r, "is_lonely_strict_north", False))
            l4_ok = bool(getattr(r, "l4_pass", False))
            var_flag = str(getattr(r, "phot_variable_flag", "") or "").upper()
            var_cls = str(getattr(r, "phot_variable_best_class", "") or "").upper()
            qso_prob = float(getattr(r, "classprob_dsc_combmod_quasar", 0.0) or 0.0)
            nss_flag = int(getattr(r, "non_single_star", 0) or 0)
            high_amp = ep_ok and (
                (np.isfinite(pm_amp) and pm_amp > 1.0)
                or (np.isfinite(h2_amp) and h2_amp > 2.5)
                or (n_tr < 25)
            )
            if not l4_ok:
                tiers.append("Rejected")
                reasons.append(f"archival_l4_veto({r.spec_class_best},z={r.spec_z_best})")
            elif (var_flag == "VARIABLE") or (nss_flag > 0):
                tiers.append("Rejected")
                reasons.append(f"gaia_dr4_l1_vari_or_nss(flag={var_flag},cls={var_cls})")
            elif np.isfinite(qso_prob) and (qso_prob >= 0.50):
                tiers.append("Rejected")
                reasons.append(f"gaia_dr4_dsc_quasar(p_qso={qso_prob:.2f})")
            elif ep_ok and ((not ep_static) or high_amp):
                tiers.append("Rejected")
                reasons.append(
                    f"epoch_astrometry_motion_or_binary(pm={pm_amp:.2f},sig={pm_sig:.1f})"
                )
            elif np.isfinite(euc_re) and (euc_re < 0.05):
                tiers.append("Rejected")
                reasons.append(f"euclid_vis_point_source_star(re={euc_re:.3f})")
            elif np.isfinite(euc_ell) and (euc_ell > 0.18):
                tiers.append("Rejected")
                reasons.append(f"euclid_vis_elongated_galaxy(e={euc_ell:.3f})")
            elif ep_ok and ep_static and (pm_sig <= 3.0) and strict:
                tiers.append("Gold")
                reasons.append("euclid_north_option_e_core+l1_static+strict")
            else:
                tiers.append("Silver")
                reasons.append("euclid_north_option_e_core+primary_isolation")
        ec_df["s05c_tier"] = tiers
        ec_df["s05c_reason"] = reasons

        # Fetch Legacy DR9 North + Euclid VIS cutouts for all Gold/Silver North survivors
        gs = ec_df[ec_df["s05c_tier"].isin(["Gold", "Silver"])].sort_values(
            ["s05c_tier", "g_mag_v35"]
        )
        if not gs.empty:
            QA_NORTH_DIR.mkdir(parents=True, exist_ok=True)
            tids = [int(x) for x in gs["tileid_euclid"].dropna().unique()]
            mosaics = (
                lookup_euclid_mosaics_by_tiles(tids, QA_NORTH_DIR / "euclid_mosaic_lookup.json")
                if tids
                else {}
            )

            def _dl_north(r: Any) -> str:
                sid = str(r.source_id)
                fetch_legacy_dr9_cutout(
                    r.ra, r.dec, QA_NORTH_DIR / f"ls24_{sid}.jpg", pixscale=0.1, size_px=240
                )
                fetch_legacy_dr9_cutout(
                    r.ra, r.dec, QA_NORTH_DIR / f"ls120_{sid}.jpg", pixscale=0.5, size_px=240
                )
                if pd.notna(getattr(r, "tileid_euclid", np.nan)):
                    tid = str(int(r.tileid_euclid))
                    if tid in mosaics and "VIS" in mosaics[tid]:
                        binfo = mosaics[tid]["VIS"]
                        fetch_euclid_band_cutout(
                            binfo["file_path"],
                            binfo["file_name"],
                            r.ra,
                            r.dec,
                            10.0,
                            QA_NORTH_DIR / f"euclid_{sid}_VIS.fits",
                        )
                return sid

            with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
                list(pool.map(_dl_north, gs.itertuples(index=False)))
            fig5_meta = make_fig05_north_mosaic(gs)
        else:
            fig5_meta = None
    else:
        fig5_meta = None

    # 6. Build quantitative spectroscopic ground-truth summary table
    summary_rows = []
    for sub_name, sub_mask in [
        ("euclid_north_all_352deg2", pd.Series(True, index=df.index)),
        ("euclid_x_desi_296deg2", df["in_desi_dr1"].fillna(False)),
        ("triple_euclid_desi_sdss_98deg2", df["is_triple_overlap"].fillna(False)),
    ]:
        for stage_name, st_mask in [
            ("gaia_l012_bright", pd.Series(True, index=df.index)),
            ("euclid_mer_matched", df["euclid_has_match"].fillna(False)),
            ("euclid_option_e", df["pass_option_e"].fillna(False)),
            ("euclid_option_e_core_e018", df["pass_option_e_core"].fillna(False)),
        ]:
            s = df[sub_mask & st_mask]
            sp = s["spec_class_best"]
            z = s["spec_z_best"]
            summary_rows.append(
                {
                    "region": sub_name,
                    "selection_stage": stage_name,
                    "n_total": int(len(s)),
                    "n_spec_matched": int(sp.notna().sum()),
                    "n_spec_galaxy_z_ge_001": int(((sp == "GALAXY") & (z >= 0.01)).sum()),
                    "n_spec_galaxy_lowz": int(((sp == "GALAXY") & (z > 0.0005) & (z < 0.01)).sum()),
                    "n_spec_star": int((sp == "STAR").sum()),
                    "n_spec_qso": int((sp == "QSO").sum()),
                    "n_l4_unvetoed": int(s["l4_pass"].sum()),
                    "median_spec_z_gal": float(z[sp == "GALAXY"].median())
                    if (sp == "GALAXY").any()
                    else np.nan,
                }
            )
    sum_df = pd.DataFrame(summary_rows)
    sum_csv = rec_dir / "s05c_euclid_north_spec_audit_summary.csv"
    sum_df.to_csv(sum_csv, index=False)

    ec_csv = rec_dir / "s05c_euclid_north_option_e_core_candidates.csv"
    ec_cols = [
        c
        for c in (
            "source_id",
            "ra",
            "dec",
            "g_mag_v35",
            "bp_rp",
            "s05c_tier",
            "s05c_reason",
            "is_lonely_strict_north",
            "in_desi_dr1",
            "in_sdss_dr18",
            "is_triple_overlap",
            "euclid_mumax_minus_mag",
            "euclid_sersic_re_arcsec",
            "euclid_ellipticity",
            "euclid_disp_sig",
            "spec_source_best",
            "spec_class_best",
            "spec_z_best",
            "simbad_otype",
            "n_transits",
            "pm_m3_mas_yr",
            "pm_m3_sig_inflated",
            "harm2_amp_mas",
            "nearest_massive_name",
            "nearest_massive_sep_rvir",
        )
        if c in ec_df.columns
    ]
    ec_df[ec_cols].to_csv(ec_csv, index=False)
    df.to_parquet(NORTH_DIR / "s05c_euclid_north_bright_v1.parquet", index=False)

    fig4_meta = make_fig04_north_audit(df)
    logger.info("Euclid-North Spectroscopic Audit Summary:\n%s", sum_df.to_string(index=False))
    if not ec_df.empty:
        logger.info(
            "Euclid-North Option E_core Tier Breakdown: %s",
            ec_df["s05c_tier"].value_counts().to_dict(),
        )
    outputs = [sum_csv, ec_csv, Path(str(fig4_meta["png_path"]))]
    if fig5_meta is not None:
        outputs.append(Path(str(fig5_meta["png_path"])))
    record_outputs(outputs=outputs, inputs=[cfg_path])
    check_storage_budget(max_gb=30.0)


if __name__ == "__main__":
    main()
