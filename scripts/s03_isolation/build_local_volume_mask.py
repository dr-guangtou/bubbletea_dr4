"""Stage 3: Local-volume massive-galaxy isolation census (D <= 30 Mpc) & HEALPix lonely-sky mask.

Combines:
1. HECATE (Kovlakas et al. 2021; VizieR J/MNRAS/506/1896/hecate, D <= 32 Mpc),
2. Kourkchi & Tully (2017) all-sky local groups and galaxies (V_LS < 3500 km/s),
3. Harris (2010) Milky Way globular clusters (VizieR VII/202/catalog),
4. Local Group dwarf galaxies, LMC/SMC, Galactic plane (|b| < 25 deg), and Virgo/Fornax/Cen A,
5. Exact Legacy Survey DR10.1 footprint MOC from LSDB HATS.

Outputs:
- ``~/data/gaia/storage/isolation/s03_massive_galaxies_d30mpc_v1.parquet``
- ``~/data/gaia/storage/isolation/s03_lonely_sky_mask_order8_v1.parquet``
- ``records/s03_isolation/s03_sky_mask_budget.csv``
- ``records/s03_isolation/s03_verification_hosts.csv``
- ``records/s03_isolation/s03_massive_halo_census_summary.csv``
- ``figures/s03_isolation/fig01_lonely_sky_mollweide.png``
- ``figures/s03_isolation/fig02_isolation_sensitivity_and_census.png``
"""

from __future__ import annotations

import logging
import math
from pathlib import Path
from typing import Any

import cdshealpix.nested as hp_nested
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from astropy import units as u
from astropy.coordinates import SkyCoord

from bubbletea_dr4.access import check_storage_budget, open_lsdb_with_retry
from bubbletea_dr4.config import CONFIG_DIR, FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.isolation import (
    MASK_BIT_GALACTIC_PLANE,
    MASK_BIT_GALAXY_HALOS,
    MASK_BIT_KT_GROUPS,
    MASK_BIT_LOCAL_GROUP,
    MASK_BIT_MAGELLANIC,
    MASK_BIT_MW_GCS,
    MASK_BIT_NEARBY_CLUSTERS,
    fetch_vizier_cfa_tsv,
    load_kourkchi_tully_2017,
    mark_cones_on_healpix,
    stellar_mass_to_halo_r200_kpc,
)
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

ISOLATION_STORAGE_DIR = STORAGE_DIR / "isolation"
RAW_STORAGE_DIR = STORAGE_DIR / "raw"
KT2017_LOCAL_DIR = (
    Path.home()
    / "Dropbox"
    / "work"
    / "data"
    / "bubbletea"
    / "environment_reference"
    / "kourkchi2017"
)
FULL_SKY_DEG2 = 4.0 * math.pi * (180.0 / math.pi) ** 2


def fetch_or_load_raw_catalogs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load HECATE (D<=32 Mpc), Harris MW GCs, and local Kourkchi & Tully (2017) tables."""
    RAW_STORAGE_DIR.mkdir(parents=True, exist_ok=True)
    hecate_pq = RAW_STORAGE_DIR / "hecate_v1_1_d32mpc.parquet"
    harris_pq = RAW_STORAGE_DIR / "harris_2010_mw_gcs.parquet"

    if hecate_pq.exists():
        logger.info("Loading cached HECATE D<=32 Mpc from %s", hecate_pq)
        hecate = pd.read_parquet(hecate_pq)
    else:
        logger.info("Downloading HECATE (J/MNRAS/506/1896/hecate, D<=32 Mpc) via VizieR CfA...")
        hecate = fetch_vizier_cfa_tsv(
            source="J/MNRAS/506/1896/hecate",
            out_cols="PGC,HyperLEDA,NED,RAJ2000,DEJ2000,D,logLK,logMtot,logMGSW,Kmag,MajAxis",
            extra_params={"D": "<=32"},
            timeout_sec=120,
        )
        hecate.to_parquet(hecate_pq, index=False)
        logger.info("Saved %d HECATE D<=32 Mpc rows to %s", len(hecate), hecate_pq)

    if harris_pq.exists():
        logger.info("Loading cached Harris (2010) MW GCs from %s", harris_pq)
        harris = pd.read_parquet(harris_pq)
    else:
        logger.info("Downloading Harris (2010) MW GCs (VII/202/catalog) via VizieR CfA...")
        harris = fetch_vizier_cfa_tsv(
            source="VII/202/catalog",
            out_cols="ID,_RAJ2000,_DEJ2000,Rsun,Vt",
            timeout_sec=60,
        )
        harris.to_parquet(harris_pq, index=False)
        logger.info("Saved %d Harris MW GCs to %s", len(harris), harris_pq)

    kt_groups, kt_galaxies = load_kourkchi_tully_2017(KT2017_LOCAL_DIR)
    logger.info(
        "Loaded Kourkchi & Tully (2017): %d groups, %d galaxies",
        len(kt_groups),
        len(kt_galaxies),
    )
    return hecate, harris, kt_groups, kt_galaxies


def build_unified_massive_galaxies(
    hecate: pd.DataFrame,
    kt_galaxies: pd.DataFrame,
    cfg: dict[str, Any],
) -> pd.DataFrame:
    """Merge HECATE and Kourkchi & Tully (2017) into a deduplicated massive-galaxy census."""
    iso_cfg = cfg["isolation"]
    d_max = float(iso_cfg["buffer_distance_mpc"])
    log_m_thresh = math.log10(
        float(iso_cfg["mw_stellar_mass_msun"]) * float(iso_cfg["mass_fraction_threshold"])
    )
    log_lk_thresh = math.log10(
        float(iso_cfg["mw_ks_lum_lsun"]) * float(iso_cfg["mass_fraction_threshold"])
    )
    ml_k = float(iso_cfg["ks_mass_to_light_fallback"])
    h0 = float(cfg["cosmology"]["h0_km_s_mpc"])

    # 1. Clean HECATE galaxies within D <= buffer_distance_mpc
    h = pd.DataFrame(
        {
            "pgc": pd.to_numeric(hecate["PGC"], errors="coerce"),
            "name": hecate["NED"]
            .replace("", np.nan)
            .fillna(hecate["HyperLEDA"])
            .fillna("")
            .astype(str)
            .str.strip(),
            "ra_deg": pd.to_numeric(hecate["RAJ2000"], errors="coerce"),
            "dec_deg": pd.to_numeric(hecate["DEJ2000"], errors="coerce"),
            "dist_mpc": pd.to_numeric(hecate["D"], errors="coerce"),
            "log_lk": pd.to_numeric(hecate["logLK"], errors="coerce"),
            "log_mstar_direct": pd.to_numeric(hecate["logMtot"], errors="coerce").fillna(
                pd.to_numeric(hecate["logMGSW"], errors="coerce")
            ),
            "source_cat": "hecate",
        }
    )
    h["log_mstar_est"] = h["log_mstar_direct"].fillna(h["log_lk"] + math.log10(ml_k))
    h = h[
        h["ra_deg"].notna()
        & h["dec_deg"].notna()
        & h["dist_mpc"].between(0.05, d_max)
        & ((h["log_mstar_est"] >= log_m_thresh) | (h["log_lk"] >= log_lk_thresh))
    ].copy()

    # 2. Clean Kourkchi & Tully (2017) galaxies within D <= buffer_distance_mpc
    k = pd.DataFrame(
        {
            "pgc": pd.to_numeric(kt_galaxies["pgc"], errors="coerce"),
            "name": kt_galaxies["name"].astype(str).str.strip(),
            "ra_deg": pd.to_numeric(kt_galaxies["ra_deg"], errors="coerce"),
            "dec_deg": pd.to_numeric(kt_galaxies["dec_deg"], errors="coerce"),
            "dist_mpc": pd.to_numeric(kt_galaxies["dist_best_mpc"], errors="coerce"),
            "log_lk": pd.to_numeric(kt_galaxies["log_lk"], errors="coerce"),
            "log_mstar_direct": np.nan,
            "source_cat": "kt2017",
        }
    )
    k["log_mstar_est"] = k["log_lk"] + math.log10(ml_k)
    k = k[
        k["ra_deg"].notna()
        & k["dec_deg"].notna()
        & k["dist_mpc"].between(0.05, d_max)
        & ((k["log_mstar_est"] >= log_m_thresh) | (k["log_lk"] >= log_lk_thresh))
    ].copy()

    # 3. Merge by PGC first, then positional deduplication within 60 arcsec
    hecate_pgcs = set(h["pgc"].dropna().astype(int).tolist())
    k_new = k[~k["pgc"].isin(hecate_pgcs)].copy()

    if not h.empty and not k_new.empty:
        c_h = SkyCoord(h["ra_deg"].to_numpy() * u.deg, h["dec_deg"].to_numpy() * u.deg)
        c_k = SkyCoord(k_new["ra_deg"].to_numpy() * u.deg, k_new["dec_deg"].to_numpy() * u.deg)
        _, sep2d, _ = c_k.match_to_catalog_sky(c_h)
        k_new = k_new[sep2d.arcsec > 60.0].copy()

    # Update HECATE entries with missing log_lk using KT2017 when PGC matches
    kt_lk_map = k.dropna(subset=["pgc", "log_lk"]).set_index("pgc")["log_lk"].to_dict()
    h["log_lk"] = h["log_lk"].fillna(h["pgc"].map(kt_lk_map))
    h["log_mstar_est"] = h["log_mstar_direct"].fillna(h["log_lk"] + math.log10(ml_k))

    merged = pd.concat([h, k_new], ignore_index=True)
    # Compute SHMR M_200 and R_200 (kpc)
    log_m200, r200_kpc = stellar_mass_to_halo_r200_kpc(
        merged["log_mstar_est"].to_numpy(dtype=np.float64),
        h0_km_s_mpc=h0,
    )
    merged["log_m200"] = log_m200
    merged["r200_kpc"] = r200_kpc

    r_min = float(iso_cfg["min_exclusion_kpc"])
    r_cap = float(iso_cfg["max_angular_radius_deg"])
    merged["r_excl_1rvir_kpc"] = np.maximum(r_min, merged["r200_kpc"])
    merged["r_excl_1p5rvir_kpc"] = np.maximum(r_min, 1.5 * merged["r200_kpc"])
    merged["theta_excl_1rvir_deg"] = np.minimum(
        r_cap, np.degrees(np.arctan(merged["r_excl_1rvir_kpc"] / (merged["dist_mpc"] * 1000.0)))
    )
    merged["theta_excl_1p5rvir_deg"] = np.minimum(
        r_cap, np.degrees(np.arctan(merged["r_excl_1p5rvir_kpc"] / (merged["dist_mpc"] * 1000.0)))
    )

    merged = merged.sort_values(["dist_mpc", "log_mstar_est"], ascending=[True, False]).reset_index(
        drop=True
    )
    logger.info(
        "Unified massive galaxy census (D <= %.0f Mpc, M* or L_Ks >= 0.1 MW): %d total "
        "(hecate=%d, kt2017_added=%d)",
        d_max,
        len(merged),
        int((merged["source_cat"] == "hecate").sum()),
        int((merged["source_cat"] == "kt2017").sum()),
    )
    return merged


def evaluate_legacy_moc_on_healpix(order: int) -> tuple[np.ndarray, float]:
    """Evaluate exact Legacy Survey DR10.1 MOC membership for every nested HEALPix pixel."""
    cat = open_lsdb_with_retry("legacysurvey_dr10_1")
    moc = cat.hc_structure.moc
    n_pix = 12 * (4**order)
    ipix = np.arange(n_pix, dtype=np.int64)
    lon, lat = hp_nested.healpix_to_lonlat(ipix, depth=order)
    in_legacy = moc.contains_lonlat(lon, lat)
    return np.asarray(in_legacy, dtype=bool), float(moc.sky_fraction * FULL_SKY_DEG2)


def build_base_foreground_and_cluster_mask(
    order: int,
    harris: pd.DataFrame,
    cfg: dict[str, Any],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Construct static foreground + cluster HEALPix mask bits and pixel coordinates."""
    n_pix = 12 * (4**order)
    ipix = np.arange(n_pix, dtype=np.int64)
    lon, lat = hp_nested.healpix_to_lonlat(ipix, depth=order)
    ra_deg = lon.to_value(u.deg)
    dec_deg = lat.to_value(u.deg)
    gal = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs").galactic
    l_deg = gal.l.deg
    b_deg = gal.b.deg

    bits = np.zeros(n_pix, dtype=np.uint16)

    # Bit 0: Galactic plane |b| < 25 deg
    b_cut = float(cfg["foreground_masks"]["galactic_plane_abs_b_deg"])
    bits[np.abs(b_deg) < b_cut] |= MASK_BIT_GALACTIC_PLANE

    # Bit 1: LMC & SMC
    fg = cfg["foreground_masks"]
    mark_cones_on_healpix(
        bits,
        MASK_BIT_MAGELLANIC,
        np.array([fg["lmc"]["ra_deg"], fg["smc"]["ra_deg"]]),
        np.array([fg["lmc"]["dec_deg"], fg["smc"]["dec_deg"]]),
        np.array([fg["lmc"]["radius_deg"], fg["smc"]["radius_deg"]]),
        order=order,
    )

    # Bit 2: Harris (2010) MW globular clusters
    giant_ids = set(fg["mw_gc_giant_ids"])
    gc_ra = pd.to_numeric(harris["_RAJ2000"], errors="coerce").to_numpy()
    gc_dec = pd.to_numeric(harris["_DEJ2000"], errors="coerce").to_numpy()
    gc_rad = np.where(
        harris["ID"].isin(giant_ids),
        float(fg["mw_gc_giant_radius_deg"]),
        float(fg["mw_gc_default_radius_deg"]),
    )
    mark_cones_on_healpix(bits, MASK_BIT_MW_GCS, gc_ra, gc_dec, gc_rad, order=order)

    # Bit 3: Local Group dwarfs (M31, M33, and LG satellites)
    lg = cfg["local_group_dwarfs"]
    mark_cones_on_healpix(
        bits,
        MASK_BIT_LOCAL_GROUP,
        np.array([d["ra_deg"] for d in lg]),
        np.array([d["dec_deg"] for d in lg]),
        np.array([d["radius_deg"] for d in lg]),
        order=order,
    )

    # Bit 4: Famous nearby clusters (Virgo, Fornax, Cen A)
    cl = cfg["cluster_masks"]
    mark_cones_on_healpix(
        bits,
        MASK_BIT_NEARBY_CLUSTERS,
        np.array([v["ra_deg"] for v in cl.values()]),
        np.array([v["dec_deg"] for v in cl.values()]),
        np.array([v["radius_deg"] for v in cl.values()]),
        order=order,
    )

    return bits, ra_deg, dec_deg, l_deg, b_deg


def verify_famous_hosts(
    massive_gal: pd.DataFrame,
    mask_primary: np.ndarray,
    order: int,
    cfg: dict[str, Any],
) -> pd.DataFrame:
    """Confirm recovery and exclusion properties for 15 benchmark nearby massive galaxies."""
    c_cat = SkyCoord(
        massive_gal["ra_deg"].to_numpy() * u.deg, massive_gal["dec_deg"].to_numpy() * u.deg
    )
    rows: list[dict[str, Any]] = []
    for vh in cfg["verification_hosts"]:
        c_h = SkyCoord(float(vh["ra_deg"]) * u.deg, float(vh["dec_deg"]) * u.deg)
        sep = c_h.separation(c_cat).arcmin
        idx = int(np.argmin(sep))
        best = massive_gal.iloc[idx]
        ipix = int(np.asarray(hp_nested.lonlat_to_healpix(c_h.ra, c_h.dec, depth=order)).ravel()[0])
        rows.append(
            {
                "benchmark_host": vh["name"],
                "matched_catalog_name": best["name"],
                "source_cat": best["source_cat"],
                "match_sep_arcmin": float(sep[idx]),
                "recovered_within_5arcmin": bool(sep[idx] <= 5.0),
                "dist_mpc": float(best["dist_mpc"]),
                "log_mstar_est": float(best["log_mstar_est"]),
                "r200_kpc": float(best["r200_kpc"]),
                "theta_excl_1rvir_deg": float(best["theta_excl_1rvir_deg"]),
                "center_pixel_masked": bool(mask_primary[ipix] != 0),
            }
        )
    return pd.DataFrame(rows)


def make_fig01_mollweide(
    l_deg: np.ndarray,
    b_deg: np.ndarray,
    in_legacy: np.ndarray,
    mask_primary: np.ndarray,
    massive_gal: pd.DataFrame,
    unmasked_legacy_deg2: float,
) -> dict[str, object]:
    """Generate Fig 1: All-sky Galactic Mollweide map of the Stage 3 lonely-sky search region."""
    use_paper_style(dpi=300)
    fig = plt.figure(figsize=(AA_DOUBLE_COL_IN, 4.15))
    ax = fig.add_subplot(111, projection="mollweide")
    plt.subplots_adjust(left=0.05, right=0.97, top=0.84, bottom=0.08)

    # Render an anti-aliased Mollweide raster on a 720x360 Galactic grid via exact HEALPix lookup
    n_lon, n_lat = 720, 360
    lon_edges = np.linspace(-np.pi, np.pi, n_lon + 1)
    lat_edges = np.linspace(-0.5 * np.pi, 0.5 * np.pi, n_lat + 1)
    lon_c = 0.5 * (lon_edges[:-1] + lon_edges[1:])
    lat_c = 0.5 * (lat_edges[:-1] + lat_edges[1:])
    ll, bb = np.meshgrid(lon_c, lat_c)
    # Astronomical convention: Galactic longitude increases to the left (-lon_rad)
    l_grid_deg = np.mod(-np.degrees(ll), 360.0)
    b_grid_deg = np.degrees(bb)
    sc_grid = SkyCoord(
        l=l_grid_deg.ravel() * u.deg, b=b_grid_deg.ravel() * u.deg, frame="galactic"
    ).icrs
    ipix_grid = hp_nested.lonlat_to_healpix(sc_grid.ra, sc_grid.dec, depth=8)

    # Classify each sky pixel into clean mutually exclusive categories for crisp visual legend:
    # 0 = outside Legacy DR10.1 (light grey)
    # 1 = Galactic plane / LMC / SMC (slate grey)
    # 2 = Virgo / Fornax / Cen A / LG / MW GCs (soft ochre)
    # 3 = Massive galaxy halos & KT groups (D <= 30 Mpc) inside Legacy (magenta)
    # 4 = Unmasked lonely sky inside Legacy DR10.1 (deep teal!)
    mb = mask_primary[ipix_grid].reshape(n_lat, n_lon)
    leg = in_legacy[ipix_grid].reshape(n_lat, n_lon)

    cat_img = np.zeros((n_lat, n_lon), dtype=np.int8)
    is_fg = (mb & (MASK_BIT_GALACTIC_PLANE | MASK_BIT_MAGELLANIC)) != 0
    is_cl = (mb & (MASK_BIT_NEARBY_CLUSTERS | MASK_BIT_LOCAL_GROUP | MASK_BIT_MW_GCS)) != 0
    is_halo = (mb & (MASK_BIT_GALAXY_HALOS | MASK_BIT_KT_GROUPS)) != 0

    cat_img[leg & (mb == 0)] = 4
    cat_img[leg & is_halo] = 3
    cat_img[is_cl] = 2
    cat_img[is_fg] = 1

    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    cmap = ListedColormap(["#ededed", "#bfc5cc", "#e8c468", "#cc6677", "#1b7873"])
    ax.pcolormesh(
        lon_edges,
        lat_edges,
        cat_img,
        cmap=cmap,
        vmin=-0.5,
        vmax=4.5,
        shading="flat",
        rasterized=True,
    )

    # Overlay D <= 18 Mpc massive galaxies as subtle white-edged dots
    near18 = massive_gal[massive_gal["dist_mpc"] <= 18.0]
    g_near = SkyCoord(
        ra=near18["ra_deg"].to_numpy() * u.deg, dec=near18["dec_deg"].to_numpy() * u.deg
    ).galactic
    l_rad = np.radians(np.where(g_near.l.deg > 180.0, g_near.l.deg - 360.0, g_near.l.deg))
    ax.scatter(
        -l_rad,
        np.radians(g_near.b.deg),
        s=5.0,
        color="black",
        alpha=0.55,
        edgecolors="none",
        zorder=4,
        rasterized=True,
    )

    ax.grid(True, color="0.45", ls=":", lw=0.5, alpha=0.55)
    ax.set_xticklabels(
        [
            r"$150^\circ$",
            r"$120^\circ$",
            r"$90^\circ$",
            r"$60^\circ$",
            r"$30^\circ$",
            r"$0^\circ$",
            r"$330^\circ$",
            r"$300^\circ$",
            r"$270^\circ$",
            r"$240^\circ$",
            r"$210^\circ$",
        ],
        fontsize=9.0,
    )
    ax.tick_params(axis="y", labelsize=9.0)
    ax.set_xlabel(r"Galactic longitude $\ell$", fontsize=9.5)
    ax.set_ylabel(r"Galactic latitude $b$", fontsize=9.5)

    legend_handles = [
        Patch(
            facecolor="#1b7873",
            label=(
                rf"Unmasked lonely sky in Legacy DR10.1 "
                rf"({unmasked_legacy_deg2:,.0f} $\mathrm{{deg}}^2$)"
            ),
        ),
        Patch(facecolor="#cc6677", label=r"$D \le 30\,\mathrm{Mpc}$ massive halos \& groups"),
        Patch(facecolor="#e8c468", label=r"Virgo, Fornax, LG \& MW GCs"),
        Patch(facecolor="#bfc5cc", label=r"MW disk ($|b|<25^\circ$), LMC \& SMC"),
        Patch(facecolor="#ededed", edgecolor="0.7", label=r"Outside Legacy DR10.1 footprint"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.51, 0.99),
        ncol=2,
        fontsize=9.0,
        frameon=False,
        columnspacing=1.0,
        handlelength=1.2,
    )

    out_png = FIGURES_DIR / "s03_isolation" / "fig01_lonely_sky_mollweide.png"
    return save_png(fig, out_png, dpi=300)


def make_fig02_sensitivity_and_census(
    massive_gal: pd.DataFrame,
    budget_df: pd.DataFrame,
    isolated_density_mid: float,
) -> dict[str, object]:
    """Generate Fig 2: Local-volume massive galaxy census and unmasked area sensitivity."""
    use_paper_style(dpi=300)
    fig, axes = plt.subplots(1, 2, figsize=(AA_DOUBLE_COL_IN, 3.45))
    plt.subplots_adjust(wspace=0.38, top=0.86, bottom=0.19)

    # Panel (a): Cumulative count of massive galaxies vs distance (split by catalog origin)
    ax = axes[0]
    d_grid = np.linspace(0.5, 30.0, 120)
    c_all = [int((massive_gal["dist_mpc"] <= d).sum()) for d in d_grid]
    c_hec = [
        int(((massive_gal["dist_mpc"] <= d) & (massive_gal["source_cat"] == "hecate")).sum())
        for d in d_grid
    ]
    ax.plot(d_grid, c_all, color=PALETTE["vermilion"], lw=1.8, label="Unified (HECATE + KT17)")
    ax.plot(d_grid, c_hec, color=PALETTE["blue"], lw=1.4, ls="--", label="HECATE alone")
    ax.axvline(18.0, color="black", ls=":", lw=1.0)
    n18 = int((massive_gal["dist_mpc"] <= 18.0).sum())
    ax.text(
        17.3,
        0.58 * max(c_all),
        r"$D=18\,\mathrm{Mpc}$" + "\n" + rf"($N={n18}$)",
        ha="right",
        fontsize=9.0,
    )
    ax.set_xlim(0, 30.5)
    ax.set_ylim(0, 1.12 * max(c_all))
    ax.set_xlabel(r"Distance $D$ (Mpc)")
    ax.set_ylabel(r"Cumulative massive galaxies ($\ge 0.1\,\mathrm{MW}$)")
    ax.legend(
        loc="upper left",
        fontsize=9.0,
        frameon=True,
        facecolor="white",
        framealpha=0.88,
        edgecolor="none",
    )
    add_panel_label(ax, "(a)", loc="lower right")

    # Panel (b): Unmasked Legacy DR10.1 lonely-sky area across sensitivity variants
    ax = axes[1]
    sens = budget_df[budget_df["row_type"] == "sensitivity"].copy()
    x = np.arange(len(sens))
    areas = sens["legacy_area_deg2"].to_numpy(dtype=float)
    bar_colors = [
        PALETTE["blue"],
        PALETTE["teal"],
        PALETTE["vermilion"],
        PALETTE["magenta"],
    ][: len(sens)]
    bars = ax.bar(x, areas, width=0.58, color=bar_colors, alpha=0.90)
    for bar, a_val in zip(bars, areas, strict=True):
        ax.text(
            bar.get_x() + bar.get_width() / 2.0,
            a_val + 250.0,
            rf"{a_val:,.0f}",
            ha="center",
            va="bottom",
            fontsize=9.0,
        )
    ax.set_xticks(x)
    ax.set_xticklabels(sens["short_label"].tolist(), fontsize=9.0)
    ax.set_ylim(0, 1.22 * max(areas))
    ax.set_ylabel(r"Unmasked Legacy DR10.1 ($\mathrm{deg}^2$)")

    # Secondary y-axis: forecast raw Option D candidates (x10^3) using Stage 2B outer density
    def _area_to_kcand(area: np.ndarray) -> np.ndarray:
        return area * isolated_density_mid / 1000.0

    def _kcand_to_area(kc: np.ndarray) -> np.ndarray:
        return kc * 1000.0 / isolated_density_mid

    sec_y = ax.secondary_yaxis("right", functions=(_area_to_kcand, _kcand_to_area))
    sec_y.set_ylabel(r"Opt. D pre-veto ($10^3$ cand.)", fontsize=9.0)
    sec_y.tick_params(labelsize=9.0)
    add_panel_label(ax, "(b)", loc="upper right")

    out_png = FIGURES_DIR / "s03_isolation" / "fig02_isolation_sensitivity_and_census.png"
    return save_png(fig, out_png, dpi=300)


def main() -> None:
    cfg_path = CONFIG_DIR / "runs" / "s03_isolation" / "s03_v1.yaml"
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    check_storage_budget(max_gb=float(cfg["storage_cap_gb"]))

    order = int(cfg["healpix"]["order"])
    n_pix = 12 * (4**order)
    pix_area_deg2 = FULL_SKY_DEG2 / n_pix

    hecate, harris, kt_groups, kt_galaxies = fetch_or_load_raw_catalogs()
    massive_gal = build_unified_massive_galaxies(hecate, kt_galaxies, cfg)

    # Filter Kourkchi & Tully massive groups within D <= buffer_distance_mpc
    d_buf = float(cfg["isolation"]["buffer_distance_mpc"])
    kt_g_dist = pd.to_numeric(kt_groups["dist_mpc"], errors="coerce")
    kt_g_vls = pd.to_numeric(kt_groups["vls"], errors="coerce")
    kt_groups["dist_best_mpc"] = kt_g_dist.fillna(
        pd.Series(np.where(kt_g_vls > 150.0, kt_g_vls / 70.0, np.nan), index=kt_groups.index)
    )
    kt_groups["log_mk_num"] = pd.to_numeric(kt_groups["log_mk"], errors="coerce")
    kt_groups["r2t_kpc"] = pd.to_numeric(kt_groups["r2t_mpc"], errors="coerce") * 1000.0
    kt_massive_grp = kt_groups[
        kt_groups["dist_best_mpc"].between(0.2, d_buf)
        & (kt_groups["log_mk_num"] >= float(cfg["isolation"]["kt2017_group_log_mk_min"]))
    ].copy()
    r_min = float(cfg["isolation"]["min_exclusion_kpc"])
    r_cap = float(cfg["isolation"]["max_angular_radius_deg"])
    kt_massive_grp["r_excl_kpc"] = np.maximum(r_min, kt_massive_grp["r2t_kpc"].fillna(r_min))
    kt_massive_grp["theta_excl_deg"] = np.minimum(
        r_cap,
        np.degrees(
            np.arctan(kt_massive_grp["r_excl_kpc"] / (kt_massive_grp["dist_best_mpc"] * 1000.0))
        ),
    )
    logger.info(
        "Kourkchi & Tully massive groups (D <= %.0f Mpc, log M_K >= %.1f): %d",
        d_buf,
        float(cfg["isolation"]["kt2017_group_log_mk_min"]),
        len(kt_massive_grp),
    )

    # Build Legacy DR10.1 footprint mask on HEALPix order 8
    in_legacy, moc_exact_deg2 = evaluate_legacy_moc_on_healpix(order=order)
    logger.info(
        "Legacy DR10.1 MOC: exact=%.1f deg^2, HEALPix order-%d=%.1f deg^2 (%d pixels)",
        moc_exact_deg2,
        order,
        float(in_legacy.sum()) * pix_area_deg2,
        int(in_legacy.sum()),
    )

    # Static foreground + cluster bits
    base_bits, ra_deg, dec_deg, l_deg, b_deg = build_base_foreground_and_cluster_mask(
        order=order, harris=harris, cfg=cfg
    )

    # Helper to construct full mask for any (d_max, rvir_mult)
    def _build_variant(d_lim: float, rvir_col: str, include_kt_grp: bool = True) -> np.ndarray:
        bits = base_bits.copy()
        sub_g = massive_gal[massive_gal["dist_mpc"] <= d_lim]
        mark_cones_on_healpix(
            bits,
            MASK_BIT_GALAXY_HALOS,
            sub_g["ra_deg"].to_numpy(),
            sub_g["dec_deg"].to_numpy(),
            sub_g[rvir_col].to_numpy(),
            order=order,
        )
        if include_kt_grp:
            sub_k = kt_massive_grp[kt_massive_grp["dist_best_mpc"] <= d_lim]
            mark_cones_on_healpix(
                bits,
                MASK_BIT_KT_GROUPS,
                sub_k["ra_deg"].to_numpy(),
                sub_k["dec_deg"].to_numpy(),
                sub_k["theta_excl_deg"].to_numpy(),
                order=order,
            )
        return bits

    mask_d18_1r = _build_variant(18.0, "theta_excl_1rvir_deg")
    mask_d25_1r = _build_variant(25.0, "theta_excl_1rvir_deg")
    mask_d30_1r = _build_variant(30.0, "theta_excl_1rvir_deg")
    mask_d30_1p5r = _build_variant(30.0, "theta_excl_1p5rvir_deg")

    # Load Stage 2B measured isolated outer-ring Option D density (Cen A & M104) for forecast
    s2_ctrl = pd.read_csv(RECORDS_DIR / "s02_selector" / "s02_host_controls_summary.csv")
    iso_hosts = s2_ctrl[s2_ctrl["host_id"].isin(["cen_a", "m104"])]
    dens_lo = float(iso_hosts["option_d_bg_density_deg2"].min())
    dens_hi = float(iso_hosts["option_d_bg_density_deg2"].max())
    dens_mid = 0.5 * (dens_lo + dens_hi)

    # Sequential sky-area budget table
    budget_rows: list[dict[str, Any]] = []
    cum_steps = [
        ("all_sky", "Full sky (4 pi sr)", 0),
        ("after_mw_disk", "After MW disk (|b| >= 25 deg)", MASK_BIT_GALACTIC_PLANE),
        (
            "after_magellanic",
            "After LMC (15 deg) & SMC (10 deg)",
            MASK_BIT_GALACTIC_PLANE | MASK_BIT_MAGELLANIC,
        ),
        (
            "after_mw_gcs",
            "After 147 Harris MW GCs",
            MASK_BIT_GALACTIC_PLANE | MASK_BIT_MAGELLANIC | MASK_BIT_MW_GCS,
        ),
        (
            "after_local_group",
            "After M31, M33 & LG dwarfs",
            MASK_BIT_GALACTIC_PLANE | MASK_BIT_MAGELLANIC | MASK_BIT_MW_GCS | MASK_BIT_LOCAL_GROUP,
        ),
        (
            "after_clusters",
            "After Virgo, Fornax & Cen A",
            MASK_BIT_GALACTIC_PLANE
            | MASK_BIT_MAGELLANIC
            | MASK_BIT_MW_GCS
            | MASK_BIT_LOCAL_GROUP
            | MASK_BIT_NEARBY_CLUSTERS,
        ),
        (
            "after_gal_halos_d30",
            "After D <= 30 Mpc massive halos (1 R_vir)",
            MASK_BIT_GALACTIC_PLANE
            | MASK_BIT_MAGELLANIC
            | MASK_BIT_MW_GCS
            | MASK_BIT_LOCAL_GROUP
            | MASK_BIT_NEARBY_CLUSTERS
            | MASK_BIT_GALAXY_HALOS,
        ),
        ("primary_d30_1rvir", "Primary lonely sky (+ KT17 groups)", 0xFFFF),
    ]
    for step_id, desc, bit_union in cum_steps:
        unmasked = (mask_d30_1r & bit_union) == 0 if bit_union != 0 else np.ones(n_pix, dtype=bool)
        all_area = float(unmasked.sum()) * pix_area_deg2
        leg_area = float((unmasked & in_legacy).sum()) * pix_area_deg2
        budget_rows.append(
            {
                "row_type": "sequential",
                "variant_id": step_id,
                "short_label": step_id,
                "description": desc,
                "all_sky_area_deg2": all_area,
                "all_sky_frac": all_area / FULL_SKY_DEG2,
                "legacy_area_deg2": leg_area,
                "legacy_frac_of_dr10_1": leg_area / (float(in_legacy.sum()) * pix_area_deg2),
                "forecast_opt_d_cand_low": leg_area * dens_lo,
                "forecast_opt_d_cand_high": leg_area * dens_hi,
            }
        )

    for var_id, short_lbl, desc, m_arr in [
        (
            "sens_d18_1rvir",
            "$D\\le 18$\n$1\\,R_{\\mathrm{vir}}$",
            "Buffer D <= 18 Mpc, 1.0 R_vir",
            mask_d18_1r,
        ),
        (
            "sens_d25_1rvir",
            "$D\\le 25$\n$1\\,R_{\\mathrm{vir}}$",
            "Buffer D <= 25 Mpc, 1.0 R_vir",
            mask_d25_1r,
        ),
        (
            "sens_d30_1rvir",
            "$D\\le 30$\n$1\\,R_{\\mathrm{vir}}$",
            "Primary: D <= 30 Mpc, 1.0 R_vir",
            mask_d30_1r,
        ),
        (
            "sens_d30_1p5rvir",
            "$D\\le 30$\n$1.5\\,R_{\\mathrm{vir}}$",
            "Strict: D <= 30 Mpc, 1.5 R_vir",
            mask_d30_1p5r,
        ),
    ]:
        unmasked = m_arr == 0
        all_area = float(unmasked.sum()) * pix_area_deg2
        leg_area = float((unmasked & in_legacy).sum()) * pix_area_deg2
        budget_rows.append(
            {
                "row_type": "sensitivity",
                "variant_id": var_id,
                "short_label": short_lbl,
                "description": desc,
                "all_sky_area_deg2": all_area,
                "all_sky_frac": all_area / FULL_SKY_DEG2,
                "legacy_area_deg2": leg_area,
                "legacy_frac_of_dr10_1": leg_area / (float(in_legacy.sum()) * pix_area_deg2),
                "forecast_opt_d_cand_low": leg_area * dens_lo,
                "forecast_opt_d_cand_high": leg_area * dens_hi,
            }
        )
    budget_df = pd.DataFrame(budget_rows)

    # Verify 15 benchmark nearby massive hosts
    verif_df = verify_famous_hosts(massive_gal, mask_d30_1r, order=order, cfg=cfg)

    # Census summary
    census_summary = pd.DataFrame(
        [
            {"metric": "hecate_raw_d32mpc", "value": len(hecate)},
            {"metric": "kt2017_galaxies_total", "value": len(kt_galaxies)},
            {"metric": "kt2017_massive_groups_d30mpc", "value": len(kt_massive_grp)},
            {"metric": "harris_mw_gcs", "value": len(harris)},
            {"metric": "unified_massive_galaxies_d30mpc", "value": len(massive_gal)},
            {
                "metric": "unified_massive_galaxies_d18mpc",
                "value": int((massive_gal["dist_mpc"] <= 18.0).sum()),
            },
            {
                "metric": "unified_from_hecate",
                "value": int((massive_gal["source_cat"] == "hecate").sum()),
            },
            {
                "metric": "unified_added_from_kt2017",
                "value": int((massive_gal["source_cat"] == "kt2017").sum()),
            },
            {"metric": "median_r200_kpc_d30mpc", "value": float(massive_gal["r200_kpc"].median())},
            {
                "metric": "median_theta_excl_deg_d18mpc",
                "value": float(
                    massive_gal[massive_gal["dist_mpc"] <= 18.0]["theta_excl_1rvir_deg"].median()
                ),
            },
            {
                "metric": "verification_hosts_recovered_of_15",
                "value": int(verif_df["recovered_within_5arcmin"].sum()),
            },
            {
                "metric": "verification_hosts_masked_of_15",
                "value": int(verif_df["center_pixel_masked"].sum()),
            },
        ]
    )

    # Save Parquet products
    ISOLATION_STORAGE_DIR.mkdir(parents=True, exist_ok=True)
    gal_out = ISOLATION_STORAGE_DIR / "s03_massive_galaxies_d30mpc_v1.parquet"
    massive_gal.to_parquet(gal_out, index=False)

    mask_out = ISOLATION_STORAGE_DIR / "s03_lonely_sky_mask_order8_v1.parquet"
    pd.DataFrame(
        {
            "ipix": np.arange(n_pix, dtype=np.int64),
            "ra_deg": ra_deg.astype(np.float32),
            "dec_deg": dec_deg.astype(np.float32),
            "l_deg": l_deg.astype(np.float32),
            "b_deg": b_deg.astype(np.float32),
            "in_legacy_dr10_1": in_legacy,
            "mask_bits_d18_1rvir": mask_d18_1r,
            "mask_bits_d25_1rvir": mask_d25_1r,
            "mask_bits_d30_1rvir": mask_d30_1r,
            "mask_bits_d30_1p5rvir": mask_d30_1p5r,
            "is_lonely_primary": (mask_d30_1r == 0) & in_legacy,
            "is_lonely_strict": (mask_d30_1p5r == 0) & in_legacy,
        }
    ).to_parquet(mask_out, index=False)

    # Save committed CSV records
    rec_dir = RECORDS_DIR / "s03_isolation"
    rec_dir.mkdir(parents=True, exist_ok=True)
    budget_csv = rec_dir / "s03_sky_mask_budget.csv"
    verif_csv = rec_dir / "s03_verification_hosts.csv"
    census_csv = rec_dir / "s03_massive_halo_census_summary.csv"
    budget_df.to_csv(budget_csv, index=False)
    verif_df.to_csv(verif_csv, index=False)
    census_summary.to_csv(census_csv, index=False)

    # Generate publication-grade figures
    prim_leg_deg2 = float(((mask_d30_1r == 0) & in_legacy).sum()) * pix_area_deg2
    m1 = make_fig01_mollweide(l_deg, b_deg, in_legacy, mask_d30_1r, massive_gal, prim_leg_deg2)
    m2 = make_fig02_sensitivity_and_census(massive_gal, budget_df, dens_mid)

    # G-stratified Stage 4 candidate-volume forecast from Stage 2B isolated outer rings
    s2_cands = pd.read_parquet(STORAGE_DIR / "controls" / "s02_host_controls_candidates_v1.parquet")
    outer_defs = [("cen_a", 60.0, 90.0, 3.8), ("m104", 100.0, 150.0, 9.6)]
    tot_outer_area = 0.0
    outer_subs: list[pd.DataFrame] = []
    for hid, rlo, rhi, d_mpc in outer_defs:
        kpd = d_mpc * 1000.0 * math.pi / 180.0
        tot_outer_area += math.pi * ((rhi / kpd) ** 2 - (rlo / kpd) ** 2)
        outer_subs.append(
            s2_cands[
                (s2_cands["host_id"] == hid)
                & (s2_cands["r_proj_kpc"] >= rlo)
                & (s2_cands["r_proj_kpc"] < rhi)
                & s2_cands["pass_option_d"]
            ]
        )
    outer_all = pd.concat(outer_subs, ignore_index=True)
    forecast_rows: list[dict[str, Any]] = []
    for g_lim in (19.0, 19.5, 20.0, 20.5, 21.0, 21.5):
        n_obs = int((outer_all["g_mag_v35"] <= g_lim).sum())
        dens = n_obs / tot_outer_area
        # 1-sigma Gehrels upper bound when n_obs == 0 is 1.841 / area
        dens_hi_1s = ((n_obs + 1.0) + math.sqrt(n_obs + 0.75)) / tot_outer_area
        forecast_rows.append(
            {
                "g_mag_max": g_lim,
                "outer_ring_area_deg2": tot_outer_area,
                "outer_ring_n_opt_d": n_obs,
                "isolated_density_deg2": dens,
                "isolated_density_1sigma_hi_deg2": dens_hi_1s,
                "pilot_300deg2_forecast": dens * 300.0,
                "full_lonely_14850deg2_forecast": dens * prim_leg_deg2,
                "full_lonely_1sigma_hi_forecast": dens_hi_1s * prim_leg_deg2,
            }
        )
    forecast_csv = rec_dir / "s03_stage4_volume_forecast.csv"
    pd.DataFrame(forecast_rows).to_csv(forecast_csv, index=False)

    record_outputs(
        outputs=[
            gal_out,
            mask_out,
            budget_csv,
            verif_csv,
            census_csv,
            forecast_csv,
            Path(str(m1["png_path"])),
            Path(str(m2["png_path"])),
        ],
        inputs=[cfg_path, RECORDS_DIR / "s02_selector" / "s02_host_controls_summary.csv"],
    )
    check_storage_budget(max_gb=float(cfg["storage_cap_gb"]))

    logger.info(
        "\n=== Stage 3 Sky Mask Budget ===\n%s",
        budget_df[
            [
                "variant_id",
                "all_sky_area_deg2",
                "legacy_area_deg2",
                "forecast_opt_d_cand_low",
                "forecast_opt_d_cand_high",
            ]
        ].to_string(index=False),
    )
    logger.info(
        "\n=== Stage 3 Benchmark Host Recovery (15 famous systems) ===\n%s",
        verif_df[
            [
                "benchmark_host",
                "matched_catalog_name",
                "dist_mpc",
                "log_mstar_est",
                "r200_kpc",
                "theta_excl_1rvir_deg",
                "recovered_within_5arcmin",
                "center_pixel_masked",
            ]
        ].to_string(index=False),
    )


if __name__ == "__main__":
    main()
