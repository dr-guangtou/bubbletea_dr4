"""Phase 7A: All-sky HEALPix order-6 Gaia DR4 stellar-density, M10 crowding, and dust mask.

Constructs a complete 49,152-pixel (HEALPix order-6 nested ICRS, 0.8393 deg^2/pixel) map
combining:
  1. Exact Gaia DR4 magnitude-stratified star counts (G <= 18.0, 20.0, 20.5, 21.0, 21.5, all)
     aggregated across all 192 order-2 tiles via authenticated ESA Gaia DR4 TAP
     (`gaia_healpix_index(6, source_id)` + 0.5-mag bins, checkpointed per tile).
  2. Pre-built GaiaUnlimited DR3 empirical crowding/completeness map (`allsky_M10_hpx7.hdf5`,
     Cantat-Gaudin et al. 2023, Zenodo 21444145), aggregated from order-7 to order-6 (`m10_min`,
     `m10_med`).
  3. Exact SF11 Galactic reddening (`0.86 * SFD98`) sampled from local SFD 4096x4096 NGP/SGP
     FITS maps at each order-6 pixel center and its 4 order-7 subpixel centers (`ebv_med`,
     `ebv_max`).
  4. Galactic coordinates `(l, b)` plus explicit crowding/cluster flags for the LMC, SMC, and
     147 Harris (2010) Milky Way globular clusters.

Calibrates empirical crowding knees against actual Stage 4B real-sky Gaia L0-L2 passer density
(`s04b_dr4_l012_passers_v1.parquet`) and outputs a transparent trade-off table across
(Sigma_star, E(B-V), |b|) combinations.

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07a_order6_gaia_density_dust_v1.parquet``
  - ``records/s07_allsky_census/s07a_density_dust_mask_tradeoff.csv``
  - ``figures/s07_allsky_census/fig01_s07a_gaia_density_and_dust_mask.png``
"""

from __future__ import annotations

import logging
import math
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import cdshealpix.nested as hp_nested
import h5py
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from bubbletea_dr4.access import ESAGaiaClient, check_storage_budget
from bubbletea_dr4.config import FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import add_panel_label, save_png, use_paper_style

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07a_density")

S07_DIR = STORAGE_DIR / "s07_allsky"
TILE_DIR = S07_DIR / "density_tiles_ord2"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
FIG_DIR = FIGURES_DIR / "s07_allsky_census"

SFD_DIR = Path("/Users/shuang/data/dust/sfd")
M10_H5 = STORAGE_DIR / "raw" / "gaiaunlimited_allsky_M10_hpx7.hdf5"
M10_URL = "https://zenodo.org/api/records/21444145/files/allsky_M10_hpx7.hdf5/content"
HARRIS_PQ = STORAGE_DIR / "raw" / "harris_2010_mw_gcs.parquet"

ORDER = 6
N_PIX_ORD6 = 12 * (4**ORDER)  # 49,152
FULL_SKY_DEG2 = 4.0 * math.pi * (180.0 / math.pi) ** 2
PIX_AREA_DEG2 = FULL_SKY_DEG2 / N_PIX_ORD6  # 0.8392936 deg^2


def fetch_one_order2_density_tile(ipix2: int) -> Path:
    """Query exact Gaia DR4 order-6 x 0.5-mag counts for one order-2 tile (256 order-6 pixels)."""
    out_pq = TILE_DIR / f"dr4_density_ord2_{ipix2:03d}.parquet"
    if out_pq.exists():
        return out_pq

    def _query_range(lo: int, hi: int, retries: int = 2) -> pd.DataFrame:
        adql = f"""
        SELECT gaia_healpix_index(6, source_id) AS ipix6,
               FLOOR(phot_g_mean_mag * 2.0) / 2.0 AS g_half,
               COUNT(*) AS n_src
        FROM gaiadr4.gaia_source
        WHERE source_id BETWEEN {lo} AND {hi}
          AND phot_g_mean_mag IS NOT NULL
        GROUP BY ipix6, g_half
        """
        client = ESAGaiaClient(timeout_sec=120)
        return client.query_sync(adql, max_retries=retries, dtype={"ipix6": np.int64})

    lo = ipix2 * (1 << 55)
    hi = (ipix2 + 1) * (1 << 55) - 1
    try:
        df = _query_range(lo, hi, retries=2)
    except Exception:  # noqa: BLE001
        # Dense Galactic-center tiles (>80M rows): split into 4 order-3 subtiles (or 16 order-4)
        logger.warning("Tile %03d hit sync timeout; splitting into 4 order-3 subtiles.", ipix2)
        parts = []
        for sub in range(4):
            ip3 = ipix2 * 4 + sub
            lo3, hi3 = ip3 * (1 << 53), (ip3 + 1) * (1 << 53) - 1
            try:
                parts.append(_query_range(lo3, hi3, retries=2))
            except Exception:  # noqa: BLE001
                for sub4 in range(4):
                    ip4 = ip3 * 4 + sub4
                    lo4, hi4 = ip4 * (1 << 51), (ip4 + 1) * (1 << 51) - 1
                    parts.append(_query_range(lo4, hi4, retries=3))
        df = pd.concat(parts, ignore_index=True)

    df["ipix6"] = pd.to_numeric(df["ipix6"], errors="coerce").astype(np.int64)
    df["g_half"] = pd.to_numeric(df["g_half"], errors="coerce").astype(np.float32)
    df["n_src"] = pd.to_numeric(df["n_src"], errors="coerce").astype(np.int64)
    df.to_parquet(out_pq, index=False)
    return out_pq


def build_allsky_dr4_order6_counts(max_workers: int = 4) -> pd.DataFrame:
    """Aggregate all 192 order-2 Gaia DR4 tiles into 49,152 order-6 magnitude-binned counts."""
    TILE_DIR.mkdir(parents=True, exist_ok=True)
    todo = [i for i in range(192) if not (TILE_DIR / f"dr4_density_ord2_{i:03d}.parquet").exists()]
    logger.info(
        "Gaia DR4 order-6 density tiles: %d cached, %d remaining to fetch (workers=%d).",
        192 - len(todo),
        len(todo),
        max_workers,
    )
    t0 = time.time()
    if todo:
        done = 0
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = {pool.submit(fetch_one_order2_density_tile, i): i for i in todo}
            for fut in as_completed(futs):
                ip2 = futs[fut]
                try:
                    fut.result()
                except Exception as exc:  # noqa: BLE001
                    logger.error("Tile %03d failed: %s", ip2, exc)
                    raise
                done += 1
                if done % 16 == 0 or done == len(todo):
                    elapsed = time.time() - t0
                    rate = done / max(elapsed, 1e-3)
                    eta_min = (len(todo) - done) / max(rate, 1e-6) / 60.0
                    logger.info(
                        "Fetched %d / %d order-2 tiles (%.1f min elapsed, ETA %.1f min).",
                        done,
                        len(todo),
                        elapsed / 60.0,
                        eta_min,
                    )

    # Combine all 192 tile parquets into exact 49,152-row order-6 cumulative count table
    dfs = [pd.read_parquet(TILE_DIR / f"dr4_density_ord2_{i:03d}.parquet") for i in range(192)]
    raw = pd.concat(dfs, ignore_index=True)

    n_all = np.zeros(N_PIX_ORD6, dtype=np.int64)
    n_g18 = np.zeros(N_PIX_ORD6, dtype=np.int64)
    n_g20 = np.zeros(N_PIX_ORD6, dtype=np.int64)
    n_g205 = np.zeros(N_PIX_ORD6, dtype=np.int64)
    n_g21 = np.zeros(N_PIX_ORD6, dtype=np.int64)
    n_g215 = np.zeros(N_PIX_ORD6, dtype=np.int64)

    ip = raw["ipix6"].to_numpy(dtype=np.int64)
    gh = raw["g_half"].to_numpy(dtype=np.float64)
    ns = raw["n_src"].to_numpy(dtype=np.int64)

    np.add.at(n_all, ip, ns)
    for arr, gmax in (
        (n_g18, 18.0),
        (n_g20, 20.0),
        (n_g205, 20.5),
        (n_g21, 21.0),
        (n_g215, 21.5),
    ):
        # g_half = floor(2*G)/2 < gmax means G < gmax (exact half-mag upper edge)
        m = gh < gmax
        np.add.at(arr, ip[m], ns[m])

    out = pd.DataFrame(
        {
            "ipix6": np.arange(N_PIX_ORD6, dtype=np.int64),
            "n_dr4_all": n_all,
            "n_dr4_g18": n_g18,
            "n_dr4_g20": n_g20,
            "n_dr4_g205": n_g205,
            "n_dr4_g21": n_g21,
            "n_dr4_g215": n_g215,
        }
    )
    for col in ("all", "g18", "g20", "g205", "g21", "g215"):
        out[f"sigma_{col}_deg2"] = out[f"n_dr4_{col}"] / PIX_AREA_DEG2
    logger.info(
        "Aggregated %s total Gaia DR4 sources across %d order-6 pixels.",
        f"{int(n_all.sum()):,}",
        N_PIX_ORD6,
    )
    return out


def load_gaiaunlimited_m10_order6() -> pd.DataFrame:
    """Load GaiaUnlimited order-7 M10 map and aggregate to order-6 nested ICRS."""
    M10_H5.parent.mkdir(parents=True, exist_ok=True)
    if not M10_H5.exists():
        logger.info("Downloading GaiaUnlimited allsky_M10_hpx7.hdf5 (4.7 MB) from Zenodo...")
        r = requests.get(M10_URL, timeout=60)
        r.raise_for_status()
        M10_H5.write_bytes(r.content)

    with h5py.File(M10_H5, "r") as f:
        arr = f["data"][:]
    ip7 = arr[:, 1].astype(np.int64)
    m10 = arr[:, 2].astype(np.float64)
    # Sort strictly by ipix7 and reshape into (49152, 4) because ipix6 = ipix7 >> 2
    order = np.argsort(ip7)
    m10_ord = m10[order].reshape(N_PIX_ORD6, 4)
    return pd.DataFrame(
        {
            "ipix6": np.arange(N_PIX_ORD6, dtype=np.int64),
            "m10_min": np.nanmin(m10_ord, axis=1),
            "m10_med": np.nanmedian(m10_ord, axis=1),
        }
    )


def sample_sfd_ebv_galactic(l_deg: np.ndarray, b_deg: np.ndarray) -> np.ndarray:
    """Sample exact SFD98 E(B-V) from local NGP/SGP 4096x4096 FITS maps."""
    ebv = np.full(len(l_deg), np.nan, dtype=np.float64)
    for _hemi, fname, mask in (
        ("NGP", "SFD_dust_4096_ngp.fits", b_deg >= 0.0),
        ("SGP", "SFD_dust_4096_sgp.fits", b_deg < 0.0),
    ):
        if not np.any(mask):
            continue
        with fits.open(SFD_DIR / fname) as hdul:
            data = np.asarray(hdul[0].data, dtype=np.float64)
            wcs = WCS(hdul[0].header)
        x, y = wcs.all_world2pix(l_deg[mask], b_deg[mask], 0)
        xi = np.clip(np.rint(x).astype(int), 0, data.shape[1] - 1)
        yi = np.clip(np.rint(y).astype(int), 0, data.shape[0] - 1)
        ebv[mask] = data[yi, xi]
    return ebv


def compute_order6_coords_dust_and_flags() -> pd.DataFrame:
    """Compute (ra, dec, l, b), SF11 E(B-V) (med & max over 4 subpixels), and MW/MC flags."""
    ip6 = np.arange(N_PIX_ORD6, dtype=np.int64)
    lon6, lat6 = hp_nested.healpix_to_lonlat(ip6, depth=ORDER)
    sc6 = SkyCoord(ra=lon6, dec=lat6, frame="icrs")
    gal6 = sc6.galactic

    # Sample SFD at all 196,608 order-7 subpixel centers (4 per order-6 pixel) for robust med & max
    ip7 = np.arange(N_PIX_ORD6 * 4, dtype=np.int64)
    lon7, lat7 = hp_nested.healpix_to_lonlat(ip7, depth=ORDER + 1)
    gal7 = SkyCoord(ra=lon7, dec=lat7, frame="icrs").galactic
    ebv7_sf11 = 0.86 * sample_sfd_ebv_galactic(gal7.l.deg, gal7.b.deg)
    ebv7_mat = ebv7_sf11.reshape(N_PIX_ORD6, 4)

    # Explicit LMC (r <= 9 deg), SMC (r <= 5 deg), and Harris MW GC flags
    lmc = SkyCoord(ra=80.894 * u.deg, dec=-69.756 * u.deg, frame="icrs")
    smc = SkyCoord(ra=13.187 * u.deg, dec=-72.829 * u.deg, frame="icrs")
    in_lmc = sc6.separation(lmc).deg <= 9.0
    in_smc = sc6.separation(smc).deg <= 5.0

    in_mw_gc = np.zeros(N_PIX_ORD6, dtype=bool)
    if HARRIS_PQ.exists():
        harris = pd.read_parquet(HARRIS_PQ)
        ra_c = next(c for c in harris.columns if "ra" in c.lower())
        dec_c = next(c for c in harris.columns if "de" in c.lower())
        gc_ra = pd.to_numeric(harris[ra_c], errors="coerce")
        gc_dec = pd.to_numeric(harris[dec_c], errors="coerce")
        ok = gc_ra.notna() & gc_dec.notna()
        gc_sc = SkyCoord(ra=gc_ra[ok].to_numpy() * u.deg, dec=gc_dec[ok].to_numpy() * u.deg)
        # Mark order-6 pixel centers within 0.75 deg of any MW GC (+ wider omega Cen & 47 Tuc)
        idx_gc, sep_gc, _ = sc6.match_to_catalog_sky(gc_sc)
        in_mw_gc |= sep_gc.deg <= 0.75
        for ra0, dec0, r_deg in ((201.697, -47.479, 1.8), (6.024, -72.081, 1.5)):
            in_mw_gc |= sc6.separation(SkyCoord(ra=ra0 * u.deg, dec=dec0 * u.deg)).deg <= r_deg

    return pd.DataFrame(
        {
            "ipix6": ip6,
            "ra_deg": sc6.ra.deg,
            "dec_deg": sc6.dec.deg,
            "gal_l_deg": gal6.l.deg,
            "gal_b_deg": gal6.b.deg,
            "ebv_sf11_med": np.nanmedian(ebv7_mat, axis=1),
            "ebv_sf11_max": np.nanmax(ebv7_mat, axis=1),
            "in_lmc": in_lmc,
            "in_smc": in_smc,
            "in_mw_gc": in_mw_gc,
        }
    )


def build_tradeoff_and_figure(df: pd.DataFrame) -> pd.DataFrame:
    """Compute (Sigma_star, E(B-V), |b|) trade-off table & crowding calibration figure."""
    # Load real-sky Stage 4B Gaia L0-L2 passers (137,383 rows) to calibrate crowding knee
    s4b_pq = STORAGE_DIR / "s04_bright" / "s04b_dr4_l012_passers_v1.parquet"
    emp_bins = None
    if s4b_pq.exists():
        s4b = pd.read_parquet(s4b_pq, columns=["source_id", "ra", "dec", "g_mag_v35"])
        ip6_s4b = s4b["source_id"].astype(np.int64).to_numpy() >> 47
        cnt_s4b = pd.Series(ip6_s4b).value_counts()
        df["s4b_l012_n"] = df["ipix6"].map(cnt_s4b).fillna(0).astype(int)
        df["s4b_l012_dens_deg2"] = df["s4b_l012_n"] / PIX_AREA_DEG2

        # Restrict to pixels covered in Stage 4B (at least 1 passer in neighborhood & |b| >= 25)
        cov = df[(df["s4b_l012_n"] > 0) & (df["gal_b_deg"].abs() >= 25.0)].copy()
        edges = np.logspace(3.3, 4.9, 13)
        rows_b = []
        for lo_e, hi_e in zip(edges[:-1], edges[1:], strict=False):
            sub = cov[(cov["sigma_g215_deg2"] >= lo_e) & (cov["sigma_g215_deg2"] < hi_e)]
            if len(sub) >= 15:
                rows_b.append(
                    {
                        "sig_mid": math.sqrt(lo_e * hi_e),
                        "med_dens": float(sub["s4b_l012_dens_deg2"].median()),
                        "p75_dens": float(sub["s4b_l012_dens_deg2"].quantile(0.75)),
                        "p25_dens": float(sub["s4b_l012_dens_deg2"].quantile(0.25)),
                        "n_pix": len(sub),
                    }
                )
        emp_bins = pd.DataFrame(rows_b)

    # Evaluate systematic mask trade-off grid
    mc_gc_ok = (~df["in_lmc"]) & (~df["in_smc"]) & (~df["in_mw_gc"])
    trade_rows = []
    for b_min in (10.0, 15.0, 20.0, 25.0):
        for sig_max in (15000.0, 25000.0, 35000.0, 50000.0, 1e9):
            for ebv_max in (0.15, 0.20, 0.30, 99.0):
                keep = (
                    mc_gc_ok
                    & (df["gal_b_deg"].abs() >= b_min)
                    & (df["sigma_g215_deg2"] <= sig_max)
                    & (df["ebv_sf11_med"] <= ebv_max)
                )
                n_k = int(keep.sum())
                area = n_k * PIX_AREA_DEG2
                med_sig = float(df.loc[keep, "sigma_g215_deg2"].median()) if n_k else np.nan
                p95_sig = float(df.loc[keep, "sigma_g215_deg2"].quantile(0.95)) if n_k else np.nan
                p05_m10 = float(df.loc[keep, "m10_min"].quantile(0.05)) if n_k else np.nan
                trade_rows.append(
                    {
                        "abs_b_min_deg": b_min,
                        "sigma_g215_max_deg2": sig_max if sig_max < 1e8 else -1.0,
                        "ebv_sf11_max": ebv_max if ebv_max < 50 else -1.0,
                        "n_pix_ord6": n_k,
                        "clean_area_deg2": area,
                        "sky_fraction_pct": 100.0 * area / FULL_SKY_DEG2,
                        "med_sigma_g215": med_sig,
                        "p95_sigma_g215": p95_sig,
                        "p05_m10_min": p05_m10,
                    }
                )
    trade_df = pd.DataFrame(trade_rows)
    REC_DIR.mkdir(parents=True, exist_ok=True)
    trade_df.to_csv(REC_DIR / "s07a_density_dust_mask_tradeoff.csv", index=False)

    # Recommended baseline: |b|>=15, Sigma(G<=21.5)<=30k deg^-2, E(B-V)<=0.20, M10>=20.5
    keep_rec = (
        mc_gc_ok
        & (df["gal_b_deg"].abs() >= 15.0)
        & (df["sigma_g215_deg2"] <= 30000.0)
        & (df["ebv_sf11_med"] <= 0.20)
        & (df["m10_min"] >= 20.5)
    )
    df["is_clean_extragal_rec"] = keep_rec
    logger.info(
        "Recommended order-6 extragalactic mask (|b|>=15, Sigma21.5<=30k, "
        "E(B-V)<=0.20, M10>=20.5): %.1f deg^2 (%.1f%% of full sky)",
        float(keep_rec.sum()) * PIX_AREA_DEG2,
        100.0 * float(keep_rec.sum()) / N_PIX_ORD6,
    )

    # Plot 2x2 diagnostic figure
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    use_paper_style()
    fig = plt.figure(figsize=(13.0, 9.2))
    gs = gridspec.GridSpec(2, 2, wspace=0.22, hspace=0.30)

    # Galactic Mollweide coords: l in [-pi, pi] flipped so l increases left
    l_rad = np.deg2rad(((df["gal_l_deg"].to_numpy() + 180.0) % 360.0) - 180.0)
    b_rad = np.deg2rad(df["gal_b_deg"].to_numpy())

    # (a) All-sky Gaia DR4 log10 Sigma(G<=21.5)
    ax1 = fig.add_subplot(gs[0, 0], projection="mollweide")
    c1 = np.log10(np.maximum(df["sigma_g215_deg2"].to_numpy(), 100.0))
    sc1 = ax1.scatter(
        -l_rad, b_rad, c=c1, s=0.9, cmap="viridis", vmin=3.3, vmax=5.3, rasterized=True
    )
    ax1.grid(True, alpha=0.3, lw=0.5)
    ax1.set_xticklabels([])
    cb1 = plt.colorbar(sc1, ax=ax1, orientation="horizontal", pad=0.06, fraction=0.055)
    cb1.set_label(r"$\log_{10}\Sigma_\star(G \le 21.5)$ [$\mathrm{deg}^{-2}$]", fontsize=9.0)
    ax1.set_title(r"Gaia DR4 Stellar Density (Order-6)", fontsize=10.0, pad=12)
    add_panel_label(ax1, "(a)")

    # (b) Proposed Clean Extragalactic Mask (density + E(B-V) + |b| + LMC/SMC/GCs)
    ax2 = fig.add_subplot(gs[0, 1], projection="mollweide")
    # Color-code exclusion reason: 0=clean, 1=crowding/LMC/GC, 2=dust E(B-V)>0.20, 3=|b|<15
    code = np.zeros(N_PIX_ORD6, dtype=int)
    code[df["gal_b_deg"].abs() < 15.0] = 3
    code[(code == 0) & (df["ebv_sf11_med"] > 0.20)] = 2
    code[
        (code == 0) & ((df["sigma_g215_deg2"] > 30000.0) | (~mc_gc_ok) | (df["m10_min"] < 20.5))
    ] = 1
    cmap_mask = plt.cm.colors.ListedColormap(["#2b83ba", "#fdae61", "#d7191c", "#bdbdbd"])
    ax2.scatter(-l_rad, b_rad, c=code, s=0.9, cmap=cmap_mask, vmin=-0.5, vmax=3.5, rasterized=True)
    ax2.grid(True, alpha=0.3, lw=0.5)
    ax2.set_xticklabels([])
    area_rec = float(keep_rec.sum()) * PIX_AREA_DEG2
    pct_rec = 100.0 * area_rec / FULL_SKY_DEG2
    ax2.set_title(
        rf"Clean Extragalactic Sky: ${area_rec:,.0f}\,\mathrm{{deg}}^2$ ({pct_rec:.1f}\%)",
        fontsize=10.0,
        pad=12,
    )
    from matplotlib.patches import Patch

    ax2.legend(
        handles=[
            Patch(facecolor="#2b83ba", label="Clean sky"),
            Patch(facecolor="#fdae61", label=r"$\Sigma_{21.5}>3\times 10^4$/LMC/GC"),
            Patch(facecolor="#d7191c", label=r"$E(B{-}V)>0.20$"),
            Patch(facecolor="#bdbdbd", label=r"$|b|<15^\circ$"),
        ],
        loc="lower center",
        bbox_to_anchor=(0.5, -0.22),
        ncol=2,
        fontsize=9.0,
        frameon=True,
    )
    add_panel_label(ax2, "(b)")

    # (c) Distribution of Sigma(G<=21.5) & GaiaUnlimited M10 crowding knee
    ax3 = fig.add_subplot(gs[1, 0])
    sig_all = df["sigma_g215_deg2"].to_numpy()
    m10_all = df["m10_min"].to_numpy()
    hi_b = df["gal_b_deg"].abs() >= 15.0
    ax3.hexbin(
        np.log10(np.maximum(sig_all[hi_b], 100.0)),
        m10_all[hi_b],
        gridsize=45,
        bins="log",
        cmap="magma_r",
        mincnt=1,
    )
    ax3.axvline(
        np.log10(30000.0),
        color="#d7191c",
        ls="--",
        lw=1.4,
        label=r"$\Sigma_{21.5}=3\times 10^4\,\mathrm{deg}^{-2}$",
    )
    ax3.axhline(20.5, color="#2b83ba", ls=":", lw=1.4, label=r"GaiaUnlimited $M_{10}=20.5$")
    ax3.set_xlim(3.3, 5.5)
    ax3.set_ylim(19.2, 21.6)
    ax3.set_xlabel(
        r"$\log_{10}\Sigma_\star(G \le 21.5)$ [$\mathrm{deg}^{-2}$] ($|b| \ge 15^\circ$)"
    )
    ax3.set_ylabel(r"GaiaUnlimited $\min(M_{10})$ [mag]")
    ax3.legend(loc="lower left", fontsize=9.0, frameon=True)
    add_panel_label(ax3, "(c)")

    # (d) Empirical Stage 4B Gaia L0-L2 passer density vs local Gaia stellar density
    ax4 = fig.add_subplot(gs[1, 1])
    if emp_bins is not None and not emp_bins.empty:
        ax4.fill_between(
            emp_bins["sig_mid"],
            emp_bins["p25_dens"],
            emp_bins["p75_dens"],
            color="#2b83ba",
            alpha=0.25,
            label="IQR across order-6 pixels",
        )
        ax4.plot(
            emp_bins["sig_mid"],
            emp_bins["med_dens"],
            "o-",
            color="#2b83ba",
            lw=1.8,
            ms=5.0,
            label="Stage 4B median L0--L2 density ($G\\le 20$)",
        )
    ax4.axvline(
        15000.0, color="#1b9e77", ls=":", lw=1.3, label=r"$1.5\times 10^4\,\mathrm{deg}^{-2}$"
    )
    ax4.axvline(
        30000.0, color="#d7191c", ls="--", lw=1.4, label=r"$3.0\times 10^4\,\mathrm{deg}^{-2}$"
    )
    ax4.set_xscale("log")
    ax4.set_yscale("log")
    ax4.set_xlim(2e3, 1e5)
    ax4.set_xlabel(r"Local Gaia DR4 density $\Sigma_\star(G \le 21.5)$ [$\mathrm{deg}^{-2}$]")
    ax4.set_ylabel(r"Gaia L0--L2 passer density [$\mathrm{deg}^{-2}$]")
    ax4.legend(loc="lower left", fontsize=9.0, frameon=True)
    add_panel_label(ax4, "(d)")

    save_png(fig, FIG_DIR / "fig01_s07a_gaia_density_and_dust_mask.png", dpi=220)
    plt.close(fig)
    logger.info("Saved fig01_s07a_gaia_density_and_dust_mask.png")
    return trade_df


def main() -> None:
    S07_DIR.mkdir(parents=True, exist_ok=True)
    check_storage_budget()
    dr4_df = build_allsky_dr4_order6_counts(max_workers=4)
    m10_df = load_gaiaunlimited_m10_order6()
    geo_df = compute_order6_coords_dust_and_flags()

    full = geo_df.merge(dr4_df, on="ipix6", how="left").merge(m10_df, on="ipix6", how="left")
    build_tradeoff_and_figure(full)
    out_pq = S07_DIR / "s07a_order6_gaia_density_dust_v1.parquet"
    full.to_parquet(out_pq, index=False)
    logger.info("Saved %s (%d rows, %.2f MB).", out_pq, len(full), out_pq.stat().st_size / 1e6)


if __name__ == "__main__":
    main()
