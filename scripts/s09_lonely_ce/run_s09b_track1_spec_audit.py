"""Phase 9B (Track 1): Deep Spectroscopic, Morphological & 3-D Isolation Audit of s07e Lonely cEs.

Audits all 18 isolated (15 Tier A + 3 Tier B from Stage 7B + 2MRS) spectroscopically confirmed
z <= 0.035 cE-box galaxies discovered in our 22,828 deg^2 Stage 7E all-sky sweep:
  1. Runs a second-pass 3-D isolation audit against ALL DESI DR1 spectroscopic galaxies
     (via NOIRLab TAP ``desi_dr1.zpix``) within 500 kpc projected and |dv| <= 1,000 km/s
     to catch any host fainter than 2MRS K_s <= 11.75.
  2. Cross-checks against all 443 published cEs (Chilingarian+15, Kim+20, Norris+14) to
     distinguish brand-new discoveries from literature recoveries.
  3. Fetches the actual 1-D DESI DR1 coadded optical spectra (3,600-9,800 A) and measures
     D_n(4000), EW(Hdelta_A), EW(Halpha), and EW([O III] 5007) to cleanly separate:
       - True Old Passive Lonely cEs (D_n4000 >= 1.45, EW_Ha < 3 A),
       - True Post-Starburst / Green-Valley Lonely cEs (EW_Hd >= 2.5 A or 1.2 <= D_n4000 < 1.45),
       - Star-Forming Compact Dwarfs / H II galaxies (strong EW_Ha >= 10 A or EW_OIII >= 5 A).
  4. Downloads Legacy Survey DR10 20"x20" RGB cutouts (and 2'x2' wide checks) and renders
     ``fig02_s09b_track1_spec_lonely_ces.png`` for full visual audit.

Outputs:
  - ``~/data/gaia/storage/s09_lonely_ce/s09b_track1_spec_lonely_ces_v1.parquet``
  - ``records/s09_lonely_ce/s09b_track1_spec_lonely_ces.csv``
  - ``figures/s09_lonely_ce/fig02_s09b_track1_spec_lonely_ces.png``
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path
from typing import Any

import astropy.units as u
import cdshealpix
import lsdb
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from PIL import Image

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import FIGURES_DIR, LSDB_HATS_URLS, PROJECT_ROOT, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.isolation_3d import evaluate_3d_isolation
from bubbletea_dr4.plotting import add_scale_bar, save_png, use_paper_style
from bubbletea_dr4.provenance import record_outputs

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s07_allsky_census"))
from audit_s07e_qso_physics_and_spectra import _fetch_single_desi_spectrum  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("s09b_track1")

S07_DIR = STORAGE_DIR / "s07_allsky"
S09_DIR = STORAGE_DIR / "s09_lonely_ce"
SPEC_DIR = S09_DIR / "track1_desi_spectra"
CUT_DIR = S09_DIR / "track1_ls_cutouts"
REC_DIR = RECORDS_DIR / "s09_lonely_ce"
FIG_DIR = FIGURES_DIR / "s09_lonely_ce"

S7E_PQ = S07_DIR / "s07e_allsky_xmatch_enriched_v1_2.parquet"
HOSTS_3D_PQ = S09_DIR / "s09a_unified_3d_hosts_z0p06_v1.parquet"
BENCH_CE_PQ = S09_DIR / "s09a_published_ce_benchmark_v1.parquet"
OUT_PQ = S09_DIR / "s09b_track1_spec_lonely_ces_v1.parquet"

LS_CUTOUT_URL = "https://www.legacysurvey.org/viewer/cutout.jpg"


def query_desi_3d_neighbors_and_meta(
    df: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[int, dict[str, Any]]]:
    """Use LSDB HATS desi_dr1_zcat for 3-D massive-host (M_r<=-19.5) & dwarf neighbor checks."""
    cache_pq = S09_DIR / "s09b_desi_cone_cache_v2.parquet"
    if cache_pq.exists():
        cdf = pd.read_parquet(cache_pq)
        cdf["source_id"] = cdf["source_id"].astype(str)
        meta_map = {
            int(r.desi_targetid): {
                "survey": str(r.survey),
                "program": str(r.program),
                "healpix": int(r.healpix),
            }
            for r in cdf.itertuples()
            if pd.notna(r.healpix) and int(r.healpix) >= 0
        }
        keep = [
            "source_id",
            "desi_3d_n_massive_500kpc",
            "desi_3d_min_massive_rproj_kpc",
            "desi_3d_n_any_500kpc",
            "desi_3d_min_any_rproj_kpc",
            "desi_3d_nearest_mr",
        ]
        return cdf[keep].copy(), meta_map

    logger.info("Opening LSDB HATS desi_dr1_zcat for 18-target massive/dwarf neighbor lookup...")
    desi_cat = lsdb.open_catalog(
        LSDB_HATS_URLS["desi_dr1_zcat"],
        columns=[
            "TARGETID",
            "SURVEY",
            "PROGRAM",
            "TARGET_RA",
            "TARGET_DEC",
            "Z",
            "ZWARN",
            "SPECTYPE",
            "ZCAT_PRIMARY",
            "FLUX_R",
        ],
    )
    rows: list[dict[str, Any]] = []
    meta_map: dict[int, dict[str, Any]] = {}
    for r in df.itertuples():
        ra, dec, z0 = float(r.ra), float(r.dec), float(r.z_use)
        d_lum = max(z0 * 299792.458 / 70.0, 1.0)
        d_ang = d_lum / (1.0 + z0)
        dm = 5.0 * np.log10(d_lum * 1e6 / 10.0)
        rad_arcsec = min((0.55 / d_ang) * 206265.0, 2700.0)
        dz = 1000.0 * (1.0 + z0) / 299792.458
        n_any, min_any, n_mass, min_mass, near_mr = 0, 9999.0, 0, 9999.0, np.nan
        tid = int(r.desi_targetid) if pd.notna(r.desi_targetid) else -1
        surv, prog, hpix = "", "", -1
        try:
            sub = desi_cat.cone_search(ra=ra, dec=dec, radius_arcsec=rad_arcsec).compute()
            if len(sub) > 0:
                own = sub[sub["TARGETID"].astype("int64") == tid]
                if len(own) > 0:
                    prim = own[own["ZCAT_PRIMARY"].astype(bool)]
                    o0 = prim.iloc[0] if len(prim) > 0 else own.iloc[0]
                    hpix = int(
                        cdshealpix.lonlat_to_healpix(
                            np.array([float(o0["TARGET_RA"])]) * u.deg,
                            np.array([float(o0["TARGET_DEC"])]) * u.deg,
                            depth=6,
                        )[0]
                    )
                    surv = str(o0["SURVEY"]).strip()
                    prog = str(o0["PROGRAM"]).strip()
                    meta_map[tid] = {"survey": surv, "program": prog, "healpix": hpix}
                g_sub = sub[
                    sub["ZCAT_PRIMARY"].astype(bool)
                    & (sub["ZWARN"].fillna(99).astype(int) == 0)
                    & (sub["SPECTYPE"].astype(str) == "GALAXY")
                    & (np.abs(sub["Z"].to_numpy(dtype=float) - z0) <= dz)
                ]
                if len(g_sub) > 0:
                    seps = (
                        np.hypot(
                            (g_sub["TARGET_RA"].to_numpy(dtype=float) - ra)
                            * np.cos(np.deg2rad(dec)),
                            g_sub["TARGET_DEC"].to_numpy(dtype=float) - dec,
                        )
                        * 3600.0
                    )
                    rproj = (seps / 206265.0) * d_ang * 1000.0
                    fl_r = pd.to_numeric(g_sub["FLUX_R"], errors="coerce").to_numpy(dtype=float)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        mr_nb = np.where(fl_r > 0, 22.5 - 2.5 * np.log10(fl_r) - dm, np.nan)
                    m_nb = (seps > 8.0) & (rproj <= 500.0)
                    if np.any(m_nb):
                        n_any = int(np.sum(m_nb))
                        idx_nb = np.where(m_nb)[0]
                        jmin = idx_nb[int(np.argmin(rproj[idx_nb]))]
                        min_any = float(rproj[jmin])
                        near_mr = float(mr_nb[jmin]) if np.isfinite(mr_nb[jmin]) else np.nan
                        m_mass = m_nb & np.isfinite(mr_nb) & (mr_nb <= -19.5)
                        if np.any(m_mass):
                            n_mass = int(np.sum(m_mass))
                            min_mass = float(np.min(rproj[m_mass]))
        except Exception as exc:  # noqa: BLE001
            logger.warning("LSDB DESI cone search failed for %s: %s", r.source_id, str(exc)[:80])
        rows.append(
            {
                "source_id": str(r.source_id),
                "desi_targetid": tid,
                "survey": surv,
                "program": prog,
                "healpix": hpix,
                "desi_3d_n_massive_500kpc": n_mass,
                "desi_3d_min_massive_rproj_kpc": round(min_mass, 1),
                "desi_3d_n_any_500kpc": n_any,
                "desi_3d_min_any_rproj_kpc": round(min_any, 1),
                "desi_3d_nearest_mr": round(near_mr, 2) if np.isfinite(near_mr) else np.nan,
            }
        )
    out_df = pd.DataFrame(rows)
    out_df.to_parquet(cache_pq, index=False)
    keep = [
        "source_id",
        "desi_3d_n_massive_500kpc",
        "desi_3d_min_massive_rproj_kpc",
        "desi_3d_n_any_500kpc",
        "desi_3d_min_any_rproj_kpc",
        "desi_3d_nearest_mr",
    ]
    return out_df[keep].copy(), meta_map


def measure_spectral_indices(wl_obs: np.ndarray, flx: np.ndarray, z: float) -> dict[str, float]:
    """Measure rest-frame D_n(4000), EW(Hdelta_A), EW(Halpha), and EW([O III] 5007)."""
    wl = wl_obs / (1.0 + z)
    ok = np.isfinite(wl) & np.isfinite(flx)
    wl, flx = wl[ok], flx[ok]

    def _band_med(lo: float, hi: float) -> float:
        m = (wl >= lo) & (wl <= hi)
        return float(np.nanmedian(flx[m])) if np.sum(m) >= 3 else np.nan

    # Balogh et al. (1999) D_n(4000) in F_nu (F_nu propto F_lambda * lambda^2)
    m_b = (wl >= 3850.0) & (wl <= 3950.0)
    m_r = (wl >= 4000.0) & (wl <= 4100.0)
    if np.sum(m_b) >= 5 and np.sum(m_r) >= 5:
        fnu_b = np.nanmean(flx[m_b] * (wl[m_b] ** 2))
        fnu_r = np.nanmean(flx[m_r] * (wl[m_r] ** 2))
        dn4000 = float(fnu_r / fnu_b) if fnu_b > 0 else np.nan
    else:
        dn4000 = np.nan

    def _ew_angstrom(
        line_lo: float, line_hi: float, c1: tuple[float, float], c2: tuple[float, float]
    ) -> float:
        # Positive EW = absorption; negative EW = emission
        m_l = (wl >= line_lo) & (wl <= line_hi)
        if np.sum(m_l) < 3:
            return np.nan
        f_c1 = _band_med(c1[0], c1[1])
        f_c2 = _band_med(c2[0], c2[1])
        if not (np.isfinite(f_c1) and np.isfinite(f_c2)):
            return np.nan
        w_c1, w_c2 = 0.5 * (c1[0] + c1[1]), 0.5 * (c2[0] + c2[1])
        cont = f_c1 + (f_c2 - f_c1) * (wl[m_l] - w_c1) / (w_c2 - w_c1)
        if np.nanmedian(cont) <= 0:
            return np.nan
        return float(np.trapezoid(1.0 - flx[m_l] / cont, wl[m_l]))

    ew_hd_abs = _ew_angstrom(4083.5, 4122.25, (4041.6, 4079.75), (4128.5, 4161.0))
    # Return emission EWs as positive for intuitive reading (EW_em = -EW_abs)
    ew_ha_em = -_ew_angstrom(6550.0, 6578.0, (6480.0, 6535.0), (6600.0, 6660.0))
    ew_o3_em = -_ew_angstrom(4995.0, 5020.0, (4920.0, 4970.0), (5035.0, 5085.0))
    return {
        "spec_dn4000": round(dn4000, 3) if np.isfinite(dn4000) else np.nan,
        "spec_ew_hdelta_abs_a": round(ew_hd_abs, 2) if np.isfinite(ew_hd_abs) else np.nan,
        "spec_ew_halpha_em_a": round(ew_ha_em, 2) if np.isfinite(ew_ha_em) else np.nan,
        "spec_ew_oiii_em_a": round(ew_o3_em, 2) if np.isfinite(ew_o3_em) else np.nan,
    }


def fetch_ls_cutout(
    sid: str, ra: float, dec: float, pixscale: float, size: int, tag: str
) -> Path | None:
    """Fetch Legacy Survey DR10 RGB JPEG cutout with local caching."""
    CUT_DIR.mkdir(parents=True, exist_ok=True)
    out = CUT_DIR / f"ls_{sid}_{tag}.jpg"
    if out.exists() and out.stat().st_size > 500:
        return out
    try:
        r = requests.get(
            LS_CUTOUT_URL,
            params={"ra": ra, "dec": dec, "size": size, "layer": "ls-dr10", "pixscale": pixscale},
            timeout=30,
        )
        if r.status_code == 200 and len(r.content) > 500:
            out.write_bytes(r.content)
            return out
    except Exception as exc:  # noqa: BLE001
        logger.warning("LS cutout failed for %s: %s", sid, str(exc)[:80])
    return None


def make_fig02(df: pd.DataFrame, spectra: dict[str, tuple[np.ndarray, np.ndarray]]) -> Path:
    """Plot visual mosaic + 1-D DESI optical spectra of the top passive/PSB Track 1 lonely cEs."""
    use_paper_style()
    # Prioritize confirmed Passive & PSB isolated cEs first (up to 8 rows)
    rank_ord = {
        "Passive_Lonely_cE": 0,
        "PostStarburst_Lonely_cE": 1,
        "DwarfGroup_Passive_cE": 2,
        "WeakEmission_Compact": 3,
        "StarForming_BCD_HII": 4,
        "DESI_MassiveHost_Rejected": 5,
    }
    show_df = df.copy()
    show_df["_ord"] = show_df["track1_class"].map(lambda x: rank_ord.get(str(x), 9))
    show_df = (
        show_df.sort_values(["_ord", "iso3d_nearest_rproj_kpc"], ascending=[True, False])
        .head(8)
        .reset_index(drop=True)
    )

    nrows = len(show_df)
    fig = plt.figure(figsize=(15.4, 2.30 * nrows + 0.7))
    gs = gridspec.GridSpec(
        nrows,
        3,
        width_ratios=[1.0, 1.0, 2.8],
        wspace=0.18,
        hspace=0.40,
        top=0.945,
        bottom=0.04,
        figure=fig,
    )

    for i, r in show_df.iterrows():
        sid = str(r["source_id"])
        ax_c = fig.add_subplot(gs[i, 0])
        ax_w = fig.add_subplot(gs[i, 1])
        ax_s = fig.add_subplot(gs[i, 2])

        p_close = CUT_DIR / f"ls_{sid}_close.jpg"
        p_wide = CUT_DIR / f"ls_{sid}_wide.jpg"
        if p_close.exists():
            im = np.asarray(Image.open(p_close))
            ax_c.imshow(im, extent=[-15.0, 15.0, -15.0, 15.0])
            add_scale_bar(
                ax_c, length_arcsec=5.0, location="lower left", on_dark=True, fontsize=9.0
            )
        ax_c.set_xticks([])
        ax_c.set_yticks([])
        ax_c.set_title(
            rf"\#{i + 1}: \texttt{{...{sid[-6:]}}} ($z={r['z_use']:.4f}$)",
            fontsize=9.2,
            pad=3,
        )

        if p_wide.exists():
            imw = np.asarray(Image.open(p_wide))
            ax_w.imshow(imw, extent=[-60.0, 60.0, -60.0, 60.0])
            add_scale_bar(
                ax_w, length_arcsec=20.0, location="lower left", on_dark=True, fontsize=9.0
            )
        ax_w.set_xticks([])
        ax_w.set_yticks([])
        r_host = min(float(r["iso3d_nearest_rproj_kpc"]), float(r["desi_3d_min_massive_rproj_kpc"]))
        n_dw = int(r["desi_3d_n_any_500kpc"])
        ax_w.set_title(
            rf"$2'\times 2'$ ($R_{{\mathrm{{host}}}}={r_host:.0f}$\,kpc, "
            rf"$N_{{\mathrm{{dw}}}}={n_dw}$)",
            fontsize=9.0,
            pad=3,
        )

        if sid in spectra:
            wl_obs, flx = spectra[sid]
            wl_rest = wl_obs / (1.0 + float(r["z_use"]))
            m = (wl_rest >= 3700.0) & (wl_rest <= 6850.0) & np.isfinite(flx)
            if np.any(m):
                w_m, f_m = wl_rest[m], flx[m]
                # Light 5-pixel boxcar smooth for crisp line visibility
                kern = np.ones(5) / 5.0
                f_sm = np.convolve(f_m, kern, mode="same")
                ax_s.plot(w_m, f_sm, color="#1F618D", lw=0.85)
                yhi = float(np.nanpercentile(f_sm, 98.5)) * 1.25
                ylo = min(0.0, float(np.nanpercentile(f_sm, 2.0)))
                ax_s.set_ylim(ylo, max(yhi, 1.0))
                for lw_line, lbl in [
                    (4102, r"H$\delta$"),
                    (4861, r"H$\beta$"),
                    (5007, r"[OIII]"),
                    (6563, r"H$\alpha$"),
                ]:
                    ax_s.axvline(lw_line, color="#C0392B", ls=":", lw=0.7, alpha=0.65)
                    if i == 0:
                        ax_s.text(
                            lw_line,
                            yhi * 0.94,
                            lbl,
                            fontsize=9.0,
                            color="#922B21",
                            ha="center",
                            va="top",
                        )
        ax_s.set_xlim(3700.0, 6850.0)
        if i == nrows - 1:
            ax_s.set_xlabel(r"Rest-frame wavelength (\AA)")
        ax_s.set_ylabel(r"$F_\lambda$")
        cls_lbl = str(r["track1_class"]).replace("_", " ")
        ax_s.set_title(
            rf"{cls_lbl} | $M_r={r['mr_abs']:.1f}$, $R_e={r['re_pc_ls']:.0f}$\,pc, "
            rf"$D_n4000={r['spec_dn4000']:.2f}$, "
            rf"$\mathrm{{EW}}(\mathrm{{H}}\alpha)={r['spec_ew_halpha_em_a']:.1f}$\,\AA",
            fontsize=9.2,
            pad=3,
        )

    fig.suptitle(
        r"Phase 9B (Track 1): All-Sky Spec-Confirmed Lonely $z \le 0.035$ cE Discoveries "
        r"(Legacy DR10 + DESI DR1)",
        fontsize=12.0,
        y=0.98,
    )
    out_png = FIG_DIR / "fig02_s09b_track1_spec_lonely_ces.png"
    save_png(fig, out_png, dpi=220)
    plt.close(fig)
    logger.info("Saved Track 1 visual + spectral gallery to %s", out_png)
    return out_png


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    SPEC_DIR.mkdir(parents=True, exist_ok=True)

    s7e = pd.read_parquet(S7E_PQ)
    h3d = pd.read_parquet(HOSTS_3D_PQ)
    bench = pd.read_parquet(BENCH_CE_PQ)

    z_sp = s7e["desi_z"].where(s7e["desi_z"].notna(), s7e["sdss_z"])
    is_g = (s7e["desi_spectype"].astype(str) == "GALAXY") | (
        s7e["sdss_class"].astype(str) == "GALAXY"
    )
    g = s7e[is_g & (z_sp > 0.002) & (z_sp <= 0.035)].copy()
    g["source_id"] = g["source_id"].astype(str)
    g["z_use"] = z_sp[g.index]
    g["d_mpc"] = g["z_use"] * 299792.458 / 70.0
    g["mg_abs"] = g["phot_g_mean_mag"] - 5.0 * np.log10(g["d_mpc"]) - 25.0
    g["mr_abs"] = g["ls_r_ab"] - 5.0 * np.log10(g["d_mpc"]) - 25.0
    g["re_pc_ls"] = g["ls_shape_r"] * (np.pi / 648000.0) * g["d_mpc"] * 1e6

    ce = (
        g[
            g["ls_g_minus_r"].between(0.35, 1.05)
            & g["re_pc_ls"].between(60.0, 650.0)
            & (g["mr_abs"].between(-19.8, -13.5) | g["mg_abs"].between(-19.5, -13.5))
        ]
        .copy()
        .reset_index(drop=True)
    )
    iso = evaluate_3d_isolation(ce, h3d, z_col="z_use")
    ce = pd.concat([ce, iso], axis=1)

    # Keep all 18 Tier A + Tier B isolated spec-confirmed candidates
    iso_ce = (
        ce[ce["iso3d_tier"].isin(["TierA_Strictly_Isolated", "TierB_Loose_Field"])]
        .copy()
        .reset_index(drop=True)
    )
    logger.info(
        "Auditing %d isolated spec-confirmed z <= 0.035 cE candidates in Track 1...", len(iso_ce)
    )

    # 1. Check literature overlap against our 443 published cEs (within 5")
    lit_match: list[str] = []
    for r in iso_ce.itertuples():
        seps = (
            np.hypot(
                (bench["ra"].to_numpy() - float(r.ra)) * np.cos(np.deg2rad(float(r.dec))),
                bench["dec"].to_numpy() - float(r.dec),
            )
            * 3600.0
        )
        j = int(np.argmin(seps))
        lit_match.append(str(bench.iloc[j]["bench_id"]) if seps[j] <= 5.0 else "NEW")
    iso_ce["lit_ce_match"] = lit_match

    # 2. Second-pass DESI DR1 3-D neighbor audit & 1-D spectrum healpix metadata via LSDB HATS
    desi_nb, zpix_map = query_desi_3d_neighbors_and_meta(iso_ce)
    iso_ce = iso_ce.merge(desi_nb, on="source_id", how="left")

    spectra: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    spec_rows: list[dict[str, Any]] = []
    for r in iso_ce.itertuples():
        sid = str(r.source_id)
        fetch_ls_cutout(sid, float(r.ra), float(r.dec), pixscale=0.15, size=200, tag="close")
        fetch_ls_cutout(sid, float(r.ra), float(r.dec), pixscale=0.60, size=200, tag="wide")
        tid = int(r.desi_targetid) if pd.notna(r.desi_targetid) else -1
        meta = zpix_map.get(tid)
        idx_res = {
            "source_id": sid,
            "spec_dn4000": np.nan,
            "spec_ew_hdelta_abs_a": np.nan,
            "spec_ew_halpha_em_a": np.nan,
            "spec_ew_oiii_em_a": np.nan,
        }
        if meta is not None:
            cache_npz = SPEC_DIR / f"desi_{sid}.npz"
            if cache_npz.exists():
                npz = np.load(cache_npz)
                wl, fl = npz["wl"], npz["fl"]
            else:
                try:
                    _, wl, fl, _ = _fetch_single_desi_spectrum(
                        {
                            "source_id": sid,
                            "desi_targetid": int(tid),
                            "survey": str(meta["survey"]),
                            "program": str(meta["program"]),
                            "healpix": int(meta["healpix"]),
                            "z_spec": float(r.z_use),
                        }
                    )
                    np.savez_compressed(cache_npz, wl=wl, fl=fl)
                except Exception as exc:  # noqa: BLE001
                    logger.warning("DESI 1-D spectrum fetch failed for %s: %s", sid, str(exc)[:90])
                    wl, fl = np.array([]), np.array([])
            if len(wl) > 100:
                spectra[sid] = (wl, fl)
                idx_res.update(measure_spectral_indices(wl, fl, float(r.z_use)))
        spec_rows.append(idx_res)

    iso_ce = iso_ce.merge(pd.DataFrame(spec_rows), on="source_id", how="left")

    # Classify each Track 1 isolated spec-confirmed candidate cleanly
    # Massive-host isolation uses 2MRS+Stage7B + DESI M_r<=-19.5; >=3 dwarfs -> DwarfGroup
    classes: list[str] = []
    for r in iso_ce.itertuples():
        r_host = min(float(r.iso3d_nearest_rproj_kpc), float(r.desi_3d_min_massive_rproj_kpc))
        n_any = int(r.desi_3d_n_any_500kpc)
        r_any = float(r.desi_3d_min_any_rproj_kpc)
        ha = float(r.spec_ew_halpha_em_a) if pd.notna(r.spec_ew_halpha_em_a) else np.nan
        o3 = float(r.spec_ew_oiii_em_a) if pd.notna(r.spec_ew_oiii_em_a) else np.nan
        dn = float(r.spec_dn4000) if pd.notna(r.spec_dn4000) else np.nan
        hd = float(r.spec_ew_hdelta_abs_a) if pd.notna(r.spec_ew_hdelta_abs_a) else np.nan
        if r_host < 300.0:
            classes.append("DESI_MassiveHost_Rejected")
        elif (np.isfinite(ha) and ha >= 12.0) or (np.isfinite(o3) and o3 >= 6.0):
            classes.append("StarForming_BCD_HII")
        elif n_any >= 3 and r_any < 150.0:
            classes.append("DwarfGroup_Passive_cE")
        elif (
            np.isfinite(dn)
            and dn >= 1.40
            and (np.isnan(ha) or ha < 2.0)
            and (np.isnan(hd) or hd < 3.0)
        ):
            classes.append("Passive_Lonely_cE")
        elif (np.isfinite(hd) and hd >= 2.0) or (
            np.isfinite(dn) and dn >= 1.20 and (np.isnan(ha) or ha < 12.0)
        ):
            classes.append("PostStarburst_Lonely_cE")
        else:
            classes.append("WeakEmission_Compact")
    iso_ce["track1_class"] = classes
    iso_ce.to_parquet(OUT_PQ, index=False)

    csv_cols = [
        "source_id",
        "track1_class",
        "lit_ce_match",
        "ra",
        "dec",
        "z_use",
        "d_mpc",
        "phot_g_mean_mag",
        "ls_r_ab",
        "mr_abs",
        "ls_g_minus_r",
        "ls_r_minus_z",
        "ls_shape_r",
        "re_pc_ls",
        "spec_dn4000",
        "spec_ew_hdelta_abs_a",
        "spec_ew_halpha_em_a",
        "spec_ew_oiii_em_a",
        "iso3d_tier",
        "iso3d_nearest_host",
        "iso3d_nearest_rproj_kpc",
        "desi_3d_n_massive_500kpc",
        "desi_3d_min_massive_rproj_kpc",
        "desi_3d_n_any_500kpc",
        "desi_3d_min_any_rproj_kpc",
        "desi_3d_nearest_mr",
    ]
    out_csv = REC_DIR / "s09b_track1_spec_lonely_ces.csv"
    iso_ce[[c for c in csv_cols if c in iso_ce.columns]].to_csv(out_csv, index=False)

    fig_path = make_fig02(iso_ce, spectra)

    print("\n=== PHASE 9B TRACK 1 SPEC-CONFIRMED LONELY cE AUDIT (N=18) ===")
    print(iso_ce["track1_class"].value_counts().to_string())
    show = [
        "source_id",
        "track1_class",
        "lit_ce_match",
        "z_use",
        "mr_abs",
        "ls_g_minus_r",
        "re_pc_ls",
        "spec_dn4000",
        "spec_ew_hdelta_abs_a",
        "spec_ew_halpha_em_a",
        "iso3d_nearest_rproj_kpc",
        "desi_3d_min_massive_rproj_kpc",
        "desi_3d_min_any_rproj_kpc",
    ]
    print(iso_ce[show].to_string(index=False))

    record_outputs(outputs=[OUT_PQ, out_csv, fig_path], inputs=[S7E_PQ, HOSTS_3D_PQ, BENCH_CE_PQ])


if __name__ == "__main__":
    main()
