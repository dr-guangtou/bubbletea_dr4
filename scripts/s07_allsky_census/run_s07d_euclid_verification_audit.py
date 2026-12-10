"""Phase 7D (Step 1B): Multi-survey verification audit across 1,809.5 deg^2 Euclid DR1 lonely sky.

Scores all Gaia DR4 pre-candidates (G <= 21.5) inside the locked Euclid-North + Euclid-South
lonely footprint using our frozen Phase 7C transparent multi-tier Gaia-only scorer
(``config/runs/s07_allsky_census/s07c_gaia_scorer_v1.json``), cross-matches ALL
``Tier_1_HighProb`` and ``Tier_2_Possible`` candidates against:
  1. Euclid DR1 MER-wide + Morphology (0.1"/px VIS size/ellipticity + NISP + 7.56-yr PM),
  2. Legacy Survey DR10.1 + unWISE (Q3C-indexed NOIRLab Data Lab TAP ``ls_dr10.tractor``),
  3. DESI DR1 spectroscopy (``desi_dr1_zcat`` via LSDB HATS),
  4. SDSS DR18 spectroscopy (SkyServer ``SpecObj`` SQL for Dec > -15 deg),
  5. SIMBAD archival classifications (Harvard TAP VOTable bulk UPLOAD).

Produces an exact real-sky contamination & purity breakdown stratified by
``(gaia_ucd_tier x G_mag_bin)`` plus a ranked table of surviving compact round old-SSP
lonely UCD candidates for Checkpoint Gate 2 review before launching the full 22,828 deg^2
all-sky sweep (Phase 7E).

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07d_euclid_tier12_enriched_v1.parquet``
  - ``records/s07_allsky_census/s07d_tier_yield_and_sky_density.csv``
  - ``records/s07_allsky_census/s07d_realsky_contamination_audit.csv``
  - ``records/s07_allsky_census/s07d_top_lonely_survivors.csv``
  - ``figures/s07_allsky_census/fig04_s07d_euclid_verification_audit.png``
"""

from __future__ import annotations

import concurrent.futures
import io
import logging
import time
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io.votable import from_table, writeto
from astropy.table import Table

from bubbletea_dr4.access import check_storage_budget, crossmatch_points_to_lsdb
from bubbletea_dr4.config import CONFIG_DIR, FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.euclid import (
    compute_euclid_ucd_features,
    crossmatch_points_to_euclid_hats,
    fetch_euclid_morphology_by_ids,
)
from bubbletea_dr4.features import compute_legacy_wise_features
from bubbletea_dr4.gaia_scorer import MultiTierGaiaScorer
from bubbletea_dr4.plotting import add_panel_label, save_png, use_paper_style
from bubbletea_dr4.provenance import record_outputs
from bubbletea_dr4.selector import evaluate_selector_layers, load_selector_config

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07d_audit")

S07_DIR = STORAGE_DIR / "s07_allsky"
CKPT_DIR = S07_DIR / "s07d_xmatch_ckpts"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
FIG_DIR = FIGURES_DIR / "s07_allsky_census"
SCORER_JSON = CONFIG_DIR / "runs" / "s07_allsky_census" / "s07c_gaia_scorer_v1.json"
RAW_GAIA_PQ = S07_DIR / "s07d_euclid_lonely_gaia_raw_v1.parquet"
MASK_PQ = S07_DIR / "s07b_locked_lonely_mask_ord6_v1.parquet"

NOIRLAB_TAP_SYNC = "https://datalab.noirlab.edu/tap/sync"
LEGACY_COLS = [
    "ra",
    "dec",
    "type",
    "shape_r",
    "sersic",
    "fracflux_r",
    "maskbits",
    "flux_g",
    "flux_r",
    "flux_i",
    "flux_z",
    "flux_w1",
    "flux_w2",
    "flux_ivar_g",
    "flux_ivar_r",
    "flux_ivar_i",
    "flux_ivar_z",
    "flux_ivar_w1",
    "flux_ivar_w2",
    "mw_transmission_g",
    "mw_transmission_r",
    "mw_transmission_i",
    "mw_transmission_z",
    "mw_transmission_w1",
    "mw_transmission_w2",
]

SIMBAD_STAR_TYPES = {
    "*",
    "**",
    "PM*",
    "WD*",
    "BD*",
    "LM*",
    "RG*",
    "AGB*",
    "HB*",
    "RR*",
    "EB*",
    "V*",
    "SB*",
    "CV*",
    "LP*",
    "Y*O",
    "Em*",
    "RC*",
    "Pe*",
    "C*",
    "S*",
}
SIMBAD_QSO_TYPES = {"QSO", "AGN", "Sy1", "Sy2", "BLL", "BLA", "LIN", "Q? "}
SIMBAD_GAL_TYPES = {"G", "GiG", "GiC", "GiP", "BiC", "IG", "PaG", "EmG", "LSB", "H2G", "rG", "SyG"}


def crossmatch_noirlab_legacy_dr10(
    pts: pd.DataFrame,
    cache_path: Path,
    radius_arcsec: float = 1.2,
    batch_size: int = 30,
    max_workers: int = 4,
) -> pd.DataFrame:
    """Q3C-indexed NOIRLab Data Lab TAP cross-match to ls_dr10.tractor with caching."""
    if cache_path.exists():
        out = pd.read_parquet(cache_path)
        out["source_id"] = out["source_id"].astype(str)
        logger.info("Reused cached Legacy DR10 match (%d rows).", len(out))
        return out
    if pts.empty:
        return pd.DataFrame(columns=["source_id", "ls_sep_arcsec"])

    rad_deg = (radius_arcsec + 0.3) / 3600.0
    cols_sql = ", ".join(LEGACY_COLS)
    batches = [pts.iloc[i : i + batch_size] for i in range(0, len(pts), batch_size)]

    def _run_batch(idx_sub: tuple[int, pd.DataFrame]) -> pd.DataFrame:
        _, sub = idx_sub
        clauses = [
            f"q3c_radial_query(ra, dec, {float(r.ra):.7f}, {float(r.dec):.7f}, {rad_deg:.7f}) = 't'"
            for r in sub.itertuples(index=False)
        ]
        adql = f"SELECT {cols_sql} FROM ls_dr10.tractor WHERE {' OR '.join(clauses)}"
        for attempt in range(4):
            try:
                resp = requests.post(
                    NOIRLAB_TAP_SYNC,
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                    timeout=90,
                )
                resp.raise_for_status()
                text = resp.text.strip()
                if not text or text.startswith("<?xml"):
                    raise RuntimeError(f"NOIRLab TAP error: {text[:160]}")
                return pd.read_csv(io.StringIO(text))
            except Exception as exc:  # noqa: BLE001
                if attempt == 3:
                    logger.warning("NOIRLab batch failed: %s", exc)
                    return pd.DataFrame()
                time.sleep(2.0 * (attempt + 1))
        return pd.DataFrame()

    frames: list[pd.DataFrame] = []
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        for res in ex.map(_run_batch, enumerate(batches)):
            done += 1
            if not res.empty:
                frames.append(res)
            if done % 30 == 0 or done == len(batches):
                logger.info("  NOIRLab Legacy DR10 batches %d / %d", done, len(batches))

    if not frames:
        out = pd.DataFrame(columns=["source_id", "ls_sep_arcsec"])
    else:
        raw_ls = (
            pd.concat(frames, ignore_index=True)
            .drop_duplicates(subset=["ra", "dec"])
            .reset_index(drop=True)
        )
        raw_ls = raw_ls.rename(columns={c: c.upper() for c in LEGACY_COLS if c in raw_ls.columns})
        c_pt = SkyCoord(
            ra=pts["ra"].to_numpy(dtype=float) * u.deg, dec=pts["dec"].to_numpy(dtype=float) * u.deg
        )
        c_ls = SkyCoord(
            ra=raw_ls["RA"].to_numpy(dtype=float) * u.deg,
            dec=raw_ls["DEC"].to_numpy(dtype=float) * u.deg,
        )
        idx, sep2d, _ = c_pt.match_to_catalog_sky(c_ls)
        sep = sep2d.arcsec
        ok = sep <= radius_arcsec
        matched = pd.DataFrame(
            {"source_id": pts["source_id"].astype(str).to_numpy()[ok], "ls_sep_arcsec": sep[ok]}
        )
        ls_part = raw_ls.iloc[idx[ok]].reset_index(drop=True)
        out = pd.concat([matched, ls_part], axis=1)
        out = compute_legacy_wise_features(out, suffix="")
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(cache_path, index=False)
    logger.info("Legacy DR10 matched %d / %d Tier 1+2 candidates.", len(out), len(pts))
    return out


def crossmatch_simbad_upload(
    pts: pd.DataFrame,
    cache_path: Path,
    radius_arcsec: float = 2.5,
    chunk_size: int = 800,
) -> pd.DataFrame:
    """Bulk cross-match coordinates against SIMBAD Harvard TAP via VOTable UPLOAD."""
    if cache_path.exists():
        out = pd.read_parquet(cache_path)
        out["source_id"] = out["source_id"].astype(str)
        logger.info("Reused cached SIMBAD match (%d rows).", len(out))
        return out
    sub = pts[["source_id", "ra", "dec"]].drop_duplicates("source_id").reset_index(drop=True)
    rad_deg = radius_arcsec / 3600.0
    parts: list[pd.DataFrame] = []
    for start in range(0, len(sub), chunk_size):
        chunk = sub.iloc[start : start + chunk_size]
        tbl = Table(
            {
                "sid": chunk["source_id"].astype(str).tolist(),
                "ra": chunk["ra"].to_numpy(dtype=np.float64),
                "dec": chunk["dec"].to_numpy(dtype=np.float64),
            }
        )
        buf = io.BytesIO()
        writeto(from_table(tbl), buf)
        adql = (
            "SELECT u.sid AS source_id, b.main_id AS simbad_main_id, "
            "b.otype AS simbad_otype, b.rvz_redshift AS simbad_z, "
            "DISTANCE(POINT('ICRS', u.ra, u.dec), POINT('ICRS', b.ra, b.dec))*3600.0 "
            "AS simbad_sep_arcsec "
            "FROM TAP_UPLOAD.u AS u JOIN basic AS b ON "
            f"1=CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', u.ra, u.dec, {rad_deg:.6f}))"
        )
        for attempt in range(4):
            try:
                r = requests.post(
                    "https://simbad.harvard.edu/simbad/sim-tap/sync",
                    data={
                        "REQUEST": "doQuery",
                        "LANG": "ADQL",
                        "FORMAT": "csv",
                        "UPLOAD": "u,param:u",
                        "QUERY": adql,
                    },
                    files={"u": ("u.xml", buf.getvalue(), "application/x-votable+xml")},
                    timeout=60,
                )
                r.raise_for_status()
                text = r.text.strip()
                if text and "\n" in text:
                    parts.append(pd.read_csv(io.StringIO(text), dtype={"source_id": str}))
                break
            except Exception as exc:  # noqa: BLE001
                if attempt == 3:
                    logger.warning("SIMBAD chunk %d failed: %s", start, exc)
                else:
                    time.sleep(2.5 * (attempt + 1))
    if not parts:
        out = pd.DataFrame(
            columns=["source_id", "simbad_main_id", "simbad_otype", "simbad_z", "simbad_sep_arcsec"]
        )
    else:
        out = pd.concat(parts, ignore_index=True)
        out["source_id"] = out["source_id"].astype(str)
        out = (
            out.sort_values("simbad_sep_arcsec").drop_duplicates("source_id").reset_index(drop=True)
        )
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(cache_path, index=False)
    logger.info("SIMBAD matched %d / %d Tier 1+2 candidates.", len(out), len(sub))
    return out


def crossmatch_sdss_dr18_sql(
    pts: pd.DataFrame,
    cache_path: Path,
    radius_arcsec: float = 2.0,
) -> pd.DataFrame:
    """Query SDSS DR18 SkyServer SpecObj for Northern/equatorial candidates (Dec > -15)."""
    if cache_path.exists():
        out = pd.read_parquet(cache_path)
        out["source_id"] = out["source_id"].astype(str)
        logger.info("Reused cached SDSS DR18 match (%d rows).", len(out))
        return out
    sub = (
        pts[pts["dec"] > -15.0][["source_id", "ra", "dec"]]
        .drop_duplicates("source_id")
        .reset_index(drop=True)
    )
    if sub.empty:
        out = pd.DataFrame(
            columns=[
                "source_id",
                "sdss_specobjid",
                "sdss_class",
                "sdss_subclass",
                "sdss_z",
                "sdss_sep_arcsec",
            ]
        )
        out.to_parquet(cache_path, index=False)
        return out

    rad_deg = radius_arcsec / 3600.0
    rows_out = []
    for start in range(0, len(sub), 45):
        chunk = sub.iloc[start : start + 45]
        conds = []
        for r in chunk.itertuples(index=False):
            dra = rad_deg / max(np.cos(np.radians(r.dec)), 0.1)
            conds.append(
                f"(ra BETWEEN {r.ra - dra:.6f} AND {r.ra + dra:.6f} "
                f"AND dec BETWEEN {r.dec - rad_deg:.6f} AND {r.dec + rad_deg:.6f})"
            )
        sql = "SELECT specobjid, ra, dec, z, class, subclass FROM SpecObj WHERE " + " OR ".join(
            conds
        )
        for attempt in range(3):
            try:
                resp = requests.get(
                    "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch",
                    params={"cmd": sql, "format": "csv"},
                    timeout=30,
                )
                if resp.status_code != 200:
                    time.sleep(1.5 * (attempt + 1))
                    continue
                lines = [ln for ln in resp.text.splitlines() if ln and not ln.startswith("#")]
                if len(lines) >= 2:
                    s_df = pd.read_csv(io.StringIO("\n".join(lines)), dtype={"specobjid": str})
                    if not s_df.empty:
                        c_q = SkyCoord(
                            chunk["ra"].to_numpy() * u.deg, chunk["dec"].to_numpy() * u.deg
                        )
                        c_s = SkyCoord(
                            s_df["ra"].to_numpy() * u.deg, s_df["dec"].to_numpy() * u.deg
                        )
                        idx, sep2d, _ = c_q.match_to_catalog_sky(c_s)
                        for qi, (si, sep) in enumerate(zip(idx, sep2d.arcsec, strict=True)):
                            if sep <= radius_arcsec:
                                rows_out.append(
                                    {
                                        "source_id": str(chunk.iloc[qi]["source_id"]),
                                        "sdss_specobjid": str(s_df.iloc[si]["specobjid"]),
                                        "sdss_class": str(s_df.iloc[si]["class"]),
                                        "sdss_subclass": str(s_df.iloc[si]["subclass"]),
                                        "sdss_z": float(s_df.iloc[si]["z"]),
                                        "sdss_sep_arcsec": float(sep),
                                    }
                                )
                break
            except Exception as exc:  # noqa: BLE001
                if attempt == 2:
                    logger.warning("SDSS chunk %d failed: %s", start, exc)
                else:
                    time.sleep(2.0 * (attempt + 1))
    out = (
        pd.DataFrame(rows_out)
        if rows_out
        else pd.DataFrame(
            columns=[
                "source_id",
                "sdss_specobjid",
                "sdss_class",
                "sdss_subclass",
                "sdss_z",
                "sdss_sep_arcsec",
            ]
        )
    )
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(cache_path, index=False)
    logger.info("SDSS DR18 matched %d / %d Northern candidates.", len(out), len(sub))
    return out


def classify_realsky_ground_truth(df: pd.DataFrame) -> pd.Series:
    """Assign mutually exclusive ground-truth classes from Fornax-calibrated Euclid + Spec + Legacy.

    Fornax UCD calibration (N=65 real Euclid DR1 Fornax UCDs, 64.6% recall):
      - Resolved in VIS: euclid_mumax_minus_mag > -2.78 (vs cal stars median -2.97)
      - Compact: 0.03" <= euclid_sersic_re_arcsec <= 0.45" (Fornax 10-90th pct: 0.026"-0.318")
      - Round: euclid_ellipticity <= 0.25 (Fornax 10-90th pct: 0.020-0.182)
      - Old-SSP NISP: 0.20 <= I_E - Y_E <= 0.85 and -0.10 <= Y_E - H_E <= 0.45
      - Zero 7.56-yr PM: euclid_gaia_disp_mas <= 50.0 mas
      - Legacy/unWISE old-SSP (when covered): 0.35 <= g-r <= 1.15, z-W1_AB <= 0.15, no AGN W1-W2
    """
    n = len(df)
    desi_z = pd.to_numeric(
        df.get("desi_z", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    desi_zw = pd.to_numeric(
        df.get("desi_zwarn", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    desi_st = (
        df.get("desi_spectype", pd.Series("", index=df.index))
        .fillna("")
        .astype(str)
        .str.upper()
        .to_numpy()
    )

    sdss_z = pd.to_numeric(
        df.get("sdss_z", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    sdss_cl = (
        df.get("sdss_class", pd.Series("", index=df.index))
        .fillna("")
        .astype(str)
        .str.upper()
        .to_numpy()
    )

    sim_ot = (
        df.get("simbad_otype", pd.Series("", index=df.index))
        .fillna("")
        .astype(str)
        .str.strip()
        .to_numpy()
    )
    sim_z = pd.to_numeric(
        df.get("simbad_z", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)

    # 1. Spectroscopic / archival vetoes (preserving high-v > 250 km/s Redrock K-star anomalies!)
    spec_qso = (
        ((desi_zw == 0) & (desi_st == "QSO"))
        | (sdss_cl == "QSO")
        | np.isin(sim_ot, list(SIMBAD_QSO_TYPES))
    )
    spec_gal_bg = (
        ((desi_zw == 0) & (desi_st == "GALAXY") & (desi_z > 0.01))
        | ((sdss_cl == "GALAXY") & (sdss_z > 0.01))
        | (np.isin(sim_ot, list(SIMBAD_GAL_TYPES)) & np.isfinite(sim_z) & (sim_z > 0.01))
    )
    spec_star = (
        ((desi_zw == 0) & (desi_st == "STAR") & (np.abs(desi_z * 299792.458) <= 250.0))
        | ((sdss_cl == "STAR") & (np.abs(sdss_z * 299792.458) <= 250.0))
        | np.isin(sim_ot, list(SIMBAD_STAR_TYPES))
    )

    # 2. Euclid DR1 0.1" VIS + NISP + 7.56-yr astrometric displacement
    euc_has = df.get("euclid_object_id", pd.Series(pd.NA, index=df.index)).notna().to_numpy()
    euc_plp = pd.to_numeric(
        df.get("euclid_point_like_prob", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_mum = pd.to_numeric(
        df.get("euclid_mumax_minus_mag", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_re = pd.to_numeric(
        df.get("euclid_sersic_re_arcsec", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_ell = pd.to_numeric(
        df.get("euclid_ellipticity", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_yh = pd.to_numeric(
        df.get("euclid_ye_minus_he", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_vy = pd.to_numeric(
        df.get("euclid_ie_minus_ye", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_dmas = pd.to_numeric(
        df.get("euclid_gaia_disp_mas", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)

    # Legacy/unWISE SED checks
    ls_zw1 = pd.to_numeric(
        df.get("ls_z_minus_w1_ab", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_w12 = pd.to_numeric(
        df.get("ls_w1_minus_w2_vega", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_w2s = pd.to_numeric(
        df.get("ls_w2_snr", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_gr = pd.to_numeric(
        df.get("ls_g_minus_r", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_sr = pd.to_numeric(
        df.get("ls_shape_r", pd.Series(np.nan, index=df.index)), errors="coerce"
    ).to_numpy(dtype=float)

    # Point-like / moving star in Euclid DR1 (cal stars: mumax_minus_mag ~ -2.97, plp ~ 0.995)
    euc_point_or_pm = euc_has & (
        (np.isfinite(euc_dmas) & (euc_dmas > 50.0))
        | (np.isfinite(euc_mum) & (euc_mum <= -2.78))
        | (np.isfinite(euc_plp) & (euc_plp >= 0.70))
        | (np.isfinite(euc_re) & (euc_re < 0.03))
    )

    # Clearly extended, elongated, or red-SED background galaxy (outside Fornax UCD locus)
    euc_ext_or_red_gal = (
        (euc_has & np.isfinite(euc_ell) & (euc_ell > 0.25))
        | (euc_has & np.isfinite(euc_re) & (euc_re > 0.45))
        | (euc_has & np.isfinite(euc_yh) & ((euc_yh < -0.10) | (euc_yh > 0.45)))
        | (euc_has & np.isfinite(euc_vy) & ((euc_vy < 0.20) | (euc_vy > 0.85)))
        | (np.isfinite(ls_zw1) & (ls_zw1 > 0.15))
        | (
            np.isfinite(ls_w12)
            & np.isfinite(ls_w2s)
            & (ls_w2s >= 5.0)
            & (ls_w12 > 0.50)
            & (np.isnan(ls_zw1) | (ls_zw1 > -0.50))
        )
        | (np.isfinite(ls_gr) & ((ls_gr < 0.35) | (ls_gr > 1.15)))
        | (np.isfinite(ls_sr) & (ls_sr > 1.00))
    )

    # Strict Fornax-matched Option E_core UCD candidate
    labels = np.full(n, "No_Euclid_Match", dtype=object)
    labels[euc_has] = "Fornax_Matched_UCD_Cand"
    labels[euc_ext_or_red_gal] = "BgGalaxy_Euclid_Morph_or_SED"
    labels[euc_point_or_pm] = "Unresolved_Star_or_PM"
    labels[spec_star] = "Spec_MW_Star"
    labels[spec_qso] = "Spec_QSO_AGN"
    labels[spec_gal_bg] = "Spec_BgGalaxy_z_gt_0p01"
    return pd.Series(labels, index=df.index)


def main() -> None:
    check_storage_budget()
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    scorer = MultiTierGaiaScorer.load_json(SCORER_JSON)
    raw = pd.read_parquet(RAW_GAIA_PQ)
    raw["source_id"] = raw["source_id"].astype(str)
    mask = pd.read_parquet(MASK_PQ)
    area_tot = (
        float((mask["is_lonely_primary"] & mask["in_euclid_dr1_mer"]).sum()) * 0.8392936452111669
    )
    area_north = (
        float((mask["is_lonely_primary"] & mask["in_euclid_dr1_north"]).sum()) * 0.8392936452111669
    )
    area_south = (
        float((mask["is_lonely_primary"] & mask["in_euclid_dr1_south"]).sum()) * 0.8392936452111669
    )

    logger.info(
        "Scoring %d Euclid-lonely Gaia DR4 pre-candidates across %.1f deg^2...", len(raw), area_tot
    )
    sc = scorer.score_dataframe(raw)
    sel_cfg = load_selector_config(CONFIG_DIR / "runs" / "s02_selector" / "selector_v1.yaml")
    opt_layers = evaluate_selector_layers(raw, sel_cfg)

    df = pd.concat([raw, sc, opt_layers[["pass_option_b", "pass_option_c"]]], axis=1)

    # Yield & sky-density table across magnitude bins & regions
    mag_bins = [
        (14.0, 20.0, "14.0-20.0"),
        (20.0, 20.5, "20.0-20.5"),
        (20.5, 21.0, "20.5-21.0"),
        (21.0, 21.52, "21.0-21.5"),
        (14.0, 21.52, "All (14.0-21.5)"),
    ]
    yield_rows = []
    for lo, hi, lbl in mag_bins:
        m = (df["g_mag_v35"] >= lo) & (df["g_mag_v35"] < hi)
        n_t1 = int((m & (df["gaia_ucd_tier"] == "Tier_1_HighProb")).sum())
        n_t2 = int((m & (df["gaia_ucd_tier"] == "Tier_2_Possible")).sum())
        n_t3 = int((m & (df["gaia_ucd_tier"] == "Tier_3_LowProb")).sum())
        n_optc = int((m & df["pass_option_c"]).sum())
        n_t1_strict = int(
            (m & (df["gaia_ucd_tier"] == "Tier_1_HighProb") & df["is_lonely_strict_1p5rvir"]).sum()
        )
        n_t1_d50 = int(
            (m & (df["gaia_ucd_tier"] == "Tier_1_HighProb") & df["is_lonely_d50_m90"]).sum()
        )
        yield_rows.append(
            {
                "g_bin": lbl,
                "area_deg2": round(area_tot, 1),
                "n_prefilter_raw": int(m.sum()),
                "n_option_c_hard": n_optc,
                "dens_option_c_deg2": round(n_optc / area_tot, 3),
                "n_tier1": n_t1,
                "dens_tier1_deg2": round(n_t1 / area_tot, 3),
                "n_tier2": n_t2,
                "dens_tier2_deg2": round(n_t2 / area_tot, 3),
                "n_tier1_plus_2": n_t1 + n_t2,
                "dens_tier12_deg2": round((n_t1 + n_t2) / area_tot, 3),
                "n_tier3_archived": n_t3,
                "n_tier1_strict_1p5rvir": n_t1_strict,
                "n_tier1_d50_m90": n_t1_d50,
            }
        )
    y_df = pd.DataFrame(yield_rows)
    y_csv = REC_DIR / "s07d_tier_yield_and_sky_density.csv"
    y_df.to_csv(y_csv, index=False)
    logger.info(
        "Phase 7D Sky Yield & Density (%.1f deg^2: N=%.1f, S=%.1f):\n%s",
        area_tot,
        area_north,
        area_south,
        y_df.to_string(index=False),
    )

    # Build the audited verification set:
    # - 100% of ALL Tier_1_HighProb (14.0 <= G <= 21.5) across the entire 1,809.5 deg^2
    # - 100% of ALL Tier_2_Possible for G < 20.5
    # - Deterministic stratified random sample (N=1,500 each) of Tier_2_Possible in
    #   20.5-21.0 and 21.0-21.5 (gives +/-1.2% binomial precision for Gate 2 calibration).
    rng = np.random.default_rng(42)
    t1_all = df[df["gaia_ucd_tier"] == "Tier_1_HighProb"].copy()
    t1_all["audit_sampling_weight"] = 1.0

    t2_bright = df[(df["gaia_ucd_tier"] == "Tier_2_Possible") & (df["g_mag_v35"] < 20.5)].copy()
    t2_bright["audit_sampling_weight"] = 1.0

    t2_faint_parts = []
    for lo, hi in [(20.5, 21.0), (21.0, 21.55)]:
        pool = df[
            (df["gaia_ucd_tier"] == "Tier_2_Possible")
            & (df["g_mag_v35"] >= lo)
            & (df["g_mag_v35"] < hi)
        ]
        n_pool = len(pool)
        n_take = min(n_pool, 1500)
        if n_take > 0:
            take_idx = rng.choice(pool.index.to_numpy(), size=n_take, replace=False)
            part = pool.loc[take_idx].copy()
            part["audit_sampling_weight"] = float(n_pool) / float(n_take)
            t2_faint_parts.append(part)

    t12 = (
        pd.concat([t1_all, t2_bright, *t2_faint_parts], ignore_index=True)
        .drop_duplicates("source_id")
        .reset_index(drop=True)
    )
    logger.info(
        "Cross-matching %d audited Tier 1+2 candidates (100%% of Tier 1=%d; Tier 2 audited=%d) "
        "against Euclid DR1, Legacy DR10, DESI DR1, SDSS DR18, SIMBAD...",
        len(t12),
        int((t12["gaia_ucd_tier"] == "Tier_1_HighProb").sum()),
        int((t12["gaia_ucd_tier"] == "Tier_2_Possible").sum()),
    )
    pts = t12[["source_id", "ra", "dec"]].copy()

    # 1. Euclid DR1 MER + Morphology (checkpointed per sub-step)
    euc_ckpt = CKPT_DIR / "s07d_euc_mer_morph.parquet"
    if euc_ckpt.exists():
        euc_m = pd.read_parquet(euc_ckpt)
        euc_m["source_id"] = euc_m["source_id"].astype(str)
        logger.info("Reused cached Euclid DR1 match (%d rows).", len(euc_m))
    else:
        euc_mer_raw_ckpt = CKPT_DIR / "s07d_euc_mer_raw.parquet"
        if euc_mer_raw_ckpt.exists():
            euc_m = pd.read_parquet(euc_mer_raw_ckpt)
            euc_m["source_id"] = euc_m["source_id"].astype(str)
            logger.info("Reused cached Euclid MER raw (%d rows).", len(euc_m))
        else:
            euc_m = crossmatch_points_to_euclid_hats(
                pts, ra_col="ra", dec_col="dec", radius_arcsec=0.80, batch_size=50, max_workers=5
            )
            if not euc_m.empty:
                euc_m["source_id"] = euc_m["source_id"].astype(str)
                euc_m = euc_m.drop_duplicates("source_id").reset_index(drop=True)
            euc_m.to_parquet(euc_mer_raw_ckpt, index=False)

        if not euc_m.empty:
            euc_m["euclid_object_id"] = euc_m["euclid_object_id"].astype(str)
            morph = fetch_euclid_morphology_by_ids(
                euc_m["euclid_object_id"].dropna().tolist(),
                cache_path=CKPT_DIR / "s07d_euc_morph_raw.parquet",
                batch_size=800,
            )
            if not morph.empty:
                morph["euclid_object_id"] = morph["euclid_object_id"].astype(str)
                euc_m = euc_m.merge(
                    morph, on="euclid_object_id", how="left", suffixes=("", "_morph")
                )
            euc_m = compute_euclid_ucd_features(euc_m, suffix="_euclid")
            euc_m["euclid_ye_minus_he"] = pd.to_numeric(
                euc_m["euclid_ie_minus_he"], errors="coerce"
            ) - pd.to_numeric(euc_m["euclid_ie_minus_ye"], errors="coerce")
            fwhm_col = "fwhm_euclid" if "fwhm_euclid" in euc_m.columns else "fwhm"
            euc_m["euclid_fwhm_arcsec"] = pd.to_numeric(
                euc_m.get(fwhm_col, np.nan), errors="coerce"
            )
            ra_e_col = "ra_euclid" if "ra_euclid" in euc_m.columns else "ra"
            dec_e_col = "dec_euclid" if "dec_euclid" in euc_m.columns else "dec"
            euc_m = euc_m.merge(
                pts.rename(columns={"ra": "_gaia_ra", "dec": "_gaia_dec"}),
                on="source_id",
                how="left",
            )
            dra = (
                (pd.to_numeric(euc_m[ra_e_col], errors="coerce") - euc_m["_gaia_ra"])
                * np.cos(np.deg2rad(euc_m["_gaia_dec"]))
                * 3600000.0
            )
            ddec = (
                pd.to_numeric(euc_m[dec_e_col], errors="coerce") - euc_m["_gaia_dec"]
            ) * 3600000.0
            euc_m["euclid_gaia_disp_mas"] = np.hypot(dra, ddec)
            keep_euc = ["source_id"] + [c for c in euc_m.columns if c.startswith("euclid_")]
            euc_m = euc_m[keep_euc].drop_duplicates("source_id").reset_index(drop=True)
        euc_m.to_parquet(euc_ckpt, index=False)
        logger.info("Euclid DR1 matched %d / %d audited candidates.", len(euc_m), len(t12))
    t12 = t12.merge(euc_m, on="source_id", how="left")

    # 2. Legacy Survey DR10.1 + unWISE (NOIRLab TAP; query only Legacy-covered points!)
    pts_leg = t12.loc[
        t12["in_legacy_dr10_1"].fillna(False).astype(bool), ["source_id", "ra", "dec"]
    ].copy()
    ls_m = crossmatch_noirlab_legacy_dr10(
        pts_leg, cache_path=CKPT_DIR / "s07d_legacy_dr10.parquet", batch_size=40, max_workers=5
    )
    if not ls_m.empty:
        ls_keep = ["source_id", "ls_sep_arcsec"] + [
            c for c in ls_m.columns if c.startswith("ls_") and c != "ls_sep_arcsec"
        ]
        t12 = t12.merge(ls_m[ls_keep].drop_duplicates("source_id"), on="source_id", how="left")

    # 3. DESI DR1 spectroscopy (LSDB HATS)
    desi_ckpt = CKPT_DIR / "s07d_desi_dr1.parquet"
    if desi_ckpt.exists():
        desi_m = pd.read_parquet(desi_ckpt)
        desi_m["source_id"] = desi_m["source_id"].astype(str)
        logger.info("Reused cached DESI DR1 match (%d rows).", len(desi_m))
    else:
        desi_m = crossmatch_points_to_lsdb(
            pts,
            catalog_key="desi_dr1_zcat",
            columns=["TARGETID", "Z", "ZWARN", "SPECTYPE", "SUBTYPE", "OBJTYPE"],
            ra_col="ra",
            dec_col="dec",
            radius_arcsec=1.5,
            suffixes=("", "_desi"),
        )
        if not desi_m.empty:
            desi_m["source_id"] = desi_m["source_id"].astype(str)
            dcol = [c for c in desi_m.columns if c.startswith("_dist_arcsec")]
            if dcol:
                desi_m = desi_m.rename(columns={dcol[0]: "desi_sep_arcsec"})
            desi_m = desi_m.sort_values("desi_sep_arcsec").drop_duplicates("source_id")
            keep_d = ["source_id", "desi_sep_arcsec"]
            for orig in ["TARGETID", "Z", "ZWARN", "SPECTYPE", "SUBTYPE", "OBJTYPE"]:
                cin = f"{orig}_desi" if f"{orig}_desi" in desi_m.columns else orig
                if cin in desi_m.columns:
                    cname = f"desi_{orig.lower()}"
                    desi_m = desi_m.rename(columns={cin: cname})
                    keep_d.append(cname)
            desi_m = desi_m[keep_d].reset_index(drop=True)
        desi_m.to_parquet(desi_ckpt, index=False)
        logger.info("DESI DR1 matched %d / %d Tier 1+2 candidates.", len(desi_m), len(t12))
    if not desi_m.empty:
        t12 = t12.merge(desi_m, on="source_id", how="left")

    # 4. SDSS DR18 SkyServer SpecObj SQL (Dec > -15)
    sdss_m = crossmatch_sdss_dr18_sql(pts, cache_path=CKPT_DIR / "s07d_sdss_dr18.parquet")
    if not sdss_m.empty:
        t12 = t12.merge(sdss_m.drop_duplicates("source_id"), on="source_id", how="left")

    # 5. SIMBAD Harvard TAP VOTable bulk UPLOAD
    sim_m = crossmatch_simbad_upload(pts, cache_path=CKPT_DIR / "s07d_simbad.parquet")
    if not sim_m.empty:
        t12 = t12.merge(sim_m.drop_duplicates("source_id"), on="source_id", how="left")

    # Classify real-sky external ground truth
    t12["realsky_class"] = classify_realsky_ground_truth(t12)

    out_pq = S07_DIR / "s07d_euclid_tier12_enriched_v1.parquet"
    t12.to_parquet(out_pq, index=False)

    # Real-sky contamination & purity audit table stratified by (Tier x G_mag_bin)
    audit_rows = []
    cls_order = [
        "Fornax_Matched_UCD_Cand",
        "BgGalaxy_Euclid_Morph_or_SED",
        "Spec_BgGalaxy_z_gt_0p01",
        "Unresolved_Star_or_PM",
        "Spec_MW_Star",
        "Spec_QSO_AGN",
        "No_Euclid_Match",
    ]
    for tier in ["Tier_1_HighProb", "Tier_2_Possible"]:
        for lo, hi, lbl in mag_bins:
            sub = t12[
                (t12["gaia_ucd_tier"] == tier) & (t12["g_mag_v35"] >= lo) & (t12["g_mag_v35"] < hi)
            ]
            n_sub = len(sub)
            n_euc = int((sub["realsky_class"] != "No_Euclid_Match").sum())
            vc = sub["realsky_class"].value_counts().to_dict()
            row = {
                "tier": tier,
                "g_bin": lbl,
                "n_audited": n_sub,
                "n_euclid_or_spec": n_euc,
                "survivor_frac_of_checked_pct": round(
                    100.0 * vc.get("Fornax_Matched_UCD_Cand", 0) / max(n_euc, 1), 2
                ),
                "gal_frac_of_checked_pct": round(
                    100.0
                    * (
                        vc.get("BgGalaxy_Euclid_Morph_or_SED", 0)
                        + vc.get("Spec_BgGalaxy_z_gt_0p01", 0)
                    )
                    / max(n_euc, 1),
                    2,
                ),
                "star_qso_frac_of_checked_pct": round(
                    100.0
                    * (
                        vc.get("Unresolved_Star_or_PM", 0)
                        + vc.get("Spec_MW_Star", 0)
                        + vc.get("Spec_QSO_AGN", 0)
                    )
                    / max(n_euc, 1),
                    2,
                ),
            }
            for cname in cls_order:
                row[f"n_{cname}"] = int(vc.get(cname, 0))
            audit_rows.append(row)
    a_df = pd.DataFrame(audit_rows)
    a_csv = REC_DIR / "s07d_realsky_contamination_audit.csv"
    a_df.to_csv(a_csv, index=False)
    logger.info(
        "Phase 7D Real-Sky Contamination Audit (Fornax-Calibrated Option E_core):\n%s",
        a_df[
            [
                "tier",
                "g_bin",
                "n_audited",
                "n_euclid_or_spec",
                "n_Fornax_Matched_UCD_Cand",
                "survivor_frac_of_checked_pct",
                "gal_frac_of_checked_pct",
                "star_qso_frac_of_checked_pct",
            ]
        ].to_string(index=False),
    )

    # Export top surviving Fornax-matched compact round old-SSP candidates sorted by S_UCD
    surv = (
        t12[t12["realsky_class"] == "Fornax_Matched_UCD_Cand"]
        .sort_values("s_ucd", ascending=False)
        .copy()
    )
    keep_surv = [
        c
        for c in [
            "source_id",
            "ra",
            "dec",
            "g_mag_v35",
            "bp_rp_v35",
            "gaia_ucd_tier",
            "s_ucd",
            "s_vs_star",
            "s_vs_qso",
            "s_vs_galaxy",
            "flux_excess_delta",
            "astrometric_gof_al",
            "euclid_mumax_minus_mag",
            "euclid_sersic_re_arcsec",
            "euclid_ellipticity",
            "euclid_ie_minus_ye",
            "euclid_ye_minus_he",
            "euclid_gaia_disp_mas",
            "ls_g_minus_r",
            "ls_z_minus_w1_ab",
            "is_lonely_strict_1p5rvir",
            "is_lonely_d50_m90",
            "in_euclid_dr1_north",
            "nearest_host_name",
            "nearest_host_d_mpc",
            "nearest_host_sep_rvir",
        ]
        if c in surv.columns
    ]
    surv_csv = REC_DIR / "s07d_top_lonely_survivors.csv"
    surv[keep_surv].to_csv(surv_csv, index=False)
    logger.info(
        "Total Fornax-calibrated Option E_core lonely UCD candidates across %.1f deg^2: %d "
        "(Tier 1: %d, Tier 2 audited: %d; G<20: %d, 20-20.5: %d, 20.5-21.0: %d, 21.0-21.5: %d)",
        area_tot,
        len(surv),
        int((surv["gaia_ucd_tier"] == "Tier_1_HighProb").sum()),
        int((surv["gaia_ucd_tier"] == "Tier_2_Possible").sum()),
        int((surv["g_mag_v35"] < 20.0).sum()),
        int(surv["g_mag_v35"].between(20.0, 20.5).sum()),
        int(surv["g_mag_v35"].between(20.5, 21.0).sum()),
        int((surv["g_mag_v35"] >= 21.0).sum()),
    )

    # Plot 2x2 publication-grade real-sky audit figure
    use_paper_style()
    fig = plt.figure(figsize=(14.4, 10.4))
    gs = gridspec.GridSpec(2, 2, wspace=0.28, hspace=0.35)

    # (a) Sky density comparison vs G mag bin: Option C hard cut vs Tier 1 vs Tier 1+2
    ax1 = fig.add_subplot(gs[0, 0])
    y_bins = y_df[y_df["g_bin"] != "All (14.0-21.5)"]
    xb = np.arange(len(y_bins))
    w = 0.25
    ax1.bar(
        xb - w, y_bins["dens_option_c_deg2"], width=w, color="#999999", label="Option C hard cut"
    )
    ax1.bar(xb, y_bins["dens_tier12_deg2"], width=w, color="#56B4E9", label="Gaia-only Tier 1+2")
    ax1.bar(xb + w, y_bins["dens_tier1_deg2"], width=w, color="#0072B2", label="Gaia-only Tier 1")
    ax1.set_yscale("log")
    ax1.set_ylim(0.1, 450.0)
    ax1.set_xticks(xb)
    ax1.set_xticklabels(y_bins["g_bin"])
    ax1.set_xlabel(r"Gaia $G_{\mathrm{v3.5}}$ magnitude bin")
    ax1.set_ylabel(r"Real-sky candidate density ($\mathrm{deg}^{-2}$)")
    ax1.set_title(r"Sky density across $1{,}809.5\,\mathrm{deg}^2$ Euclid lonely sky")
    ax1.legend(fontsize=9.2, loc="upper left", bbox_to_anchor=(0.0, 0.90), frameon=True)
    add_panel_label(ax1, "(a)")

    # (b) Stacked real-sky contamination breakdown for Tier 1 vs Tier 2 by G mag bin
    ax2 = fig.add_subplot(gs[0, 1])
    a_t1 = a_df[
        (a_df["tier"] == "Tier_1_HighProb") & (a_df["g_bin"] != "All (14.0-21.5)")
    ].reset_index(drop=True)
    a_t2 = a_df[
        (a_df["tier"] == "Tier_2_Possible") & (a_df["g_bin"] != "All (14.0-21.5)")
    ].reset_index(drop=True)
    x2 = np.arange(len(a_t1))
    bw = 0.35
    for offset, ad, tag in [(-bw / 2 - 0.02, a_t1, "T1"), (bw / 2 + 0.02, a_t2, "T2")]:
        bot = np.zeros(len(ad))
        for col, color, lbl in [
            ("survivor_frac_of_checked_pct", "#0072B2", "Fornax-matched UCD cand."),
            ("gal_frac_of_checked_pct", "#D55E00", "Bg galaxy (Euclid/Spec)"),
            ("star_qso_frac_of_checked_pct", "#009E73", "Star / QSO / PM"),
        ]:
            vals = ad[col].to_numpy(dtype=float)
            ax2.bar(
                x2 + offset,
                vals,
                width=bw,
                bottom=bot,
                color=color,
                alpha=0.92 if tag == "T1" else 0.55,
                edgecolor="white",
                lw=0.6,
                label=lbl if tag == "T1" else None,
            )
            bot += vals
    ax2.set_xticks(x2)
    ax2.set_xticklabels([f"{g}\n(T1 / T2)" for g in a_t1["g_bin"]], fontsize=9.0)
    ax2.set_ylim(0, 122)
    ax2.set_ylabel("Share of Euclid/Spec-checked sources (\\%)")
    ax2.set_title("Real-sky composition: Tier 1 (solid) vs. Tier 2 (faded)")
    ax2.legend(fontsize=9.0, loc="upper center", ncol=2, frameon=True)
    add_panel_label(ax2, "(b)")

    # (c) Euclid VIS R_e vs ellipticity for Tier 1+2 sources colored by ground-truth class
    ax3 = fig.add_subplot(gs[1, 0])
    euc_ok = t12[t12["realsky_class"] != "No_Euclid_Match"]
    for cls, color, ms, alpha, lbl in [
        ("BgGalaxy_Euclid_Morph_or_SED", "#D55E00", 8, 0.22, "Bg galaxy (Euclid/SED)"),
        ("Spec_BgGalaxy_z_gt_0p01", "#8B0000", 12, 0.45, "Spec bg galaxy"),
        ("Unresolved_Star_or_PM", "#009E73", 10, 0.30, "Star / PM"),
        ("Spec_QSO_AGN", "#CC79A7", 14, 0.65, "Spec QSO"),
        ("Fornax_Matched_UCD_Cand", "#0072B2", 24, 0.85, "Fornax-matched UCD cand."),
    ]:
        s = euc_ok[euc_ok["realsky_class"] == cls]
        if s.empty:
            continue
        rx = np.clip(pd.to_numeric(s["euclid_sersic_re_arcsec"], errors="coerce"), 0.01, 3.0)
        ey = np.clip(pd.to_numeric(s["euclid_ellipticity"], errors="coerce"), 0.0, 0.95)
        ax3.scatter(
            rx, ey, s=ms, alpha=alpha, color=color, label=f"{lbl} ({len(s)})", rasterized=True
        )
    ax3.axvline(0.03, color="0.3", ls=":", lw=1.1)
    ax3.axvline(0.45, color="0.3", ls="--", lw=1.1)
    ax3.axhline(0.25, color="0.3", ls="--", lw=1.1)
    ax3.set_xscale("log")
    ax3.set_xlim(0.01, 3.2)
    ax3.set_ylim(-0.02, 0.96)
    ax3.set_xlabel(r"Euclid DR1 VIS S\'ersic $R_e$ (arcsec)")
    ax3.set_ylabel("Euclid DR1 VIS ellipticity $e$")
    ax3.set_title("0.1-arcsec Euclid VIS morphology of Gaia Tier 1+2")
    ax3.legend(fontsize=9.0, loc="upper left", bbox_to_anchor=(0.0, 0.90), frameon=True)
    add_panel_label(ax3, "(c)")

    # (d) Real-sky survivor enrichment & galaxy fraction vs Gaia S_UCD score
    ax4 = fig.add_subplot(gs[1, 1])
    checked = t12[t12["realsky_class"] != "No_Euclid_Match"].copy()
    s_edges = np.array([scorer.tau_tier2, 1.5, 2.0, scorer.tau_tier1, 3.2, 4.0, 7.5])
    centers, surv_frac, gal_frac, star_frac, counts = [], [], [], [], []
    for lo, hi in zip(s_edges[:-1], s_edges[1:], strict=True):
        m = (checked["s_ucd"] >= lo) & (checked["s_ucd"] < hi)
        if int(m.sum()) < 5:
            continue
        sub_c = checked[m]
        centers.append(float(sub_c["s_ucd"].median()))
        surv_frac.append(
            100.0 * float((sub_c["realsky_class"] == "Fornax_Matched_UCD_Cand").mean())
        )
        gal_frac.append(
            100.0
            * float(
                sub_c["realsky_class"]
                .isin(["BgGalaxy_Euclid_Morph_or_SED", "Spec_BgGalaxy_z_gt_0p01"])
                .mean()
            )
        )
        star_frac.append(
            100.0
            * float(
                sub_c["realsky_class"]
                .isin(["Unresolved_Star_or_PM", "Spec_MW_Star", "Spec_QSO_AGN"])
                .mean()
            )
        )
        counts.append(int(m.sum()))
    ax4.plot(
        centers,
        surv_frac,
        "o-",
        color="#0072B2",
        lw=2.2,
        ms=6.5,
        label="Fornax-matched UCD cand. (\\%)",
    )
    ax4.plot(
        centers, gal_frac, "s--", color="#D55E00", lw=1.8, ms=5.5, label="Background galaxy (\\%)"
    )
    ax4.plot(
        centers, star_frac, "^:", color="#009E73", lw=1.6, ms=5.5, label="Star / QSO / PM (\\%)"
    )
    for cx, cy, nc in zip(centers, surv_frac, counts, strict=True):
        ax4.annotate(
            f"$n={nc}$",
            (cx, cy),
            textcoords="offset points",
            xytext=(0, 8),
            ha="center",
            fontsize=9.0,
            color="#0072B2",
        )
    ax4.axvline(
        scorer.tau_tier1,
        color="#0072B2",
        ls="-",
        lw=1.3,
        label=rf"Tier 1 ($\tau_1={scorer.tau_tier1:.2f}$)",
    )
    ax4.axvline(
        scorer.tau_tier2,
        color="#E69F00",
        ls="--",
        lw=1.3,
        label=rf"Tier 2 ($\tau_2={scorer.tau_tier2:.2f}$)",
    )
    ax4.set_ylim(-2, 108)
    ax4.set_xlabel(r"Gaia-only score $S_{\mathrm{UCD}}$")
    ax4.set_ylabel("Real-sky fraction (\\%)")
    ax4.set_title("Real-sky composition vs. Gaia score $S_{\\mathrm{UCD}}$")
    ax4.legend(fontsize=9.0, loc="upper right", ncol=2, frameon=True)
    add_panel_label(ax4, "(d)")

    fig_path = FIG_DIR / "fig04_s07d_euclid_verification_audit.png"
    save_png(fig, fig_path)

    record_outputs(
        outputs=[out_pq, y_csv, a_csv, surv_csv, fig_path],
        inputs=[RAW_GAIA_PQ, SCORER_JSON, MASK_PQ],
    )
    logger.info("Completed Phase 7D multi-survey audit -> %s", fig_path)


if __name__ == "__main__":
    main()
