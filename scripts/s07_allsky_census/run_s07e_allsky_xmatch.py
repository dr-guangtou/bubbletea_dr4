"""Phase 7E (Step 2B): All-sky 5-survey cross-matching & final lonely-UCD census (22,828 deg^2).

Cross-matches 100% of all-sky ``Tier_1_HighProb`` (G <= 21.5) + 100% of all-sky
``Tier_2_Possible`` (G <= 20.5) candidates from ``s07e_allsky_xmatch_targets_v1_1.parquet``
against five independent external surveys (flagging survey coverage transparently per source):
  1. **Euclid DR1 MER-wide + Morphology** (reusing Phase 7D cache + fetching v1.1 delta),
  2. **DESI DR1 spectroscopy** (``desi_dr1_zcat`` via LSDB HATS),
  3. **SIMBAD archival classifications** (Harvard TAP VOTable bulk UPLOAD),
  4. **Legacy Survey DR10.1 + unWISE** (spatially sorted Q3C-indexed NOIRLab Data Lab TAP,
     chunk-checkpointed for full crash-resilience),
  5. **SDSS DR18 spectroscopy** (SkyServer ``SpecObj`` SQL on unvetoed Northern candidates).

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07e_allsky_xmatch_enriched_v1_1.parquet``
  - ``records/s07_allsky_census/s07e_allsky_xmatch_summary.csv``
  - ``records/s07_allsky_census/s07e_allsky_prime_candidates_v1_1.csv``
  - ``figures/s07_allsky_census/fig05_s07e_allsky_lonely_census.png``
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
from bubbletea_dr4.config import FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.euclid import (
    compute_euclid_ucd_features,
    crossmatch_points_to_euclid_hats,
    fetch_euclid_morphology_by_ids,
)
from bubbletea_dr4.features import compute_legacy_wise_features
from bubbletea_dr4.plotting import add_panel_label, save_png, use_paper_style
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07e_xmatch")

S07_DIR = STORAGE_DIR / "s07_allsky"
CKPT_DIR = S07_DIR / "s07e_xmatch_ckpts"
LEG_CHUNK_DIR = CKPT_DIR / "legacy_chunks"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
FIG_DIR = FIGURES_DIR / "s07_allsky_census"
TARGETS_PQ = S07_DIR / "s07e_allsky_xmatch_targets_v1_1.parquet"
S07D_EUC_CACHE = S07_DIR / "s07d_xmatch_ckpts" / "s07d_euc_mer_morph.parquet"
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
SIMBAD_QSO_TYPES = {"QSO", "AGN", "Sy1", "Sy2", "BLL", "BLA", "LIN", "Q?"}
SIMBAD_GAL_TYPES = {"G", "GiG", "GiC", "GiP", "BiC", "IG", "PaG", "EmG", "LSB", "H2G", "rG", "SyG"}


def crossmatch_euclid_with_7d_reuse(df: pd.DataFrame, cache_path: Path) -> pd.DataFrame:
    """Reuse Phase 7D Euclid DR1 matches and fetch only new v1.1 Euclid-covered candidates."""
    if cache_path.exists():
        out = pd.read_parquet(cache_path)
        out["source_id"] = out["source_id"].astype(str)
        logger.info("Reused cached all-sky Euclid DR1 match (%d rows).", len(out))
        return out

    in_euc = df[df["in_euclid_dr1_mer"].fillna(False).astype(bool)][
        ["source_id", "ra", "dec"]
    ].drop_duplicates("source_id")
    existing = pd.DataFrame()
    done_sids: set[str] = set()
    if S07D_EUC_CACHE.exists():
        existing = pd.read_parquet(S07D_EUC_CACHE)
        existing["source_id"] = existing["source_id"].astype(str)
        existing = existing[existing["source_id"].isin(set(in_euc["source_id"]))].copy()
        done_sids = set(existing["source_id"])
        logger.info("Reusing %d Euclid DR1 matches from Phase 7D cache.", len(existing))

    missing = in_euc[~in_euc["source_id"].isin(done_sids)].reset_index(drop=True)
    new_euc = pd.DataFrame()
    if not missing.empty:
        logger.info(
            "Fetching Euclid DR1 MER + Morphology for %d new v1.1 candidates...", len(missing)
        )
        raw_m = crossmatch_points_to_euclid_hats(
            missing, ra_col="ra", dec_col="dec", radius_arcsec=0.80, batch_size=50, max_workers=5
        )
        if not raw_m.empty:
            raw_m["source_id"] = raw_m["source_id"].astype(str)
            raw_m = raw_m.drop_duplicates("source_id").reset_index(drop=True)
            raw_m["euclid_object_id"] = raw_m["euclid_object_id"].astype(str)
            morph = fetch_euclid_morphology_by_ids(
                raw_m["euclid_object_id"].dropna().tolist(), batch_size=800
            )
            if not morph.empty:
                morph["euclid_object_id"] = morph["euclid_object_id"].astype(str)
                raw_m = raw_m.merge(
                    morph, on="euclid_object_id", how="left", suffixes=("", "_morph")
                )
            raw_m = compute_euclid_ucd_features(raw_m, suffix="_euclid")
            raw_m["euclid_ye_minus_he"] = pd.to_numeric(
                raw_m["euclid_ie_minus_he"], errors="coerce"
            ) - pd.to_numeric(raw_m["euclid_ie_minus_ye"], errors="coerce")
            fwhm_col = "fwhm_euclid" if "fwhm_euclid" in raw_m.columns else "fwhm"
            raw_m["euclid_fwhm_arcsec"] = pd.to_numeric(
                raw_m.get(fwhm_col, np.nan), errors="coerce"
            )
            ra_e = "ra_euclid" if "ra_euclid" in raw_m.columns else "ra"
            dec_e = "dec_euclid" if "dec_euclid" in raw_m.columns else "dec"
            raw_m = raw_m.merge(
                missing.rename(columns={"ra": "_g_ra", "dec": "_g_dec"}), on="source_id", how="left"
            )
            dra = (
                (pd.to_numeric(raw_m[ra_e], errors="coerce") - raw_m["_g_ra"])
                * np.cos(np.deg2rad(raw_m["_g_dec"]))
                * 3600000.0
            )
            ddec = (pd.to_numeric(raw_m[dec_e], errors="coerce") - raw_m["_g_dec"]) * 3600000.0
            raw_m["euclid_gaia_disp_mas"] = np.hypot(dra, ddec)
            keep_euc = ["source_id"] + [c for c in raw_m.columns if c.startswith("euclid_")]
            new_euc = raw_m[keep_euc].drop_duplicates("source_id").reset_index(drop=True)

    parts = [p for p in (existing, new_euc) if not p.empty]
    out = (
        pd.concat(parts, ignore_index=True).drop_duplicates("source_id").reset_index(drop=True)
        if parts
        else pd.DataFrame(columns=["source_id", "euclid_object_id"])
    )
    out.to_parquet(cache_path, index=False)
    logger.info("Total Euclid DR1 matched in Phase 7E targets: %d / %d.", len(out), len(in_euc))
    return out


def crossmatch_desi_allsky(pts: pd.DataFrame, cache_path: Path) -> pd.DataFrame:
    """Cross-match all-sky targets against DESI DR1 via LSDB HATS."""
    if cache_path.exists():
        out = pd.read_parquet(cache_path)
        out["source_id"] = out["source_id"].astype(str)
        logger.info("Reused cached DESI DR1 match (%d rows).", len(out))
        return out
    logger.info("Cross-matching %d all-sky targets against DESI DR1 (LSDB HATS)...", len(pts))
    dm = crossmatch_points_to_lsdb(
        pts,
        catalog_key="desi_dr1_zcat",
        columns=["TARGETID", "Z", "ZWARN", "SPECTYPE", "SUBTYPE", "OBJTYPE"],
        ra_col="ra",
        dec_col="dec",
        radius_arcsec=1.5,
        suffixes=("", "_desi"),
    )
    if not dm.empty:
        dm["source_id"] = dm["source_id"].astype(str)
        dcol = [c for c in dm.columns if c.startswith("_dist_arcsec")]
        if dcol:
            dm = dm.rename(columns={dcol[0]: "desi_sep_arcsec"})
        dm = dm.sort_values("desi_sep_arcsec").drop_duplicates("source_id")
        keep_d = ["source_id", "desi_sep_arcsec"]
        for orig in ["TARGETID", "Z", "ZWARN", "SPECTYPE", "SUBTYPE", "OBJTYPE"]:
            cin = f"{orig}_desi" if f"{orig}_desi" in dm.columns else orig
            if cin in dm.columns:
                cname = f"desi_{orig.lower()}"
                dm = dm.rename(columns={cin: cname})
                keep_d.append(cname)
        dm = dm[keep_d].reset_index(drop=True)
    else:
        dm = pd.DataFrame(
            columns=["source_id", "desi_sep_arcsec", "desi_z", "desi_spectype", "desi_zwarn"]
        )
    dm.to_parquet(cache_path, index=False)
    logger.info("DESI DR1 matched %d / %d all-sky targets.", len(dm), len(pts))
    return dm


def crossmatch_simbad_allsky(
    pts: pd.DataFrame,
    cache_path: Path,
    radius_arcsec: float = 2.5,
    chunk_size: int = 1200,
    max_workers: int = 3,
) -> pd.DataFrame:
    """Parallel bulk SIMBAD Harvard TAP VOTable UPLOAD across all-sky targets."""
    if cache_path.exists():
        out = pd.read_parquet(cache_path)
        out["source_id"] = out["source_id"].astype(str)
        logger.info("Reused cached SIMBAD match (%d rows).", len(out))
        return out

    sub = pts[["source_id", "ra", "dec"]].drop_duplicates("source_id").reset_index(drop=True)
    rad_deg = radius_arcsec / 3600.0
    chunks = [sub.iloc[i : i + chunk_size] for i in range(0, len(sub), chunk_size)]
    logger.info("SIMBAD Harvard UPLOAD: %d targets in %d chunks...", len(sub), len(chunks))

    def _run_chunk(ch: pd.DataFrame) -> pd.DataFrame:
        tbl = Table(
            {
                "sid": ch["source_id"].astype(str).tolist(),
                "ra": ch["ra"].to_numpy(dtype=np.float64),
                "dec": ch["dec"].to_numpy(dtype=np.float64),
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
                    timeout=90,
                )
                r.raise_for_status()
                text = r.text.strip()
                if text and "\n" in text:
                    return pd.read_csv(io.StringIO(text), dtype={"source_id": str})
                return pd.DataFrame()
            except Exception as exc:  # noqa: BLE001
                if attempt == 3:
                    logger.warning("SIMBAD chunk failed: %s", exc)
                    return pd.DataFrame()
                time.sleep(2.5 * (attempt + 1))
        return pd.DataFrame()

    parts: list[pd.DataFrame] = []
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        for res in ex.map(_run_chunk, chunks):
            done += 1
            if not res.empty:
                parts.append(res)
            if done % 25 == 0 or done == len(chunks):
                logger.info("  SIMBAD chunks %d / %d done", done, len(chunks))

    if parts:
        out = pd.concat(parts, ignore_index=True)
        out["source_id"] = out["source_id"].astype(str)
        out = (
            out.sort_values("simbad_sep_arcsec").drop_duplicates("source_id").reset_index(drop=True)
        )
    else:
        out = pd.DataFrame(
            columns=["source_id", "simbad_main_id", "simbad_otype", "simbad_z", "simbad_sep_arcsec"]
        )
    out.to_parquet(cache_path, index=False)
    logger.info("SIMBAD matched %d / %d all-sky targets.", len(out), len(sub))
    return out


def crossmatch_legacy_dr10_chunked(
    df: pd.DataFrame,
    cache_path: Path,
    radius_arcsec: float = 1.2,
    q3c_batch_size: int = 120,
    super_chunk_rows: int = 6000,
    max_workers: int = 8,
) -> pd.DataFrame:
    """Spatially sorted, super-chunk-checkpointed NOIRLab Data Lab TAP match to ls_dr10.tractor."""
    if cache_path.exists():
        out = pd.read_parquet(cache_path)
        out["source_id"] = out["source_id"].astype(str)
        logger.info("Reused cached all-sky Legacy DR10 match (%d rows).", len(out))
        return out

    LEG_CHUNK_DIR.mkdir(parents=True, exist_ok=True)
    pts_leg = (
        df[df["in_legacy_dr10_1"].fillna(False).astype(bool)][["source_id", "ipix6", "ra", "dec"]]
        .drop_duplicates("source_id")
        .sort_values(["ipix6", "ra", "dec"])
        .reset_index(drop=True)
    )
    n_tot = len(pts_leg)
    n_super = (n_tot + super_chunk_rows - 1) // super_chunk_rows
    logger.info(
        "NOIRLab Legacy DR10 Q3C match: %d Legacy-covered targets in %d checkpointed super-chunks "
        "(q3c_batch=%d, workers=%d)...",
        n_tot,
        n_super,
        q3c_batch_size,
        max_workers,
    )

    rad_deg = (radius_arcsec + 0.30) / 3600.0
    cols_sql = ", ".join(LEGACY_COLS)

    def _run_q3c_batch(sub: pd.DataFrame) -> pd.DataFrame:
        clauses = [
            f"q3c_radial_query(ra, dec, {float(r.ra):.6f}, {float(r.dec):.6f}, {rad_deg:.6f}) = 't'"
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
                    raise RuntimeError(f"NOIRLab TAP error: {text[:140]}")
                return pd.read_csv(io.StringIO(text))
            except Exception as exc:  # noqa: BLE001
                if attempt == 3:
                    logger.warning("NOIRLab batch (%d pts) failed: %s", len(sub), str(exc)[:100])
                    return pd.DataFrame()
                time.sleep(2.0 * (attempt + 1))
        return pd.DataFrame()

    t_start = time.perf_counter()
    all_parts: list[pd.DataFrame] = []
    for s_idx in range(n_super):
        ck = LEG_CHUNK_DIR / f"leg_chunk_{s_idx:03d}.parquet"
        if ck.exists():
            all_parts.append(pd.read_parquet(ck))
            continue

        sc = pts_leg.iloc[s_idx * super_chunk_rows : (s_idx + 1) * super_chunk_rows].reset_index(
            drop=True
        )
        batches = [sc.iloc[i : i + q3c_batch_size] for i in range(0, len(sc), q3c_batch_size)]
        raw_frames: list[pd.DataFrame] = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
            for res in ex.map(_run_q3c_batch, batches):
                if not res.empty:
                    raw_frames.append(res)

        if raw_frames:
            raw_ls = (
                pd.concat(raw_frames, ignore_index=True)
                .drop_duplicates(subset=["ra", "dec"])
                .reset_index(drop=True)
            )
            raw_ls = raw_ls.rename(
                columns={c: c.upper() for c in LEGACY_COLS if c in raw_ls.columns}
            )
            c_pt = SkyCoord(
                ra=sc["ra"].to_numpy(dtype=float) * u.deg,
                dec=sc["dec"].to_numpy(dtype=float) * u.deg,
            )
            c_ls = SkyCoord(
                ra=raw_ls["RA"].to_numpy(dtype=float) * u.deg,
                dec=raw_ls["DEC"].to_numpy(dtype=float) * u.deg,
            )
            idx, sep2d, _ = c_pt.match_to_catalog_sky(c_ls)
            sep = sep2d.arcsec
            ok = sep <= radius_arcsec
            m_df = pd.DataFrame(
                {"source_id": sc["source_id"].astype(str).to_numpy()[ok], "ls_sep_arcsec": sep[ok]}
            )
            ls_part = raw_ls.iloc[idx[ok]].reset_index(drop=True)
            chunk_out = compute_legacy_wise_features(pd.concat([m_df, ls_part], axis=1), suffix="")
            keep_c = ["source_id", "ls_sep_arcsec"] + [
                c for c in chunk_out.columns if c.startswith("ls_") and c != "ls_sep_arcsec"
            ]
            chunk_out = chunk_out[keep_c].drop_duplicates("source_id").reset_index(drop=True)
        else:
            chunk_out = pd.DataFrame(columns=["source_id", "ls_sep_arcsec"])

        chunk_out.to_parquet(ck, index=False)
        all_parts.append(chunk_out)
        elapsed = (time.perf_counter() - t_start) / 60.0
        logger.info(
            "  Legacy DR10 super-chunk %2d / %2d done -> %d matches (elapsed %.1f min)",
            s_idx + 1,
            n_super,
            len(chunk_out),
            elapsed,
        )

    out = (
        pd.concat(all_parts, ignore_index=True).drop_duplicates("source_id").reset_index(drop=True)
        if all_parts
        else pd.DataFrame(columns=["source_id", "ls_sep_arcsec"])
    )
    out["source_id"] = out["source_id"].astype(str)
    out.to_parquet(cache_path, index=False)
    logger.info("Legacy DR10 matched %d / %d Legacy-covered all-sky targets.", len(out), n_tot)
    return out


def crossmatch_sdss_survivors(
    pts: pd.DataFrame,
    cache_path: Path,
    radius_arcsec: float = 2.0,
    max_workers: int = 4,
) -> pd.DataFrame:
    """Query SDSS DR18 SkyServer SpecObj on surviving Northern candidates (Dec > -15)."""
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
    chunks = [sub.iloc[i : i + 50] for i in range(0, len(sub), 50)]
    logger.info(
        "SDSS DR18 SkyServer SQL: %d Northern survivors in %d batches...", len(sub), len(chunks)
    )

    def _run_sdss(chunk: pd.DataFrame) -> list[dict]:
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
        rows_local: list[dict] = []
        for attempt in range(3):
            try:
                resp = requests.get(
                    "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch",
                    params={"cmd": sql, "format": "csv"},
                    timeout=35,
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
                                rows_local.append(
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
                    logger.warning("SDSS batch failed: %s", str(exc)[:100])
                else:
                    time.sleep(2.0 * (attempt + 1))
        return rows_local

    all_rows: list[dict] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        for res in ex.map(_run_sdss, chunks):
            all_rows.extend(res)

    out = (
        pd.DataFrame(all_rows)
        .sort_values("sdss_sep_arcsec")
        .drop_duplicates("source_id")
        .reset_index(drop=True)
        if all_rows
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
    out.to_parquet(cache_path, index=False)
    logger.info("SDSS DR18 matched %d / %d Northern survivors.", len(out), len(sub))
    return out


def assign_allsky_status(df: pd.DataFrame) -> pd.DataFrame:
    """Assign transparent survey-coverage flags and unified all-sky vetting status."""
    out = df.copy()
    n = len(out)

    desi_z = pd.to_numeric(
        out.get("desi_z", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    desi_zw = pd.to_numeric(
        out.get("desi_zwarn", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    desi_st = (
        out.get("desi_spectype", pd.Series("", index=out.index))
        .fillna("")
        .astype(str)
        .str.upper()
        .to_numpy()
    )

    sdss_z = pd.to_numeric(
        out.get("sdss_z", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    sdss_cl = (
        out.get("sdss_class", pd.Series("", index=out.index))
        .fillna("")
        .astype(str)
        .str.upper()
        .to_numpy()
    )

    sim_ot = (
        out.get("simbad_otype", pd.Series("", index=out.index))
        .fillna("")
        .astype(str)
        .str.strip()
        .to_numpy()
    )
    sim_z = pd.to_numeric(
        out.get("simbad_z", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)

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
    spec_local_flag = (
        ((desi_zw == 0) & (desi_st == "GALAXY") & (desi_z >= 0.0005) & (desi_z <= 0.01))
        | ((sdss_cl == "GALAXY") & (sdss_z >= 0.0005) & (sdss_z <= 0.01))
        | ((desi_zw == 0) & (desi_st == "STAR") & (desi_z * 299792.458 > 250.0))
    )

    # Legacy/unWISE optical+MIR old-SSP check (where covered)
    ls_has = out.get("ls_sep_arcsec", pd.Series(np.nan, index=out.index)).notna().to_numpy()
    ls_sr = pd.to_numeric(
        out.get("ls_shape_r", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_gr = pd.to_numeric(
        out.get("ls_g_minus_r", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_zw1 = pd.to_numeric(
        out.get("ls_z_minus_w1_ab", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_w12 = pd.to_numeric(
        out.get("ls_w1_minus_w2_vega", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_w2s = pd.to_numeric(
        out.get("ls_w2_snr", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    ls_mb = np.nan_to_num(
        pd.to_numeric(
            out.get("ls_maskbits", pd.Series(0.0, index=out.index)), errors="coerce"
        ).to_numpy(dtype=float),
        nan=0.0,
    ).astype(np.int64)

    pass_legacy_ssp = (
        ls_has
        & ((ls_mb & 6146) == 0)
        & (np.isnan(ls_sr) | (ls_sr <= 0.85))
        & (np.isnan(ls_gr) | ((ls_gr >= 0.40) & (ls_gr <= 1.05)))
        & (np.isnan(ls_zw1) | (ls_zw1 <= 0.15))
        & (
            ~(
                np.isfinite(ls_w12)
                & np.isfinite(ls_w2s)
                & (ls_w2s >= 5.0)
                & (ls_w12 > 0.50)
                & (np.isnan(ls_zw1) | (ls_zw1 > -0.50))
            )
        )
    )
    veto_legacy = ls_has & (~pass_legacy_ssp)

    # Euclid DR1 Fornax-calibrated Option E_core check (where covered)
    euc_has = out.get("euclid_object_id", pd.Series(pd.NA, index=out.index)).notna().to_numpy()
    euc_mum = pd.to_numeric(
        out.get("euclid_mumax_minus_mag", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_re = pd.to_numeric(
        out.get("euclid_sersic_re_arcsec", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_ell = pd.to_numeric(
        out.get("euclid_ellipticity", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_vy = pd.to_numeric(
        out.get("euclid_ie_minus_ye", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_yh = pd.to_numeric(
        out.get("euclid_ye_minus_he", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_plp = pd.to_numeric(
        out.get("euclid_point_like_prob", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)
    euc_dmas = pd.to_numeric(
        out.get("euclid_gaia_disp_mas", pd.Series(np.nan, index=out.index)), errors="coerce"
    ).to_numpy(dtype=float)

    pass_euclid_ecore = (
        euc_has
        & (np.isnan(euc_dmas) | (euc_dmas <= 50.0))
        & (np.isnan(euc_mum) | (euc_mum > -2.78))
        & (np.isnan(euc_plp) | (euc_plp < 0.70))
        & (np.isnan(euc_re) | ((euc_re >= 0.03) & (euc_re <= 0.45)))
        & (np.isnan(euc_ell) | (euc_ell <= 0.25))
        & (np.isnan(euc_vy) | ((euc_vy >= 0.20) & (euc_vy <= 0.85)))
        & (np.isnan(euc_yh) | ((euc_yh >= -0.10) & (euc_yh <= 0.45)))
    )
    veto_euclid = euc_has & (~pass_euclid_ecore)

    status = np.full(n, "Gaia_Only_NoExternalImaging", dtype=object)
    status[pass_legacy_ssp] = "Legacy_OldSSP_Survivor"
    status[pass_euclid_ecore & (~veto_legacy)] = "Euclid_OptionE_Survivor"
    status[veto_legacy] = "Vetoed_Legacy_Morph_or_SED"
    status[veto_euclid] = "Vetoed_Euclid_Morph_or_PM"
    status[spec_star] = "Vetoed_Spec_MW_Star"
    status[spec_qso] = "Vetoed_Spec_QSO_AGN"
    status[spec_gal_bg] = "Vetoed_Spec_BgGalaxy"

    out["has_legacy_match"] = ls_has
    out["has_euclid_match"] = euc_has
    out["has_spec_match"] = (desi_zw == 0) | (sdss_cl != "")
    out["spec_local_or_highv_flag"] = spec_local_flag
    out["pass_legacy_ssp"] = pass_legacy_ssp
    out["pass_euclid_ecore"] = pass_euclid_ecore
    out["allsky_vet_status"] = status
    return out


def main() -> None:
    check_storage_budget()
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_parquet(TARGETS_PQ)
    df["source_id"] = df["source_id"].astype(str)
    mask = pd.read_parquet(MASK_PQ)
    area_tot = float(mask["is_lonely_primary"].sum()) * 0.8392936452111669
    logger.info(
        "Phase 7E external cross-match starting for %d targets across %.1f deg^2 "
        "(Tier 1=%d, Tier 2 G<=20.5=%d).",
        len(df),
        area_tot,
        int((df["gaia_ucd_tier"] == "Tier_1_HighProb").sum()),
        int((df["gaia_ucd_tier"] == "Tier_2_Possible").sum()),
    )

    pts = df[["source_id", "ra", "dec"]].copy()

    # 1. Euclid DR1 MER + Morphology (reuses 7D cache + fetches delta)
    euc_m = crossmatch_euclid_with_7d_reuse(df, CKPT_DIR / "s07e_euclid.parquet")
    if not euc_m.empty:
        df = df.merge(euc_m, on="source_id", how="left")

    # 2. DESI DR1 (LSDB HATS)
    desi_m = crossmatch_desi_allsky(pts, CKPT_DIR / "s07e_desi_dr1.parquet")
    if not desi_m.empty:
        df = df.merge(desi_m, on="source_id", how="left")

    # 3. SIMBAD Harvard TAP VOTable UPLOAD
    sim_m = crossmatch_simbad_allsky(pts, CKPT_DIR / "s07e_simbad.parquet")
    if not sim_m.empty:
        df = df.merge(sim_m, on="source_id", how="left")

    # 4. Legacy Survey DR10.1 + unWISE (spatially sorted Q3C NOIRLab TAP, chunk-checkpointed)
    ls_m = crossmatch_legacy_dr10_chunked(df, CKPT_DIR / "s07e_legacy_dr10.parquet")
    if not ls_m.empty:
        df = df.merge(ls_m, on="source_id", how="left")

    # 5. SDSS DR18 SkyServer SQL on unvetoed Northern candidates (Dec > -15)
    prelim = assign_allsky_status(df)
    sdss_pool = prelim[
        prelim["allsky_vet_status"].isin(
            ["Euclid_OptionE_Survivor", "Legacy_OldSSP_Survivor", "Gaia_Only_NoExternalImaging"]
        )
    ][["source_id", "ra", "dec"]].copy()
    sdss_m = crossmatch_sdss_survivors(sdss_pool, CKPT_DIR / "s07e_sdss_dr18.parquet")
    if not sdss_m.empty:
        df = df.merge(sdss_m, on="source_id", how="left")

    # Final unified all-sky vetting classification
    df = assign_allsky_status(df)

    out_pq = S07_DIR / "s07e_allsky_xmatch_enriched_v1_1.parquet"
    df.to_parquet(out_pq, index=False)

    # Summary CSV by (tier x G_bin)
    mag_bins = [
        (14.0, 20.0, "14.0-20.0"),
        (20.0, 20.5, "20.0-20.5"),
        (20.5, 21.0, "20.5-21.0"),
        (21.0, 21.52, "21.0-21.5"),
        (14.0, 21.52, "All (14.0-21.5)"),
    ]
    sum_rows = []
    for tier in ["Tier_1_HighProb", "Tier_2_Possible"]:
        for lo, hi, lbl in mag_bins:
            sub = df[
                (df["gaia_ucd_tier"] == tier) & (df["g_mag_v35"] >= lo) & (df["g_mag_v35"] < hi)
            ]
            if sub.empty:
                continue
            vc = sub["allsky_vet_status"].value_counts().to_dict()
            sum_rows.append(
                {
                    "tier": tier,
                    "g_bin": lbl,
                    "n_targets": len(sub),
                    "n_legacy_matched": int(sub["has_legacy_match"].sum()),
                    "n_euclid_matched": int(sub["has_euclid_match"].sum()),
                    "n_spec_matched": int(sub["has_spec_match"].sum()),
                    "n_euclid_opt_e_surv": int(vc.get("Euclid_OptionE_Survivor", 0)),
                    "n_legacy_ssp_surv": int(vc.get("Legacy_OldSSP_Survivor", 0)),
                    "n_gaia_only_uncovered": int(vc.get("Gaia_Only_NoExternalImaging", 0)),
                    "n_vetoed_spec_gal": int(vc.get("Vetoed_Spec_BgGalaxy", 0)),
                    "n_vetoed_spec_qso": int(vc.get("Vetoed_Spec_QSO_AGN", 0)),
                    "n_vetoed_spec_star": int(vc.get("Vetoed_Spec_MW_Star", 0)),
                    "n_vetoed_euclid": int(vc.get("Vetoed_Euclid_Morph_or_PM", 0)),
                    "n_vetoed_legacy": int(vc.get("Vetoed_Legacy_Morph_or_SED", 0)),
                    "n_spec_local_or_highv": int(sub["spec_local_or_highv_flag"].sum()),
                }
            )
    s_df = pd.DataFrame(sum_rows)
    s_csv = REC_DIR / "s07e_allsky_xmatch_summary.csv"
    s_df.to_csv(s_csv, index=False)
    logger.info("Phase 7E All-Sky External Cross-Match Summary:\n%s", s_df.to_string(index=False))

    # Export prime surviving lonely UCD candidates (Euclid Option E + bright Legacy SSP + local-z)
    prime_mask = (
        (df["allsky_vet_status"] == "Euclid_OptionE_Survivor")
        | ((df["allsky_vet_status"] == "Legacy_OldSSP_Survivor") & (df["g_mag_v35"] <= 20.5))
        | (
            (df["allsky_vet_status"] == "Gaia_Only_NoExternalImaging")
            & (df["g_mag_v35"] <= 20.0)
            & (df["gaia_ucd_tier"] == "Tier_1_HighProb")
        )
        | df["spec_local_or_highv_flag"]
    )
    prime = (
        df[prime_mask].sort_values(["allsky_vet_status", "s_ucd"], ascending=[True, False]).copy()
    )
    keep_p = [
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
            "allsky_vet_status",
            "spec_local_or_highv_flag",
            "euclid_sersic_re_arcsec",
            "euclid_ellipticity",
            "euclid_ie_minus_ye",
            "euclid_ye_minus_he",
            "euclid_gaia_disp_mas",
            "ls_g_minus_r",
            "ls_z_minus_w1_ab",
            "ls_shape_r",
            "desi_spectype",
            "desi_z",
            "sdss_class",
            "sdss_z",
            "simbad_main_id",
            "simbad_otype",
            "is_lonely_strict_1p5rvir",
            "is_lonely_d50_m90",
            "nearest_host_name",
            "nearest_host_d_mpc",
            "nearest_host_sep_rvir",
        ]
        if c in prime.columns
    ]
    p_csv = REC_DIR / "s07e_allsky_prime_candidates_v1_1.csv"
    prime[keep_p].to_csv(p_csv, index=False)

    # Plot 2x2 all-sky census publication figure (fig05_s07e_allsky_lonely_census.png)
    use_paper_style()
    fig = plt.figure(figsize=(14.4, 10.2))
    gs = gridspec.GridSpec(2, 2, wspace=0.26, hspace=0.34)

    # (a) All-sky Mollweide distribution of locked lonely sky & surviving prime candidates
    ax1 = fig.add_subplot(gs[0, 0], projection="mollweide")
    lp = mask[mask["is_lonely_primary"]]
    ra_bg = np.deg2rad(
        np.where(
            lp["ra_deg"].to_numpy() > 180.0,
            lp["ra_deg"].to_numpy() - 360.0,
            lp["ra_deg"].to_numpy(),
        )
    )
    dec_bg = np.deg2rad(lp["dec_deg"].to_numpy())
    ax1.scatter(ra_bg, dec_bg, s=0.35, color="#D9E6F2", alpha=0.5, rasterized=True)

    for st_name, color, sz, lbl in [
        ("Legacy_OldSSP_Survivor", "#E69F00", 4.0, r"Legacy old-SSP ($G\le 20.5$)"),
        ("Gaia_Only_NoExternalImaging", "#009E73", 7.0, r"Gaia-only uncovered ($G\le 20.0$)"),
        ("Euclid_OptionE_Survivor", "#0072B2", 6.5, r"Euclid Option E ($G\le 21.5$)"),
    ]:
        ps = prime[prime["allsky_vet_status"] == st_name]
        if ps.empty:
            continue
        rx = np.deg2rad(
            np.where(ps["ra"].to_numpy() > 180.0, ps["ra"].to_numpy() - 360.0, ps["ra"].to_numpy())
        )
        dy = np.deg2rad(ps["dec"].to_numpy())
        ax1.scatter(
            rx, dy, s=sz, color=color, alpha=0.80, label=f"{lbl} ({len(ps):,})", rasterized=True
        )
    ax1.grid(True, ls=":", alpha=0.4)
    ax1.set_title(r"All-sky lonely census ($22{,}828\,\mathrm{deg}^2$, ICRS Mollweide)")
    ax1.legend(fontsize=9.0, loc="lower left", bbox_to_anchor=(-0.05, -0.22), ncol=1, frameon=True)
    add_panel_label(ax1, "(a)")

    # (b) All-sky Tier 1 magnitude distribution by external vetting outcome
    ax2 = fig.add_subplot(gs[0, 1])
    t1_s = s_df[
        (s_df["tier"] == "Tier_1_HighProb") & (s_df["g_bin"] != "All (14.0-21.5)")
    ].reset_index(drop=True)
    xb = np.arange(len(t1_s))
    w = 0.20
    ax2.bar(xb - 1.5 * w, t1_s["n_targets"], width=w, color="#BDBDBD", label="All Gaia Tier 1")
    ax2.bar(
        xb - 0.5 * w,
        t1_s["n_legacy_ssp_surv"],
        width=w,
        color="#E69F00",
        label="Legacy old-SSP survivor",
    )
    ax2.bar(
        xb + 0.5 * w,
        t1_s["n_euclid_opt_e_surv"],
        width=w,
        color="#0072B2",
        label="Euclid Option E survivor",
    )
    ax2.bar(
        xb + 1.5 * w,
        t1_s["n_gaia_only_uncovered"],
        width=w,
        color="#009E73",
        label="Outside Legacy/Euclid",
    )
    ax2.set_yscale("log")
    ax2.set_xticks(xb)
    ax2.set_xticklabels(t1_s["g_bin"])
    ax2.set_xlabel(r"Gaia $G_{\mathrm{v3.5}}$ magnitude bin")
    ax2.set_ylabel("All-sky candidate count")
    ax2.set_title(r"All-sky Tier 1 counts by external vetting status")
    ax2.legend(fontsize=9.0, loc="upper left", bbox_to_anchor=(0.0, 0.90), frameon=True)
    add_panel_label(ax2, "(b)")

    # (c) All-sky DESI + SDSS spectroscopic redshift distribution of Gaia Tier 1+2 matches
    ax3 = fig.add_subplot(gs[1, 0])
    has_desi_ok = pd.to_numeric(df["desi_zwarn"], errors="coerce").to_numpy(dtype=float) == 0.0
    z_spec = np.where(
        has_desi_ok,
        pd.to_numeric(df["desi_z"], errors="coerce").to_numpy(dtype=float),
        pd.to_numeric(
            df.get("sdss_z", pd.Series(np.nan, index=df.index)), errors="coerce"
        ).to_numpy(dtype=float),
    )
    st_spec = np.where(
        has_desi_ok,
        df["desi_spectype"].fillna("").astype(str).str.upper().to_numpy(),
        df.get("sdss_class", pd.Series("", index=df.index))
        .fillna("")
        .astype(str)
        .str.upper()
        .to_numpy(),
    )
    gal_z = z_spec[(st_spec == "GALAXY") & np.isfinite(z_spec) & (z_spec > 0) & (z_spec < 0.8)]
    qso_z = z_spec[(st_spec == "QSO") & np.isfinite(z_spec) & (z_spec > 0) & (z_spec < 4.0)]
    ax3.hist(
        gal_z,
        bins=40,
        color="#D55E00",
        alpha=0.75,
        label=f"Spec. galaxies ($N={len(gal_z):,}$, med $z={np.median(gal_z):.3f}$)"
        if len(gal_z)
        else "Spec. galaxies (0)",
    )
    ax3.axvline(0.01, color="#0072B2", ls="--", lw=1.6, label=r"Local Universe ($z=0.01$)")
    ax3.set_xlabel("Spectroscopic redshift $z$ (DESI DR1 + SDSS DR18)")
    ax3.set_ylabel("Matched all-sky Tier 1+2 sources")
    ax3.set_title(f"All-sky spectroscopic audit (QSOs: $N={len(qso_z):,}$)")
    ax3.legend(fontsize=9.0, loc="upper right", frameon=True)
    add_panel_label(ax3, "(c)")

    # (d) Spatial uniformity check: Tier 1 density vs Gaia stellar density Sigma_21.5
    ax4 = fig.add_subplot(gs[1, 1])
    t1_pix = df[df["gaia_ucd_tier"] == "Tier_1_HighProb"].groupby("ipix6").size().rename("n_t1")
    m_lp = (
        lp[["ipix6", "sigma_g215_deg2", "ebv_sf11_med"]]
        .merge(t1_pix, on="ipix6", how="left")
        .fillna({"n_t1": 0})
    )
    m_lp["dens_t1"] = m_lp["n_t1"] / 0.8392936452111669
    sig_edges = np.array([0, 3000, 5000, 7500, 10000, 15000, 20000, 30000])
    sc_x, sc_med, sc_p25, sc_p75 = [], [], [], []
    for lo, hi in zip(sig_edges[:-1], sig_edges[1:], strict=True):
        sub_p = m_lp[(m_lp["sigma_g215_deg2"] >= lo) & (m_lp["sigma_g215_deg2"] < hi)]
        if len(sub_p) < 20:
            continue
        sc_x.append(float(sub_p["sigma_g215_deg2"].median()) / 1000.0)
        sc_med.append(float(sub_p["dens_t1"].mean()))
        sc_p25.append(float(sub_p["dens_t1"].quantile(0.25)))
        sc_p75.append(float(sub_p["dens_t1"].quantile(0.75)))
    ax4.plot(sc_x, sc_med, "o-", color="#0072B2", lw=2.2, ms=6.0, label="Mean Tier 1 density")
    ax4.fill_between(
        sc_x, sc_p25, sc_p75, color="#0072B2", alpha=0.18, label="Interquartile range (25--75\\%)"
    )
    ax4.set_xlabel(
        r"Local Gaia DR4 stellar density $\Sigma_\star(G\le 21.5)$ ($10^3\,\mathrm{deg}^{-2}$)"
    )
    ax4.set_ylabel(r"All-sky Gaia Tier 1 density ($\mathrm{deg}^{-2}$)")
    ax4.set_title("Stellar-density stability across locked clean sky")
    ax4.legend(fontsize=9.0, loc="upper left", bbox_to_anchor=(0.0, 0.90), frameon=True)
    add_panel_label(ax4, "(d)")

    fig_path = FIG_DIR / "fig05_s07e_allsky_lonely_census.png"
    save_png(fig, fig_path)

    used_gb = check_storage_budget()
    record_outputs(outputs=[out_pq, s_csv, p_csv, fig_path], inputs=[TARGETS_PQ, MASK_PQ])
    logger.info(
        "Completed Phase 7E all-sky external cross-match -> %s (prime=%d, disk=%.2f GiB / 30 GiB).",
        fig_path,
        len(prime),
        used_gb,
    )


if __name__ == "__main__":
    main()
