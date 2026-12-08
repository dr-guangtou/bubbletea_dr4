"""Stage 4B (Part 2): Layer L4 Archival Vetoes & Nearest-Galaxy Environment Audit.

Runs on ``s04b_bright_option_d_v1.parquet`` (all bright 14.0 <= G_v3.5 <= 20.0 Option D
survivors across the 14,850.2 deg^2 primary lonely sky):
1. DESI DR1 (``desi_dr1_zcat`` via LSDB HATS, 1.5" radius):
   - Vetoes confirmed z > 0.01 galaxies, QSOs, and standard MW stars (|v| <= 250 km/s).
   - Explicitly PRESERVES ``SPECTYPE == 'STAR'`` with v > 250 km/s as high-priority
     candidates (Redrock misclassifies local old-stellar GCs/UCDs as K stars).
2. SIMBAD Harvard TAP VOTable bulk UPLOAD (2.5" radius, ~1 s per 1,000 coords):
   - Vetoes confirmed stars, WDs, QSOs/AGN, and z > 0.01 galaxies.
   - Preserves known UCDs / GCs / unresolved extragalactic compact candidates.
3. SDSS DR18 SkyServer ``SpecObj`` SQL cross-match (2.0" radius) on remaining unvetoed
   Northern/equatorial survivors (Dec > -15 deg).
4. Nearest-galaxy environment audit against:
   - Stage 3 unified D <= 30 Mpc massive-galaxy census (1,734 galaxies >= 0.1 MW):
     exact angular separation, projected kpc, and R_vir multiple.
   - Local SGA-2020 catalog (383,620 galaxies): exact separation in arcmin and R_26 = D_26 / 2,
     flagging sources superposed on background large galaxies (sep < 1.5 R_26).
5. Produces clean ranked bright lonely-UCD shortlist for Stage 5A DataLink & cutout vetting.
"""

from __future__ import annotations

import io
import logging
import time
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
import requests
import yaml
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.io.votable import from_table, writeto
from astropy.table import Table

from bubbletea_dr4.access import check_storage_budget, crossmatch_points_to_lsdb
from bubbletea_dr4.config import CONFIG_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

BRIGHT_STORAGE_DIR = STORAGE_DIR / "s04_bright"
C_KMS = 299792.458

SIMBAD_STAR_TYPES = {
    "*",
    "**",
    "V*",
    "PM*",
    "WD*",
    "WD?",
    "LM*",
    "BD*",
    "RGB*",
    "HB*",
    "RR*",
    "Cep",
    "EB*",
    "SB*",
    "CV*",
    "Y*O",
    "Y*?",
    "Em*",
    "Be*",
    "WR*",
    "PN",
    "PN?",
    "Pl",
    "C*",
    "S*",
    "Pe*",
    "LP*",
    "Mi*",
    "AB*",
    "HS*",
    "BY*",
    "RS*",
    "El*",
    "a2*",
    "bC*",
    "dS*",
    "gD*",
    "Er*",
    "Ro*",
    "Pr*",
    "TT*",
    "Or*",
    "Fl*",
}
SIMBAD_QSO_TYPES = {"QSO", "QSO?", "AGN", "AGN?", "Sy1", "Sy2", "SyG", "BLL", "Bla", "BCl"}
SIMBAD_GAL_TYPES = {
    "G",
    "GiG",
    "GiP",
    "GiC",
    "BiC",
    "IG",
    "PaG",
    "LSB",
    "bCG",
    "H2G",
    "EmG",
    "SBG",
    "LIN",
    "rG",
}


def crossmatch_simbad_upload(
    df: pd.DataFrame,
    radius_arcsec: float = 2.5,
    chunk_size: int = 800,
    cache_path: Path | None = None,
) -> pd.DataFrame:
    """Bulk cross-match coordinates against SIMBAD Harvard TAP via VOTable UPLOAD."""
    if cache_path is not None and cache_path.exists():
        out = pd.read_parquet(cache_path)
        out["source_id"] = out["source_id"].astype(str)
        return out

    sub = df[["source_id", "ra", "dec"]].drop_duplicates("source_id").reset_index(drop=True)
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
                    part = pd.read_csv(io.StringIO(text), dtype={"source_id": str})
                    parts.append(part)
                break
            except Exception as exc:
                if attempt == 3:
                    logger.warning("SIMBAD upload chunk %d failed (%s)", start, exc)
                else:
                    time.sleep(2.5 * (attempt + 1))
        logger.info(
            "SIMBAD Harvard UPLOAD %d-%d / %d done",
            start + 1,
            min(start + chunk_size, len(sub)),
            len(sub),
        )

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
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        out.to_parquet(cache_path, index=False)
    return out


def crossmatch_sdss_dr18_sql(
    df: pd.DataFrame,
    radius_arcsec: float = 2.0,
    cache_path: Path | None = None,
) -> pd.DataFrame:
    """Query SDSS DR18 SkyServer SpecObj for Northern/equatorial unvetoed candidates."""
    if cache_path is not None and cache_path.exists():
        out = pd.read_parquet(cache_path)
        out["source_id"] = out["source_id"].astype(str)
        return out

    sub = (
        df[df["dec"] > -15.0][["source_id", "ra", "dec"]]
        .drop_duplicates("source_id")
        .reset_index(drop=True)
    )
    if sub.empty:
        return pd.DataFrame(
            columns=[
                "source_id",
                "sdss_specobjid",
                "sdss_class",
                "sdss_subclass",
                "sdss_z",
                "sdss_sep_arcsec",
            ]
        )

    rad_deg = radius_arcsec / 3600.0
    rows_out: list[dict[str, Any]] = []
    # Batch 45 coordinates per SQL OR query (~0.8s each)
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
            except Exception as exc:
                if attempt == 2:
                    logger.warning("SDSS chunk %d failed (%s)", start, exc)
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
    if not out.empty:
        out = out.sort_values("sdss_sep_arcsec").drop_duplicates("source_id").reset_index(drop=True)
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        out.to_parquet(cache_path, index=False)
    return out


def compute_nearest_galaxy_audit(df: pd.DataFrame, sga_path: Path) -> pd.DataFrame:
    """Compute exact angular, physical (kpc), R_vir, and SGA-2020 R_26 proximity metrics."""
    out = df.copy()
    c_cand = SkyCoord(
        out["ra"].to_numpy(dtype=np.float64) * u.deg, out["dec"].to_numpy(dtype=np.float64) * u.deg
    )

    # 1. Unified Stage 3 massive galaxy census (1,734 galaxies >= 0.1 MW within D <= 30 Mpc)
    # Find the truly closest halo in units of its Stage 3 exclusion radius (max(200 kpc, 1 R_vir))
    gal = pd.read_parquet(STORAGE_DIR / "isolation" / "s03_massive_galaxies_d30mpc_v1.parquet")
    c_ra = np.radians(out["ra"].to_numpy(dtype=np.float64))
    c_dec = np.radians(out["dec"].to_numpy(dtype=np.float64))
    g_ra = np.radians(gal["ra_deg"].to_numpy(dtype=np.float64))
    g_dec = np.radians(gal["dec_deg"].to_numpy(dtype=np.float64))
    g_dist = gal["dist_mpc"].to_numpy(dtype=np.float64)
    g_r200 = gal["r200_kpc"].to_numpy(dtype=np.float64)
    g_rexcl = gal["r_excl_1rvir_kpc"].to_numpy(dtype=np.float64)

    c_vec = np.column_stack(
        [np.cos(c_dec) * np.cos(c_ra), np.cos(c_dec) * np.sin(c_ra), np.sin(c_dec)]
    )
    g_vec = np.column_stack(
        [np.cos(g_dec) * np.cos(g_ra), np.cos(g_dec) * np.sin(g_ra), np.sin(g_dec)]
    )
    cos_sep = np.clip(c_vec @ g_vec.T, -1.0, 1.0)
    sep_rad = np.arccos(cos_sep)
    sep_kpc_mat = sep_rad * (g_dist[None, :] * 1000.0)
    ratio_mat = sep_kpc_mat / np.maximum(g_rexcl[None, :], 1.0)
    idx_g = np.argmin(ratio_mat, axis=1)
    row_idx = np.arange(len(out))

    g_match = gal.iloc[idx_g].reset_index(drop=True)
    sep_deg = np.degrees(sep_rad[row_idx, idx_g])
    sep_kpc = sep_kpc_mat[row_idx, idx_g]
    r200_kpc = g_r200[idx_g]
    out["nearest_massive_name"] = g_match["name"].astype(str).to_numpy()
    out["nearest_massive_dist_mpc"] = g_dist[idx_g]
    out["nearest_massive_sep_arcmin"] = sep_deg * 60.0
    out["nearest_massive_sep_kpc"] = sep_kpc
    out["nearest_massive_sep_rvir"] = sep_kpc / np.maximum(r200_kpc, 1.0)

    # 2. Local SGA-2020 (383,620 large galaxies) -> catch H II clumps/nuclei of D>30 Mpc spirals
    if sga_path.exists():
        with fits.open(sga_path) as hdul:
            sga_d = hdul[1].data
            s_ra = np.asarray(sga_d["RA"], dtype=np.float64)
            s_dec = np.asarray(sga_d["DEC"], dtype=np.float64)
            s_d26 = np.asarray(sga_d["D26"], dtype=np.float64)
            s_z = np.asarray(sga_d["Z_LEDA"], dtype=np.float64)
            s_name = np.asarray(sga_d["GALAXY"]).astype(str)
            s_morph = np.asarray(sga_d["MORPHTYPE"]).astype(str)
        ok = np.isfinite(s_ra) & np.isfinite(s_dec)
        c_sga = SkyCoord(s_ra[ok] * u.deg, s_dec[ok] * u.deg)
        idx_s, sep_s, _ = c_cand.match_to_catalog_sky(c_sga)
        s_d26_m = np.where(
            np.isfinite(s_d26[ok][idx_s]) & (s_d26[ok][idx_s] > 0), s_d26[ok][idx_s], 0.5
        )
        r26_arcmin = 0.5 * s_d26_m
        out["nearest_sga_name"] = s_name[ok][idx_s]
        out["nearest_sga_morph"] = s_morph[ok][idx_s]
        out["nearest_sga_z"] = s_z[ok][idx_s]
        out["nearest_sga_d26_arcmin"] = s_d26_m
        out["nearest_sga_sep_arcmin"] = sep_s.arcmin
        out["nearest_sga_sep_r26"] = sep_s.arcmin / np.maximum(r26_arcmin, 0.05)
    else:
        out["nearest_sga_sep_r26"] = np.nan
    return out


def main() -> None:
    cfg_path = CONFIG_DIR / "runs" / "s04_lonely_search" / "s04b_full_bright_v1.yaml"
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    v_cfg = cfg["archival_vetoes"]
    check_storage_budget(max_gb=float(v_cfg["storage_budget_gb"]))

    in_pq = BRIGHT_STORAGE_DIR / "s04b_bright_option_d_v1.parquet"
    df = pd.read_parquet(in_pq)
    df["source_id"] = df["source_id"].astype(str)
    logger.info("Loaded %d Stage 4B bright (G <= 20.0) Option D survivors", len(df))

    # 1. DESI DR1 cross-match via LSDB HATS
    desi_ckpt = BRIGHT_STORAGE_DIR / "s04b_veto_desi_dr1_v1.parquet"
    if desi_ckpt.exists():
        desi_xm = pd.read_parquet(desi_ckpt)
        desi_xm["source_id"] = desi_xm["source_id"].astype(str)
    else:
        desi_xm = crossmatch_points_to_lsdb(
            df[["source_id", "ra", "dec"]],
            "desi_dr1_zcat",
            columns=["TARGETID", "Z", "ZWARN", "SPECTYPE", "SUBTYPE", "OBJTYPE"],
            radius_arcsec=float(v_cfg["desi_match_radius_arcsec"]),
        )
        if not desi_xm.empty:
            desi_xm["source_id"] = desi_xm["source_id"].astype(str)
            desi_xm = desi_xm.drop_duplicates("source_id")
            rename_d = {
                c: f"desi_{c.lower()}"
                for c in desi_xm.columns
                if c not in {"source_id", "ra", "dec", "_dist_arcsec"}
            }
            desi_xm = desi_xm.rename(columns=rename_d)
        desi_xm.to_parquet(desi_ckpt, index=False)

    if not desi_xm.empty:
        desi_xm = desi_xm.rename(
            columns={
                c: c[:-3] if (c.startswith("desi_") and c.endswith("_ls")) else c
                for c in desi_xm.columns
            }
        )
        keep_d = ["source_id", *[c for c in desi_xm.columns if c.startswith("desi_")]]
        df = df.merge(desi_xm[keep_d], on="source_id", how="left")
    else:
        for col in ("desi_spectype", "desi_z", "desi_zwarn"):
            df[col] = np.nan

    # 2. SIMBAD Harvard TAP bulk UPLOAD cross-match
    sim_df = crossmatch_simbad_upload(
        df,
        radius_arcsec=float(v_cfg["simbad_match_radius_arcsec"]),
        cache_path=BRIGHT_STORAGE_DIR / "s04b_veto_simbad_v1.parquet",
    )
    if not sim_df.empty:
        df = df.merge(sim_df, on="source_id", how="left")
    else:
        for col in ("simbad_main_id", "simbad_otype", "simbad_z", "simbad_sep_arcsec"):
            df[col] = np.nan

    # 3. Nearest-galaxy environment audit (1,734 massive galaxies + 383k SGA-2020)
    df = compute_nearest_galaxy_audit(df, Path(v_cfg["sga2020_fits"]).expanduser())

    # Preliminary DESI + SIMBAD + SGA veto flags before querying SDSS DR18 (cuts SDSS load!)
    z_cut = float(v_cfg["extragalactic_z_veto_min"])
    v_keep = float(v_cfg["desi_high_velocity_star_preserve_kms"])

    desi_sp = df["desi_spectype"].fillna("").astype(str).str.upper()
    desi_z = pd.to_numeric(df["desi_z"], errors="coerce")
    desi_zw = pd.to_numeric(df["desi_zwarn"], errors="coerce").fillna(99)
    desi_good = (desi_zw == 0) & desi_z.notna()
    desi_veto_gal = desi_good & (desi_sp == "GALAXY") & (desi_z >= z_cut)
    desi_veto_qso = desi_good & (desi_sp == "QSO")
    desi_veto_star = desi_good & (desi_sp == "STAR") & ((desi_z.abs() * C_KMS) <= v_keep)
    desi_highv_star = desi_good & (desi_sp == "STAR") & ((desi_z * C_KMS) > v_keep)
    desi_lowz_gal = desi_good & (desi_sp == "GALAXY") & (desi_z > 0.0005) & (desi_z < z_cut)

    sim_ot = df["simbad_otype"].fillna("").astype(str).str.strip()
    sim_z = pd.to_numeric(df["simbad_z"], errors="coerce")
    sim_veto_star = sim_ot.isin(SIMBAD_STAR_TYPES)
    sim_veto_qso = sim_ot.isin(SIMBAD_QSO_TYPES)
    sim_veto_gal = sim_ot.isin(SIMBAD_GAL_TYPES) & (sim_z.isna() | (sim_z >= z_cut))

    # SGA-2020 background/intermediate galaxy host superposition veto (sep < 1.5 R_26)
    sga_r26 = pd.to_numeric(df["nearest_sga_sep_r26"], errors="coerce")
    sga_z = pd.to_numeric(df["nearest_sga_z"], errors="coerce")
    veto_sga_host = sga_r26.notna() & (sga_r26 < 1.5) & (sga_z.isna() | (sga_z >= 0.005))

    # Euclid veto where covered (if Option E evaluated and unambiguously rejected)
    if "pass_option_e" in df.columns and "euclid_has_match" in df.columns:
        veto_euclid = (
            df["in_euclid_dr1"].fillna(False)
            & df["euclid_has_match"].fillna(False)
            & (~df["pass_option_e"].fillna(False))
        )
    else:
        veto_euclid = pd.Series(False, index=df.index)

    pre_unvetoed = ~(
        desi_veto_gal
        | desi_veto_qso
        | desi_veto_star
        | sim_veto_star
        | sim_veto_qso
        | sim_veto_gal
        | veto_sga_host
        | veto_euclid
    )
    logger.info(
        "After DESI + SIMBAD + SGA-2020 + Euclid vetoes: %d / %d remain; querying SDSS DR18...",
        int(pre_unvetoed.sum()),
        len(df),
    )

    # 4. SDSS DR18 SpecObj cross-match on remaining Northern/equatorial survivors
    sdss_df = crossmatch_sdss_dr18_sql(
        df[pre_unvetoed],
        radius_arcsec=float(v_cfg["sdss_match_radius_arcsec"]),
        cache_path=BRIGHT_STORAGE_DIR / "s04b_veto_sdss_dr18_v1.parquet",
    )
    if not sdss_df.empty:
        df = df.merge(sdss_df, on="source_id", how="left")
    else:
        for col in ("sdss_specobjid", "sdss_class", "sdss_subclass", "sdss_z", "sdss_sep_arcsec"):
            df[col] = np.nan

    sdss_cl = df["sdss_class"].fillna("").astype(str).str.upper()
    sdss_z = pd.to_numeric(df["sdss_z"], errors="coerce")
    sdss_veto_gal = (sdss_cl == "GALAXY") & (sdss_z >= z_cut)
    sdss_veto_qso = sdss_cl == "QSO"
    sdss_veto_star = (sdss_cl == "STAR") & ((sdss_z.abs() * C_KMS) <= v_keep)
    sdss_highv_star = (sdss_cl == "STAR") & ((sdss_z * C_KMS) > v_keep)
    sdss_lowz_gal = (sdss_cl == "GALAXY") & (sdss_z > 0.0005) & (sdss_z < z_cut)

    # Assign transparent primary L4 veto reason
    reason = np.full(len(df), "unvetoed_candidate", dtype=object)
    reason[veto_euclid.to_numpy(dtype=bool)] = "veto_euclid_vis_morphology_or_motion"
    reason[veto_sga_host.to_numpy(dtype=bool)] = "veto_sga2020_galaxy_superposition"
    reason[(sim_veto_star | sim_veto_qso | sim_veto_gal).to_numpy(dtype=bool)] = (
        "veto_simbad_known_contaminant"
    )
    reason[(sdss_veto_gal | sdss_veto_qso | sdss_veto_star).to_numpy(dtype=bool)] = (
        "veto_sdss_dr18_spec"
    )
    reason[(desi_veto_gal | desi_veto_qso | desi_veto_star).to_numpy(dtype=bool)] = (
        "veto_desi_dr1_spec"
    )
    df["l4_status"] = reason
    df["l4_pass"] = df["l4_status"] == "unvetoed_candidate"
    df["l4_flag_highv_star"] = (desi_highv_star | sdss_highv_star).to_numpy(dtype=bool)
    df["l4_flag_lowz_spec"] = (desi_lowz_gal | sdss_lowz_gal).to_numpy(dtype=bool)

    out_pq = BRIGHT_STORAGE_DIR / "s04b_bright_l4_vetted_v1.parquet"
    df.to_parquet(out_pq, index=False)

    # Save breakdown table & top shortlist CSV
    rec_dir = RECORDS_DIR / "s04_lonely_search"
    rec_dir.mkdir(parents=True, exist_ok=True)
    breakdown = df["l4_status"].value_counts().rename_axis("l4_status").reset_index(name="count")
    breakdown["fraction"] = breakdown["count"] / max(len(df), 1)
    bd_csv = rec_dir / "s04b_l4_veto_breakdown.csv"
    breakdown.to_csv(bd_csv, index=False)

    survivors = df[df["l4_pass"]].sort_values(
        ["l4_flag_lowz_spec", "l4_flag_highv_star", "in_euclid_dr1", "g_mag_v35"],
        ascending=[False, False, False, True],
    )
    surv_cols = [
        c
        for c in [
            "source_id",
            "ra",
            "dec",
            "g_mag_v35",
            "bp_rp",
            "flux_excess_delta",
            "astrometric_gof_al",
            "astrometric_excess_noise",
            "ls_type",
            "ls_shape_r",
            "ls_g_minus_r_0",
            "ls_r_minus_z_0",
            "is_lonely_strict",
            "pass_selector_v2_compact",
            "in_euclid_dr1",
            "pass_option_e",
            "pass_option_e_core",
            "euclid_mumax_minus_mag",
            "euclid_sersic_re_arcsec",
            "l4_flag_lowz_spec",
            "l4_flag_highv_star",
            "desi_spectype",
            "desi_z",
            "sdss_class",
            "sdss_z",
            "simbad_main_id",
            "simbad_otype",
            "nearest_massive_name",
            "nearest_massive_dist_mpc",
            "nearest_massive_sep_kpc",
            "nearest_massive_sep_rvir",
            "nearest_sga_name",
            "nearest_sga_sep_r26",
        ]
        if c in survivors.columns
    ]
    surv_csv = rec_dir / "s04b_bright_l4_survivors.csv"
    survivors[surv_cols].to_csv(surv_csv, index=False)

    logger.info("Stage 4B L4 Veto Breakdown:\n%s", breakdown.to_string(index=False))
    logger.info(
        "Unvetoed bright lonely-UCD candidates for Stage 5A: %d "
        "(low-z spec=%d, high-v STAR=%d, Euclid Option E=%d)",
        len(survivors),
        int(survivors["l4_flag_lowz_spec"].sum()),
        int(survivors["l4_flag_highv_star"].sum()),
        int(survivors["pass_option_e"].fillna(False).sum())
        if "pass_option_e" in survivors.columns
        else 0,
    )
    record_outputs(
        outputs=[bd_csv, surv_csv, out_pq],
        inputs=[cfg_path, in_pq],
    )


if __name__ == "__main__":
    main()
