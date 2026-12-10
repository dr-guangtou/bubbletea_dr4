"""Phase 7F-1: Broadband Flat-Prior EAZY Screening of All 267 Lonely Euclid E_core Candidates.

Screens all 267 ``v1.2+`` Gaia-vetoed, strict ``1.5 R_vir`` lonely, ``Tier_1_HighProb``
candidates satisfying the Fornax-calibrated Euclid ``Option E_core`` box
(``G - I_E <= 1.45``, ``Re <= 0.35"``, ``MUMAX_MINUS_MAG <= -1.60``, ``e <= 0.25``,
``Y_E - H_E in [-0.15, 0.45]``) and Legacy local-SSP colors (where Legacy DR10 exists):

1. Fetches exact Euclid DR1 MER total/template-fitted fluxes (VIS, Y_E, J_E, H_E),
   ``tile_index``, and Euclid PHZ ``phz_median`` / ``phz_mode_1`` from ESA Euclid TAP.
2. Uses existing Legacy DR10 + unWISE fluxes (``156`` sources) and queries MAST
   Pan-STARRS1 DR2 mean Kron/PSF photometry (``111`` Euclid-North sources without
   Legacy DR10) so 100% of all 267 candidates have optical + NIR SEDs (0.4-4.6 um).
3. Runs the Stage 6 calibrated flat-prior EAZY engine (``apply_prior=False``,
   ``Z_MAX=1.000``, ``Z_STEP=0.002``) with built-in PHOENIX stellar template fitting
   (``run_phoenix=True``) and calibrated posterior scaling ``gamma`` from Stage 6B.
4. Identifies every brand-new Local-Universe UCD Gold Finalist (``P(z < 0.05) >= 0.05``
   or ``z_map < 0.06`` or ``z_med < 0.07``) for deep Stage 7F-2 102-channel SPHEREx
   forced spectrophotometry and Euclid DR1 MER VIS 2-D structural modeling.

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07f_1_euclid_ecore_267_screen_v1.parquet``
  - ``records/s07_allsky_census/s07f_1_euclid_ecore_267_screen.csv``
"""

from __future__ import annotations

import concurrent.futures
import io
import logging
import sys
import time
from typing import Any

import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord

from bubbletea_dr4.access import check_storage_budget
from bubbletea_dr4.config import PROJECT_ROOT, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.provenance import record_outputs

sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "s06_photoz_structure"))
from run_s06b_eazy_photoz import (  # noqa: E402
    BAND_WL_UM,
    deredden_factor,
    load_manifest,
    run_one_eazy_config,
    summarize_pdf_table,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07f_1_screen")

S07_DIR = STORAGE_DIR / "s07_allsky"
S06_DIR = STORAGE_DIR / "s06_photoz"
REC_DIR = RECORDS_DIR / "s07_allsky_census"

IN_V1_2_PQ = S07_DIR / "s07e_allsky_xmatch_enriched_v1_2.parquet"
S06D_PQ = S06_DIR / "s06d_unified_assessment_v1.parquet"
MER_CACHE_PQ = S07_DIR / "s07f_1_euclid_mer_267_v1.parquet"
PS1_CACHE_PQ = S07_DIR / "s07f_1_ps1_north_111_v1.parquet"
OUT_PQ = S07_DIR / "s07f_1_euclid_ecore_267_screen_v1.parquet"

EUCLID_TAP_SYNC = "https://eas.esac.esa.int/tap-server/tap/sync"
MAST_PS1_CONE = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"

# Calibrated posterior temperature from Stage 6B (no-SPHEREx broadband EAZY calibration)
STAGE6_GAMMA_BROADBAND = 0.65


def tap_csv(url: str, adql: str, *, timeout: int = 90, retries: int = 4) -> pd.DataFrame:
    """Execute synchronous TAP CSV query with polite retries."""
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            resp = requests.post(
                url,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                headers={"Connection": "close"},
                timeout=timeout,
            )
            if resp.status_code in {429, 500, 502, 503, 504}:
                raise requests.HTTPError(f"HTTP {resp.status_code}: {resp.text[:160]}")
            resp.raise_for_status()
            txt = resp.text.strip()
            return pd.read_csv(io.StringIO(txt)) if txt else pd.DataFrame()
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(min(2.0**attempt, 15.0))
    raise RuntimeError(f"TAP query failed: {last_err}")


def select_267_strict_ecore_pool() -> pd.DataFrame:
    """Select the exact 267 v1.2+ strict-1.5Rvir Tier 1 Euclid Option E_core candidates."""
    df = pd.read_parquet(IN_V1_2_PQ)
    s6 = pd.read_parquet(S06D_PQ)
    s6_ids = set(s6["source_id"].astype(str))

    euc = df[
        (df["allsky_vet_status_v1_2"] == "Euclid_OptionE_Survivor")
        & df["is_lonely_strict_1p5rvir"].astype(bool)
        & (df["gaia_ucd_tier_v1_2"] == "Tier_1_HighProb")
    ].copy()
    euc["source_id"] = euc["source_id"].astype(str)
    euc["g_minus_ie"] = euc["phot_g_mean_mag"] - euc["euclid_ie_mag"]
    euc["in_stage6"] = euc["source_id"].isin(s6_ids)

    m_ecore = (
        (euc["g_minus_ie"] <= 1.45)
        & (euc["euclid_sersic_re_arcsec"] <= 0.35)
        & (euc["euclid_mumax_minus_mag"] <= -1.60)
        & (euc["euclid_ellipticity"] <= 0.25)
        & euc["euclid_ye_minus_he"].between(-0.15, 0.45)
    )
    m_leg = (~euc["has_legacy_match"].astype(bool)) | (
        euc["ls_g_minus_r"].between(0.40, 0.95)
        & euc["ls_r_minus_z"].between(0.25, 0.75)
        & (euc["ls_z_minus_w1_ab"].isna() | (euc["ls_z_minus_w1_ab"] <= 0.15))
        & (euc["ls_w1_minus_w2_vega"].isna() | (euc["ls_w1_minus_w2_vega"] <= 0.35))
    )
    pool = euc[m_ecore & m_leg].copy().reset_index(drop=True)
    logger.info(
        "Selected %d strict Option E_core + Tier 1 + v1.2+ + 1.5 Rvir candidates "
        "(%d with Legacy DR10, %d Euclid-North w/o Legacy, %d already in Stage 6).",
        len(pool),
        int(pool["has_legacy_match"].astype(bool).sum()),
        int((~pool["has_legacy_match"].astype(bool)).sum()),
        int(pool["in_stage6"].sum()),
    )
    return pool


def fetch_or_load_euclid_mer_phz(pool: pd.DataFrame) -> pd.DataFrame:
    """Fetch exact Euclid DR1 MER fluxes + tile_index + PHZ median/mode for all 267 targets."""
    if MER_CACHE_PQ.exists():
        mer = pd.read_parquet(MER_CACHE_PQ)
        if len(mer) >= len(pool) - 2:
            logger.info("Loaded cached Euclid MER+PHZ table: %d rows", len(mer))
            return mer

    oids = sorted(pool["euclid_object_id"].dropna().astype("int64").unique().tolist())
    mer_frames, phz_frames = [], []
    batch = 90
    for i in range(0, len(oids), batch):
        id_str = ", ".join(str(x) for x in oids[i : i + batch])
        adql_mer = f"""
        SELECT object_id, tile_index,
               flux_detection_total, fluxerr_detection_total,
               flux_y_templfit, fluxerr_y_templfit,
               flux_j_templfit, fluxerr_j_templfit,
               flux_h_templfit, fluxerr_h_templfit,
               flux_vis_sersic, fluxerr_vis_sersic
        FROM dr1.mer_catalogue_wide_survey
        WHERE object_id IN ({id_str})
        """
        mer_frames.append(tap_csv(EUCLID_TAP_SYNC, adql_mer))
        adql_phz = f"""
        SELECT object_id, phz_median, phz_mode_1, phz_mode_1_area, phz_flags
        FROM dr1.phz_photo_z_wide
        WHERE object_id IN ({id_str})
        """
        phz_frames.append(tap_csv(EUCLID_TAP_SYNC, adql_phz))
        logger.info(
            "Fetched Euclid MER+PHZ batch %d/%d", i // batch + 1, (len(oids) - 1) // batch + 1
        )

    mer_df = pd.concat(mer_frames, ignore_index=True).drop_duplicates("object_id")
    phz_df = pd.concat(phz_frames, ignore_index=True).drop_duplicates("object_id")
    out = mer_df.merge(phz_df, on="object_id", how="left")
    out["object_id"] = out["object_id"].astype("int64")
    out.to_parquet(MER_CACHE_PQ, index=False)
    logger.info("Saved %d Euclid MER+PHZ rows to %s", len(out), MER_CACHE_PQ)
    return out


def _query_one_ps1(rec: tuple[str, float, float]) -> dict[str, Any]:
    """Query MAST Pan-STARRS1 DR2 mean photometry for one Euclid-North target."""
    sid, ra, dec = rec
    out: dict[str, Any] = {"source_id": sid}
    for b in ("g", "r", "i", "z", "y"):
        out[f"f_ps1_{b}_ujy"] = np.nan
        out[f"e_ps1_{b}_ujy"] = np.nan
    if dec <= -28.0:
        return out
    for attempt in range(3):
        try:
            resp = requests.get(
                MAST_PS1_CONE,
                params={"ra": ra, "dec": dec, "radius": 2.0 / 3600.0},
                headers={"Connection": "close"},
                timeout=30,
            )
            if resp.status_code == 200 and len(resp.text.splitlines()) > 1:
                ps = pd.read_csv(io.StringIO(resp.text))
                c0 = SkyCoord(ra * u.deg, dec * u.deg)
                c1 = SkyCoord(ps["raMean"].to_numpy() * u.deg, ps["decMean"].to_numpy() * u.deg)
                seps = c0.separation(c1).arcsec
                p0 = ps.iloc[int(np.argmin(seps))]
                for b in ("g", "r", "i", "z", "y"):
                    mag = float(p0.get(f"{b}MeanKronMag", -999))
                    err = float(p0.get(f"{b}MeanKronMagErr", -999))
                    if not (10.0 < mag < 24.0):
                        mag = float(p0.get(f"{b}MeanPSFMag", -999))
                        err = float(p0.get(f"{b}MeanPSFMagErr", -999))
                    if 10.0 < mag < 24.0:
                        f_ujy = 10.0 ** ((23.9 - mag) / 2.5)
                        e_mag = max(err, 0.02) if (0.0 < err < 1.0) else 0.05
                        out[f"f_ps1_{b}_ujy"] = f_ujy
                        out[f"e_ps1_{b}_ujy"] = f_ujy * (np.log(10.0) / 2.5) * e_mag
            return out
        except Exception:  # noqa: BLE001
            time.sleep(1.5 * (attempt + 1))
    return out


def fetch_or_load_ps1_north(pool: pd.DataFrame) -> pd.DataFrame:
    """Fetch Pan-STARRS1 DR2 optical photometry for Euclid candidates lacking Legacy DR10."""
    need = pool[~pool["has_legacy_match"].astype(bool)]
    if PS1_CACHE_PQ.exists():
        ps = pd.read_parquet(PS1_CACHE_PQ)
        ps["source_id"] = ps["source_id"].astype(str)
        if len(ps) >= len(need):
            logger.info("Loaded cached PS1 optical photometry: %d rows", len(ps))
            return ps

    tasks = [(str(r.source_id), float(r.ra), float(r.dec)) for r in need.itertuples()]
    logger.info("Querying MAST Pan-STARRS1 DR2 for %d Euclid-North candidates...", len(tasks))
    rows: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for res in ex.map(_query_one_ps1, tasks):
            rows.append(res)
    ps_df = pd.DataFrame(rows)
    ps_df.to_parquet(PS1_CACHE_PQ, index=False)
    n_hit = int(ps_df["f_ps1_r_ujy"].notna().sum())
    logger.info("Saved PS1 table (%d/%d with r-band) to %s", n_hit, len(ps_df), PS1_CACHE_PQ)
    return ps_df


def build_eazy_phot_table(
    merged: pd.DataFrame, manifest: dict[str, Any]
) -> tuple[pd.DataFrame, dict[str, int], list[str]]:
    """Convert Legacy DR10 + PS1 + Euclid VIS/Y/J/H + unWISE to dereddened AB uJy for EAZY."""
    std_ids = manifest["standard_ids"]
    use_bands = [
        "decam_g",
        "decam_r",
        "decam_i",
        "decam_z",
        "ps1_g",
        "ps1_r",
        "ps1_i",
        "ps1_z",
        "ps1_y",
        "euclid_vis",
        "euclid_y",
        "euclid_j",
        "euclid_h",
        "wise_w1",
        "wise_w2",
    ]
    band_to_fid = {b: int(std_ids[b]) for b in use_bands}

    rows: list[dict[str, Any]] = []
    for idx_obj, r in merged.iterrows():
        ebv = float(r["ebv_sf11_med"]) if pd.notna(r.get("ebv_sf11_med")) else 0.02
        rd: dict[str, Any] = {
            "id": int(idx_obj) + 1,
            "source_id": str(r["source_id"]),
            "group": "S07F_Euclid_Ecore",
            "sample_role": "candidate",
            "z_spec": -1.0,
        }
        for b in use_bands:
            rd[f"f_{b}"] = -99.0
            rd[f"e_{b}"] = -99.0

        # 1. Legacy DR10 g, r, i, z (AB mag -> uJy; ls_*_ab already MW-dereddened)
        has_ls = bool(r["has_legacy_match"]) and pd.notna(r.get("ls_r_ab"))
        if has_ls:
            for b in ("g", "r", "i", "z"):
                mag = float(r.get(f"ls_{b}_ab", np.nan))
                snr = float(r.get(f"ls_{b}_snr", np.nan))
                if np.isfinite(mag) and 10.0 < mag < 26.0:
                    f_ujy = 10.0 ** ((23.9 - mag) / 2.5)
                    e_stat = (f_ujy / snr) if (np.isfinite(snr) and snr > 1.0) else (0.10 * f_ujy)
                    rd[f"f_decam_{b}"] = f_ujy
                    rd[f"e_decam_{b}"] = float(np.hypot(e_stat, 0.03 * f_ujy))
            for b in ("w1", "w2"):
                mag = float(r.get(f"ls_{b}_ab", np.nan))
                snr = float(r.get(f"ls_{b}_snr", np.nan))
                if np.isfinite(mag) and 10.0 < mag < 24.0 and np.isfinite(snr) and snr >= 3.0:
                    f_ujy = 10.0 ** ((23.9 - mag) / 2.5)
                    e_stat = f_ujy / snr
                    rd[f"f_wise_{b}"] = f_ujy
                    rd[f"e_wise_{b}"] = float(np.hypot(e_stat, 0.05 * f_ujy))
        else:
            # Pan-STARRS1 g, r, i, z, y (observed -> deredden by ebv)
            for b in ("g", "r", "i", "z", "y"):
                fl = float(r.get(f"f_ps1_{b}_ujy", np.nan))
                er = float(r.get(f"e_ps1_{b}_ujy", np.nan))
                if np.isfinite(fl) and fl > 0 and np.isfinite(er) and er > 0:
                    fac = deredden_factor(BAND_WL_UM[f"ps1_{b}"], ebv)
                    f_c = fl * fac
                    rd[f"f_ps1_{b}"] = f_c
                    rd[f"e_ps1_{b}"] = float(np.hypot(er * fac, 0.03 * f_c))

        # 2. Euclid DR1 VIS + NISP Y/J/H (observed uJy -> deredden by ebv)
        for bname, fc, ec in (
            ("euclid_vis", "flux_detection_total", "fluxerr_detection_total"),
            ("euclid_y", "flux_y_templfit", "fluxerr_y_templfit"),
            ("euclid_j", "flux_j_templfit", "fluxerr_j_templfit"),
            ("euclid_h", "flux_h_templfit", "fluxerr_h_templfit"),
        ):
            fl = float(r.get(fc, np.nan))
            er = float(r.get(ec, np.nan))
            if np.isfinite(fl) and fl > 0:
                fac = deredden_factor(BAND_WL_UM[bname], ebv)
                f_c = fl * fac
                e_raw = er * fac if (np.isfinite(er) and er > 0) else 0.03 * f_c
                rd[f"f_{bname}"] = f_c
                rd[f"e_{bname}"] = float(np.hypot(e_raw, 0.03 * f_c))

        rows.append(rd)

    return pd.DataFrame(rows), band_to_fid, use_bands


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)

    pool = select_267_strict_ecore_pool()
    mer = fetch_or_load_euclid_mer_phz(pool)
    ps1 = fetch_or_load_ps1_north(pool)

    pool["euclid_object_id_str"] = pool["euclid_object_id"].astype(str)
    mer["object_id_str"] = mer["object_id"].astype(str)
    merged = pool.merge(mer, left_on="euclid_object_id_str", right_on="object_id_str", how="left")
    merged = merged.merge(ps1, on="source_id", how="left")

    manifest = load_manifest()
    phot_df, band_to_fid, use_bands = build_eazy_phot_table(merged, manifest)

    eazy_res_cache = S07_DIR / "s07f_1_eazy_res_cache_v1.parquet"
    eazy_npz_cache = S07_DIR / "s07f_1_eazy_raw_cache_v1.npz"
    if eazy_res_cache.exists() and eazy_npz_cache.exists():
        res_df = pd.read_parquet(eazy_res_cache)
        npz = np.load(eazy_npz_cache)
        zgrid = npz["zgrid"]
        lnp_clean = npz["lnp_clean"]
        logger.info("Loaded cached EAZY fit results for %d candidates.", len(res_df))
    else:
        logger.info(
            "Running calibrated flat-prior EAZY + PHOENIX star fit on %d candidates...",
            len(phot_df),
        )
        res_df, zgrid, lnp_clean, _, _ = run_one_eazy_config(
            "s07f_1_broadband_flat",
            phot_df,
            use_bands,
            band_to_fid,
            apply_prior=False,
            run_phoenix=True,
        )
        res_df.to_parquet(eazy_res_cache, index=False)
        np.savez_compressed(eazy_npz_cache, zgrid=zgrid, lnp_clean=lnp_clean)

    # Apply Stage 6B calibrated posterior temperature gamma
    cal_df = summarize_pdf_table(
        phot_df[["source_id", "z_spec"]].copy(),
        zgrid,
        lnp_clean,
        gamma=STAGE6_GAMMA_BROADBAND,
        prefix="eazy_cal",
    ).drop(columns=["z_spec"])

    out = merged.merge(
        res_df.drop(columns=["group", "sample_role", "z_spec"]),
        on="source_id",
        how="left",
    ).merge(cal_df, on="source_id", how="left")

    # Flag Stage 7F-2 deep-verification finalists:
    # Any candidate with nontrivial local-Universe photo-z support (D < 220 Mpc / z < 0.05)
    out["is_s07f2_local_finalist"] = (
        (out["eazy_cal_p_lt_0p050"] >= 0.05)
        | (out["eazy_cal_zmap"] <= 0.06)
        | (out["eazy_cal_zmed"] <= 0.07)
    )
    out["is_s07f2_brand_new"] = out["is_s07f2_local_finalist"] & (~out["in_stage6"])
    out["source_id"] = out["source_id"].astype(str)
    out.to_parquet(OUT_PQ, index=False)

    csv_cols = [
        "source_id",
        "ra",
        "dec",
        "in_stage6",
        "is_s07f2_local_finalist",
        "is_s07f2_brand_new",
        "phot_g_mean_mag",
        "euclid_ie_mag",
        "g_minus_ie",
        "euclid_ye_minus_he",
        "euclid_sersic_re_arcsec",
        "euclid_ellipticity",
        "euclid_mumax_minus_mag",
        "has_legacy_match",
        "ls_g_minus_r",
        "ls_r_minus_z",
        "ls_z_minus_w1_ab",
        "ls_w1_minus_w2_vega",
        "s_ucd",
        "nearest_host_name",
        "nearest_host_sep_rvir",
        "tile_index",
        "phz_median",
        "s07f_1_broadband_flat_nusefilt",
        "s07f_1_broadband_flat_chi2_best",
        "eazy_cal_zmap",
        "eazy_cal_zmed",
        "eazy_cal_p_lt_0p007",
        "eazy_cal_p_lt_0p020",
        "eazy_cal_p_lt_0p050",
        "phoenix_star_teff",
        "dchi2_star_minus_gal",
    ]
    csv_cols = [c for c in csv_cols if c in out.columns]
    out_csv = REC_DIR / "s07f_1_euclid_ecore_267_screen.csv"
    out[csv_cols].sort_values(
        ["eazy_cal_p_lt_0p050", "eazy_cal_zmap"], ascending=[False, True]
    ).to_csv(out_csv, index=False)

    # Summary statistics
    print("\n=== STAGE 7F-1 BROADBAND FLAT-PRIOR EAZY SCREEN (N=267) ===")
    print(f"Total screened: {len(out)}")
    print(
        f"  Median EAZY z_map: {out['eazy_cal_zmap'].median():.3f} "
        f"(IQR {out['eazy_cal_zmap'].quantile(0.25):.3f}-{out['eazy_cal_zmap'].quantile(0.75):.3f})"
    )
    print(f"  eazy_cal_zmap <= 0.05: {int((out['eazy_cal_zmap'] <= 0.05).sum())}")
    print(f"  eazy_cal_p_lt_0p050 >= 0.05: {int((out['eazy_cal_p_lt_0p050'] >= 0.05).sum())}")
    print(f"  eazy_cal_p_lt_0p020 >= 0.05: {int((out['eazy_cal_p_lt_0p020'] >= 0.05).sum())}")
    print(f"  eazy_cal_p_lt_0p007 >= 0.05: {int((out['eazy_cal_p_lt_0p007'] >= 0.05).sum())}")
    print(
        f"  Total Stage 7F-2 Local Finalists: {int(out['is_s07f2_local_finalist'].sum())} "
        f"(brand-new: {int(out['is_s07f2_brand_new'].sum())})"
    )
    print(
        f"  Among finalists, star-preferred (dchi2_star_minus_gal < 0): "
        f"{int((out['is_s07f2_local_finalist'] & (out['dchi2_star_minus_gal'] < 0)).sum())}"
    )

    fin = out[out["is_s07f2_local_finalist"]].sort_values(
        ["eazy_cal_p_lt_0p050", "eazy_cal_zmap"], ascending=[False, True]
    )
    show_cols = [
        "source_id",
        "in_stage6",
        "phot_g_mean_mag",
        "euclid_sersic_re_arcsec",
        "euclid_ye_minus_he",
        "ls_g_minus_r",
        "ls_z_minus_w1_ab",
        "eazy_cal_zmap",
        "eazy_cal_zmed",
        "eazy_cal_p_lt_0p007",
        "eazy_cal_p_lt_0p020",
        "eazy_cal_p_lt_0p050",
        "dchi2_star_minus_gal",
        "nearest_host_sep_rvir",
    ]
    print("\n=== TOP STAGE 7F-2 LOCAL FINALISTS ===")
    print(fin[show_cols].head(40).to_string(index=False))

    record_outputs(
        outputs=[MER_CACHE_PQ, PS1_CACHE_PQ, OUT_PQ, out_csv],
        inputs=[IN_V1_2_PQ, S06D_PQ],
    )


if __name__ == "__main__":
    main()
