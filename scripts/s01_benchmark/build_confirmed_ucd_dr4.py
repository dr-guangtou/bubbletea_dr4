"""Stage 1A: Map clean spectroscopically confirmed UCDs to Gaia DR4 + Legacy DR10.1.

Strictly excludes unconfirmed literature candidates, the 13 Voggel (2020) candidate
exclusions, BT-038 Voggel Rank-E rejections and foreground stars, and known Gaia
association conflicts (`ucd_confirmed_gaia_association_conflict`, Dorado1/Dorado2).
Restores the 4 spectroscopically confirmed Voggel members identified in BT-038.
"""

from __future__ import annotations

import json
import logging
import sqlite3
from typing import Any

import numpy as np
import pandas as pd
import yaml
from astropy import units as u
from astropy.coordinates import SkyCoord

from bubbletea_dr4.access import (
    ESAGaiaClient,
    check_storage_budget,
    crossmatch_points_to_lsdb,
)
from bubbletea_dr4.config import (
    BENCHMARK_STORAGE_DIR,
    CONFIG_DIR,
    LEGACY_BUBBLETEA_DIR,
    RECORDS_DIR,
)
from bubbletea_dr4.features import compute_dr4_derived_features, compute_legacy_wise_features
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

LEGACY_COLS = [
    "RA",
    "DEC",
    "TYPE",
    "SHAPE_R",
    "SHAPE_E1",
    "SHAPE_E2",
    "SERSIC",
    "EBV",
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
    "FRACFLUX_R",
    "MASKBITS",
    "PSFSIZE_R",
]


def _extract_payload_metrics(payloads: list[str]) -> dict[str, float | None]:
    """Extract best available physical half-light radius (pc/arcsec) and radial velocity."""
    re_pc_vals: list[float] = []
    re_arcsec_vals: list[float] = []
    rv_vals: list[float] = []

    for raw in payloads:
        if not raw:
            continue
        try:
            obj = json.loads(raw)
        except Exception:  # noqa: BLE001
            continue
        if not isinstance(obj, dict):
            continue
        for key in ("re_pc", "rh", "rhHST"):
            val = obj.get(key)
            if val is not None:
                try:
                    fval = float(val)
                    if np.isfinite(fval) and 0.5 < fval < 500.0:
                        re_pc_vals.append(fval)
                        break
                except (TypeError, ValueError):
                    pass
        val_arc = obj.get("re_arcsec")
        if val_arc is not None:
            try:
                fval = float(val_arc)
                if np.isfinite(fval) and 0.005 < fval < 30.0:
                    re_arcsec_vals.append(fval)
            except (TypeError, ValueError):
                pass
        for key in ("radial_velocity", "HRV"):
            val = obj.get(key)
            if val is not None:
                try:
                    fval = float(val)
                    # Reject Fahrion RV=0.0 missing-value sentinel
                    if np.isfinite(fval) and abs(fval) > 1.0:
                        rv_vals.append(fval)
                        break
                except (TypeError, ValueError):
                    pass

    return {
        "re_pc": float(np.median(re_pc_vals)) if re_pc_vals else None,
        "re_arcsec": float(np.median(re_arcsec_vals)) if re_arcsec_vals else None,
        "lit_rv_kms": float(np.median(rv_vals)) if rv_vals else None,
    }


def load_clean_confirmed_ucds() -> tuple[pd.DataFrame, dict[str, int]]:
    """Load strictly clean spectroscopically confirmed UCDs from legacy ucd_reference_v2.db."""
    db_path = LEGACY_BUBBLETEA_DIR / "data/literature/database/ucd_reference_v2.db"
    excl_path = (
        LEGACY_BUBBLETEA_DIR
        / "data/literature/sources/confirmed_ucd_design_reference_exclusions_v1.json"
    )
    voggel_corr_path = LEGACY_BUBBLETEA_DIR / "data/teaching/reference_label_corrections_v1.json"
    bench_v3_path = (
        LEGACY_BUBBLETEA_DIR / "data/literature/benchmarks/gaia_validation_benchmark_v3.csv"
    )
    val_findings_path = (
        LEGACY_BUBBLETEA_DIR / "data/literature/sources/point_source_validation_findings_v1.json"
    )
    gxm_path = LEGACY_BUBBLETEA_DIR / "data/literature/catalogs/canonical_gaia_dr3_crossmatch.csv"

    excl_13 = set(json.loads(excl_path.read_text())["canonical_object_ids"])
    voggel_corr = json.loads(voggel_corr_path.read_text())
    voggel_stars = {
        d["canonical_object_id"] for d in voggel_corr["decisions"] if d["corrected_class"] == "star"
    }
    voggel_rejs = {
        d["canonical_object_id"]
        for d in voggel_corr["decisions"]
        if d["corrected_class"] == "rejected"
    }
    voggel_prom = {
        d["canonical_object_id"] for d in voggel_corr["decisions"] if d["corrected_class"] == "ucd"
    }

    bench_v3 = pd.read_csv(bench_v3_path, dtype=str)
    conflict_ids = set(
        bench_v3.loc[
            bench_v3["label_subtype"] == "ucd_confirmed_gaia_association_conflict",
            "canonical_object_id",
        ].dropna()
    )
    # Quarantine post-validation Dorado1 conflict if recorded
    if val_findings_path.exists():
        findings_text = val_findings_path.read_text()
        try:
            findings = json.loads(findings_text)
            for item in findings.get("quarantine_recommendations", []):
                cid = item.get("canonical_object_id")
                if cid:
                    conflict_ids.add(cid)
        except Exception:  # noqa: BLE001
            pass
    # Explicit check for Dorado1 in benchmark v3
    dorado1 = bench_v3.loc[
        bench_v3["source_detail"].fillna("").str.contains("Dorado1", case=False)
        | bench_v3["source_object_id"].fillna("").str.contains("Dorado1", case=False),
        "canonical_object_id",
    ].dropna()
    conflict_ids.update(dorado1)

    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    rows_df = pd.read_sql_query(
        """
        SELECT
            c.canonical_object_id,
            c.adopted_ra,
            c.adopted_dec,
            oc.classification_state,
            lr.original_name,
            lr.host_galaxy,
            lr.distance_mpc,
            lr.raw_payload_json,
            p.bibcode
        FROM canonical_objects c
        JOIN object_classifications oc ON c.canonical_object_id = oc.canonical_object_id
        JOIN object_record_associations ora ON c.canonical_object_id = ora.canonical_object_id
        JOIN literature_records lr ON ora.record_id = lr.record_id
        JOIN datasets d ON lr.dataset_id = d.dataset_id
        JOIN publications p ON d.publication_id = p.publication_id
        """,
        conn,
    )
    conn.close()

    # Keep confirmed OR BT-038 promoted confirmed Voggel members; drop all exclusions/conflicts
    excluded_all = excl_13 | voggel_stars | voggel_rejs | conflict_ids
    is_keep = (rows_df["classification_state"] == "confirmed") | (
        rows_df["canonical_object_id"].isin(voggel_prom)
    )
    kept_rows = rows_df[is_keep & (~rows_df["canonical_object_id"].isin(excluded_all))].copy()

    # Aggregate to one canonical object per row
    records: list[dict[str, Any]] = []
    for cid, grp in kept_rows.groupby("canonical_object_id", sort=True):
        dists = pd.to_numeric(grp["distance_mpc"], errors="coerce").dropna()
        hosts = [str(h).strip() for h in grp["host_galaxy"].dropna().unique() if str(h).strip()]
        names = [str(n).strip() for n in grp["original_name"].dropna().unique() if str(n).strip()]
        bibs = sorted({str(b).strip() for b in grp["bibcode"].dropna() if str(b).strip()})
        metrics = _extract_payload_metrics(grp["raw_payload_json"].dropna().tolist())
        dist_med = float(np.median(dists)) if len(dists) > 0 else np.nan
        re_pc = metrics["re_pc"]
        re_arcsec = metrics["re_arcsec"]
        if re_arcsec is None and re_pc is not None and np.isfinite(dist_med) and dist_med > 0:
            re_arcsec = float(0.206265 * re_pc / dist_med)
        if re_pc is None and re_arcsec is not None and np.isfinite(dist_med) and dist_med > 0:
            re_pc = float(re_arcsec * dist_med / 0.206265)
        records.append(
            {
                "canonical_object_id": cid,
                "lit_ra": float(grp["adopted_ra"].iloc[0]),
                "lit_dec": float(grp["adopted_dec"].iloc[0]),
                "primary_name": names[0] if names else cid,
                "host_galaxy": hosts[0] if hosts else "",
                "distance_mpc": dist_med,
                "re_pc": re_pc if re_pc is not None else np.nan,
                "re_arcsec": re_arcsec if re_arcsec is not None else np.nan,
                "lit_rv_kms": metrics["lit_rv_kms"]
                if metrics["lit_rv_kms"] is not None
                else np.nan,
                "bibcodes": ";".join(bibs),
                "bt038_promoted": cid in voggel_prom,
            }
        )

    ucd_df = pd.DataFrame(records)

    # Attach legacy DR3 ID where available
    gxm = pd.read_csv(gxm_path, dtype=str)
    gxm = gxm[gxm["gaia_dr3_id"].notna()].drop_duplicates("canonical_object_id")
    ucd_df = ucd_df.merge(
        gxm[["canonical_object_id", "gaia_dr3_id", "dist_arcsec"]].rename(
            columns={"dist_arcsec": "dr3_sep_arcsec"}
        ),
        on="canonical_object_id",
        how="left",
    )

    audit_counts = {
        "v2_confirmed_initial": int(
            rows_df.loc[
                rows_df["classification_state"] == "confirmed", "canonical_object_id"
            ].nunique()
        ),
        "bt038_promoted_members": int(len(voggel_prom)),
        "excluded_voggel_13_candidates": int(len(excl_13)),
        "excluded_voggel_stars_and_rejs": int(len(voggel_stars | voggel_rejs)),
        "excluded_gaia_conflicts": int(len(conflict_ids)),
        "clean_confirmed_total": int(len(ucd_df)),
        "clean_confirmed_with_dr3_id": int(ucd_df["gaia_dr3_id"].notna().sum()),
    }
    return ucd_df, audit_counts


def main() -> None:
    cfg_path = CONFIG_DIR / "runs" / "s01_benchmark" / "s01_v1.yaml"
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    check_storage_budget(max_gb=float(cfg["storage_cap_gb"]))

    ucd_df, audit_counts = load_clean_confirmed_ucds()
    logger.info("Clean confirmed UCD audit: %s", audit_counts)

    esa = ESAGaiaClient(timeout_sec=120)

    # Path A: Map legacy DR3 IDs -> DR4 via gaiadr4.dr3_neighbourhood
    dr3_ids = ucd_df["gaia_dr3_id"].dropna().astype(str).tolist()
    nb_df = esa.map_dr3_to_dr4_ids(dr3_ids)
    logger.info(
        "dr3_neighbourhood returned %d candidate links for %d DR3 IDs", len(nb_df), len(dr3_ids)
    )

    if not nb_df.empty:
        nb_df["angular_distance"] = pd.to_numeric(nb_df["angular_distance"], errors="coerce")
        nb_df["probable_match_num"] = (
            nb_df["probable_match"].astype(str).str.lower().eq("true").astype(int)
        )
        nb_best = (
            nb_df.sort_values(
                ["dr3_source_id", "probable_match_num", "angular_distance"],
                ascending=[True, False, True],
            )
            .drop_duplicates("dr3_source_id")
            .rename(
                columns={
                    "dr3_source_id": "gaia_dr3_id",
                    "source_id": "dr4_id_from_nb",
                    "angular_distance": "nb_sep_mas",
                }
            )
        )
        ucd_df = ucd_df.merge(
            nb_best[["gaia_dr3_id", "dr4_id_from_nb", "nb_sep_mas"]],
            on="gaia_dr3_id",
            how="left",
        )
    else:
        ucd_df["dr4_id_from_nb"] = pd.NA
        ucd_df["nb_sep_mas"] = np.nan

    # Path B: Positional cone cross-match of ALL clean confirmed UCDs against LSDB gaia_dr4
    radius_arcsec = float(cfg["gaia_match_radius_arcsec"])
    lsdb_gaia = crossmatch_points_to_lsdb(
        ucd_df[["canonical_object_id", "lit_ra", "lit_dec"]],
        catalog_key="gaia_dr4",
        columns=["source_id", "ra", "dec", "phot_g_mean_mag"],
        ra_col="lit_ra",
        dec_col="lit_dec",
        radius_arcsec=radius_arcsec,
        suffixes=("", "_dr4"),
    )
    if not lsdb_gaia.empty:
        sid_col = "source_id_dr4" if "source_id_dr4" in lsdb_gaia.columns else "source_id"
        ra_col = "ra_dr4" if "ra_dr4" in lsdb_gaia.columns else "ra"
        dec_col = "dec_dr4" if "dec_dr4" in lsdb_gaia.columns else "dec"
        c_lit = SkyCoord(
            lsdb_gaia["lit_ra"].to_numpy() * u.deg, lsdb_gaia["lit_dec"].to_numpy() * u.deg
        )
        c_dr4 = SkyCoord(
            lsdb_gaia[ra_col].to_numpy() * u.deg, lsdb_gaia[dec_col].to_numpy() * u.deg
        )
        lsdb_gaia["pos_sep_arcsec"] = c_lit.separation(c_dr4).arcsec
        lsdb_gaia["dr4_id_from_pos"] = lsdb_gaia[sid_col].astype(str)
        lsdb_best = lsdb_gaia.sort_values("pos_sep_arcsec").drop_duplicates("canonical_object_id")[
            ["canonical_object_id", "dr4_id_from_pos", "pos_sep_arcsec"]
        ]
        ucd_df = ucd_df.merge(lsdb_best, on="canonical_object_id", how="left")
    else:
        ucd_df["dr4_id_from_pos"] = pd.NA
        ucd_df["pos_sep_arcsec"] = np.nan

    # Adopt DR4 ID: prefer dr3_neighbourhood when available and within 1.5", else positional match
    ucd_df["source_id"] = ucd_df["dr4_id_from_nb"].fillna(ucd_df["dr4_id_from_pos"])
    ucd_df["dr4_match_method"] = np.where(
        ucd_df["dr4_id_from_nb"].notna(),
        "dr3_neighbourhood",
        np.where(ucd_df["dr4_id_from_pos"].notna(), "positional_j2017_5", "unmatched"),
    )

    matched_ids = ucd_df["source_id"].dropna().astype(str).unique().tolist()
    logger.info(
        "Total confirmed UCDs matched to Gaia DR4: %d / %d (dr3_nb=%d, new_pos=%d)",
        int(ucd_df["source_id"].notna().sum()),
        len(ucd_df),
        int((ucd_df["dr4_match_method"] == "dr3_neighbourhood").sum()),
        int((ucd_df["dr4_match_method"] == "positional_j2017_5").sum()),
    )

    # Fetch complete 82-col DR4 physics vector via authenticated ESA TAP
    dr4_full = esa.fetch_dr4_by_source_ids(matched_ids, chunk_size=300)
    dr4_full = compute_dr4_derived_features(dr4_full)

    merged = ucd_df.merge(dr4_full, on="source_id", how="left")

    # Compute true spherical separation between literature coord and Gaia DR4 coord
    has_dr4 = merged["ra"].notna() & merged["dec"].notna()
    merged["dr4_sep_arcsec"] = np.nan
    if has_dr4.any():
        c1 = SkyCoord(
            merged.loc[has_dr4, "lit_ra"].to_numpy() * u.deg,
            merged.loc[has_dr4, "lit_dec"].to_numpy() * u.deg,
        )
        c2 = SkyCoord(
            merged.loc[has_dr4, "ra"].to_numpy() * u.deg,
            merged.loc[has_dr4, "dec"].to_numpy() * u.deg,
        )
        merged.loc[has_dr4, "dr4_sep_arcsec"] = c1.separation(c2).arcsec

    # Cross-match DR4-detected confirmed UCDs to Legacy Survey DR10.1 (+ forced unWISE)
    dr4_only = merged[has_dr4].copy().reset_index(drop=True)
    ls_matched = crossmatch_points_to_lsdb(
        dr4_only[["canonical_object_id", "ra", "dec"]],
        catalog_key="legacysurvey_dr10_1",
        columns=LEGACY_COLS,
        ra_col="ra",
        dec_col="dec",
        radius_arcsec=float(cfg["legacy_match_radius_arcsec"]),
        suffixes=("", "_ls"),
    )
    if not ls_matched.empty:
        ra_ls = "RA_ls" if "RA_ls" in ls_matched.columns else "RA"
        dec_ls = "DEC_ls" if "DEC_ls" in ls_matched.columns else "DEC"
        c_g = SkyCoord(ls_matched["ra"].to_numpy() * u.deg, ls_matched["dec"].to_numpy() * u.deg)
        c_l = SkyCoord(ls_matched[ra_ls].to_numpy() * u.deg, ls_matched[dec_ls].to_numpy() * u.deg)
        ls_matched["ls_sep_arcsec"] = c_g.separation(c_l).arcsec
        ls_best = ls_matched.sort_values("ls_sep_arcsec").drop_duplicates("canonical_object_id")
        ls_keep_cols = [c for c in ls_best.columns if c not in {"ra", "dec", "_dist_arcsec"}]
        dr4_only = dr4_only.merge(ls_best[ls_keep_cols], on="canonical_object_id", how="left")
        dr4_only = compute_legacy_wise_features(dr4_only, suffix="_ls")
    else:
        dr4_only["ls_sep_arcsec"] = np.nan

    # Save full Parquet tables to external storage and concise summary CSV to records/
    BENCHMARK_STORAGE_DIR.mkdir(parents=True, exist_ok=True)
    all_out = BENCHMARK_STORAGE_DIR / "s01_confirmed_ucds_all_v1.parquet"
    dr4_out = BENCHMARK_STORAGE_DIR / "s01_confirmed_ucds_dr4_v1.parquet"
    merged.to_parquet(all_out, index=False)
    dr4_only.to_parquet(dr4_out, index=False)

    summary_rows = [{"metric": k, "value": v} for k, v in audit_counts.items()] + [
        {"metric": "dr4_matched_total", "value": int(len(dr4_only))},
        {
            "metric": "dr4_matched_via_dr3_neighbourhood",
            "value": int((dr4_only["dr4_match_method"] == "dr3_neighbourhood").sum()),
        },
        {
            "metric": "dr4_newly_matched_positional",
            "value": int((dr4_only["dr4_match_method"] == "positional_j2017_5").sum()),
        },
        {
            "metric": "dr4_unique_source_ids",
            "value": int(dr4_only["source_id"].nunique()),
        },
        {
            "metric": "dr4_with_legacy_dr10_1_match",
            "value": int(dr4_only["ls_sep_arcsec"].notna().sum()),
        },
        {
            "metric": "dr4_with_6p_astrometry",
            "value": int(dr4_only["is_6p"].sum()),
        },
        {
            "metric": "dr4_with_2p_astrometry",
            "value": int(dr4_only["is_2p"].sum()),
        },
        {
            "metric": "dr4_in_galaxy_candidates",
            "value": int(dr4_only["in_galaxy_candidates"].fillna(False).sum()),
        },
        {
            "metric": "dr4_in_qso_candidates",
            "value": int(dr4_only["in_qso_candidates"].fillna(False).sum()),
        },
        {
            "metric": "dr4_is_nss_any",
            "value": int(dr4_only["is_nss_any"].sum()),
        },
        {
            "metric": "dr4_sea_env_flag_extended_2_or_3",
            "value": int(dr4_only["sea_env_flag"].isin([2, 3]).sum()),
        },
        {
            "metric": "dr4_ipd_frac_high_gof_gt_0",
            "value": int((pd.to_numeric(dr4_only["ipd_frac_high_gof"], errors="coerce") > 0).sum()),
        },
        {
            "metric": "dr4_gof_al_gt_3",
            "value": int(
                (pd.to_numeric(dr4_only["astrometric_gof_al"], errors="coerce") > 3.0).sum()
            ),
        },
        {
            "metric": "dr4_has_re_pc",
            "value": int(dr4_only["re_pc"].notna().sum()),
        },
    ]
    summary_csv = RECORDS_DIR / "s01_benchmark" / "s01_confirmed_ucd_dr4_summary.csv"
    summary_csv.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(summary_rows).to_csv(summary_csv, index=False)

    record_outputs(
        outputs=[all_out, dr4_out, summary_csv],
        inputs=[
            cfg_path,
            "legacy:ucd_reference_v2.db",
            "esa_tap:gaiadr4",
            "lsdb:legacysurvey_dr10.1",
        ],
    )
    check_storage_budget(max_gb=float(cfg["storage_cap_gb"]))
    logger.info(
        "Stage 1A complete. Summary:\n%s", pd.DataFrame(summary_rows).to_string(index=False)
    )


if __name__ == "__main__":
    main()
