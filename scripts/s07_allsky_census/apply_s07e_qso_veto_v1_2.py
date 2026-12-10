"""Phase 7E (v1.2+ Upgrade): Apply Zero-Loss Gaia-Only QSO Veto Across All-Sky Targets.

Upgrades the frozen Stage 7 Gaia-only scorer specification from ``v1.1`` to ``v1.2``
by enabling the empirically verified zero-loss Gaia DR4 QSO/AGN veto:
  - ``v1.2_core``: ``phot_variable_best_class == 'AGN'`` OR in Gaia DR4 ``vari_agn``
    OR ``classprob_dsc_combmod_quasar >= 0.80``
  - ``v1.2_plus``: ``v1.2_core`` OR (``redshift_qsoc > 0.60`` AND ``flux_excess_delta < 0.80``)

Because 0 / 6,284 Stage 1 benchmark sources and 0 / 1,280 Phase 7E QSOs outside
``(phot_variable_flag IN ('VARIABLE', 'POSSIBLE') OR in_qso_candidates)`` carry any
of these flags, querying only that exact superset (102,904 of 203,891 Phase 7E
cross-matched targets) via chunked ESA Gaia TAP VOTable UPLOAD is 100% lossless and
finishes in ~1 minute.

Outputs:
  - ``config/runs/s07_allsky_census/s07c_gaia_scorer_v1_2.json``
  - ``~/data/gaia/storage/s07_allsky/s07e_allsky_dr4_qso_veto_cols_v1_2.parquet``
  - ``~/data/gaia/storage/s07_allsky/s07e_allsky_xmatch_enriched_v1_2.parquet``
  - ``records/s07_allsky_census/s07e_allsky_qso_veto_v1_2_impact.csv``
  - ``records/s07_allsky_census/s07e_allsky_prime_candidates_v1_2.csv``
"""

from __future__ import annotations

import concurrent.futures
import io
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io.votable import from_table, writeto
from astropy.table import Table

from bubbletea_dr4.access import ESAGaiaClient, check_storage_budget
from bubbletea_dr4.config import CONFIG_DIR, ESA_GAIA_TAP_URL, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.gaia_scorer import (
    QSO_VETO_DEFAULTS,
    MultiTierGaiaScorer,
    compute_gaia_qso_veto_mask,
)
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07e_v1_2_veto")

S07_DIR = STORAGE_DIR / "s07_allsky"
CKPT_DIR = S07_DIR / "s07e_v1_2_ckpts"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
CFG_DIR = CONFIG_DIR / "runs" / "s07_allsky_census"

V1_1_CFG = CFG_DIR / "s07c_gaia_scorer_v1_1.json"
V1_2_CFG = CFG_DIR / "s07c_gaia_scorer_v1_2.json"
IN_ENRICHED_PQ = S07_DIR / "s07e_allsky_xmatch_enriched_v1_1.parquet"
QSO_COLS_PQ = S07_DIR / "s07e_allsky_dr4_qso_veto_cols_v1_2.parquet"
OUT_ENRICHED_PQ = S07_DIR / "s07e_allsky_xmatch_enriched_v1_2.parquet"


def export_v1_2_scorer_config() -> MultiTierGaiaScorer:
    """Create frozen ``s07c_gaia_scorer_v1_2.json`` from ``v1.1`` + verified ``v1.2+`` QSO veto."""
    scorer = MultiTierGaiaScorer.load_json(V1_1_CFG)
    scorer.model_id = "s07c_gaia_scorer_v1_2"
    scorer.qso_veto_params = dict(QSO_VETO_DEFAULTS)
    meta = dict(scorer.metadata or {})
    meta["qso_veto_audit"] = {
        "source_script": "scripts/s07_allsky_census/audit_s07e_qso_physics_and_spectra.py",
        "phase7e_qso_all_rej_pct": 57.42,
        "phase7e_qso_tier1_rej_pct": 21.93,
        "phase7e_qso_tier2_rej_pct": 74.45,
        "spec_ucd_loss_pct": 1.75,
        "vetted_faint_ucd_loss_pct": 0.00,
    }
    scorer.metadata = meta
    scorer.save_json(V1_2_CFG)
    logger.info("Exported %s", V1_2_CFG)
    return scorer


def _fetch_upload_chunk(chunk_idx: int, source_ids: np.ndarray) -> Path:
    """Query ESA Gaia TAP UPLOAD for one 10,000-row chunk with crash-safe checkpointing."""
    ckpt = CKPT_DIR / f"chunk_{chunk_idx:03d}.parquet"
    if ckpt.exists():
        return ckpt

    tbl = Table({"source_id": source_ids.astype("int64")})
    buf = io.BytesIO()
    writeto(from_table(tbl), buf)
    vot_bytes = buf.getvalue()

    adql = """
    SELECT u.source_id,
           gs.phot_variable_best_class,
           gs.classprob_dsc_combmod_quasar,
           qc.redshift_qsoc,
           va.qso_variability
    FROM tap_upload.ids AS u
    LEFT JOIN gaiadr4.gaia_source AS gs ON u.source_id = gs.source_id
    LEFT JOIN gaiadr4.qso_candidates AS qc ON u.source_id = qc.source_id
    LEFT JOIN gaiadr4.vari_agn AS va ON u.source_id = va.source_id
    """

    cli = ESAGaiaClient(timeout_sec=180)
    cli.login()
    last_err: Exception | None = None
    for attempt in range(1, 5):
        t0 = time.time()
        try:
            resp = cli.session.post(
                f"{ESA_GAIA_TAP_URL}/sync",
                data={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "UPLOAD": "ids,param:ids_file",
                    "QUERY": adql,
                },
                files={"ids_file": ("ids.vot", vot_bytes, "application/x-votable+xml")},
                timeout=180,
            )
            if resp.status_code in {429, 500, 502, 503, 504}:
                raise RuntimeError(f"HTTP {resp.status_code}: {resp.text[:180]}")
            resp.raise_for_status()
            sub = pd.read_csv(io.StringIO(resp.text), dtype={"source_id": str})
            sub["source_id"] = sub["source_id"].astype("int64")
            sub = sub.drop_duplicates("source_id").reset_index(drop=True)
            sub.to_parquet(ckpt, index=False)
            logger.info(
                "Chunk %03d (%d ids -> %d rows) finished in %.1fs",
                chunk_idx,
                len(source_ids),
                len(sub),
                time.time() - t0,
            )
            return ckpt
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            wait = min(2.0**attempt, 20.0)
            logger.warning(
                "Chunk %03d attempt %d/4 failed (%s); retrying in %.1fs",
                chunk_idx,
                attempt,
                str(exc)[:140],
                wait,
            )
            time.sleep(wait)
    raise RuntimeError(f"Chunk {chunk_idx} failed after 4 attempts: {last_err}")


def fetch_or_load_qso_veto_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Fetch Gaia DR4 QSO-veto columns for all VARIABLE/POSSIBLE/in_qso_candidates targets."""
    if QSO_COLS_PQ.exists():
        out = pd.read_parquet(QSO_COLS_PQ)
        logger.info("Loaded cached DR4 QSO veto columns: %d rows from %s", len(out), QSO_COLS_PQ)
        return out

    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    need_mask = df["phot_variable_flag"].isin(["VARIABLE", "POSSIBLE"]) | df[
        "in_qso_candidates"
    ].fillna(False).astype(bool)
    ids = np.sort(df.loc[need_mask, "source_id"].astype("int64").unique())
    logger.info(
        "Fetching v1.2+ Gaia DR4 QSO-veto columns for %d / %d Phase 7E targets...",
        len(ids),
        len(df),
    )

    chunk_size = 10_000
    chunks = [ids[i : i + chunk_size] for i in range(0, len(ids), chunk_size)]
    ckpt_paths: list[Path] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        futs = [pool.submit(_fetch_upload_chunk, idx, ch) for idx, ch in enumerate(chunks)]
        for fut in concurrent.futures.as_completed(futs):
            ckpt_paths.append(fut.result())

    frames = [pd.read_parquet(p) for p in sorted(ckpt_paths)]
    merged = (
        pd.concat(frames, ignore_index=True).drop_duplicates("source_id").reset_index(drop=True)
    )
    merged.to_parquet(QSO_COLS_PQ, index=False)
    logger.info("Saved %d rows to %s", len(merged), QSO_COLS_PQ)
    return merged


def main() -> None:
    check_storage_budget()
    REC_DIR.mkdir(parents=True, exist_ok=True)

    scorer_v1_2 = export_v1_2_scorer_config()
    df = pd.read_parquet(IN_ENRICHED_PQ)
    qso_cols = fetch_or_load_qso_veto_columns(df)

    # Drop any stale versions of these 4 columns before merging
    drop_existing = [
        c
        for c in (
            "phot_variable_best_class",
            "classprob_dsc_combmod_quasar",
            "redshift_qsoc",
            "qso_variability",
        )
        if c in df.columns
    ]
    if drop_existing:
        df = df.drop(columns=drop_existing)

    qso_cols["source_id"] = qso_cols["source_id"].astype(str)
    df["source_id"] = df["source_id"].astype(str)
    enriched = df.merge(qso_cols, on="source_id", how="left")
    veto_core, veto_plus = compute_gaia_qso_veto_mask(enriched, scorer_v1_2.qso_veto_params)
    enriched["gaia_qso_veto_core"] = veto_core
    enriched["gaia_qso_veto_v1_2"] = veto_plus
    enriched["gaia_ucd_tier_v1_1"] = enriched["gaia_ucd_tier"]
    enriched["gaia_ucd_tier_v1_2"] = np.where(
        veto_plus, "Vetoed_Gaia_QSO", enriched["gaia_ucd_tier"]
    )
    enriched["allsky_vet_status_v1_1"] = enriched["allsky_vet_status"]
    enriched["allsky_vet_status_v1_2"] = np.where(
        veto_plus & (~enriched["allsky_vet_status"].str.startswith("Vetoed_Spec", na=False)),
        "Vetoed_Gaia_QSO_v1_2",
        enriched["allsky_vet_status"],
    )

    enriched.to_parquet(OUT_ENRICHED_PQ, index=False)
    logger.info(
        "Saved v1.2+ enriched all-sky catalog (%d rows) to %s", len(enriched), OUT_ENRICHED_PQ
    )

    # Summarize v1.2+ veto impact across every Phase 7E status & tier
    rows: list[dict[str, object]] = []
    groups = [("ALL_TARGETS", pd.Series(True, index=enriched.index))]
    for tier in ["Tier_1_HighProb", "Tier_2_Possible"]:
        groups.append((f"TIER_{tier}", enriched["gaia_ucd_tier_v1_1"] == tier))
    for st in enriched["allsky_vet_status_v1_1"].value_counts().index.tolist():
        groups.append((f"STATUS_{st}", enriched["allsky_vet_status_v1_1"] == st))

    for gname, mask in groups:
        sub = enriched.loc[mask]
        n = len(sub)
        n_core = int(sub["gaia_qso_veto_core"].sum())
        n_plus = int(sub["gaia_qso_veto_v1_2"].sum())
        n_agn = int((sub["phot_variable_best_class"].fillna("") == "AGN").sum())
        n_vagn = int(sub["qso_variability"].notna().sum())
        n_dsc = int((sub["classprob_dsc_combmod_quasar"].fillna(0.0) >= 0.80).sum())
        n_qsoc = int((sub["gaia_qso_veto_v1_2"] & (~sub["gaia_qso_veto_core"])).sum())
        rows.append(
            {
                "group": gname,
                "n_v1_1": n,
                "n_vetoed_core": n_core,
                "pct_vetoed_core": round(100.0 * n_core / max(n, 1), 2),
                "n_vetoed_v1_2_plus": n_plus,
                "pct_vetoed_v1_2_plus": round(100.0 * n_plus / max(n, 1), 2),
                "n_remaining_v1_2": n - n_plus,
                "n_best_class_agn": n_agn,
                "n_vari_agn": n_vagn,
                "n_dsc_q_ge_080": n_dsc,
                "n_faint_qsoc_only": n_qsoc,
            }
        )
    impact_df = pd.DataFrame(rows)
    impact_csv = REC_DIR / "s07e_allsky_qso_veto_v1_2_impact.csv"
    impact_df.to_csv(impact_csv, index=False)
    print("\n=== ALL-SKY PHASE 7E v1.2+ GAIA QSO VETO IMPACT ===")
    print(impact_df.to_string(index=False))

    # Write upgraded v1.2+ prime candidates CSV (matching v1.1 schema + v1.2 columns)
    v1_1_prime = pd.read_csv(REC_DIR / "s07e_allsky_prime_candidates_v1_1.csv", nrows=1)
    prime_cols = [c for c in v1_1_prime.columns if c in enriched.columns]
    prime_cols += [
        "gaia_qso_veto_core",
        "gaia_qso_veto_v1_2",
        "phot_variable_best_class",
        "classprob_dsc_combmod_quasar",
        "redshift_qsoc",
        "allsky_vet_status_v1_2",
    ]
    prime_mask = (
        enriched["allsky_vet_status_v1_2"].isin(
            ["Euclid_OptionE_Survivor", "Legacy_OldSSP_Survivor"]
        )
        & enriched["is_lonely_strict_1p5rvir"].astype(bool)
        & (
            (enriched["allsky_vet_status_v1_2"] == "Euclid_OptionE_Survivor")
            | (
                (enriched["gaia_ucd_tier_v1_2"] == "Tier_1_HighProb")
                & (enriched["phot_g_mean_mag"] <= 20.8)
            )
        )
    )
    prime_v1_2 = enriched.loc[prime_mask, prime_cols].copy()
    prime_v1_2["source_id"] = prime_v1_2["source_id"].astype(str)
    prime_v1_2 = prime_v1_2.sort_values(
        ["allsky_vet_status_v1_2", "s_ucd"], ascending=[True, False]
    ).reset_index(drop=True)
    prime_csv = REC_DIR / "s07e_allsky_prime_candidates_v1_2.csv"
    prime_v1_2.to_csv(prime_csv, index=False)
    logger.info("Wrote %d v1.2+ prime candidates to %s", len(prime_v1_2), prime_csv)

    # Print detailed Euclid Option E survivor summary post-v1.2+ for Task 2 scoping
    euc = enriched[enriched["allsky_vet_status_v1_2"] == "Euclid_OptionE_Survivor"]
    euc_strict = euc[euc["is_lonely_strict_1p5rvir"].astype(bool)]
    print("\n=== POST-v1.2+ EUCLID OPTION E LONELY SURVIVORS ===")
    print(f"Total Euclid_OptionE_Survivor (v1.2+): {len(euc)} (strict 1.5 Rvir: {len(euc_strict)})")
    print("  by tier:", euc_strict["gaia_ucd_tier_v1_2"].value_counts().to_dict())
    print("  G <= 20.05:", int((euc_strict["phot_g_mean_mag"] <= 20.05).sum()))
    print("  20.05 < G <= 20.50:", int(euc_strict["phot_g_mean_mag"].between(20.05, 20.50).sum()))
    print("  20.50 < G <= 21.00:", int(euc_strict["phot_g_mean_mag"].between(20.50, 21.00).sum()))
    print("  G > 21.00:", int((euc_strict["phot_g_mean_mag"] > 21.00).sum()))

    record_outputs(
        outputs=[V1_2_CFG, QSO_COLS_PQ, OUT_ENRICHED_PQ, impact_csv, prime_csv],
        inputs=[V1_1_CFG, IN_ENRICHED_PQ],
    )


if __name__ == "__main__":
    main()
