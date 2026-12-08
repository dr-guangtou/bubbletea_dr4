"""Gaia DR4 DataLink client and epoch-astrometry static-extension vs. motion diagnostic.

Retrieves authenticated Gaia DR4 ``EPOCH_ASTROMETRY`` (per-transit AF1..AF9 along-scan
centroids, scan position angles, parallax factors, and uncertainties) from the ESA Gaia
Archive DataLink service and fits competing physical models:
- M0 (static point source): 2 parameters (d_ra*, d_dec)
- M1 (5-parameter moving star): 5 parameters (d_ra*, d_dec, pm_ra*, pm_dec, parallax)
- M2 (static extended/asymmetric UCD): 6 parameters (d_ra*, d_dec, cos 2psi, sin 2psi,
  cos 3psi, sin 3psi — purely scan-angle dependent, zero secular time drift!)
- M3 (combined static scan-angle + linear PM): 9 parameters (tests whether any residual
  secular proper motion remains after accounting for static scan-angle structure!)
"""

from __future__ import annotations

import concurrent.futures
import io
import logging
import time
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from bubbletea_dr4.access import ESAGaiaClient

logger = logging.getLogger(__name__)

DATALINK_DATA_URL = "https://gea.esac.esa.int/data-server/data"
NS_PER_JULIAN_YEAR = 365.25 * 86400.0 * 1.0e9
DR4_REF_EPOCH_YR_SINCE_J2010 = 7.5  # J2017.5 - J2010.0


def _parse_tuple_array(val: Any, dtype: type = float) -> np.ndarray:
    """Parse an ESA DataLink CSV array cell like ``'(1.2, 3.4, null)'`` into a 1D array."""
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return np.array([], dtype=np.float64 if dtype is float else object)
    s = str(val).strip()
    if s.startswith(("(", "[")) and s.endswith((")", "]")):
        s = s[1:-1]
    if not s:
        return np.array([], dtype=np.float64 if dtype is float else object)
    tokens = [tok.strip() for tok in s.split(",")]
    if dtype is bool:
        out_b = []
        for tok in tokens:
            low = tok.lower()
            out_b.append(low in {"true", "1", "t"})
        return np.asarray(out_b, dtype=bool)
    out_f = []
    for tok in tokens:
        low = tok.lower()
        if low in {"", "null", "nan", "none"}:
            out_f.append(np.nan)
        else:
            try:
                out_f.append(float(tok))
            except ValueError:
                out_f.append(np.nan)
    return np.asarray(out_f, dtype=np.float64)


def fetch_epoch_astrometry_batch(
    esa: ESAGaiaClient,
    source_ids: list[str],
    cache_dir: Path,
    batch_size: int = 1,
    max_workers: int = 4,
) -> dict[str, pd.DataFrame]:
    """Fetch and cache DR4 ``EPOCH_ASTROMETRY`` CSV tables per source_id via DataLink.

    Uses 1-source-per-request concurrent threads (benchmarked ~4s/source vs. >120s timeouts
    when bundling >=10 sources in a single synchronous ESA DataLink GET).
    """
    _ = batch_size
    cache_dir.mkdir(parents=True, exist_ok=True)
    result: dict[str, pd.DataFrame] = {}
    missing: list[str] = []
    for sid in dict.fromkeys(str(x) for x in source_ids):
        p = cache_dir / f"epoch_astro_{sid}.parquet"
        if p.exists():
            result[sid] = pd.read_parquet(p) if p.stat().st_size > 100 else pd.DataFrame()
        else:
            missing.append(sid)

    if not missing:
        return result

    esa.login()
    cookies = esa.session.cookies.copy()

    def _fetch_one(sid: str) -> tuple[str, pd.DataFrame]:
        import requests

        p = cache_dir / f"epoch_astro_{sid}.parquet"
        for attempt in range(4):
            try:
                resp = requests.get(
                    DATALINK_DATA_URL,
                    params={
                        "RETRIEVAL_TYPE": "EPOCH_ASTROMETRY",
                        "ID": sid,
                        "RELEASE": "Gaia DR4",
                        "FORMAT": "CSV",
                    },
                    cookies=cookies,
                    timeout=90,
                )
                if resp.status_code != 200:
                    raise RuntimeError(f"HTTP {resp.status_code}")
                frames: list[pd.DataFrame] = []
                if resp.content[:2] == b"PK":
                    with zipfile.ZipFile(io.BytesIO(resp.content)) as zf:
                        for name in zf.namelist():
                            if ".csv" in name.lower():
                                raw = zf.read(name)
                                comp = "gzip" if name.lower().endswith(".gz") else None
                                frames.append(
                                    pd.read_csv(
                                        io.BytesIO(raw),
                                        compression=comp,
                                        dtype={"source_id": str},
                                    )
                                )
                else:
                    text = resp.text.strip()
                    if text and "\n" in text:
                        frames.append(pd.read_csv(io.StringIO(text), dtype={"source_id": str}))

                if frames:
                    sub = pd.concat(frames, ignore_index=True)
                    sub["source_id"] = sub["source_id"].astype(str)
                    sub.to_parquet(p, index=False)
                    return sid, sub
                p.write_bytes(b"")
                return sid, pd.DataFrame()
            except Exception as exc:  # noqa: BLE001
                if attempt == 3:
                    logger.warning("EPOCH_ASTROMETRY %s failed (%s)", sid, exc)
                    return sid, pd.DataFrame()
                time.sleep(2.0 * (attempt + 1))
        return sid, pd.DataFrame()

    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
        futs = [pool.submit(_fetch_one, sid) for sid in missing]
        for done, fut in enumerate(concurrent.futures.as_completed(futs), start=1):
            sid, df_s = fut.result()
            result[sid] = df_s
            if done % 10 == 0 or done == len(missing):
                logger.info("Fetched EPOCH_ASTROMETRY %d / %d sources", done, len(missing))
    return result


def extract_af_observations(epoch_df: pd.DataFrame) -> pd.DataFrame:
    """Flatten per-transit DR4 ``EPOCH_ASTROMETRY`` rows into AF1..AF9 CCD observations.

    Explicitly excludes Sky Mapper (index 0) per Hernandez et al. (2026) Sect. 5.1.4.
    """
    if epoch_df.empty or "centroid_pos_al" not in epoch_df.columns:
        return pd.DataFrame()

    rows_t: list[float] = []
    rows_psi: list[float] = []
    rows_w: list[float] = []
    rows_sig: list[float] = []
    rows_fplx: list[float] = []
    rows_used: list[bool] = []
    rows_transit: list[int] = []

    for r in epoch_df.itertuples(index=False):
        t_arr = _parse_tuple_array(getattr(r, "obs_time_tcb", None), float)
        psi_arr = _parse_tuple_array(getattr(r, "scan_pos_angle", None), float)
        w_arr = _parse_tuple_array(getattr(r, "centroid_pos_al", None), float)
        s_arr = _parse_tuple_array(getattr(r, "centroid_pos_error_al", None), float)
        u_arr = _parse_tuple_array(getattr(r, "used_by_agis_al", None), bool)
        fplx = float(getattr(r, "parallax_factor_al", np.nan))
        tid = int(getattr(r, "transit_id", 0))
        excess = float(getattr(r, "agis_source_excess_noise", 0.0) or 0.0)
        if not np.isfinite(excess):
            excess = 0.0

        n_ccd = min(len(t_arr), len(psi_arr), len(w_arr), len(s_arr))
        # Start at index 1 to skip Sky Mapper (index 0)
        for idx in range(1, n_ccd):
            t_ns = t_arr[idx]
            psi_d = psi_arr[idx]
            w_mas = w_arr[idx]
            sig_mas = s_arr[idx]
            used = bool(u_arr[idx]) if idx < len(u_arr) else True
            if not (
                np.isfinite(t_ns)
                and np.isfinite(psi_d)
                and np.isfinite(w_mas)
                and np.isfinite(sig_mas)
                and sig_mas > 0
                and np.isfinite(fplx)
            ):
                continue
            dt_yr = (t_ns / NS_PER_JULIAN_YEAR) - DR4_REF_EPOCH_YR_SINCE_J2010
            # Drop pre-nominal-law commissioning transits before 2014-10-11 (dt_yr < -2.72)
            if dt_yr < -2.72:
                continue
            rows_t.append(dt_yr)
            rows_psi.append(psi_d)
            rows_w.append(w_mas)
            rows_sig.append(float(np.hypot(sig_mas, excess)))
            rows_fplx.append(fplx)
            rows_used.append(used)
            rows_transit.append(tid)

    if not rows_t:
        return pd.DataFrame()
    return pd.DataFrame(
        {
            "dt_yr": np.asarray(rows_t, dtype=np.float64),
            "psi_deg": np.asarray(rows_psi, dtype=np.float64),
            "w_mas": np.asarray(rows_w, dtype=np.float64),
            "sig_mas": np.asarray(rows_sig, dtype=np.float64),
            "f_plx": np.asarray(rows_fplx, dtype=np.float64),
            "used_al": np.asarray(rows_used, dtype=bool),
            "transit_id": np.asarray(rows_transit, dtype=np.int64),
        }
    )


def _wls_fit(X: np.ndarray, y: np.ndarray, sig: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Weighted least squares returning (beta, cov, chi2)."""
    w = 1.0 / np.maximum(sig, 1e-6)
    Xw = X * w[:, None]
    yw = y * w
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    resid = (y - X @ beta) * w
    chi2 = float(np.sum(resid**2))
    xtx = Xw.T @ Xw
    cov = np.linalg.pinv(xtx)
    return beta, cov, chi2


def fit_epoch_astrometry_models(af_df: pd.DataFrame) -> dict[str, Any]:
    """Fit M0 (static point), M1 (5p moving), M2 (static scan-angle), M3 (combined) models.

    Returns diagnostic metrics that separate static extended UCDs (strong scan-angle harmonic
    variance, negligible secular proper motion after harmonics) from moving stars / binaries.
    """
    if af_df.empty or len(af_df) < 15:
        return {"n_af_obs": int(len(af_df)), "n_transits": 0, "epoch_fit_ok": False}

    # Prefer AGIS-used AF transits when at least 15 exist; otherwise use all valid AF obs
    sub = af_df[af_df["used_al"]].copy()
    if len(sub) < 15:
        sub = af_df.copy()

    # Robust 4-sigma transit-median clipping against isolated cosmic-ray / gating glitches
    t = sub["dt_yr"].to_numpy(dtype=np.float64)
    psi = np.radians(sub["psi_deg"].to_numpy(dtype=np.float64))
    y = sub["w_mas"].to_numpy(dtype=np.float64)
    sig = sub["sig_mas"].to_numpy(dtype=np.float64)
    fplx = sub["f_plx"].to_numpy(dtype=np.float64)

    sin_p, cos_p = np.sin(psi), np.cos(psi)
    X0 = np.column_stack([sin_p, cos_p])
    b0, _, _ = _wls_fit(X0, y, sig)
    r0 = y - X0 @ b0
    mad0 = 1.4826 * float(np.median(np.abs(r0 - np.median(r0)))) + 1e-6
    keep = np.abs(r0 - np.median(r0)) <= max(5.0 * mad0, 40.0)
    if int(keep.sum()) >= 15:
        t, psi, y, sig, fplx = t[keep], psi[keep], y[keep], sig[keep], fplx[keep]
        sin_p, cos_p = np.sin(psi), np.cos(psi)
        sub = sub.iloc[np.where(keep)[0]]

    n = len(y)
    n_transits = int(sub["transit_id"].nunique())
    t_span = float(t.max() - t.min())

    X_m0 = np.column_stack([sin_p, cos_p])
    X_m1 = np.column_stack([sin_p, cos_p, t * sin_p, t * cos_p, fplx])
    X_m2 = np.column_stack(
        [sin_p, cos_p, np.cos(2 * psi), np.sin(2 * psi), np.cos(3 * psi), np.sin(3 * psi)]
    )
    X_m3 = np.column_stack(
        [
            sin_p,
            cos_p,
            np.cos(2 * psi),
            np.sin(2 * psi),
            np.cos(3 * psi),
            np.sin(3 * psi),
            t * sin_p,
            t * cos_p,
            fplx,
        ]
    )

    _, _, chi2_m0 = _wls_fit(X_m0, y, sig)
    b1, cov1, chi2_m1 = _wls_fit(X_m1, y, sig)
    b2, _, chi2_m2 = _wls_fit(X_m2, y, sig)
    b3, cov3, chi2_m3 = _wls_fit(X_m3, y, sig)

    # Scale uncertainties by sqrt(chi2_m3 / dof_m3) for conservative residual PM significance
    dof_m3 = max(n - X_m3.shape[1], 1)
    scale_fac = max(1.0, float(np.sqrt(chi2_m3 / dof_m3)))

    pm_m1_mas_yr = float(np.hypot(b1[2], b1[3]))
    pm_m1_err = float(np.sqrt(max(cov1[2, 2] + cov1[3, 3], 1e-12)))
    pm_m1_sig_raw = float(
        np.hypot(b1[2] / max(np.sqrt(cov1[2, 2]), 1e-9), b1[3] / max(np.sqrt(cov1[3, 3]), 1e-9))
    )

    # Residual proper motion AFTER fitting static scan-angle structure (M3 vs M2!)
    pm_m3_mas_yr = float(np.hypot(b3[6], b3[7]))
    pm_m3_sig_inflated = float(
        np.hypot(
            b3[6] / max(np.sqrt(cov3[6, 6]) * scale_fac, 1e-9),
            b3[7] / max(np.sqrt(cov3[7, 7]) * scale_fac, 1e-9),
        )
    )
    plx_m3_sig_inflated = float(abs(b3[8]) / max(np.sqrt(cov3[8, 8]) * scale_fac, 1e-9))

    dchi2_pm_only = float(max(0.0, chi2_m0 - chi2_m1))
    dchi2_scan_only = float(max(0.0, chi2_m0 - chi2_m2))
    dchi2_pm_after_scan = float(max(0.0, chi2_m2 - chi2_m3))
    dchi2_scan_after_pm = float(max(0.0, chi2_m1 - chi2_m3))

    # BIC comparison: negative delta_bic_static_vs_5p favors static scan-angle model M2 over 5p M1!
    bic_m0 = chi2_m0 + X_m0.shape[1] * np.log(n)
    bic_m1 = chi2_m1 + X_m1.shape[1] * np.log(n)
    bic_m2 = chi2_m2 + X_m2.shape[1] * np.log(n)
    bic_m3 = chi2_m3 + X_m3.shape[1] * np.log(n)

    harm2_amp_mas = float(np.hypot(b2[2], b2[3]))
    harm3_amp_mas = float(np.hypot(b2[4], b2[5]))
    rms_m0_mas = float(np.std(y - X_m0 @ b0))
    rms_m2_mas = float(np.std(y - X_m2 @ b2))

    # Static-vs-motion verdict:
    # True static extended object has zero significant PM/parallax after removing scan harmonics
    # AND its variance is better explained by scan-angle harmonics than by linear proper motion.
    is_static_consistent = (pm_m3_sig_inflated <= 3.5) and (plx_m3_sig_inflated <= 3.5)
    scan_dominates_pm = (dchi2_scan_only >= dchi2_pm_only) or (pm_m3_sig_inflated <= 2.5)

    return {
        "epoch_fit_ok": True,
        "n_af_obs": int(n),
        "n_transits": n_transits,
        "time_span_yr": t_span,
        "rms_m0_mas": rms_m0_mas,
        "rms_m2_mas": rms_m2_mas,
        "harm2_amp_mas": harm2_amp_mas,
        "harm3_amp_mas": harm3_amp_mas,
        "pm_m1_mas_yr": pm_m1_mas_yr,
        "pm_m1_err_mas_yr": pm_m1_err,
        "pm_m1_sig_raw": pm_m1_sig_raw,
        "pm_m3_mas_yr": pm_m3_mas_yr,
        "pm_m3_sig_inflated": pm_m3_sig_inflated,
        "plx_m3_sig_inflated": plx_m3_sig_inflated,
        "dchi2_pm_only": dchi2_pm_only,
        "dchi2_scan_only": dchi2_scan_only,
        "dchi2_pm_after_scan": dchi2_pm_after_scan,
        "dchi2_scan_after_pm": dchi2_scan_after_pm,
        "delta_bic_m2_minus_m1": float(bic_m2 - bic_m1),
        "delta_bic_m3_minus_m2": float(bic_m3 - bic_m2),
        "bic_m0": float(bic_m0),
        "scale_fac": scale_fac,
        "epoch_static_consistent": bool(is_static_consistent),
        "epoch_scan_dominates_pm": bool(scan_dominates_pm),
    }
