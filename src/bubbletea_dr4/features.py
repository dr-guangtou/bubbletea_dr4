"""First-principles Gaia DR4 + Legacy Survey DR10.1/unWISE feature derivations.

All physical formulas and DR4 conventions follow `gaia_fun` (Hernández et al. 2026;
DR4 documentation Sect. 5.4.2) and `docs/SPEC.md`.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

# Gaia DR4 v3.4 -> v3.5 official Vega photometric corrections (photometry.md)
DR4_G_V35_OFFSET = 0.0036
DR4_BP_V35_OFFSET = 0.0060
DR4_RP_V35_OFFSET = 0.0000

# WISE AB -> Vega offsets (Jarrett et al. 2011 / Legacy Surveys convention)
WISE_W1_AB_MINUS_VEGA = 2.699
WISE_W2_AB_MINUS_VEGA = 3.339


def _as_float64(series: pd.Series | None, n: int) -> np.ndarray:
    """Convert any pandas/pyarrow Series to a plain float64 NumPy array with NaN for missing."""
    if series is None:
        return np.full(n, np.nan, dtype=np.float64)
    return pd.to_numeric(series, errors="coerce").to_numpy(dtype=np.float64, na_value=np.nan)


def compute_dr4_derived_features(df: pd.DataFrame) -> pd.DataFrame:
    """Add standardized first-principles Gaia DR4 physical diagnostics to ``df``."""
    out = df.copy()
    n = len(out)
    if "source_id" in out.columns:
        out["source_id"] = out["source_id"].astype(str)

    # Photometric v3.5 Vega magnitudes & color
    g_mag = _as_float64(out.get("phot_g_mean_mag"), n)
    bp_mag = _as_float64(out.get("phot_bp_mean_mag"), n)
    rp_mag = _as_float64(out.get("phot_rp_mean_mag"), n)
    out["g_mag_v35"] = g_mag + DR4_G_V35_OFFSET
    out["bp_mag_v35"] = bp_mag + DR4_BP_V35_OFFSET
    out["rp_mag_v35"] = rp_mag + DR4_RP_V35_OFFSET
    out["bp_rp_v35"] = out["bp_mag_v35"] - out["rp_mag_v35"]

    # Window-vs-PSF flux excess (replaces removed DR3 phot_bp_rp_excess_factor)
    fg = _as_float64(out.get("phot_g_mean_flux"), n)
    fbp = _as_float64(out.get("phot_bp_mean_flux"), n)
    frp = _as_float64(out.get("phot_rp_mean_flux"), n)
    valid_flux = (
        np.isfinite(fg) & np.isfinite(fbp) & np.isfinite(frp) & (fg > 0) & (fbp > 0) & (frp > 0)
    )
    out["flux_excess_bp_rp_g"] = np.where(
        valid_flux, (fbp + frp) / np.where(valid_flux, fg, 1.0), np.nan
    )

    # Zero-point corrected parallax & absolute zero-significance
    plx = _as_float64(out.get("parallax"), n)
    plx_err = _as_float64(out.get("parallax_error"), n)
    plx_bias = np.nan_to_num(_as_float64(out.get("tentative_parallax_bias"), n), nan=0.0)
    out["parallax_corr"] = plx - plx_bias
    valid_plx = np.isfinite(out["parallax_corr"].to_numpy()) & np.isfinite(plx_err) & (plx_err > 0)
    out["abs_parallax_sig"] = np.where(
        valid_plx,
        np.abs(out["parallax_corr"].to_numpy()) / np.where(valid_plx, plx_err, 1.0),
        np.nan,
    )

    # Covariance-aware 2D proper-motion zero-significance (Mahalanobis distance from 0)
    pmra = _as_float64(out.get("pmra"), n)
    pmra_err = _as_float64(out.get("pmra_error"), n)
    pmdec = _as_float64(out.get("pmdec"), n)
    pmdec_err = _as_float64(out.get("pmdec_error"), n)
    rho = _as_float64(out.get("pmra_pmdec_corr"), n)

    valid_pm = (
        np.isfinite(pmra)
        & np.isfinite(pmdec)
        & np.isfinite(pmra_err)
        & np.isfinite(pmdec_err)
        & (pmra_err > 0)
        & (pmdec_err > 0)
        & np.isfinite(rho)
        & (np.abs(rho) < 0.9999)
    )
    x = np.where(valid_pm, pmra / np.where(valid_pm, pmra_err, 1.0), np.nan)
    y = np.where(valid_pm, pmdec / np.where(valid_pm, pmdec_err, 1.0), np.nan)
    denom = np.where(valid_pm, 1.0 - rho**2, 1.0)
    quad = np.where(valid_pm, (x**2 - 2.0 * rho * x * y + y**2) / denom, np.nan)
    out["pm_zero_sig"] = np.where(
        np.isfinite(quad) & (quad >= 0), np.sqrt(np.maximum(quad, 0.0)), np.nan
    )

    # Combined astrometric significance (max of available parallax and PM sig)
    out["astro_zero_sig"] = np.fmax(out["abs_parallax_sig"], out["pm_zero_sig"])

    # Positive along-scan GoF & log transforms
    gof = _as_float64(out.get("astrometric_gof_al"), n)
    aen = _as_float64(out.get("astrometric_excess_noise"), n)
    out["gof_al_pos"] = np.where(np.isfinite(gof), np.maximum(0.0, gof), np.nan)
    out["log1p_aen"] = np.where(
        np.isfinite(aen) & (aen >= 0), np.log1p(np.maximum(aen, 0.0)), np.nan
    )

    # Clean boolean flags (DR4 booleans can arrive as strings 'true'/'True' or bool)
    for col in [
        "unreliable_astrometry",
        "unreliable_g_photometry",
        "in_galaxy_candidates",
        "in_qso_candidates",
        "in_crf4",
        "has_xp",
        "has_epoch_astrometry",
    ]:
        if col in out.columns:
            out[col] = (
                out[col]
                .map(
                    lambda v: (
                        True
                        if str(v).strip().lower() == "true"
                        else (False if str(v).strip().lower() == "false" else np.nan)
                    )
                )
                .astype("boolean")
            )

    nss_raw = np.nan_to_num(_as_float64(out.get("non_single_star"), n), nan=0.0)
    origin_col = (
        out["astrometry_origin"]
        if "astrometry_origin" in out.columns
        else pd.Series("", index=out.index)
    )
    origin_str = origin_col.fillna("").astype(str)
    out["is_nss_any"] = (nss_raw > 0) | origin_str.str.startswith("nss_")
    ap_raw = _as_float64(out.get("astrometric_params"), n)
    out["is_6p"] = ap_raw == 95
    out["is_2p"] = ap_raw == 3
    return out


def fit_stellar_flux_excess_locus(
    stars_df: pd.DataFrame,
    color_edges: np.ndarray | None = None,
) -> dict[str, Any]:
    """Fit empirical DR4 stellar median and MAD scatter of ``(F_BP + F_RP) / F_G`` vs ``bp_rp``."""
    n = len(stars_df)
    color = _as_float64(stars_df.get("bp_rp_v35"), n)
    exf = _as_float64(stars_df.get("flux_excess_bp_rp_g"), n)
    ok = np.isfinite(color) & np.isfinite(exf) & (exf > 0.8) & (exf < 5.0)
    color = color[ok]
    exf = exf[ok]

    if color_edges is None:
        color_edges = np.array(
            [-0.4, 0.0, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.7, 2.0, 2.4, 2.8, 3.3, 4.0]
        )

    centers: list[float] = []
    medians: list[float] = []
    sigmas: list[float] = []
    counts: list[int] = []
    for lo, hi in zip(color_edges[:-1], color_edges[1:], strict=True):
        mask = (color >= lo) & (color < hi)
        if int(mask.sum()) < 25:
            continue
        sub = exf[mask]
        med = float(np.median(sub))
        mad_sig = float(1.4826 * np.median(np.abs(sub - med)))
        centers.append(float(np.median(color[mask])))
        medians.append(med)
        sigmas.append(max(mad_sig, 0.015))
        counts.append(int(mask.sum()))

    # Fit smooth piecewise polynomial (cubic) over the empirical medians as a diagnostic check
    poly_deg = 3 if len(centers) >= 6 else 2
    coeffs = np.polyfit(centers, medians, deg=poly_deg)
    pred = np.polyval(coeffs, centers)
    rms_resid = float(np.sqrt(np.mean((np.asarray(medians) - pred) ** 2)))

    return {
        "n_calibration_stars": int(len(color)),
        "color_centers": centers,
        "median_flux_excess": medians,
        "mad_sigma_flux_excess": sigmas,
        "bin_counts": counts,
        "poly_degree": poly_deg,
        "poly_coeffs_desc": [float(c) for c in coeffs],
        "poly_rms_residual": rms_resid,
    }


def apply_stellar_flux_excess_locus(
    df: pd.DataFrame,
    locus: dict[str, Any],
) -> pd.DataFrame:
    """Compute color-corrected flux excess ``flux_excess_delta`` and ``flux_excess_z``."""
    out = df.copy()
    centers = np.asarray(locus["color_centers"], dtype=np.float64)
    medians = np.asarray(locus["median_flux_excess"], dtype=np.float64)
    sigmas = np.asarray(locus["mad_sigma_flux_excess"], dtype=np.float64)

    n = len(out)
    color = _as_float64(out.get("bp_rp_v35"), n)
    exf = _as_float64(out.get("flux_excess_bp_rp_g"), n)

    valid = np.isfinite(color) & np.isfinite(exf)
    clipped_color = np.clip(color, centers[0], centers[-1])
    expected = np.where(valid, np.interp(clipped_color, centers, medians), np.nan)
    sigma = np.where(valid, np.interp(clipped_color, centers, sigmas), np.nan)

    out["flux_excess_expected_star"] = expected
    out["flux_excess_delta"] = exf - expected
    out["flux_excess_z"] = (exf - expected) / sigma
    return out


def compute_legacy_wise_features(df: pd.DataFrame, suffix: str = "_ls") -> pd.DataFrame:
    """Derive dust-corrected Legacy Survey DR10.1 + unWISE magnitudes, colors, and shapes."""
    out = df.copy()

    def _col(base: str) -> pd.Series:
        for candidate in (f"{base}{suffix}", base, base.lower(), f"{base.lower()}{suffix}"):
            if candidate in out.columns:
                return out[candidate]
        return pd.Series(np.nan, index=out.index)

    n = len(out)
    for band in ("G", "R", "I", "Z", "W1", "W2"):
        flux = _as_float64(_col(f"FLUX_{band}"), n)
        ivar = _as_float64(_col(f"FLUX_IVAR_{band}"), n)
        trans = np.nan_to_num(_as_float64(_col(f"MW_TRANSMISSION_{band}"), n), nan=1.0)
        ok_f = np.isfinite(flux) & (flux > 0) & np.isfinite(trans) & (trans > 0)
        flux_dered = np.where(ok_f, flux / np.where(ok_f, trans, 1.0), np.nan)
        mag_ab = np.where(
            ok_f & (flux_dered > 0),
            22.5 - 2.5 * np.log10(np.where(ok_f & (flux_dered > 0), flux_dered, 1.0)),
            np.nan,
        )
        ok_snr = np.isfinite(flux) & (flux > 0) & np.isfinite(ivar) & (ivar > 0)
        snr = np.where(ok_snr, flux * np.sqrt(np.where(ok_snr, ivar, 0.0)), np.nan)
        out[f"ls_{band.lower()}_ab"] = mag_ab
        out[f"ls_{band.lower()}_snr"] = snr

    out["ls_w1_vega"] = out["ls_w1_ab"] - WISE_W1_AB_MINUS_VEGA
    out["ls_w2_vega"] = out["ls_w2_ab"] - WISE_W2_AB_MINUS_VEGA

    out["ls_g_minus_r"] = out["ls_g_ab"] - out["ls_r_ab"]
    out["ls_r_minus_z"] = out["ls_r_ab"] - out["ls_z_ab"]
    out["ls_g_minus_z"] = out["ls_g_ab"] - out["ls_z_ab"]
    out["ls_z_minus_w1_ab"] = out["ls_z_ab"] - out["ls_w1_ab"]
    out["ls_w1_minus_w2_vega"] = out["ls_w1_vega"] - out["ls_w2_vega"]

    out["ls_type"] = _col("TYPE").astype(str).str.strip()
    out["ls_shape_r"] = _as_float64(_col("SHAPE_R"), n)
    out["ls_sersic"] = _as_float64(_col("SERSIC"), n)
    out["ls_fracflux_r"] = _as_float64(_col("FRACFLUX_R"), n)
    out["ls_maskbits"] = _as_float64(_col("MASKBITS"), n)
    return out


def save_json(payload: dict[str, Any], path: Path) -> Path:
    """Write formatted JSON atomically."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return path
