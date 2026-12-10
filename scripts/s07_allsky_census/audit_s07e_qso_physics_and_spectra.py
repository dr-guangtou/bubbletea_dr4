"""Phase 7E QSO Physics, DESI DR1 1-D Spectral Confirmation, and Gaia-Only Veto Audit.

Investigates the 1,280 spectroscopically confirmed QSOs (1,266 DESI DR1 + 14 SDSS-only)
surviving the Phase 7E all-sky Gaia DR4 lonely-UCD census (415 Tier 1 + 865 Tier 2):

1. Compares Phase 7E surviving QSOs against the 1,500 Stage 1 training DESI QSOs and
   285 confirmed UCDs across redshift, Gaia optical colors, astrometric extension,
   Legacy DR10 / Euclid DR1 VIS morphology, and unWISE mid-IR colors.
2. Queries NOIRLab Data Lab TAP ``desi_dr1.zpix`` for all 1,266 DESI QSOs to quantify
   Redrock classification certainty (``DELTACHI2``, ``ZWARN``, ``TSNR2_QSO``).
3. Fetches calibrated 3-arm (B, R, Z) 1-D DESI DR1 spectra via HTTP Range reads from
   public NERSC DESI DR1 ``coadd`` FITS files for a stratified sample of 10 QSOs
   (9 plotted across low-z host-dominated Seyfert 1s, mid-z PSF QSOs, and high-z
   Ly-alpha QSOs, plus the single lowest-DELTACHI2 DESI QSO in the entire sample)
   to verify broad QSO emission lines directly.
4. Benchmarks zero-loss Gaia-only DR4 QSO/AGN vetoes against confirmed UCDs (N = 285)
   and vetted zero-Voggel faint literature UCDs (N = 104).

Outputs:
  - ``~/data/gaia/storage/s07_allsky/s07e_qso_desi_zpix_v1.parquet``
  - ``~/data/gaia/storage/s07_allsky/s07e_qso_1d_spectra_v1.npz``
  - ``records/s07_allsky_census/s07e_qso_physics_summary.csv``
  - ``records/s07_allsky_census/s07e_qso_veto_ablation.csv``
  - ``records/s07_allsky_census/s07e_qso_1d_spectra_sample.csv``
  - ``figures/s07_allsky_census/fig06_s07e_qso_spectra_and_veto.png``
"""

from __future__ import annotations

import concurrent.futures
import io
import logging
import time
import urllib.parse
import urllib.request
from pathlib import Path

import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import uniform_filter1d

from bubbletea_dr4.config import BENCHMARK_STORAGE_DIR, FIGURES_DIR, RECORDS_DIR, STORAGE_DIR
from bubbletea_dr4.plotting import add_panel_label, save_png, use_paper_style
from bubbletea_dr4.provenance import record_outputs

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s07e_qso_audit")

S07_DIR = STORAGE_DIR / "s07_allsky"
REC_DIR = RECORDS_DIR / "s07_allsky_census"
FIG_DIR = FIGURES_DIR / "s07_allsky_census"

QSO_AUDIT_PQ = S07_DIR / "s07e_qso_audit_full_dr4_v1.parquet"
ZPIX_CACHE_PQ = S07_DIR / "s07e_qso_desi_zpix_v1.parquet"
SPECTRA_CACHE_NPZ = S07_DIR / "s07e_qso_1d_spectra_v1.npz"
BENCH_PQ = BENCHMARK_STORAGE_DIR / "s01_dr4_benchmark_unique_v1.parquet"
VETTED_PQ = S07_DIR / "s07c1_non_gaia_candidates_dr4_v1.parquet"

NOIRLAB_TAP_SYNC = "https://datalab.noirlab.edu/tap/sync"
DESI_DR1_COADD_BASE = "https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix"

# Rest-frame wavelengths (vacuum Angstroms) of diagnostic broad/narrow QSO lines
QSO_LINES: list[tuple[str, float, str]] = [
    (r"Ly$\alpha$", 1215.67, "#B03A2E"),
    (r"C\,\textsc{iv}", 1549.06, "#884EA0"),
    (r"C\,\textsc{iii}]", 1908.73, "#2471A3"),
    (r"Mg\,\textsc{ii}", 2798.75, "#1E8449"),
    (r"H$\beta$", 4862.68, "#D35400"),
    (r"[O\,\textsc{iii}]", 5008.24, "#117A65"),
    (r"H$\alpha$", 6564.61, "#C0392B"),
]


def fetch_or_load_desi_zpix(qso_df: pd.DataFrame) -> pd.DataFrame:
    """Fetch ``desi_dr1.zpix`` certainty columns for all DESI QSO targetids."""
    if ZPIX_CACHE_PQ.exists():
        zpix = pd.read_parquet(ZPIX_CACHE_PQ)
        logger.info("Loaded cached DESI zpix table: %d rows from %s", len(zpix), ZPIX_CACHE_PQ)
        return zpix

    tids = sorted(qso_df["desi_targetid"].dropna().astype("int64").unique().tolist())
    logger.info("Querying NOIRLab TAP desi_dr1.zpix for %d DESI targetids...", len(tids))
    frames: list[pd.DataFrame] = []
    batch_size = 350
    for i in range(0, len(tids), batch_size):
        chunk = tids[i : i + batch_size]
        id_str = ",".join(str(x) for x in chunk)
        query = (
            "SELECT targetid, survey, program, healpix, z, zerr, zwarn, "
            "spectype, subtype, deltachi2, tsnr2_qso, zcat_primary "
            f"FROM desi_dr1.zpix WHERE targetid IN ({id_str})"
        )
        payload = urllib.parse.urlencode(
            {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}
        ).encode()
        req = urllib.request.Request(NOIRLAB_TAP_SYNC, data=payload, method="POST")
        with urllib.request.urlopen(req, timeout=60) as resp:
            frames.append(pd.read_csv(io.BytesIO(resp.read())))

    zpix = pd.concat(frames, ignore_index=True)
    zpix["zcat_primary_bool"] = (
        zpix["zcat_primary"].astype(str).str.lower().isin(["true", "1", "t"])
    )
    zpix = zpix.sort_values(
        ["targetid", "zcat_primary_bool", "tsnr2_qso"], ascending=[True, False, False]
    )
    zpix_uniq = zpix.drop_duplicates("targetid", keep="first").reset_index(drop=True)
    zpix_uniq.to_parquet(ZPIX_CACHE_PQ, index=False)
    logger.info("Saved %d unique zpix rows to %s", len(zpix_uniq), ZPIX_CACHE_PQ)
    return zpix_uniq


def select_stratified_spectra_targets(merged: pd.DataFrame) -> pd.DataFrame:
    """Select 9 stratified Tier 1 DESI QSOs + 1 lowest-DELTACHI2 audit target."""
    # Row 1: Low-z host-dominated Seyfert 1s (2 Euclid-resolved + 1 Legacy SER)
    euc_low = merged[
        (merged["gaia_ucd_tier"] == "Tier_1_HighProb")
        & merged["has_euclid_match"].astype(bool)
        & merged["euclid_sersic_re_arcsec"].notna()
        & (merged["z_spec"] <= 0.5)
    ].sort_values("z_spec")
    pick_low_euc = euc_low.iloc[[0, -1]]  # z=0.153 (Re=2.21") and z=0.371 (Re=0.60")

    leg_low = merged[
        (merged["gaia_ucd_tier"] == "Tier_1_HighProb")
        & (merged["ls_type"] == "SER")
        & merged["ls_w1_minus_w2_vega"].notna()
        & (merged["z_spec"].between(0.20, 0.30))
        & (merged["deltachi2"] > 5000)
        & (~merged["source_id"].isin(pick_low_euc["source_id"]))
    ].sort_values("phot_g_mean_mag")
    pick_low_leg = leg_low.iloc[[0]]

    # Row 2: Mid-z PSF/reddened QSOs spanning 0.85 < z < 1.90
    mid_pool = merged[
        (merged["gaia_ucd_tier"] == "Tier_1_HighProb")
        & (merged["ls_type"] == "PSF")
        & merged["ls_w1_minus_w2_vega"].notna()
        & (merged["deltachi2"] > 200)
    ]
    pick_mid_1 = (
        mid_pool[mid_pool["z_spec"].between(0.84, 0.96)].sort_values("deltachi2").iloc[[-1]]
    )
    pick_mid_2 = (
        mid_pool[mid_pool["z_spec"].between(1.25, 1.55)].sort_values("deltachi2").iloc[[-1]]
    )
    pick_mid_3 = (
        mid_pool[mid_pool["z_spec"].between(1.65, 1.95)].sort_values("deltachi2").iloc[[-1]]
    )

    # Row 3: High-z Ly-alpha QSOs spanning z = 2.2 - 3.9
    hi_pool = merged[(merged["gaia_ucd_tier"] == "Tier_1_HighProb") & (merged["deltachi2"] > 400)]
    pick_hi_1 = hi_pool[hi_pool["z_spec"].between(2.18, 2.38)].sort_values("deltachi2").iloc[[-1]]
    pick_hi_2 = hi_pool[hi_pool["z_spec"].between(2.55, 3.05)].sort_values("deltachi2").iloc[[-1]]
    pick_hi_3 = hi_pool[hi_pool["z_spec"] >= 3.10].sort_values("z_spec").iloc[[-1]]

    # Extra audit target: the single lowest-DELTACHI2 QSO across all 1,266 DESI QSOs
    pick_weakest = merged.sort_values("deltachi2").iloc[[0]]

    rows = [
        (pick_low_euc.iloc[[0]], "low_z_host_seyfert", True),
        (pick_low_leg, "low_z_host_seyfert", True),
        (pick_low_euc.iloc[[1]], "low_z_host_seyfert", True),
        (pick_mid_1, "mid_z_psf_qso", True),
        (pick_mid_2, "mid_z_psf_qso", True),
        (pick_mid_3, "mid_z_psf_qso", True),
        (pick_hi_1, "high_z_lya_qso", True),
        (pick_hi_2, "high_z_lya_qso", True),
        (pick_hi_3, "high_z_lya_qso", True),
        (pick_weakest, "lowest_deltachi2_audit", False),
    ]
    out_frames: list[pd.DataFrame] = []
    for frame, regime, plot_flag in rows:
        sub = frame.copy()
        sub["audit_regime"] = regime
        sub["plot_in_fig06"] = plot_flag
        out_frames.append(sub)
    selected = pd.concat(out_frames, ignore_index=True)
    return selected


def _fetch_single_desi_spectrum(
    row: dict[str, object],
) -> tuple[str, np.ndarray, np.ndarray, np.ndarray]:
    """Fetch 3-arm (B, R, Z) DESI DR1 coadd 1-D spectrum via HTTP Range."""
    sid = str(int(row["source_id"]))
    tid = int(row["desi_targetid"])
    survey = str(row["survey"]).strip()
    program = str(row["program"]).strip()
    hp = int(row["healpix"])
    url = (
        f"{DESI_DR1_COADD_BASE}/{survey}/{program}/{hp // 100}/{hp}/"
        f"coadd-{survey}-{program}-{hp}.fits"
    )

    t0 = time.time()
    with fits.open(url, use_fsspec=True, fsspec_kwargs={"block_size": 262144}) as hdul:
        fm = hdul["FIBERMAP"].data
        idx = np.where(fm["TARGETID"] == tid)[0]
        if len(idx) == 0:
            raise RuntimeError(f"TARGETID {tid} not found in {url}")
        i = int(idx[0])
        waves, fluxes, ivars = [], [], []
        for band in ("B", "R", "Z"):
            waves.append(np.asarray(hdul[f"{band}_WAVELENGTH"].data, dtype=np.float64))
            fluxes.append(np.asarray(hdul[f"{band}_FLUX"].section[i, :], dtype=np.float64))
            ivars.append(np.asarray(hdul[f"{band}_IVAR"].section[i, :], dtype=np.float64))

    # Stitch B, R, Z onto a uniform sorted 0.8 A grid via inverse-variance weighting
    w_grid = np.arange(3600.0, 9820.0, 0.8, dtype=np.float64)
    num = np.zeros_like(w_grid)
    den = np.zeros_like(w_grid)
    for w, f, iv in zip(waves, fluxes, ivars, strict=True):
        good = np.isfinite(f) & np.isfinite(iv) & (iv > 0)
        if not np.any(good):
            continue
        f_interp = np.interp(w_grid, w[good], f[good], left=0.0, right=0.0)
        iv_interp = np.interp(w_grid, w[good], iv[good], left=0.0, right=0.0)
        in_band = (w_grid >= w[0]) & (w_grid <= w[-1])
        num[in_band] += f_interp[in_band] * iv_interp[in_band]
        den[in_band] += iv_interp[in_band]

    flux_out = np.where(den > 0, num / np.maximum(den, 1e-30), np.nan)
    logger.info(
        "Fetched DESI 1-D spectrum for source_id=%s (z=%.3f, %s/%s/hp%d) in %.1fs",
        sid,
        float(row["z_spec"]),
        survey,
        program,
        hp,
        time.time() - t0,
    )
    return sid, w_grid, flux_out, den


def fetch_or_load_spectra(
    selected: pd.DataFrame,
) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Fetch and cache the 10 DESI DR1 1-D spectra."""
    expected_sids = [str(int(s)) for s in selected["source_id"].tolist()]
    if SPECTRA_CACHE_NPZ.exists():
        npz = np.load(SPECTRA_CACHE_NPZ)
        if all(f"flux_{s}" in npz for s in expected_sids):
            logger.info(
                "Loaded %d cached DESI 1-D spectra from %s", len(expected_sids), SPECTRA_CACHE_NPZ
            )
            w_grid = npz["wave"]
            return {s: (w_grid, npz[f"flux_{s}"], npz[f"ivar_{s}"]) for s in expected_sids}

    results: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    records = selected.to_dict(orient="records")
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        futs = [pool.submit(_fetch_single_desi_spectrum, r) for r in records]
        for fut in concurrent.futures.as_completed(futs):
            sid, w_grid, flux, ivar = fut.result()
            results[sid] = (w_grid, flux, ivar)

    save_dict: dict[str, np.ndarray] = {"wave": next(iter(results.values()))[0]}
    for sid, (_, flux, ivar) in results.items():
        save_dict[f"flux_{sid}"] = flux
        save_dict[f"ivar_{sid}"] = ivar
    np.savez_compressed(SPECTRA_CACHE_NPZ, **save_dict)
    logger.info("Cached %d DESI 1-D spectra to %s", len(results), SPECTRA_CACHE_NPZ)
    return results


def measure_qso_line_detections(
    wave: np.ndarray, flux: np.ndarray, ivar: np.ndarray, z_spec: float
) -> tuple[str, float]:
    """Measure peak continuum-subtracted line S/N at expected redshifted QSO lines."""
    detected: list[str] = []
    max_snr = 0.0
    valid = np.isfinite(flux) & (ivar > 0)
    for label, rest_a, _ in QSO_LINES:
        obs_a = rest_a * (1.0 + z_spec)
        if not (3700.0 <= obs_a <= 9650.0):
            continue
        # Line core window (+/- 45 A observed) vs local sideband continuum (90-220 A)
        in_core = valid & (np.abs(wave - obs_a) <= 45.0)
        in_cont = valid & (np.abs(wave - obs_a) >= 90.0) & (np.abs(wave - obs_a) <= 230.0)
        if in_core.sum() < 10 or in_cont.sum() < 20:
            continue
        cont_med = float(np.median(flux[in_cont]))
        excess = flux[in_core] - cont_med
        # Integrated positive flux significance over core window
        iv_core = ivar[in_core]
        snr_int = float(np.sum(excess * iv_core) / np.sqrt(np.sum(iv_core)))
        # Also smoothed peak S/N over ~8 A (10 pixels)
        sigma_core = 1.0 / np.sqrt(iv_core)
        snr_pix = excess / sigma_core
        snr_peak_box = float(np.max(uniform_filter1d(snr_pix, size=7)) * np.sqrt(7.0))
        snr_best = max(snr_int, snr_peak_box)
        clean_name = (
            label.replace(r"\,\textsc{", " ")
            .replace("}", "")
            .replace("$", "")
            .replace(r"\alpha", "a")
            .replace(r"\beta", "b")
        )
        if snr_best >= 5.0:
            detected.append(f"{clean_name} ({snr_best:.1f}sig)")
        max_snr = max(max_snr, snr_best)
    return "; ".join(detected) if detected else "none >=5sig", max_snr


def build_physics_summary(qso_df: pd.DataFrame, bench_df: pd.DataFrame) -> pd.DataFrame:
    """Compare Stage 1 training DESI QSOs, Phase 7E low-z & mid/high-z QSOs, and UCDs."""
    train_qso = bench_df[bench_df["cohort"] == "desi_qso"].copy()
    ucd = bench_df[bench_df["cohort"] == "confirmed_ucd"].copy()
    q_low = qso_df[qso_df["z_spec"] <= 0.6].copy()
    q_hi = qso_df[qso_df["z_spec"] > 0.6].copy()

    def _summarize(name: str, sub: pd.DataFrame, z_col: str) -> dict[str, object]:
        ls_has = (
            sub["ls_type"].notna()
            if "ls_type" in sub.columns
            else pd.Series(False, index=sub.index)
        )
        ls_ext = (
            ls_has & (~sub["ls_type"].isin(["PSF", "DUP"]))
            if "ls_type" in sub.columns
            else pd.Series(False, index=sub.index)
        )
        w12_col = "ls_w1_minus_w2_vega" if "ls_w1_minus_w2_vega" in sub.columns else None
        w12 = sub[w12_col].dropna() if w12_col else pd.Series(dtype=float)
        ff_col = "ls_fracflux_r" if "ls_fracflux_r" in sub.columns else None
        ff = sub[ff_col].dropna() if ff_col else pd.Series(dtype=float)
        sh_col = "ls_shape_r" if "ls_shape_r" in sub.columns else None
        sh = sub[sh_col].dropna() if sh_col else pd.Series(dtype=float)
        bp_rp = (sub["bp_rp_v35"] if "bp_rp_v35" in sub.columns else sub["bp_rp"]).dropna()
        return {
            "cohort": name,
            "n_sources": int(len(sub)),
            "g_mag_med": round(float(sub["phot_g_mean_mag"].median()), 3),
            "bp_rp_med": round(float(bp_rp.median()), 3) if len(bp_rp) else np.nan,
            "z_spec_med": round(float(sub[z_col].median()), 3)
            if z_col in sub.columns and sub[z_col].notna().any()
            else np.nan,
            "z_spec_iqr": (
                f"{sub[z_col].quantile(0.25):.3f}-{sub[z_col].quantile(0.75):.3f}"
                if z_col in sub.columns and sub[z_col].notna().any()
                else ""
            ),
            "gof_al_med": round(float(sub["astrometric_gof_al"].median()), 2),
            "aen_mas_med": round(float(sub["astrometric_excess_noise"].median()), 2),
            "flux_excess_delta_med": round(float(sub["flux_excess_delta"].median()), 3),
            "phot_variable_score_med": round(float(sub["phot_variable_score"].median()), 3),
            "frac_ls_extended_pct": round(
                100.0 * float(ls_ext.sum()) / max(int(ls_has.sum()), 1), 1
            )
            if ls_has.any()
            else np.nan,
            "ls_shape_r_med_arcsec": round(float(sh.median()), 3) if len(sh) else np.nan,
            "frac_ls_blended_gt015_pct": round(100.0 * float((ff > 0.15).mean()), 1)
            if len(ff)
            else np.nan,
            "w1_minus_w2_vega_med": round(float(w12.median()), 3) if len(w12) else np.nan,
            "frac_w12_gt050_pct": round(100.0 * float((w12 > 0.50).mean()), 1)
            if len(w12)
            else np.nan,
        }

    rows = [
        _summarize("Stage1_Training_DESI_QSOs", train_qso, "spec_z"),
        _summarize("Phase7E_All_Surviving_QSOs", qso_df, "z_spec"),
        _summarize("Phase7E_LowZ_Host_Seyfert1_z<=0.6", q_low, "z_spec"),
        _summarize("Phase7E_MidHighZ_PSF_QSO_z>0.6", q_hi, "z_spec"),
        _summarize("Stage1_Confirmed_UCDs", ucd, "spec_z"),
    ]
    return pd.DataFrame(rows)


def build_veto_ablation(
    qso_df: pd.DataFrame, bench_df: pd.DataFrame, vetted_df: pd.DataFrame
) -> pd.DataFrame:
    """Benchmark Gaia-only DR4 QSO/AGN vetoes on Phase 7E QSOs vs confirmed & faint UCDs."""
    ucd = bench_df[bench_df["cohort"] == "confirmed_ucd"].copy()
    train_qso = bench_df[bench_df["cohort"] == "desi_qso"].copy()
    v_strict = vetted_df[
        vetted_df["is_vetted_non_gaia_cand"].astype(bool)
        & (~vetted_df["also_in_voggel2020"].astype(bool))
    ].copy()

    # Ensure flux_excess_delta exists on ucd / v_strict / train_qso if needed
    def _eval_rule(df: pd.DataFrame, rule_key: str) -> pd.Series:
        best_cls = df["phot_variable_best_class"].astype(str)
        vari_agn = df["qso_variability"].notna()
        dsc_q = pd.to_numeric(df["classprob_dsc_combmod_quasar"], errors="coerce").fillna(0.0)
        z_qsoc = pd.to_numeric(df["redshift_qsoc"], errors="coerce")
        in_crf4 = df["in_crf4"].fillna(False).astype(bool)
        in_qso = df["in_qso_candidates"].fillna(False).astype(bool)
        exf_d = pd.to_numeric(df["flux_excess_delta"], errors="coerce").fillna(99.0)

        base_agn = (best_cls == "AGN") | vari_agn | (dsc_q >= 0.80)
        if rule_key == "agn_class_only":
            return best_cls == "AGN"
        if rule_key == "vari_agn_only":
            return vari_agn
        if rule_key == "dsc_q_ge_080":
            return dsc_q >= 0.80
        if rule_key == "zero_loss_agn_veto":
            return base_agn
        if rule_key == "zero_loss_plus_faint_qsoc_guard":
            return base_agn | ((z_qsoc > 0.6) & (exf_d < 0.8))
        if rule_key == "zero_loss_plus_any_qsoc_gt06":
            return base_agn | (z_qsoc > 0.6)
        if rule_key == "in_crf4_warning":
            return in_crf4
        if rule_key == "in_qso_candidates_warning":
            return in_qso
        raise ValueError(f"Unknown rule_key: {rule_key}")

    rules = [
        ("agn_class_only", "phot_variable_best_class == 'AGN'"),
        ("vari_agn_only", "In Gaia DR4 vari_agn table"),
        ("dsc_q_ge_080", "DSC classprob_quasar >= 0.80"),
        (
            "zero_loss_agn_veto",
            "RECOMMENDED v1.2 Core: AGN_class OR vari_agn OR DSC_q >= 0.80",
        ),
        (
            "zero_loss_plus_faint_qsoc_guard",
            "RECOMMENDED v1.2+: Core OR (z_qsoc > 0.6 & flux_excess_delta < 0.8)",
        ),
        ("zero_loss_plus_any_qsoc_gt06", "Core OR z_qsoc > 0.6 (all exf_delta)"),
        ("in_crf4_warning", "CAUTION: in_crf4 == True (unsafe UCD loss)"),
        ("in_qso_candidates_warning", "CAUTION: in_qso_candidates == True (unsafe UCD loss)"),
    ]

    t1 = qso_df["gaia_ucd_tier"] == "Tier_1_HighProb"
    t2 = qso_df["gaia_ucd_tier"] == "Tier_2_Possible"
    lo = qso_df["z_spec"] <= 0.6
    hi = qso_df["z_spec"] > 0.6

    rows: list[dict[str, object]] = []
    for key, desc in rules:
        mq = _eval_rule(qso_df, key)
        mu = _eval_rule(ucd, key)
        mv = _eval_rule(v_strict, key)
        mt = _eval_rule(train_qso, key)
        rows.append(
            {
                "rule_key": key,
                "rule_description": desc,
                "qso_all_rej_n": int(mq.sum()),
                "qso_all_rej_pct": round(100.0 * float(mq.mean()), 2),
                "qso_tier1_rej_n": int((mq & t1).sum()),
                "qso_tier1_rej_pct": round(100.0 * float((mq & t1).sum()) / int(t1.sum()), 2),
                "qso_tier2_rej_n": int((mq & t2).sum()),
                "qso_tier2_rej_pct": round(100.0 * float((mq & t2).sum()) / int(t2.sum()), 2),
                "qso_lowz_rej_pct": round(100.0 * float((mq & lo).sum()) / int(lo.sum()), 2),
                "qso_highz_rej_pct": round(100.0 * float((mq & hi).sum()) / int(hi.sum()), 2),
                "train_qso_rej_pct": round(100.0 * float(mt.mean()), 2),
                "spec_ucd_loss_n": int(mu.sum()),
                "spec_ucd_loss_pct": round(100.0 * float(mu.mean()), 2),
                "vetted_faint_ucd_loss_n": int(mv.sum()),
                "vetted_faint_ucd_loss_pct": round(100.0 * float(mv.mean()), 2),
            }
        )
    return pd.DataFrame(rows)


def make_fig06(
    qso_df: pd.DataFrame,
    bench_df: pd.DataFrame,
    ablation_df: pd.DataFrame,
    selected: pd.DataFrame,
    spectra: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
) -> Path:
    """Create and save publication-grade Fig 06: redshift/veto + 9 real DESI DR1 1-D QSO spectra."""
    use_paper_style()
    fig = plt.figure(figsize=(15.5, 14.5))
    outer = gridspec.GridSpec(2, 1, height_ratios=[1.05, 2.35], hspace=0.28, figure=fig)

    # Top row: (a) Redshift distribution, (b) Gaia-only QSO veto ablation
    top_gs = gridspec.GridSpecFromSubplotSpec(
        1, 2, width_ratios=[0.95, 1.30], wspace=0.42, subplot_spec=outer[0]
    )
    ax_z = fig.add_subplot(top_gs[0])
    ax_v = fig.add_subplot(top_gs[1])

    # Panel (a): z_spec distribution Stage 1 training vs Phase 7E Tier 1 & Tier 2
    train_z = bench_df.loc[bench_df["cohort"] == "desi_qso", "spec_z"].dropna().to_numpy()
    p7_t1_z = qso_df.loc[qso_df["gaia_ucd_tier"] == "Tier_1_HighProb", "z_spec"].dropna().to_numpy()
    p7_t2_z = qso_df.loc[qso_df["gaia_ucd_tier"] == "Tier_2_Possible", "z_spec"].dropna().to_numpy()
    bins = np.linspace(0.0, 4.0, 41)

    ax_z.hist(
        train_z,
        bins=bins,
        density=True,
        histtype="stepfilled",
        facecolor="#D5DBDB",
        edgecolor="#566573",
        linewidth=1.4,
        alpha=0.65,
        label=rf"Stage 1 training QSOs ($N=1500$, med $z={np.median(train_z):.2f}$)",
    )
    ax_z.hist(
        p7_t2_z,
        bins=bins,
        density=True,
        histtype="step",
        color="#2E86C1",
        linewidth=1.8,
        label=rf"Phase 7E Tier 2 QSOs ($N={len(p7_t2_z)}$, med $z={np.median(p7_t2_z):.2f}$)",
    )
    ax_z.hist(
        p7_t1_z,
        bins=bins,
        density=True,
        histtype="step",
        color="#C0392B",
        linewidth=2.0,
        label=rf"Phase 7E Tier 1 QSOs ($N={len(p7_t1_z)}$, med $z={np.median(p7_t1_z):.2f}$)",
    )
    ax_z.axvline(0.6, color="#1F2937", linestyle="--", linewidth=1.2)
    ax_z.text(
        0.65,
        0.52,
        r"$89.5\%$ at $z \le 0.6$"
        + "\n"
        + r"(resolved host Seyfert 1s;"
        + "\n"
        + r"Euclid $R_e \approx 1.07''$)",
        transform=ax_z.get_xaxis_transform(),
        fontsize=9.5,
        color="#1F2937",
        bbox={
            "boxstyle": "round,pad=0.3",
            "facecolor": "#FEF9E7",
            "edgecolor": "#D4AC0D",
            "alpha": 0.92,
        },
    )
    ax_z.set_xlim(0.0, 4.0)
    ax_z.set_xlabel(r"Spectroscopic redshift $z_{\mathrm{spec}}$ (DESI DR1 / SDSS)")
    ax_z.set_ylabel(r"Normalized density")
    ax_z.set_title(r"Phase 7E QSOs Are Low-$z$ Host-Dominated, Not High-$z$", fontsize=11.0, pad=8)
    ax_z.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=9.0)
    add_panel_label(ax_z, "(a)", loc="upper left", pill=True)

    # Panel (b): Gaia-only QSO veto ablation
    show_keys = [
        ("agn_class_only", r"{\tt best\_class == AGN}"),
        ("vari_agn_only", r"In DR4 {\tt vari\_agn}"),
        ("dsc_q_ge_080", r"DSC $P_{\mathrm{QSO}} \ge 0.80$"),
        ("zero_loss_agn_veto", r"\textbf{v1.2 Core (OR of 3)}"),
        ("zero_loss_plus_faint_qsoc_guard", r"\textbf{v1.2+ (+ faint $z_{\mathrm{Q}}$)}"),
        ("in_crf4_warning", r"{\tt in\_crf4} (unsafe)"),
        ("in_qso_candidates_warning", r"{\tt in\_qso\_cand} (unsafe)"),
    ]
    sub_ab = ablation_df.set_index("rule_key").loc[[k for k, _ in show_keys]]
    y_pos = np.arange(len(show_keys))
    h = 0.25

    ax_v.barh(
        y_pos + h,
        sub_ab["qso_all_rej_pct"],
        height=h,
        color="#2E86C1",
        alpha=0.90,
        label=r"All Phase 7E QSOs rejected ($N=1280$)",
    )
    ax_v.barh(
        y_pos,
        sub_ab["qso_tier1_rej_pct"],
        height=h,
        color="#884EA0",
        alpha=0.90,
        label=r"Tier 1 QSOs rejected ($N=415$)",
    )
    ax_v.barh(
        y_pos - h,
        sub_ab["vetted_faint_ucd_loss_pct"],
        height=h,
        color="#C0392B",
        alpha=0.90,
        label=r"Vetted faint UCD loss ($N=104$)",
    )
    # Highlight recommended rows
    ax_v.axhspan(2.55, 4.45, color="#EAFAF1", zorder=0)
    ax_v.set_yticks(y_pos)
    ax_v.set_yticklabels([lbl for _, lbl in show_keys], fontsize=9.5)
    ax_v.invert_yaxis()
    ax_v.set_xlim(0, 108)
    ax_v.set_xlabel(r"Fraction rejected / lost (\%)")
    ax_v.set_title(r"Gaia-Only DR4 QSO Vetoes vs.\ Faint UCD Recall Loss", fontsize=11.0, pad=8)

    for idx_r, (k, _) in enumerate(show_keys):
        r = sub_ab.loc[k]
        lbl_txt = (
            rf"All {r['qso_all_rej_pct']:.1f}\%, "
            rf"T1 {r['qso_tier1_rej_pct']:.1f}\%, "
            rf"UCD {r['spec_ucd_loss_pct']:.1f}/{r['vetted_faint_ucd_loss_pct']:.1f}\%"
        )
        ax_v.text(
            max(float(r["qso_all_rej_pct"]), float(r["qso_tier1_rej_pct"])) + 1.8,
            idx_r + 0.05,
            lbl_txt,
            va="center",
            fontsize=9.0,
            color="#1B4F72" if "zero_loss" in k else "#2C3E50",
        )
    ax_v.set_xlim(0, 168)
    ax_v.set_ylim(len(show_keys) + 1.15, -0.60)
    ax_v.legend(
        loc="lower center",
        ncol=2,
        frameon=True,
        framealpha=0.95,
        fontsize=9.0,
        columnspacing=1.0,
        handlelength=1.5,
    )
    add_panel_label(ax_v, "(b)", loc="upper right", pill=True)

    # Bottom 3x3 grid: 9 real calibrated DESI DR1 1-D spectra
    spec_gs = gridspec.GridSpecFromSubplotSpec(
        3, 3, hspace=0.40, wspace=0.18, subplot_spec=outer[1]
    )
    plot_rows = selected[selected["plot_in_fig06"]].reset_index(drop=True)
    panel_letters = ["(c)", "(d)", "(e)", "(f)", "(g)", "(h)", "(i)", "(j)", "(k)"]
    row_titles = [
        "Low-$z$ Host Seyfert 1",
        "Mid-$z$ Reddened PSF QSO",
        r"High-$z$ Ly$\alpha$ PSF QSO",
    ]

    for idx_p, row in plot_rows.iterrows():
        ax = fig.add_subplot(spec_gs[idx_p // 3, idx_p % 3])
        sid = str(int(row["source_id"]))
        z_sp = float(row["z_spec"])
        dchi2 = float(row["deltachi2"])
        g_mag = float(row["phot_g_mean_mag"])
        wave, flux, ivar = spectra[sid]

        good = np.isfinite(flux) & (ivar > 0)
        # Inverse-variance weighted 9-pixel (~7.2 A) boxcar smooth for crisp spectral display
        num_s = uniform_filter1d(np.where(good, flux * ivar, 0.0), size=9)
        den_s = uniform_filter1d(np.where(good, ivar, 0.0), size=9)
        flux_s = np.where(den_s > 0, num_s / np.maximum(den_s, 1e-30), np.nan)

        # Robust y-limits so broad QSO peaks fit nicely without sky-line spikes crushing them
        vis_mask = good & (wave >= 3700) & (wave <= 9650)
        lo_y = float(np.nanpercentile(flux_s[vis_mask], 2))
        hi_y = float(np.nanpercentile(flux_s[vis_mask], 99.3))
        span = max(hi_y - lo_y, 0.5)
        y_min = min(0.0, lo_y - 0.12 * span)
        y_max = hi_y + 0.34 * span

        ax.plot(wave[vis_mask], flux[vis_mask], color="#BDC3C7", linewidth=0.35, alpha=0.55)
        ax.plot(wave[vis_mask], flux_s[vis_mask], color="#1B2631", linewidth=0.95)
        ax.axhline(0.0, color="#95A5A6", linewidth=0.6, linestyle=":")

        # Mark visible QSO emission lines
        label_y_levels = [0.86, 0.75]
        lvl_idx = 0
        for line_lbl, rest_a, col in QSO_LINES:
            obs_a = rest_a * (1.0 + z_sp)
            if 3720.0 <= obs_a <= 9550.0:
                ax.axvline(obs_a, color=col, linestyle="--", linewidth=0.9, alpha=0.80)
                on_right = obs_a <= 8650.0
                ax.text(
                    obs_a + (55.0 if on_right else -55.0),
                    y_min + label_y_levels[lvl_idx % 2] * (y_max - y_min),
                    line_lbl,
                    color=col,
                    fontsize=9.0,
                    va="top",
                    ha="left" if on_right else "right",
                    bbox={
                        "boxstyle": "square,pad=0.08",
                        "facecolor": "white",
                        "edgecolor": "none",
                        "alpha": 0.72,
                    },
                )
                lvl_idx += 1

        # Compact morphology & W1-W2 badge
        if pd.notna(row.get("euclid_sersic_re_arcsec")):
            morph_txt = rf"Euclid $R_e={row['euclid_sersic_re_arcsec']:.2f}''$"
        elif pd.notna(row.get("ls_type")):
            ls_t = str(row["ls_type"])
            sh_r = float(row["ls_shape_r"]) if pd.notna(row.get("ls_shape_r")) else 0.0
            morph_txt = rf"LS {ls_t}" + (rf" ${sh_r:.2f}''$" if sh_r > 0 else "")
        else:
            morph_txt = "No LS/Euc"

        w12_txt = (
            rf", $W1\!-\!W2={row['ls_w1_minus_w2_vega']:.2f}$"
            if pd.notna(row.get("ls_w1_minus_w2_vega"))
            else ""
        )

        ax.set_xlim(3650, 9750)
        ax.set_ylim(y_min, y_max)
        title_txt = (
            rf"{row_titles[idx_p // 3]}: $z={z_sp:.3f}$, "
            rf"$G={g_mag:.2f}$, $\Delta\chi^2={dchi2:,.0f}$"
        )
        ax.set_title(title_txt, fontsize=9.5, pad=4)
        ax.text(
            0.98,
            0.05,
            rf"ID $\ldots${sid[-6:]}, {morph_txt}{w12_txt}",
            transform=ax.transAxes,
            ha="right",
            va="bottom",
            fontsize=9.0,
            color="#2C3E50",
            bbox={
                "boxstyle": "round,pad=0.2",
                "facecolor": "white",
                "edgecolor": "#D5D8DC",
                "alpha": 0.88,
            },
        )
        add_panel_label(ax, panel_letters[idx_p], loc="upper left", pill=True)

        if idx_p // 3 == 2:
            ax.set_xlabel(r"Observed wavelength (\AA)")
        else:
            ax.set_xticklabels([])
        if idx_p % 3 == 0:
            ax.set_ylabel(r"$F_\lambda$ ($10^{-17}\,\mathrm{erg\,s^{-1}\,cm^{-2}\,\AA^{-1}}$)")

    out_path = FIG_DIR / "fig06_s07e_qso_spectra_and_veto.png"
    save_png(fig, out_path, dpi=300)
    plt.close(fig)
    logger.info("Saved figure %s", out_path)
    return out_path


def main() -> None:
    REC_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    qso_df = pd.read_parquet(QSO_AUDIT_PQ)
    bench_df = pd.read_parquet(BENCH_PQ)
    vetted_df = pd.read_parquet(VETTED_PQ)

    zpix = fetch_or_load_desi_zpix(qso_df)
    merged = qso_df.merge(
        zpix, left_on="desi_targetid", right_on="targetid", how="inner", suffixes=("", "_zpix")
    )
    logger.info(
        "DESI zpix certainty: %d/%d zwarn==0 (%.1f%%), median DELTACHI2=%.1f (p10=%.1f, p90=%.1f)",
        int((merged["zwarn"] == 0).sum()),
        len(merged),
        100.0 * float((merged["zwarn"] == 0).mean()),
        float(merged["deltachi2"].median()),
        float(merged["deltachi2"].quantile(0.10)),
        float(merged["deltachi2"].quantile(0.90)),
    )

    # 1. Physics summary CSV
    physics_df = build_physics_summary(qso_df, bench_df)
    phys_csv = REC_DIR / "s07e_qso_physics_summary.csv"
    physics_df.to_csv(phys_csv, index=False)
    logger.info("Wrote %s", phys_csv)
    print("\n=== PHYSICS COMPARISON ===")
    print(physics_df.to_string(index=False))

    # 2. Gaia-only QSO veto ablation CSV
    ablation_df = build_veto_ablation(qso_df, bench_df, vetted_df)
    veto_csv = REC_DIR / "s07e_qso_veto_ablation.csv"
    ablation_df.to_csv(veto_csv, index=False)
    logger.info("Wrote %s", veto_csv)
    print("\n=== GAIA-ONLY VETO ABLATION ===")
    print(ablation_df.to_string(index=False))

    # 3. Stratified 1-D DESI DR1 spectra fetch & line verification
    selected = select_stratified_spectra_targets(merged)
    spectra = fetch_or_load_spectra(selected)

    sample_rows: list[dict[str, object]] = []
    for _, row in selected.iterrows():
        sid = str(int(row["source_id"]))
        tid = str(int(row["desi_targetid"]))
        w, f, iv = spectra[sid]
        lines_str, max_snr = measure_qso_line_detections(w, f, iv, float(row["z_spec"]))
        sample_rows.append(
            {
                "source_id": sid,
                "desi_targetid": tid,
                "audit_regime": str(row["audit_regime"]),
                "plot_in_fig06": bool(row["plot_in_fig06"]),
                "gaia_ucd_tier": str(row["gaia_ucd_tier"]),
                "phot_g_mean_mag": round(float(row["phot_g_mean_mag"]), 3),
                "bp_rp": round(float(row["bp_rp_v35"]), 3)
                if pd.notna(row["bp_rp_v35"])
                else np.nan,
                "z_spec": round(float(row["z_spec"]), 4),
                "deltachi2": round(float(row["deltachi2"]), 1),
                "zwarn": int(row["zwarn"]),
                "tsnr2_qso": round(float(row["tsnr2_qso"]), 2),
                "survey": str(row["survey"]),
                "program": str(row["program"]),
                "healpix": int(row["healpix"]),
                "ls_type": str(row["ls_type"]) if pd.notna(row["ls_type"]) else "",
                "ls_shape_r_arcsec": round(float(row["ls_shape_r"]), 3)
                if pd.notna(row["ls_shape_r"])
                else np.nan,
                "euclid_sersic_re_arcsec": (
                    round(float(row["euclid_sersic_re_arcsec"]), 3)
                    if pd.notna(row["euclid_sersic_re_arcsec"])
                    else np.nan
                ),
                "w1_minus_w2_vega": (
                    round(float(row["ls_w1_minus_w2_vega"]), 3)
                    if pd.notna(row["ls_w1_minus_w2_vega"])
                    else np.nan
                ),
                "max_line_snr": round(max_snr, 1),
                "verified_qso_lines": lines_str,
            }
        )
    sample_df = pd.DataFrame(sample_rows)
    sample_csv = REC_DIR / "s07e_qso_1d_spectra_sample.csv"
    sample_df.to_csv(sample_csv, index=False)
    logger.info("Wrote %s", sample_csv)
    print("\n=== 1-D DESI DR1 SPECTRAL LINE VERIFICATION ===")
    print(
        sample_df[
            [
                "source_id",
                "audit_regime",
                "phot_g_mean_mag",
                "z_spec",
                "deltachi2",
                "ls_type",
                "euclid_sersic_re_arcsec",
                "w1_minus_w2_vega",
                "verified_qso_lines",
            ]
        ].to_string(index=False)
    )

    # 4. Generate publication-grade figure
    fig_path = make_fig06(qso_df, bench_df, ablation_df, selected, spectra)

    # Record provenance
    record_outputs(
        outputs=[phys_csv, veto_csv, sample_csv, fig_path],
        inputs=[QSO_AUDIT_PQ, ZPIX_CACHE_PQ, BENCH_PQ, VETTED_PQ],
    )
    logger.info("Phase 7E QSO audit complete.")


if __name__ == "__main__":
    main()
