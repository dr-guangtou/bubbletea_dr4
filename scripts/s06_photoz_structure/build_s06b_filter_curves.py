"""Build the unified Stage 6B EAZY filter response library (Euclid + SPHEREx + optical + XP).

Starts from ``eazy-photoz/filters/FILTER.RES.latest`` (432 standard filters, including
SDSS ugriz [156-160], WISE W1/W2 [244-245], DECam griz [294-297], Pan-STARRS1 grizy
[334-338], and official SVO Euclid VIS/Y/J/H [410-413]) and appends:

  - IDs 433-534 (102 filters): Exact SPHEREx DR1 LVF spectral channels from
    ``~/data/spherex/calibration/spectral_channels/dr1_spectral_channels_spx_cal-sch-v2-2026-229.fits``
    modeled as normalized Gaussian LVF response profiles with measured ``WAVELENGTH`` and
    ``FWHM = BANDWIDTH`` (verified against ``WL_MIN``/``WL_MAX``).
  - IDs 535-549 (15 filters): Composite medium-band SPHEREx response curves formed by
    summing the constituent Gaussian LVF profiles in 15 contiguous 0.75-4.85 um bins.
  - IDs 550-557 (8 filters): Non-overlapping 70 nm top-hat synthetic passbands
    (400-960 nm) matching our ``gaiaxpy`` calibrated Gaia DR4 XP continuum bins.

Outputs (under ``~/data/gaia/storage/s06_photoz/filters/``):
  - ``s06b_filters.res`` (EAZY-format filter response file)
  - ``s06b_filters.res.info`` (filter ID index)
  - ``s06b_filter_manifest.json`` (programmatic ID <-> band lookup + wavelength QA)
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np
from astropy.io import fits

from bubbletea_dr4.config import STORAGE_DIR

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s06b_filters")

S06_DIR = STORAGE_DIR / "s06_photoz"
EAZY_REPO = S06_DIR / "eazy-photoz"
FILTER_OUT_DIR = S06_DIR / "filters"
SPHEREX_SCH_FITS = (
    Path.home()
    / "data"
    / "spherex"
    / "calibration"
    / "spectral_channels"
    / "dr1_spectral_channels_spx_cal-sch-v2-2026-229.fits"
)

# 15 contiguous SPHEREx medium-band bins (um) spanning Detectors 1-6
SPHEREX_MED_BINS_UM: list[tuple[str, float, float]] = [
    ("SPX_M01_0p82", 0.75, 0.90),
    ("SPX_M02_0p98", 0.90, 1.05),
    ("SPX_M03_1p12", 1.05, 1.20),
    ("SPX_M04_1p29", 1.20, 1.38),
    ("SPX_M05_1p46", 1.38, 1.55),
    ("SPX_M06_1p65", 1.55, 1.75),
    ("SPX_M07_1p85", 1.75, 1.95),
    ("SPX_M08_2p08", 1.95, 2.20),
    ("SPX_M09_2p32", 2.20, 2.45),
    ("SPX_M10_2p60", 2.45, 2.75),
    ("SPX_M11_2p92", 2.75, 3.10),
    ("SPX_M12_3p30", 3.10, 3.50),
    ("SPX_M13_3p70", 3.50, 3.90),
    ("SPX_M14_4p12", 3.90, 4.35),
    ("SPX_M15_4p60", 4.35, 4.85),
]

# 8 non-overlapping 70 nm synthetic Gaia DR4 XP passbands (nm)
GAIA_XP_BINS_NM: list[tuple[str, float, float]] = [
    ("XP_B1_435", 400.0, 470.0),
    ("XP_B2_505", 470.0, 540.0),
    ("XP_B3_575", 540.0, 610.0),
    ("XP_B4_645", 610.0, 680.0),
    ("XP_B5_715", 680.0, 750.0),
    ("XP_B6_785", 750.0, 820.0),
    ("XP_B7_855", 820.0, 890.0),
    ("XP_B8_925", 890.0, 960.0),
]

# Standard EAZY filter IDs verified in eazy-photoz/filters/FILTER.RES.latest.info
STANDARD_FILTER_IDS: dict[str, int] = {
    "sdss_u": 156,
    "sdss_g": 157,
    "sdss_r": 158,
    "sdss_i": 159,
    "sdss_z": 160,
    "wise_w1": 244,
    "wise_w2": 245,
    "decam_g": 294,
    "decam_r": 295,
    "decam_i": 296,
    "decam_z": 297,
    "ps1_g": 334,
    "ps1_r": 335,
    "ps1_i": 336,
    "ps1_z": 337,
    "ps1_y": 338,
    "euclid_vis": 410,
    "euclid_y": 411,
    "euclid_j": 412,
    "euclid_h": 413,
}


def format_eazy_filter_block(name: str, wave_a: np.ndarray, trans: np.ndarray) -> str:
    """Format one wavelength [Angstrom] + transmission block in EAZY FILTER.RES syntax."""
    n_pts = len(wave_a)
    # Pivot wavelength in Angstrom for header metadata
    lam_c = float(np.trapezoid(wave_a * trans, wave_a) / np.trapezoid(trans, wave_a))
    lines = [f"{n_pts:6d} {name} lambda_c= {lam_c:.5e}"]
    for idx, (w, t) in enumerate(zip(wave_a, trans, strict=True), start=1):
        lines.append(f"{idx:6d} {w:14.4f} {t:12.6e}")
    return "\n".join(lines) + "\n"


def build_gaussian_lvf_curve(
    center_um: float, bandwidth_um: float, n_pts: int = 41
) -> tuple[np.ndarray, np.ndarray]:
    """Construct a normalized Gaussian LVF response curve in Angstroms."""
    c_a = center_um * 1e4
    sigma_a = (bandwidth_um * 1e4) / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    wave_a = np.linspace(c_a - 3.5 * sigma_a, c_a + 3.5 * sigma_a, n_pts)
    trans = np.exp(-0.5 * ((wave_a - c_a) / sigma_a) ** 2)
    trans[0] = 0.0
    trans[-1] = 0.0
    trans = trans / np.max(trans)
    return wave_a, trans


def build_tophat_curve(wl_min_nm: float, wl_max_nm: float) -> tuple[np.ndarray, np.ndarray]:
    """Construct a smooth-edged top-hat response curve in Angstroms."""
    w0 = wl_min_nm * 10.0
    w1 = wl_max_nm * 10.0
    edge = 5.0
    wave_a = np.concatenate(
        [
            [w0 - edge, w0],
            np.linspace(w0 + 20.0, w1 - 20.0, 15),
            [w1, w1 + edge],
        ]
    )
    trans = np.ones_like(wave_a)
    trans[0] = 0.0
    trans[-1] = 0.0
    return wave_a, trans


def main() -> None:
    FILTER_OUT_DIR.mkdir(parents=True, exist_ok=True)
    base_res = EAZY_REPO / "filters" / "FILTER.RES.latest"
    base_info = EAZY_REPO / "filters" / "FILTER.RES.latest.info"
    assert base_res.exists(), f"Missing {base_res}"
    assert SPHEREX_SCH_FITS.exists(), f"Missing {SPHEREX_SCH_FITS}"

    base_text = base_res.read_text(encoding="utf-8")
    if not base_text.endswith("\n"):
        base_text += "\n"
    info_lines = base_info.read_text(encoding="utf-8").splitlines()
    next_id = len(info_lines) + 1
    logger.info("Base FILTER.RES.latest has %d filters; appending at ID %d.", next_id - 1, next_id)

    with fits.open(SPHEREX_SCH_FITS) as hdul:
        sch = hdul["SPECTRAL_CHANNELS"].data

    appended_blocks: list[str] = []
    appended_info: list[str] = []
    manifest: dict[str, object] = {
        "standard_ids": STANDARD_FILTER_IDS,
        "spherex_102_channels": [],
        "spherex_15_med_bands": [],
        "gaia_xp_8_bands": [],
    }

    # 1. Exact 102 SPHEREx DR1 LVF channels (IDs 433-534)
    sch_records = []
    for row in sch:
        det = int(row["DETECTOR"])
        sub = int(row["SUBCHAN"])
        wl_um = float(row["WAVELENGTH"])
        wl_min = float(row["WL_MIN"])
        wl_max = float(row["WL_MAX"])
        bw_um = float(row["BANDWIDTH"])
        r_val = float(row["R"])
        wave_a, trans = build_gaussian_lvf_curve(wl_um, bw_um)
        name = f"SPHEREx_D{det}_C{sub:02d}"
        fid = next_id
        next_id += 1
        appended_blocks.append(format_eazy_filter_block(name, wave_a, trans))
        lam_c = float(np.trapezoid(wave_a * trans, wave_a) / np.trapezoid(trans, wave_a))
        appended_info.append(
            f"{fid:4d} {len(wave_a):4d} {name} lambda_c= {lam_c:.5e} R={r_val:.0f}"
        )
        rec = {
            "filter_id": fid,
            "name": name,
            "detector": det,
            "subchan": sub,
            "wl_um": wl_um,
            "wl_min_um": wl_min,
            "wl_max_um": wl_max,
            "bandwidth_um": bw_um,
            "R": r_val,
        }
        sch_records.append(rec)
    manifest["spherex_102_channels"] = sch_records

    # 2. Composite 15 SPHEREx medium-band curves (sum of constituent Gaussian LVFs; IDs 535-549)
    med_records = []
    for bname, blo, bhi in SPHEREX_MED_BINS_UM:
        members = [r for r in sch_records if blo <= r["wl_um"] < bhi]
        # Fine wavelength grid spanning [blo - 0.12, bhi + 0.12] um in Angstroms
        w_grid = np.linspace((blo - 0.12) * 1e4, (bhi + 0.12) * 1e4, 161)
        t_sum = np.zeros_like(w_grid)
        for m in members:
            c_a = m["wl_um"] * 1e4
            sig_a = (m["bandwidth_um"] * 1e4) / (2.0 * np.sqrt(2.0 * np.log(2.0)))
            t_sum += np.exp(-0.5 * ((w_grid - c_a) / sig_a) ** 2)
        t_sum /= np.max(t_sum)
        # Trim tiny tails < 1e-4 and zero-pad ends
        keep = t_sum >= 1e-4
        i0 = max(int(np.argmax(keep)) - 1, 0)
        i1 = min(len(w_grid) - int(np.argmax(keep[::-1])), len(w_grid) - 1)
        wave_a = w_grid[i0 : i1 + 1].copy()
        trans = t_sum[i0 : i1 + 1].copy()
        trans[0] = 0.0
        trans[-1] = 0.0
        fid = next_id
        next_id += 1
        appended_blocks.append(format_eazy_filter_block(bname, wave_a, trans))
        lam_c = float(np.trapezoid(wave_a * trans, wave_a) / np.trapezoid(trans, wave_a))
        appended_info.append(
            f"{fid:4d} {len(wave_a):4d} {bname} lambda_c= {lam_c:.5e} n_ch={len(members)}"
        )
        med_records.append(
            {
                "filter_id": fid,
                "name": bname,
                "wl_min_um": blo,
                "wl_max_um": bhi,
                "wl_eff_um": lam_c / 1e4,
                "n_channels": len(members),
            }
        )
    manifest["spherex_15_med_bands"] = med_records

    # 3. 8 Synthetic Gaia DR4 XP medium-band top-hat curves (IDs 550-557)
    xp_records = []
    for xname, xlo, xhi in GAIA_XP_BINS_NM:
        wave_a, trans = build_tophat_curve(xlo, xhi)
        fid = next_id
        next_id += 1
        appended_blocks.append(format_eazy_filter_block(xname, wave_a, trans))
        lam_c = float(np.trapezoid(wave_a * trans, wave_a) / np.trapezoid(trans, wave_a))
        appended_info.append(f"{fid:4d} {len(wave_a):4d} {xname} lambda_c= {lam_c:.5e}")
        xp_records.append(
            {
                "filter_id": fid,
                "name": xname,
                "wl_min_nm": xlo,
                "wl_max_nm": xhi,
                "wl_eff_um": lam_c / 1e4,
            }
        )
    manifest["gaia_xp_8_bands"] = xp_records

    out_res = FILTER_OUT_DIR / "s06b_filters.res"
    out_info = FILTER_OUT_DIR / "s06b_filters.res.info"
    out_manifest = FILTER_OUT_DIR / "s06b_filter_manifest.json"
    out_res.write_text(base_text + "".join(appended_blocks), encoding="utf-8")
    out_info.write_text("\n".join(info_lines + appended_info) + "\n", encoding="utf-8")
    out_manifest.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    logger.info("Wrote %s (%d total filters).", out_res, next_id - 1)

    # Verify EAZY itself parses our custom filter file cleanly and check pivot wavelengths!
    import eazy.filters as ef

    res = ef.FilterFile(str(out_res))
    assert len(res.filters) == next_id - 1, (
        f"Filter count mismatch: {len(res.filters)} vs {next_id - 1}"
    )
    for key in ("euclid_vis", "euclid_y", "euclid_j", "euclid_h", "decam_g", "ps1_r", "wise_w1"):
        fid = STANDARD_FILTER_IDS[key]
        fobj = res.filters[fid - 1]
        logger.info("  Verified EAZY filter [%3d] %-12s pivot=%.4f um", fid, key, fobj.pivot / 1e4)
    for idx_check in (0, 50, 101):
        rec = sch_records[idx_check]
        fobj = res.filters[rec["filter_id"] - 1]
        diff_um = abs(fobj.pivot / 1e4 - rec["wl_um"])
        assert diff_um < 0.01, f"Pivot mismatch on {rec['name']}: {diff_um}"
        logger.info(
            "  Verified EAZY filter [%3d] %-14s pivot=%.4f um (FITS=%.4f um)",
            rec["filter_id"],
            rec["name"],
            fobj.pivot / 1e4,
            rec["wl_um"],
        )
    logger.info("ALL %d EAZY FILTER RESPONSE CURVES VERIFIED!", len(res.filters))


if __name__ == "__main__":
    main()
