"""Propagate calibrated P(z) and 2-D Euclid VIS sizes into (M_V, R_e, z) phase space (Stage 6D).

Combines:
  - Stage 6B calibrated ``EAZY_102ch_flat`` P(z) posteriors (501 grid points, z = 0..1)
    and BT-Settl stellar ``dchi2_star_minus_gal``,
  - Stage 6C dual-PSF (empirical STAR-PSF + GRID-PSF-VIS) 2-D structural fits
    (``re_adopted_arcsec`` +/- ``re_adopted_err_arcsec``, ``vis_resolution_status``),
  - Dereddened observed multi-band photometry (DECam/PS1 + Euclid VIS/Y/J/H) for
    model-independent rest-frame V-band (0.550 um) absolute magnitude M_V(z) via
    exact bandwidth-stretched interpolation:
        M_V(z) = m_AB(0.550 * (1 + z) um) - DM(z) + 2.5 * log10(1 + z).

Evaluates each candidate's (M_V, R_e [pc]) at D = 18 Mpc, z_med, z_16/z_84, and z_975
(upper end of the 95% allowed redshift range) and integrates posterior probability mass
across canonical physical regimes:
  1. Local GC / UCD (D < 30 Mpc, 5 <= R_e <= 150 pc, -14.5 <= M_V <= -8.0)
  2. Compact Elliptical (cE / M32-like: 100 <= R_e <= 700 pc, -19.0 <= M_V < -14.0)
  3. Low-z Massive Compact / Relic Galaxy ("Red Nugget": z >= 0.03,
     0.25 <= R_e <= 2.0 kpc, M_V <= -18.5)
  4. Normal Early-Type Galaxy (R_e > 2.0 kpc, M_V <= -18.5)

Outputs:
  - ``~/data/gaia/storage/s06_photoz/s06d_mag_size_trajectories_v1.npz``
  - ``records/s06_photoz_structure/s06d_unified_ucd_and_relic_assessment.csv``
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.cosmology import Planck18

from bubbletea_dr4.config import RECORDS_DIR, STORAGE_DIR

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_s06b_eazy_photoz import BAND_WL_UM, deredden_factor  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("s06d_mag_size")

S06_DIR = STORAGE_DIR / "s06_photoz"
REC_DIR = RECORDS_DIR / "s06_photoz_structure"
ARCSEC_PER_RAD = 206264.80624709636
V_REST_UM = 0.550


def build_dereddened_sed_points(row: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    """Return sorted (wl_um, m_AB) arrays from dereddened optical + Euclid photometry."""
    ebv = float(row.get("ebv_sf11", 0.02))
    if not np.isfinite(ebv):
        ebv = 0.02
    wls, mags = [], []

    # Optical: prefer DECam if present, else PS1
    has_ls = pd.notna(row.get("f_ls_r_ujy")) and float(row.get("f_ls_r_ujy", 0.0)) > 0
    if has_ls:
        opt_pairs = [
            ("decam_g", "f_ls_g_ujy"),
            ("decam_r", "f_ls_r_ujy"),
            ("decam_i", "f_ls_i_ujy"),
            ("decam_z", "f_ls_z_ujy"),
        ]
    else:
        opt_pairs = [
            ("ps1_g", "f_ps1_g_ujy"),
            ("ps1_r", "f_ps1_r_ujy"),
            ("ps1_i", "f_ps1_i_ujy"),
            ("ps1_z", "f_ps1_z_ujy"),
            ("ps1_y", "f_ps1_y_ujy"),
        ]
    euc_pairs = [
        ("euclid_vis", "flux_detection_total"),
        ("euclid_y", "flux_y_templfit"),
        ("euclid_j", "flux_j_templfit"),
        ("euclid_h", "flux_h_templfit"),
    ]
    for bkey, col in opt_pairs + euc_pairs:
        val = row.get(col, np.nan)
        if pd.notna(val) and float(val) > 0:
            wl = BAND_WL_UM[bkey]
            f_corr = float(val) * deredden_factor(wl, ebv)
            m_ab = 23.9 - 2.5 * np.log10(f_corr)
            wls.append(wl)
            mags.append(m_ab)

    if not wls:
        return np.array([0.55, 1.77]), np.array([19.5, 18.0])
    order = np.argsort(wls)
    return np.asarray(wls, dtype=float)[order], np.asarray(mags, dtype=float)[order]


def eval_mv_and_re_pc(
    z_arr: np.ndarray,
    re_arcsec: float,
    sed_wls: np.ndarray,
    sed_mags: np.ndarray,
    *,
    d_min_mpc: float = 3.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute rest-frame M_V(z) and physical R_e(z) [pc] across redshift array z_arr."""
    z_safe = np.maximum(np.asarray(z_arr, dtype=float), 0.0)
    # Luminosity & angular-diameter distances with smooth local-volume floor D_min = 3 Mpc
    d_l = np.where(
        z_safe > 1e-4,
        Planck18.luminosity_distance(np.maximum(z_safe, 1e-4)).value,
        d_min_mpc,
    )
    d_a = np.where(
        z_safe > 1e-4,
        Planck18.angular_diameter_distance(np.maximum(z_safe, 1e-4)).value,
        d_min_mpc,
    )
    d_l = np.maximum(d_l, d_min_mpc)
    d_a = np.maximum(d_a, d_min_mpc)

    dm = 5.0 * np.log10(d_l * 1e6 / 10.0)
    wl_obs = V_REST_UM * (1.0 + z_safe)
    m_v_obs = np.interp(np.log10(wl_obs), np.log10(sed_wls), sed_mags)
    mv_rest = m_v_obs - dm + 2.5 * np.log10(1.0 + z_safe)
    re_pc = float(re_arcsec) * (d_a * 1e6) / ARCSEC_PER_RAD
    return mv_rest, re_pc


def main() -> None:
    REC_DIR.mkdir(parents=True, exist_ok=True)
    master = pd.read_parquet(S06_DIR / "s06a_master_sample_v1.parquet")
    eazy = pd.read_parquet(S06_DIR / "s06b_eazy_master_results_v1.parquet")
    s2d = pd.read_parquet(S06_DIR / "s06c_2d_structure_fits_v1.parquet")
    grids = np.load(S06_DIR / "s06b_eazy_pz_grids_v1.npz")

    for d in (master, eazy, s2d):
        d["source_id"] = d["source_id"].astype(str)

    zgrid = np.asarray(grids["zgrid"], dtype=float)
    pdf_cal = np.asarray(grids["eazy_102ch_flat_pdf_cal"], dtype=float)
    dz = np.diff(zgrid)
    sid_to_pz_idx = {str(s): i for i, s in enumerate(eazy["source_id"])}

    df = master.merge(
        eazy[
            [
                "source_id",
                "z_spec",
                "eazy_102ch_flat_cal_zmed",
                "eazy_102ch_flat_cal_z16",
                "eazy_102ch_flat_cal_z84",
                "eazy_102ch_flat_cal_z025",
                "eazy_102ch_flat_cal_z975",
                "eazy_102ch_flat_cal_p_lt_0p007",
                "eazy_102ch_flat_cal_p_lt_0p020",
                "eazy_102ch_flat_cal_p_lt_0p050",
                "dchi2_star_minus_gal",
            ]
        ],
        on="source_id",
        how="left",
    ).merge(
        s2d[
            [
                "source_id",
                "grid_fwhm_arcsec",
                "star_fwhm_arcsec",
                "n_psf_stars",
                "star_re_low_n",
                "star_n_low_n",
                "star_q_low_n",
                "star_dbic_low_n",
                "star_re_free_n",
                "star_n_free_n",
                "star_re_mge",
                "grid_re_low_n",
                "sigma_re_psf_low_n",
                "sigma_re_model_sys",
                "re_adopted_arcsec",
                "re_adopted_err_arcsec",
                "vis_resolution_status",
            ]
        ],
        on="source_id",
        how="left",
    )

    # Benchmark local distance D = 18 Mpc -> z_18 ~ 0.00405
    dm_18 = 5.0 * np.log10(18.0e6 / 10.0)
    rows = []
    traj_npz: dict[str, np.ndarray] = {"zgrid": zgrid}

    for r in df.itertuples():
        sid = str(r.source_id)
        row_s = df[df["source_id"] == sid].iloc[0]
        sed_wls, sed_mags = build_dereddened_sed_points(row_s)
        re_arc = (
            float(r.re_adopted_arcsec)
            if pd.notna(r.re_adopted_arcsec)
            else float(r.euclid_sersic_re_arcsec)
        )
        re_err = float(r.re_adopted_err_arcsec) if pd.notna(r.re_adopted_err_arcsec) else 0.02

        mv_grid, re_pc_grid = eval_mv_and_re_pc(zgrid, re_arc, sed_wls, sed_mags)
        traj_npz[f"{sid}_mv"] = mv_grid.astype(np.float32)
        traj_npz[f"{sid}_re_pc"] = re_pc_grid.astype(np.float32)

        # At D = 18 Mpc (local lonely-UCD hypothesis)
        m_v0 = float(np.interp(np.log10(V_REST_UM), np.log10(sed_wls), sed_mags))
        mv_18 = m_v0 - dm_18
        re_pc_18 = re_arc * 18.0e6 / ARCSEC_PER_RAD

        # At key P(z) quantiles (z_16, z_med, z_84, z_975)
        z_med = float(r.eazy_102ch_flat_cal_zmed)
        z_16 = float(r.eazy_102ch_flat_cal_z16)
        z_84 = float(r.eazy_102ch_flat_cal_z84)
        z_975 = float(r.eazy_102ch_flat_cal_z975)
        mv_q, re_q = eval_mv_and_re_pc(
            np.array([z_16, z_med, z_84, z_975]), re_arc, sed_wls, sed_mags
        )
        # Propagate angular size uncertainty at z_med
        re_pc_med_err = float(re_q[1] * (re_err / max(re_arc, 1e-4)))

        # Integrate posterior probability mass in each physical regime
        p_arr = pdf_cal[sid_to_pz_idx[sid]]
        norm = float(np.trapezoid(p_arr, zgrid))
        p_norm = p_arr / norm if norm > 0 else p_arr

        def _prob_mask(mask_b: np.ndarray, p_vec: np.ndarray = p_norm) -> float:
            m_f = mask_b.astype(float)
            return float(np.sum(0.5 * (p_vec[:-1] * m_f[:-1] + p_vec[1:] * m_f[1:]) * dz))

        # Mutually exclusive physical regimes (Norris+14 / Brodie+11 / Ferre-Mateu+17)
        m_ucd = (
            (zgrid < 0.007)
            & (re_pc_grid >= 5.0)
            & (re_pc_grid <= 150.0)
            & (mv_grid >= -14.5)
            & (mv_grid <= -8.0)
        )
        m_ce = (
            (~m_ucd)
            & (re_pc_grid >= 100.0)
            & (re_pc_grid <= 700.0)
            & (mv_grid > -18.5)
            & (mv_grid < -14.0)
        )
        # Compact massive / relic ("red nugget") galaxy: M_V <= -18.5 & R_e <= 2.0 kpc (250-2000 pc)
        m_relic = (
            (~m_ucd)
            & (zgrid >= 0.03)
            & (re_pc_grid >= 250.0)
            & (re_pc_grid <= 2000.0)
            & (mv_grid <= -18.5)
        )
        m_etg = (re_pc_grid > 2000.0) & (mv_grid <= -18.5)

        p_ucd = _prob_mask(m_ucd)
        p_ce = _prob_mask(m_ce)
        p_relic = _prob_mask(m_relic)
        p_etg = _prob_mask(m_etg)

        # Transparent unified classification verdict
        res_stat = str(r.vis_resolution_status)
        dchi2_st = float(r.dchi2_star_minus_gal)
        if res_stat == "Unresolved_StarLike":
            verdict = "Unresolved_Star_or_PSF"
        elif float(r.eazy_102ch_flat_cal_p_lt_0p020) >= 0.25 and dchi2_st > 15.0:
            verdict = "Prime_Local_UCD"
        elif dchi2_st < 20.0 and res_stat == "Marginally_Resolved":
            verdict = "StarLike_Marginal_Ambiguous"
        elif p_relic >= 0.50:
            verdict = "Compact_Relic_RedNugget_Cand"
        elif p_etg >= 0.50:
            verdict = "Background_Compact_ETG"
        elif p_ce >= 0.30:
            verdict = "Compact_Elliptical_cE_Cand"
        else:
            verdict = "Intermediate_Compact_Galaxy"

        # Effective surface brightness / compactness indicator at z_med: log10(L_V / (2 pi Re^2))
        l_v_sun_med = 10.0 ** (-0.4 * (mv_q[1] - 4.83))
        sigma_v_med = l_v_sun_med / (2.0 * np.pi * max(re_q[1], 1.0) ** 2)  # L_sun / pc^2

        rows.append(
            {
                "source_id": sid,
                "group": str(r.group),
                "sample_role": str(r.sample_role),
                "ra": float(r.ra),
                "dec": float(r.dec),
                "g_mag_v35": float(r.g_mag_v35),
                "euclid_ie_mag": float(r.euclid_ie_mag),
                "z_spec": float(r.z_spec),
                "vis_resolution_status": res_stat,
                "star_dbic_low_n": float(r.star_dbic_low_n),
                "re_adopted_arcsec": re_arc,
                "re_adopted_err_arcsec": re_err,
                "star_re_low_n": float(r.star_re_low_n),
                "star_re_mge": float(r.star_re_mge),
                "sigma_re_psf_low_n": float(r.sigma_re_psf_low_n),
                "star_q_low_n": float(r.star_q_low_n),
                "z_cal_025": float(r.eazy_102ch_flat_cal_z025),
                "z_cal_16": z_16,
                "z_cal_med": z_med,
                "z_cal_84": z_84,
                "z_cal_975": z_975,
                "p_lt_0p007": float(r.eazy_102ch_flat_cal_p_lt_0p007),
                "p_lt_0p020": float(r.eazy_102ch_flat_cal_p_lt_0p020),
                "dchi2_star_minus_gal": dchi2_st,
                "mv_at_18mpc": mv_18,
                "re_pc_at_18mpc": re_pc_18,
                "mv_at_z16": float(mv_q[0]),
                "re_pc_at_z16": float(re_q[0]),
                "mv_at_zmed": float(mv_q[1]),
                "re_pc_at_zmed": float(re_q[1]),
                "re_pc_at_zmed_err": re_pc_med_err,
                "mv_at_z84": float(mv_q[2]),
                "re_pc_at_z84": float(re_q[2]),
                "mv_at_z975": float(mv_q[3]),
                "re_pc_at_z975": float(re_q[3]),
                "log_sigma_v_zmed": float(np.log10(max(sigma_v_med, 1e-3))),
                "prob_local_ucd": p_ucd,
                "prob_ce": p_ce,
                "prob_compact_relic": p_relic,
                "prob_normal_etg": p_etg,
                "unified_verdict": verdict,
            }
        )

    out_df = pd.DataFrame(rows)
    out_df.to_parquet(S06_DIR / "s06d_unified_assessment_v1.parquet", index=False)
    np.savez_compressed(S06_DIR / "s06d_mag_size_trajectories_v1.npz", **traj_npz)
    out_df.to_csv(REC_DIR / "s06d_unified_ucd_and_relic_assessment.csv", index=False)
    logger.info("Saved s06d_unified_ucd_and_relic_assessment.csv (%d rows).", len(out_df))
    sci = out_df[out_df["sample_role"] == "science"]
    logger.info("Science verdicts: %s", sci["unified_verdict"].value_counts().to_dict())


if __name__ == "__main__":
    main()
