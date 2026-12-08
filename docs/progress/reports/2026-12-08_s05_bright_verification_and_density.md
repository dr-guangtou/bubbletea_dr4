# Stage 5 — Deep DR4 `EPOCH_ASTROMETRY`, Multi-Scale Cutout QA & Local Space-Density Constraint

**Date:** 2026-12-08 · **Branch:** `stage5_bright_verification` · **Status:** Completed & Verified (Bright Tier $G_{\mathrm{v3.5}} \le 20.0$)

---

## Executive Summary

We completed **Stage 5A** (Gaia DR4 DataLink `EPOCH_ASTROMETRY` calibration, deep candidate astrometric vetting, and multi-scale Legacy DR10 + Euclid DR1 VIS/NISP cutout QA) and **Stage 5B** (exact local $D < 18\,\mathrm{Mpc}$ lonely-UCD effective volume and Garwood Poisson number-density constraints) for the bright ($14.0 \le G_{\mathrm{v3.5}} \le 20.0$) tier across all `14,850.2 deg²` of the lonely sky and `1,182.0 deg²` of Euclid DR1 overlap.

- **Empirical `EPOCH_ASTROMETRY` calibration:** Fitting along-scan AF1–AF9 transit coordinates (strictly excluding Sky Mapper index 0 per Hernández et al. 2026 Sect. 5.1.4) with static scan-angle harmonics ($M_2$: $\cos 2\psi, \sin 2\psi, \cos 3\psi, \sin 3\psi$) versus combined 5-parameter motion ($M_3$) retains **`11 / 12` (`91.7%`)** spectroscopically confirmed UCDs (`med pm_m3_sig = 1.22`, `pm_m3 <= 0.63 mas/yr`, `harm2 <= 0.86 mas`) while rejecting **`12 / 12` (`100.0%`)** matched DESI stars and DR4 non-single-star (NSS) binaries (`med pm_m3_sig = 782–1,294`).
- **100% rejection of bright unresolved foreground binaries:** Running `EPOCH_ASTROMETRY` across the top `45` unvetoed Stage 4B bright survivors eliminates **`34 / 45` (`75.6%`)**, including **`12 / 12` (`100%`)** of the brightest ($G = 15.6$–$16.6$) non-Euclid `PSF` candidates (unmasked as tight binaries with `pm_m3 = 1.37–232 mas/yr` and `harm2 = 1.2–84 mas`) plus `3` Euclid stars/binaries (`4769076061359407872` with `pm_m3 = 1.33 mas/yr`, `3.84 sigma`, and point-like `2882619566171392640` / `4872871230332531584`).
- **Visually verified Gold bright lonely-UCD shortlist:** Across the entire **`1,182.0 deg²`** Euclid DR1 $\cap$ lonely-sky footprint (`1,113.2 deg²` strict $1.5\,R_{\mathrm{vir}}$), exactly **`10` Gold** (strict $1.5\,R_{\mathrm{vir}}$) and **`1` Silver** (`4755425482764342400`, primary $1.51\,R_{\mathrm{vir}}$ from NGC 1291) candidates survive every single gate: all `11 / 11` are genuinely resolved, smooth, round compact stellar systems in 0.16" Euclid VIS imaging ($R_e = 0.127''$–$0.307''$, $e = 0.06$–$0.20$), dead-static over 66 months (`67–135` transits, `pm_m3 = 0.046–0.371 mas/yr`, `0.23–1.45 sigma`), and completely isolated from nearby galaxies in 120" environments.
- **$D < 18\,\mathrm{Mpc}$ space-density constraint:** For M60-UCD1-class luminous systems ($M_G = -11.5$, full $18.0\,\mathrm{Mpc}$ horizon), the exhaustive `1,113.2 deg²` Euclid + `EPOCH_ASTROMETRY` strict volume ($V_{\mathrm{eff}} = 443.4\,\mathrm{Mpc}^3$) sets an immediate pre-spectroscopy 95% Poisson upper limit of **`n_lonely < 0.0383 Mpc^-3`** (`N = 10` Gold), dropping to **`< 6.76 × 10^-3 Mpc^-3`** if spectroscopy of these 10 targets yields zero local UCDs — while the full `14,850.2 deg²` bright volume ($V_{\mathrm{eff}} = 6,348.1\,\mathrm{Mpc}^3$) reaches a 95% sensitivity floor of **`< 4.72 × 10^-4 Mpc^-3`** (`3.1%` of local $M_* \ge 0.1\,M_{*,\mathrm{MW}}$ galaxies).

---

## 1. Gaia DR4 DataLink `EPOCH_ASTROMETRY` Calibration

**Objective:** Empirically calibrate the separation between static, resolved extragalactic UCDs (whose elevated `astrometric_gof_al` arises purely from scan-angle-dependent centroid shifts $\cos 2\psi, \sin 2\psi, \cos 3\psi, \sin 3\psi$) and moving Galactic stars or tight binaries using live Gaia DR4 DataLink `EPOCH_ASTROMETRY` transits.

**Method:** Using `src/bubbletea_dr4/datalink.py` (verified by `tests/test_datalink.py`), we retrieved per-transit along-scan observations for `12` bright spectroscopically confirmed UCDs (`s01_confirmed_ucds_dr4_v1.parquet`, $G \le 19.5$, `astrometric_gof_al >= 3.0`), `6` DESI stars, and `6` DR4 NSS binaries using 1-source-per-GET concurrent ESA DataLink requests. For every source we discarded Sky Mapper index 0, kept AF1–AF9 transits, and fit four nested linear models ($M_0$ static point, $M_1$ 5-parameter moving, $M_2$ static scan harmonics, and $M_3$ combined scan harmonics + 5-parameter motion) with $\chi^2_\nu$-inflated parameter uncertainties.

```{figure} ../../../figures/s05_verification/fig01_s05a_epoch_astrometry_calibration.png
:width: 100%
:align: center

**Empirical Gaia DR4 `EPOCH_ASTROMETRY` calibration (`records/s05_verification/s05a_epoch_astrometry_calibration.csv`).** *(a)* Residual proper-motion significance after subtracting static scan-angle harmonics ($M_3$) versus $\Delta\mathrm{BIC}(M_2 - M_1)$ cleanly separates `11 / 12` confirmed UCDs (`91.7%` static recall) from `12 / 12` (`100%` rejected) DESI stars and DR4 NSS binaries. *(b)* Example confirmed UCD along-scan residuals folded by scan angle $\psi \bmod 180^\circ$ showing static harmonic structure. *(c)* Example DR4 NSS binary showing time-coherent proper motion and orbital residuals.
```

**Measurement:** Across all `12` confirmed UCDs (`54–81` transits each), `11 / 12` (`91.7%`) pass `epoch_static_consistent` with median `pm_m3_sig_inflated = 1.22`, maximum `pm_m3 = 0.63 mas/yr`, and maximum `harm2_amp_mas = 0.86 mas`. Conversely, `0 / 6` DESI stars (`med pm_m3_sig = 1,294`) and `0 / 6` DR4 NSS binaries (`med pm_m3_sig = 782`) pass (`100%` contaminant rejection).

**Consequence:** In addition to `epoch_static_consistent` (`pm_m3_sig_inflated <= 3.0`), the confirmed UCD distribution establishes an exact physical amplitude guard (`pm_m3_mas_yr <= 1.0`, `harm2_amp_mas <= 2.5`, `n_transits >= 25`) that prevents sparse-transit bright binaries with inflated $\chi^2_\nu$ error bars from masquerading as static sources.

---

## 2. Stage 5A Bright Shortlist & Visual Cutout QA

**Objective:** Vet all `14` Euclid DR1 `Option E_core` bright survivors plus the `31` highest-priority remaining bright Stage 4B L4 survivors (`45` total) using live DR4 `EPOCH_ASTROMETRY` and multi-scale imaging (`24"` Legacy DR10 close-up, `120"` Legacy DR10 environment, and `10"` Euclid DR1 VIS/NISP).

**Method:** Running `scripts/s05_verification/run_s05a_datalink_and_qa.py` fetched `45 / 45` `EPOCH_ASTROMETRY` transit time series (`0` failures) and downloaded multi-scale cutouts into `/Users/shuang/data/gaia/storage/qa/s05_bright_candidates/`. We visually audited all `10` Gold and `1` Silver candidates across all three image panels.

```{figure} ../../../figures/s05_verification/fig02_s05a_top_bright_mosaic.png
:width: 100%
:align: center

**Multi-scale visual QA mosaic of the six brightest Stage 5A Gold lonely-UCD candidates.** Left: Legacy Survey DR10 $24''$ $grz$ close-up. Center: Legacy Survey DR10 $120''$ environment (cyan cross marks target). Right: $10''$ Euclid DR1 VIS ($0.16''$ FWHM) greyscale showing smooth, round, compact resolved profiles ($R_e = 0.13''$–$0.31''$) with zero diffraction spikes, zero spiral arms, and zero unmasked nearby dwarf hosts.
```

**Measurement:** Of the `45` vetted bright survivors, **`34` (`75.6%`) are Rejected**:
- `17` by Euclid VIS compactness (`pass_option_e` but outside Fornax-calibrated `Option E_core`),
- `15` by `EPOCH_ASTROMETRY` proper motion or high-amplitude binary wobble — including **`12 / 12` (`100%`)** of the brightest ($G = 15.6$–$16.6$) non-Euclid `PSF` sources and Euclid `Option E_core` tight binary `4769076061359407872` (`pm_m3 = 1.33 mas/yr`, `3.84 sigma`, `dBIC = -456`),
- `2` by Euclid VIS point-source morphology (`2882619566171392640` with visible 6-point VIS diffraction spikes at $R_e = 0.019''$, and `4872871230332531584` at $R_e = 0.002''$).

All **`10` Gold** (strict $1.5\,R_{\mathrm{vir}}$) and **`1` Silver** (primary $1.51\,R_{\mathrm{vir}}$) survivors (`records/s05_verification/s05a_bright_lonely_shortlist.csv`) pass visual QA cleanly:

| Gaia DR4 `source_id` | Tier | RA, Dec (deg) | $G_{\mathrm{v3.5}}$ | $G_{BP}-G_{RP}$ | $R_{e,\mathrm{Euc}}$ (`"`) | $e_{\mathrm{Euc}}$ | $\mu_{M3}$ (mas/yr) | S/N | $N_{\mathrm{tr}}$ | Nearest halo ($R_{\mathrm{vir}}$) |
| --- | :---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `4714046706978779008` | **Gold** | 34.878, −59.812 | 19.67 | 1.32 | 0.273 | 0.192 | 0.21 | 1.02 | 76 | NGC 1316 (`5.88`) |
| `4875395468510753280` | **Gold** | 76.708, −31.256 | 19.71 | 1.24 | 0.265 | 0.202 | 0.15 | 0.95 | 95 | UGCA 108 (`5.55`) |
| `4812772302714535040` | **Gold** | 77.698, −42.286 | 19.75 | 1.12 | **0.127** | **0.062** | 0.21 | 1.39 | 73 | NGC 1808 (`3.92`) |
| `4954972652633720832` | **Gold** | 28.623, −44.495 | 19.80 | 1.05 | 0.167 | 0.114 | 0.17 | 0.61 | 86 | NGC 1316 (`4.31`) |
| `4743221079791371392` | **Gold** | 34.461, −54.262 | 19.80 | 1.23 | 0.231 | 0.149 | 0.18 | 0.93 | 86 | NGC 1316 (`4.84`) |
| `4872386788083378048` | **Gold** | 67.673, −32.109 | 19.83 | 1.06 | 0.307 | 0.113 | 0.22 | 0.80 | 84 | NGC 1532 (`2.41`) |
| `4733713911984999424` | **Gold** | 48.908, −55.519 | 19.90 | 1.35 | 0.289 | 0.134 | 0.06 | 0.23 | 67 | ESO 116-G012 (`4.67`) |
| `4741697564696041984` | **Gold** | 39.417, −53.371 | 19.97 | 1.23 | 0.210 | **0.067** | 0.37 | 1.45 | 72 | NGC 1316 (`4.26`) |
| `4880361962533978752` | **Gold** | 75.178, −27.691 | 19.97 | 1.38 | 0.246 | 0.122 | 0.12 | 0.56 | 92 | NGC 1316 (`5.39`) |
| `4968227437105436288` | **Gold** | 33.276, −35.798 | 19.99 | 1.31 | 0.184 | 0.096 | 0.31 | 1.27 | 135 | NGC 1316 (`3.34`) |
| `4755425482764342400` | Silver | 46.348, −43.448 | 19.70 | 1.18 | 0.203 | **0.063** | **0.05** | **0.30** | 93 | NGC 1291 (`1.51`) |

**Consequence:** Candidate `4812772302714535040` ($G=19.75$, $R_e = 0.127''$, $e = 0.062$, $\mu_{\max}-m = -2.28$, `3.92 R_vir` from NGC 1808) is our sharpest M60-UCD1-class spectroscopic target ($R_e = 11\,\mathrm{pc}$ if at $18\,\mathrm{Mpc}$), followed closely by the warm old-population round spheroids `4741697564696041984`, `4714046706978779008`, `4743221079791371392`, `4733713911984999424`, and `4968227437105436288`. Two bluer Gold targets (`4954972652633720832` and `4872386788083378048`) may represent either young/metal-poor local compact systems or $z \sim 0.1$ blue compact dwarfs. Because compact $z \sim 0.05$–$0.25$ early-type galaxies ("red nuggets") remain photometrically and morphologically degenerate with local UCDs without radial velocities, optical spectroscopy on a 4–8 m southern telescope (e.g., Magellan, VLT, Gemini-S, or 4MOST) is the decisive final discriminator for these `10` Gold targets.

---

## 3. Stage 5B Local ($D < 18\,\mathrm{Mpc}$) Space-Density Constraint

**Objective:** Convert our empirically measured selection efficiency and exhaustive bright Euclid+DataLink yield into exact, referee-proof $D < 18\,\mathrm{Mpc}$ comoving space-density bounds $n_{\mathrm{lonely}}(M_G)$.

**Method:** `scripts/s05_verification/compute_s05b_space_density.py` integrates $V_{\mathrm{eff}}(M_G) = \Omega \int_{0.5\,\mathrm{Mpc}}^{\min(18, D_{\mathrm{lim}})} \epsilon_{\mathrm{tot}}\,P_{\mathrm{det,OptD}}(G(D))\,D^2\,\mathrm{d}D$ using: (1) Stage 2 empirical `Option D` recall $P_{\mathrm{det}}(G)$ measured strictly on Legacy-covered confirmed DR4 UCDs (`80.0%` at $G \le 20.0$), (2) Stage 4A Fornax `Option E_core` recall (`93.2%`), (3) Stage 5A `EPOCH_ASTROMETRY` static recall (`91.7%`), and (4) exact HEALPix order-8 solid angles (`14,850.2 deg²` full primary; `1,182.0 deg²` Euclid primary; `1,113.2 deg²` Euclid strict). Exact one-sided 95% Garwood Poisson upper limits are evaluated for the exhaustive Euclid strict yield (`N = 10` Gold) and for the $N = 0$ spectroscopic sensitivity floors.

```{figure} ../../../figures/s05_verification/fig03_s05b_space_density_constraint.png
:width: 100%
:align: center

**Local ($D < 18\,\mathrm{Mpc}$) bright ($G \le 20.0$) lonely-UCD effective volume and number-density constraints (`records/s05_verification/s05b_space_density_constraints.csv`).** *(a)* Effective surveyed volume versus $M_G$ for the full `14,850.2 deg²` lonely sky (blue solid) and the exhaustively Euclid+DataLink-vetted `1,113.2 deg²` strict overlap (vermilion dash-dot). *(b)* Exhaustive Euclid 95% Poisson upper limit (`N = 10` Gold, vermilion solid) compared to the Euclid $N=0$ spectroscopic floor (ochre dashed), the full-sky $N=0$ floor (blue dotted), and the Stage 3 local massive-galaxy space density ($0.0153\,\mathrm{Mpc}^{-3}$, grey dash-dot).
```

| $M_G$ (mag) | $D_{\mathrm{lim}}$ (Mpc) | $V_{\mathrm{eff,full}}$ ($\mathrm{Mpc}^3$) | $V_{\mathrm{eff,Euc}}$ ($\mathrm{Mpc}^3$) | Exhaustive Euclid 95% UL (`N=10`) ($\mathrm{Mpc}^{-3}$) | Full-sky 95% floor (`N=0`) ($\mathrm{Mpc}^{-3}$) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| −12.0 | 18.00 | 5,883.8 | 411.0 | $< 0.0413$ | $< 5.09 \times 10^{-4}$ |
| **−11.5** | **18.00** | **6,348.1** | **443.4** | **$< 0.0383$** | **$< 4.72 \times 10^{-4}$** |
| −11.0 | 15.85 | 4,476.5 | 312.7 | $< 0.0542$ | $< 6.69 \times 10^{-4}$ |
| −10.5 | 12.59 | 2,243.5 | 156.7 | $< 0.1082$ | $< 1.34 \times 10^{-3}$ |
| −10.0 | 10.00 | 1,124.3 | 78.5 | $< 0.2160$ | $< 2.66 \times 10^{-3}$ |
| −9.5 | 7.94 | 563.4 | 39.4 | $< 0.4310$ | $< 5.32 \times 10^{-3}$ |
| −9.0 | 6.31 | 282.3 | 19.7 | $< 0.8602$ | $< 1.06 \times 10^{-2}$ |

**Consequence:** Even prior to obtaining a single new spectrum, our exhaustive `1,113.2 deg²` Euclid + DR4 `EPOCH_ASTROMETRY` search already bounds luminous ($M_G \le -11.5$) lonely UCDs to $< 0.038\,\mathrm{Mpc}^{-3}$ ($2.5\times$ the local massive-galaxy density). Obtaining 10 short optical spectra of our Gold shortlist immediately sharpens the Euclid bound by $5.7\times$ (to $< 6.8 \times 10^{-3}\,\mathrm{Mpc}^{-3}$ if $N=0$), or delivers the first spectroscopically confirmed isolated local-Universe UCD closer than Virgo.
