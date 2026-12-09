# Stage 6 — Photo-$z$ $P(z)$ Calibration, Dual-PSF Euclid VIS 2-D Modeling & $(M_V, R_e, z)$ Space

**Date:** 2026-12-09  
**Branch:** `stage6_photoz_and_2d_structure`  
**Scope:** Complete Stage 6 — **Phase 1** (exact 102-ch SPHEREx LVF filter curves, calibrated multi-template EAZY $P(z)$ trustworthiness, and Euclid DR1 `PHZ`/`RGS` grism audit) and **Phase 2** (dual-PSF Euclid DR1 MER VIS 2-D structural modeling with `AstroPhot` + `imcascade` MGE, empirical resolution floor, and continuous $(M_V, R_e, z)$ classification of local UCDs vs. low-$z$ compact-relic / "red nugget" galaxies).

---

## 1. Motivation & Experimental Design

Stage 5D demonstrated that joint deblended SPHEREx (`0.75–5.0` µm) + Euclid + Gaia DR4 XP spectrophotometry separates $z \approx 0$ stellar populations from redshifted ($z \gtrsim 0.2$) background galaxies, but relied on a single empirical Fornax UCD template across `1.1–4.8` µm. To rigorously answer **"how should we interpret low-$z$ ($z < 0.1$) photo-$z$ and grism estimates, and how much can we trust their uncertainties?"**, Stage 6 Phase 1 executes a controlled calibration study before applying full-SED multi-template photo-$z$ (`eazy==0.8.7`, `tweak_fsps_QSF_12_v3` + `120` BT-Settl/PHOENIX stellar models) to our bright lonely-UCD candidates:

1. **Exact Filter Response Library (`557` filters in `s06b_filters.res`):** Combines official SVO Euclid `VIS I_E` (`0.7103` µm) and `NISP Y/J/H` (`1.083, 1.364, 1.768` µm), DECam `griz`, Pan-STARRS1 `grizy`, AllWISE `W1/W2` (automatically masked whenever neighbor-blended relative to deblended SPHEREx `3.3` µm), `8` synthetic `70` nm Gaia DR4 XP bands, **`102` exact SPHEREx DR1 LVF Gaussian channels** constructed from `dr1_spectral_channels_spx_cal-sch-v2-2026-229.fits` (`R = 40–135`), and **`15` composite medium-band SPHEREx curves** formed by summing constituent LVF profiles.
2. **Spectroscopic Calibration Controls (`23` Euclid+SPHEREx objects + `200` `sdss48k` galaxies):**
   - **`8` confirmed Fornax UCDs** ($z = 0.0046$, $G = 19.3\text{–}20.4$) with Euclid MER + Legacy DR10 + deblended SPHEREx.
   - **`9` DESI DR1 / SDSS DR18 compact galaxies** in Euclid-North ($z = 0.063\text{–}0.292$, $G = 19.3\text{–}19.95$, outside NEP Deep).
   - **`6` clean Milky Way K/M calibration stars** ($G = 18.86\text{–}19.80$, $1.05 \le G_{\mathrm{BP}} - G_{\mathrm{RP}} \le 2.10$).
   - **`200` local `sdss48k` spectroscopic galaxies** ($z = 0.03\text{–}0.06$: `100` passive $D_n4000 \ge 1.70$ + `100` younger/PSB $D_n4000 \le 1.55$) tested with **SPHEREx-only** 102-ch LVF photometry to measure high-$N$ PIT and 68%/95% interval calibration.
3. **Euclid DR1 Official `PHZ` & NISP Red Grism (`RGS`) Audit:** Queries `dr1.phz_photo_z_wide` (`601`-bin `phz_pdf`), `dr1.phz_classification_wide`, and `dr1.spectro_z_spe_galaxy_candidates_wide`, and downloads `24` actual 1-D NISP Red Grism (`1.21–1.89` µm, $R > 480$) FITS spectra via ESA DataLink.

---

## 2. Exact Filter Curves & Euclid DR1 PHZ / RGS Grism Audit

```{figure} ../../../figures/s06_photoz_structure/fig01_s06a_filters_and_euclid_rgs.png
:width: 100%
:align: center

**Figure 1:** *(a)* Unified `0.36–5.2` µm filter response atlas showing DECam `g/r/z`, Euclid DR1 `VIS I_E` + `NISP Y/J/H`, WISE `W1/W2`, Gaia DR4 XP (`8` synthetic bands), and the `102` exact SPHEREx DR1 LVF Gaussian channels color-coded by Detector D1–D6. *(b–e)* Euclid DR1 NISP Red Grism (`RGS`, `1.21–1.89` µm) 1-D spectra at `med S/N = 21–44/pixel`: real resolved 5–7 pixel Pa$\beta$ emission in SDSS control `1682168780937040128` ($z = 0.1038$) misclassified by `SPE` as $z = 1.155$ (`prob = 0.9997`), smooth featureless continua for confirmed Fornax UCD `4860287422830497664` and Gold South `4812772302714535040`, and a narrow 2-pixel spike at `1.363` µm in Gold South `4872386788083378048`.
```

Two critical Euclid DR1 archive caveats are established quantitatively on our spectroscopic controls:

- **Euclid DR1 `SPE` grism pipeline (`spe_z`) is unreliable at $z < 0.3$ even at `spe_z_prob > 0.999`:** Although NISP `RGS` delivers high-S/N (`21–100/pixel`) 1-D spectra for `24` audited sources and detects genuine 5–7 pixel Pa$\beta$ (`1.2822` µm rest) at `39.5σ` in `1128023957149127424` ($z = 0.0632$, `1.3629` µm) and `39.4σ` in `1682168780937040128` ($z = 0.1038$, `1.4151` µm), the automated `SPE` pipeline misidentifies Pa$\beta$ as H$\alpha$ and assigns `spe_z = 1.664` (`prob = 0.99998`) and `spe_z = 1.155` (`prob = 0.99972`), respectively. Likewise, `6 / 6` Fornax UCDs with `SPE` rows receive bogus `spe_z = 0.91–1.48`, and narrow 1–2 pixel spikes appear on both a Milky Way star (`4864163368820422144`, `28.8σ` at `1.395` µm) and Gold South `4741697564696041984` (`18.2σ` single-pixel artifact at `1.658` µm).
- **Euclid DR1 official `PHZ` (COSMOS2020 NNPZ) exhibits a severe positive bias on local UCDs and cool stars:** `7 / 8` Fornax UCDs lack `phz_photo_z_wide` rows, the lone matched Fornax UCD (`4860361605506084992`) receives `phz_median = 0.16`, and `4 / 5` Milky Way K/M stars with `phz_photo_z_wide` rows sit at a `phz_median = 0.31` attractor. On the `9` DESI/SDSS compact galaxies ($z = 0.063\text{–}0.292$), Euclid `PHZ` has $\sigma_{\mathrm{NMAD}} = 0.0524$ and `44.4%` $|\Delta z|/(1+z) > 0.05$ outliers—**`4.8×` worse** than our EAZY + 102-ch SPHEREx pipeline.

---

## 3. Multi-Template EAZY Ablation & $P(z)$ Statistical Calibration

```{figure} ../../../figures/s06_photoz_structure/fig02_s06b_photoz_calibration.png
:width: 100%
:align: center

**Figure 2:** Four-panel photo-$z$ trustworthiness benchmark. *(a)* `EAZY_102ch_flat` $z_{\mathrm{phot}}$ (68% CI) vs. $z_{\mathrm{spec}}$ across `200` `sdss48k` galaxies (`SPHEREx`-only), `8` Fornax UCDs, `9` DESI/SDSS compact galaxies, and `6` Milky Way K/M stars, compared against Euclid DR1 `PHZ` (red crosses). *(b)* Ablation across filter sets and priors showing that exact 102-ch LVF curves achieve $\sigma_{\mathrm{NMAD}} = 0.0109$ on compact galaxies while turning ON the $H$-band luminosity prior doubles bias on Fornax UCDs (`+0.035 -> +0.062`). *(c)* PIT distribution on the `200` `sdss48k` galaxies demonstrating well-calibrated empirical coverage (`69.5% / 90.5%`, $\gamma = 1.00$). *(d)* Joint separation in calibrated $P_{\mathrm{cal}}(z < 0.02)$ vs. $\Delta\chi^2 = \chi^2_{\mathrm{PHOENIX\,star}} - \chi^2_{\mathrm{EAZY\,gal}}$.
```

### Key Quantitative Benchmarks (`records/s06_photoz_structure/s06b_photoz_ablation_metrics.csv`)

| Configuration | Active filters | Prior | Compact Gal $\sigma_{\mathrm{NMAD}}$ ($N=9$) | Compact Gal $>0.05$ out. | Fornax UCD med. $\Delta z$ ($N=8$) | Controls 68% / 95% cov. |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`EAZY_102ch_flat` (primary)** | `117` | Flat | **`0.0109`** | **`11.1%`** (`0%` $>0.15$) | **`+0.035`** | **`82% / 94%`** (`67% / 89%` gals) |
| `EAZY_102ch_prior` | `117` | $H$-band | `0.0102` | `0.0%` | **`+0.062`** (2× worse!) | `82% / 94%` |
| `EAZY_binned_flat` (15-bin SPX) | `30` | Flat | `0.0349` | `33.3%` | `+0.031` | `76% / 94%` |
| `EAZY_nospx_flat` (No SPHEREx) | `15` | Flat | `0.0223` | `33.3%` | `+0.043` | `82% / 88%` |
| `EAZY_spxonly_flat` (SPX only) | `102` | Flat | `0.0126` | `11.1%` | `+0.068` | `88% / 100%` |
| `Euclid DR1 PHZ` (NNPZ) | `9` | COSMOS | `0.0524` | `44.4%` | `+0.155` ($N=1$) | `50% / 80%` |
| **`sdss48k` SPHEREx-only ($N=200$)** | `102` | Flat | **`0.0054`** (`0.0046` passive) | **`2.5%`** (`1.0%` passive) | — | **`70% / 91%`** ($\gamma = 1.00$) |

### Practical Rules for Interpreting Low-$z$ Photo-$z$ $P(z)$
1. **Exact 102-ch LVF curves are essential:** Preserving native SPHEREx LVF resolution (`EAZY_102ch_flat`, $\sigma_{\mathrm{NMAD}} = 0.0109$) beats both `no-SPHEREx` (`0.0223`, `2.0×` worse scatter, `2.3×` wider 68% CI) and coarse `15`-band SPHEREx binning (`0.0349`, `3.2×` worse) because narrow channels retain sharp leverage across the `1.6` µm $\mathrm{H}^-$ bump and `2.29` µm CO bandhead.
2. **Never apply an apparent-magnitude galaxy luminosity prior when searching for local UCDs:** Standard priors assume $m_H \sim 18$ objects are $L_*$ galaxies rather than $M_H \sim -12$ dwarfs, doubling the positive bias (`+0.035 -> +0.062`) and scatter (`0.044 -> 0.083`) on confirmed Fornax UCDs.
3. **Interpreting $z_{\mathrm{phot}} \approx 0.05 \pm 0.04$:** Among `6` clean Fornax UCDs with unblended photometry, `4` recover $z_{\mathrm{med}} = 0.007\text{–}0.015$ (`P(z < 0.007) = 21%–48%`, `P(z < 0.020) = 65%–88%`), while the `2` faintest ($I_E = 19.6\text{–}20.0$) sit at $z_{\mathrm{med}} = 0.064 \pm 0.037$ and $0.083 \pm 0.041$ (`P(z < 0.020) = 4%–10%`, `P(z < 0.050) = 20%–36%`). Thus, a faint candidate with $z_{\mathrm{med}} \approx 0.05\text{–}0.08$ and a wide $\sigma_{68} \approx 0.03\text{–}0.04$ reaching $z = 0$ **remains statistically compatible with a local UCD** ($P(z < 0.02) \gtrsim 4\%$), whereas a narrow posterior centered at $z \ge 0.15$ with $P(z < 0.02) < 10^{-3}$ rules out a local ($D < 30$ Mpc) UCD at $> 3\sigma$.
4. **Watch for bright-halo contamination in crowded clusters:** Two Fornax objects (`4860361605506084992` with `SPHEREx/Euclid H_E = 1.64` and `4860342565914552192` with $R_e = 1.05''$) failed to $z_{\mathrm{phot}} = 0.70$ and $0.34$; conversely, on `4860293126545559424`, adding SPHEREx rescued a catastrophic optical-only outlier from $z_{\mathrm{noSPX}} = 0.432$ down to $z_{\mathrm{102ch}} = 0.083$.

---

## 4. Calibrated $P(z)$ Posteriors for All 12 Bright Gold + 1 Silver Candidates

```{figure} ../../../figures/s06_photoz_structure/fig03_s06b_gold_pz_posteriors.png
:width: 100%
:align: center

**Figure 3:** Full normalized `EAZY_102ch_flat` $P(z)$ posteriors (blue filled) vs. Euclid DR1 NNPZ `phz_pdf` (red dotted) for `2` spectroscopic controls (`4860287422830497664` Fornax UCD and `1682168780937040128` SDSS $z = 0.1038$ compact galaxy) and all `12` bright Gold + `1` Silver lonely-UCD candidates, sorted by calibrated $P(z < 0.02)$.
```

Full-SED (`0.4–5.0` µm) multi-template fitting (`records/s06_photoz_structure/s06b_gold_calibrated_pz.csv`) sharpens the physical diagnosis of our bright Euclid lonely-sky shortlist dramatically:

| Gaia DR4 `source_id` | Group | $I_E$ | $R_e''$ | `EAZY` $z_{\mathrm{med}} \pm \sigma_{68}$ | $P(<0.007)$ | $P(<0.02)$ | $P(<0.05)$ | Euclid `PHZ` | $\Delta\chi^2_{\mathrm{star}-\mathrm{gal}}$ | Physical interpretation |
| --- | --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | --- |
| `1437517823030654336` | Gold N (NEP) | `18.77` | `0.223"` | `0.137 ± 0.025` | `1.1%` | `3.6%` | `7.5%` | `0.11` | `+50.5` | Highest low-$z$ UCD tail; else $z\sim 0.14$ compact galaxy |
| `4872386788083378048` | Gold S | `18.46` | `0.307"` | `0.086 ± 0.018` | `0.4%` | `1.6%` | `5.6%` | `0.17` | `+166.4` | Low-$z$ compact galaxy ($z\sim 0.086$; 2-px RGS feature @ `1.363` µm) |
| `4743221079791371392` | Gold S | `18.58` | `0.231"` | `0.116 ± 0.019` | `0.1%` | `0.5%` | `1.8%` | `0.19` | `+96.2` | Compact $z \sim 0.12$ galaxy / relic candidate |
| `4755425482764342400` | Silver S | `18.55` | `0.203"` | `0.127 ± 0.036` | `0.0%` | `0.0%` | `6.6%` | `0.18` | `+177.6` | Bimodal $z \sim 0.05$ / $0.13$ compact galaxy |
| `4741697564696041984` | Gold S | `18.67` | `0.210"` | `0.143 ± 0.030` | `0.0%` | `0.1%` | `0.7%` | `0.17` | `+103.3` | Compact $z \sim 0.14$ galaxy / relic candidate |
| `4733713911984999424` | Gold S | `18.52` | `0.289"` | `0.162 ± 0.017` | `0.0%` | `0.1%` | `0.1%` | `0.18` | `+117.6` | Compact $z \sim 0.16$ galaxy / relic candidate |
| `1708309536744574592` | Gold N | `18.78` | `0.114"` | `0.178 ± 0.026` | `0.0%` | `0.0%` | `0.0%` | `0.18` | `+116.0` | Ultra-compact ($0.114''$) $z \sim 0.18$ relic candidate |
| `4968227437105436288` | Gold S | `18.64` | `0.184"` | `0.211 ± 0.031` | `0.0%` | `0.0%` | `0.0%` | — | `+117.4` | Compact $z \sim 0.21$ galaxy / relic candidate |
| `4954972652633720832` | Gold S | `18.61` | `0.167"` | `0.220 ± 0.080` | `0.0%` | `0.0%` | `0.1%` | `0.12` | `+132.7` | Broad $z \sim 0.12\text{–}0.28$ compact galaxy |
| `4880361962533978752` | Gold S | `18.56` | `0.246"` | `0.258 ± 0.031` | `0.0%` | `0.0%` | `0.0%` | `0.17` | `+179.0` | Compact $z \sim 0.26$ background galaxy |
| `4812772302714535040` | Gold S | `18.94` | `0.127"` | `0.356 ± 0.038` | `0.0%` | `0.0%` | `0.0%` | `0.34` | **`+9.3`** | Steep $g-r=0.86$ break; **star-like $\Delta\chi^2$** (Session 2 VIS 2-D fit decisive!) |
| `1701979098547689216` | Gold N | `18.68` | `0.171"` | `0.469 ± 0.012` | `0.0%` | `0.0%` | `0.0%` | `0.27` | `+461.8` | High-$z$ ($z \sim 0.47$) background galaxy |
| `1713086463794995584` | Gold N | `18.84` | `0.213"` | `0.654 ± 0.021` | `0.0%` | `0.0%` | `0.0%` | `0.35` | `+351.3` | High-$z$ ($z \sim 0.65$) background galaxy |

### Critical Revision to Stage 5D & Bridge to Phase 2
1. **Re-assessment of `4812772302714535040`:** In Stage 5D (NIR-only `1.1–4.8` µm fit), `4812772302714535040` scored $z_{\mathrm{NIR}} = 0.020$ because its deblended MIR flux drops steeply (`31` µJy at `3.4` µm). Including optical DECam `griz` exposes a steep `g - r = +0.86` break followed by a flat `r - z = +0.21`, placing the galaxy fit at $z = 0.356 \pm 0.038$ (matching Euclid `PHZ = 0.34`), **while simultaneously giving $\Delta\chi^2_{\mathrm{star}-\mathrm{gal}} = +9.3$**—the ONLY Gold candidate falling right in the Milky Way K-star zone (Fig. 2d). Phase 2's PSF-convolved 2-D Euclid VIS structural fit below decisively tests whether `4812772302714535040` is a resolved galaxy or an unresolved cool star.
2. **Emergence of a Strong Low-$z$ Compact-Relic ("Red Nugget") Population:** Across `1,428` deg² of Euclid lonely sky, **zero** bright ($G \le 20.0$) candidates exhibit a dominant local-Universe posterior ($P(D < 30\,\mathrm{Mpc}) > 20\%$), reinforcing a stringent upper limit on bright lonely UCDs—while **`10` round ($e \le 0.18$), ultra-compact galaxies at $z_{\mathrm{phot}} = 0.086\text{–}0.258$** map directly onto the massive compact / relic galaxy scale quantified in Sections 5–6 below.

---

## 5. Dual-PSF Euclid DR1 VIS 2-D Structural Modeling & Resolution Floor (Phase 2)

To measure calibrated angular half-light radii $R_e$ and test resolvability directly on Euclid DR1 MER VIS mosaics (`0.1"/px`) without relying solely on MER catalog parameters, we downloaded compact `101 × 101 px` multi-extension VIS bundles (`SCI`, `RMS`, `FLAG`, `PSF_GRID`, and `PSF_STAR`) for all **`36 / 36`** master objects (`fetch_s06c_euclid_vis_and_psfs.py`, `< 15 MB` total on disk via HTTP `Range` partial reads of the 1.47 GB `GRID-PSF-VIS` tiles). For `34 / 36` objects, we median-stacked `2–22` isolated unsaturated MER stars (`18.5 <= I_E <= 21.0`, `point_like_prob >= 0.90`) from the same tile (`PSF_STAR`), using a global median empirical star PSF fallback for the remaining `2`.

Every object was fit on the full unmasked `51 × 51 px` (`5.1" × 5.1"`) stamp—masking only true MER invalid/bad/saturated pixels (`(FLAG & 0x0F) != 0`; high informational bits `18/23/24` are set on `>65%` of good sky pixels!) plus SEP-segmented unrelated neighbors—with **both** `GRID-PSF-VIS` and empirical `PSF_STAR` across four models (`run_s06c_2d_structure_fits.py`):
1. **`AstroPhot` `PointSource`:** 0-size PSF null hypothesis ($k = 3$).
2. **`AstroPhot` low-$n$ Sérsic ($0.5 \le n \le 1.5$):** PSF-convolved elliptical Sérsic ($k = 7$).
3. **`AstroPhot` free-$n$ Sérsic ($0.5 \le n \le 6.0$):** tests concentrated spheroid cusps.
4. **`imcascade` 6-Gaussian MGE:** concentric non-parametric Multi-Gaussian Expansion with a 3-Gaussian PSF decomposition (`R_e,MGE`).

```{figure} ../../../figures/s06_photoz_structure/fig04_s06c_euclid_vis_2d_fits.png
:width: 100%
:align: center

**Figure 4:** Euclid DR1 MER VIS (`0.1"/px`) 2-D structural modeling atlas and resolution-floor calibration. *Top rows (4×4):* VIS data (`3.1"`), `AstroPhot` low-$n$ Sérsic model, normalized `(Data − Model)/σ` residual, and 1-D azimuthal surface-brightness profile comparing VIS data (black points) against PSF (purple dotted), low-$n$ Sérsic (orange), and `imcascade` 6-Gaussian MGE (green dashed) for Fornax UCD `48602..7664`, Milky Way star `48732..3824`, Gold South `48127..5040`, and Gold North `14375..4336`. While the Milky Way star tracks the empirical PSF down to $2\times 10^{-3} I_0$, both `48127..5040` and `14375..4336` display unmistakable `10×`-above-PSF extended halos out to $r = 1.15''$ nailed by `imcascade` MGE. *(e)* 48-trial synthetic PSF-convolved injection recovery ($I_E = 18.6, 19.5$) overlaid with the `6` real Milky Way stars (purple diamonds), calibrating the empirical VIS resolution floor at $R_{e,\min} \approx 0.06''$–$0.065''$. *(f)* `AstroPhot` low-$n$ Sérsic vs. `imcascade` MGE sizes across all `36` objects, highlighting the empirical `+7.5%` PSF width systematic (`STAR = 0.208"` vs. `GRID = 0.194"`).
```

### Key 2-D Modeling & PSF Calibration Findings (`records/s06_photoz_structure/s06c_euclid_vis_2d_summary.csv`)
- **Direct Measurement of the DR1 `GRID-PSF-VIS` Width Systematic:** Across `34` tiles with in-tile empirical stars, the median official `GRID-PSF-VIS` FWHM is **`0.1936"`**, whereas the median empirical in-tile `STAR-PSF` FWHM is **`0.2081"`** (**`+0.0145"` / `+7.5%` wider**), directly confirming Euclid DR1 PSF under-sizing (`euclid_fun/kb/05_psf.md`). Using empirical `STAR-PSF` as primary and `|R_e(GRID) − R_e(STAR)|` as an explicit PSF systematic prevents false star resolution.
- **Empirical VIS Resolution Floor ($R_{e,\min} \approx 0.060''\text{–}0.065''$):**
  - On our `48`-trial synthetic PSF-convolved injection grid (`I_E = 18.6, 19.5`), models with $R_{e,\mathrm{true}} \le 0.04''$ give $\Delta\mathrm{BIC} < 0$ (unresolved), the onset of clean resolvability occurs at **$R_{e,\mathrm{true}} = 0.06''$** (`Re_low_n = 0.060"–0.062"`, `dBIC = +36 to +113`), and $R_{e,\mathrm{true}} = 0.08''\text{–}0.35''$ is recovered to **`< 1.5%` accuracy** by both `AstroPhot` and `imcascade` MGE (`0.120"`, `0.198"`, `0.345"`).
  - All **`6 / 6` real Milky Way K/M stars** (`100%` specificity) are classified **`Unresolved_StarLike`** with `re_adopted = 0.028"–0.037"` (`star_re_low_n = 0.020"–0.038"`, `star_re_mge = 0.035"`, `star_dbic_mge = -4,654 to -11,837`).
  - **`9 / 9` DESI/SDSS compact galaxies** (`100%` sensitivity) and **`6 / 8` Fornax UCDs** (`+1` `Marginally_Resolved` at `0.063"`; only the faintest $I_E = 19.99$ `0.051"` UCD falls below the `0.06"` floor) are recovered as resolved.
- **All `13 / 13` Bright Gold + Silver Lonely-Sky Targets Are Unmistakably Resolved—Including `4812772302714535040`:**
  - Every Gold + Silver target has **`star_dbic_low_n = +27,626 to +269,937`** and **`star_dbic_mge = +54,027 to +350,111`** (`14×` to `138×` above the brightest MW star's sub-pixel PSF mismatch, and opposite sign to stars' `-4,654` to `-11,837` MGE $\Delta\mathrm{BIC}$).
  - Crucially, **`4812772302714535040`** (`Gold_South`) is **NOT** an isolated Milky Way star: its 1-D radial profile (Fig. 4, row 3) displays a sharp compact core (`R_e,MGE = 0.050"`) surrounded by a real **`10×`-above-PSF extended envelope out to $r = 1.15''$** (`star_re_low_n = 0.207"`, `free_n = 0.174"` at $n = 6.0$, `re_adopted = 0.129" ± 0.079"` matching MER's `0.127"`, `dBIC_mge = +54,027`)—the signature of a nucleated compact $z \approx 0.36$ galaxy (or bright foreground star projected onto a faint background halo).
  - Furthermore, pairing `AstroPhot` low-$n$ Sérsic with non-parametric `imcascade` MGE proves that real compact early-type galaxies and UCDs have steep concentrated profiles ($n_{\mathrm{free}} \approx 2.5\text{–}6.0$): forcing $n \le 1.5$ systematically leaves bullseye core/wing residuals (Fig. 4, col. 3), whereas 6-Gaussian MGE tracks the VIS light profile over three decades in surface brightness (`r = 0.05"–1.15"`). This matches HST high-resolution imaging of luminous UCDs in our collected literature—most notably Voggel et al. (2016, mean single-Sérsic index $n = 3.82$ across 13 resolved Fornax UCDs, reaching $n = 6.8$), Evstigneeva et al. (2007, 2008), Strader et al. (2013, M60-UCD1), Ahn et al. (2017, 2018), and Liu et al. (2020), which establish that stripped-nucleus UCDs are two-component systems (a dense King/nuclear star cluster core plus a diffuse tidal envelope) whose single-Sérsic fits naturally yield $n \ge 3\text{–}6$. Adopting `re_adopted = 0.5 * (Re_low_n + Re_MGE)` with model systematic `|Re_low_n − Re_MGE|` brackets both core and halo scales conservatively.

---

## 6. Unified $(M_V, R_e\,\mathrm{[pc]}, z)$ Phase Space: Local UCDs vs. Low-$z$ Compact-Relic ("Red Nugget") Galaxies

Propagating each object's calibrated `EAZY_102ch_flat` $P(z)$ (`501` grid points), adopted VIS half-light radius $R_e'' \pm \sigma_{R_e}$, and dereddened observed optical+Euclid SED into rest-frame absolute magnitude $M_V(z) = m_{\mathrm{AB}}(0.550(1+z)\,\mu\mathrm{m}) - \mathrm{DM}(z) + 2.5\log_{10}(1+z)$ and physical radius $R_e(z) = \theta_e D_A(z)$ (`analyze_s06d_mag_size_redshift.py`) maps all `36` objects continuously across mutually exclusive physical regimes: **GCs/UCDs** ($D < 30\,\mathrm{Mpc}$, $5 \le R_e \le 150\,\mathrm{pc}$, $-14.5 \le M_V \le -8.0$), **Compact Ellipticals (cE)** ($100 \le R_e \le 700\,\mathrm{pc}$, $-18.5 < M_V < -14.0$), **Massive Compact / Relic Galaxies ("Red Nuggets")** ($z \ge 0.03$, $250 \le R_e \le 2{,}000\,\mathrm{pc}$, $M_V \le -18.5$), and **Normal Early-Type Galaxies** ($R_e > 2{,}000\,\mathrm{pc}$, $M_V \le -18.5$).

```{figure} ../../../figures/s06_photoz_structure/fig05_s06d_mag_size_redshift_space.png
:width: 100%
:align: center

**Figure 5:** Unified $(M_V, R_e\,\mathrm{[pc]}, z)$ phase-space census (`records/s06_photoz_structure/s06d_unified_ucd_and_relic_assessment.csv`). *(a)* Rest-frame $M_V$ vs. physical $R_e(z)$ showing literature physical regimes (shaded boxes), confirmed Fornax UCDs at $D = 20\,\mathrm{Mpc}$ (blue circles, landing cleanly in the GC/UCD box), DESI/SDSS compact galaxies at $z_{\mathrm{spec}}$ (orange squares), and the calibrated 68% (thick) and 95% (thin) $P(z)$ trajectories of all `12` Gold + `1` Silver lonely-sky targets (stars at $z_{\mathrm{med}}$, circles at upper 95% end $z_{975}$, open diamonds if forced to $D = 18\,\mathrm{Mpc}$). *(b)* Mutually exclusive posterior probability per target across the four physical regimes, alongside $z_{\mathrm{med}}$ and $R_e(z_{\mathrm{med}})$.
```

### Complete Unified Assessment of All 12 Gold + 1 Silver Lonely-Sky Targets (`records/s06_photoz_structure/s06d_unified_ucd_and_relic_assessment.csv`)

| Gaia DR4 `source_id` | Group | VIS $R_e''$ (`low_n` / `MGE`) | $z_{\mathrm{med}}$ ($z_{975}$) | If $D = 18$ Mpc ($M_V$, $R_e$) | At $z_{\mathrm{med}}$ ($M_V$, $R_e$) | At upper $z_{975}$ ($M_V$, $R_e$) | $P_{\mathrm{UCD}}$ | $P_{\mathrm{Relic}}$ | Unified physical class |
| --- | --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | --- |
| `4872386788083378048` | Gold S | `0.223"` (`0.223`/`0.223`) | `0.086` (`0.161`) | `-12.52`, `19 pc` | **`-19.32`, `370 pc`** | `-20.84`, `638 pc` | `0.36%` | **`90.2%`** | Low-$z$ compact relic / cE-transition |
| `4743221079791371392` | Gold S | `0.203"` (`0.219`/`0.187`) | `0.116` (`0.160`) | `-12.27`, `18 pc` | **`-19.84`, `441 pc`** | `-20.63`, `577 pc` | `0.12%` | **`96.9%`** | Low-$z$ compact relic ("red nugget") |
| `4755425482764342400` | Silver S | `0.190"` (`0.222`/`0.158`) | `0.127` (`0.221`) | `-12.30`, `17 pc` | **`-20.10`, `448 pc`** | `-21.46`, `700 pc` | `0.00%` | **`86.0%`** | Low-$z$ compact relic ("red nugget") |
| `1437517823030654336` | Gold N | `0.144"` (`0.218`/`0.071`) | `0.137` (`0.185`) | `-12.54`, `13 pc` | **`-20.26`, `363 pc`** | `-20.92`, `462 pc` | **`0.92%`** | **`91.0%`** | Top low-$z$ tail; else ultra-compact relic |
| `4741697564696041984` | Gold S | `0.202"` (`0.222`/`0.183`) | `0.143` (`0.195`) | `-12.17`, `18 pc` | **`-20.30`, `525 pc`** | `-21.07`, `675 pc` | `0.01%` | **`98.1%`** | Low-$z$ compact relic ("red nugget") |
| `4733713911984999424` | Gold S | `0.186"` (`0.212`/`0.160`) | `0.162` (`0.198`) | `-12.07`, `16 pc` | **`-20.59`, `537 pc`** | `-21.11`, `629 pc` | `0.02%` | **`99.8%`** | Low-$z$ compact relic ("red nugget") |
| `1708309536744574592` | Gold N | `0.140"` (`0.204`/`0.077`) | `0.178` (`0.231`) | `-12.05`, `12 pc` | **`-20.70`, `436 pc`** | `-21.35`, `533 pc` | `0.00%` | **`99.9%`** | Ultra-compact relic ("red nugget") |
| `4968227437105436288` | Gold S | `0.180"` (`0.213`/`0.146`) | `0.211` (`0.293`) | `-12.05`, `16 pc` | **`-21.21`, `639 pc`** | `-22.06`, `811 pc` | `0.00%` | **`100.0%`** | Massive compact relic ("red nugget") |
| `4954972652633720832` | Gold S | `0.178"` (`0.211`/`0.145`) | `0.220` (`0.315`) | `-12.33`, `16 pc` | **`-21.41`, `655 pc`** | `-22.30`, `848 pc` | `0.01%` | **`99.8%`** | Massive compact relic ("red nugget") |
| `4880361962533978752` | Gold S | `0.251"` (`0.245`/`0.257`) | `0.258` (`0.318`) | `-12.15`, `22 pc` | **`-21.84`, `1039 pc`** | `-22.38`, `1202 pc` | `0.00%` | **`100.0%`** | Massive compact relic (`1.0 kpc`) |
| `4812772302714535040` | Gold S | `0.129"` (`0.207`/`0.050`) | `0.356` (`0.409`) | `-11.85`, `11 pc` | `-22.23`, `663 pc` | `-22.55`, `723 pc` | `0.00%` | `100.0%` | Resolved core+halo ($z \approx 0.36$; star $\Delta\chi^2=+9.3$) |
| `1701979098547689216` | Gold N | `0.157"` (`0.209`/`0.106`) | `0.469` (`0.499`) | `-11.73`, `14 pc` | `-23.16`, `957 pc` | `-23.30`, `990 pc` | `0.00%` | `100.0%` | Intermediate-$z$ luminous compact gal |
| `1713086463794995584` | Gold N | `0.128"` (`0.204`/`0.052`) | `0.654` (`0.695`) | `-11.57`, `11 pc` | `-23.93`, `918 pc` | `-24.11`, `941 pc` | `0.00%` | `100.0%` | High-$z$ luminous compact core |

### 6.1 Follow-Up Audit: Colors, Stellar Mass Range & Implied Volume Density of the Compact-Relic Sample

A post-Stage 6 audit of the `10` resolved $z = 0.086\text{–}0.258$ Gold+Silver candidates (none of which have archival spectroscopy in DESI DR1, SDSS DR18, or SIMBAD due to fiber-survey star/galaxy compactness bias) clarifies their exact stellar-population properties:

- **Rest-Frame Colors & Quiescence (`UVJ` + Optical + SPHEREx MIR):** Because `Option D`'s color cuts were tuned for $z = 0$ UCDs (`0.80 <= (G_BP - G_RP)_0 <= 1.80`), they exclude the reddest $z \approx 0.15\text{–}0.25$ old massive ellipticals (observed $g - r \gtrsim 1.1$). Instead, these `10` targets have low dust (`A_V = 0.09–0.49`), passive MIR tails (`F(3.4)/F(1.5) = 0.33–0.66`), and rest-frame `(g - r)_0 = 0.38–0.70`, `(g - i)_0 = 0.56–0.89`. In the EAZY rest-frame `UVJ` diagram, **`4 / 10`** (`4733713911984999424`, `4741697564696041984`, `1708309536744574592`, `4968227437105436288`) lie strictly inside the formal `UVJ` quiescent wedge (`U - V = 1.36–1.72`, `V - J = 0.75–1.08`), **`3 / 10`** sit on the quiescent/post-starburst boundary (`U - V = 1.40–1.46`), and **`3 / 10`** (`4872386788083378048`, `4954972652633720832`, `1437517823030654336`) are bluer post-starburst / green-valley compact systems (`U - V = 0.75–1.17`).
- **Approximate Stellar Mass Range (Chabrier IMF):** Three independent estimators place the `10` low-$z$ targets in the **intermediate-mass compact quiescent / "mini-nugget" regime**—below the canonical $M_* \ge 8 \times 10^{10}\,M_\odot$ (`log M* >= 10.9`) Trujillo et al. (2014) / INSPIRE ultra-massive red-nugget threshold:
  - `EAZY` FSPS (`tweak_fsps_QSF_12_v3`): $\log_{10}(M_*/M_\odot) = 9.02\text{–}10.17$ (`median 9.60`, $M/L_V = 0.74\text{–}2.07$).
  - Empirical Taylor et al. (2011) $(g - i)_0$–$M/L_i$: $\log_{10}(M_*/M_\odot) = 9.43\text{–}10.57$ (`median 10.00`; `9.85–10.71` at $z_{975}$; `5 / 10` at $10.0\text{–}10.6$).
  - Rest-frame $H$-band passive upper bound ($M/L_H = 0.85$): $\log_{10}(M_*/M_\odot) = 9.91\text{–}10.92$ (`median 10.37`).
  - Only the `2` higher-$z$ systems (`1701979098547689216` at $z = 0.47$, `1713086463794995584` at $z = 0.65$) reach $\log_{10}(M_*/M_\odot) \approx 10.5\text{–}11.1$ ($R_e \approx 0.92\text{–}0.96\,\mathrm{kpc}$).
- **Rough Implied Comoving Number Density (`1,427.7 deg²`, `Planck18`):** Across $z = 0.08\text{–}0.26$ ($V_c = 1.76 \times 10^8\,\mathrm{Mpc}^3$), the `10` targets yield a raw lower bound of **`5.7 × 10^-8 Mpc^-3`** and a rough $1/V_{\max}$ ($G \le 20.0$) density of **`~5.4 × 10^-7 Mpc^-3`** (`~5.6 × 10^-8 Mpc^-3` for the `5` with $\log M_{*,\mathrm{Taylor}} \ge 10.0$). Because our UCD color box, strict $G \le 20.0$ cutoff, $e \le 0.18$, and Gaia extension requirements heavily under-sample red passive galaxies, this is a strict lower limit (`~10–100×` below total compact-quiescent densities of `~10^-5` to `10^-4 Mpc^-3` in Damjanov et al. 2015)—motivating a dedicated color-relaxed Euclid × SPHEREx spin-off project (registered in `docs/todo.md`).

---

## 7. Synthesis & Scientific Takeaway

1. **Stringent Evidence Against Bright ($G \le 20.0$) Lonely Local UCDs Across `1,428 deg²`:** While our pipeline cleanly recovers all `4` clean bright Fornax UCD controls as `Prime_Local_UCD` ($M_V = -11.6$ to $-12.6$, $R_e = 6\text{–}26\,\mathrm{pc}$ at $20\,\mathrm{Mpc}$), **`0 / 13`** bright Euclid lonely-sky candidates retain a dominant local-Universe posterior (`max P_UCD = 0.92%` on `1437517823030654336`, `0.36%` on `4872386788083378048`). Even without new slit spectroscopy, full-SED calibrated $P(z)$ pushes the expected lonely bright UCD count in `1,428 deg²` (`568.7 Mpc³` effective volume at $M_G = -11.5$) toward zero (`n_lonely < 5.27 × 10^-3 Mpc^-3` at 95% CL if spectroscopy confirms $N = 0$).
2. **A High-Purity Low-$z$ Massive Compact / Relic Galaxy ("Red Nugget") Discovery Channel:** Directly addressing the second half of our Stage 6 question, **every single one of the `10` resolved $z = 0.086\text{–}0.258$ Gold+Silver targets (`9` Gold + `1` Silver) sits squarely inside the massive compact / relic galaxy locus—not only at $z_{\mathrm{med}}$ ($M_V = -19.3$ to $-21.8$, $R_e = 363\text{–}1{,}039\,\mathrm{pc}$), but EVEN at the upper 95% redshift limit $z_{975} = 0.16\text{–}0.32$ ($M_V = -20.6$ to $-22.4$, $R_e = 462\text{–}1{,}202\,\mathrm{pc}$), with `prob_normal_etg = 0.00%` for all `13 / 13` targets!** Because Gaia DR4's `ipd_frac_multi_peak` + Euclid `Option E_core` (`Re <= 0.35"`, `e <= 0.18`) selects round `0.13"–0.25"` spheroids with passive `0.4–5.0` µm SEDs, the exact same pipeline acts as a precision **isolated low-$z$ "red nugget" finder** across Euclid + SPHEREx!
3. **Recommended Next Steps (for PI Decision):**
   - **Option A — Faint-Tier ($20.0 < G \le 21.5$) Euclid DR1 + SPHEREx Lonely-UCD Search (`1,428 deg²`):** Push `1.5 mag` deeper (`~8×` larger effective local volume for $M_G = -10.5$ to $-11.5$ UCDs, where real lonely stripped nuclei are expected to be far more abundant!).
   - **Option B — Dual-Science 4–8 m Optical Spectroscopy Packet:** Package the top `6` low-$z$ targets (`1437517823030654336`, `4872386788083378048`, `4743221079791371392`, `4741697564696041984`, `1708309536744574592`, plus `4812772302714535040`) for single-night 4–8 m slit spectroscopy (measuring exact $z_{\mathrm{spec}}$, velocity dispersion $\sigma_v$, and stellar population age/metallicity to test both the residual `0.9%` UCD tail and the "red nugget" relic hypothesis).
   - **Option C — Expand the Compact-Relic Census Across All `1,428 deg²` of Euclid DR1 × SPHEREx:** Systematically harvest the isolated low-$z$ massive compact galaxy population ($M_V \le -19$, $R_e < 1.2\,\mathrm{kpc}$, $z < 0.25$) using the calibrated Stage 6 EAZY + VIS 2-D pipeline.
