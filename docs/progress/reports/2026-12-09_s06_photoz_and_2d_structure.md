# Stage 6 (Phase 1) — Photo-$z$ $P(z)$ Calibration, Euclid PHZ/RGS Audit & Multi-Template EAZY Ablation

**Date:** 2026-12-09  
**Branch:** `stage6_photoz_and_2d_structure`  
**Phase Scope:** Phase 1 of Stage 6 (Photo-$z$ reliability, exact filter curves, $P(z)$ statistical calibration, and Euclid DR1 PHZ/RGS grism audit). Phase 2 (Euclid VIS 2-D PSF-convolved `AstroPhot` + `imcascade` MGE modeling and $(M_V, R_e, z)$ phase space) is staged cleanly for Session 2.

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

### Critical Revision to Stage 5D & Bridge to Session 2 (Phase 2)
1. **Re-assessment of `4812772302714535040`:** In Stage 5D (NIR-only `1.1–4.8` µm fit), `4812772302714535040` scored $z_{\mathrm{NIR}} = 0.020$ because its deblended MIR flux drops steeply (`31` µJy at `3.4` µm). Including optical DECam `griz` exposes a steep `g - r = +0.86` break followed by a flat `r - z = +0.21`, placing the galaxy fit at $z = 0.356 \pm 0.038$ (matching Euclid `PHZ = 0.34`), **while simultaneously giving $\Delta\chi^2_{\mathrm{star}-\mathrm{gal}} = +9.3$**—the ONLY Gold candidate falling right in the Milky Way K-star zone (Fig. 2d)! Session 2's PSF-convolved 2-D Euclid VIS structural fit (`GRID-PSF` + empirical in-tile Gaia-star PSF) will decisively test whether `4812772302714535040` is truly resolved ($R_e = 0.127''$) or a static cool star/unresolved binary!
2. **Emergence of a Strong Low-$z$ Compact-Relic ("Red Nugget") Population:** Across `1,428` deg² of Euclid lonely sky, **zero** bright ($G \le 20.0$) candidates exhibit a dominant local-Universe posterior ($P(D < 30\,\mathrm{Mpc}) > 20\%$), reinforcing a stringent upper limit on bright lonely UCDs—while **`8–9` round ($e \le 0.15$), ultra-compact ($R_e \approx 0.11''\text{–}0.29''$) galaxies at $z_{\mathrm{phot}} = 0.086\text{–}0.26$** (`1437517823030654336`, `4872386788083378048`, `4743221079791371392`, `4741697564696041984`, `4733713911984999424`, `1708309536744574592`, `4968227437105436288`) map directly onto the **compact massive / relic galaxy** scale ($R_e \sim 0.4\text{–}1.3$ kpc, $M_I \sim -19.5$ to $-21.0$) to be quantified rigorously in Session 2's $(M_V, R_e, z)$ analysis!
