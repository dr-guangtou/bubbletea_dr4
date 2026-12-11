# Stage 7 Report — All-Sky Extragalactic Lonely-UCD Census & Dual-Use Local Host Atlas

**Date:** 2026-12-10  
**Branch:** `stage7_allsky_lonely_census`  
**Evidence Claims:** `E025`–`E029`  
**Config Artifacts:** `config/runs/s07_allsky_census/s07_mask_v1.yaml`, `config/runs/s07_allsky_census/s07c_gaia_scorer_v1_1.json`

---

## Executive Summary

Stage 7 transitions `bubbletea_dr4` from bright, Legacy-limited pilots (`14,850 deg²`, $G \le 20.0$) into a **permanent, all-sky extragalactic lonely-UCD census (`22,827.9 deg²`, $G \le 21.5$) independent of Legacy Survey or Euclid coverage**, while simultaneously building a **dual-use local host galaxy atlas ($D \le 50\,\mathrm{Mpc}$)** whose exclusion cones double as our future host-centered UCD and compact-satellite search zones.

<div class="target_meta_strip">
  <div class="target_meta_item">
    <span class="target_meta_label">Clean Extragalactic Base</span>
    <span class="target_meta_value">26,970 deg² (65.4% sky)</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">Locked Lonely Sky</span>
    <span class="target_meta_value">22,828 deg² (550 tiles)</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">Local Host Atlas</span>
    <span class="target_meta_value">9,816 hosts (D ≤ 50 Mpc)</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">All-Sky Gaia DR4 Sweep</span>
    <span class="target_meta_value">6.85M → 163,390 Tier 1</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">5-Survey Cross-Match</span>
    <span class="target_meta_value">203,891 targets · 6.49 GiB</span>
  </div>
</div>

---

## 1. Phase 7A — Order-6 Gaia DR4 Stellar-Density, Crowding & Dust Mask (`E025`)

We aggregated **100.00% of Gaia DR4 (`2,000,033,276` sources across all 192 order-2 tiles)** onto the HEALPix order-6 grid (`49,152` pixels, `0.8393 deg²`/pixel) in 0.5-mag cumulative bins ($G \le 18.0, 20.0, 20.5, 21.0, 21.5,$ all), paired with:
- **GaiaUnlimited** (`Cantat-Gaudin et al. 2023`, Zenodo `21444145`) empirical crowding completeness `allsky_M10_hpx7.hdf5` (`m10_min`, `m10_med`),
- **SF11 dust reddening** (`E(B-V)_SF11 = 0.86 × SFD98`, sampled over all 4 order-7 subpixels per pixel), and
- Explicit hard masks for the **LMC** ($r \le 9^\circ$), **SMC** ($r \le 5^\circ$), and **147 Harris Milky Way globular clusters**.

Replacing Stage 3's blunt $|b| \ge 25^\circ$ cut with our PI-approved empirical cleanliness criteria ($|b| \ge 15^\circ$, $\Sigma_\star(G \le 21.5) \le 30{,}000\,\mathrm{deg}^{-2}$, $E(B{-}V)_{\mathrm{SF11}} \le 0.20$, $\min(M_{10}) \ge 20.5$, excluding LMC/SMC/MW GCs) recovers **`26,969.9 deg²` (`65.4%` of full sky)** — gaining **`+4,207 deg²`** of low-density Galactic anticenter sky while cleanly masking the Galactic Bulge wings, Ophiuchus/Taurus/Orion dust clouds, ω Cen, and 47 Tuc.

```{figure} ../../../figures/s07_allsky_census/fig01_s07a_gaia_density_and_dust_mask.png
:width: 100%
:align: center

**Figure 1 (Phase 7A):** All-sky order-6 Gaia DR4 stellar density $\Sigma_\star(G \le 21.5)$, GaiaUnlimited crowding $M_{10}$, SF11 dust reddening $E(B{-}V)$, and the resulting `26,970 deg²` clean extragalactic base mask (`s07a_density_dust_mask_tradeoff.csv`).
```

---

## 2. Phase 7B — Dual-Use Local Host Galaxy Atlas ($D \le 50\,\mathrm{Mpc}$) & Trade-Off Matrix (`E025`)

We synthesized **LVG** (`Karachentsev+2013`), **Cosmicflows-4** (`Tully+2023`), **HECATE v1.1** (`Kovlakas+2021`), and **Kourkchi & Tully (2017)** into a deduplicated master atlas of **`9,816` local host galaxies** ($D \le 50\,\mathrm{Mpc}$, $\log_{10}(M_*/M_\odot) \ge 8.5$), strictly prioritizing non-redshift distances (`91.6%` non-$z$ at `0–15 Mpc`, `75.2%` at `15–25 Mpc`, `68.8%` at `25–30 Mpc`, `49.8%` at `30–40 Mpc` for $\log M_* \ge 9.5$; `14 / 14` benchmark hosts verified from M31 at `0.75 Mpc` to Hydra I / NGC 3311 at `41.23 Mpc`).

Because 30–50 Mpc halos subtend small angular cones ($\theta^2 \propto D^{-2}$) along the same local supergalactic filaments, expanding from Stage 3's `(30 Mpc, log M* ≥ 9.7)` to **Option A** (`D ≤ 40 Mpc, log M* ≥ 9.5, max(200 kpc, 1.0 R_vir)`) excludes **2.5× more hosts (`3,263`)** while costing only `684 deg²` (`2.5%` of clean sky). At **Checkpoint Gate 1**, the PI locked **Option A** as `is_lonely_primary` (**`22,827.9 deg²`**, reserving **`4,141.9 deg²`** as future host-centered search zones) alongside auxiliary boolean flags `is_lonely_strict_1p5rvir` (**`20,056.6 deg²`**) and `is_lonely_d50_m90` (**`21,190.5 deg²`**).

```{figure} ../../../figures/s07_allsky_census/fig02_s07b_host_atlas_and_tradeoff.png
:width: 100%
:align: center

**Figure 2 (Phase 7B):** Unified $D \le 50\,\mathrm{Mpc}$ non-redshift-prioritized local host atlas, 3-D `(D_max, log M*_min, R_excl)` sky-area trade-off curves, distance-method breakdown, and the locked Option A lonely-sky / host-zone footprint (`s07b_exclusion_tradeoff_matrix.csv`).
```

---

## 3. Phase 7C — Non-Gaia Faint UCD Anchor, Literature PM Audit & Transparent Multi-Tier Scorer (`E026`–`E027`)

### 3.1 Independent Vetting & Gaia DR4 Literature Proper-Motion Audit (`E026`)
To reduce bright/large spectroscopic UCD training bias without Gaia circularity, we extracted all `933` unique non-Gaia-selected candidate UCDs from `ucd_reference_v2.db` (`Liu+2020/2015`, `Dumont+2022`, `Fahrion+2019`, `Saifollahi+2021`, `Blakeslee+2008`, `Chiboucas+2011`; strictly excluding Gaia-selected `Voggel+2020` as a discovery source). Of `369` unique Gaia DR4 matches disjoint from our `285` spectroscopic confirmed UCDs:

| Literature Catalog | DR4 Matched | Failed DR4 Kinematics (`>4.5σ` PM/$\varpi$ or NSS) | Kinematic Rejection Rate | Independently Vetted (`0`-Voggel overlap) | Median $G$ (vetted) |
|---|---:|---:|---:|---:|---:|
| `Dumont+2022` (Cen A, PISCeS/HST) | `264` | `160` | **`60.6%`** | `82` (`59`) | `19.48` |
| `Saifollahi+2021` (Fornax, VST/FDS) | `41` | `38` | **`92.7%`** | `3` (`3`) | `20.85` |
| `Liu+2020` (Virgo, NGVS CFHT/HST) | `50` | `0` | **`0.0%`** | `32` (`32`) | `21.08` |
| `Liu+2015` (Virgo, NGVS CFHT/HST) | `8` | `0` | **`0.0%`** | `7` (`7`) | `21.12` |
| `Fahrion+2019` (Fornax, VST/HST) | `6` | `2` | **`33.3%`** | `3` (`3`) | `20.24` |
| **Total** | **`369`** | **`200`** | **`54.2%`** | **`127` (`104`)** | — |

The high Gaia DR4 proper-motion/parallax rejection rates in `Dumont+2022` (`60.6%`) and `Saifollahi+2021` (`92.7%`) — published verbatim in `records/s07_allsky_census/s07c1_literature_pm_veto_audit.csv` — are both a publishable archival correction and a concrete demonstration of why unvetted candidate lists must never be ingested blindly into training sets.

### 3.2 Transparent Multi-Tier Gaia-Only Scorer (`v1.1`, `E027`)
Instead of a black-box classifier or a single hard rectangular cliff, `src/bubbletea_dr4/gaia_scorer.py` decomposes Gaia DR4 UCD scoring into **three auditable, L2-regularized pairwise log-odds scorecards** (`S_vs_Star`, `S_vs_QSO`, `S_vs_Galaxy`) plus an exact analytic zero-motion kinematic penalty (leaving 2-parameter astrometry unpenalized), combined via the balanced-prior smooth soft-minimum $S_{\mathrm{UCD}}$. Gaia DR4 color $(G_{\mathrm{BP}} - G_{\mathrm{RP}})_{\mathrm{v3.5}}$ enters both the broad pre-filter (`0.40–2.20`) and every scorecard via signed `bp_rp` and old-SSP color deviation `|bp_rp - 1.18|`.

Reading the explicit weights directly caught and eliminated two subtle biases:
1. A bright-end magnitude shortcut (`g_centered ≈ +1.65` caused by DESI stars/QSOs being brighter than Virgo/Fornax UCDs), fixed by removing the bare `g_centered` main effect and applying magnitude-matched balanced weighting (boosting bright `14–20` Tier 1 recall from `61.5% → 71.8%` and live Cen A excess from `+13.5σ → +15.8σ`).
2. Faint-end missingness inflation (`sea_missing`, `aen_missing` bonuses at `G = 21.0–21.5`), removed in **`v1.1`** (`tau_tier1 = 2.346`, `tau_tier2 = 0.828`, `AUC = 0.9712`).

In strictly 5-fold out-of-fold cross-validation (`s07c2_scorer_ablation_cv.csv`), `v1.1` achieves **`0.00%` DESI star leakage** (`0 / 1,496`), **`0.00%` Tier 1 DESI QSO leakage** (`0 / 1,500`), and **`2.40%` Tier 1 / `6.40%` Tier 1+2 background-galaxy leakage** (vs. **`45.73%`** for Stage 2's hard-cut Gaia-only Option C!), while delivering **`76.9%` Tier 1 / `89.2%` Tier 1+2** recall on `65` real Euclid Fornax UCDs and Gaia-only radial excesses of **`+17.35σ` (`5.94×`) in Cen A**, **`+22.69σ` (`9.96×`) in M104**, and **`+13.48σ` (`5.10×`) in M60**.

```{figure} ../../../figures/s07_allsky_census/fig03_s07c_gaia_scorer_calibration.png
:width: 100%
:align: center

**Figure 3 (Phase 7C.2):** Out-of-fold $S_{\mathrm{UCD}}$ distributions and `Tier_1` / `Tier_2` bands, magnitude-stratified recovery vs. galaxy leakage, the interpretable 2-D physical bottleneck plane, and all auditable standardized feature weights per head (`s07c_gaia_scorer_v1_1.json`).
```

---

## 4. Phase 7D — Real-Sky Multi-Survey Audit across `1,809.5 deg²` Euclid DR1 Lonely Sky (`E028`)

Sweeping all `77` order-3 tiles overlapping Euclid DR1 (`1,809.5 deg²` = `387.8 deg²` North + `1,421.8 deg²` South; `510,121` pre-candidates) and auditing `16,035` Tier 1+2 sources against Euclid DR1 (`14,268` matches), NOIRLab Legacy DR10.1 (`13,219`), DESI DR1 (`434`), SDSS DR18 (`53`), and SIMBAD (`693`) confirmed:
- **29× sky-density compression** relative to Stage 2 Gaia-only Option C (`162.6 → 5.60 deg⁻²` in `v1.0` Tier 1; `6.82 deg⁻²` in `v1.1` Tier 1).
- **Spectroscopic ground truth:** `96.6%` (`253 / 262`) of DESI-matched Tier 1 sources are compact $z \approx 0.196$ galaxies (`0` at $z \le 0.01$), with only `1.9%` stars and `1.5%` QSOs.
- **Monotonic real-sky enrichment:** Against Fornax-calibrated Euclid `Option E_core`, Tier 1 is **`2.1×–3.7×` richer** than Tier 2 in every magnitude bin, and survivor purity climbs monotonically by **`5.3×` (`3.1% → 16.3%`)** from $S_{\mathrm{UCD}} = 1.1$ to $4.5$.

```{figure} ../../../figures/s07_allsky_census/fig04_s07d_euclid_verification_audit.png
:width: 100%
:align: center

**Figure 4 (Phase 7D):** Real-sky candidate density vs. Stage 2 Option C, Tier 1 vs. Tier 2 composition across magnitude bins, 0.1-arcsec Euclid VIS $(R_e, e)$ morphology, and monotonic real-sky Fornax-UCD candidate enrichment vs. $S_{\mathrm{UCD}}$ across `1,809.5 deg²`.
```

---

## 5. Phase 7E — Full `22,828 deg²` Extragalactic Lonely-Sky Sweep & 5-Survey Cross-Match (`E029`)

Running `run_s07e_allsky_gaia_sweep.py` across all **`550 / 550` order-3 primary-key tiles** (`47.7 min`, `4` ESA TAP workers) processed **`6,853,537` pre-filter passing DR4 sources** across `22,827.9 deg²`, yielding **`163,390` `Tier_1_HighProb`** (`7.16 deg⁻²`; `143,482` strictly lonely at `1.5 R_vir`; `151,938` lonely under `D ≤ 50 Mpc / log M* ≥ 9.0`) and **`523,227` `Tier_2_Possible`** candidates (cumulative sandbox disk: **`6.49 GiB / 30.0 GiB`**).

Cross-matching all **`203,891`** target candidates (`100%` of all-sky Tier 1 to $G \le 21.5$ + `100%` of all-sky Tier 2 to $G \le 20.5$) via `run_s07e_allsky_xmatch.py` yielded:
- **Legacy Survey DR10.1 + unWISE (NOIRLab TAP):** `155,238 / 157,098` matched (`98.8%`) across `27` checkpointed super-chunks;
- **Euclid DR1 MER + Morphology:** `14,719 / 16,410` matched (`89.7%`);
- **DESI DR1:** `31,897` spectroscopic matches; **SDSS DR18:** `844` additional Northern matches (`30,480` total confirmed galaxies with median $z = 0.180$, `1,279` QSOs); **SIMBAD:** `15,007` archival matches.

| All-Sky Target Subset (`22,827.9 deg²`) | Targets | Legacy Matched | Euclid Matched | Spec Matched | Euclid `Option E` Survivors | Legacy Old-SSP Survivors | Gaia-Only Uncovered | Spec/Euclid/Legacy Vetoed | Spec Local ($z \le 0.01$) / High-$v$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Tier_1_HighProb` (`14.0–20.0`) | `6,196` | `4,668` | `549` | `1,300` | `47` | `1,291` | `829` | `4,029` | `0` |
| `Tier_1_HighProb` (`20.0–20.5`) | `9,910` | `7,445` | `834` | `1,973` | `89` | `2,182` | `1,619` | `6,020` | `1` |
| `Tier_1_HighProb` (`20.5–21.0`) | `29,926` | `22,264` | `1,976` | `4,740` | `230` | `6,843` | `5,820` | `17,033` | `3` |
| `Tier_1_HighProb` (`21.0–21.5`) | `117,358` | `90,561` | `7,866` | `16,039` | `615` | `21,631` | `21,029` | `74,083` | `2` |
| **`Tier_1_HighProb` All (`14.0–21.5`)** | **`163,390`** | **`124,938`** | **`11,225`** | **`24,052`** | **`981`** | **`31,947`** | **`29,297`** | **`101,165`** | **`6`** |
| **`Tier_2_Possible` (`14.0–20.5`)** | **`40,501`** | **`30,300`** | **`3,494`** | **`8,134`** | **`132`** | **`7,135`** | **`6,064`** | **`27,170`** | **`6`** |

**Highlight blind discoveries from Gaia DR4 alone:**
- **`679711800459144832`** ($G = 20.73$, $G_{\mathrm{BP}} - G_{\mathrm{RP}} = 1.21$, **`S_UCD = 4.39`**, `Tier_1_HighProb`): blindly recovered by Gaia alone and independently confirmed by DESI DR1 as a local galaxy at **`z = 0.008101`** ($D \approx 34\,\mathrm{Mpc}$), with textbook old-SSP Legacy/unWISE colors ($g - r = 0.66$, $z - W1 = -0.19$, compact `SHAPE_R = 0.00"`), sitting right outside $1.0\,R_{\mathrm{vir}}$ (`202 kpc`, `1.05 R_vir`) of NGC 2592!
- **`1401402203248950400`** ($G = 21.41$, `Tier_1_HighProb`, `S_UCD = 2.83`): DESI DR1 local galaxy at **`z = 0.005007`** ($D \approx 21\,\mathrm{Mpc}$), passing both `is_lonely_strict_1p5rvir` and `is_lonely_d50_m90` (outside Legacy DR10.1, uncataloged in SIMBAD) — prime target for immediate optical/HST/Pan-STARRS cutout inspection!
- **`3848557122627486848`** ($G = 20.64$, `Tier_1_HighProb`, `S_UCD = 2.85`): DESI Redrock high-velocity K-star anomaly (`v = +332 km/s`), passing both strict lonely flags!

```{figure} ../../../figures/s07_allsky_census/fig05_s07e_allsky_lonely_census.png
:width: 100%
:align: center

**Figure 5 (Phase 7E):** Full `22,828 deg²` ICRS Mollweide map of prime lonely-UCD survivors (including `836` bright $G \le 20.0$ Gaia-only Tier 1 targets outside Legacy/Euclid), magnitude-stratified Tier 1 counts by vetting outcome, all-sky DESI + SDSS spectroscopic redshift distribution (`30,480` galaxies, median $z = 0.180$), and empirical stellar-density stability across $\Sigma_\star(G \le 21.5) = 3\text{–}24 \times 10^3\,\mathrm{deg}^{-2}$.
```

*(PI visual-vetting update on the three DESI highlights above: `679711800459144832` sits adjacent to NGC 2592/2594—a plausible host-group UCD rather than truly lonely, already caught by `is_lonely_strict_1p5rvir = False`; `1401402203248950400` is an elongated red background galaxy whose $z = 0.0050$ rested on a single H$\alpha$ line mis-ID; and `3848557122627486848` is an elongated blue galaxy misclassified as a K/G star in DESI DR1/EDR. Recorded in `docs/lessons.md`.)*

---

## 6. Phase 7E QSO Audit & All-Sky Zero-Loss `v1.2+` Gaia-Only QSO Veto (`E030`)

Auditing all **`1,280`** spectroscopically confirmed QSOs (`1,266` DESI DR1 + `14` SDSS-only) in Phase 7E (`audit_s07e_qso_physics_and_spectra.py`) established that they are overwhelmingly bona-fide broad-line QSOs (`100%` `ZWARN == 0`, median `DELTACHI2 = 10,270.1`; `10 / 10` directly inspected calibrated 3-arm DESI DR1 1-D spectra show multi-line broad QSO emission), dominated by **`89.5%` low-$z$ host-galaxy-dominated Seyfert 1s** ($z \le 0.6$, median $z = 0.248$; `88.2%` extended in Legacy DR10, `100%` extended in Euclid VIS with median $R_e = 1.07''$, `93.0%` $W1-W2 > 0.50$) plus `10.5%` faint $z > 0.6$ PSF QSOs in the astrometric scatter tail.

Promoting the scorer to **`s07c_gaia_scorer_v1_2.json`** (`apply_s07e_qso_veto_v1_2.py`) by adding the zero-loss Gaia-only QSO veto (`best_class == 'AGN' OR vari_agn OR DSC_q >= 0.80 OR (z_qsoc > 0.6 & flux_excess_delta < 0.8)`) removes **`57.4%` (`735 / 1,280`)** of surviving spec-QSOs (`74.5%` of Tier 2, `21.9%` of Tier 1) at **`0.00%` (`0 / 104`)** vetted faint UCD loss (`1.75%` confirmed UCDs), scrubbing **`5,753`** QSO contaminants across all `203,891` Phase 7E targets (`11.54%` of Tier 2; `743` in uncovered Gaia-only sky).

```{figure} ../../../figures/s07_allsky_census/fig06_s07e_qso_spectra_and_veto.png
:width: 100%
:align: center

**Figure 6 (Phase 7E QSO Audit):** Redshift comparison showing `89.5%` low-$z$ host-dominated Seyfert 1s vs. Stage 1 training QSOs, Gaia-only DR4 QSO veto ablation vs. faint UCD recall loss, and 9 calibrated DESI DR1 1-D spectra (`z = 0.153–4.087`) confirming bona-fide broad QSO emission lines.
```

---

## 7. Phase 7F — Deep Euclid DR1 VIS + 102-ch SPHEREx Verification of Faint Lonely Candidates (`E031`)

Within the `1,001` strict-$1.5\,R_{\mathrm{vir}}$ `v1.2+` Euclid `Option E` lonely survivors, **`267`** `Tier_1_HighProb` candidates satisfy the exact Fornax-calibrated `Option E_core` box (`G - I_E <= 1.45`, `Re <= 0.35"`, `MUMAX_MINUS_MAG <= -1.60`, `e <= 0.25`, `Y_E - H_E in [-0.15, 0.45]`) and Legacy local-SSP colors (`156` with Legacy DR10 + `111` Euclid-North supplemented by `111 / 111` Pan-STARRS1 DR2).

1. **Stage 7F-1 Broadband Flat-Prior EAZY + PHOENIX Screening (`N = 267`):** Identified `16` brand-new non-stellar local-Universe finalists (`z_MAP <= 0.05`, `P(z < 0.02) >= 0.13`, `Δχ²_star > 0`, `0 / 16` with any bright/local SIMBAD galaxy within `15'`).
2. **Stage 7F-2A Euclid DR1 `0.1"` VIS 2-D Modeling & Visual Mosaic (`N = 16`):** `AstroPhot` + `imcascade` MGE modeling and visual inspection of the `0.1"` VIS cutouts (`fig08`) immediately eliminated `3` resolved close binary stars (`1436092581082701952`, `2885865285839227136`, `1702349251713843072`; `q = 0.00`) and `4` extended/elongated background galaxies, leaving `9` clean, round, compact spheroids.
3. **Stage 7F-2B/C 102-Channel SPHEREx DR1 Forced Spectrophotometry & $(M_V, R_e)$ Assessment (`N = 9`):** Adding deblended 102-ch SPHEREx SEDs (`EAZY_102ch_flat`) moved `6` round spheroids to compact $z \approx 0.04\text{–}0.44$ galaxies and isolated **three premier faint ($G = 21.2\text{–}21.5$) lonely local-UCD finalists** whose 16–84% trajectories cross the confirmed Fornax UCD $(M_V, R_e)$ locus:
   - **`4732041378702823680`** ($G = 21.20$, `Re = 0.073"`, `q = 0.83`, 7-yr Gaia–Euclid displacement **`0.99 mas`**, `z_MAP = 0.000`, `z_med = 0.029`, `P(z < 0.02) = 38.8%`, `Δχ²_star = +45.9`, **Posterior probability in UCD box = `29.9%`**) — `1.85 R_vir` from NGC 1553 (outer Dorado group/intergalactic field).
   - **`4833772420751989760`** ($G = 21.23$, `Re = 0.105"`, `q = 0.93`, 7-yr displacement **`1.59 mas`**, `z_MAP = 0.024`, `z_med = 0.034`, `P(z < 0.02) = 26.3%`, `Δχ²_star = +22.1`, **Posterior probability in UCD box = `21.8%`**) — `2.15 R_vir` from NGC 1433.
   - **`5066960493199232640`** ($G = 21.49$, `Re = 0.200"`, `q = 0.88`, `z_MAP = 0.022`, `z_med = 0.036`, `P(z < 0.02) = 27.0%`, `Δχ²_star = +14.5`, **Posterior probability in UCD box = `24.3%`**) — `2.47 R_vir` from NGC 1097 (`Δθ = 23.0 mas` at the faint $G = 21.5$ limit; follow-up astrometry recommended).

```{figure} ../../../figures/s07_allsky_census/fig07_s07f_euclid_spherex_faint_ucd_hunt.png
:width: 100%
:align: center

**Figure 7 (Phase 7F Synthesis):** Full 267-candidate broadband EAZY triage, $(M_V, R_e)$ physical-space trajectories comparing the 9 SPHEREx-verified round finalists against confirmed Fornax UCD controls and Stage 6 bright ($G \le 20.05$) compact galaxies, Optical + Euclid + 102-ch SPHEREx SEDs, and calibrated flat-prior $p(z)$ posteriors.
```

```{figure} ../../../figures/s07_allsky_census/fig08_s07f_finalists_vis_mosaic.png
:width: 100%
:align: center

**Figure 8 (Phase 7F-2A Visual Audit):** Euclid DR1 `0.1"` VIS cutouts (`5.1" × 5.1"`, asinh stretch) of all 16 brand-new non-stellar local finalists, showing direct visual separation of resolved binary stars (`#6, #7, #12`), elongated/extended galaxies (`#5, #10, #14, #15`), and clean, round, compact spheroids led by `#1` (`4732041378702823680`) and `#9` (`4833772420751989760`).
```

4. **Stage 7F-3 Full-Depth Option B SPHEREx Extraction (`1,282` Total `D1–D6` Exposures) & NIR-Complete Deblending (`fig09`):** Pulling all available SPHEREx WIDE exposures (`481 + 384 + 417`, yielding `438`, `363`, and `385` usable exposures) boosted `D1–D4` stacked S/N to **`9–18σ`** (`D4 = 4.7–7.3σ`), immediately exposing and fixing a red `8.7"` (`H = 39.1 µJy`) neighbor missed by optical-only neighbor cuts on `#1` via NIR-complete (`H > 5 µJy`) Euclid deblending. With clean NIR deblending, all three SPHEREx SEDs track Legacy + Euclid + unWISE seamlessly across `0.75–4.6 µm`, clearly showing the local `1.6 µm` H⁻ peak and `2.3 µm` CO break drop:
   - **`4732041378702823680`** (`438` exp): `z_MAP = 0.000`, `z_med = 0.030`, `P(z < 0.02) = 36.4%`, `Δχ²_star = +98.9`, **`P_UCD = 27.9%`**.
   - **`4833772420751989760`** (`363` exp): `z_MAP = 0.024`, `z_med = 0.032`, `P(z < 0.02) = 28.5%`, `Δχ²_star = +25.1`, **`P_UCD = 23.7%`**.
   - **`5066960493199232640`** (`385` exp): `z_MAP = 0.006`, `z_med = 0.027`, `P(z < 0.02) = 38.0%`, `Δχ²_star = +11.5`, **`P_UCD = 34.3%`**.

```{figure} ../../../figures/s07_allsky_census/fig09_s07f_top3_fulldepth_spherex_seds.png
:width: 100%
:align: center

**Figure 9 (Phase 7F-3 Full-Depth SPHEREx):** Euclid DR1 `0.1"` VIS cutouts, full-depth (`363–438` usable exposures) NIR-deblended SPHEREx + Legacy + Euclid SEDs showing the `1.6 µm` H⁻ peak and `2.3 µm` CO drop in agreement with unWISE `W1/W2`, and before (`34`-exp) vs. after (`full-depth`) calibrated flat-prior $p(z)$ posteriors for all three premier faint lonely-UCD finalists.
```
