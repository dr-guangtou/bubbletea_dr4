# Stage 8 — Next-Tier Euclid + NIR-Deblended SPHEREx Expansion & Faint ($G \le 21.5$) Lonely-UCD Space Density

**Date:** 2026-12-11 · **Branch:** `stage8_faint_density_and_euclid_expansion` · **Evidence:** `E032`–`E033`

---

## Executive Summary

Stage 8 completes two closely linked deliverables across the full locked Euclid DR1 lonely sky (`1,670.2 deg²` strict $1.5\,R_{\mathrm{vir}}$; `1,809.5 deg²` primary $1.0\,R_{\mathrm{vir}}$) down to **$G \le 21.5$**:

1. **Stage 8A (Exhaustive Next-Tier Euclid + NIR-Deblended SPHEREx Expansion):**
   - Completed broadband flat-prior EAZY + PHOENIX screening of **100% of `Tier_2_Possible`** strict `Option E_core` lonely candidates (`45` total: `22` exhaustive bright $G \le 20.5$ plus `23` faint $20.5 < G \le 21.5$ from the `9.0%` audit subsample after `v1.2+` Gaia QSO veto). Zero bright Tier 2 candidates showed local-Universe redshift support ($P(z < 0.02) \le 0.031$, $z_{\mathrm{MAP}} \ge 0.112$); `5` faint Tier 2 candidates entered the visual queue alongside `17` unverified `Tier_1_HighProb` next-tier candidates (`22` total).
   - Ran Euclid DR1 `0.1"` VIS 2-D `AstroPhot` + `imcascade` MGE modeling, visual mosaic auditing, and SIMBAD `15'` nearby-galaxy checks on all `22` candidates (`0 / 22` had any uncatalogued local/bright host galaxy within `15'`). Visual + 2-D triage removed `1` resolved close binary (`1700270354398322944`, $q = 0.00$), `2` unresolved point sources ($R_e = 0.041''\text{–}0.045''$), `2` elongated background galaxies ($q = 0.48\text{–}0.52$), and `4` low-probability objects.
   - Extracted **medium-depth (`96` D1–D4 exposures, `81–96` usable) NIR-complete deblended SPHEREx DR1 spectra** (`flux_h_templfit > 5 µJy OR flux_detection_total > 5 µJy` neighbor selection from the start) for all **`13` VIS-clean round finalists**, discovering **two brand-new premier faint lonely local-UCD finalists** (both in exhaustive `Tier_1_HighProb`, bringing our total to **`5`** premier faint lonely local-UCD finalists across Euclid DR1, plus `1` near-threshold marginal candidate):
     - **`4759825109824003456`** (Euclid-South, $G = 20.82$ — $0.4\,\mathrm{mag}$ brighter than the Stage 7F Top 3; $R_e = 0.184''$, perfectly circular $q = 1.00$, 7-yr displacement `4.1 mas`, `89` SPHEREx exp, textbook falling $1.6\,\mu\mathrm{m}$ H⁻ bump matching unWISE $W1/W2$, $z_{\mathrm{MAP}} = 0.018$, $z_{\mathrm{med}} = 0.025$, **$P(z < 0.02) = 39.4\%$**, $\Delta\chi^2_{\mathrm{star}} = +69.9$, **$P_{\mathrm{UCD}} = 22.4\%$**).
     - **`1683445657534510592`** (**Euclid-North** — our first premier lonely local-UCD finalist in the Northern Hemisphere; $G = 20.86$, $\mathrm{RA} = 184.30^\circ$, $\mathrm{Dec} = +69.44^\circ$, $R_e = 0.146''$, $q = 0.75$, 7-yr displacement `9.0 mas`, `96` SPHEREx exp, $z_{\mathrm{MAP}} = 0.000$, $z_{\mathrm{med}} = 0.045$, **$P(z < 0.02) = 27.7\%$**, $\Delta\chi^2_{\mathrm{star}} = +51.1$, **$P_{\mathrm{UCD}} = 22.5\%$**).
     - **`4769753802901368192`** (Euclid-South, $G = 21.20$, $R_e = 0.108''$, $q = 1.00$, `4.5 mas` static, `83` SPHEREx exp, $z_{\mathrm{MAP}} = 0.036$, $P(z < 0.02) = 17.4\%$, $P_{\mathrm{UCD}} = 14.4\%$ — marginal local-UCD/cE).
     - **`0 / 45`** Tier 2 candidates survived NIR-deblended SPHEREx (`P_UCD <= 2.4%`), confirming that **100% of our `5` premier faint lonely local-UCD finalists originate from the exhaustive `Tier_1_HighProb` census**.
2. **Stage 8B (Faint $G \le 21.5$, $D \le 30\,\mathrm{Mpc}$ Lonely-UCD Volume Space-Density Constraint):**
   - Extending the Euclid DR1 lonely-UCD census by `1.5 mag` deeper ($G \le 21.5$, $D \le 30\,\mathrm{Mpc}$) expands our conservative full-pipeline effective surveyed volume by **`4.3×–4.6×`** over Stage 5B ($1,908\,\mathrm{Mpc}^3$ at M60-UCD1 luminosity $M_G = -11.28$; $460\,\mathrm{Mpc}^3$ at $M_G = -10.0$; $230\,\mathrm{Mpc}^3$ at $M_G = -9.5$) and tightens the 95% Garwood Poisson upper limit by **`7.0×–8.4×`** across the entire UCD luminosity function.
   - At M60-UCD1 luminosity ($M_G = -11.28$), even if all `5` premier finalists were spectroscopically confirmed as local UCDs, the conservative 95% upper limit is **$n_{\mathrm{lonely}} < 5.51 \times 10^{-3}\,\mathrm{Mpc}^{-3}$** — already **`2.8×` below the local massive-galaxy space density** ($n_{\mathrm{gal}}(M_* \ge 0.1\,M_{*,\mathrm{MW}}, D \le 30\,\mathrm{Mpc}) = 1.53 \times 10^{-2}\,\mathrm{Mpc}^{-3}$). The $P_{\mathrm{UCD}}$-weighted expected density ($\sum P_{\mathrm{UCD}} = 1.31$) is **$6.86 \times 10^{-4}\,\mathrm{Mpc}^{-3}$** (`~1/22` of massive galaxies), and the spectroscopic null-detection floor ($N = 0$, 95% UL) reaches **$1.57 \times 10^{-3}\,\mathrm{Mpc}^{-3}$** across Euclid DR1 (**$1.49 \times 10^{-4}\,\mathrm{Mpc}^{-3}$** projected across the `20,057 deg²` all-sky locked lonely mask).

---

## Stage 8A: Exhaustive Next-Tier Euclid + NIR-Deblended SPHEREx Verification

### 1. Tier 2 Broadband Screen & 22-Target Euclid VIS 2-D Triage

All `45` strict `Option E_core` + $1.5\,R_{\mathrm{vir}}$ + `v1.2+` Tier 2 candidates down to $G = 21.5$ (`22` bright $G \le 20.5$ from `s07e`, `23` faint $20.5 < G \le 21.5$ from `s07d` after removing `1/24` via live DR4 `v1.2+` QSO veto) were screened with calibrated broadband flat-prior EAZY + PHOENIX (`run_s08a_1_tier2_broadband_eazy_screen.py`). Combined with the `17` unverified `Tier_1_HighProb` next-tier candidates (`dchi2_star_minus_gal > 0` and $z_{\mathrm{MAP}} \le 0.085$ or $P(z < 0.02) \ge 0.08$ or $P(z < 0.05) \ge 0.25$, excluding PI-rejected `4875395468510753280`), all `22` objects were modeled in Euclid DR1 `0.1"` VIS (`run_s08a_2_vis_2d_and_mosaic.py`).

```{figure} ../../../figures/s08_faint_census/fig01_s08a_nexttier_vis_mosaic.png
:width: 100%
:align: center

**Figure 1 (`fig01_s08a_nexttier_vis_mosaic.png`):** Euclid DR1 `0.1"` VIS cutouts (`5.1" x 5.1"`) of all `22` Stage 8A candidates (`17` Tier 1 next-tier + `5` faint Tier 2) with dual-PSF `imcascade` MGE $R_e$, axis ratio $q$, $\Delta\mathrm{BIC}$, broadband $P(z < 0.02)$, and 7-yr Gaia–Euclid displacement $\Delta\theta$. Zero candidates have any SIMBAD bright/local galaxy within `15'`.
```

### 2. NIR-Complete Deblended SPHEREx Verification (13 VIS-Clean Round Finalists)

Applying the Stage 7F-3 lesson from the outset, all `13` VIS-resolved ($R_e \ge 0.065''$, $\Delta\mathrm{BIC} \ge 50$), round ($q \ge 0.65$), non-binary Stage 8A finalists with broadband $P(z < 0.02) \ge 0.08$ were extracted across `96` evenly spaced SPHEREx DR1 WIDE `D1–D4` exposures (`0.75–3.82 µm`, `24` per detector) using NIR-complete Euclid MER deblending catalogs (`flux_h_templfit > 5 µJy OR flux_detection_total > 5 µJy`, `30–53` neighbors per field; `run_s08a_3a_nir_spherex_extract.py`) and refitted with calibrated `EAZY_102ch_flat` + PHOENIX (`run_s08a_3b_102ch_eazy_and_fig02.py`).

| Gaia DR4 `source_id` | Origin | $G$ (mag) | $R_e$ (`"`) | $q$ | $\Delta\theta_{7\mathrm{yr}}$ (mas) | Exp | $z_{\mathrm{MAP}}$ | $z_{\mathrm{med}}$ | $P(z < 0.02)$ | $\Delta\chi^2_{\mathrm{star}}$ | $P_{\mathrm{UCD}}$ | Verdict |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `1683445657534510592` | Tier 1 (North) | 20.86 | 0.146 | 0.75 | 9.0 | 96 | 0.000 | 0.045 | 27.7% | +51.1 | **22.5%** | **Premier Local-UCD** |
| `4759825109824003456` | Tier 1 (South) | 20.82 | 0.184 | 1.00 | 4.1 | 89 | 0.018 | 0.025 | 39.4% | +69.9 | **22.4%** | **Premier Local-UCD** |
| `4769753802901368192` | Tier 1 (South) | 21.20 | 0.108 | 1.00 | 4.5 | 83 | 0.036 | 0.046 | 17.4% | +22.3 | 14.4% | Marginal Local/cE |
| `4942591670668691584` | Tier 2 (South) | 21.10 | 0.173 | 0.75 | 13.0 | 90 | 0.108 | 0.084 | 4.0% | +65.7 | 2.4% | Compact gal ($z \sim 0.08$) |
| `4770116366861086976` | Tier 1 (South) | 20.72 | 0.189 | 0.67 | 4.1 | 85 | 0.112 | 0.119 | 3.5% | +59.8 | 1.9% | Compact gal ($z \sim 0.12$) |
| `4719528150401357312` | Tier 2 (South) | 20.78 | 0.231 | 0.83 | 6.5 | 88 | 0.094 | 0.084 | 2.8% | +51.4 | 1.3% | Compact gal ($z \sim 0.08$) |
| `7` remaining VIS-clean | Tier 1 (5 S, 2 N) | 20.38–21.27 | 0.115–0.233 | 0.68–0.94 | 0.6–38.1 | 81–90 | 0.070–0.524 | 0.069–0.530 | $\le 0.5\%$ | +65–189 | $\le 0.4\%$ | Compact gal ($z = 0.07\text{–}0.53$) |

```{figure} ../../../figures/s08_faint_census/fig02_s08a_expanded_mv_re_and_seds.png
:width: 100%
:align: center

**Figure 2 (`fig02_s08a_expanded_mv_re_and_seds.png`):** Stage 8A NIR-deblended SPHEREx verification. **(a)** Rest-frame $(M_V, R_e)$ placement at $z_{\mathrm{med}}$ showing the two new Stage 8A premier finalists (`...510592` and `...003456`) right alongside the Stage 7F Top 3 and Fornax UCD controls. **(b)** Ranking by posterior probability in the UCD box ($P_{\mathrm{UCD}}$). **(c–d)** Optical + Euclid + NIR-deblended SPHEREx SEDs of both new premier finalists; `4759825109824003456` displays a textbook local-Universe $1.6\,\mu\mathrm{m}$ H⁻ peak dropping smoothly to match unWISE $W1/W2$.
```

---

## Stage 8B: Faint ($G \le 21.5$, $D \le 30\,\mathrm{Mpc}$) Lonely-UCD Space-Density Constraint

### 1. Exact Solid Angles & Empirical Completeness Budget

Every area and efficiency factor entering $V_{\mathrm{eff}}(M_G)$ in `compute_s08b_faint_space_density.py` is measured directly from data (zero uncalibrated extrapolations):

- **Locked strict $1.5\,R_{\mathrm{vir}}$ Euclid DR1 lonely sky:** **`1,670.2 deg²`** (`1,326.1 deg²` South + `344.1 deg²` North; vs. `1,809.5 deg²` primary $1.0\,R_{\mathrm{vir}}$; `20,056.6 deg²` all-sky strict $1.5\,R_{\mathrm{vir}}$).
- **Empirical Gaia DR4 `v1.2+` completeness $P_{\mathrm{Gaia}}(G)$** on combined confirmed DR4 UCDs + zero-Voggel vetted faint UCDs (`435` unique UCDs across $G = 17.0\text{–}21.5$), evaluated strictly in our **100% exhaustive survey mode** (`Tier 1 + Tier 2` for $G \le 20.5$; `Tier 1` for $20.5 < G \le 21.5$):
  - `17.0–19.0`: `93.8%` · `19.0–19.8`: `92.7%` · `19.8–20.5`: `90.5%` · `20.5–20.85`: `83.7%` · `20.85–21.15`: `66.3%` · `21.15–21.5`: `43.5%`.
- **Measured downstream efficiencies:** Euclid DR1 MER match rate inside the Euclid MOC = `89.3%` (`11,114 / 12,444`); Stage 4A Fornax `Option E_core` retention = `93.2%`; Legacy DR10 SSP color-box recall (applied in Euclid-South only; `100%` in Euclid-North) = `71.6%` (`232 / 324`); conservative EAZY + VIS verification recall on unblended VIS-resolved Fornax UCD controls = `80.0%` (`4 / 5`). Combined conservative downstream efficiency: **`47.7%` (South)** and **`66.6%` (North)**.
- **Complete verified premier census ($14.0 \le G \le 21.5$, exhaustive strict $1.5\,R_{\mathrm{vir}}$ Euclid DR1):** **`N = 5`** premier faint lonely local-UCD finalists (`4732041378702823680`, `4833772420751989760`, `5066960493199232640`, `1683445657534510592`, `4759825109824003456`; **`0`** from Stage 6 bright $G \le 20.05$, **`0`** from faint Tier 2 audit), with summed posterior UCD probability **$\sum P_{\mathrm{UCD}} = 1.31$**.

### 2. Faint ($G \le 21.5$, $D \le 30\,\mathrm{Mpc}$) Volume & Space-Density Table

| $M_G$ (mag) | $D_{\mathrm{lim}}$ (Mpc) | $V_{\mathrm{geom}}$ ($\mathrm{Mpc}^3$) | $V_{\mathrm{eff, cons}}$ ($\mathrm{Mpc}^3$) | 95% UL ($N=5$) ($\mathrm{Mpc}^{-3}$) | $P_{\mathrm{UCD}}$-expected ($\mathrm{Mpc}^{-3}$) | Euclid Floor ($N=0$) ($\mathrm{Mpc}^{-3}$) | All-Sky Floor ($N=0$) ($\mathrm{Mpc}^{-3}$) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `-12.50` | 30.00 | 4,586.6 | 2,188.1 | `4.81e-3` | `5.98e-4` | `1.37e-3` | `1.28e-4` |
| `-12.00` | 30.00 | 4,586.6 | 2,161.2 | `4.86e-3` | `6.05e-4` | `1.39e-3` | `1.30e-4` |
| `-11.28` (M60-UCD1) | 30.00 | 4,586.6 | **1,907.9** | **`5.51e-3`** | **`6.86e-4`** | **`1.57e-3`** | **`1.49e-4`** |
| `-11.00` | 30.00 | 4,586.6 | 1,654.6 | `6.35e-3` | `7.91e-4` | `1.81e-3` | `1.73e-4` |
| `-10.50` | 25.12 | 2,695.0 | 917.4 | `1.15e-2` | `1.43e-3` | `3.27e-3` | `3.13e-4` |
| `-10.00` | 19.95 | 1,350.6 | 459.8 | `2.29e-2` | `2.85e-3` | `6.52e-3` | `6.24e-4` |
| `-9.50` | 15.85 | 676.8 | 230.4 | `4.56e-2` | `5.68e-3` | `1.30e-2` | `1.25e-3` |
| `-9.00` | 12.59 | 339.2 | 115.5 | `9.10e-2` | `1.13e-2` | `2.59e-2` | `2.48e-3` |

```{figure} ../../../figures/s08_faint_census/fig03_s08b_faint_space_density_constraint.png
:width: 100%
:align: center

**Figure 3 (`fig03_s08b_faint_space_density_constraint.png`):** Faint ($G \le 21.5$, $D \le 30\,\mathrm{Mpc}$) lonely-UCD volume and space-density constraint vs. Stage 5B ($G \le 20.0$, $D \le 18\,\mathrm{Mpc}$). **(a)** Conservative full-pipeline $V_{\mathrm{eff}}(M_G)$ expands by `4.3×–4.6×` across the UCD luminosity function. **(b)** The conservative 95% Poisson upper limit (`N = 5` premier finalists) tightens by `7.0×–8.4×` over Stage 5B and cuts cleanly below the local massive-galaxy space density (`1.53 × 10⁻² Mpc⁻³`) for $M_G \le -10.3$.
```

---

## Verification & Artifacts

- **Unit tests:** `tests/test_faint_density.py` (`3/3` passed: Garwood Poisson CI benchmarks, analytic cone volume limit, and `1.5 mag` depth volume gain) alongside full suite.
- **Records:** `records/s08_faint_census/s08a_1_tier2_broadband_eazy_screen.csv`, `s08a_1_combined_vis_queue.csv`, `s08a_2_vis_2d_assessment.csv`, `s08a_expanded_euclid_spherex_assessment.csv`, `s08b_faint_space_density_constraints.csv`, `s08b_completeness_and_efficiency_budget.csv`.
- **Disk usage:** `7.1 GB / 30.0 GB` cumulative cap (`22.9 GB` headroom).
