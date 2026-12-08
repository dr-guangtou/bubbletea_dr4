# Stage 4A Report — Euclid-South Lonely-Sky Pilot, Real-Sky Option D Purity Audit & Option E_core

**Date:** 2026-12-08 · **Stage:** S04A · **Configs:** `s04a_euclid_pilot_v1.yaml`, `selector_euclid_v1.yaml` · **Branch:** `stage4_euclid_pilot_and_bright`

## Executive Summary

We executed our first blind, full-depth ($14.0 \le G_{\mathrm{v3.5}} \le 21.5$)
Gaia DR4 + Legacy Survey DR10.1 (`Option D`) lonely-sky sweep across
**`327.27 deg^2`** of the Euclid-South footprint (`RA 45°–75°, Dec -45° to -18°`,
restricted to `is_lonely_primary` $\cap$ Euclid DR1 MER-wide, including the
`26.5 deg^2` 4-way DESI DR1 overlap strip), and audited every survivor at
$0.16''$ PSF resolution using Euclid DR1 VIS + NISP + `mer_morphology_wide_survey`.

Across the full `327.27 deg^2` pilot, frozen `selector_v1` (`Option D`) returns
**`1,805` survivors at $G_{\mathrm{v3.5}} \le 21.5$** (`5.52 deg^-2`, 2.16×
cleaner than our Stage 3 forecast of `11.92 deg^-2`) and **`103` bright
survivors at $G_{\mathrm{v3.5}} \le 20.0$** (`0.315 deg^-2`). Cross-matching
against Euclid DR1 (`1,702 / 1,805` matched = `94.3%`), anchored empirically on
**`864` local pilot calibration stars** and **`65` spectroscopically confirmed
Fornax UCDs** in Euclid DR1 MER-wide, delivers three decisive conclusions:

1. **Compact background galaxies dominate real-sky `Option D` contamination:**
   Euclid VIS reveals that **`54.5%`** overall (`984 / 1,805`) and **`68.9%`**
   at $G \le 20.0$ (`71 / 103`) are compact $z > 0.08$ background galaxies that
   barely squeeze beneath ground-based seeing (`ls_shape_r <= 0.80"`), whereas
   bright unresolved stars/QSOs are already only **`1.0%`** (`1 / 103`), and
   **`0 / 14`** DESI DR1 matches are stars or QSOs.
2. **A clean Gaia+Legacy refinement (`pass_selector_v2_compact`):** Tightening
   Legacy `ls_shape_r <= 0.55"` rejects **`83.1%`** of bright Euclid-resolved
   background galaxies while retaining **`94.3%`** of confirmed Option D UCDs
   (`91.4%` at $G \le 20.0$). By contrast, cutting on `G - r_Legacy` would clip
   nearby bright UCDs (`31.4%` recall at $G \le 20.0$) and is explicitly rejected.
3. **Fornax-calibrated Euclid `Option E_core` yields a 28.7× purity gain:**
   Enforcing `MUMAX_MINUS_MAG <= -1.60`, `sersic_re <= 0.35"`, `G - I_E <= 1.45`,
   `ellipticity <= 0.25`, and 7.56-yr Gaia–Euclid staticity (`<= 4.5 sigma`)
   retains **`40 / 43` (`93.0%`)** of Option E confirmed Fornax UCDs, rejects
   **`14 / 14` (`100%`)** of DESI $z > 0.09$ background galaxies, and cuts the
   entire `327.27 deg^2` pilot from **`1,805` → `63` candidates (`0.193 deg^-2`)**,
   leaving **`3` bright ($G \le 20.0$) compact symmetric UCD candidates**
   (`0.0092 deg^-2`).

---

## 1. Blind 327.3 deg² Primary-Key Gaia DR4 + Legacy DR10.1 Sweep

**Context.** Querying ESA Gaia DR4 TAP by `ra BETWEEN / dec BETWEEN` forces a
full 2-billion-row table scan (`206 s` per 50 deg²). Before scaling Stage 4 to
the full `14,850 deg²` lonely sky, we needed both a fast, 100%-lossless primary-key
access pattern and a real-sky measurement of `Option D` surface density across a
large contiguous lonely field.

**Execution.** Using Gaia's exact nested HEALPix primary-key encoding (verified
on M60-UCD1: `ipix8 = source_id >> 43`, `ipix3 = source_id >> 53`),
`scripts/s04_lonely_search/run_s04a_euclid_pilot.py` scanned all **18 covering
HEALPix order-3 tiles** (`16.9 s` per 53.7 deg² tile — a **12.2× speedup**) with
a lossless single-table DR4 pre-filter (>2× safety margin verified on all 200
Option D benchmark UCDs), filtered strictly to `is_lonely_primary` $\cap$ Euclid
DR1 MER-wide (`327.27 deg^2`, `6,239` order-8 pixels), cross-matched against
Legacy Survey DR10.1 HATS, and fetched the full 82-column multi-table ESA DR4
rows (SEAPipe, NSS, `spurious_signal`) for all `1,832` Layer L3 passers, plus
`985` clean local pilot calibration stars.

**Evidence (`E013`).**

| Stage 4A pilot funnel ($327.27\,\mathrm{deg}^2$) | Count | Density ($\mathrm{deg}^{-2}$) | Cumulative reduction |
| --- | ---: | ---: | ---: |
| DR4 lossless pre-candidates inside pilot | 88,730 | 271.12 | 1.0× |
| DR4 L0 + L1 + L2(motion) pre-Legacy | 66,921 | 204.48 | 1.3× |
| After Legacy DR10.1 + unWISE Layer L3 | 1,832 | 5.60 | 48.4× |
| Exact full 82-col `Option D` ($G_{\mathrm{v3.5}} \le 21.5$) | **1,805** | **5.52** | **49.2×** |
| Exact `Option D` intermediate ($G_{\mathrm{v3.5}} \le 20.5$) | 310 | 0.95 | — |
| Exact `Option D` bright ($G_{\mathrm{v3.5}} \le 20.0$) | **103** | **0.315** | — |

**Conclusion.** Real-sky isolated `Option D` surface density is **2.16× lower**
than the Stage 3 forecast (`5.52` vs. `11.92 deg^-2` at $G \le 21.5$; `0.315`
vs. `0.43 deg^-2` at $G \le 20.0$), confirming that the Stage 4B all-sky bright
sweep (`14,850.2 deg^2`) will yield ~4,700–5,500 manageable pre-veto candidates.

---

## 2. Euclid DR1 Ground-Truth Decomposition & 65-UCD Fornax Calibration

**Context.** Ground-based Legacy DR10.1 images (`~1.0"` PSF) cannot separate a
compact $R_e \approx 0.25''$ local UCD from a compact $R_e \approx 0.65''$
background elliptical at $z \sim 0.15$. Euclid DR1 VIS (`0.16"` PSF,
`0.1"/px`) and NISP ($Y_E, J_E, H_E$ T-PHOT colors), combined with the **7.56-yr
Gaia DR4 (J2017.5) → Euclid DR1 (2025.06)** astrometric baseline, break this
degeneracy directly.

**Execution.** `scripts/s04_lonely_search/run_s04a_euclid_crossmatch.py`
cross-matched all `1,805` Option D survivors and `985` calibration stars against
`dr1.mer_catalogue_wide_survey` (via 35-point indexed ESA Euclid TAP box batches,
100× faster than streaming 1.3 GB S3 HATS partitions) and
`dr1.mer_morphology_wide_survey` (`1,702 / 1,805` matched = `94.3%`). We also
cross-matched all **65 spectroscopically confirmed Fornax UCDs** in Euclid DR1
MER-wide (`s04a_fornax_ucd_euclid_benchmark.csv`) to empirically anchor
`Option E_core` without guessing NISP or compactness thresholds, and retrieved
VIS+NISP+Legacy cutouts for all `94` Euclid-matched bright ($G \le 20.0$)
survivors plus `70` faint Option E candidates (`164` total).

**Evidence (`E014`–`E015`).**

| Euclid DR1 diagnostic class | $G \le 21.5$ ($N=1{,}805$) | Share | $G \le 20.0$ ($N=103$) | Median `MUMAX-MAG` | Median $R_e$ ($''$) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Resolved background galaxy | 984 | 54.5% | 71 (68.9%) | $-0.92$ | 0.74 |
| Broad `Option E` candidate | 383 | 21.2% | 16 (15.5%) | $-1.44$ | 0.39 |
| ↳ Fornax-calibrated **`Option E_core`** | **63** | **3.5%** | **3 (2.9%)** | **$-1.95$** | **0.21** |
| VIS unresolved point source (star/QSO) | 250 | 13.9% | 1 (1.0%) | $-2.98$ | 0.00 |
| No Euclid MER match (chip/mask gap) | 103 | 5.7% | 9 (8.7%) | — | — |
| Artifact / NIR-only detection | 40 | 2.2% | 2 (1.9%) | $-0.09$ | 0.86 |
| 7.56-yr displaced moving star ($>4.5\sigma$) | 20 | 1.1% | 3 (2.9%) | $-2.16$ | 0.26 |
| Elongated disk / blend ($e > 0.45$) | 17 | 0.9% | 1 (1.0%) | $-1.57$ | 0.46 |
| NISP color outlier | 8 | 0.4% | 0 (0.0%) | $-1.95$ | 0.19 |

Calibrating on the `65` real confirmed Fornax UCDs (`60` Gaia-extended) revealed
a crucial safeguard: metal-rich local UCDs span $Y_E - H_E = +0.07$ to $+0.45$
(median $+0.248$), so an aggressive $Y_E - H_E \le 0.22$ cut would have discarded
half of real UCDs. Instead, genuine UCDs separate cleanly in VIS compactness and
core-to-total ratio (`MUMAX_MINUS_MAG <= -1.60`, `sersic_re <= 0.35"`,
`G - I_E <= 1.45`, `ellipticity <= 0.25`), retaining **`40 / 43` (`93.0%`)** of
Option E confirmed Fornax UCDs while rejecting **`14 / 14` (`100%`)** of DESI
DR1 $z > 0.09$ galaxies in the `26.5 deg^2` overlap and **`7 / 7`** bright
SIMBAD-known galaxies.

![Stage 4A Euclid DR1 VIS compactness, decomposition, 7.56-yr displacement, and NISP color audit](../../../figures/s04_lonely_search/fig01_s04a_euclid_pilot_audit.png)

*Figure 1 — Euclid DR1 VIS & NISP ground-truth audit of all 1,805 Option D pilot
survivors across 327.27 deg², overlaid with 864 local pilot calibration stars
(grey) and 65 spectroscopically confirmed Fornax UCDs (blue stars). Panel (a)
shows confirmed Fornax UCDs sitting cleanly between the 99% VIS stellar locus
(`-2.68`) and the `Option E_core` ceiling (`-1.60`); Panel (b) decomposes Option D
contaminants; Panel (c) isolates faint moving stars via the 7.56-yr Gaia–Euclid
baseline; Panel (d) confirms metal-poor-to-metal-rich Fornax UCDs spanning the
NISP T-PHOT locus.*

![Stage 4A 6x3 Legacy DR10, Euclid VIS, and Euclid RGB mosaic of brightest Option E_core candidates](../../../figures/s04_lonely_search/fig02_s04a_euclid_top_mosaic.png)

*Figure 2 — 6×3 cutout mosaic (Legacy DR10 24″ | Euclid VIS 0.1″/px | Euclid RGB
$H/YJ/I_E$) of the six brightest Fornax-calibrated `Option E_core` lonely-sky
candidates across 327.27 deg². Every resolved spiral arm, tidal jet, and
elliptical envelope present in broad Option E is eliminated, leaving six round,
symmetric, marginally resolved compact stellar systems (`R_e = 0.00''–0.31''`).*

---

## 3. Impact on Stage 4B All-Sky Strategy (`selector_v1` + `v2_compact`)

**Conclusion & Next Step.** To preserve exact continuity with Stage 2's frozen
recall function $P_{\mathrm{det}}(G)$ while capturing Stage 4A's galaxy-rejection
gain outside Euclid's footprint, Stage 4B executes frozen `selector_v1`
(`Option D`) across all `14,850.2 deg²` at $14.0 \le G_{\mathrm{v3.5}} \le 20.0$,
tags every survivor with `pass_selector_v2_compact` (`ls_shape_r <= 0.55"`,
rejecting `83.1%` of bright Euclid-resolved background galaxies at `94.3%`
confirmed UCD retention), and automatically evaluates `Option E` / `Option E_core`
across the full `1,182.0 deg²` Euclid DR1 overlap.
