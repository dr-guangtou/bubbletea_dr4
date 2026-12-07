# Stage 1 Report — Gaia DR4 + Legacy DR10.1 Reference Benchmark & Feature Physics Audit

**Date:** 2026-12-07 · **Stage:** S01 · **Config:** `config/runs/s01_benchmark/s01_v1.yaml` · **Branch:** `stage1_dr4_benchmark`

## Executive Summary

We constructed the first clean **Gaia DR4 + Legacy Survey DR10.1 (+ forced unWISE)**
reference benchmark strictly from spectroscopically confirmed Ultra-Compact Dwarf
(UCD) galaxies, calibrated the empirical Gaia DR4 stellar photometric flux-excess
locus across 49,990 clean high-latitude stars, and audited every new DR4 table
against four matched contaminant cohorts (DESI DR1 stars, Gaia DR4 Non-Single
Stars, DESI DR1 quasars, and DESI DR1 $z > 0.01$ background galaxies).

Three new Gaia DR4 capabilities fundamentally upgrade UCD selection over DR3:

1. **88.4% six-parameter astrometric coverage** among matched UCDs (306 of 346 rows;
   251 of 285 unique `source_id`s within $1.0''$), removing DR3's severe two-parameter
   missingness bias while keeping 99% of confirmed UCDs below $5\sigma$ zero-motion
   significance.
2. **Zero-loss binary veto from Gaia DR4 Non-Single Stars (NSS):** exactly **0 of 285**
   unique confirmed UCDs appear in any DR4 NSS table (`is_nss_any = False`), whereas
   99.7% of the DR4 NSS cohort and 2.5% of DESI stars are flagged.
3. **New DR4 SEAPipe and scan-angle diagnostics:** `sea_power_ratio` achieves
   single-feature ROC AUC of **0.9887** against DESI stars, **0.9944** against DR4
   NSS, and **0.9632** against DESI quasars (while placing UCDs cleanly below
   background galaxies: median `1.985` vs. `2.472`, AUC **0.7911**). Independently,
   `spurious_signal.phot_g_corr_exf` separates UCDs (median `0.321`) from compact
   $z > 0.01$ galaxies (median `0.757`, AUC **0.8120**).

Paired with Legacy Survey DR10.1 + unWISE optical-to-mid-infrared colors
(`ls_z_minus_w1_ab` AUC **0.9845** vs. QSOs and **0.9445** vs. compact galaxies),
these measurements define a transparent, hardware-grounded path for Stage 2.

---

## 1. Spectroscopic UCD Label Hygiene & Gaia DR4 Migration

**Context.** Legacy BubbleTea catalogs mixed spectroscopically confirmed UCDs with
unconfirmed Voggel candidate lists and suffered from known BT-038 label errors
(stars mislabeled as confirmed UCDs, plus unmerged duplicate entries from overlapping
Virgo/M49 catalogs). Any selector trained on contaminated labels would memorize
selection artifacts rather than Gaia's physical response to compact stellar systems.

**Execution.** We executed `scripts/s01_benchmark/build_confirmed_ucd_dr4.py` using
`config/runs/s01_benchmark/s01_v1.yaml` to assemble a strictly confirmed positive
sample from `ucd_reference_v2.db`, promoting the four BT-038 confirmed Virgo/Fornax
members, excluding the 13 unconfirmed Voggel candidates, 258 Voggel stars/rejects,
and 4 Gaia-conflict records. We migrated all 663 clean confirmed UCDs to Gaia DR4
via `gaiadr4.dr3_neighbourhood` (for sources carrying DR3 IDs) and LSDB HATS
J2017.5 positional matching (`radius <= 2.0"`), pulled 82 columns across eight
ESA Gaia DR4 tables, cross-matched to Legacy Survey DR10.1 (`radius <= 1.5"`), and
enforced strict unique-`source_id` deduplication within $1.0''$ in
`scripts/s01_benchmark/analyze_s01_dr4_physics.py`.

**Evidence.** Across the 663 clean confirmed UCDs, 346 catalog rows match Gaia DR4
(156 via `dr3_neighbourhood`, 190 newly matched positionally), corresponding to
**291 unique Gaia DR4 `source_id`s** and **285 unique high-precision matches**
within $1.0''$ (median separation $0.106''$, 90th percentile $0.395''$). During
audit we uncovered 54 unmerged Liu (2015)/Liu (2020) Virgo/M49 duplicate pairs
pointing to identical Gaia DR4 sources; deduplicating strictly by unique
`source_id` prevents double-counting Virgo UCDs in all Stage 1–2 metrics.
<a class="record_badge" href="../../records/s01_benchmark/s01_confirmed_ucd_dr4_summary.csv" title="records/s01_benchmark/s01_confirmed_ucd_dr4_summary.csv">s01_confirmed_ucd_dr4_summary.csv</a>

**Impact.** Every benchmark metric and Stage 2 ablation operates on strictly
deduplicated, spectroscopically confirmed Gaia DR4 UCDs (`N = 285`) with complete
SHA-256 provenance recorded in `~/data/gaia/storage/manifests/provenance.csv`.

---

## 2. Empirical Gaia DR4 Stellar Flux-Excess Locus

**Context.** Gaia DR4 removed `phot_bp_rp_excess_factor` from `gaia_source` and
introduced updated v3.5 photometric zero points ($G$, $G_{\mathrm{BP}}$,
$G_{\mathrm{RP}}$). Computing an uncalibrated flux ratio without a DR4-native
color baseline would bias red UCDs ($G_{\mathrm{BP}} - G_{\mathrm{RP}} \approx 1.0\text{--}1.5$)
against blue quasars and red M dwarfs.

**Execution.** In `scripts/s01_benchmark/build_controls_and_locus.py`, we retrieved
50,000 clean, high-latitude ($\lvert b \rvert > 30^\circ$, `astrometric_gof_al < 1`,
`ruwe < 1.15`, `blended = 0`, non-NSS) Gaia DR4 stars via ESA async TAP, computed
the raw aperture flux ratio $(F_{\mathrm{BP}} + F_{\mathrm{RP}}) / F_G$ across
14 $(G_{\mathrm{BP}} - G_{\mathrm{RP}})_{\mathrm{v3.5}}$ bins ($N = 49{,}990$
valid stars; 49,856 inside the 14 populated bins), and derived both the residual
$\Delta E^*$ and MAD-normalized significance $z_{E^*}$.

**Evidence.** The DR4 stellar locus rises smoothly from median `1.188` at
$(G_{\mathrm{BP}} - G_{\mathrm{RP}})_{\mathrm{v3.5}} = -0.13$ to `1.335` at
`1.19` ($\sigma_{\mathrm{MAD}} = 0.019$) and `1.673` at `3.50`, with cubic-fit
RMS residual `0.0125`. Confirmed UCDs sit dramatically above this locus at median
$\Delta E^* = +1.624$ ($z_{E^*} = +82.8\sigma$), whereas DESI stars sit at
$-0.0003$, DR4 NSS at $+0.0002$, DESI QSOs at $+0.060$, and compact $z > 0.01$
galaxies sit substantially higher at $+7.283$.
<a class="record_badge" href="../../records/s01_benchmark/s01_dr4_stellar_flux_excess_locus.csv" title="records/s01_benchmark/s01_dr4_stellar_flux_excess_locus.csv">s01_dr4_stellar_flux_excess_locus.csv</a>

![Empirical Gaia DR4 stellar flux-excess locus and calibrated Delta E* vs G magnitude across cohorts](../../../figures/s01_benchmark/fig01_dr4_flux_excess_locus.png)

**Impact.** Both a **lower floor** (separating UCDs from point-like stars, NSS,
and QSOs) and an **upper ceiling** (separating compact UCDs from resolved
$z > 0.01$ background galaxies) on $\Delta E^*$ are physically justified and
anchored directly to Gaia DR4 photometry.

---

## 3. Audit of New Gaia DR4 Extension & Contaminant Features

**Context.** Stage 1 must determine which newly released Gaia DR4 tables genuinely
add discriminating power for UCDs — and which flags would silently discard real
UCDs if misapplied as hard cuts.

**Execution.** We constructed four matched high-latitude NGC control cohorts inside
the same Legacy DR10.1 sky strip ($\mathrm{RA} \in [178^\circ, 202^\circ]$,
$\mathrm{Dec} \in [20^\circ, 30^\circ]$): 1,500 DESI DR1 stars, 1,499 Gaia DR4
NSS binaries (balanced across `two_body_orbit`, `acceleration_astro`, and
`resolved_pair`), 1,500 DESI DR1 QSOs ($z > 0.05$), and 1,500 DESI DR1 galaxies
($z > 0.01$). We fetched identical 82-column DR4 records via ESA TAP and Legacy
DR10.1 + forced unWISE photometry via LSDB HATS, then computed single-feature ROC
AUC and coverage for 25 features across all four UCD-vs-contaminant contrasts.

**Evidence.** Summary cohort statistics and top-ranked DR4/Legacy discriminators
are preserved in
<a class="record_badge" href="../../records/s01_benchmark/s01_cohort_feature_summary.csv" title="records/s01_benchmark/s01_cohort_feature_summary.csv">s01_cohort_feature_summary.csv</a>
and
<a class="record_badge" href="../../records/s01_benchmark/s01_dr4_feature_separation.csv" title="records/s01_benchmark/s01_dr4_feature_separation.csv">s01_dr4_feature_separation.csv</a>:

| Feature (source table) | UCD median | AUC vs. DESI star | AUC vs. DR4 NSS | AUC vs. DESI QSO | AUC vs. Compact gal. | UCD coverage |
| --- | --- | --- | --- | --- | --- | --- |
| `pm_zero_sig` (DR4 astrometry) | 1.276 | **0.9918** | **0.9991** | 0.5100 | 0.5458 | 88.1% |
| `sea_power_ratio` (DR4 SEAPipe) | 1.985 | **0.9887** | **0.9944** | **0.9632** | **0.7911** (lower) | 65.3% |
| `astrometric_excess_noise` (DR4) | 6.979 mas | **0.9751** | **0.9766** | **0.9687** | 0.5599 (lower) | 88.1% |
| `flux_excess_z` (DR4 calibrated) | +82.83 | **0.9746** | **0.9720** | **0.9378** | **0.7855** (lower) | 99.7% |
| `flux_excess_delta` (DR4 calibrated) | +1.624 | **0.9689** | **0.9572** | **0.9322** | **0.8719** (lower) | 99.7% |
| `astrometric_gof_al` (DR4) | 11.103 | **0.9555** | 0.8711 | **0.9599** | 0.6429 (lower) | 100.0% |
| `phot_g_corr_exf` (DR4 `spurious_signal`) | 0.321 | 0.7491 | 0.5283 | 0.7354 | **0.8120** (lower) | 90.9% |
| `ls_z_minus_w1_ab` (Legacy + unWISE) | $-0.906$ | 0.5190 | 0.5655 | **0.9845** (lower) | **0.9445** (lower) | 75.1% |
| `ls_w1_minus_w2_vega` (unWISE) | $-0.095$ | 0.6052 | 0.5953 | **0.9520** (lower) | 0.7421 (lower) | 74.7% |
| `ls_g_minus_z` (Legacy DR10.1) | 0.972 | 0.5283 | 0.5102 | 0.8958 | **0.8979** (lower) | 86.0% |

Crucially, two naive pitfalls were ruled out empirically:

- **Do not require `ipd_frac_high_gof > 0`:** only 25.1% of confirmed UCDs (and
  0% for M60-UCD1) trigger `ipd_frac_high_gof > 0`, lower than DESI stars (27.9%).
- **Do not blindly veto `in_qso_candidates` or require `in_galaxy_candidates`:**
  15.0% of confirmed UCDs appear in `gaiadr4.qso_candidates`, and only 33.5% appear
  in `gaiadr4.galaxy_candidates`.
- **Condition unWISE $(W1 - W2)_{\mathrm{Vega}}$ cuts on `W2` S/N:** faint UCDs
  with low-S/N $W2$ detections scatter above $W1 - W2 = 0.5$, whereas
  $(z - W1)_0$ remains tight down to $G \approx 21.2$.

![Gaia DR4 new extension indicators, SEAPipe/IPD/NSS fractions, spurious_signal scan-angle correlation, and zero-motion significance](../../../figures/s01_benchmark/fig02_dr4_new_extension_indicators.png)

![Legacy Survey DR10.1 optical-NIR color separation, Tractor SHAPE_R distribution, and published UCD angular half-light radius vs DR4 astrometric_gof_al](../../../figures/s01_benchmark/fig03_legacy_wise_and_size_physics.png)

**Impact.** Stage 2 can now assemble four clean, nested first-principles selector
options (Options A–D) that combine DR4 core astrometry + calibrated $\Delta E^*$ +
zero-loss NSS veto (Option A), SEAPipe/IPD soft signals (Option B), DR4
`spurious_signal` compact-vs-extended galaxy rejection via `phot_g_corr_exf`
(Option C), and joint Legacy DR10.1 + unWISE optical-NIR morphology/color gating
(Option D).

---

## 4. Stage 1 Integrity Gate & Storage Audit

- **7-Mode Integrity Audit (`docs/integrity_checklist.md`):**
  1. *Denominator / deduplication:* Strict unique `source_id` deduplication caught
     and removed 54 duplicate Liu (2015)/Liu (2020) Virgo pairs (`346 rows -> 285`
     unique DR4 matches within $1.0''$).
  2. *Selection bias / label leakage:* Zero unconfirmed Voggel candidates or
     legacy heuristic labels entered the positive cohort.
  3. *Missing-value handling:* Verified `sea_power_ratio` (65.3% coverage) and
     `ls_z_minus_w1_ab` (75.1% coverage) have non-trivial null rates; Stage 2 will
     gate null-capable features carefully rather than silently dropping real UCDs.
  4. *Visual QA:* All three publication figures (`fig01`–`fig03`) passed programmatic
     $\ge 9.0\,\mathrm{pt}$ font-floor verification and manual visual inspection.
  5. *Provenance:* All raw/derived Parquet artifacts hashed and appended to
     `~/data/gaia/storage/manifests/provenance.csv`.
- **Cumulative sandbox storage (`~/data/gaia/`):** **0.83 GiB / 30.0 GiB cap** (2.8%).
