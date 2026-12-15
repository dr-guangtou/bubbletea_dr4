# Evidence & Claims Ledger

Traceable registry linking every verified quantitative finding in
`bubbletea_dr4` directly to its committed record table (`records/`), external
SHA-256 artifact (`~/data/gaia/storage/manifests/provenance.csv`), locked YAML
run config, and integrity stress-test status. Hover over any record badge to
view its full repository path, or click to inspect the CSV.

---

## Stage 0 — Infrastructure & Live DR4 Access Baseline

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E000</span>
    <span class="claim_title">Live Gaia DR4 &amp; Legacy Survey DR10.1 backend baseline</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Live 2026-12-07 backend verification confirms LSDB HATS `gaia_dr4` (2.00B rows,
123 cols), `gaia_dr4_all_source` (2.79B pre-merged rows, 230 cols including
`sea_env_flag`), and `legacysurvey_dr10.1` (2.83B rows, 60.7% sky, 227 cols
including forced unWISE), plus authenticated ESA DR4 TAP (`HTTP 200`).
Benchmark target M60-UCD1 (`3927659910436411136`, $G = 18.15$) measures
`astrometric_gof_al = 27.62`, `astrometric_excess_noise = 2.25 mas`, and
`ipd_frac_high_gof = 0`.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s00_setup/stage0_backend_smoke_check.csv" title="records/s00_setup/stage0_backend_smoke_check.csv">stage0_smoke.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>scripts/core/smoke_test_access.py</code></span>
</div>
</div>

</div>

---

## Stage 1 — Gaia DR4 + Legacy DR10.1 Reference Benchmark

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E001</span>
    <span class="claim_title">Strictly confirmed spectroscopic UCD sample migrated to Gaia DR4</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Strict spectroscopic label hygiene yields **663 clean confirmed UCDs** (4 BT-038
promoted; 13 unconfirmed Voggel candidates, 258 Voggel stars/rejects, and 4 Gaia
conflicts removed), matching 346 Gaia DR4 rows / 291 unique `source_id`s /
**285 unique high-precision DR4 UCDs** ($\le 1.0''$; 54 duplicate Virgo pairs
removed) with **88.4% six-parameter astrometry**.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s01_benchmark/s01_confirmed_ucd_dr4_summary.csv" title="records/s01_benchmark/s01_confirmed_ucd_dr4_summary.csv">s01_ucd_summary.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s01_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>build_confirmed_ucd_dr4.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E002</span>
    <span class="claim_title">Empirical Gaia DR4 stellar photometric flux-excess locus</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Calibrated across **49,990 clean high-latitude stars** ($\lvert b \rvert > 30^\circ$),
the Gaia DR4 stellar locus spans median $(F_{\mathrm{BP}} + F_{\mathrm{RP}}) / F_G = 1.188$
to $1.673$ (cubic-fit RMS `0.0125`). Confirmed UCDs sit at median
$\Delta E^* = +1.624$ ($+82.83\sigma$), cleanly above DESI stars ($-0.0003$),
DR4 NSS ($+0.0002$), and DESI QSOs ($+0.060$), and well below compact
$z > 0.01$ galaxies ($+7.283$).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s01_benchmark/s01_dr4_stellar_flux_excess_locus.csv" title="records/s01_benchmark/s01_dr4_stellar_flux_excess_locus.csv">s01_locus.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s01_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>build_controls_and_locus.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E003</span>
    <span class="claim_title">Zero-loss binary-star veto from Gaia DR4 Non-Single Stars (NSS)</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Gaia DR4 Non-Single Star membership (`is_nss_any`) flags **0 / 285 (0.0%)**
unique confirmed UCDs while flagging **99.7%** of the DR4 NSS control cohort
(`two_body_orbit`, `acceleration_astro`, and `resolved_pair`) and **2.5%** of
DESI stars — providing a zero-loss binary-star veto.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s01_benchmark/s01_cohort_feature_summary.csv" title="records/s01_benchmark/s01_cohort_feature_summary.csv">s01_cohorts.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s01_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>build_controls_and_locus.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E004</span>
    <span class="claim_title">New Gaia DR4 SEAPipe and scan-angle (<code>spurious_signal</code>) diagnostics</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

New Gaia DR4 SEAPipe `sea_power_ratio` achieves single-feature ROC AUC
**0.9887** vs. DESI stars, **0.9944** vs. DR4 NSS, **0.9632** vs. DESI QSOs,
and **0.7911** (lower than compact $z > 0.01$ galaxies; 65.3% UCD coverage).
Independently, DR4 `spurious_signal.phot_g_corr_exf` separates UCDs from
compact background galaxies with AUC **0.8120** (90.9% UCD coverage).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s01_benchmark/s01_dr4_feature_separation.csv" title="records/s01_benchmark/s01_dr4_feature_separation.csv">s01_feature_auc.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s01_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>analyze_s01_dr4_physics.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E005</span>
    <span class="claim_title">Legacy DR10.1 + unWISE optical–NIR separation &amp; IPD pitfall</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Legacy Survey DR10.1 + forced unWISE $(z - W1)_0$ separates confirmed UCDs
(median $-0.906$) from DESI QSOs (AUC **0.9845**) and compact $z > 0.01$
galaxies (AUC **0.9445**), while $(g - z)_0$ achieves AUC **0.8979** against
compact galaxies. By contrast, `ipd_frac_high_gof > 0` triggers only 25.1% of
confirmed UCDs (lower than DESI stars at 27.9%) and must not be used as a hard
selection cut.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s01_benchmark/s01_dr4_feature_separation.csv" title="records/s01_benchmark/s01_dr4_feature_separation.csv">s01_feature_auc.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s01_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>analyze_s01_dr4_physics.py</code></span>
</div>
</div>

</div>

---

## Stage 2 — First-Principles Selector & Live Host Positive Controls

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E006</span>
    <span class="claim_title">Frozen first-principles <code>selector_v1</code> (<code>Option D</code>) benchmark performance</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Frozen first-principles `selector_v1` (`Option D`) achieves **70.2% overall
recall** (`200 / 285`; **74.1%** within Legacy DR10.1 coverage and **80.3%**
among $G \le 21.5$ UCDs) while rejecting **100.00% of DR4 NSS** (`0 / 1,499`),
**100.00% of DESI QSOs** (`0 / 1,500`), **98.06% of compact $z > 0.01$ galaxies**
(`26 / 1,341`), and **99.73% of DESI stars** (`4 / 1,500`, of which 3 are real
Messier 64 halo clusters/UCDs at $v \approx 340\text{--}500\,\mathrm{km\,s^{-1}}$
misclassified as K stars by Redrock).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s02_selector/s02_ablation_summary.csv" title="records/s02_selector/s02_ablation_summary.csv">s02_ablation.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>selector_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_ablation_benchmark.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E007</span>
    <span class="claim_title">Stratified recall safeguards for nearby bright and large-angular-size UCDs</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Hard-requiring `sea_env_flag in {2, 3}` (`Option B*`) drops UCD recall from
79.6% to 49.1%, while adding `phot_g_corr_exf <= 0.85` (`Option C`) clips
large-$\theta_e > 0.35''$ UCDs (0% vs. 67% in `Option D`) and bright Centaurus A
UCDs. Keeping `phot_g_corr_exf` strictly in the Gaia-only `Option C` branch and
conditioning the unWISE $W1 - W2$ AGN veto on $(z - W1)_0 > -0.50$ preserves
both nearby bright UCDs and $> 98\%$ background-galaxy rejection.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s02_selector/s02_recall_stratified.csv" title="records/s02_selector/s02_recall_stratified.csv">s02_recall_strat.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>selector_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_ablation_benchmark.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E008</span>
    <span class="claim_title">Live Gaia DR4 + Legacy DR10.1 positive controls across 3.8–16.7 Mpc</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

End-to-end live sky stress tests yield high-significance Option D radial
excesses on all three target hosts — **Centaurus A** ($3.8\,\mathrm{Mpc}$:
$+253.2$, **$+14.4\sigma$**, 9/9 Legacy-covered known UCDs recovered),
**Sombrero / M104** ($9.6\,\mathrm{Mpc}$: $+129.1$, **$+10.5\sigma$**), and
**M60** ($16.7\,\mathrm{Mpc}$: $+98.2$, **$+7.8\sigma$**, 4/6 known UCDs) —
outperforming Gaia-only Option A in signal-to-noise on every host.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s02_selector/s02_host_controls_summary.csv" title="records/s02_selector/s02_host_controls_summary.csv">s02_host_controls.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>selector_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_host_positive_controls.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E009</span>
    <span class="claim_title">16–22× outer-background suppression and Virgo intracluster signal</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Option D slashes isolated outer-ring candidate density by **16–22×** relative to
Option A (`201–234 deg^-2` $\to$ **`10.7–12.4 deg^-2`** around M104 and
Centaurus A), whereas M60's Virgo outer ring remains elevated at
`97.1 deg^-2` due to real intracluster GCs/UCDs — empirically validating cluster
masking in Stage 3 and anchoring the Stage 4 candidate-volume forecast.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s02_selector/s02_host_radial_profiles.csv" title="records/s02_selector/s02_host_radial_profiles.csv">s02_radial_profiles.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>selector_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_host_positive_controls.py</code></span>
</div>
</div>

</div>

---

## Stage 3 — Local-Volume Isolation Census & Lonely-Sky Mask

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E010</span>
    <span class="claim_title">Unified <em>D</em> &le; 30 Mpc massive-galaxy and group census</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Combining HECATE v1.1 (1,385 massive galaxies) with Kourkchi &amp; Tully (2017)
(+349 unique galaxies) yields **1,734 massive galaxies**
($\ge 0.1\,M_{\star,\mathrm{MW}}$ or $\ge 0.1\,L_{K_s,\mathrm{MW}}$,
$D \le 30\,\mathrm{Mpc}$; 451 within $18\,\mathrm{Mpc}$) plus **754 massive
groups** ($\log M_K \ge 11.5$). All **15 / 15** benchmark nearby massive systems
are verified masked.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s03_isolation/s03_verification_hosts.csv" title="records/s03_isolation/s03_verification_hosts.csv">s03_verif_hosts.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s03_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>build_local_volume_mask.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E011</span>
    <span class="claim_title">HEALPix order-8 lonely-sky area inside Legacy Survey DR10.1</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Intersecting the nested HEALPix order-8 exclusion bitmask with the exact Legacy
Survey DR10.1 MOC ($22{,}722.9\,\mathrm{deg}^2$, 0.02% raster agreement) leaves
**`14,850.2 deg^2`** of primary unmasked lonely sky ($D \le 30\,\mathrm{Mpc}$,
$1.0\,R_{\mathrm{vir}}$; 65.4% of Legacy DR10.1) and **`13,503.7 deg^2`** under
the strict $1.5\,R_{\mathrm{vir}}$ variant.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s03_isolation/s03_sky_mask_budget.csv" title="records/s03_isolation/s03_sky_mask_budget.csv">s03_mask_budget.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s03_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>build_local_volume_mask.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E012</span>
    <span class="claim_title"><em>G</em>-stratified Stage 4 candidate-volume forecast</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Isolated outer-ring Option D surface density across `4.61 deg^2` around
Centaurus A and M104 predicts **~6,439** pre-veto candidates across all
`14,850 deg^2` at $G \le 20.0$ (`0.43 deg^-2`), **~16,097** at $G \le 20.5$,
and **~177,065** at $G \le 21.5$ (`11.92 deg^-2`), establishing a tractable
two-tier Stage 4 rollout well within the 30 GB storage cap.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s03_isolation/s03_stage4_volume_forecast.csv" title="records/s03_isolation/s03_stage4_volume_forecast.csv">s03_s4_forecast.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s03_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>build_local_volume_mask.py</code></span>
</div>
</div>

</div>

---

## Stage 4A — Euclid-South Lonely-Sky Pilot & Option E_core Calibration

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E013</span>
    <span class="claim_title">Blind 327.3 deg&sup2; Euclid-South lonely-sky <code>Option D</code> yield</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Running a 100%-lossless primary-key HEALPix order-3 Gaia DR4 scan (`source_id >> 53`,
18 tiles, 12.2× faster than RA/Dec box scans) plus Legacy Survey DR10.1 across
**`327.27 deg^2`** of `is_lonely_primary` $\cap$ Euclid DR1 MER-wide yields
**`1,805` Option D survivors at $G_{\mathrm{v3.5}} \le 21.5$** (`5.52 deg^-2`,
2.16× cleaner than the Stage 3 forecast of `11.92 deg^-2`) and **`103` bright
survivors at $G_{\mathrm{v3.5}} \le 20.0$** (`0.315 deg^-2`).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s04_lonely_search/s04a_pilot_gaia_legacy_summary.csv" title="records/s04_lonely_search/s04a_pilot_gaia_legacy_summary.csv">s04a_pilot_summary.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s04a_euclid_pilot_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s04a_euclid_pilot.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E014</span>
    <span class="claim_title">Euclid DR1 VIS ground-truth purity decomposition of <code>Option D</code></span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Cross-matching all `1,805` Option D pilot survivors to Euclid DR1 MER-wide and
`mer_morphology_wide_survey` (`1,702 / 1,805` matched = `94.3%`) calibrated
against `864` local pilot stars (`MUMAX_MINUS_MAG` 99th percentile `-2.676`;
7.56-yr Gaia→Euclid scatter `7.57 × 6.41 mas`) reveals that **`54.5%`** overall
(`984 / 1,805`) and **`68.9%`** at $G \le 20.0$ (`71 / 103`) are compact
background galaxies just below ground seeing, whereas bright unresolved
stars/QSOs are only **`1.0%`** (`1 / 103`) and `0 / 14` DESI DR1 matches are
stars or QSOs. Tightening Legacy `ls_shape_r <= 0.55"` rejects **`83.1%`** of
bright Euclid-resolved background galaxies at **`94.3%`** confirmed UCD retention.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s04_lonely_search/s04a_euclid_pilot_decomposition.csv" title="records/s04_lonely_search/s04a_euclid_pilot_decomposition.csv">s04a_decomposition.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>selector_euclid_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s04a_euclid_crossmatch.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E015</span>
    <span class="claim_title">Fornax-calibrated Euclid <code>Option E_core</code> (28.7&times; pilot purity gain)</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Benchmarking Euclid DR1 directly on **`65` spectroscopically confirmed Fornax
UCDs** (60 Gaia-extended) anchors **`Option E_core`**
(`MUMAX_MINUS_MAG <= -1.60`, `sersic_re <= 0.35"`, `G - I_E <= 1.45`,
`ellipticity <= 0.25`, `disp_sig <= 4.5`): it retains **`40 / 43` (`93.0%`)**
of Option E confirmed UCDs while rejecting **`14 / 14` (`100%`)** DESI
$z > 0.09$ background galaxies and cutting the `327.27 deg^2` pilot by **28.7×**
(`1,805 -> 63` total, `0.193 deg^-2`; and **`3`** bright $G \le 20.0$ compact
symmetric candidates, `0.0092 deg^-2`).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s04_lonely_search/s04a_fornax_ucd_euclid_benchmark.csv" title="records/s04_lonely_search/s04a_fornax_ucd_euclid_benchmark.csv">s04a_fornax_euclid.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s04_lonely_search/s04a_option_e_core_candidates_v1.csv" title="records/s04_lonely_search/s04a_option_e_core_candidates_v1.csv">s04a_opt_e_core.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>selector_euclid_v1.yaml</code></span>
</div>
</div>

</div>

---

## Stage 4B — Full 14,850 deg² Bright Search & Layer L4 Archival Vetoes

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E016</span>
    <span class="claim_title">All-sky 14,850.2 deg&sup2; bright (<em>G</em> &le; 20.0) sweep &amp; Layer L4 archival veto audit</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Scanning all `119 / 119` order-2 Gaia DR4 tiles (`source_id >> 55`) and `383 / 383`
order-3 Legacy Survey DR10.1 tiles across **`14,850.2 deg^2`** of `is_lonely_primary`
at $14.0 \le G_{\mathrm{v3.5}} \le 20.0$ yields **`5,134` exact `Option D` survivors**
(`0.346 deg^-2`; `4,593` strict; `2,045` `v2_compact`). Cross-matching against DESI DR1
confirms **`99.91%` QSO purity** (`1 / 1,075`) and **`98.2%` stellar purity**
(`19 / 1,075`), while the full Layer L4 stack (DESI DR1 `1,058`, SIMBAD `521`,
Euclid DR1 VIS `338`, SDSS DR18 `129`, SGA-2020 `57`) eliminates **`2,103 / 5,134`
(`41.0%`)**, leaving **`3,031` unvetoed bright candidates** (`1,394` `v2_compact`) and
exactly **`14` bright Euclid `Option E_core` ultra-compact candidates** across all
`1,182.0 deg^2` of Euclid DR1 (`0.0118 deg^-2`).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s04_lonely_search/s04b_l4_veto_breakdown.csv" title="records/s04_lonely_search/s04b_l4_veto_breakdown.csv">s04b_l4_vetoes.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s04_lonely_search/s04b_bright_l4_survivors.csv" title="records/s04_lonely_search/s04b_bright_l4_survivors.csv">s04b_survivors.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s04b_full_bright_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s04b_archival_vetoes.py</code></span>
</div>
</div>

</div>

---

## Stage 5 — Deep DR4 `EPOCH_ASTROMETRY`, Euclid-North Spec Audit & Space Density

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E017</span>
    <span class="claim_title">Gaia DR4 <code>EPOCH_ASTROMETRY</code> calibration &amp; 8 Euclid-South Gold targets (<em>e</em> &le; 0.18)</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Fitting AF1–AF9 along-scan DR4 `EPOCH_ASTROMETRY` transits with static scan-angle
harmonics ($M_2$) vs. combined 5-parameter motion ($M_3$) retains **`11 / 12` (`91.7%`)**
confirmed UCDs (`pm_m3 <= 0.63 mas/yr`, `harm2 <= 0.86 mas`) while rejecting **`12 / 12`
(`100.0%`)** matched DESI stars and DR4 NSS binaries. Tightening `Option E_core` to
`euclid_ellipticity <= 0.18` (zero loss on all `44 / 44` confirmed Fornax UCDs, max `0.167`)
cleanly removes elongated compact galaxies (`4875395468510753280` at `e = 0.202`,
`4714046706978779008` at `e = 0.192`), rejecting **`36 / 45` (`80.0%`)** bright Stage 4B
survivors and leaving **`8` visually verified Euclid-South Gold** + `1` Silver targets
led by `4812772302714535040` ($G = 19.75$, $R_e = 0.127''$, $e = 0.062$).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s05_verification/s05a_epoch_astrometry_calibration.csv" title="records/s05_verification/s05a_epoch_astrometry_calibration.csv">s05a_epoch_cal.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s05_verification/s05a_bright_lonely_shortlist.csv" title="records/s05_verification/s05a_bright_lonely_shortlist.csv">s05a_shortlist.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s05a_datalink_and_qa.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E018</span>
    <span class="claim_title">Exhaustive All-Euclid (1,428 deg&sup2;) <em>D</em> &lt; 18 Mpc bright space-density constraint</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Combining exact HEALPix order-8 lonely-sky areas (`14,850.2 deg^2` full primary;
`1,427.7 deg^2` All-Euclid strict = `1,113.2` South + `314.5` North) with empirical
bright recall (`80.0%` Option D $\times$ `93.2%` Fornax `Option E_core` $\times$ `91.7%`
`EPOCH_ASTROMETRY`) yields an exhaustive All-Euclid strict effective volume of
**`568.7 Mpc^3`** at $M_G = -11.5$ ($D < 18\,\mathrm{Mpc}$) and a pre-spectroscopy
Garwood 95% upper limit of **`n_lonely < 0.0342 Mpc^-3`** (`N = 12` Gold = `8` South +
`4` North; `< 5.27 × 10^-3 Mpc^-3` if spectroscopy confirms $N = 0$). Across the full
`14,850.2 deg^2` bright volume (**`6,348.1 Mpc^3`**), the 95% sensitivity floor reaches
**`< 4.72 × 10^-4 Mpc^-3`** (`3.1%` of local $M_* \ge 0.1\,M_{*,\mathrm{MW}}$ galaxies).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s05_verification/s05b_space_density_constraints.csv" title="records/s05_verification/s05b_space_density_constraints.csv">s05b_density.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>compute_s05b_space_density.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E019</span>
    <span class="claim_title">Euclid-North &times; DESI DR1 &times; SDSS DR18 spectroscopic audit (351.8 deg&sup2;, 4 Gold targets)</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Auditing the `351.8 deg^2` Northern Euclid DR1 lonely-sky cap (`296.0 deg^2` DESI DR1;
`97.7 deg^2` Euclid $\cap$ DESI $\cap$ SDSS triple overlap with `62.7%` spectroscopic
completeness) yields `2,877` bright Gaia L0–L2 passers (`2,600` Euclid MER matches,
`971` DESI/SDSS spectra, median galaxy $z = 0.090$). Tightened `Option E_core`
(`e <= 0.18`) cuts `2,877 -> 42` (`123×` reduction in the triple overlap: `864 -> 7`),
and applying Stage 2 Layer L1 (`phot_variable_flag != "VARIABLE"` + `classprob_dsc_combmod_quasar
< 0.50`, confirmed `15 / 15` by AllWISE `W1 - W2 > 0.50`) plus `EPOCH_ASTROMETRY` removes
`38 / 42` (`90.5%`), leaving **`4` visually verified Northern Gold** targets (`0.0127 deg^-2`,
passive `W1 - W2 = +0.01` to `+0.45`), led by `1708309536744574592` ($R_e = 0.114''$,
$e = 0.090$) and triple-overlap candidate `1437517823030654336`.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s05_verification/s05c_euclid_north_spec_audit_summary.csv" title="records/s05_verification/s05c_euclid_north_spec_audit_summary.csv">s05c_north_spec.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s05_verification/s05c_euclid_north_option_e_core_candidates.csv" title="records/s05_verification/s05c_euclid_north_option_e_core_candidates.csv">s05c_north_ecore.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s05c_euclid_north_spec_audit.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E020</span>
    <span class="claim_title">Joint 0.36&ndash;5.0 &mu;m Gaia DR4 XP + Euclid + deblended SPHEREx spectrophotometry &amp; target ranking</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Extracting `654` R7 SPHEREx DR1+QR3 (+ NEP Deep) cutouts across all `12` Gold + `1`
Silver targets and `2` spectroscopic controls via `spherex_psb` joint neighbor-deblended
ePSF forced photometry (`15–45` Euclid+Gaia neighbors, `SPHEREx(1.8 um)/Euclid H_E = 1.083`
median) alongside `17 / 17` `gaiaxpy 3.0.0`-calibrated Gaia DR4 `MEAN_SPECTRUM_XP` spectra
separates the Fornax UCD control (`z_NIR = 0.000`, `F(3.4)/F(1.5) = 0.44`) from the SDSS
$z = 0.104$ compact elliptical (`z_NIR = 0.165`, `F(3.4)/F(1.5) = 0.75`). Deblended SPHEREx
eliminates `3` T3 high-$z$ background galaxies (`1713086463794995584`, `1701979098547689216`,
`4880361962533978752`, `z_NIR = 0.19–0.45`), proves AllWISE blending on **`4812772302714535040`**
(`175 -> 31 uJy` at `3.4 um`, **`T1`**, `z_NIR = 0.020`, `STAR_K_EARLY`), and prioritizes
**`5` top targets** (`4812772302714535040` + `1437517823030654336`, `4743221079791371392`,
`4741697564696041984`, `1708309536744574592`) for 4–8 m spectroscopy.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s05_verification/s05d_gold_sed_and_spectroscopy_packet.csv" title="records/s05_verification/s05d_gold_sed_and_spectroscopy_packet.csv">s05d_spec_packet.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s05d_spherex_photometry.py</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>analyze_s05d_multiband_seds.py</code></span>
</div>
</div>

</div>

---

## Stage 6 — Photo-$z$ $P(z)$ Calibration, Dual-PSF Euclid VIS 2-D Modeling & $(M_V, R_e, z)$ Space

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E021</span>
    <span class="claim_title">Exact 102-ch SPHEREx LVF EAZY photo-<em>z</em> calibration &amp; Euclid DR1 PHZ/RGS failure modes at <em>z</em> &lt; 0.3</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Constructing `557` exact EAZY filter curves (`102` Gaussian SPHEREx DR1 LVF channels from
`dr1_spectral_channels_spx_cal-sch-v2-2026-229.fits` + SVO Euclid `VIS/Y/J/H` + DECam/PS1 +
unblended WISE) and benchmarking against `200` local `sdss48k` ($z = 0.03\text{–}0.06$), `9`
DESI/SDSS compact galaxies ($z = 0.063\text{–}0.292$), `8` Fornax UCDs, and `6` Milky Way K/M
stars shows: **(i)** SPHEREx-only `EAZY` on `sdss48k` achieves bias `-0.0002`,
**$\sigma_{\mathrm{NMAD}} = 0.0054$** (`0.0046` passive), `2.5%` outliers, and `70% / 91%`
empirical 68%/95% coverage ($\gamma = 1.00$); **(ii)** on faint `G ~ 19.3–20.0` compact galaxies,
`EAZY_102ch_flat` reaches **$\sigma_{\mathrm{NMAD}} = 0.0109$** (`0%` $>0.15$ outliers, `67% / 89%`
coverage), outperforming `no-SPHEREx` (`0.0223`), `15-bin` SPHEREx (`0.0349`), and `Euclid DR1 PHZ`
(`0.0524`, which also biases stars/UCDs to `z ~ 0.16–0.31`); **(iii)** enabling EAZY's $H$-band
luminosity prior doubles bias on Fornax UCDs (`+0.035 -> +0.062`); and **(iv)** Euclid DR1 `SPE`
grism redshifts fail catastrophically at $z < 0.3$ (misidentifying `39.4σ` Pa$\beta$ at $z = 0.104$
as $z = 1.155$ H$\alpha$ with `spe_z_prob = 0.9997`).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s06_photoz_structure/s06b_photoz_ablation_metrics.csv" title="records/s06_photoz_structure/s06b_photoz_ablation_metrics.csv">s06b_ablation.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>build_s06b_filter_curves.py</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s06b_eazy_photoz.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E022</span>
    <span class="claim_title">Calibrated full-SED <em>P</em>(<em>z</em>) &amp; BT-Settl star diagnostics for the 12 Gold + 1 Silver candidates</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Applying calibrated flat-prior `EAZY_102ch_flat` + `120` BT-Settl/PHOENIX stellar models across
all `12` bright Gold + `1` Silver lonely-sky candidates reveals **`0 / 13`** with a dominant local
posterior ($P(D < 30\,\mathrm{Mpc}) > 20\%$): **`1437517823030654336`** (`z = 0.137 ± 0.025`,
`P(<0.007) = 1.1%`, `P(<0.02) = 3.6%`) and **`4872386788083378048`** (`z = 0.086 ± 0.018`,
`P(<0.02) = 1.6%`) retain the highest low-$z$ tails, **`8–9`** compact ($R_e = 0.11''\text{–}0.29''$)
targets at $z = 0.086\text{–}0.26$ (`dchi2_star_minus_gal = +50 to +179`) emerge as strong low-$z$
compact-relic ("red nugget") candidates, and Stage 5D's **`4812772302714535040`** shows a steep
DECam `g - r = +0.86` break yielding `z = 0.356 ± 0.038` (`Euclid PHZ = 0.34`) with star-like
`dchi2_star_minus_gal = +9.3` (making Session 2's Euclid VIS 2-D PSF modeling decisive).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s06_photoz_structure/s06b_gold_calibrated_pz.csv" title="records/s06_photoz_structure/s06b_gold_calibrated_pz.csv">s06b_gold_pz.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s06b_eazy_photoz.py</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>make_s06_phase1_figures.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E023</span>
    <span class="claim_title">Dual-PSF Euclid DR1 VIS 2-D structural modeling, +7.5% PSF systematic &amp; 0.06&Prime; resolution floor</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Fitting all `36 / 36` master objects on full unmasked `51 × 51 px` (`5.1" × 5.1"`, masking only
bad MER `FLAG` bits `0..3`) Euclid DR1 VIS stamps with both official `GRID-PSF-VIS` (HTTP Range
reads) and in-tile empirical `STAR-PSF` stacks (`34 / 36` tiles) using `AstroPhot` (`PointSource`,
low-$n$ Sérsic $0.5 \le n \le 1.5$, free-$n$ Sérsic) plus `imcascade` 6-Gaussian MGE establishes:
**(i)** DR1 `GRID-PSF-VIS` is systematically narrower than real in-tile stars (**`0.1936"` vs.
`0.2081"` median FWHM**, `+7.5%` empirical widening); **(ii)** a `48`-trial synthetic injection
grid + `6 / 6` real Milky Way K/M stars (`100%` `Unresolved_StarLike`, `re_adopted = 0.028"–0.037"`,
`dBIC_mge = -4,654 to -11,837`) calibrate the VIS resolution floor at **$R_{e,\min} \approx
0.060''\text{–}0.065''$** (`< 1.5%` recovery bias for $0.08''\text{–}0.35''$); and **(iii)** all
**`13 / 13` bright Gold + Silver candidates are unmistakably resolved** (`dBIC_low_n = +27,626 to
+269,937`, `dBIC_mge = +54,027 to +350,111`), including **`4812772302714535040`** (`Re_adopted =
0.129"`, showing a compact `0.050"` MGE core surrounded by a `10×`-above-PSF halo to $r = 1.15''$).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s06_photoz_structure/s06c_euclid_vis_2d_summary.csv" title="records/s06_photoz_structure/s06c_euclid_vis_2d_summary.csv">s06c_vis_2d.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>fetch_s06c_euclid_vis_and_psfs.py</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s06c_2d_structure_fits.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E024</span>
    <span class="claim_title">Unified (<em>M</em><sub><em>V</em></sub>, <em>R</em><sub><em>e</em></sub> [pc], <em>z</em>) census: 0 / 13 local UCDs vs. 10 low-<em>z</em> compact-relic (&ldquo;red nugget&rdquo;) candidates</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Propagating calibrated `EAZY_102ch_flat` $P(z)$, dual-PSF VIS sizes $R_e'' \pm \sigma_{R_e}$, and
bandwidth-stretched rest-frame $M_V(z)$ into continuous $(M_V, R_e\,\mathrm{[pc]}, z)$ trajectories
recovers **`4 / 4`** clean bright Fornax UCD controls as `Prime_Local_UCD` ($M_V = -11.6$ to $-12.6$,
$R_e = 6\text{–}26\,\mathrm{pc}$ at $20\,\mathrm{Mpc}$) and **`6 / 6`** Milky Way stars as
`Unresolved_Star_or_PSF`, while revealing **`0 / 13`** bright Gold + Silver lonely-sky candidates
with a dominant local-UCD posterior (`max P_UCD = 0.92%` on `1437517823030654336`). Simultaneously,
**`10` resolved $z = 0.086\text{–}0.258$ targets (`9` Gold + `1` Silver)** fall squarely inside the
massive compact / relic galaxy ("red nugget") locus (`P_Relic = 86.0%–100.0%`, `P_ETG = 0.00%`) both
at $z_{\mathrm{med}}$ (**$M_V = -19.3$ to $-21.8$, $R_e = 363\text{–}1{,}039\,\mathrm{pc}$**) and at
the upper 95% redshift limit $z_{975} = 0.16\text{–}0.32$ (**$M_V = -20.6$ to $-22.4$, $R_e =
462\text{–}1{,}202\,\mathrm{pc}$**).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s06_photoz_structure/s06d_unified_ucd_and_relic_assessment.csv" title="records/s06_photoz_structure/s06d_unified_ucd_and_relic_assessment.csv">s06d_mag_size.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>analyze_s06d_mag_size_redshift.py</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>make_s06_phase2_figures.py</code></span>
</div>
</div>

</div>

---

## Stage 7 — All-Sky Extragalactic Lonely-UCD Census & Dual-Use Local Host Atlas

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E025</span>
    <span class="claim_title">Order-6 Gaia DR4 density/crowding/dust mask (26,970 deg&sup2;) &amp; dual-use <em>D</em> &le; 50 Mpc local host atlas (9,816 galaxies)</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Aggregating 100.00% of Gaia DR4 (`2,000,033,276` sources across all `192` order-2 tiles) onto
HEALPix order-6 (`49,152` pixels, `0.8393 deg^2`/px) with GaiaUnlimited empirical crowding `M10`,
SF11 `E(B-V) = 0.86 × SFD98`, and LMC/SMC/`147` Harris MW GC masks yields **`26,969.9 deg^2`**
(`65.4%` of sky) under `|b| >= 15 deg`, `Sigma_*(G <= 21.5) <= 30,000 deg^-2`, `E(B-V) <= 0.20`,
and `min(M10) >= 20.5` (`+4,207 deg^2` over `|b| >= 25 deg`). Combining LVG + Cosmicflows-4 +
HECATE v1.1 + Kourkchi &amp; Tully (2017) produces **`9,816` deduplicated hosts** (`D <= 50 Mpc`,
`log M* >= 8.5`; `91.6%` non-$z$ at `0–15 Mpc`, `75.2%` at `15–25 Mpc`, `14 / 14` benchmark hosts
verified). Locking PI-approved Option A (`D <= 40 Mpc, log M* >= 9.5, max(200 kpc, 1.0 R_vir)`,
`3,263` hosts) retains **`22,827.9 deg^2`** primary lonely sky (`4,141.9 deg^2` host-search zones),
with auxiliary flags `is_lonely_strict_1p5rvir` (`20,056.6 deg^2`) and `is_lonely_d50_m90` (`21,190.5 deg^2`).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07a_density_dust_mask_tradeoff.csv" title="records/s07_allsky_census/s07a_density_dust_mask_tradeoff.csv">s07a_mask.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07b_exclusion_tradeoff_matrix.csv" title="records/s07_allsky_census/s07b_exclusion_tradeoff_matrix.csv">s07b_tradeoff.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s07_mask_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>freeze_s07_locked_mask.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E026</span>
    <span class="claim_title">Independent vetting of non-Gaia UCD candidates &amp; Gaia DR4 proper-motion contamination audit in published lists</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Cross-matching `933` unique non-Gaia-selected UCD candidates (`Liu+2020/2015`, `Dumont+2022`,
`Fahrion+2019`, `Saifollahi+2021`, `Blakeslee+2008`, `Chiboucas+2011`; excluding Gaia-selected
`Voggel+2020`) to Gaia DR4 yields `369` unique matches disjoint from our `285` spectroscopic UCDs.
Gaia DR4 kinematics alone (`astro_zero_sig > 4.5` or DR4 NSS) veto **`200 / 369` (`54.2%`)** as
foreground Milky Way stars — specifically **`60.6%` (`160 / 264`)** of Gaia-matched `Dumont+2022`
Cen A candidates and **`92.7%` (`38 / 41`)** of `Saifollahi+2021` Fornax candidates, versus
**`0.0%` (`0 / 58`)** in `Liu+2020/2015` NGVS Virgo. Independent Legacy/Euclid/DESI vetting retains
**`127` faint UCD anchors** (`104` strictly zero-Voggel overlap; `58` at $G > 20.5$).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07c1_faint_ucd_anchor_summary.csv" title="records/s07_allsky_census/s07c1_faint_ucd_anchor_summary.csv">s07c1_anchor.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07c1_literature_pm_veto_audit.csv" title="records/s07_allsky_census/s07c1_literature_pm_veto_audit.csv">s07c1_pm_audit.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>build_s07c1_vet_faint_ucd_anchor.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E027</span>
    <span class="claim_title">Transparent multi-tier Gaia-only scorer (<code>v1.1</code>): <code>AUC = 0.971</code>, 0.0% star/QSO T1 leak &amp; +13&ndash;23&sigma; host controls</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Three auditable L2-regularized pairwise log-odds scorecards (`vs_Star`, `vs_QSO`, `vs_Galaxy`) with
magnitude-matched balanced weights, Gaia `BP - RP` color + `|bp_rp - 1.18|` old-SSP terms, analytic
zero-motion penalty (2p unpenalized), and zero missingness-bonus flags (`s07c_gaia_scorer_v1_1.json`,
`tau_tier1 = 2.346`, `tau_tier2 = 0.828`) achieve 5-fold out-of-fold **`AUC = 0.9712`** (`0.9569`
vs. galaxies), **`0.00%` DESI star leakage** (`0 / 1,496`), **`0.00%` Tier 1 DESI QSO leakage**,
and **`2.40%` Tier 1 / `6.40%` Tier 1+2 background-galaxy leakage** (vs. `45.73%` for Stage 2's
hard-cut Option C) at `60.7%` Tier 1 / `77.9%` Tier 1+2 confirmed-UCD recall (`71.2%` / `83.7%` on
vetted non-Gaia faint UCDs; **`76.9%` / `89.2%`** on `65` real Euclid Fornax UCDs). From Gaia DR4
alone, Tier 1 detects live host halos at **`+17.35σ` (`5.94×`, Cen A)**, **`+22.69σ` (`9.96×`, M104)**,
and **`+13.48σ` (`5.10×`, M60)**.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07c2_scorer_ablation_cv.csv" title="records/s07_allsky_census/s07c2_scorer_ablation_cv.csv">s07c2_cv.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07c2_feature_weights.csv" title="records/s07_allsky_census/s07c2_feature_weights.csv">s07c2_weights.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07c2_host_controls_gaia_only.csv" title="records/s07_allsky_census/s07c2_host_controls_gaia_only.csv">s07c2_hosts.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s07c_gaia_scorer_v1_1.json</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E028</span>
    <span class="claim_title">Phase 7D real-sky multi-survey audit across 1,809.5 deg&sup2; Euclid DR1 lonely sky (<em>G</em> &le; 21.5)</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Auditing `16,035` Gaia Tier 1+2 candidates across `1,809.5 deg^2` (`510,121` pre-candidates) against
Euclid DR1 (`14,268`), Legacy DR10.1 (`13,219`), DESI DR1 (`434`), SDSS DR18 (`53`), and SIMBAD
(`693`) confirms: **(i)** `29×` sky-density compression vs. Option C (`162.6 -> 5.60 deg^-2` Tier 1);
**(ii)** `96.6%` (`253 / 262`) of DESI-matched Tier 1 sources are compact $z \approx 0.196$ galaxies
(`1.9%` stars, `1.5%` QSOs); and **(iii)** Fornax-calibrated Euclid `Option E_core` purity is
**`2.1×–3.7×` richer** in Tier 1 than Tier 2 in every magnitude bin and climbs **`5.3×` monotonically
(`3.1% -> 16.3%`)** with $S_{\mathrm{UCD}}$.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07d_realsky_contamination_audit.csv" title="records/s07_allsky_census/s07d_realsky_contamination_audit.csv">s07d_audit.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07d_tier_yield_and_sky_density.csv" title="records/s07_allsky_census/s07d_tier_yield_and_sky_density.csv">s07d_yield.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s07d_euclid_verification_audit.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E029</span>
    <span class="claim_title">Full 22,828 deg&sup2; extragalactic lonely-sky DR4 sweep (<em>G</em> &le; 21.5) &amp; 5-survey cross-match (203,891 targets)</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Sweeping all `550 / 550` order-3 tiles (`47.7 min`, `6.49 GiB` total sandbox disk) yields
**`6,853,537`** pre-filter DR4 sources → **`163,390` `Tier_1_HighProb`** (`7.16 deg^-2`, flat across
$\Sigma_\star = 3\text{–}15 \times 10^3\,\mathrm{deg}^{-2}$) and **`523,227` `Tier_2_Possible`**.
Cross-matching all `203,891` targets (`100%` Tier 1 to $G \le 21.5$ + `100%` Tier 2 to $G \le 20.5$)
yields `155,238` Legacy DR10.1 (`98.8%` of covered), `14,719` Euclid DR1 (`89.7%`), `31,897` DESI DR1,
`844` SDSS DR18 (`30,480` spec. galaxies, median $z = 0.180$; `1,279` QSOs), and `15,007` SIMBAD
matches — isolating `1,113` Euclid `Option E` survivors, `10,609` bright ($G \le 20.5$) Legacy
old-SSP survivors, `836` uncovered ($G \le 20.0$) Gaia-only Tier 1 targets, and blind spectroscopic
recoveries of local ($z \le 0.01$) targets later visually vetted by the PI (`679711800459144832`
at $z = 0.0081$ near NGC 2592/2594—plausible host-group UCD, caught by `1.5 R_vir`;
`1401402203248950400` elongated red background galaxy with single-line H$\alpha$ mis-ID;
`3848557122627486848` elongated blue galaxy misclassified as K/G star by DESI).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07e_allsky_gaia_yield_summary.csv" title="records/s07_allsky_census/s07e_allsky_gaia_yield_summary.csv">s07e_yield.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07e_allsky_xmatch_summary.csv" title="records/s07_allsky_census/s07e_allsky_xmatch_summary.csv">s07e_xmatch.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07e_allsky_prime_candidates_v1_1.csv" title="records/s07_allsky_census/s07e_allsky_prime_candidates_v1_1.csv">s07e_prime.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s07e_allsky_xmatch.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E030</span>
    <span class="claim_title">Phase 7E QSO 1-D DESI spectral audit &amp; all-sky zero-loss <code>v1.2+</code> Gaia-only QSO veto</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Auditing all `1,280` spectroscopically confirmed QSOs (`1,266` DESI DR1 + `14` SDSS-only) in Phase 7E proves they are bona-fide broad-line QSOs (`100%` `ZWARN == 0`, median `DELTACHI2 = 10,270.1`; `10 / 10` inspected 3-arm DESI DR1 1-D spectra show multi-line broad QSO emission), split into **`89.5%` low-$z$ host-dominated Seyfert 1s** ($z \le 0.6$, median $z = 0.248$; `88.2%` extended in Legacy, `100%` extended in Euclid VIS with median $R_e = 1.07''$, `93.0%` $W1-W2 > 0.50$) and `10.5%` faint $z > 0.6$ PSF QSOs. Deploying the zero-loss Gaia-only **`v1.2+` QSO veto** (`best_class=='AGN' OR vari_agn OR DSC_q >= 0.80 OR (z_qsoc > 0.6 & flux_excess_delta < 0.8)`) cuts `57.4%` of surviving spec-QSOs (`74.5%` Tier 2, `21.9%` Tier 1) with **`0.00%` (`0 / 104`)** vetted faint UCD loss (`1.75%` confirmed UCDs) and removes **`5,753`** QSO contaminants across all `203,891` Phase 7E all-sky targets (`11.54%` of Tier 2; `743` in uncovered Gaia-only sky).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07e_qso_veto_ablation.csv" title="records/s07_allsky_census/s07e_qso_veto_ablation.csv">s07e_qso_veto.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07e_allsky_qso_veto_v1_2_impact.csv" title="records/s07_allsky_census/s07e_allsky_qso_veto_v1_2_impact.csv">s07e_v1_2_impact.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s07c_gaia_scorer_v1_2.json</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>apply_s07e_qso_veto_v1_2.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E031</span>
    <span class="claim_title">Phase 7F faint Euclid DR1 + 102-ch SPHEREx verification of 267 strict <em>E</em><sub>core</sub> lonely candidates</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Screening all **`267`** `v1.2+` Tier 1 strict-$1.5\,R_{\mathrm{vir}}$ Euclid `Option E_core` lonely candidates (Optical + Euclid VIS/Y/J/H + unWISE flat-prior EAZY + PHOENIX) isolated `16` brand-new non-stellar $z_{\mathrm{MAP}} \le 0.05$ finalists (`0 / 16` with any bright/local SIMBAD galaxy within `15'`). Euclid DR1 `0.1"` VIS 2-D `AstroPhot` + `imcascade` MGE modeling and visual inspection eliminated `3` resolved close binary stars (`q = 0.00`) and `4` elongated/extended galaxies, leaving `9` clean round spheroids vetted with deblended **102-channel SPHEREx DR1 forced spectrophotometry** (`EAZY_102ch_flat`). Six moved to compact $z \approx 0.04\text{–}0.44$ galaxies, leaving **three premier faint ($G = 21.2\text{–}21.5$) lonely local-UCD finalists** crossing the Fornax UCD $(M_V, R_e)$ locus. Full-depth Option B SPHEREx extraction (`363–438` usable `D1–D6` exposures per target, with **NIR-complete `H > 5 µJy` Euclid deblending neighbors** eliminating a red `8.7"` blend on `#1`) lifted `D1–D4` stacked S/N to **`9–18σ`** and confirmed all three: **`4732041378702823680`** ($G = 21.20$, `Re = 0.073"`, `q = 0.83`, 7-yr Gaia–Euclid displacement **`0.99 mas`**, `438` exp, `z_MAP = 0.000`, `z_med = 0.030`, `P(z < 0.02) = 36.4%`, `Δχ²_star = +98.9`, **`P_UCD = 27.9%`**), **`4833772420751989760`** (`1.59 mas`, `Re = 0.105"`, `q = 0.93`, `363` exp, `z_MAP = 0.024`, `P(z < 0.02) = 28.5%`, **`P_UCD = 23.7%`**), and **`5066960493199232640`** (`Re = 0.200"`, `q = 0.88`, `385` exp, `z_MAP = 0.006`, `P(z < 0.02) = 38.0%`, **`P_UCD = 34.3%`**).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07f_1_euclid_ecore_267_screen.csv" title="records/s07_allsky_census/s07f_1_euclid_ecore_267_screen.csv">s07f_screen_267.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07f_finalists_16_unified_assessment.csv" title="records/s07_allsky_census/s07f_finalists_16_unified_assessment.csv">s07f_finalists_16.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s07_allsky_census/s07f_top3_fulldepth_spherex_comparison.csv" title="records/s07_allsky_census/s07f_top3_fulldepth_spherex_comparison.csv">s07f_top3_fulldepth.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s07f_3b_top3_fulldepth_eazy_and_fig09.py</code></span>
</div>
</div>

</div>

---

## Stage 8 — Next-Tier Euclid + NIR-SPHEREx Expansion & Faint ($G \le 21.5$) Space Density

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E032</span>
    <span class="claim_title">Stage 8A exhaustive Tier 2 + next-tier Euclid VIS &amp; NIR-deblended SPHEREx expansion (+2 premier finalists)</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Completing broadband flat-prior EAZY + PHOENIX screening of all **`45`** strict `Option E_core` + $1.5\,R_{\mathrm{vir}}$ + `v1.2+` `Tier_2_Possible` candidates (`22` exhaustive $G \le 20.5$, `0` local-Universe; `23` faint $20.5 < G \le 21.5$ from the `9.0%` audit subsample, `5` local-Universe) alongside the `17` unverified `Tier_1_HighProb` next-tier candidates yields `22` Euclid DR1 `0.1"` VIS 2-D modeled targets (`0 / 22` with any SIMBAD bright/local galaxy within `15'`). Visual + 2-D triage eliminates `1` close binary (`q = 0.00`), `2` unresolved stars ($R_e \le 0.045''$), `2` elongated background galaxies ($q \le 0.52$), and `4` low-$P_{.02}$ objects. Extracting `96`-exposure `D1–D4` **NIR-complete deblended SPHEREx** (`flux_h_templfit > 5 µJy OR flux_detection_total > 5 µJy`) spectra for all `13` VIS-clean round finalists yields **`0 / 45`** Tier 2 survivors (`P_UCD <= 2.4%`) and discovers **two brand-new exhaustive `Tier_1_HighProb` premier faint lonely local-UCD finalists** (bringing the Euclid DR1 total to **`5`**, plus `1` marginal `P_UCD = 14.4%` candidate `4769753802901368192`): **`4759825109824003456`** (Euclid-South, $G = 20.82$, $R_e = 0.184''$, $q = 1.00$, `4.1 mas` static, `89` exp, $z_{\mathrm{MAP}} = 0.018$, $z_{\mathrm{med}} = 0.025$, $P(z < 0.02) = 39.4\%$, $\Delta\chi^2_{\mathrm{star}} = +69.9$, **$P_{\mathrm{UCD}} = 22.4\%$**) and **`1683445657534510592`** (**Euclid-North**, $G = 20.86$, $R_e = 0.146''$, $q = 0.75$, `9.0 mas` static, `96` exp, $z_{\mathrm{MAP}} = 0.000$, $P(z < 0.02) = 27.7\%$, $\Delta\chi^2_{\mathrm{star}} = +51.1$, **$P_{\mathrm{UCD}} = 22.5\%$**).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s08_faint_census/s08a_1_tier2_broadband_eazy_screen.csv" title="records/s08_faint_census/s08a_1_tier2_broadband_eazy_screen.csv">s08a_tier2_45.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s08_faint_census/s08a_expanded_euclid_spherex_assessment.csv" title="records/s08_faint_census/s08a_expanded_euclid_spherex_assessment.csv">s08a_expanded_22.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s08a_3b_102ch_eazy_and_fig02.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E033</span>
    <span class="claim_title">Stage 8B faint (<em>G</em> &le; 21.5, <em>D</em> &le; 30 Mpc) lonely-UCD volume space-density constraint across 1,670.2 deg&sup2; Euclid DR1</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Folding exact order-6 strict $1.5\,R_{\mathrm{vir}}$ Euclid DR1 areas (`1,326.1 deg²` South + `344.1 deg²` North = `1,670.2 deg²`), empirical Gaia `v1.2+` completeness (`90.5%–93.8%` exhaustive Tier 1+2 for $G \le 20.5$; `83.7% -> 66.3% -> 43.5%` exhaustive Tier 1 for $20.5 < G \le 21.5$ across `435` confirmed + vetted faint UCDs), and conservative measured downstream efficiencies (`47.7%` South / `66.6%` North including MER match `89.3%`, `Option E_core` `93.2%`, Legacy SSP `71.6%` in South, and EAZY+VIS `80.0%`) expands conservative $V_{\mathrm{eff}}(M_G)$ by **`4.3×–4.6×`** over Stage 5B ($1,907.9\,\mathrm{Mpc}^3$ at M60-UCD1 $M_G = -11.28$; $459.8\,\mathrm{Mpc}^3$ at $M_G = -10.0$; $230.4\,\mathrm{Mpc}^3$ at $M_G = -9.5$). With **`N = 5`** exhaustive verified premier finalists ($\sum P_{\mathrm{UCD}} = 1.31$), the conservative 95% Garwood Poisson upper limit at $M_G = -11.28$ tightens `7.0×` over Stage 5B to **`< 5.51 × 10⁻³ Mpc⁻³`** (`2.8×` below local $M_* \ge 0.1\,M_{*,\mathrm{MW}}$ galaxies at `1.53 × 10⁻² Mpc⁻³`), with $P_{\mathrm{UCD}}$-weighted expected density **`6.86 × 10⁻⁴ Mpc⁻³`** and $N = 0$ spectroscopic confirmation floor **`< 1.57 × 10⁻³ Mpc⁻³`** (`< 1.49 × 10⁻⁴ Mpc⁻³` across `20,057 deg²` all-sky).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s08_faint_census/s08b_faint_space_density_constraints.csv" title="records/s08_faint_census/s08b_faint_space_density_constraints.csv">s08b_faint_density.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s08_faint_census/s08b_completeness_and_efficiency_budget.csv" title="records/s08_faint_census/s08b_completeness_and_efficiency_budget.csv">s08b_eff_budget.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>compute_s08b_faint_space_density.py</code></span>
</div>
</div>

</div>

---

## Stage 9 — Lonely M32-Like Compact Elliptical (`cE`) Discovery Census ($z \le 0.035$)

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E034</span>
    <span class="claim_title">Phase 9A unified 42,925-host 3-D isolation engine &amp; 443-object published cE benchmark</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Cleaned `5` egregious HECATE dwarf $M_*$ outliers from the Stage 7B host atlas and merged it with the all-sky 2MASS Redshift Survey (`2MRS`, `44,599` galaxies) to build a **`42,925`-host unified 3-D host catalog** (`37,884` 2MRS + `5,041` Stage 7B, $z \le 0.065$). Assembled **`443` published confirmed `cE`s** (`203` Kim+20, `195` Chilingarian+15, `45` Norris+14 AIMSS), confirmed **`0 / 443`** fall inside Euclid DR1 MER (**100% virgin discovery sky**), and verified our 3-D host-isolation engine (`src/bubbletea_dr4/isolation_3d.py`) directly against Chilingarian+15 `dproj` (`4/4` isolated $z \le 0.035$ benchmarks recovered cleanly along the 1:1 relation from `15–1,500 kpc`).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s09_lonely_ce/s09a_hecate_outliers_cleaned.csv" title="records/s09_lonely_ce/s09a_hecate_outliers_cleaned.csv">s09a_hecate_clean.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s09_lonely_ce/s09a_ce_benchmark_calibration_summary.csv" title="records/s09_lonely_ce/s09a_ce_benchmark_calibration_summary.csv">s09a_ce_bench.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>build_s09a_ce_benchmark_and_host_catalog.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E035</span>
    <span class="claim_title">Phase 9B (Track 1) all-sky DESI DR1 spectroscopic confirmation of 6 brand-new lonely cEs (22,828 deg&sup2;)</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Auditing all `18` 2MRS+Stage7B-isolated spec-confirmed $z \le 0.035$ `cE`-box galaxies from Stage 7E with `18/18` 3-arm 1-D DESI DR1 coadded spectra, Legacy DR10 `30"` and `2'` imaging, and second-pass DESI DR1 + SDSS DR18 massive-host ($M_r \le -19.5$) neighbor checks separated `9` star-forming BCD/H II galaxies, `2` DESI massive-host satellites, and `1` dwarf-group `cE`, confirming **6 brand-new Tier A strictly isolated lonely `cE` discoveries** (`0 / 6` in published catalogs): **`3` Passive Lonely `cE`s** (`1743196933318745856` true void at `4,047 kpc`, `2441731380708994944` at `986 kpc`, `732003542684248832` at `630 kpc`; $D_n4000 = 1.41\text{–}1.58$, $\mathrm{EW}(\mathrm{H}\alpha) = -2.39\text{ to }-1.08\,\text{\AA}$) and **`3` Post-Starburst Lonely `cE`s** (`3660749030386385792` quenched `K+A` at `1,845 kpc` with $\mathrm{EW}(\mathrm{H}\delta) = +3.97\,\text{\AA}$ and $\mathrm{EW}(\mathrm{H}\alpha) = -1.44\,\text{\AA}$, `4603686732036177152` true void at `1,531 kpc` with $\mathrm{EW}(\mathrm{H}\delta) = +4.62\,\text{\AA}$, and `1885766624659825408` at `1,012 kpc`).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s09_lonely_ce/s09b_track1_spec_lonely_ces.csv" title="records/s09_lonely_ce/s09b_track1_spec_lonely_ces.csv">s09b_track1_18.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s09_lonely_ce/s09_final_lonely_ce_catalog.csv" title="records/s09_lonely_ce/s09_final_lonely_ce_catalog.csv">s09_final_ce_11.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s09b_track1_spec_audit.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E036</span>
    <span class="claim_title">Phase 9C–9D (Track 2 Flagship) complete Euclid DR1 MER + 0.1&quot; VIS + 102-ch SPHEREx lonely cE census (1,809.5 deg&sup2;)</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Sweeping `dr1.mer_catalogue_wide_survey` directly across all `1,809.5 deg²` of Euclid DR1 lonely sky (`112/112` cells, $I_E \le 19.5$) yielded `261,918` raw objects (`31,159` unsaturated after bit-256 bright-star removal → `7,124` Gaia DR4 star/QSO-vetoed → `1,521` `dr1.mer_morphology` compact spheroids screened with flat-prior broadband EAZY + PHOENIX → `38` $z \le 0.035$ shortlist candidates, including `10` Euclid-only diffuse-core sources missed by Gaia DR4). Dual-window 3-D isolation retained `37 / 38` (`35` Tier A $\ge 500\,\mathrm{kpc}$); `10.1" × 10.1"` `0.1"` Euclid VIS 2-D `AstroPhot` + `imcascade` MGE modeling and visual auditing selected **`20` ultra-smooth early-type spheroids** (`0 / 20` with archival redshifts). Extracting `64`-exposure (`D1–D4`, `0.75–3.82 µm`) **NIR-complete deblended SPHEREx spectrophotometry** (`S/N = 12–73σ`) and fitting calibrated `EAZY_102ch_flat` + PHOENIX discovered **5 brand-new Tier A lonely `cE`s** (`4` Gold: `4794416780722656256` with $P_{\mathrm{cE}} = 70.0\%$, $M_V = -16.41$, $R_e = 414\,\mathrm{pc}$, $R_{\mathrm{host}} = 4,104\,\mathrm{kpc}$; `2266719190042518528` North with $P_{\mathrm{cE}} = 43.8\%$; `4864771196888575744` Passive with $P_{\mathrm{cE}} = 39.9\%$, $n = 4.49$, $\log M_* = 9.33$; `4966044395425375616` Passive cE/UCD-bridge with $P(z \le 0.035) = 90.4\%$, $P_{\mathrm{cE}} = 37.8\%$, $M_V = -14.10$, $R_e = 94\,\mathrm{pc}$, $R_{\mathrm{host}} > 10\,\mathrm{Mpc}$; plus `1` Euclid-only Silver `EUC_-790938681259795263` with $P_{\mathrm{cE}} = 26.7\%$, $P_{\mathrm{cE,\mathrm{all-}z}} = 75.8\%$), bringing the Stage 9 total to **11 brand-new lonely `cE` discoveries**.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s09_lonely_ce/s09c_2_eazy_screen_summary.csv" title="records/s09_lonely_ce/s09c_2_eazy_screen_summary.csv">s09c_2_funnel.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s09_lonely_ce/s09d_2_track2_102ch_eazy_assessment.csv" title="records/s09_lonely_ce/s09d_2_track2_102ch_eazy_assessment.csv">s09d_track2_20.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s09_lonely_ce/s09_final_lonely_ce_catalog.csv" title="records/s09_lonely_ce/s09_final_lonely_ce_catalog.csv">s09_final_ce_11.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>run_s09d_2_final_ce_catalog_and_figs.py</code></span>
</div>
</div>

</div>

---

## Stage 10 — Lonely M32-Like `cE` Volume Space Density & End-to-End Completeness ($z \le 0.035$)

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E037</span>
    <span class="claim_title">Exact Order-9/Order-8 sky areas, 3-D lonely volume filling fraction &amp; 2MRS completeness sensitivity</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Intersecting the official Order-9 Euclid DR1 MER-wide MOC (`2,095.45 deg²`) with our locked Stage 7B mask yields `1,672.87 deg²` strict `1.5 R_vir` (`1,328.33` S + `344.54` N) and `1,811.22 deg²` primary (`1.0 R_vir`), while Order-8 empirical VIS+NISP swept source occupancy in `s09c_1` measures **`1,605.20 deg²`** strict (`1,738.81 deg²` primary; `~3.2%` VIS-only / NISP-masked difference). Intersecting the exact Order-9 DESI DR1 `BRIGHT` tile MOC (`10,376.15 deg²` from `tiles-iron.csv`, $r = 1.627^\circ$) yields **`8,869.34 deg²`** in `is_lonely_primary` (`7,679.71 deg²` strict; `193.40 deg²` joint Euclid $\times$ DESI strict overlap). Vectorized Monte Carlo evaluation (`15,000` points $\times$ `18` shells in $z \in [0.002, 0.035]$) against `42,053` massive hosts ($\log M_* \ge 9.7$) measures volume-weighted **$\langle f_{\mathrm{lonely,3D}}\rangle = 0.8919$** (Track 2 Tier A, $|\Delta v| \le 4{,}500\,\mathrm{km\,s}^{-1}$) and **`0.9576`** (Track 1 Tier A, $|\Delta v| \le 1{,}000\,\mathrm{km\,s}^{-1}$). Benchmarking 2MRS $K_s \le 11.75$ completeness against `1,594` DESI DR1 $\log M_* \ge 9.7$ hosts across a clean `~1,130 deg²` NGC patch shifts $\langle f_{\mathrm{lonely,3D}}\rangle$ by only **`-3.9%`** ($|\Delta v| \le 4{,}500$) and **`-0.95%`** ($|\Delta v| \le 1{,}000$).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s10_ce_space_density/s10a_exact_sky_areas.csv" title="records/s10_ce_space_density/s10a_exact_sky_areas.csv">s10a_areas.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s10_ce_space_density/s10b_lonely_3d_volume_fraction.csv" title="records/s10_ce_space_density/s10b_lonely_3d_volume_fraction.csv">s10b_f3d.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s10_ce_space_density/s10b_2mrs_completeness_sensitivity.csv" title="records/s10_ce_space_density/s10b_2mrs_completeness_sensitivity.csv">s10b_2mrs.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>compute_s10a_exact_areas_and_3d_volume.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E038</span>
    <span class="claim_title">Track 2 end-to-end Euclid DR1 + 102-ch SPHEREx completeness on real high-<em>n</em> cEs &amp; 480 non-emission mocks</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Cross-matching `4,073` DESI DR1 $z \le 0.045$ galaxies inside the Euclid DR1 MOC to Euclid MER+PHZ+Morphology+Gaia (`1,440` matches, zero pre-cuts) separates `76` diffuse exponential dwarfs ($n < 2$) from **`17` resolved high-$n$ M32-like `cE`s** ($n_{\mathrm{VIS}} \ge 2.0$, $M_{I_E} \le -15.5$, $R_e \le 650\,\mathrm{pc}$): empirical pass rates are `100%` for `flag_vis & 256`, `spurious_flag`, `semimajor_axis`, `Y_E - H_E`, `VIS Sersic + C13`, and synthetic VIS 2-D smooth modeling (`10/10`, median $R_e$ ratio `0.964`), `94.1%` Gaia veto, `88.2%` ellipticity, **`70.6%` `mumax_minus_mag`** (`100%` for $R_e \le 0.85''$, `16.7%` for $R_e > 0.85''$), and **`47.1%` Euclid `PHZ` gate** (`46.2%` at $18.0 < I_E \le 19.5$). Forward-modeling `480` pure non-emission synthetic `cE` SEDs (`Quenched_PSB`, `Passive_Mid`, `Passive_Old`) through the exact Stage 9 broadband (`gamma = 0.65`) $\to$ 102-ch SPHEREx (`gamma = 1.0`) pipelines measures `EAZY -> SPHEREx` Gold+Silver recovery of `18.8%–36.9%` at $R_e = 120\,\mathrm{pc}$, `8.8%–25.6%` at $250\,\mathrm{pc}$, and `2.5%–13.8%` at $420\,\mathrm{pc}$, pinpointing `s09c_2`'s broadband `re_pc_est(z_med) <= 900 pc` gate as the primary completeness bottleneck for extended old passive `cE`s.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s10_ce_space_density/s10c_track2_cut_by_cut_completeness.csv" title="records/s10_ce_space_density/s10c_track2_cut_by_cut_completeness.csv">s10c_t2_cuts.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s10_ce_space_density/s10c_track2_eazy_vis_mock_grid.csv" title="records/s10_ce_space_density/s10c_track2_eazy_vis_mock_grid.csv">s10c_t2_mocks.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>calibrate_s10c_track2_completeness.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E039</span>
    <span class="claim_title">Track 1 empirical Gaia DR4 <code>v1.2+</code> &times; DESI DR1 compact-galaxy completeness on 443 published cEs</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Cross-matching all `443` published confirmed `cE`s against the exact Order-9 DESI DR1 `BRIGHT` tile MOC (`348 / 443` covered; `72` at $z \le 0.035, r \le 19.5$; `314` across all $z$ with $r \le 19.5$), `desi_dr1_zcat`, and `gaia_dr4_all_source` directly quantifies Track 1's dual selection filter: Gaia DR4 detects **`83.3%`** (`60/72`) at $z \le 0.035$ (`84.1%` all $z$), but Gaia's `~0.6"` window offset ($G - r = +2.1$ to $+4.0\,\mathrm{mag}$) limits Stage 7E `v1.2+` Tier 1+2 recall to **`27.8%`** (`20/72` at $z \le 0.035$; `34.7%` all $z$; `46.0%` in $r = 17.3\text{–}18.0$). Inside DESI DR1 `BRIGHT`, `47.2%` (`34/72` at $z \le 0.035$; `42.4%` all $z$) receive primary DESI `GALAXY` spectra, yielding an empirical joint Track 1 completeness of **`9.72%`** at $z \le 0.035$ (`16.56%` all $z$; **`19.34%`** across $r = 16.5\text{–}18.0$).

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s10_ce_space_density/s10c_track1_completeness_summary.csv" title="records/s10_ce_space_density/s10c_track1_completeness_summary.csv">s10c_t1_summary.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s10_ce_space_density/s10c_track1_completeness_bins.csv" title="records/s10_ce_space_density/s10c_track1_completeness_bins.csv">s10c_t1_bins.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>calibrate_s10c_track1_completeness.py</code></span>
</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">E040</span>
    <span class="claim_title">Completeness-corrected lonely M32-like cE space density (<em>z</em> &le; 0.035) &amp; Track 1 / Track 2 concordance</span>
  </div>
  <span class="claim_status">Verified</span>
</div>
<div class="claim_body">

Integrating exact areas, 3-D volume filling fractions, and empirical completeness across $z \in [0.002, 0.035]$ yields a Track 2 Full Stage 9 `cE`-box ($-19.5 \le M_V \le -14.0$, $80 \le R_e \le 650\,\mathrm{pc}$) Posterior-probability-weighted space density of **`1.43 × 10⁻⁴ Mpc⁻³`** (`95% CI: [0.08, 4.86] × 10⁻⁴`; $\sum P_{\mathrm{cE}} = 2.182$, $V_{\mathrm{eff,post}} = 15{,}230\,\mathrm{Mpc}^3$), in **`5%`** agreement with Gold+Silver Poisson (`N = 5`: **`1.36 × 10⁻⁴`**, `[0.44, 3.17] × 10⁻⁴`) and Gold-only Poisson (`N = 4`: **`1.43 × 10⁻⁴`**, `[0.39, 3.67] × 10⁻⁴`) — representing **`0.58%`** of all Baldry et al. (2012) GAMA field galaxies in $10^{8.0\text{–}9.5}\,M_\odot$ (`2.46 × 10⁻² Mpc⁻³`). In the strict Luminous Passive+PSB sub-box ($M_V \le -15.5, g-r \ge 0.35$, `N = 2` Gold, $\sum P = 1.099$), $\Phi_{\mathrm{lonely,cE}} = 7.12 \times 10^{-5}\,\mathrm{Mpc}^{-3}$ Posterior-weighted (`5.56 × 10⁻⁵` Poisson; **`0.29%`** of field galaxies). At $M_V \le -17.0$, completely disjoint Track 1 (`N = 6` in `8,869.3 deg²`, raw floor `> 2.11 × 10⁻⁶ Mpc⁻³`) gives **`2.17 × 10⁻⁵ Mpc⁻³`** (`[0.80, 4.73] × 10⁻⁵`, $z \le 0.035$ recall; `1.09 × 10⁻⁵` $r$-bin recall), agreeing within **`0.83×–1.65×`** with Track 2 (`1.80 × 10⁻⁵` Posterior-weighted, `2.83 × 10⁻⁵` Poisson). Sensitivity checks show area/isolation/2MRS variations are `<= 12%`, while $R_e$-prior and age-mix variations define a transparent `±0.23 dex` systematic envelope.

</div>
<div class="claim_meta">
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s10_ce_space_density/s10d_lonely_ce_space_density_summary.csv" title="records/s10_ce_space_density/s10d_lonely_ce_space_density_summary.csv">s10d_density.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s10_ce_space_density/s10d_space_density_sensitivity_matrix.csv" title="records/s10_ce_space_density/s10d_space_density_sensitivity_matrix.csv">s10d_sensitivity.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Record</span> <a class="record_badge" href="../records/s10_ce_space_density/s10d_literature_benchmarks.csv" title="records/s10_ce_space_density/s10d_literature_benchmarks.csv">s10d_lit_bench.csv</a></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Config</span> <code>s10_space_density_v1.yaml</code></span>
  <span class="claim_meta_item"><span class="claim_meta_label">Script</span> <code>compute_s10d_lonely_ce_space_density.py</code></span>
</div>
</div>

</div>
