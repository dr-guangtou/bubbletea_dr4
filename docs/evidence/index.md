# Evidence & Claims Ledger

Traceable registry linking every verified quantitative finding in
`bubbletea_dr4` directly to its committed record table (`records/`), external
SHA-256 artifact (`~/data/gaia/storage/manifests/provenance.csv`), locked YAML
run config, and integrity stress-test status. Hover over any record badge to
view its full repository path, or click to inspect the CSV.

## Stage 0 — Infrastructure & Live DR4 Access Baseline

| Claim ID | Quantitative finding | Record | Config & script | Status |
| --- | --- | --- | --- | --- |
| `E000` | Live 2026-12-07 backend verification confirms LSDB HATS `gaia_dr4` (2.00B rows, 123 cols), `gaia_dr4_all_source` (2.79B pre-merged rows, 230 cols incl. `sea_env_flag`), and `legacysurvey_dr10.1` (2.83B rows, 60.7% sky, 227 cols incl. forced unWISE), plus authenticated ESA DR4 TAP (`HTTP 200`); M60-UCD1 (`3927659910436411136`, $G = 18.15$) measures `astrometric_gof_al = 27.62`, `astrometric_excess_noise = 2.25 mas`, and `ipd_frac_high_gof = 0` | <a class="record_badge" href="../records/s00_setup/stage0_backend_smoke_check.csv" title="records/s00_setup/stage0_backend_smoke_check.csv">stage0_smoke.csv</a> | `scripts/core/smoke_test_access.py` | Verified |

## Stage 1 — Gaia DR4 + Legacy DR10.1 Reference Benchmark

| Claim ID | Quantitative finding | Record | Config & script | Status |
| --- | --- | --- | --- | --- |
| `E001` | Strict spectroscopic label hygiene yields 663 clean confirmed UCDs (4 BT-038 promoted; 13 Voggel candidates, 258 Voggel stars/rejects, and 4 Gaia conflicts removed), matching 346 Gaia DR4 rows / 291 unique `source_id`s / **285 unique high-precision DR4 UCDs** ($\le 1.0''$; 54 duplicate Virgo pairs removed) with 88.4% six-parameter astrometry | <a class="record_badge" href="../records/s01_benchmark/s01_confirmed_ucd_dr4_summary.csv" title="records/s01_benchmark/s01_confirmed_ucd_dr4_summary.csv">s01_ucd_summary.csv</a> | `s01_v1.yaml` / `build_confirmed_ucd_dr4.py` | Verified |
| `E002` | Empirical Gaia DR4 stellar photometric flux-excess locus calibrated across 49,990 clean $\lvert b \rvert > 30^\circ$ stars spans median $(F_{\mathrm{BP}} + F_{\mathrm{RP}}) / F_G = 1.188$ to $1.673$ (cubic RMS `0.0125`); confirmed UCDs sit at median $\Delta E^* = +1.624$ ($+82.83\sigma$), cleanly above stars ($-0.0003$), NSS ($+0.0002$), and QSOs ($+0.060$) and below compact $z > 0.01$ galaxies ($+7.283$) | <a class="record_badge" href="../records/s01_benchmark/s01_dr4_stellar_flux_excess_locus.csv" title="records/s01_benchmark/s01_dr4_stellar_flux_excess_locus.csv">s01_locus.csv</a> | `s01_v1.yaml` / `build_controls_and_locus.py` | Verified |
| `E003` | Gaia DR4 Non-Single Star (`is_nss_any`) flags **0 / 285 (0.0%)** unique confirmed UCDs while flagging 99.7% of the DR4 NSS cohort and 2.5% of DESI stars — providing a zero-loss binary-star veto | <a class="record_badge" href="../records/s01_benchmark/s01_cohort_feature_summary.csv" title="records/s01_benchmark/s01_cohort_feature_summary.csv">s01_cohorts.csv</a> | `s01_v1.yaml` / `build_controls_and_locus.py` | Verified |
| `E004` | New Gaia DR4 SEAPipe `sea_power_ratio` achieves single-feature ROC AUC **0.9887** (vs. DESI stars), **0.9944** (vs. DR4 NSS), **0.9632** (vs. DESI QSOs), and **0.7911** (lower than compact $z>0.01$ galaxies; 65.3% UCD coverage), while DR4 `spurious_signal.phot_g_corr_exf` separates UCDs from compact galaxies with AUC **0.8120** (90.9% UCD coverage) | <a class="record_badge" href="../records/s01_benchmark/s01_dr4_feature_separation.csv" title="records/s01_benchmark/s01_dr4_feature_separation.csv">s01_feature_auc.csv</a> | `s01_v1.yaml` / `analyze_s01_dr4_physics.py` | Verified |
| `E005` | Legacy Survey DR10.1 + forced unWISE $(z - W1)_0$ separates confirmed UCDs (median $-0.906$) from DESI QSOs (AUC **0.9845**) and compact $z>0.01$ galaxies (AUC **0.9445**), while $(g - z)_0$ achieves AUC **0.8979** against compact galaxies; `ipd_frac_high_gof > 0` triggers only 25.1% of UCDs and must not be a hard cut | <a class="record_badge" href="../records/s01_benchmark/s01_dr4_feature_separation.csv" title="records/s01_benchmark/s01_dr4_feature_separation.csv">s01_feature_auc.csv</a> | `s01_v1.yaml` / `analyze_s01_dr4_physics.py` | Verified |

Stage 2–5 quantitative findings (`E006`+) will be appended here as each stage
clears the {doc}`../integrity_checklist` gate.
