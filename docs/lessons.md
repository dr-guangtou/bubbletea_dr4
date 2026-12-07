# Lessons Learned — BubbleTea DR4

Append-only log of scientific, data-access, and engineering lessons.

## 2026-12-07: Gaia DR4 breaks DR3 UCD selectors and unlocks new hardware indicators
**Lesson:** DR3 UCD selectors cannot be reused in Gaia DR4: `astrometric_excess_noise_sig` and `phot_bp_rp_excess_factor` are removed, `ruwe` and `astrometric_excess_noise` are rescaled, all full solutions are 6-parameter with relaxed acceptance (`unreliable_astrometry`), and DR3 `source_id`s require mapping via `dr3_neighbourhood`.
**Context:** Verified from `gaia_fun` (Hernández et al. 2026, Ducourant et al. 2026, DR4 data model). At the same time, DR4 adds high-value compact-object indicators (`astrometric_gof_al`, `ipd_frac_high_gof`, `sea_env_flag`, `sea_power_ratio`, `blended`, `spurious_signal` scan-angle correlations, 5.9M+ NSS orbits, and DataLink `EPOCH_ASTROMETRY` + `MEAN_SPECTRUM_XP`).
**Recommendation:** Build a first-principles DR4 selector from scratch using these observables and calibrate an empirical DR4 stellar locus for `(F_BP + F_RP) / F_G`.

## 2026-12-07: Live mirror benchmark — LSDB HATS + authenticated ESA TAP beat slow/down mirrors
**Lesson:** Live probes on 2026-12-07 showed that `data.lsdb.io/hats/` already serves `gaia_dr4` (2.00B rows), `gaia_dr4_all_source` (2.79B pre-merged astrometry + photometry + flags), `gaia_dr4_dr3_neighbourhood`, all `gaia_dr4_nss_*` and `gaia_dr4_vari_*` tables, `legacysurvey_dr10.1` (2.83B rows, 60.7% sky, with forced unWISE fluxes), `desi/desi_dr1_zcat_2026-10`, and `sdss_dr18_specphotoall`. Authenticated ESA Gaia TAP (`ESA_DATA_USER`/`ESA_DATA_PASS`) returned HTTP 200 cleanly, while `gaia.aip.de` was down for maintenance and NOIRLab Data Lab TAP timed out at 15 s.
**Context:** Relying on a single TAP endpoint risks severe stalls during post-DR4-release traffic.
**Recommendation:** Use LSDB HATS as the primary bulk/regional query engine and authenticated ESA TAP/DataLink for companion tables (`galaxy_candidates`, `qso_candidates`, `gaia_crf4`, `spurious_signal`) and per-source epoch data.

## 2026-12-07: Inherited DR3 pitfalls to preserve as permanent guardrails
**Lesson:** Four critical lessons carried over from legacy `bubbletea`:
1. Always store 19-digit Gaia `source_id` as `int64` in Parquet and strings in CSV/JSON (float64 silently rounds IDs).
2. Marginally resolved UCDs suffer spurious Gaia parallaxes and proper motions from scan-angle centroid shifts — never apply a blind $3\sigma$ hard astrometric cut without measuring completeness.
3. Never treat `galaxy_candidates` membership as a UCD veto (42% of testable confirmed DR3 UCDs were in `galaxy_candidates`).
4. Never trust unconfirmed literature candidates as training truth (legacy Voggel 2020 import misclassified 250 Rank-E rejections and 9 foreground stars; Fahrion table B1 used `RV = 0.0` as a missing-value sentinel).
**Recommendation:** Enforce all four as automated checks in Stage 1 benchmark construction.

## 2026-12-07: Stage 0 LSDB smoke test — M60-UCD1 DR4 behavior & HTTP retry requirement
**Lesson:** Two critical facts measured in the very first live Gaia DR4 LSDB cone query:
1. **Scientific:** M60-UCD1 (`source_id=3927659910436411136`, $G=18.15$, $G_{BP}-G_{RP}=1.41$) has `astrometric_gof_al = 27.62`, `astrometric_excess_noise = 2.25 mas`, `blended = 0`, and **`ipd_frac_high_gof = 0`**. Therefore `ipd_frac_high_gof > 0` must NOT be used as a mandatory hard requirement without Stage 1 calibration across all spectroscopically confirmed UCDs.
2. **Engineering:** `gaia_dr4` (123 cols), `gaia_dr4_all_source` (230 cols, including `sea_env_flag`, `sea_power_ratio`, `sea_power_fraction`), and `legacysurvey_dr10_1` (227 cols) all open cleanly via `lsdb.open_catalog(..., search_filter=...)`, taking ~9–27 s to open metadata and ~3.6 s to read a single cone partition. However, `data.lsdb.io` can occasionally reset an HTTP keep-alive connection (`aiohttp.ServerDisconnectedError`, surfaced by `fsspec` as `FileNotFoundError`).
**Recommendation:** Always pass `search_filter` to `lsdb.open_catalog`, wrap remote LSDB calls in bounded retry-with-backoff, and cache downloaded regional slices locally in `~/data/gaia/storage/cache/`.
