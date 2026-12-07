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

## 2026-12-07: Legacy `ucd_reference_v2.db` retains 54 unmerged Virgo/M49 UCD duplicates
**Lesson:** Matching all 663 clean spectroscopically confirmed rows from legacy `ucd_reference_v2.db` against Gaia DR4 produced 346 rows mapping to **291 unique Gaia DR4 `source_id`s** (an 84% expansion over the 158 legacy DR3 IDs; median separation $0.106''$). Inspection revealed 54 unmerged Liu (2015) / Liu (2020) Virgo/M49 duplicate pairs within $\sim 0.1''$ of the same Gaia source.
**Context:** Caught immediately by checking `len(df)` vs `df["source_id"].nunique()` before computing recall or ROC AUC. Leaving duplicate physical sources would bias Virgo/M49 recall metrics.
**Recommendation:** Always deduplicate the confirmed UCD benchmark strictly at the unique Gaia DR4 `source_id` level (keeping the smallest `dr4_sep_arcsec` while coalescing `re_pc`, `distance_mpc`, and `bibcodes` across merged entries) and impose a verified separation ceiling (e.g., $\le 1.0''$ for clean counterpart evaluation).

## 2026-12-07: Gaia DR4 `unreliable_astrometry`, nearby large-$\theta_e$ scan-angle clipping, unWISE W2 blends, and DESI Redrock local-GC misclassification
**Lesson:** (1) 46.3% of confirmed UCDs (132/285) carry `unreliable_astrometry = True` because Gaia DR4 flags high excess noise / GoF; never veto on it (`unreliable_g_photometry` is safe: 99.6% False). (2) Nearby bright UCDs (Cen A at 3.8 Mpc) and large-$\theta_e > 0.35''$ UCDs exceed `phot_g_corr_exf = 0.85` and $\Delta E^* = 8$; reserve `phot_g_corr_exf` for Gaia-only Option C and keep $\Delta E^* \le 15$ for Legacy-backed Option D. (3) UnWISE's $6.5''$ W2 PSF suffers diffuse blending near bright hosts, causing 23 confirmed UCDs with pure stellar $(z-W1)_0 < -0.50$ to scatter above $W1-W2 = 0.50$; condition the $W1-W2$ AGN veto on $(z-W1)_0 > -0.50$ (or missing) and `W2 SNR >= 5`. (4) DESI Redrock classifies real $v \approx 340\text{--}500\,\mathrm{km\,s^{-1}}$ Messier 64 globular clusters / UCDs as `SPECTYPE = STAR` (`SUBTYPE = K`); in Stage 5, do NOT blindly reject DESI `SPECTYPE=STAR` matches with extragalactic radial velocities ($v > 250\,\mathrm{km\,s^{-1}}$) without inspecting velocity + Gaia extension!
**Context:** Discovered during Stage 2A stratified recall and false-positive audits (`scripts/s02_selector/run_ablation_benchmark.py`).
**Recommendation:** Keep all four safeguards encoded in `config/runs/s02_selector/selector_v1.yaml` and apply the $v > 250\,\mathrm{km\,s^{-1}}$ Redrock caveat in Stage 5 spectroscopic cross-matching.
