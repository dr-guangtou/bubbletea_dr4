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

## 2026-12-08: Primary-key HEALPix `source_id` scans (12.2× faster) & Euclid TAP box batches (100× faster)
**Lesson:** (1) On ESA Gaia DR4 TAP, `WHERE ra BETWEEN ... AND dec BETWEEN ...` forces a 2B-row full scan (`206 s` per 50 deg²), whereas Gaia's nested HEALPix primary key (`ipix8 = source_id >> 43`, `ipix3 = source_id >> 53`, `ipix2 = source_id >> 55`) executes indexed range scans in **`10.8–16.9 s` per tile** (scanning all 119 order-2 tiles across `14,850.2 deg²` at $G \le 20.05$ in `12m 54s`). (2) For candidate lists of $\le 10^4$ sky points, 35-point RA/Dec box `OR` batches on anonymous ESA Euclid Archive TAP (`1.80 s` per batch, 4 threads) are **~100× faster** than streaming 1.3 GB IRSA S3 HATS partitions (`47 s` total for 2,790 sources + 1,702 morphology rows). (3) On `data.lsdb.io` HATS cross-matches, chunking into compact HEALPix order-3 tiles (`~49` partitions/tile) with polite concurrency (`3 processes × 3 Dask threads = 9 streams`) prevents `ServerDisconnectedError` rate-limiting.
**Context:** Benchmarked live during Stage 4A and Stage 4B sweeps.
**Recommendation:** Always use primary-key HEALPix `source_id` range scans for wide-area ESA DR4 sweeps, ESA Euclid TAP box batches for candidate cross-matches, and order-3 tile checkpoints for remote Legacy HATS sweeps.

## 2026-12-08: Empirical 65-UCD Fornax Euclid DR1 calibration & DR4 `EPOCH_ASTROMETRY` DataLink
**Lesson:** (1) Cross-matching 65 spectroscopically confirmed Fornax UCDs in Euclid DR1 MER-wide proved that metal-rich local UCDs span $Y_E - H_E = +0.07$ to $+0.45$ (median $+0.248$), so an uncalibrated $Y_E - H_E \le 0.22$ cut would discard over half of real metal-rich UCDs. Instead, `Option E_core` (`MUMAX_MINUS_MAG <= -1.60`, `sersic_re <= 0.35"`, `G - I_E <= 1.45`, `ellipticity <= 0.25`) retains `93.0%` (`40/43`) of Option E confirmed UCDs while rejecting `14/14` DESI $z > 0.09$ background galaxies (28.7× pilot purity gain). (2) ESA DataLink `EPOCH_ASTROMETRY` returns per-transit 10-element arrays (skip index 0 = Sky Mapper per Hernández et al. 2026 Sect. 5.1.4; use AF1–AF9), reproduces AGIS proper motions to `0.02 mas/yr` (`scale_fac = 1.00–1.06`), passes `11/12` (`91.7%`) confirmed UCDs as static, and rejects `12/12` (`100%`) DESI stars & DR4 NSS binaries. Request 1 source per GET (with `timeout=90` and 3–4 concurrent threads) rather than bundling $\ge 10$ sources in a single synchronous DataLink call.
**Context:** Verified live on 65 Fornax UCDs, 12 confirmed benchmark UCDs, 12 DESI/NSS controls, and Stage 4A pilot survivors.
**Recommendation:** Keep `Option E_core` anchored on `s04a_fornax_ucd_euclid_benchmark.csv` and use 1-source-per-GET concurrent DataLink fetches in Stage 5.

## 2026-12-08: Exact $R_{\mathrm{vir}}$-Space Halo Proximity & Confirmed-Only Benchmark Tables
**Lesson:** Finding a candidate's nearest massive galaxy by angular separation (`match_to_catalog_sky`) can pick a distant 29 Mpc galaxy over a closer 4 Mpc halo with a much smaller $d_{\mathrm{proj}} / R_{\mathrm{vir}}$. Separately, `s01_dr4_benchmark_unique_v1.parquet` (`6,284` rows) combines confirmed UCDs with contaminants, whereas `s01_confirmed_ucds_dr4_v1.parquet` (`346` rows, `285` in DR4) holds strictly confirmed UCDs.
**Context:** Caught during Stage 4B Layer L4 auditing and Stage 5B pre-flight inspection before running the space-density integration.
**Recommendation:** Always compute nearest-halo proximity directly in $d_{\mathrm{proj}} / R_{\mathrm{excl}}$ via vectorized 3D dot products against `s03_massive_galaxies_d30mpc_v1.parquet`, and always load `s01_confirmed_ucds_dr4_v1.parquet` (filtered to `source_id.notna()`) when measuring UCD recall $P_{\mathrm{det}}(G)$.

---

## 2026-12-09: Stage 6 Phase 1 — Low-$z$ Photo-$z$ Priors, SPHEREx 102-ch LVFs & Euclid RGS/PHZ Pitfalls

**Lesson:** (1) Standard galaxy luminosity priors (EAZY `APPLY_PRIOR=y` or Euclid DR1 COSMOS2020 NNPZ `PHZ`) severely bias faint ($G \sim 19.5\text{–}20.4$) local UCDs and cool stars to higher redshifts (`+0.062` bias in EAZY prior; `0.16–0.34` in Euclid `PHZ`). (2) Preserving all `102` exact SPHEREx DR1 LVF Gaussian filter curves (`EAZY_102ch_flat`) cuts compact-galaxy $\sigma_{\mathrm{NMAD}}$ to `0.0109` (`3.2×` better than coarse 15-band binning and `2.0×` better than no-SPHEREx). (3) Euclid DR1 `SPE` grism redshifts fail catastrophically at $z < 0.3$ even when `spe_z_prob > 0.999` (misidentifying `39σ` Pa$\beta$ as H$\alpha$ at $z > 1$), and narrow 1–2 pixel RGS spikes can be hot-pixel/0th-order artifacts. (4) Fitting NIR/MIR alone (`1.1–4.8` µm) can miss an optical 4000 Å break (`4812772302714535040`, `g - r = +0.86`, `z_EAZY = 0.356` vs. `z_NIR = 0.020`) or a cool-star degeneracy (`dchi2_star_minus_gal = +9.3`).
**Context:** Discovered during Stage 6 Phase 1 calibration against `200` `sdss48k` galaxies, `8` Fornax UCDs, `9` DESI/SDSS compact galaxies, and `6` Milky Way K/M stars.
**Recommendation:** Always use flat-prior full-SED (`0.4–5.0` µm) EAZY with exact 102-ch SPHEREx LVF curves alongside BT-Settl stellar $\chi^2$ checks, inspect raw 1-D RGS pixel widths before trusting `SPE` lines, and verify compact star-like candidates (`4812772302714535040`) with PSF-convolved 2-D Euclid VIS structural fits in Phase 2.

---

## 2026-12-09: Stage 6 Phase 2 — Euclid MER `FLAG` Bitmask, `+7.5%` PSF Systematic & `AstroPhot 1.0` Parameter Bounds

**Lesson:** Four critical technical and observational lessons were verified directly on `36` Euclid DR1 MER VIS stamps:
1. **Euclid MER `BGSUB` `FLAG` high bits are informational, NOT bad pixels:** Bits `18` (`43%`), `23` (`9%`), and `24` (`65%`) are set on normal good sky pixels (single-dither CR repair / CCD gap metadata). Masking `(flg & ~3) != 0` wiped out `>95%` of every `51 × 51` stamp—caught immediately by visually auditing `fig04`'s radial profiles! Only bits `0..3` (`(flg & 0x0F) != 0`: `INVALID`, `HOT`, `COLD`, `SATUR`) plus non-finite/non-positive `RMS` should be masked.
2. **Euclid DR1 `GRID-PSF-VIS` is `+7.5%` narrower than empirical in-tile stars:** Across `34` DR1 tiles, median `GRID-PSF-VIS` FWHM is `0.1936"` vs. `0.2081"` for in-tile stacked stars (`+0.0145"`). Always pair `GRID-PSF-VIS` with in-tile empirical star stacks and calibrate the resolution floor (`~0.060"–0.065"`) on real Milky Way stars + synthetic injections.
3. **`AstroPhot 1.0` (`caskade`) API traps:** Active parameter bounds live on `Param.valid` (NOT `.limits`, which is silently ignored!), both `PointSource["flux"]` and `SersicGalaxy["Ie"]` are linear positive quantities (NOT `log10`), and calling `SersicGalaxy.initialize()` after setting `Re` clobbers `Ie` to `0.1`. Always set `.valid = (lo, hi)` explicitly, normalize `Ie` to the fitted `PointSource` flux, and assert `sum(truth_img) > 0` in synthetic injection scripts.
4. **Low-$n$ Sérsic vs. non-parametric `imcascade` MGE on high-$n$ compact spheroids:** Real UCDs and compact relic galaxies have concentrated $n \approx 2.5\text{–}6.0$ profiles (bright core + extended wing); forcing $n \le 1.5$ leaves bullseye core/wing residuals, whereas 6-Gaussian `imcascade` MGE tracks the VIS light profile over three decades in surface brightness (`r = 0.05"–1.15"`), revealing the real `10×`-above-PSF extended halo around `4812772302714535040` (`dBIC_mge = +54,027`).
**Context:** Discovered and regression-tested (`tests/test_photoz_and_structure.py`) during Stage 6 Phase 2 (`run_s06c_2d_structure_fits.py`).
**Recommendation:** Keep `(flg & 0x0F) != 0`, dual-PSF (`STAR-PSF` + `GRID-PSF-VIS`) modeling, and paired `AstroPhot` + `imcascade` MGE as permanent standards for all future Euclid DR1 VIS structural analysis.
