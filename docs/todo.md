# BubbleTea DR4 — Multi-Stage Task Tracker

## Stage 0: Clean Repository & Agreement (Done)
- [x] Initialize clean git repo at `~/data/gaia/bubbletea_dr4/` and bulk storage at `~/data/gaia/storage/` (2026-12-07)
- [x] Verify live Gaia DR4 access via LSDB HATS (`gaia_dr4`, `gaia_dr4_all_source`, `gaia_dr4_nss_*`) and authenticated ESA Gaia TAP (2026-12-07)
- [x] Verify live Legacy Survey DR10.1 (`legacysurvey_dr10.1`, 60.7% sky + forced unWISE) and DESI DR1 / SDSS DR18 on LSDB HATS (2026-12-07)
- [x] Draft comprehensive `docs/SPEC.md`, `CLAUDE.md`, `AGENTS.md`, `pyproject.toml`, and `docs/lessons.md` (2026-12-07)
- [x] Set up `uv` environment (`uv sync`) and verify `lsdb` + ESA TAP smoke tests (2026-12-07: verified `gaia_dr4`, `gaia_dr4_all_source`, `legacysurvey_dr10_1`, M60-UCD1 DR4 row, and authenticated ESA DR4 TAP)
- [x] Adopt `muse_fun` / `star_forming_clusters` ground rules: `note-style` v0.6 HTML portal (Sphinx + MyST + Furo, port `8772`), evidence ledger (`E000` + `records/`), 7-mode `integrity_checklist.md`, lock-safe SHA-256 `provenance.py`, and Crameri/LaTeX 1:1 print `plotting.py` with $\ge 9\,\mathrm{pt}$ font-floor gate (2026-12-07)
- [x] PI review & approval of Stages 1–3 of `docs/SPEC.md` with 30 GB cumulative storage guardrail (2026-12-07)

## Stage 1: DR4 Reference Benchmark & Physics Audit (Done)
- [x] Extract clean spectroscopically confirmed UCDs from legacy `ucd_reference_v2.db` (excluding unconfirmed candidates and BT-038 errors; 663 clean confirmed UCDs) (2026-12-07)
- [x] Cross-match confirmed UCDs to Gaia DR4 (`dr3_neighbourhood` + J2017.5 check), `gaia_dr4_all_source`, ESA TAP extragalactic/spurious tables, and Legacy Survey DR10.1 (285 unique DR4 UCDs within 1.0") (2026-12-07)
- [x] Build matched DR4 + Legacy DR10.1 contaminant controls (1,500 DESI stars, 1,499 DR4 NSS, 1,500 DESI QSOs, 1,500 DESI $z > 0.01$ galaxies) (2026-12-07)
- [x] Calibrate empirical DR4 stellar flux-excess locus $E_{\mathrm{star}}(G_{BP}-G_{RP}, G)$ across 49,990 clean stars (2026-12-07)
- [x] Quantify and plot all DR4 physical indicators across UCDs vs. contaminants, publish Stage 1 report & update evidence ledger `E001`–`E005` (2026-12-07)

## Stage 2: First-Principles Selector Exploration & Ablation (Done)
- [x] Implement modular first-principles selector layers (`src/bubbletea_dr4/selector.py`: L0, L1, L2, SEAPipe, `spurious_signal`, L3 Legacy+unWISE) (2026-12-07)
- [x] Benchmark Options A/B/B*/C/D on deduplicated DR4 benchmark (`records/s02_selector/s02_ablation_summary.csv`, `fig01`–`fig02`) (2026-12-07)
- [x] Positive-control stress test on Cen A (3.8 Mpc, $+14.4\sigma$), Sombrero/M104 (9.6 Mpc, $+10.5\sigma$), and M60 (16.7 Mpc, $+7.8\sigma$) (2026-12-07)
- [x] Freeze versioned selector `config/runs/s02_selector/selector_v1.yaml` with documented completeness vs. $(G, \theta_e, R_e)$ and publish Stage 2 report (`E006`–`E009`) (2026-12-07)

## Stage 3: Local Volume Isolation Map & Sky Mask ($D < 18$ Mpc + Buffer) (Done)
- [x] Fetch and audit HECATE (`11,329` galaxies $D \le 32\text{ Mpc}$) + Harris (`147` MW GCs) + Kourkchi & Tully (2017) (`15,004` galaxies, `8,826` groups) (2026-12-07)
- [x] Build unified massive-galaxy halo catalog (`1,734` galaxies $\ge 0.1\,M_{*,\text{MW}}$ or $0.1\,L_{K_s,\text{MW}}$, $D \le 30\text{ Mpc}$, plus `754` massive groups) with Moster (2013) $R_{200}$ and 15/15 benchmark host verification (2026-12-07)
- [x] Construct and validate HEALPix order-8 lonely-sky mask intersected with Legacy DR10.1 MOC (`14,850.2 deg²` primary, `13,503.7 deg²` strict $1.5\,R_{\mathrm{vir}}$), produce Mollweide & sensitivity maps, $G$-stratified Stage 4 forecast, and publish Stage 3 report (`E010`–`E012`) (2026-12-07)

## Stage 4: Pilot-to-Footprint Lonely UCD Search (Bright Tier + Euclid Pilot Done)
- [x] Run full L0–L4 pipeline on `327.27 deg²` Euclid-South lonely-sky pilot (`1,805` Option D at $G \le 21.5$, `103` at $G \le 20.0$) and inspect cutouts (`E013`–`E014`) (2026-12-08)
- [x] Calibrate Euclid DR1 `Option E_core` on `65` confirmed Fornax UCDs (`40/43` retention, `28.7×` pilot purity gain) and `selector_v2_compact` (`ls_shape_r <= 0.55"`) (`E015`) (2026-12-08)
- [x] Execute resumable, checkpointed bright ($14.0 \le G_{\mathrm{v3.5}} \le 20.0$) search across full `14,850.2 deg²` lonely sky (`5,134` Option D $\to$ `3,031` L4 unvetoed; `14` Euclid `Option E_core` across `1,182.0 deg²`, `E016`) (2026-12-08)
- [ ] *(Deferred pending PI review)* Execute full `14,850.2 deg²` faint-end ($20.0 < G \le 21.5$) sweep

## Stage 5: Multi-Modal Verification & Publication Synthesis (Bright Tier Done)
- [x] Run automatic DESI DR1 / SIMBAD Harvard / SDSS DR18 / SGA-2020 / Euclid DR1 Layer L4 vetoes (`2,103 / 5,134` removed = `41.0%`) (2026-12-08)
- [x] Calibrate and run Gaia DR4 DataLink `EPOCH_ASTROMETRY` scan-angle vs. linear-PM test (`11/12` UCDs static vs. `0/12` stars/NSS; `34/45` bright candidates rejected) (`E017`) (2026-12-08)
- [x] Inspect multi-scale Legacy Survey DR10 (`24"` + `120"`) and Euclid DR1 VIS cutouts for all `10` Gold + `1` Silver verified bright candidates (`E017`) (2026-12-08)
- [x] Compute $D < 18\,\mathrm{Mpc}$ bright effective volume and Garwood 95% Poisson lonely-UCD space-density constraint (`E018`) (2026-12-08)
- [x] Run Euclid-North $\times$ DESI DR1 $\times$ SDSS DR18 bright spectroscopic audit (`351.8 deg²`, `4` Northern Gold targets, `E019`) (2026-12-08)
- [x] Run Gaia DR4 `MEAN_SPECTRUM_XP` + `spherex_psb` deblended `0.75–5.0 µm` point-source spectrophotometry and build ranked 4–8 m spectroscopic target packet (`E020`) (2026-12-08)
- [x] **Stage 6 (Phase 1):** Build `557` exact EAZY filter curves (`102`-ch SPHEREx LVF + Euclid/optical/XP), audit Euclid DR1 `PHZ` (`phz_pdf`) & `24` NISP `RGS` 1-D spectra, run 6-config EAZY + `120` BT-Settl stellar ablation across `36` Euclid+SPHEREx objects + `200` `sdss48k` galaxies, and publish calibrated Gold $P(z)$ (`E021`–`E022`) (2026-12-09)
- [x] **Stage 6 (Phase 2 — Session 2):** Run dual-PSF Euclid DR1 MER VIS 2-D structural modeling (`AstroPhot` + `imcascade` MGE with `GRID-PSF-VIS` via HTTP Range read & in-tile `STAR-PSF`, 48-trial injection floor `0.060"–0.065"`) and map all `36` objects into $(M_V, R_e, z)$ space (`0 / 13` local UCDs vs. `10` resolved $z = 0.086\text{–}0.258$ compact-relic / "red nugget" candidates, `E023`–`E024`) (2026-12-09)
- [ ] *(Next phase)* Obtain 4–8 m optical spectroscopy of top UCD / compact-relic targets and/or extend the Euclid DR1 search to the faint tier ($20.0 < G \le 21.5$)

## Registered Spin-Off Project Concepts
- [ ] **Spin-Off 1 — Isolated Compact Quiescent & Relic ("Red Nugget") Galaxy Census in Gaia DR4 × Euclid DR1 × SPHEREx:** Dedicated search relaxing the blue-biased UCD color cuts (`G_BP - G_RP`, `g - r`) across `1,428+ deg²` of Euclid DR1 × SPHEREx to capture both intermediate-mass ($\log M_* \approx 9.5\text{–}10.6$) and canonical massive ($\log M_* \ge 10.8$, $R_e < 1.5\,\mathrm{kpc}$) compact quiescent/relic galaxies systematically missed by SDSS/DESI fiber-survey star/galaxy separation (`0 / 10` of our Stage 6 compact candidates have prior DESI/SDSS/SIMBAD spectroscopy). (Registered 2026-12-09)

## Stage 7 — All-Sky Extragalactic Lonely-UCD Census & Dual-Use Local Host Atlas (Completed 2026-12-10)

- [x] **Phase 7A:** Order-6 Gaia DR4 stellar-density + GaiaUnlimited `M10` + SF11 `E(B-V)` extragalactic cleanliness mask (`26,970 deg²`). (2026-12-09)
- [x] **Phase 7B:** Unified non-redshift-prioritized $D \le 50\,\mathrm{Mpc}$ local host atlas (`9,816` hosts), 3-D trade-off matrix, and Gate 1 locked bitmask (`22,828 deg²` primary + bonus flags). (2026-12-09)
- [x] **Phase 7C:** Independent non-Gaia faint UCD vetting (`104` zero-Voggel anchors + literature PM-veto audit) and transparent multi-tier Gaia-only scorer `v1.1` (`AUC 0.971`, `+13.5–22.7σ` live host controls). (2026-12-10)
- [x] **Phase 7D:** Step 1 multi-survey verification audit across `1,809.5 deg²` Euclid DR1 lonely sky (`16,035` Tier 1+2 audited; Gate 2 sign-off). (2026-12-10)
- [x] **Phase 7E:** Full `22,828 deg²` Gaia DR4 sweep (`550` tiles, `6.85M` pre-filter → `163,390` Tier 1), 5-survey cross-match (`203,891` targets), QSO 1-D spectral audit & zero-loss `v1.2+` veto (`5,753` scrubbed), HTML portal, TikZ flowchart, and Evidence Ledger (`E025`–`E030`). (2026-12-10/11)
- [x] **Phase 7F:** Exhaustive broadband EAZY screen (`267` Tier 1 strict `Option E_core`), Euclid VIS 2-D modeling (`16` finalists), and full-depth NIR-deblended SPHEREx (`363–438` exp) confirmation of `3` premier faint lonely local-UCD finalists (`4732041378702823680`, `4833772420751989760`, `5066960493199232640`, `E031`). (2026-12-11)

## Stage 8 — Next-Tier Euclid/SPHEREx Expansion & Faint ($G \le 21.5$) Space Density (Completed 2026-12-11)

- [x] **Stage 8A:** Exhaustive broadband EAZY screen of all `45` Tier 2 strict `Option E_core` candidates (`G <= 21.5`), Euclid `0.1"` VIS 2-D modeling (`22` combined candidates), and medium-depth (`96` exp) NIR-deblended SPHEREx verification of all `13` VIS-clean round finalists — discovering **2 brand-new Tier 1 premier faint lonely local-UCD finalists** (`4759825109824003456` South, `1683445657534510592` North; `0 / 45` Tier 2 survivors; `E032`). (2026-12-11)
- [x] **Stage 8B:** Faint ($G \le 21.5$, $D \le 30\,\mathrm{Mpc}$) lonely-UCD volume space-density constraint across `1,670.2 deg²` strict Euclid DR1 (`V_eff = 1,908 Mpc³` at M60-UCD1 $M_G = -11.28$; conservative 95% UL `< 5.51e-3 Mpc⁻³`, `7.0×` tighter than Stage 5B and `2.8×` below local massive galaxies; `E033`). (2026-12-11)

## Stage 9 — Lonely M32-Like Compact Elliptical (`cE`) Discovery Census ($z \le 0.035$) (Completed 2026-12-12)

- [x] **Phase 9A:** Clean `5` HECATE dwarf $M_*$ outliers, assemble `42,925`-host 3-D host catalog (`2MRS` + Stage 7B) and `443` published `cE` benchmarks (`0/443` in Euclid DR1), validate `src/bubbletea_dr4/isolation_3d.py` (`4/4` Chilingarian+15 isolated benchmarks recovered; `E034`). (2026-12-12)
- [x] **Phase 9B (Track 1):** Audit all `18` 2MRS+Stage7B-isolated spec-confirmed $z \le 0.035$ `cE`-box galaxies across `22,828 deg²` with 3-arm 1-D DESI DR1 spectra + Legacy DR10 cutouts + DESI/SDSS massive-host checks — confirming **6 brand-new Tier A lonely `cE` discoveries** (`3` Passive + `3` Post-Starburst; `E035`). (2026-12-12)
- [x] **Phase 9C–9D (Track 2 Flagship):** Complete `112`-cell direct Euclid DR1 MER + PHZ sweep (`1,809.5 deg²`, $I_E \le 19.5$, `261,918` raw → `1,521` EAZY-fitted → `37` 3-D-isolated `0.1"` VIS 2-D modeled → `20` visually ultra-smooth early-type spheroids with 64-exp NIR-deblended SPHEREx `0.75–3.82 µm` spectrophotometry) — discovering **5 brand-new Tier A lonely `cE`s** (`4` Gold + `1` Euclid-only Silver; **`11` total brand-new Stage 9 lonely `cE` discoveries**; `E036`). (2026-12-12)
- [x] **Interactive Candidate Atlas (Default Viewer):** Built and verified the self-contained 17-candidate interactive HTML viewer (`docs/atlas/candidate_atlas.html`, `1.43 MB`, linked from `docs/index.md`) covering all `6` faint lonely UCD finalists + `5` Euclid/SPHEREx lonely `cE`s + `6` DESI spec-confirmed lonely `cE`s with 3-color Euclid & Legacy cutouts, 102-ch SPHEREx SEDs, `P(z)` / 1-D DESI spectra, clickable $(M_V, R_e)$ context, nearby-host proximity radar + table, and Legacy Survey viewer links; adopted as default candidate viewer in `GEMINI.md`. (2026-12-13)

## Stage 10 — Lonely M32-Like `cE` Space Density & End-to-End Completeness (Completed 2026-12-13)

- [x] **Phase 10A–10B:** Exact Order-9/Order-8 Euclid DR1 (`1,605.2 deg²` verified VIS+NISP strict; `1,672.9 deg²` Order-9 MOC) and DESI DR1 `BRIGHT` (`8,869.3 deg²` primary) areas + vectorized Monte Carlo $f_{\mathrm{lonely,3D}}(z)$ (`0.8919` Track 2, `0.9576` Track 1) + DESI NGC-patch 2MRS completeness sensitivity (`-3.9%` / `-0.95%`; `E037`). (2026-12-13)
- [x] **Phase 10C-1 (Track 2 Completeness):** Real Euclid $\times$ DESI $z \le 0.045$ calibration (`1,440` matches, `17` resolved high-$n$ `cE`s: `47.1%` `PHZ`, `70.6%` `mumax_minus_mag`, `100%` `semimajor_axis`/`Y_E-H_E`/`VIS 2-D`) + `480` pure non-emission synthetic `cE` EAZY/SPHEREx mocks diagnosing the `s09c_2` `re_pc_est(z_med) <= 900 pc` shortlist bottleneck (`E038`). (2026-12-13)
- [x] **Phase 10C-2 (Track 1 Completeness):** Cross-matched all `443` published `cE`s to DESI DR1 `BRIGHT` (`348` covered) and `gaia_dr4_all_source` (`83.3%` Gaia detection, `27.8%` `v1.2+` Tier 1+2 recall, `47.2%` DESI spec, `9.72%` joint at $z \le 0.035$; `19.34%` at $r = 16.5\text{–}18.0$; `E039`). (2026-12-13)
- [x] **Phase 10D (Space Density & Synthesis):** Computed exact Poisson and Posterior-probability-weighted lonely `cE` densities (**`1.43 × 10⁻⁴ Mpc⁻³`** Full Box = `0.58%` of Baldry+12 $10^{8.0\text{–}9.5}\,M_\odot$ field galaxies; **`7.12 × 10⁻⁵ Mpc⁻³`** Luminous Passive+PSB = `0.29%`), verified **`0.83×–1.65×`** Track 1 / Track 2 concordance at $M_V \le -17.0$, and published full sensitivity matrix, `fig01`–`fig04`, report, and unit tests (`E040`). (2026-12-13)

### Next Candidate Research Steps (Post-Stage 10)
- [ ] **Parked Host-Centered UCD / Compact-Satellite Census:** Apply `s07c_gaia_scorer_v1_2` inside our preserved `4,142 deg²` local host zones (`3,263` hosts, $D \le 40\,\mathrm{Mpc}$, $\log M_* \ge 9.5$) to map UCD radial profiles across diverse environments and morphologies (plan safely parked at `~/work/wensai/wensai/development/bubbletea_dr4/parked_host_centered_ucd_census_plan.md`).
- [ ] **Relaxed Euclid DR1 + SPHEREx Lonely `cE` Re-Sweep (Eliminating Stage 10 Bottlenecks):** Re-run Track 2 evaluating `s09c_2` shortlist sizes at `z_map` (instead of `z_med`) and relaxing Euclid `PHZ <= 0.20` to lift end-to-end passive `cE` completeness by `~3–5×` and cut the `±0.23 dex` systematic envelope.
- [ ] **Spin-Off 1 Follow-Up — Intermediate-Mass Compact Quiescent ("Red Nugget") Census:** Expand the dedicated Euclid DR1 + SPHEREx search around the `3` bright ($I_E = 16.5\text{–}16.9$, $\Sigma_* = 2,300\text{–}4,400\,M_\odot\,\mathrm{pc}^{-2}$) isolated compact quiescent galaxies uncovered at $z = 0.046\text{–}0.084$.
