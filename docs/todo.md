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

### Next Candidate Research Steps (Post-Stage 8)
- [ ] **Option 1 — Full-Depth SPHEREx Option B & Spectroscopic Observing Packet for All 5 Premier Faint Lonely UCD Finalists:** Upgrade the 2 new Stage 8A premier finalists (`4759825109824003456`, `1683445657534510592`) plus marginal `4769753802901368192` to full-depth `D1–D6` SPHEREx (`~450–650` exp) and assemble a unified 4–8 m spectroscopic observing packet (VLT/Magellan/Keck/Gemini finding charts, exposure-time estimates, and ranked priority table) for all `5` premier faint lonely local-UCD finalists (`4` South + `1` North).
- [ ] **Option 2 — Dual-Use Host-Centered UCD / Compact-Satellite Census:** Apply `s07c_gaia_scorer_v1_2` inside our preserved `4,142 deg²` local host zones (`3,263` hosts, $D \le 40\,\mathrm{Mpc}$, $\log M_* \ge 9.5$) to map UCD radial profiles across diverse environments and morphologies (after cleaning rare HECATE dwarf $M_*$ outliers).
- [ ] **Option 3 — Uncovered-Sky Prime Follow-Up (`Legacy-only` / `Gaia-only`):** Screen the brightest unverified `v1.2+` lonely candidates outside Euclid DR1 (including DESI/HST/Roman archive cross-checks).
