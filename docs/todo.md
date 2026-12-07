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

## Stage 4: Pilot-to-Footprint Lonely UCD Search
- [ ] Run full L0–L4 pipeline on a 200–500 deg² high-latitude lonely-sky pilot patch; inspect all candidates
- [ ] Refine any verified artifact filters (versioned as `v2` if changed)
- [ ] Execute resumable, checkpointed search across full unmasked high-latitude Legacy Survey DR10.1 footprint

## Stage 5: Multi-Modal Verification & Publication Synthesis
- [ ] Run automatic DESI DR1 / SDSS DR18 / NED / SIMBAD cross-checks on surviving candidates
- [ ] Run Gaia DR4 DataLink `EPOCH_ASTROMETRY` scan-angle vs. linear-PM test on top candidates
- [ ] Run Gaia DR4 `MEAN_SPECTRUM_XP` SED check on top candidates
- [ ] Inspect multi-scale Legacy Survey DR10/DR11 (+ HST/Euclid/HSC where available) cutouts
- [ ] Compute selection function $P_{\mathrm{det}}(M_V, R_e, D)$ and lonely-UCD space-density constraint
