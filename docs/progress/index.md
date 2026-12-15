# Progress Board & Reports

Current milestone status and chronological analysis reports for `bubbletea_dr4`.

| Stage | Scope | Status | Primary deliverables |
| --- | --- | --- | --- |
| **S00** | Clean repo, `note-style` HTML hub, live DR4 access smoke test & `SPEC.md` | Done (2026-12-07) | {doc}`../SPEC`, {doc}`../decisions/d001_clean_dr4_sandbox_and_standards` |
| **S01** | DR4 + Legacy DR10.1 spectroscopic UCD benchmark & new-feature physics audit | Done (2026-12-07) | {doc}`reports/2026-12-07_s01_dr4_benchmark`, `records/s01_benchmark/` |
| **S02** | First-principles selector ablation (Options A–D) & Cen A / M104 / M60 stress tests | Done (2026-12-07) | {doc}`reports/2026-12-07_s02_selector_and_controls`, `selector_v1.yaml` |
| **S03** | Local-volume massive-galaxy census ($D \le 30\,\mathrm{Mpc}$) & HEALPix lonely-sky mask | Done (2026-12-07) | {doc}`reports/2026-12-07_s03_isolation_mask`, `14,850 deg²` mask |
| **S04A** | 327.3 deg² Euclid-South pilot, real-sky Option D audit & Fornax-calibrated `Option E_core` | Done (2026-12-08) | {doc}`reports/2026-12-08_s04a_euclid_pilot`, `selector_euclid_v1.yaml` |
| **S04B** | Full `14,850 deg²` bright ($G \le 20.0$) lonely-UCD search & Layer L4 archival vetoes | Done (2026-12-08) | {doc}`reports/2026-12-08_s04b_bright_allsky_search`, `3,031` L4 survivors (`14` Euclid `E_core`) |
| **S05** | DR4 `EPOCH_ASTROMETRY`, Euclid-North DESI+SDSS audit & $D < 18\,\mathrm{Mpc}$ density | Done (bright tier, 2026-12-08) | {doc}`reports/2026-12-08_s05_bright_verification_and_density`, `12` Gold (`8` S + `4` N) & `n_lonely` |
| **S06** | Calibrated EAZY+SPHEREx $P(z)$, Euclid PHZ/RGS audit, dual-PSF VIS 2-D fits & $(M_V, R_e, z)$ space | Done (2026-12-09) | {doc}`reports/2026-12-09_s06_photoz_and_2d_structure`, `E021`–`E024` |
| **S07** | All-sky density/dust mask (`22,828 deg²`), $D \le 50\,\mathrm{Mpc}$ host atlas, multi-tier Gaia scorer `v1.2+` & 5-survey sweep ($G \le 21.5$) + Phase 7F Top 3 | Done (2026-12-11) | {doc}`reports/2026-12-10_s07_allsky_lonely_census`, `E025`–`E031` |
| **S08** | Exhaustive Tier 2 + next-tier Euclid/NIR-SPHEREx expansion (`+2` new premier UCDs) & faint ($G \le 21.5$, $D \le 30\,\mathrm{Mpc}$) lonely-UCD space density | Done (2026-12-11) | {doc}`reports/2026-12-11_s08_faint_density_and_euclid_expansion`, `E032`–`E033` |
| **S09** | Lonely M32-like compact elliptical (`cE`) discovery census ($z \le 0.035$): `42,925`-host 3-D isolation, all-sky Track 1 DESI audit (`+6` spec-confirmed) & Track 2 Euclid DR1 + 102-ch SPHEREx (`+5` Gold/Silver) | Done (2026-12-12) | {doc}`reports/2026-12-12_s09_lonely_ce_m32_census`, `E034`–`E036` |
| **S10** | Lonely M32-like `cE` volume space density & end-to-end completeness ($z \le 0.035$): Order-9/Order-8 areas, MC $f_{\mathrm{lonely,3D}}(z)$, 2MRS sensitivity, empirical Track 2 & Track 1 completeness, and literature comparison | Done (2026-12-13) | {doc}`reports/2026-12-13_s10_lonely_ce_space_density`, `E037`–`E040` |
| **Atlas** | Self-contained Interactive UCD & `cE` Candidate Atlas (`17` active lonely candidates: 3-color Euclid & Legacy cutouts, 102-ch SPHEREx SEDs, `P(z)` / 1-D DESI spectra, host radar + Legacy viewer links); adopted as default viewer | Done (2026-12-13) | `docs/atlas/candidate_atlas.html` (`1.43 MB`), `scripts/atlas/` |

## Milestone Reports

```{toctree}
:maxdepth: 1

reports/2026-12-07_s01_dr4_benchmark
reports/2026-12-07_s02_selector_and_controls
reports/2026-12-07_s03_isolation_mask
reports/2026-12-08_s04a_euclid_pilot
reports/2026-12-08_s04b_bright_allsky_search
reports/2026-12-08_s05_bright_verification_and_density
reports/2026-12-09_s06_photoz_and_2d_structure
reports/2026-12-10_s07_allsky_lonely_census
reports/2026-12-11_s08_faint_density_and_euclid_expansion
reports/2026-12-12_s09_lonely_ce_m32_census
reports/2026-12-13_s10_lonely_ce_space_density
```
