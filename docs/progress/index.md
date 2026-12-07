# Progress Board & Reports

Current milestone status and chronological analysis reports for `bubbletea_dr4`.

| Stage | Scope | Status | Primary deliverables |
| --- | --- | --- | --- |
| **S00** | Clean repo, `note-style` HTML hub, live DR4 access smoke test & `SPEC.md` | Done (2026-12-07) | {doc}`../SPEC`, {doc}`../decisions/d001_clean_dr4_sandbox_and_standards` |
| **S01** | DR4 + Legacy DR10.1 spectroscopic UCD benchmark & new-feature physics audit | Done (2026-12-07) | {doc}`reports/2026-12-07_s01_dr4_benchmark`, `records/s01_benchmark/` |
| **S02** | First-principles selector ablation (Options A–D) & Cen A / M104 / M60 stress tests | Done (2026-12-07) | {doc}`reports/2026-12-07_s02_selector_and_controls`, `selector_v1.yaml` |
| **S03** | Local-volume massive-galaxy census ($D \le 30\,\mathrm{Mpc}$) & HEALPix lonely-sky mask | In progress | `records/s03_isolation/`, unmasked area map |
| **S04** | 200–500 deg² pilot $\to$ full high-latitude Legacy DR10.1 lonely-UCD search | Pending S03 | `records/s04_lonely_search/`, candidate catalog |
| **S05** | DESI/SDSS/NED vetoes, DR4 `EPOCH_ASTROMETRY` + `XP` checks, cutouts & space density | Pending S04 | `records/s05_verification/`, publication figures |

## Milestone Reports

```{toctree}
:maxdepth: 1

reports/2026-12-07_s01_dr4_benchmark
reports/2026-12-07_s02_selector_and_controls
```
