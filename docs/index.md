# `bubbletea_dr4` Documentation

Central HTML documentation hub for the **`bubbletea_dr4`** research framework:
a general-purpose **Gaia DR4** + wide-field imaging (**Legacy Surveys DR10.1 +
unWISE**) pipeline for discovering and characterizing Ultra-Compact Dwarf
(UCD) galaxies in the local Universe ($D \lesssim 30\,\mathrm{Mpc}$), with a
fast-track Science Case 1 targeting **"lonely" UCDs** closer than the Virgo
Cluster ($D < 18\,\mathrm{Mpc}$).

<div class="target_meta_strip">
  <div class="target_meta_item">
    <span class="target_meta_label">Primary Survey</span>
    <span class="target_meta_value">Gaia DR4 (J2017.5 · 66 mo)</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">Optical + Space IR</span>
    <span class="target_meta_value">Legacy DR10.1 + Euclid DR1 + SPHEREx</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">Archival Spec</span>
    <span class="target_meta_value">DESI DR1, SDSS DR18 &amp; SIMBAD</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">All-Sky Lonely Footprint</span>
    <span class="target_meta_value">22,828 deg² (D ≤ 40 Mpc, ≥9.5)</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">Isolation Rule</span>
    <span class="target_meta_value">&gt; max(200 kpc, 1 R_vir) (+1.5 R_vir)</span>
  </div>
</div>

## Documentation Hub

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Interactive UCD & cE Candidate Atlas
:link: atlas/candidate_atlas.html
:link-type: url

Self-contained visual console for all **17 active lonely UCD & M32-like cE candidates**:
3-color Euclid DR1 + Legacy DR10 cutouts, 102-ch SPHEREx SEDs, DESI 1-D spectra,
nearby massive host proximity radar, and direct Legacy Survey viewer links.
:::

:::{grid-item-card} Knowledgebase & DR4 Physics
:link: knowledgebase/index
:link-type: doc

First-principles Gaia DR4 hardware and reduction notes (linked with `gaia_fun`),
UCD size-luminosity priors, and multi-wavelength contaminant separation physics.
:::

:::{grid-item-card} Data Organization
:link: data/index
:link-type: doc

External storage layout under `~/data/gaia/storage/`, LSDB HATS + ESA TAP
dual-backend architecture, and SHA-256 provenance manifests.
:::

:::{grid-item-card} Methods & Pipelines
:link: methods/index
:link-type: doc

First-principles Gaia DR4 + Legacy/WISE selection (`L0`–`L4`), Euclid `Option E_core`,
DR4 `EPOCH_ASTROMETRY`, `102`-ch SPHEREx `EAZY` $P(z)$, and dual-PSF VIS 2-D modeling.
:::

:::{grid-item-card} Evidence & Claims Ledger
:link: evidence/index
:link-type: doc

Traceable registry linking every verified quantitative finding (`E001`–`E040`) to
committed `records/` tables, YAML/JSON run configs, and SHA-256 provenance receipts.
:::

:::{grid-item-card} Progress Board & Reports
:link: progress/index
:link-type: doc

Stage-by-stage milestone status board (`S00`–`S10`) and chronological dated
analysis reports across the multi-stage auto-research run.
:::

:::{grid-item-card} Architecture Decisions
:link: decisions/index
:link-type: doc

Numbered architectural and scientific decision records starting with
{doc}`decisions/d001_clean_dr4_sandbox_and_standards`.
:::

::::

## Staged Auto-Research Roadmap

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Stage 0: Sandbox, Access & Spec Agreement *(Done)*
:link: decisions/d001_clean_dr4_sandbox_and_standards
:link-type: doc

Clean git repo, `note-style` v0.6 HTML portal, live LSDB HATS + authenticated
ESA DR4 TAP verification, M60-UCD1 DR4 smoke check, and PI approval of Stages 1–3.
:::

:::{grid-item-card} Stage 1: DR4 Reference Benchmark & Physics Audit *(Done)*
:link: progress/reports/2026-12-07_s01_dr4_benchmark
:link-type: doc

285 unique spectroscopically confirmed DR4 UCDs vs. 5,999 matched controls;
49,990-star DR4 flux-excess locus; SEAPipe (`AUC 0.99`), `spurious_signal`, and
Legacy/unWISE physics audit (`E001`–`E005`).
:::

:::{grid-item-card} Stage 2: First-Principles Selector & Controls *(Done)*
:link: progress/reports/2026-12-07_s02_selector_and_controls
:link-type: doc

Frozen `selector_v1` (`Option D`: 74.1% Legacy-covered recall, 0 NSS, 0 QSOs,
98.1% compact-galaxy rejection) validated live on Cen A ($+14.4\sigma$),
M104 ($+10.5\sigma$), and M60 ($+7.8\sigma$) (`E006`–`E009`).
:::

:::{grid-item-card} Stage 3: Local-Volume Isolation Map & Sky Mask *(Done)*
:link: progress/reports/2026-12-07_s03_isolation_mask
:link-type: doc

1,734 massive galaxies + 754 groups ($D \le 30\,\mathrm{Mpc}$) on HEALPix order-8
intersected with Legacy DR10.1 MOC: **14,850 deg²** clean lonely sky and
$G$-stratified Stage 4 forecast (`E010`–`E012`).
:::

:::{grid-item-card} Stage 4A–4B: Euclid Pilot & All-Sky Bright Search *(Done)*
:link: progress/reports/2026-12-08_s04b_bright_allsky_search
:link-type: doc

`327.3 deg²` Euclid-South pilot + Fornax-calibrated `Option E_core` (28.7× purity),
plus full `14,850.2 deg²` bright ($G \le 20.0$) sweep (`5,134` Option D $\to$
`3,031` L4 unvetoed; `14` Euclid `Option E_core`; `E013`–`E016`).
:::

:::{grid-item-card} Stage 5: Bright DR4 Verification, SPHEREx & Space Density *(Done — Bright Tier)*
:link: progress/reports/2026-12-08_s05_bright_verification_and_density
:link-type: doc

Calibrated DR4 `EPOCH_ASTROMETRY` (`11/12` UCDs vs. `0/12` stars/NSS), Euclid-North
$\times$ DESI $\times$ SDSS audit (`351.8 deg²`), **`12` Gold** (`8` S + `4` N, `e <= 0.18`),
`XP` + deblended SPHEREx spectrophotometry, and space-density constraint (`E017`–`E020`).
:::

:::{grid-item-card} Stage 6: Calibrated $P(z)$, Dual-PSF VIS 2-D & $(M_V, R_e, z)$ *(Done)*
:link: progress/reports/2026-12-09_s06_photoz_and_2d_structure
:link-type: doc

Exact `102`-ch SPHEREx LVF flat-prior `EAZY` $P(z)$ ($\sigma_{\mathrm{NMAD}} = 0.0109$),
Euclid `PHZ`/`RGS` audit, dual-PSF VIS 2-D modeling (`+7.5%` PSF bias; $0.06''$ floor),
and $(M_V, R_e, z)$ census (`0/13` local UCDs; `10` compact-galaxy contaminants; `E021`–`E024`).
:::

:::{grid-item-card} Stage 7: All-Sky Lonely-UCD Census & Dual-Use Host Atlas *(Done)*
:link: progress/reports/2026-12-10_s07_allsky_lonely_census
:link-type: doc

Order-6 Gaia density/crowding/dust mask (`26,970 deg²`), `9,816`-host $D \le 50\,\mathrm{Mpc}$
atlas (`22,828 deg²` locked lonely sky), Gaia scorer `v1.2+` (`AUC 0.971`), QSO 1-D audit,
all-sky sweep (`163,390` Tier 1), and Phase 7F Top 3 full-depth SPHEREx UCDs (`E025`–`E031`).
:::

:::{grid-item-card} Stage 8: Faint Euclid Expansion & $G \le 21.5$ UCD Space Density *(Done)*
:link: progress/reports/2026-12-11_s08_faint_density_and_euclid_expansion
:link-type: doc

Exhaustive Tier 2 (`45`) & next-tier Euclid/NIR-SPHEREx expansion (`+2` new premier lonely UCDs
in North & South; `5` total premier + `1` marginal) and faint ($G \le 21.5$, $D \le 30\,\mathrm{Mpc}$)
lonely-UCD space-density constraint (`V_eff = 1,908 Mpc³`, 95% UL `< 5.51e-3 Mpc⁻³`; `E032`–`E033`).
:::

:::{grid-item-card} Stage 9: Lonely M32-Like Compact Elliptical (`cE`) Census *(Done)*
:link: progress/reports/2026-12-12_s09_lonely_ce_m32_census
:link-type: doc

Cleaned `42,925`-host 3-D isolation catalog (`2MRS` + Stage 7B, $z \le 0.035$), all-sky Track 1
DESI DR1 spec audit (**`6`** confirmed: `3` Passive + `3` PSB), and Track 2 `1,809.5 deg²`
Euclid DR1 + 102-ch SPHEREx sweep (**`5`** Gold/Silver; **`11`** brand-new lonely `cE`s; `E034`–`E036`).
:::

:::{grid-item-card} Stage 10: Lonely `cE` Space Density & Completeness *(Done)*
:link: progress/reports/2026-12-13_s10_lonely_ce_space_density
:link-type: doc

Exact Order-9/Order-8 Euclid (`1,605.2 deg²`) & DESI (`8,869.3 deg²`) areas, MC $f_{\mathrm{lonely,3D}}(z)$
(`0.892`/`0.958`) + 2MRS sensitivity (`-3.9%`), empirical Track 2 & Track 1 completeness, and
lonely `cE` density (**`1.43 × 10⁻⁴ Mpc⁻³`** full box; **`7.12 × 10⁻⁵`** Passive+PSB; `0.83×–1.65×` Track 1/2 agreement; `E037`–`E040`).
:::

::::

## Quick Build Commands

Build the static HTML documentation from the repository root with warnings
treated as errors:

```sh
export UV_PROJECT_ENVIRONMENT="$HOME/data/gaia/venvs/bubbletea_dr4"
uv sync --locked
rm -rf _build && uv run --locked sphinx-build -E -W --keep-going -b html docs _build/html
uv run python -m http.server 8772 --directory _build/html --bind 127.0.0.1
```

The single entry point is `_build/html/index.html`. Pushes to `main` automatically
rebuild and publish this site to GitHub Pages at
[dr-guangtou.github.io/bubbletea_dr4](https://dr-guangtou.github.io/bubbletea_dr4/)
via `.github/workflows/docs.yml`.

```{toctree}
:maxdepth: 2
:hidden:
:caption: Research & Analysis

knowledgebase/index
data/index
methods/index
progress/index
evidence/index
decisions/index
```

```{toctree}
:maxdepth: 1
:hidden:
:caption: Project Context

SPEC
integrity_checklist
todo
lessons
```
