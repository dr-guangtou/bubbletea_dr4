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
    <span class="target_meta_label">Imaging + IR</span>
    <span class="target_meta_value">Legacy DR10.1 + unWISE (60.7% sky)</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">Optional Spec</span>
    <span class="target_meta_value">DESI DR1 &amp; SDSS DR18</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">Fast-Track Volume</span>
    <span class="target_meta_value">D &lt; 18 Mpc (closer than Virgo)</span>
  </div>
  <div class="target_meta_item">
    <span class="target_meta_label">Isolation Rule</span>
    <span class="target_meta_value">&gt; max(200 kpc, 1 R_vir) from &gt;0.1 M_MW</span>
  </div>
</div>

## Documentation Hub

::::{grid} 1 1 2 2
:gutter: 3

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

First-principles Gaia DR4 + Legacy/WISE selection layers (`L0`–`L5`), locked
YAML run configs, and DR4 DataLink epoch-astrometry verification methods.
:::

:::{grid-item-card} Evidence & Claims Ledger
:link: evidence/index
:link-type: doc

Traceable registry linking every verified quantitative finding (`E001`+) to
committed `records/` tables, YAML run configs, and SHA-256 provenance receipts.
:::

:::{grid-item-card} Progress Board & Reports
:link: progress/index
:link-type: doc

Stage-by-stage milestone status board (`S00`–`S05`) and chronological dated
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

:::{grid-item-card} Stage 0: Sandbox, Access & Spec Agreement *(Active)*
:link: decisions/d001_clean_dr4_sandbox_and_standards
:link-type: doc

Clean git repo, `note-style` v0.6 HTML portal, live LSDB HATS + authenticated
ESA DR4 TAP verification, M60-UCD1 DR4 smoke check, and PI review of `SPEC.md`.
:::

:::{grid-item-card} Stage 1: DR4 Reference Benchmark & Physics Audit *(Pending)*

Map clean spectroscopically confirmed UCDs and matched star/NSS/QSO/galaxy
controls into Gaia DR4 + Legacy DR10.1; calibrate the DR4 stellar flux-excess
locus and measure every new DR4 extension indicator.
:::

:::{grid-item-card} Stage 2: First-Principles Selector Ablation *(Pending)*

Compare physical Gaia DR4 + Legacy/unWISE selection strategies (Options A–D)
and run positive-control stress tests on Cen A (3.8 Mpc), Sombrero (9.6 Mpc),
and M60 (16.7 Mpc).
:::

:::{grid-item-card} Stage 3: Local-Volume Isolation Map & Sky Mask *(Pending)*

Assemble the $D \le 30\,\mathrm{Mpc}$ massive-galaxy census ($> 0.1\,M_{\star,\mathrm{MW}}$
or $0.1\,L_{K_s,\mathrm{MW}}$) and build the verified HEALPix lonely-sky mask
excluding the MW disk, LMC/SMC, Local Group, and major clusters.
:::

:::{grid-item-card} Stage 4: Pilot-to-Footprint Lonely UCD Search *(Pending)*

Validate on a 200–500 deg² high-latitude pilot patch, then scale via
checkpointed HEALPix execution across the full unmasked Legacy DR10.1 footprint.
:::

:::{grid-item-card} Stage 5: Multi-Modal Verification & Publication *(Pending)*

DESI/SDSS/NED cross-checks, Gaia DR4 DataLink `EPOCH_ASTROMETRY` scan-angle
tests, `MEAN_SPECTRUM_XP` SED checks, Legacy DR10/DR11 cutout vetting, and
selection-function modeling $P_{\mathrm{det}}(M_V, R_e, D)$.
:::

::::

## Quick Build Commands

Build the static HTML documentation from the repository root with warnings
treated as errors:

```sh
uv sync --locked
uv run --locked sphinx-build -E -W --keep-going -b html docs _build/html
uv run python -m http.server 8772 --directory _build/html --bind 127.0.0.1
```

The single entry point is `_build/html/index.html`.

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
