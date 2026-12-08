# Scientific Integrity & Review Checklist

Astrophysics-adapted verification gates for `bubbletea_dr4`, adapted from the
7-mode AI research failure taxonomy (Lu et al. 2026, *Nature* 651, 914–919)
and aligned with `muse_fun` and `star_forming_clusters` evidence-chain
practices.

:::{note}
**When to run this checklist**: At the close of every science stage
(`S01`–`S05`), before promoting any quantitative result into the
{doc}`evidence/index` ledger, and before drafting manuscript claims. Every mode
must be explicitly resolved (`CLEAR`, `FIXED`, or `OVERRIDDEN` with written
rationale).
:::

## The 7-Mode Blocking Integrity Gate

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Mode 1</span>
    <span class="claim_title">Implementation bug passing self-review</span>
  </div>
  <span class="claim_status">Blocking gate</span>
</div>
<div class="claim_body">

**Astrophysics manifestation:** 19-digit Gaia `source_id` rounded via `float64`,
DR3-to-DR4 epoch/column mismatch, missed `dr3_neighbourhood` split, dropped
`unreliable_astrometry IS NULL` rows, or un-masked $< 0.12''$ DR4 duplicates.

**Mandatory check:** Verify `int64`/string IDs, unit tests passing, exact DR4
column provenance (`astrometry_origin`, `g_photometry_origin`), and zero silent
tile failures.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Mode 2</span>
    <span class="claim_title">Hallucinated citation</span>
  </div>
  <span class="claim_status">Blocking gate</span>
</div>
<div class="claim_body">

**Astrophysics manifestation:** Non-existent paper, wrong year/journal/DOI, or
misattributed DR4 paper claim.

**Mandatory check:** Verify every citation directly against
`gaia_fun/docs/references/` or ADS/arXiv before adding to `docs/` or
manuscripts.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Mode 3</span>
    <span class="claim_title">Hallucinated experimental result</span>
  </div>
  <span class="claim_status">Blocking gate</span>
</div>
<div class="claim_body">

**Astrophysics manifestation:** Quoting a recall, false-positive rate, sky area,
or candidate count not backed by a saved artifact.

**Mandatory check:** Every number in reports and papers must trace to a
committed CSV in `records/` (plus SHA-256 receipt in
`~/data/gaia/storage/manifests/provenance.csv`).

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Mode 4</span>
    <span class="claim_title">Shortcut reliance</span>
  </div>
  <span class="claim_status">Blocking gate</span>
</div>
<div class="claim_body">

**Astrophysics manifestation:** A selector working only because of 2-parameter
missingness flags, unconfirmed literature candidate leakage, or one arbitrary
threshold.

**Mandatory check:** Run explicit ablations across $G$, $R_e$, $D$,
`astrometric_params`, and control cohorts; verify positive controls at 3.8,
9.6, and 16.7 Mpc.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Mode 5</span>
    <span class="claim_title">Bug-as-insight reframing</span>
  </div>
  <span class="claim_status">Blocking gate</span>
</div>
<div class="claim_body">

**Astrophysics manifestation:** Interpreting a blended double star, Legacy
diffraction spike, flat placeholder JPEG, or $z \approx 0.1$ compact red galaxy
as an "exotic lonely UCD".

**Mandatory check:** Treat every candidate as a contaminant or artifact until
cleared by Legacy DR10/DR11 cutouts, WISE colors, DESI/SDSS spectra, and DR4
`EPOCH_ASTROMETRY` / `XP` checks.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Mode 6</span>
    <span class="claim_title">Methodology fabrication</span>
  </div>
  <span class="claim_status">Blocking gate</span>
</div>
<div class="claim_body">

**Astrophysics manifestation:** Prose describing cuts, sky masks, or isolation
radii that differ from the executed YAML run config.

**Mandatory check:** Cross-check every Methods statement verbatim against
`config/runs/<stage>/<run>.yaml` and `provenance.csv`.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Mode 7</span>
    <span class="claim_title">Frame-lock at early stage</span>
  </div>
  <span class="claim_status">Blocking gate</span>
</div>
<div class="claim_body">

**Astrophysics manifestation:** Over-committing to one DR4 indicator (e.g.,
`sea_env_flag` or `ipd_frac_high_gof`) or to finding lonely UCDs vs. deriving a
clean upper limit.

**Mandatory check:** Run explicit **Devil's Advocate** stress tests comparing
competing DR4 indicators and testing null/false-positive hypotheses on random
sky patches.

</div>
</div>

</div>

## Claim–Evidence Traceability (Material Passport)

Before a quantitative finding enters {doc}`evidence/index` or a manuscript
draft, record four items:

1. **Exact claim & value** (with uncertainty and units).
2. **Evidence artifact**: committed `.record_badge` path in `records/` (plus
   SHA-256 receipt in `~/data/gaia/storage/manifests/provenance.csv` if backed
   by an external file).
3. **Producing provenance**: script path, locked YAML run config, and Git
   commit hash.
4. **Stress-test status**: sensitivity checks and Devil's Advocate alternatives
   tested against it.
