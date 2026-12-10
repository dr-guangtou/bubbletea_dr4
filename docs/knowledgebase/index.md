# Knowledgebase & Gaia DR4 Physics

Technical reference notes grounding `bubbletea_dr4`'s first-principles
selection in Gaia DR4 hardware, Euclid DR1 / SPHEREx spectrophotometry, UCD
structural astrophysics, and compact-galaxy contamination physics. Primary DR4
paper summaries live in the companion `gaia_fun` repository
(`docs/extragalactic/extended_sources.md`, `docs/core/astrometry.md`,
`docs/core/photometry.md`, `docs/core/non_single_stars.md`, and
`docs/release/known_issues.md`).

## Project Reference Notes

```{toctree}
:maxdepth: 1

intermediate_compact_galaxies
```

## Core Physics Anchors Verified in Stages 1–6

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">KB-01</span>
    <span class="claim_title">Gaia DR4 Marginally Resolved Sources &amp; SEAPipe</span>
  </div>
  <span class="claim_status">Verified (S01&ndash;S02)</span>
</div>
<div class="claim_body">

Physical UCDs ($R_e \sim 10\text{–}100\,\mathrm{pc}$ at $D \lesssim 30\,\mathrm{Mpc}$, $\theta_e \sim 0.06''\text{–}0.40''$)
excite Gaia DR4 along-scan PSF mismatch (`astrometric_gof_al`, `astrometric_excess_noise`),
BP/RP aperture excess above the 49,990-star empirical locus ($\Delta E^* \in [0.3, 15.0]$),
and the DR4 SEAPipe compact-extension corridor (`sea_power_ratio` $\in [1.65, 2.85]$, `AUC = 0.99`),
while remaining `0%` in DR4 Non-Single Stars (`is_nss_any == False`). See
{doc}`../progress/reports/2026-12-07_s01_dr4_benchmark`.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">KB-02</span>
    <span class="claim_title">Gaia DR4 Epoch Astrometry &amp; Scan-Angle Harmonics</span>
  </div>
  <span class="claim_status">Verified (S05A)</span>
</div>
<div class="claim_body">

Using AF1–AF9 along-scan transit residuals (excluding Sky Mapper index 0 per Hernández et al. 2026),
fitting static scan-angle harmonics ($\cos 2\psi, \sin 2\psi, \cos 3\psi, \sin 3\psi$; Model $M_2$)
against 5-parameter astrometric motion ($M_1/M_3$) separates static resolved UCDs (`11 / 12` passed)
from moving stars and DR4 NSS binaries (`12 / 12` rejected). See
{doc}`../progress/reports/2026-12-08_s05_bright_verification_and_density`.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">KB-03</span>
    <span class="claim_title">Two-Component UCD Profiles &amp; Euclid VIS PSF Calibration</span>
  </div>
  <span class="claim_status">Verified (S06C)</span>
</div>
<div class="claim_body">

High-resolution HST imaging (Voggel et al. 2016, mean single-Sérsic $n = 3.82$; Ahn et al. 2018;
Liu et al. 2020) and our Euclid DR1 VIS 2-D modeling show that luminous stripped-nucleus UCDs are
**two-component systems** (a dense King/nuclear core plus an extended low-$n$/exponential stellar
envelope). Non-parametric `imcascade` 6-Gaussian MGE tracks these profiles cleanly over three
decades in surface brightness (`r = 0.05"–1.15"`), while pairing `GRID-PSF-VIS` (`0.194"` median FWHM)
with empirical in-tile `STAR-PSF` stacks (`0.208"`, `+7.5%` wider) anchors the VIS resolution floor at
$R_{e,\min} \approx 0.060''\text{–}0.065''$.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">KB-04</span>
    <span class="claim_title">Intermediate-Mass Compact Galaxy Contaminants</span>
  </div>
  <span class="claim_status">Reference Note</span>
</div>
<div class="claim_body">

Isolated $z = 0.086\text{–}0.258$ compact quiescent and post-starburst galaxies
($\log M_* \approx 9.4\text{–}10.6$, $R_e \approx 0.36\text{–}1.04\,\mathrm{kpc}$, $\theta_e = 0.14''\text{–}0.25''$)
are the dominant background contaminant in bright lonely-UCD searches and are systematically missed
by SDSS/DESI fiber surveys. Read the full contamination &amp; spin-off note in
{doc}`intermediate_compact_galaxies`.

</div>
</div>

</div>
