# Methods & Pipelines

Reproducible methodology, publication-grade workflow flowcharts, and locked YAML
parameter specifications for `bubbletea_dr4`. Every cut and catalog threshold
shown below is audited verbatim against its version-controlled configuration
under `config/runs/`.

---

## 1. End-to-End Discovery & Verification Pipeline

How `bubbletea_dr4` combines Gaia DR4 catalogs, Legacy Survey DR10.1 + unWISE
photometry, and the local-volume isolation mask to discover and verify lonely
UCD candidates within $D < 18\,\mathrm{Mpc}$:

<figure class="flowchart_figure">
<div class="flowchart_frame">

![End-to-end bubbletea_dr4 discovery and verification pipeline flowchart](../../figures/methods/pipeline_overview.png)

</div>
<figcaption>

**Figure 1 — End-to-end `bubbletea_dr4` pipeline.** Data flow top-to-bottom
through four numbered stages: (1) Gaia DR4 v3.5 photometric calibration,
astrometric motion significance, and empirical 49,990-star flux-excess locus
(`s01_v1.yaml`); (2) frozen first-principles selection (`selector_v1.yaml`);
(3) nested HEALPix order-8 local-volume isolation masking (`s03_v1.yaml`,
leaving $14{,}850\,\mathrm{deg}^2$ inside Legacy Survey DR10.1); and (4)
multi-modal verification across Euclid DR1 (`1,428 deg²`), archival spectroscopy,
Gaia DR4 `EPOCH_ASTROMETRY` &amp; `XP` spectra, deblended `102`-channel SPHEREx
`EAZY` $P(z)$, dual-PSF Euclid VIS 2-D structural modeling, and $(M_V, R_e, z)$
phase space. Independent checks (purple dashed) and the stratified
selection-function / Poisson uncertainty model (orange) enter from the right.
TikZ source: `docs/methods/flowcharts/pipeline_overview.tex`.

</figcaption>
</figure>

---

## 2. First-Principles Selection Criteria (`selector_v1`)

Rather than training an opaque classifier on incomplete or biased literature
candidate lists, `src/bubbletea_dr4/selector.py` evaluates six transparent,
hardware-grounded physical layers parameterized by
`config/runs/s02_selector/selector_v1.yaml`:

<figure class="flowchart_figure">
<div class="flowchart_frame">

![Frozen selector_v1 first-principles selection criteria flowchart](../../figures/methods/selector_v1_criteria.png)

</div>
<figcaption>

**Figure 2 — Frozen `selector_v1` selection criteria (`Option D`, with Gaia-only
`Option C` branch).** Numbered steps 1–6 map directly onto the layers in
`config/runs/s02_selector/selector_v1.yaml`. Two-parameter Gaia DR4 sources are
retained at Step 3 to avoid DR3's missingness bias, SEAPipe (`Step 4`) is
applied strictly when finite, and the unWISE $(W1 - W2)_{\mathrm{Vega}}$ AGN
veto (`Step 6`) is conditioned on $W2\ \mathrm{S/N} \ge 5$ and
$(z - W1)_0 > -0.50$ so $6.5''$-PSF $W2$ blends never discard pure old-stellar
UCDs. Outside the Legacy Survey DR10.1 footprint, Step 4 branches into
Gaia-only `Option C` using `spurious_signal` scan-angle ceilings. TikZ source:
`docs/methods/flowcharts/selector_v1_criteria.tex`.

</figcaption>
</figure>

### Frozen Parameter Summary (`selector_v1.yaml`)

| Layer | Parameters & frozen thresholds | Primary physical role |
| --- | --- | --- |
| **L0** | $14.0 \le G_{\mathrm{v3.5}} \le 21.5$; $0.40 \le (G_{\mathrm{BP}}-G_{\mathrm{RP}})_{\mathrm{v3.5}} \le 2.00$; reliable $G$ | Reliable DR4 magnitude & UCD color envelope |
| **L1** | $(z_R \ge 3.0 \text{ or } \epsilon_R \ge 2.0\,\mathrm{mas})$ and $0.30 \le \Delta E^* \le 15.0$ | Marginally extended in AL PSF & BP/RP aperture |
| **L2** | `is_nss_any == False`; $S_{\mathrm{astro}} \le 5.0$ for 6p (retain 2p) | Zero-loss binary veto & extragalactic motion |
| **L1b** | $1.65 \le \texttt{sea\_power\_ratio} \le 2.85$ (null-safe) | DR4 SEAPipe compact-extension corridor |
| **L1c** | $\lvert \texttt{phot\_g\_corr\_exf} \rvert \le 0.85$, $\lvert \texttt{phot\_g\_corr\_ipd} \rvert \le 0.90$ | Gaia-only `Option C` galaxy suppression |
| **L3a/b** | Match $\le 1.5''$; `MASKBITS & 254 == 0`; `SHAPE_R` $\le 0.80''$; $0.35 \le (g-r)_0 \le 0.90$; $0.60 \le (g-z)_0 \le 1.55$ | Compact ground size & $z \approx 0$ old SSP SED |
| **L3c** | $(z - W1)_0 \le -0.15$; $(W1 - W2)_{\mathrm{Vega}} \le 0.50$ if $W2\ \mathrm{S/N} \ge 5$ & $(z-W1)_0 > -0.50$ | Mid-IR AGN & $z > 0.01$ background-galaxy veto |

---

## 3. Euclid DR1 `Option E_core`, Layer L4 Vetoes & DR4 `EPOCH_ASTROMETRY`

To quantify real-sky `Option D` purity and separate genuine $D < 18\,\mathrm{Mpc}$
UCDs from compact $z > 0.08$ background galaxies and faint moving stars, Stages 4–5
cascade `Option D` survivors through Euclid DR1 VIS/NISP (`selector_euclid_v1.yaml`),
Layer L4 archival & SGA-2020 host vetoes, and Gaia DR4 DataLink `EPOCH_ASTROMETRY`:

<figure class="flowchart_figure">
<div class="flowchart_frame">

![Euclid DR1 Option E_core, Layer L4 vetoes, and DR4 EPOCH_ASTROMETRY verification flowchart](../../figures/methods/selector_option_e_and_verification.png)

</div>
<figcaption>

**Figure 3 — Euclid DR1 `Option E_core` (tightened to $e \le 0.18$), Layer L4 archival vetoes, and Gaia DR4
`EPOCH_ASTROMETRY` verification cascade.** Calibrated directly on 864 local pilot
stars and 65 spectroscopically confirmed Fornax UCDs in Euclid DR1 MER-wide,
`Option E_core` retains 93.0% of Option E confirmed UCDs (`44 / 44` at $e \le 0.18$) while rejecting 14/14
DESI $z > 0.09$ compact galaxies and reducing pilot candidates by 28.7× ($1{,}805 \to 63$).
Layer L4 cross-matches DESI DR1 (preserving $v > 250\,\mathrm{km\,s^{-1}}$ `STAR`
entries), SDSS DR18, SIMBAD Harvard TAP, and SGA-2020 ($d < 1.5\,R_{26}$), followed
by transit-level AF1–AF9 `EPOCH_ASTROMETRY` static-extension ($\cos 2\psi, \cos 3\psi$)
vs.\ 5-parameter motion refitting to produce the `12` Gold + `1` Silver shortlist across
`1,428 deg²` (`8` South + `4` North). TikZ source:
`docs/methods/flowcharts/selector_option_e_and_verification.tex`.

</figcaption>
</figure>

---

## 4. Spectrophotometric $P(z)$, Dual-PSF VIS 2-D Modeling & $(M_V, R_e, z)$ Space (Stages 5D–6)

To break the fundamental angular-size degeneracy between local ($D < 18\,\mathrm{Mpc}$)
UCDs ($10\text{–}30\,\mathrm{pc}$) and isolated low-$z$ ($z = 0.08\text{–}0.26$) compact
background galaxies ($0.36\text{–}1.04\,\mathrm{kpc}$; see {doc}`../knowledgebase/intermediate_compact_galaxies`),
Stages 5D and 6 cascade the Gold/Silver shortlist through deblended `0.36–5.0 µm`
spectrophotometry, calibrated multi-template `EAZY` $P(z)$, dual-PSF Euclid VIS 2-D
structural modeling, and continuous $(M_V, R_e\,\mathrm{[pc]}, z)$ phase-space integration:

<figure class="flowchart_figure">
<div class="flowchart_frame">

![Stage 5D-6 SPHEREx 102-ch EAZY P(z), dual-PSF Euclid VIS 2-D modeling, and (M_V, R_e, z) pipeline flowchart](../../figures/methods/stage5d_6_sed_and_2d_verification.png)

</div>
<figcaption>

**Figure 4 — Stage 5D–6 multi-wavelength spectrophotometric $P(z)$, dual-PSF Euclid VIS 2-D modeling, and $(M_V, R_e, z)$ classification pipeline.** Combines `gaiaxpy 3.0`-calibrated Gaia DR4 `MEAN_SPECTRUM_XP` with `spherex_psb` joint neighbor-deblended forced photometry (`102` exact DR1 LVF channels), flat-prior `EAZY` (`APPLY_PRIOR=n`) + `120` BT-Settl stellar models (rejecting biased Euclid DR1 `PHZ` and $z < 0.3$ `SPE` grism redshifts), full-stamp (`FLAG & 0x0F == 0`) dual-PSF (`STAR-PSF` primary vs. `GRID-PSF-VIS` systematic) `AstroPhot` + `imcascade` 6-Gaussian MGE fits, and calibrated 68%/95% $P(z)$ trajectories in $(M_V, R_e\,\mathrm{[pc]}, z)$ space. TikZ source: `docs/methods/flowcharts/stage5d_6_sed_and_2d_verification.tex`.

</figcaption>
</figure>

### Locked Stage 5D–6 Calibration & Modeling Standards

| Component | Verified specification & safeguard | Empirical calibration anchor |
| --- | --- | --- |
| **SPHEREx + XP SED** | `spherex_psb` joint ePSF deblending (`15–45` Euclid+Gaia neighbors); auto-mask blended AllWISE `W1/W2` vs. SPHEREx `3.3 µm` | `SPHEREx(1.8 µm)/Euclid H_E = 1.083` median; proves AllWISE blend on `4812772302714535040` (`175 -> 31 uJy`) |
| **Photo-$z$ $P(z)$** | `eazy==0.8.7` (`tweak_fsps_QSF_12_v3`), `557` exact curves (`102` SPHEREx LVFs), **flat prior (`APPLY_PRIOR=n`)**, `+120` BT-Settl stars | `200` `sdss48k` gals: $\sigma_{\mathrm{NMAD}} = 0.0054$, `70%/91%` cov.; `9` compact gals: $\sigma_{\mathrm{NMAD}} = 0.0109$ (`4.8×` better than Euclid `PHZ`) |
| **Euclid DR1 VIS 2-D** | Full `51×51 px` stamps (`(FLAG & 0x0F) != 0` only; keep informational bits `18/23/24`); **empirical `STAR-PSF` primary** + `GRID-PSF-VIS` systematic (`+7.5%` FWHM bias) | `6 / 6` MW stars `Unresolved_StarLike` ($R_e \le 0.037''$); `48`-trial injections calibrate $R_{e,\min} \approx 0.060''\text{–}0.065''$ (`<1.5%` bias at $0.08''\text{–}0.35''$) |
| **UCD Profile Standard** | Non-parametric `imcascade` 6-Gaussian MGE for accurate total $R_e$; future parametric resolved UCD decompositions use **King core + extended low-$n$/exponential Sérsic envelope** (never single high-$n$ Sérsic alone) | Matches HST two-component UCD structure (Voggel+16 mean $n = 3.82$, Ahn+18, Liu+20) and tracks VIS profiles over `3` decades (`r = 0.05"–1.15"`) |
| **$(M_V, R_e, z)$ Space** | Bandwidth-stretched rest-frame $M_V(z)$ & physical $R_e(z)$ across 68%/95% $P(z)$ (`D = 18 Mpc`, $z_{\mathrm{med}}$, $z_{975}$) in mutually exclusive UCD / cE / Compact Relic / ETG regimes | `4 / 4` clean Fornax UCDs $\to$ `Prime_Local_UCD`; `6 / 6` MW stars $\to$ `Unresolved_Star_or_PSF`; `0 / 13` bright Gold/Silver local UCDs |

---

## 5. Stage 7 All-Sky Extragalactic Lonely-UCD Census & Multi-Tier Gaia Scorer

Stage 7 generalizes the pipeline beyond Legacy Survey and Euclid footprints to the full
uncrowded extragalactic sky (`22,827.9 deg²` down to $G \le 21.5$), replacing blunt Galactic
latitude cuts with an empirical order-6 stellar-density/crowding/dust mask, expanding the
non-redshift-prioritized local host atlas to $D \le 50\,\mathrm{Mpc}$ (`9,816` galaxies), and
replacing single hard Gaia cutoffs with a **transparent, physics-interpretable, multi-tier
Gaia-only scorer** (`src/bubbletea_dr4/gaia_scorer.py`, `s07c_gaia_scorer_v1_1.json`).

```{figure} ../../figures/methods/stage7_allsky_lonely_census.png
:width: 100%
:align: center

**Stage 7 All-Sky Pipeline:** Order-6 Gaia DR4 stellar-density + GaiaUnlimited $M_{10}$ +
SF11 $E(B{-}V)$ mask (Phase 7A), dual-use $D \le 50\,\mathrm{Mpc}$ host atlas & locked Option A
exclusion (Phase 7B), non-circular faint anchor & transparent multi-tier scorer `v1.1` (Phase 7C),
`1,810 deg²` Euclid verification audit (Phase 7D), and full `22,828 deg²` DR4 sweep + 5-survey
cross-match (Phase 7E).
```

### Plain-Language Design of the Multi-Tier Gaia-Only Scorer (`v1.1`)

Because a UCD sits between **unresolved point sources** (Milky Way stars and QSOs) and
**too-extended, elongated background galaxies** ($z > 0.01$), a single linear boundary mixes
opposite physical regimes. Instead, `gaia_scorer.py` evaluates **three separate, auditable
L2-regularized pairwise log-odds scorecards** (simple weighted sums of standardized DR4 shape,
SEAPipe, `spurious_signal`, variability, and `BP − RP` color observables with magnitude-matched
balanced training weights and zero missingness-bonus flags), plus an exact analytic zero-motion
kinematic penalty (leaving 2-parameter astrometry unpenalized):
1. `S_vs_Star`: UCD vs. Milky Way star (zero-motion-invariant shape/color + analytic PM/$\varpi$ penalty);
2. `S_vs_QSO`: UCD vs. extragalactic QSO/AGN (extension + old-SSP color + low variability);
3. `S_vs_Galaxy`: UCD vs. background $z > 0.01$ compact galaxy (compact flux-excess ceiling + scan-angle stability + color).

The three scorecards combine via the smooth "weakest-link" balanced log-odds
$S_{\mathrm{UCD}} = -\log\!\left[\frac{1}{3}(e^{-S_{\mathrm{vs\,Star}}} + e^{-S_{\mathrm{vs\,QSO}}} + e^{-S_{\mathrm{vs\,Galaxy}}})\right]$,
producing flexible bands (**`Tier_1_HighProb`**: $S_{\mathrm{UCD}} \ge 2.346$;
**`Tier_2_Possible`**: $0.828 \le S_{\mathrm{UCD}} < 2.346$; **`Tier_3_LowProb`**: archived).
Every weight is stored in plain JSON (`config/runs/s07_allsky_census/s07c_gaia_scorer_v1_1.json`)
and CSV (`records/s07_allsky_census/s07c2_feature_weights.csv`).

---

## 6. Reproducible Configuration & Figure Standards

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Config</span>
    <span class="claim_title">Locked YAML run specifications</span>
  </div>
  <span class="claim_status">Audited</span>
</div>
<div class="claim_body">

Every stage reads its thresholds exclusively from versioned YAML configs under
`config/runs/`: Stage 1 benchmark (`s01_benchmark/s01_v1.yaml`), frozen Stage 2
selector (`s02_selector/selector_v1.yaml`), and Stage 3 local-volume isolation
mask (`s03_isolation/s03_v1.yaml`). All outputs carry SHA-256 checksums in
`~/data/gaia/storage/manifests/provenance.csv`.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Flowcharts</span>
    <span class="claim_title">TikZ source compilation (<code>tikz-flowcharts</code> standard)</span>
  </div>
  <span class="claim_status">300 dpi PNG</span>
</div>
<div class="claim_body">

Method flowcharts live as standalone TikZ sources under
`docs/methods/flowcharts/` sharing `flowchart_style.tex` (Okabe–Ito role
palette, Latin Modern typography, sentence-case labels, hand-broken lines).
Regenerate all 300 dpi PNGs via:

```sh
uv run python scripts/core/build_method_flowcharts.py
```

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Plots</span>
    <span class="claim_title">Publication-grade data figures (<code>plotting.py</code>)</span>
  </div>
  <span class="claim_status">Font floor &ge; 9 pt</span>
</div>
<div class="claim_body">

Quantitative figures are generated through `src/bubbletea_dr4/plotting.py`
using native LaTeX typography (`text.usetex=True`), Fabio Crameri `cmcrameri`
colormaps, exact 1:1 journal print widths (`3.46 in` / `7.09 in` at 300 dpi
PNG), and programmatic `audit_figure_fonts() >= 9.0 pt` verification.

</div>
</div>

</div>
