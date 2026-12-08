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
multi-modal verification across archival spectroscopy, Gaia DR4
`EPOCH_ASTROMETRY`, `XP` spectra, and multi-scale cutouts. Independent checks
(purple dashed) and the stratified selection-function / Poisson uncertainty
model (orange) enter from the right. TikZ source:
`docs/methods/flowcharts/pipeline_overview.tex`.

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

**Figure 3 — Euclid DR1 `Option E_core`, Layer L4 archival vetoes, and Gaia DR4
`EPOCH_ASTROMETRY` verification cascade.** Calibrated directly on 864 local pilot
stars and 65 spectroscopically confirmed Fornax UCDs in Euclid DR1 MER-wide,
`Option E_core` retains 93.0% of Option E confirmed UCDs while rejecting 14/14
DESI $z > 0.09$ compact galaxies and reducing pilot candidates by 28.7× ($1{,}805 \to 63$).
Layer L4 cross-matches DESI DR1 (preserving $v > 250\,\mathrm{km\,s^{-1}}$ `STAR`
entries), SDSS DR18, SIMBAD Harvard TAP, and SGA-2020 ($d < 1.5\,R_{26}$), followed
by transit-level AF1–AF9 `EPOCH_ASTROMETRY` static-extension ($\cos 2\psi, \cos 3\psi$)
vs.\ 5-parameter motion refitting. TikZ source:
`docs/methods/flowcharts/selector_option_e_and_verification.tex`.

</figcaption>
</figure>

---

## 4. Reproducible Configuration & Figure Standards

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
