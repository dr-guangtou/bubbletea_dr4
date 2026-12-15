# BubbleTea DR4 — Scientific & Technical Specification

**Status:** Draft v0.1 — awaiting Principal Investigator approval before Stage 1 execution  
**Date:** 2026-12-07  
**Knowledgebase references:** `gaia_fun` (Gaia DR4, released 2026-12-02) and legacy `bubbletea` (DR3 lessons & literature provenance)

---

## 1. Mission & General-Purpose Framework Architecture

BubbleTea DR4 is a **general-purpose research framework** for discovering,
characterizing, and statistically analyzing **Ultra-Compact Dwarf (UCD)
galaxies** across the local Universe ($D \lesssim 30$ Mpc) by combining
**Gaia DR4** astrometry, photometry, image-parameter/environment diagnostics,
and epoch data with wide-field imaging (**Legacy Surveys DR10.1 + unWISE**)
and optional spectroscopy (**DESI DR1**, **SDSS DR18**).

The architecture separates **reusable core science modules** from **specific
science cases**:

* **Core framework (`src/bubbletea_dr4/`, `scripts/core/`):**
  1. Resilient multi-mirror Gaia DR4 + Legacy Survey + spectroscopic data access.
  2. Clean, provenance-verified **spectroscopically confirmed UCD** reference
     catalog (strictly excluding unconfirmed literature candidates).
  3. **First-principles physical UCD selector** built from Gaia DR4 hardware,
     window geometry, and data-reduction physics + UCD size/luminosity priors.
  4. Multi-wavelength optical + WISE morphology/SED filtering and visual/epoch
     verification tools.
  5. Completeness and contamination modeling as a function of $(M_V, R_e, D, |b|)$.
* **Science Case 1 — "Lonely" UCDs (Active Fast-Track):**
  * Systematic search for isolated UCDs closer than the Virgo Cluster
    ($D < 18$ Mpc) far from any massive galaxy halo.
  * Because a lonely UCD has no host-centered radial overdensity to average
    over, individual-object purity is paramount; this forces our Gaia DR4 +
    imaging + epoch-data verification pipeline to reach publication quality
    early.
* **Science Case 2 — Host-Centered UCD Systems (Subsequent Phase):**
  * Apply the same validated DR4 core selector to radial profiles around nearby
    galaxies ($D < 30$ Mpc) to measure UCD excesses, radial distributions, and
    correlations with host mass, morphology, and environment.

---

## 2. Background Knowledge & First-Principles Gaia DR4 Physics

### 2.1 Physical Regime of Target UCDs ($D < 18$ Mpc Fast-Track)

Classic UCDs bridge massive globular clusters and compact early-type galaxies
(likely a mix of stripped galaxy nuclei and the most massive star clusters):

* **Luminosity:** $M_V \approx -10.5$ to $-13.5$ (extreme systems to $-14.2$;
  $M_* \sim 2\times 10^6$ to $10^8\,M_\odot$).
* **Half-light radius:** $R_e \approx 10$ to $100$ pc.
* **Stellar population:** Predominantly old ($\gtrsim 8$ Gyr), passive,
  metal-poor to solar-metallicity stellar systems (no strong emission lines or
  warm AGN dust torus).
* **Observed appearance at $D = 4$–$18$ Mpc** (distance modulus $\mu = 28.0$–$31.3$):
  * **Apparent magnitude:** $G \approx 15.5$–$20.5$ (with $M_V = -11$ giving
    $G \approx 17.5$ at 5 Mpc, $19.0$ at 10 Mpc, $20.3$ at 18 Mpc).
  * **Angular size:** $\theta_e \approx 0.206''\,(R_e/\text{pc})\,(D/\text{Mpc})^{-1}$:
    * $R_e = 10$ pc: $0.52''$ (4 Mpc), $0.21''$ (10 Mpc), $0.11''$ (18 Mpc).
    * $R_e = 50$ pc: $2.58''$ (4 Mpc), $1.03''$ (10 Mpc), $0.57''$ (18 Mpc).

### 2.2 Gaia DR4 Hardware & Reduction Physics (from `gaia_fun`)

Gaia's Astrometric Field (AF) has an along-scan resolution of **$\approx 180$
mas** and fits a point-spread function (PSF) to narrow 1D scan windows, while
the Sky Mapper (SM) spans $\sim 2.5''$ and the BP/RP prism windows integrate
flux over a much larger $\sim 3.5'' \times 2.1''$ region. Over DR4's **66-month
(5.28 yr) baseline** (epoch J2017.5), a marginally resolved UCD
($\theta_e \approx 0.1''$–$1.5''$) violates the point-source model in four
physically distinct ways:

1. **Along-scan PSF mismatch & astrometric goodness-of-fit:**
   * `astrometric_gof_al` ($z_R$, expected $N(0,1)$ for point sources) replaces
     DR3's removed `astrometric_excess_noise_sig`. Values $z_R \gg +3$ indicate
     a bad single-star fit.
   * `astrometric_excess_noise` ($\epsilon_R$, rescaled in DR4) measures the
     angular scale of the mismatch once $z_R \gtrsim 3$–$5$.
   * Note: `ruwe` is redefined in DR4 and is null for 2-parameter (2p) and
     non-AGIS (`astrometry_origin != 'all_source_astrometry'`) solutions.
2. **Image Parameter Determination (IPD) & SEAPipe 2D reconstruction (NEW in DR4):**
   * `ipd_frac_high_gof` (**new in DR4**): percentage of single-peak transits
     whose PSF fit is too poor — directly sensitive to marginally resolved
     single sources!
   * `ipd_frac_multi_peak` & `ipd_frac_odd_win`: distinguish a clean single
     extended UCD (low multi-peak, low odd-window) from resolved double stars,
     blends, or crowded neighbors.
   * `ipd_gof_harmonic_amplitude`: measures scan-angle modulation of the IPD
     fit; round/oblate UCDs ($b/a \gtrsim 0.7$) have lower harmonic modulation
     than edge-on disks or close binaries of comparable $z_R$.
   * **`sea_env_flag` (new in DR4, from SEAPipe)** in `all_source_flags` /
     `gaia_dr4_all_source`: `0` = single point source, `1` = multiple sources,
     **`2` = extended primary**, **`3` = extended primary with companions**;
     accompanied by `sea_power_ratio` and `sea_power_fraction`.
   * **`blended` (new in DR4):** `0` = unblended transits only; `1` = blended
     only; `2` = mixed (poorer quality).
3. **Window-vs-PSF aperture flux excess (Gaia's internal curve of growth):**
   * DR3's `phot_bp_rp_excess_factor` column is **removed in DR4**.
   * We compute $E_{\mathrm{raw}} = (F_{BP} + F_{RP}) / F_G$ directly from
     `phot_bp_mean_flux`, `phot_rp_mean_flux`, `phot_g_mean_flux` (checking
     `g_photometry_origin` and `colour_origin`) and subtract an empirically
     calibrated **DR4 stellar color locus** $E_{\mathrm{star}}(G_{BP}-G_{RP}, G)$
     to obtain the color-corrected excess $\Delta E^*$.
   * For a UCD, extended light outside the $0.18''$ G-band PSF core is captured
     by the larger BP/RP windows, producing $\Delta E^* > 0$.
4. **Astrometry, Non-Single Stars (NSS), & Scan-Angle Variability (with DR4 caveats):**
   * All full solutions in DR4 are **6-parameter** (`astrometric_params = 95`)
     or **2-parameter** (`astrometric_params = 3`, position only). Acceptance
     was relaxed ($N_{\mathrm{vpu}} \ge 8$, $\sigma_{5d,\max} < 50$ mas), with
     24% of 6p solutions (mostly $G \gtrsim 20$) flagged
     `unreliable_astrometry = true`.
   * **Crucial extended-source caveat (Ducourant et al. 2026 & BubbleTea DR3
     lesson):** Marginally resolved extragalactic sources can suffer **spurious
     parallax and proper motion** (galaxies up to 30 mas / 100 mas/yr) caused
     by scan-angle-dependent centroid shifts! Therefore:
     * A hard $3\sigma$ parallax/PM cut MUST NOT be applied blindly without
       evaluating completeness vs. `astrometric_gof_al` and `unreliable_astrometry`.
     * **New DR4 superpower — Epoch Astrometry (`EPOCH_ASTROMETRY` via
       DataLink):** For top candidates with apparent proper motion or parallax,
       we can test directly whether per-transit along-scan residuals correlate
       with **scan angle $\psi$** (static extended object) rather than **time
       $t$** (true stellar proper motion) or **parallax factor**!
     * **New DR4 superpower — Scan-Angle Spurious Variability (`spurious_signal`):**
       Static extended sources exhibit high $|\text{phot\_g\_corr\_ipd}|$ /
       $|\text{phot\_g\_corr\_exf}|$ (scan-angle-locked apparent flux changes),
       whereas QSOs/AGN vary stochastically in time (`vari_agn`, uncorrelated
       with scan angle).
   * **Binary/NSS rejection:** DR4 provides 5.90M `nss_two_body_orbit`, 3.37M
     `nss_acceleration_astro`, 22.83M `nss_resolved_pair`, and 16.7k
     `nss_multiple_orbits` solutions. Any match is a strong stellar-binary veto
     (remembering the DR4 known issue that ~3M NSS sources have null parallax/PM
     in `gaia_source` and must be checked via `astrometry_origin` and the NSS
     tables directly).
   * **Known DR4 pitfalls to guard against:**
     * 118,920 duplicate pairs $< 120$ mas still remain in `gaia_source` —
       deduplicate within $0.12''$.
     * Subtract `tentative_parallax_bias` (quasar median $-46\,\mu\text{as}$),
       noting the $\sim 100\,\mu\text{as}$ negative parallax bias of
       structure-selected extragalactic sources.
     * Add $+0.0036$ mag to archive $G$ and $+0.0060$ mag to $G_{BP}$ for the
       official v3.5 Vega system (fluxes in $\text{e}^-\,\text{s}^{-1}$ need no
       correction).
     * Never use `gaiadr4.galaxy_candidates` as a UCD veto (in DR3, 42% of
       testable confirmed UCDs appeared in `galaxy_candidates`!).

---

## 3. Data Access, Imaging, & Ancillary Data Strategy

### 3.1 Gaia DR4 (Resilient Dual-Backend Strategy)

To avoid ESA archive timeouts during peak post-release load, we use a
**dual-backend architecture** verified live on 2026-12-07:

1. **Primary bulk & regional backend — LSDB HATS (`https://data.lsdb.io/hats/`):**
   * `gaia_dr4` (`gaia_source`, 2.00B rows, J2017.5, indexed by `source_id`)
   * `gaia_dr4_all_source` (2.79B rows — **pre-merged** `all_source_astrometry` +
     `all_source_photometry` + `all_source_flags`, including `sea_env_flag` and
     flux columns!)
   * `gaia_dr4_dr3_neighbourhood` (exact DR3 $\leftrightarrow$ DR4 ID mapping)
   * `gaia_dr4_nss_two_body_orbit`, `gaia_dr4_nss_acceleration_astro`,
     `gaia_dr4_nss_resolved_pair`, `gaia_dr4_nss_multiple_orbits`
   * `gaia_dr4_vari_summary`, `gaia_dr4_vari_classifier_result`
   * `gaia_dr4_xp_continuous_mean_spectrum`
   * Fallback mirror: SLAC HATS mirror (`http://slac.data.lsdb.io:10942/lsdb/gaia_dr4`)
     or ESA CDN bulk VOParquet (`https://cdn.gea.esac.esa.int/Gaia/gdr4/`).
2. **Authoritative ESA Gaia Archive TAP + DataLink (`https://gea.esac.esa.int/`):**
   * Authenticated with `ESA_DATA_USER` / `ESA_DATA_PASS` from `~/.zprofile`
     (verified `HTTP 200` on 2026-12-07; unlimited rows, 120-min async jobs,
     5,000 sources per DataLink batch).
   * Used for tables not yet mirrored in LSDB HATS (`galaxy_candidates`,
     `qso_candidates`, `gaia_crf4`, `spurious_signal`, `vari_agn`) and for
     **DataLink** retrieval of `EPOCH_ASTROMETRY`, `EPOCH_PHOTOMETRY`, and
     `MEAN_SPECTRUM_XP` on top candidates.
   * Note: `gaia.aip.de` was under maintenance on 2026-12-07; re-check later as
     a secondary TAP mirror if needed.

### 3.2 Wide-Field Imaging & Infrared Photometry (Legacy Surveys + WISE)

* **Primary catalog:** **Legacy Surveys DR10.1** via LSDB HATS
  (`https://data.lsdb.io/hats/legacysurvey_dr10.1`), covering **60.7% of the
  sky (~25,050 deg²)** — the largest released homogeneous Tractor footprint
  (2.83B rows).
* **Built-in forced unWISE photometry:** Every DR10.1 Tractor row already
  includes optical $g, r, i, z$ + forced **unWISE $W1, W2, W3, W4$** fluxes,
  inverse variances, Milky Way dust transmissions (`MW_TRANSMISSION_*`, `EBV`),
  and parametric morphology (`TYPE`, `SHAPE_R`, `SHAPE_E1/E2`, `SERSIC`,
  `DCHISQ`, `FRACFLUX_*`, `MASKBITS`, `PSFSIZE_*`).
* **Visual inspection cutouts:** Legacy Survey Sky Viewer JPEG/FITS cutouts
  (DR10 / DR11 layers where available), checked automatically for flat/empty
  placeholder tiles.
* **Why Legacy + WISE is essential for lonely UCDs:**
  * **Morphology (`TYPE`, `SHAPE_R`, `SERSIC`, `FRACFLUX`):** Rejects clearly
    resolved $z \sim 0.02$–$0.3$ background galaxies (`SHAPE_R` too large,
    obvious spiral/disk structure) while retaining compact UCDs
    (`TYPE = PSF`, `REX`, or compact `DEV`/`SER` with `SHAPE_R` $\lesssim 1.5''$–$2''$).
  * **Optical–IR colors ($g-r$, $r-z$, $z-W1$, $W1-W2$):**
    * $W1 - W2$ (Vega) cleanly removes AGN/QSOs ($W1 - W2 \gtrsim 0.5$–$0.8$)
      and helps separate $z \approx 0$ passive stellar populations from higher-$z$
      galaxies.
    * $(g-z)$ vs. $(z-W1)$ separates $z \approx 0$ old stellar populations
      (UCDs/GCs) from both $z > 0.05$ red galaxies (strong positive $k$-correction
      in $z-W1$) and cool Galactic M dwarfs!

### 3.3 Optional Spectroscopic Confirmation / Veto Data

* **DESI DR1** (`https://data.lsdb.io/hats/desi/desi_dr1_zcat_2026-10`)
* **SDSS DR18** (`https://data.lsdb.io/hats/sdss_dr18_specphotoall`)
* Plus NED / SIMBAD queries on final top candidates.
* Role: **Veto** known $z > 0.01$ background galaxies, QSOs, and Galactic stars
  automatically, and catch any serendipitous spectrum of a genuine lonely UCD.

### 3.4 Nearby Galaxy & Environment Census (for Isolation)

To identify massive galaxies out to $D \lesssim 30$ Mpc (providing a generous
distance buffer beyond our $D < 18$ Mpc lonely-UCD target volume so Virgo,
Fornax, and nearby groups are cleanly masked):

* **Primary census:** **HECATE** (Kovlakas et al. 2021 / v2) and/or **NED-LVS**
  (Cook et al. 2023) — both provide all-sky distances, $K_s$/$W1$ luminosities,
  and homogenized stellar masses $M_*$ — cross-checked against **LVG**
  (Karachentsev et al., ultra-complete within $D < 11$ Mpc), **SGA-2020**
  (already local at `~/Dropbox/work/data/sga2020/SGA-2020.fits`), and
  **Kourkchi & Tully (2017)** galaxy groups (already local).

---

## 4. Sky Mask, Isolation Definition, & First-Principles Selection Strategy

### 4.1 Trusted Reference Samples (Strict Label Hygiene)

* **Positive UCD benchmark ONLY:** Extract **spectroscopically confirmed UCDs**
  from legacy `bubbletea`'s `ucd_reference_v2.db`, strictly removing:
  * all unconfirmed literature candidates (`candidate` state);
  * the 13 Voggel (2020) candidate objects (`confirmed_ucd_design_reference_exclusions_v1.json`);
  * the 9 Voggel foreground stars and 249 Rank-E rejections from BT-038;
  * known Gaia counterpart conflicts (e.g., `Dorado1`, `Dorado2`).
  * Also retain the 4 spectroscopically confirmed Voggel members restored in BT-038,
    yielding **~166 clean spectroscopically confirmed UCDs** with Gaia counterparts
    (and check if DR4 recovers additional confirmed UCDs from the 667 total
    spectroscopically confirmed objects!).
  * Supplement with well-studied nearby **globular cluster / stripped-nucleus
    anchors** at known distances (e.g., Cen A / NGC 5128 confirmed GCs/UCDs at
    $D \approx 3.8$ Mpc, M31 GCs at $0.78$ Mpc, Sombrero/M104 at $9.6$ Mpc,
    M60/M87 at $16.7$ Mpc) to span the full $\theta_e$–$G$ plane!
* **Negative / contaminant control samples (all mapped to DR4 + Legacy DR10.1):**
  1. Spectroscopically confirmed **ordinary stars** (DESI DR1 / SDSS DR18 `STAR`,
     including faint red K/M dwarfs matched in $G$ and $|b|$).
  2. **Gaia DR4 Non-Single Stars** (`nss_two_body_orbit`, `nss_acceleration_astro`,
     `nss_resolved_pair`).
  3. Spectroscopically confirmed **QSOs** (DESI DR1 / SDSS DR18 `QSO`).
  4. Spectroscopically confirmed **compact background galaxies** at $z > 0.01$
     (DESI DR1 / SDSS DR18 `GALAXY` with compact Legacy `SHAPE_R < 2''`) — this
     is the **#1 contaminant** for lonely UCDs!

### 4.2 First-Principles Multi-Layer Selector (General Purpose)

Rather than fitting an opaque classifier on a tiny, biased literature sample,
we construct an explicit, physics-driven **layered funnel** where every layer
has a clear physical meaning and tunable operating envelope:

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">L0</span>
    <span class="claim_title">Sky &amp; Brightness Domain</span>
  </div>
  <span class="claim_status">Domain gate</span>
</div>
<div class="claim_body">

**Physical question:** Is the source in clean extragalactic sky and bright enough for high-confidence Gaia DR4 extension?

**Primary observables:** Legacy DR10.1 footprint; $\lvert b \rvert > b_{\min}$ (default $25^\circ$, benchmarked); outside LMC/SMC/MW-GCs/Local-Group dwarfs; $14.0 \le G_{\mathrm{v3.5}} \le 21.5$ (bright lonely tier $G \le 20.0$), reliable $G$ photometry, and $0.40 \le (G_{\mathrm{BP}} - G_{\mathrm{RP}})_{\mathrm{v3.5}} \le 2.00$.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">L1</span>
    <span class="claim_title">Marginally Extended in Gaia DR4</span>
  </div>
  <span class="claim_status">Hardware physics</span>
</div>
<div class="claim_body">

**Physical question:** Is the source inconsistent with a single Gaia PSF ($180\,\mathrm{mas}$) across independent hardware channels without being a large resolved galaxy?

**Primary observables:** Elevated `astrometric_gof_al` ($z_R \ge 3.0$) or `astrometric_excess_noise` ($\epsilon_R \ge 2.0\,\mathrm{mas}$); calibrated BP/RP-vs-$G$ flux-excess corridor $0.30 \le \Delta E^*(G_{\mathrm{BP}}-G_{\mathrm{RP}}) \le 15.0$; null-safe DR4 SEAPipe corridor $1.65 \le \texttt{sea\_power\_ratio} \le 2.85$; and (in Gaia-only Option C) scan-angle ceiling $\lvert \texttt{phot\_g\_corr\_exf} \rvert \le 0.85$.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">L2</span>
    <span class="claim_title">Non-Star, Non-Binary, Non-QSO in Gaia DR4</span>
  </div>
  <span class="claim_status">Astrometric veto</span>
</div>
<div class="claim_body">

**Physical question:** Is the source inconsistent with a Galactic star, unresolved binary, or active QSO?

**Primary observables:** Zero-loss DR4 Non-Single Star veto (`is_nss_any == False`); covariance-aware zero-motion consistency $S_{\mathrm{astro}} \le 5.0$ for six-parameter sources (retaining 2p sources to eliminate DR3's missingness bias); and variability/AGN diagnostics (`vari_agn`, `spurious_signal`).

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">L3</span>
    <span class="claim_title">Compact Passive Local-Volume SED in Legacy DR10.1 + unWISE</span>
  </div>
  <span class="claim_status">Optical–IR gate</span>
</div>
<div class="claim_body">

**Physical question:** Is the source consistent with an old, compact ($R_e \sim 10\text{--}100\,\mathrm{pc}$), $D < 18\,\mathrm{Mpc}$ stellar system rather than a $z > 0.01$ galaxy, QSO, or M dwarf?

**Primary observables:** Legacy DR10.1 match ($\le 1.5''$), clean non-saturated `MASKBITS` (`& 254 == 0`, preserving host-galaxy bit 12), compact Tractor fit (`SHAPE_R <= 0.80"`), old-population optical colors ($0.35 \le (g-r)_0 \le 0.90$, $0.60 \le (g-z)_0 \le 1.55$), mid-IR $(z - W1)_0 \le -0.15\,\mathrm{AB}$, and $(W1 - W2)_{\mathrm{Vega}} \le 0.50$ conditioned on `W2` $\mathrm{S/N} \ge 5$ and $(z - W1)_0 > -0.50$.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">L4</span>
    <span class="claim_title">Spectroscopic &amp; Archival Veto</span>
  </div>
  <span class="claim_status">Stage 4–5</span>
</div>
<div class="claim_body">

**Physical question:** Is the candidate already confirmed as a $z > 0.01$ background galaxy, QSO, or Galactic star?

**Primary observables:** Automated cross-match against DESI DR1, SDSS DR18, NED, and SIMBAD (preserving DESI `SPECTYPE=STAR` objects with extragalactic $v > 250\,\mathrm{km\,s^{-1}}$ for manual inspection because Redrock can misclassify local GCs/UCDs as K stars).

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">L5</span>
    <span class="claim_title">Deep DR4 DataLink &amp; Cutout Verification</span>
  </div>
  <span class="claim_status">Stage 5</span>
</div>
<div class="claim_body">

**Physical question:** Does the candidate survive epoch-level Gaia DR4 physics and multi-scale imaging inspection?

**Primary observables:** DR4 `EPOCH_ASTROMETRY` scan-angle vs. linear-proper-motion test; DR4 `MEAN_SPECTRUM_XP` stellar-population SED check; and multi-scale Legacy DR10/DR11 (+ HST/Euclid/HSC where available) cutout and curve-of-growth audit.

</div>
</div>

</div>

### 4.3 Science Case 1 ("Lonely" UCDs) — Isolation & Sky Mask

* **Target volume:** Closer than the Virgo Cluster, **$D < 18$ Mpc**
  ($\mu < 31.28$).
* **Massive-host threshold:** Any galaxy with **$M_* > 0.1\,M_{*,\text{MW}}$**
  ($\approx 5 \times 10^9\,M_\odot$, adopting $M_{*,\text{MW}} \approx 5\times 10^{10}\,M_\odot$)
  **OR** **$L_{K_s} > 0.1\,L_{K_s,\text{MW}}$** ($M_{K_s} \lesssim -21.2$).
  We will measure both in HECATE / NED-LVS and adopt the cleaner, higher-completeness
  proxy while preserving both columns.
* **Isolation threshold ("lonely"):**

$$
d_{\mathrm{proj}} > \max(200\;\mathrm{kpc},\; 1\,R_{\mathrm{vir}})
$$

  computed against **all** massive galaxies within $D \le 30$ Mpc (giving a
  12 Mpc safety buffer beyond 18 Mpc), where $R_{\mathrm{vir}}$ is derived
  consistently from stellar-to-halo mass relation (e.g., Behroozi/Moster
  $M_* \to M_{200c} \to R_{200c}$; for $0.1\,M_{*,\text{MW}}$,
  $R_{\mathrm{vir}} \approx 140$–$160$ kpc so the 200 kpc floor applies; for
  $1\,M_{*,\text{MW}}$, $R_{\mathrm{vir}} \approx 220$–$250$ kpc; for massive
  ellipticals/groups, $R_{\mathrm{vir}} \gtrsim 400$–$1000$ kpc).
* **Cluster & Local Group exclusions:**
  * Explicitly mask the **Virgo Cluster** ($R \lesssim 10^\circ$–$12^\circ$
    around M87), **Fornax Cluster** ($R \lesssim 5^\circ$), **Centaurus A**
    halo, and major nearby groups (via Kourkchi & Tully 2017 group $R_{2t}$).
  * Exclude the **Milky Way disk** ($|b| < 25^\circ$, refined empirically in
    Stage 3), **LMC** ($R < 15^\circ$), **SMC** ($R < 10^\circ$), **M31/M33**,
    and known **Milky Way globular clusters** & **Local Group dwarf galaxies**
    (within $5\,r_h$ or $0.5^\circ$).
* **Continuous recording:** Every candidate retains its exact projected distance
  (in kpc and $R_{\mathrm{vir}}$) to the nearest massive host and nearest galaxy
  of any mass, so the "lonely" threshold can be varied smoothly during
  publication analysis without re-running searches.

---

## 5. Multi-Stage Auto-Research Plan & Verification Gates

Each stage runs on its own feature branch, validates on a sub-minute pilot
first, records measured numbers and runtime in `docs/notes/stage{N}_*.md`, and
must pass explicit verification gates before proceeding.

### Stage 0 — Repository Setup & Agreement (Done; Migrated to Dropbox/GitHub 2026-12-15)
* Clean git repo (originally initialized at `~/data/gaia/bubbletea_dr4/`,
  migrated 2026-12-15 to `~/Dropbox/work/project/bubbletea_dr4/` and pushed to
  GitHub), bulk storage at `~/data/gaia/storage/`, and external `uv` virtual
  environment at `~/data/gaia/venvs/bubbletea_dr4` via
  `UV_PROJECT_ENVIRONMENT`.
* Agree on `docs/SPEC.md` with the PI.
* Smoke-test `uv` environment, `lsdb` reading a tiny slice of `gaia_dr4`,
  `gaia_dr4_all_source`, `legacysurvey_dr10.1`, and authenticated ESA DR4 TAP.

### Stage 1 — DR4 Reference Benchmark & New-Feature Physics Audit
* Export clean spectroscopically confirmed UCDs (~166 Gaia-matched + rest of
  667 confirmed) from legacy `bubbletea/data/literature/database/ucd_reference_v2.db`.
* Cross-match to **Gaia DR4** (`gaia_dr4_dr3_neighbourhood` + J2017.5 check),
  **Gaia DR4 `all_source`** (`sea_env_flag`, `sea_power_*`, fluxes), **ESA TAP**
  (`spurious_signal`, `galaxy_candidates`, `qso_candidates`, `gaia_crf4`), and
  **Legacy Survey DR10.1** (Tractor + forced unWISE).
* Build matched DR4 + Legacy DR10.1 control samples (DESI/SDSS stars, DR4 NSS
  binaries, DESI/SDSS QSOs, DESI/SDSS compact $z > 0.01$ galaxies).
* **Key deliverable:** First empirical map of how spectroscopically confirmed
  UCDs behave across **all new Gaia DR4 indicators** (`astrometric_gof_al`,
  `ipd_frac_high_gof`, `sea_env_flag`, calibrated DR4 $(F_{BP}+F_{RP})/F_G$,
  `spurious_signal` scan-angle correlation, DR4 astrometry) vs. all four
  contaminant populations.
* **Gate 1:** $\ge 95\%$ DR3$\to$DR4 match rate for confirmed UCDs; DR4 stellar
  flux-excess locus calibrated to $< 0.02$ RMS residual; all numbers verified
  and plotted.

### Stage 2 — First-Principles Selector Exploration & Multi-Option Ablation
* Systematically design and test multiple first-principles selection strategies
  using the Gaia DR4 physics discovered in Stage 1:
  * **Option A (Core DR4 Astrometry + Flux Excess):** `astrometric_gof_al` +
    rescaled `astrometric_excess_noise` + calibrated $\Delta E^*$ + non-NSS +
    structure-aware astrometry.
  * **Option B (DR4 IPD + SEAPipe Enhanced):** Incorporating `ipd_frac_high_gof`,
    `ipd_gof_harmonic_amplitude`, `sea_env_flag`, and `blended`.
  * **Option C (DR4 Scan-Angle Variability Assisted):** Incorporating
    `spurious_signal` (`phot_g_corr_ipd`, `phot_g_corr_exf`) to separate static
    extended UCDs from variable AGN and single stars.
  * **Option D (Joint DR4 + Legacy DR10.1 + unWISE):** Full L1+L2+L3 funnel
    testing optical-IR color cuts ($g-r, r-z, z-W1, W1-W2$) and Tractor
    compactness (`TYPE`, `SHAPE_R`, `SERSIC`, `FRACFLUX`).
* **Independent positive-control stress test:** Run each candidate selector on
  three nearby benchmark hosts at different distances inside our regime:
  * **Centaurus A (NGC 5128, $D \approx 3.8$ Mpc)** — ultra-nearby regime;
  * **Sombrero (M104, $D \approx 9.6$ Mpc)** — intermediate regime;
  * **M60 ($D \approx 16.7$ Mpc)** — Virgo-edge regime.
* **Gate 2:** Measure confirmed-UCD completeness vs. $(G, R_e, D)$ AND
  contaminant rejection rates across stars, NSS, QSOs, and $z > 0.01$ compact
  galaxies. Select winning interpretable baseline(s) with real-sky yield small
  enough for thorough verification ($\lesssim$ a few hundred top lonely-UCD
  candidates across the full high-latitude Legacy footprint).

### Stage 3 — Local Volume Isolation Map & Sky Mask ($D < 18$ Mpc + Buffer)
* Download and audit **HECATE** / **NED-LVS** + **LVG** + **SGA-2020** +
  **Kourkchi & Tully (2017)** into `~/data/gaia/storage/catalogs/`.
* Construct the homogeneous massive-galaxy catalog ($M_* > 0.1\,M_{*,\text{MW}}$
  or $L_{K_s} > 0.1\,L_{K_s,\text{MW}}$ within $D \le 30$ Mpc), assign
  $R_{\mathrm{vir}}$, and compute the exact unmasked "lonely sky" HEALPix mask
  (excluding MW disk, LMC/SMC, MW GCs, Local Group dwarfs, Virgo/Fornax/Cen A,
  and $d_{\mathrm{proj}} \le \max(200\text{ kpc}, 1\,R_{\mathrm{vir}})$).
* **Gate 3:** Exact measured unmasked sky area (in deg²) inside Legacy DR10.1,
  verified against known nearby galaxies and clusters (sanity-checked visually
  on all-sky Mollweide maps).

### Stage 4 — Pilot-to-Footprint Lonely UCD Search
* **Pilot run:** Execute the full L0–L4 pipeline on a representative
  200–500 deg² high-latitude lonely-sky patch; measure wall-clock time,
  candidate density (per deg²), DESI/SDSS spectroscopic hit rate, and inspect
  all pilot candidates via Legacy Survey cutouts to identify any unexpected
  artifact class (e.g., satellite trails, diffraction spikes, blended double
  stars, high-$z$ compact red galaxies).
* **Full footprint run:** Scale via HEALPix-partitioned, checkpointed,
  resumable LSDB execution across the entire unmasked high-latitude Legacy
  DR10.1 footprint.
* **Gate 4:** Complete reproducible candidate catalog with exact sky-area
  accounting, zero failed/silent HEALPix tiles, and automatic DESI/SDSS/NED
  cross-match flags.

### Stage 5 — Multi-Modal Verification & Publication Synthesis
* For the surviving high-priority lonely UCD candidates:
  1. **Gaia DR4 DataLink `EPOCH_ASTROMETRY` test:** Fit residual along-scan
     offsets against scan angle ($\cos 2\psi, \sin 2\psi$) vs. linear proper
     motion ($\mu \cdot t$) to physically distinguish static extended UCDs from
     moving stars/binaries!
  2. **Gaia DR4 `MEAN_SPECTRUM_XP` check:** Compare BP/RP low-res spectra
     against old globular-cluster/UCD templates vs. M-dwarf, QSO, and
     emission-line galaxy templates.
  3. **Legacy Survey DR10/DR11 cutouts + archival HST/Euclid/HSC check:**
     Inspect multi-scale cutouts and surface-brightness profiles; flag any
     blend, artifact, or resolved spiral/disk.
  4. **Completeness & Space-Density Modeling:** Quantify the survey selection
     function $P_{\mathrm{det}}(M_V, R_e, D)$ so that whether we find 0, 3, or
     30 compelling lonely UCDs (ready for spectroscopic follow-up), we obtain a
     rigorous, publishable constraint on the local space density of isolated
     UCDs!

---

## 6. Verification & Publication Standards

* **Reproducibility:** Every script runnable via `uv run python ...`, deterministic
  seeds, SHA-256 hashes on inputs/outputs, exact ADQL/HATS filter logging.
* **No silent tuning on discoveries:** Selection criteria are anchored in physics
  and benchmarked on Stage 1–2 controls before examining Stage 4 lonely-sky
  candidates; any post-pilot refinement is versioned explicitly (`v1`, `v2`).
* **Honest failure accounting:** Known contaminants discovered during visual or
  spectroscopic follow-up remain logged in the candidate audit table (never
  silently deleted) so contamination rates are publishable.

---

## 7. Documentation, Evidence & Visualization Standards

Adopted directly from the `muse_fun` and `star_forming_clusters` (`kcwi_fun`)
research standards:

* **HTML Documentation (`note-style` v0.6):**
  * **Publisher stack:** Sphinx ($\ge 9.0$) + MyST Parser ($\ge 5.0$,
    `dollarmath` + `colon_fence`) + customized Furo ($\ge 2025.12$) +
    `sphinx-design` ($\ge 0.8$), bundled Source Sans 3 / Source Code Pro fonts
    (`docs/_static/fonts/`), bundled MathJax 4.1.3 (`docs/_static/vendor/`),
    dark-first theme with saved light/dark toggle, English-only content.
  * **Layout & navigation:** Single entry point `_build/html/index.html`
    (dedicated local preview port `8772`), at most 2-column card grids
    (`::::{grid} 1 1 2 2`), compact tables with clickable `.record_badge` links
    to `records/` (copied into `_build/html/records/` by `docs/conf.py`), and a
    separate **Project Context** sidebar category (`SPEC`,
    `integrity_checklist`, `todo`, `lessons`).
  * **Build gate:** Every documentation commit must pass
    `uv run --locked sphinx-build -E -W --keep-going -b html docs _build/html`
    plus a post-build HTML math hygiene check.
* **Progress, Provenance & Evidence Tracking:**
  * **Evidence ledger (`docs/evidence/index.md`):** Numbered claims (`E000`+)
    backed by committed CSV/JSON tables under `records/<stage>/` and locked
    YAML run configs under `config/runs/<stage>/<run>.yaml`.
  * **External SHA-256 receipts:** Lock-safe provenance rows appended to
    `~/data/gaia/storage/manifests/provenance.csv` via
    `bubbletea_dr4.provenance.record_outputs()`.
  * **Sandbox disk cap (30 GB):** Cumulative disk usage across `~/data/gaia/`
    is monitored programmatically before and after major downloads; if total
    volume exceeds **30 GB**, execution pauses immediately for PI review.
  * **Stage reports & integrity gate:** Dated stage reports under
    `docs/progress/reports/` indexed on `docs/progress/index.md`, decision
    records under `docs/decisions/`, and the 7-mode scientific integrity
    checklist in `docs/integrity_checklist.md`.
* **Publication-Ready Visualization (`src/bubbletea_dr4/plotting.py`):**
  * **PNG only** (never PDF), LaTeX fonts (`text.usetex=True`), Fabio Crameri
    perceptually uniform scientific colormaps (`cmcrameri`), restrained
    4-color colorblind-safe discrete palette with open/tinted markers,
    frameless legends, and zero redundant suptitles.
  * **Native 1:1 print scale:** Exact journal widths (*A&A* `88`/`180` mm or
    *MNRAS* `3.35`/`7.00` in at `300 dpi`) with programmatic minimum font-size
    enforcement ($\ge 9.0\,\mathrm{pt}$ via `audit_figure_fonts()`).
  * **Domain rules:** North-up/East-left 2D cutouts with round angular+kpc
    scale bars and percentile contrast (`robust_color_limits`), errorbar points
    on 1D radial profiles, `steps-mid` step functions on observed spectra (XP,
    DESI, SDSS), mandatory visual inspection via `read_file`, and large QA
    galleries stored outside Git under `~/data/gaia/storage/qa/`.

