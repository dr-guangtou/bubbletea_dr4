# Intermediate-Mass Compact Galaxies ($\log M_* \approx 9.4\text{–}10.6$): UCD Contaminant Reference & Spin-Off Note

**Status:** Reference note for `bubbletea_dr4` contamination analysis & future spin-off concept  
**Date:** 2026-12-09  
**Scope Boundary:** `bubbletea_dr4` remains strictly focused on local-Universe UCD discovery and characterization. This note documents the physical nature of the isolated intermediate-mass compact galaxies uncovered in Stage 6 both to **characterize the dominant background contaminant in bright lonely-UCD searches** and to preserve a clean starting specification for a **separate future spin-off project**.

---

## 1. Astrophysical Context: Bridging M32-Like cEs and Massive Red Nuggets

In stellar-mass–size space, compact stellar systems form a continuous sequence rather than disjoint islands (Norris et al. 2014, AIMSS survey), spanning globular clusters and UCDs ($M_* \sim 10^6\text{–}10^8\,M_\odot$, $R_e \sim 10\text{–}100\,\mathrm{pc}$), classical M32-like compact ellipticals (cEs; $M_* \sim 10^{8.5}\text{–}10^{9.8}\,M_\odot$, $R_e \sim 0.1\text{–}0.5\,\mathrm{kpc}$), and ultra-massive local relic galaxies / "red nuggets" ($M_* \gtrsim 8\times 10^{10}\,M_\odot$, $R_e \lesssim 1.5\text{–}2.0\,\mathrm{kpc}$; Trujillo et al. 2014; Ferré-Mateu et al. 2017; Scognamiglio et al. 2020).

Recent observational and cosmological simulation studies specifically highlight the **intermediate-mass bridging regime ($\log_{10}(M_*/M_\odot) \approx 9.5\text{–}10.6$, $R_e \approx 0.3\text{–}1.2\,\mathrm{kpc}$)**—and demonstrate that **environment separates two distinct formation pathways**:

1. **Cluster / Host-Associated cEs (*Ex-Situ* Tidal Stripping):** Classical cEs adjacent to massive hosts (like M32 near M31) predominantly form when tidal interactions strip the outer disk/envelope of a larger progenitor galaxy, leaving behind a metal-rich, high-$M_{\mathrm{BH}}/M_*$ central core (e.g., Norris et al. 2014; Ferré-Mateu et al. 2018, 2021).
2. **Isolated Compact Quiescent & Post-Starburst Galaxies (*In-Situ* Compaction / "Mini Red Nuggets"):** Compact systems in underdense or isolated fields cannot easily invoke tidal stripping by a nearby giant host (aside from rare three-body "runaway" ejections; Chilingarian & Zolotukhin 2015). Instead, IFU surveys (SAMI, MaNGA) and IllustrisTNG simulations (Kim et al. 2020; Ferré-Mateu et al. 2021; Deeley et al. 2023) show that isolated cEs and intermediate-mass compact quiescent galaxies predominantly form ***in situ*** via early gas compaction and quenching—essentially acting as lower-mass analogs of massive red nuggets that avoided late-time dry minor-merger size growth precisely because they live in isolated environments (Deeley et al. 2023 found that ~68% of all cEs and essentially all isolated cEs in TNG form *in situ*).
3. **Mixed Quiescent + Post-Starburst ("Blue-to-Red Nugget") Population:** Spectroscopic censuses extending compact quiescent selections down to $M_* \sim 10^{10}\,M_\odot$ (Damjanov et al. 2014, 2015; Buitrago et al. 2018; Ferré-Mateu et al. 2021) find a mix of genuinely old, passive in-situ relics alongside younger, recently quenched post-starburst compact galaxies transitioning from the "blue nugget" compaction phase onto the red sequence.

---

## 2. Why This Population Dominates Bright Lonely-UCD Contamination

In `bubbletea_dr4`'s bright ($G \le 20.0$) search across `1,427.7 deg²` of Euclid DR1 lonely sky (Stages 4–6), **10 / 13** bright Gold + Silver survivors turned out to be isolated $z = 0.086\text{–}0.258$ intermediate-mass compact galaxies (`9` Gold + `1` Silver; plus `2` higher-$z$ systems at $z = 0.47, 0.65$ and `1` core+halo source at $z = 0.36$). Four physical and observational factors make them the exact irreducible contaminant of a Gaia + Euclid bright lonely-UCD search:

<div class="claim_list">

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Overlap 1</span>
    <span class="claim_title">Angular-size degeneracy with local UCDs</span>
  </div>
  <span class="claim_status">0.13&Prime;&ndash;0.25&Prime;</span>
</div>
<div class="claim_body">

At $z = 0.086\text{–}0.258$ ($1.6\text{–}4.1\,\mathrm{kpc/arcsec}$), a compact spheroid with physical radius $R_e = 0.36\text{–}1.04\,\mathrm{kpc}$ subtends **$\theta_e = 0.14''\text{–}0.25''$**—identical to a $12\text{–}22\,\mathrm{pc}$ UCD at $D = 18\,\mathrm{Mpc}$ ($87\,\mathrm{pc/arcsec}$). Both trigger Gaia DR4's sub-arcsecond extension indicators (`astrometric_gof_al`, `sea_power_ratio`, $\Delta E^*$) and pass Euclid `Option E_core` ($R_e \le 0.35''$, $e \le 0.18$).

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Overlap 2</span>
    <span class="claim_title">Steep concentrated light profiles and round shapes</span>
  </div>
  <span class="claim_status">n = 2.5&ndash;5.2</span>
</div>
<div class="claim_body">

Like luminous core+envelope UCDs, these compact galaxies are nearly circular ($e \le 0.18$) and centrally concentrated ($n_{\mathrm{free}} \approx 2.5\text{–}5.2$ on Euclid VIS), producing clean static Gaia DR4 `EPOCH_ASTROMETRY` solutions with zero proper motion or parallax.

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Overlap 3</span>
    <span class="claim_title">Color-box selection favors intermediate-age / PSB systems over classic red nuggets</span>
  </div>
  <span class="claim_status">Selection effect</span>
</div>
<div class="claim_body">

Because `Option D` enforces $z = 0$ UCD colors ($0.80 \le (G_{\mathrm{BP}} - G_{\mathrm{RP}})_0 \le 1.80$, $0.35 \le (g - r)_0 \le 0.90$), it cuts off the reddest $z \approx 0.15\text{–}0.25$ old massive ellipticals (observed $g - r \gtrsim 1.1$). Instead, it selectively admits bluer **quiescent, green-valley, and post-starburst compact galaxies** with observed $g - r = 0.49\text{–}0.87$, low dust ($A_V = 0.09\text{–}0.49$), and passive MIR tails ($F_{3.4}/F_{1.5} = 0.33\text{–}0.66$).

</div>
</div>

<div class="claim_card">
<div class="claim_header">
  <div class="claim_title_group">
    <span class="claim_id">Overlap 4</span>
    <span class="claim_title">Systematic absence from SDSS / DESI archival spectroscopy</span>
  </div>
  <span class="claim_status">0 / 10 spec-z</span>
</div>
<div class="claim_body">

**Zero of the `10` Stage 6 targets** appear in DESI DR1, SDSS DR18, or SIMBAD. Optical fiber surveys impose star/galaxy separation cuts (`psfMag − cModelMag > 0.145` in SDSS; `TYPE != PSF` in DESI BGS) and bright limits ($r < 17.77$ in SDSS MGS) that systematically exclude ultra-compact ($\theta_e \lesssim 0.25''$) star-like galaxies—allowing them to survive Layer L4 archival vetoes unscathed.

</div>
</div>

</div>

---

## 3. Stage 6 Quantitative Benchmark & How `bubbletea_dr4` Rejects Them

Full-SED (`0.4–5.0 µm`) flat-prior `EAZY` photo-$z$ with exact `102`-channel SPHEREx DR1 LVFs (`EAZY_102ch_flat`) breaks the angular-size degeneracy cleanly via the redshifted `4000 Å` break, `1.6 µm` stellar $\mathrm{H}^-$ bump, and `2.29 µm` CO bandhead, achieving $\sigma_{\mathrm{NMAD}} = 0.0109$ on faint ($G = 19.3\text{–}20.0$) compact galaxies (`E021`). Across the `10` resolved $z = 0.086\text{–}0.258$ Stage 6 candidates ([Stage 6 Report](../progress/reports/2026-12-09_s06_photoz_and_2d_structure.md), Section 6.1):

- **Rejection in `bubbletea_dr4`:** All `10` show calibrated local-UCD posterior probability $P_{\mathrm{UCD}} \le 0.92\%$ (vs. $P(z < 0.02) = 65\%\text{–}88\%$ on clean bright Fornax UCDs) and $P_{\mathrm{Compact\,Relic}} = 86\%\text{–}100\%$ (`P_ETG = 0.00%`) across their entire 95% allowed redshift range ($R_e = 363\text{–}1{,}039\,\mathrm{pc}$ at $z_{\mathrm{med}}$; $462\text{–}1{,}202\,\mathrm{pc}$ at $z_{975}$).
- **Stellar populations (`UVJ` + Chabrier IMF):** `4 / 10` sit inside the formal `UVJ` quiescent wedge (`U - V = 1.36–1.72`, `V - J = 0.75–1.08`), `3 / 10` sit on the quiescent/post-starburst boundary (including $\log\mathrm{sSFR} = -11.7\,\mathrm{yr}^{-1}$), and `3 / 10` are bluer green-valley / post-starburst systems. Three mass estimators place them at $\log_{10}(M_*/M_\odot) \approx 9.0\text{–}10.2$ (`EAZY` FSPS), $9.4\text{–}10.6$ (Taylor et al. 2011 $(g-i)_0$–$M/L_i$), and $9.9\text{–}10.9$ (passive $H$-band ceiling, $M/L_H = 0.85$).
- **Implied volume density (strict lower limit):** Across `1,427.7 deg²` ($V_c = 1.76 \times 10^8\,\mathrm{Mpc}^3$ for $z = 0.08\text{–}0.26$), these `10` objects give a raw $N/V_c = 5.7 \times 10^{-8}\,\mathrm{Mpc}^{-3}$ and a rough $1/V_{\max}$ ($G \le 20.0$) estimate of `~5.4 × 10^-7 Mpc^-3` (`~5.6 × 10^-8 Mpc^-3` for $\log M_{*,\mathrm{Taylor}} \ge 10.0$)—a strict lower bound `~10–100×` below total compact-quiescent densities (`~10^-5` to `10^-4 Mpc^-3`; Damjanov et al. 2015) because our UCD selector excludes red passive colors, brighter/fainter magnitudes, and wider sizes.

---

## 4. Seed Specification for a Separate Future Spin-Off Project

Because Gaia DR4 (`ipd_frac_multi_peak`, `astrometric_gof_al`, `sea_power_ratio`) + Euclid DR1 VIS (`0.1"/px`) + SPHEREx `102`-ch spectrophotometry effortlessly bypass the ground-based star/galaxy compactness bias that crippled SDSS/DESI compact-galaxy searches, a **dedicated, separate spin-off census** of isolated intermediate-mass and massive compact quiescent/relic galaxies would require modifying four criteria relative to `bubbletea_dr4`:

1. **Relax optical/Gaia color cuts:** Remove the blue-biased UCD upper limits on $G_{\mathrm{BP}} - G_{\mathrm{RP}}$, $(g - r)_0$, and $(z - W1)_0$ so old $z = 0.05\text{–}0.35$ red-sequence galaxies (observed $g - r \approx 1.0\text{–}1.6$) enter cleanly.
2. **Replace the local $D < 18\,\mathrm{Mpc}$ mask with an environmental density estimator:** Measure true $z$-matched local galaxy density (e.g., $N$-th nearest neighbor in Euclid + SPHEREx photo-$z$ / DESI) rather than masking only $D \le 30\,\mathrm{Mpc}$ local-volume hosts.
3. **Widen angular size and ellipticity bounds:** Allow Euclid VIS $R_e \le 0.8''$ and $e \le 0.45$ (capturing elongated edge-on compact disks/relics such as Mrk 1216 / NGC 1277 analogs) and extend beyond $G \le 20.0$ using Euclid-selected $I_E \le 21.0$ catalogs.
4. **Full SPS & completeness modeling:** Pair `EAZY` / `Prospector` / `Bagpipes` fits (full `0.4–5.0 µm` DECam/PS1 + Euclid + SPHEREx) with injection-recovery completeness $P_{\mathrm{det}}(M_*, R_e, z)$ and targeted slit spectroscopy ($\sigma_v$, Mg$b$/Fe/H$\beta$ ages and $[\alpha/\mathrm{Fe}]$) to separate pristine high-$z$ in-situ relics from recently quenched post-starburst compact galaxies.

---

### Key References
- **Norris, M. A., et al. (2014)**, MNRAS 443, 1151 — *The AIMSS Project I: Bridging the Star Cluster–Galaxy Divide*
- **Trujillo, I., et al. (2014)**, ApJ 780, L20 — *NGC 1277: A Massive Relic Galaxy in the Nearby Universe*
- **Chilingarian, I., & Zolotukhin, I. (2015)**, Science 348, 418 — *Isolated compact elliptical galaxies: Stellar systems that ran away*
- **Damjanov, I., et al. (2015)**, ApJ 806, 158 — *The Number Density of Quiescent Compact Galaxies at Intermediate Redshift*
- **Ferré-Mateu, A., et al. (2017, 2018, 2021)**, MNRAS 467, 1929; 479, 4895; 503, 5455 — *Origins and stellar populations of local massive relics and compact elliptical galaxies*
- **Kim, S., et al. (2020)**, ApJ 901, 134 — *Compact Elliptical Galaxies in Different Environments*
- **Scognamiglio, D., et al. (2020)**, ApJ 893, 4 — *INSPIRE: INvestigating Stellar Population In RElics*
- **Deeley, S., et al. (2023)**, MNRAS 525, 1192 — *Two formation pathways for compact elliptical galaxies in IllustrisTNG and SAMI*
