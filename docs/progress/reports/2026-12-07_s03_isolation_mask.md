# Stage 3 Report — Local-Volume Massive-Galaxy Census & Lonely-Sky HEALPix Mask

**Date:** 2026-12-07 · **Stage:** S03 · **Config:** `config/runs/s03_isolation/s03_v1.yaml` · **Branch:** `stage3_isolation_map`

## Executive Summary

We assembled a unified, all-sky local-volume massive-galaxy and group census
out to **$D \le 30\,\mathrm{Mpc}$** (providing a conservative buffer beyond our
$D < 18\,\mathrm{Mpc}$ target volume), converted stellar masses to halo virial
radii $R_{200}$ via the Moster et al. (2013) $z = 0$ stellar-to-halo-mass
relation, and constructed a nested **HEALPix order-8** ($N_{\mathrm{pix}} = 786{,}432$,
pixel scale $13.7'$) lonely-sky exclusion bitmask intersected against the exact
**Legacy Survey DR10.1 MOC** ($22{,}722.9\,\mathrm{deg}^2$).

After masking the Milky Way disk ($\lvert b \rvert < 25^\circ$), the LMC ($15^\circ$)
and SMC ($10^\circ$), 147 Harris Milky Way globular clusters, M31/M33 and 13
Local Group dwarfs, Virgo ($12^\circ$), Fornax ($5^\circ$), Centaurus A ($5^\circ$),
**1,734 massive galaxies** ($\ge 0.1\,M_{\star,\mathrm{MW}}$ or $\ge 0.1\,L_{K_s,\mathrm{MW}}$,
$D \le 30\,\mathrm{Mpc}$), and **754 Kourkchi & Tully (2017) massive groups**
($\log M_K \ge 11.5$), **14,850.2 $\mathrm{deg}^2$** of clean lonely sky remain
inside Legacy Survey DR10.1 (**65.4%** of Legacy DR10.1; **36.0%** of the full
sky). Combining this verified area with Stage 2B's empirical isolated-sky Option D
surface density predicts **~6,400** pre-veto candidates across all
$14{,}850\,\mathrm{deg}^2$ at **$G \le 20.0$** and **159,000–185,000** at full
depth ($G \le 21.5$), directly enabling a tiered Stage 4 search well within our
30 GB storage budget.

---

## 1. Multi-Catalog Local-Volume Massive-Galaxy Census ($D \le 30\,\mathrm{Mpc}$)

**Context.** Defining a genuinely "lonely" UCD closer than Virgo ($D < 18\,\mathrm{Mpc}$)
requires excluding projected halos out to $\max(200\,\mathrm{kpc}, 1\,R_{\mathrm{vir}})$
around every galaxy brighter than $0.1\,L_{K_s,\mathrm{MW}}$ or more massive than
$0.1\,M_{\star,\mathrm{MW}}$ ($5\times 10^9\,M_\odot$ or $5\times 10^9\,L_\odot$)
not only within $18\,\mathrm{Mpc}$, but also across a $18\text{--}30\,\mathrm{Mpc}$
buffer so peculiar velocities and distance uncertainties never leak massive-host
satellites into the lonely sample. Relying on a single galaxy catalog risks
missing massive southern or low-latitude systems with incomplete $K_s$ photometry.

**Execution.** `scripts/s03_isolation/build_local_volume_mask.py` merged
**HECATE v1.1** (`J/MNRAS/506/1896/hecate`, 11,329 galaxies at $D \le 32\,\mathrm{Mpc}$)
with **Kourkchi & Tully (2017)** (`table3.dat.gz`, 15,004 all-sky galaxies with
Cosmicflows-3 distances, and `table2.dat.gz`, 8,826 galaxy groups with direct
second-turnaround radii $R_{2t}$ and luminosity halo masses $\log M_K$). Duplicates
were removed by PGC identifier and a $60''$ sky match. For every galaxy passing
$\log(M_*/M_\odot) \ge 9.70$ or $\log(L_{K_s}/L_\odot) \ge 9.70$ (using
$M_*/L_{K_s} = 0.80$ when `logMtot` is absent), `src/bubbletea_dr4/isolation.py`
inverted the Moster et al. (2013) $z = 0$ SHMR to obtain $M_{200}$ and $R_{200}$
($H_0 = 70\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$) and verified recovery against 15
benchmark nearby massive systems.

**Evidence.** Merging Kourkchi & Tully (2017) with HECATE recovers **1,734 unique
massive galaxies** within $D \le 30\,\mathrm{Mpc}$ (1,385 from HECATE plus **349
additional systems** contributed uniquely by Kourkchi & Tully — a +25% completeness
gain), of which **451** lie inside $D \le 18\,\mathrm{Mpc}$, alongside **754
massive galaxy groups** ($\log M_K \ge 11.5$, $D \le 30\,\mathrm{Mpc}$). On our
15-host benchmark checklist, **14 of 15** massive systems match directly within
$5'$ (`M31`, `NGC 253`, `M81`, `M82`, `Centaurus A`, `M83`, `M64`, `M101`, `M51`,
`M104`, `NGC 3115`, `M87`, `M60`, `NGC 1399`), while the 15th (`M33`,
$M_* \approx 3\text{--}4\times 10^9\,M_\odot < 0.1\,M_{\star,\mathrm{MW}}$) is
explicitly masked by our $10^\circ$ Local Group dwarf exclusion (`15 / 15` center
pixels masked).
<a class="record_badge" href="../../records/s03_isolation/s03_massive_halo_census_summary.csv" title="records/s03_isolation/s03_massive_halo_census_summary.csv">s03_census.csv</a>
<a class="record_badge" href="../../records/s03_isolation/s03_verification_hosts.csv" title="records/s03_isolation/s03_verification_hosts.csv">s03_verification_hosts.csv</a>

**Impact.** The resulting unified catalog
(`~/data/gaia/storage/isolation/s03_massive_galaxies_d30mpc_v1.parquet`) eliminates
single-catalog completeness holes while preserving per-host $R_{200}$ and
$\theta_{\mathrm{excl}}$ for downstream candidate environment auditing in Stage 5.

---

## 2. All-Sky HEALPix Lonely-Sky Mask & Legacy DR10.1 Footprint Intersection

**Context.** Translating individual host exclusion cones into a reproducible
survey footprint requires an exact pixelized sky mask that separates each
foreground and extragalactic exclusion bit and intersects cleanly with Legacy
Survey DR10.1's irregular multi-survey coverage.

**Execution.** Using `cdshealpix.nested` at order 8 ($N_{\mathrm{pix}} = 786{,}432$,
$0.05246\,\mathrm{deg}^2$/pixel), we encoded seven independent exclusion bits
(`MW disk`, `LMC/SMC`, `Harris MW GCs`, `Local Group`, `Virgo/Fornax/Cen A`,
`D <= D_buf massive halos`, and `KT17 massive groups`), intersected the mask with
the exact LSDB `legacysurvey_dr10_1` MOC ($22{,}722.9\,\mathrm{deg}^2$ exact vs.
$22{,}718.6\,\mathrm{deg}^2$ at order 8 — 0.02% agreement), and evaluated four
sensitivity variants: $D \le 18\,\mathrm{Mpc}$ ($1\,R_{\mathrm{vir}}$),
$D \le 25\,\mathrm{Mpc}$ ($1\,R_{\mathrm{vir}}$), **Primary $D \le 30\,\mathrm{Mpc}$
($1\,R_{\mathrm{vir}}$)**, and **Strict $D \le 30\,\mathrm{Mpc}$
($1.5\,R_{\mathrm{vir}}$)**.

**Evidence.** Exact sky-area attrition and sensitivity results are stored in
<a class="record_badge" href="../../records/s03_isolation/s03_sky_mask_budget.csv" title="records/s03_isolation/s03_sky_mask_budget.csv">s03_sky_mask_budget.csv</a>:

| Sequential mask stage / sensitivity variant | All-sky unmasked ($\mathrm{deg}^2$) | Legacy DR10.1 unmasked ($\mathrm{deg}^2$) | Fraction of Legacy DR10.1 |
| --- | --- | --- | --- |
| Full sky ($4\pi\,\mathrm{sr}$) | 41,253.0 | 22,718.6 | 100.0% |
| After MW disk ($\lvert b \rvert \ge 25^\circ$) | 23,819.0 | 19,170.2 | 84.4% |
| After LMC ($15^\circ$) & SMC ($10^\circ$) | 22,959.0 | 18,322.6 | 80.7% |
| After 147 Harris MW GCs | 22,892.8 | 18,268.8 | 80.4% |
| After M31, M33 & Local Group dwarfs | 22,183.2 | 17,696.0 | 77.9% |
| After Virgo ($12^\circ$), Fornax ($5^\circ$) & Cen A ($5^\circ$) | 21,640.2 | 17,153.0 | 75.5% |
| After $D \le 30\,\mathrm{Mpc}$ massive halos ($1\,R_{\mathrm{vir}}$) | 18,950.7 | 15,150.0 | 66.7% |
| **Primary lonely sky (+ 754 KT17 groups)** | **18,589.5** | **14,850.2** | **65.4%** |
| Sensitivity: $D \le 18\,\mathrm{Mpc}$, $1.0\,R_{\mathrm{vir}}$ | 19,605.8 | 15,678.1 | 69.0% |
| Sensitivity: $D \le 25\,\mathrm{Mpc}$, $1.0\,R_{\mathrm{vir}}$ | 18,956.5 | 15,160.3 | 66.7% |
| Sensitivity (Strict): $D \le 30\,\mathrm{Mpc}$, $1.5\,R_{\mathrm{vir}}$ | 16,857.1 | 13,503.7 | 59.4% |

![All-sky Galactic Mollweide projection of the Stage 3 lonely-sky HEALPix mask intersected with Legacy Survey DR10.1](../../../figures/s03_isolation/fig01_lonely_sky_mollweide.png)

![Cumulative local-volume massive-galaxy census and Legacy DR10.1 unmasked area sensitivity across buffer distances and halo radii](../../../figures/s03_isolation/fig02_isolation_sensitivity_and_census.png)

**Impact.** Increasing the isolation buffer from $18$ to $30\,\mathrm{Mpc}$
costs only 5.3% of Legacy DR10.1 area (`15,678 -> 14,850 deg^2`), and even
widening every massive halo to $1.5\,R_{\mathrm{vir}}$ still leaves
$13{,}504\,\mathrm{deg}^2$ of clean lonely sky. Both `is_lonely_primary` and
`is_lonely_strict` flags are saved per pixel in
`~/data/gaia/storage/isolation/s03_lonely_sky_mask_order8_v1.parquet` so Stage 4
candidates automatically inherit both primary and strict isolation tags.

---

## 3. $G$-Stratified Stage 4 Candidate-Volume Forecast

**Context.** Before launching Stage 4 across $14{,}850\,\mathrm{deg}^2$, we need
an empirical, magnitude-stratified candidate-count forecast to budget ESA/LSDB
queries, Stage 5 DataLink calls (`EPOCH_ASTROMETRY`, `XP`), and storage well
below the 30 GB cap.

**Execution.** Using the combined $4.613\,\mathrm{deg}^2$ isolated outer
background rings around Centaurus A (`60–90 kpc`) and M104 (`100–150 kpc`) from
Stage 2B, we measured the Option D surface density as a function of limiting
$G_{\mathrm{v3.5}}$ magnitude and scaled it to both a $300\,\mathrm{deg}^2$
Stage 4 pilot patch and the full $14{,}850\,\mathrm{deg}^2$ lonely-sky footprint.

**Evidence.** Exact projections are recorded in
<a class="record_badge" href="../../records/s03_isolation/s03_stage4_volume_forecast.csv" title="records/s03_isolation/s03_stage4_volume_forecast.csv">s03_stage4_forecast.csv</a>:

| Limiting $G_{\mathrm{v3.5}}$ | Outer-ring Option D ($4.61\,\mathrm{deg}^2$) | Isolated density ($\mathrm{deg}^{-2}$) | $300\,\mathrm{deg}^2$ pilot forecast | Full $14{,}850\,\mathrm{deg}^2$ forecast |
| --- | --- | --- | --- | --- |
| $G \le 19.5$ | 0 | $0.00$ ($< 0.40$ at $1\sigma$) | 0 ($< 121$) | 0 ($< 6{,}007$) |
| $G \le 20.0$ | 2 | 0.43 | ~130 | **~6,439** |
| $G \le 20.5$ | 5 | 1.08 | ~325 | **~16,097** |
| $G \le 21.0$ | 20 | 4.34 | ~1,301 | **~64,387** |
| $G \le 21.5$ | 55 | 11.92 | ~3,577 | **~177,065** |

**Impact.** Stage 4 can cleanly execute a **two-tier rollout**:

1. **Tier 1 (Full-footprint Bright Lonely UCDs, $G \le 20.0$, all $14{,}850\,\mathrm{deg}^2$):**
   ~6,400 Option D candidates — small enough for 100% DESI/SDSS/NED cross-matching,
   Gaia DR4 `EPOCH_ASTROMETRY` + `XP` vetting, and Legacy cutout inspection in a
   single session (~0.2 GB storage).
2. **Tier 2 (Full-depth Pilot $G \le 21.5$ on 300–500 $\mathrm{deg}^2$ $\to$ Full Footprint):**
   ~3,600–6,000 pilot candidates to verify faint-end artifact suppression before
   checkpointed full-footprint streaming (~2–4 GB total storage, still <15% of the
   30 GB cap).

---

## 4. Stage 3 Integrity Gate & Storage Audit

- **7-Mode Integrity Audit:**
  - Verified Legacy DR10.1 MOC agreement between exact `mocpy` (`22,722.9 deg^2`)
    and order-8 HEALPix raster (`22,718.6 deg^2`, 0.02% discrepancy).
  - Verified 15/15 benchmark nearby massive systems masked, 7/7 unit tests passing,
    and programmatic $\ge 9.0\,\mathrm{pt}$ font floor + visual inspection of both
    figures (`fig01`–`fig02`).
  - Logged SHA-256 checksums of all Stage 3 Parquet catalogs, CSV records, and
    figures to `~/data/gaia/storage/manifests/provenance.csv`.
- **Cumulative sandbox storage (`~/data/gaia/`):** **0.88 GiB / 30.0 GiB cap** (2.9%).
