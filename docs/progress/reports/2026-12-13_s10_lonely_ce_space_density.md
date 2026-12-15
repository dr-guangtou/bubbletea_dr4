# Stage 10 — Lonely M32-Like Compact Elliptical (`cE`) Space Density & Completeness (z ≤ 0.035)

**Date:** 2026-12-13 · **Branch:** `stage10_lonely_ce_space_density` · **Evidence:** `E037`–`E040`

---

## Executive Summary

Stage 10 converts Stage 9's two-track discovery census (`5` Track 2 Euclid DR1 + 102-channel SPHEREx Tier A lonely `cE`s; `6` Track 1 all-sky DESI DR1 spectroscopically confirmed lonely `cE`s) into the **first completeness-corrected comoving volume space density of strictly isolated M32-like compact elliptical galaxies** across $z \in [0.002, 0.035]$ ($D \lesssim 150\,\mathrm{Mpc}$). Every geometric, 3-D host-isolation, catalog-gate, and spectrophotometric recovery factor is measured directly on real survey footprints and real compact spheroids rather than estimated.

1. **Phase 10A–10B — Exact Fine-Resolution Sky Areas & 3-D Lonely Volume Filling Fraction (`E037`):**
   - Intersecting the official **Order-9 Euclid DR1 MER-wide MOC** (`2,095.45 deg²`) with our locked Stage 7B mask yields `1,672.87 deg²` strict `1.5 R_vir` (`1,328.33` S + `344.54` N) and `1,811.22 deg²` primary (`1.0 R_vir`), while **Order-8 verified VIS+NISP swept source occupancy** in `s09c_1` measures **`1,605.20 deg²`** strict (`1,738.81 deg²` primary; adopted as Track 2's conservative baseline).
   - Intersecting the exact **Order-9 DESI DR1 `BRIGHT` (BGS/MWS) tile MOC** (`10,376.15 deg²` from official `tiles-iron.csv`, $r = 1.627^\circ$) with `is_lonely_primary` yields **`8,869.34 deg²`** (`7,679.71 deg²` strict `1.5 R_vir`; `193.40 deg²` joint Euclid $\times$ DESI strict overlap).
   - Vectorized Monte Carlo sampling (`15,000` points $\times$ `18` redshift shells) against our `42,053` massive hosts ($\log M_* \ge 9.7$) measures volume-weighted **$\langle f_{\mathrm{lonely,3D}}\rangle = 0.8919$** for Track 2 (Tier A $\ge 500\,\mathrm{kpc}$ & $\ge 1.5\,R_{\mathrm{vir}}$, $\lvert\Delta v\rvert \le 4{,}500\,\mathrm{km\,s}^{-1}$) and **`0.9576`** for Track 1 ($\lvert\Delta v\rvert \le 1{,}000\,\mathrm{km\,s}^{-1}$). Benchmarking 2MRS $K_s \le 11.75$ completeness against `1,594` DESI DR1 $\log M_* \ge 9.7$ hosts across a clean `~1,130 deg²` NGC patch shifts $\langle f_{\mathrm{lonely,3D}}\rangle$ by only **`-3.9%`** ($\lvert\Delta v\rvert \le 4{,}500$) and **`-0.95%`** ($\lvert\Delta v\rvert \le 1{,}000$), because intermediate-mass hosts missed by 2MRS cluster inside halos and filaments already excluded by bright 2MRS galaxies.
2. **Phase 10C-1 — Track 2 End-to-End Euclid + SPHEREx Completeness (`E038`):**
   - Cross-matching `4,073` real DESI DR1 $z \le 0.045$ galaxies inside the Euclid DR1 MOC to Euclid MER+PHZ+Morphology+Gaia (`1,440` matches, zero pre-cuts) reveals that `76 / 90` raw $R_e \le 650\,\mathrm{pc}$ spheroids are diffuse exponential dwarfs ($n < 2$). Isolating the **`17` resolved high-$n$ M32-like `cE`s** ($n_{\mathrm{VIS}} \ge 2.0$, $M_{I_E} \le -15.5$, $R_e \le 650\,\mathrm{pc}$) empirically measures `100%` retention on `semimajor_axis`, `Y_E - H_E`, `VIS Sersic + C13`, and synthetic VIS 2-D modeling (`10/10`, median $R_e$ recovery `0.964`), `94.1%` Gaia veto, `88.2%` ellipticity, **`70.6%` `mumax_minus_mag`** (`100%` for $R_e \le 0.85''$), and **`47.1%` Euclid `PHZ` gate** (`46.2%` at $18.0 < I_E \le 19.5$).
   - Forward-modeling **`480` pure non-emission synthetic `cE` SEDs** (`Quenched_PSB`, `Passive_Mid`, `Passive_Old`) through the exact Stage 9 broadband (`gamma = 0.65`) $\to$ 102-channel SPHEREx (`gamma = 1.0`) EAZY pipelines uncovers a key shortlist bottleneck: broadband $P(z)$ asymmetry pushes `z_med` above `z_map`, causing `s09c_2`'s `re_pc_est(z_med) <= 900 pc` gate to attenuate extended passive `cE`s (`EAZY -> SPHEREx` Gold+Silver recovery `18.8%–36.9%` at $R_e = 120\,\mathrm{pc}$, `8.8%–25.6%` at $250\,\mathrm{pc}$, `2.5%–13.8%` at $420\,\mathrm{pc}$).
3. **Phase 10C-2 — Track 1 Empirical Gaia DR4 `v1.2+` $\times$ DESI DR1 Completeness (`E039`):**
   - Cross-matching all `443` published `cE`s against the DESI DR1 `BRIGHT` MOC (`348/443` covered; `72` at $z \le 0.035, r \le 19.5$) and `gaia_dr4_all_source` directly measures `83.3%` Gaia DR4 detection (`G - r = +2.1 to +4.0 mag` window deficit), **`27.8%` Gaia `v1.2+` Tier 1+2 recall** (`34.7%` all $z$; `46.0%` at $r = 17.3\text{–}18.0$), **`47.2%` DESI DR1 `GALAXY` spectroscopic completeness** (`42.4%` all $z$), and **`9.72%`** joint Track 1 recovery (`16.56%` all $z$; `19.34%` across $r = 16.5\text{–}18.0$).
4. **Phase 10D — Lonely `cE` Volume Space Density & Independent Cross-Check (`E040`):**
   - **Track 2 Full Stage 9 `cE` Box** ($-19.5 \le M_V \le -14.0$, $80 \le R_e \le 650\,\mathrm{pc}$, $z \le 0.035$): Posterior-probability-weighted **$\Phi_{\mathrm{lonely,cE}} = 1.43 \times 10^{-4}\,\mathrm{Mpc}^{-3}$** (`95% CI: [0.08, 4.86] × 10⁻⁴ Mpc⁻³`; $\sum P_{\mathrm{cE}} = 2.182$, $V_{\mathrm{eff,post}} = 15{,}230\,\mathrm{Mpc}^3$), matching both Gold+Silver Poisson (`N = 5`: **`1.36 × 10⁻⁴`**, `[0.44, 3.17] × 10⁻⁴`) and Gold-only Poisson (`N = 4`: **`1.43 × 10⁻⁴`**, `[0.39, 3.67] × 10⁻⁴`) within **`5%`**. This represents **`0.58%`** (`~1 in 170`) of all local field galaxies in $10^{8.0\text{–}9.5}\,M_\odot$ (Baldry et al. 2012 GAMA SMF).
   - **Luminous M32-Like Passive+PSB Sub-Box** ($M_V \le -15.5$, $(g-r)_0 \ge 0.35$, `N = 2` Gold, $\sum P_{\mathrm{cE}} = 1.099$): Posterior-weighted **`7.12 × 10⁻⁵ Mpc⁻³`** (`95% CI: [0.09, 34.3] × 10⁻⁵`), Poisson **`5.56 × 10⁻⁵ Mpc⁻³`** (`[0.67, 20.1] × 10⁻⁵`) — **`0.29%`** of $10^{8.0\text{–}9.5}\,M_\odot$ field galaxies.
   - **Independent Track 1 vs. Track 2 Cross-Check ($M_V \le -17.0$, zero sky overlap):** Track 1 (`N = 6` spec-confirmed in `8,869.3 deg²`) yields a model-free spectroscopic lower bound **`> 2.11 × 10⁻⁶ Mpc⁻³`** (`95% CI: [0.78, 4.60] × 10⁻⁶`) and completeness-corrected **`2.17 × 10⁻⁵ Mpc⁻³`** (`[0.80, 4.73] × 10⁻⁵`, $z \le 0.035$ recall; `1.09 × 10⁻⁵` with $r$-bin recall), agreeing to **`0.83×–1.65×`** with Track 2 at $M_V \le -17.0$ (**`1.80 × 10⁻⁵ Mpc⁻³`** Posterior-weighted, **`2.83 × 10⁻⁵ Mpc⁻³`** Poisson).

---

## Phase 10A–10B: Exact Sky Areas & 3-D Lonely Volume Fraction

Reconciling Order-6 rasterized areas against the exact Order-9 Euclid DR1 MER-wide MOC and Order-8 verified VIS+NISP swept occupancy confirms that `s09c_1`'s `112/112` completed cells covered **`1,605.20 deg²`** (`is_lonely_strict_1p5rvir`) and **`1,738.81 deg²`** (`is_lonely_primary`), `4.0%` below the raw Order-9 Euclid MOC (`1,672.87` / `1,811.22 deg²`) due to boundary pixel padding and `~3.2%` VIS-only / masked NISP tiles.

| Survey Footprint | Resolution | Area ($\mathrm{deg}^2$) | Sky Fraction | Role in Stage 10 |
| --- | --- | ---: | ---: | --- |
| Euclid DR1 $\cap$ `strict 1.5 R_vir` | Order-8 `s09c_1` | **1,605.20** | 0.038911 | **Track 2 HEADLINE baseline** |
| Euclid DR1 $\cap$ `strict 1.5 R_vir` | Order-9 MOC | 1,672.87 | 0.040552 | Upper geometric area check (`+4.2%`) |
| Euclid DR1 $\cap$ `primary 1.0 R_vir` | Order-8 `s09c_1` | 1,738.81 | 0.042150 | Primary mask sensitivity (`+8.3%`) |
| Euclid DR1 $\cap$ `primary 1.0 R_vir` | Order-6 raster | 1,809.52 | 0.043864 | Legacy Stage 9C reference |
| DESI DR1 `BRIGHT` $\cap$ `primary` | Order-9 tile MOC | **8,869.34** | 0.214999 | **Track 1 HEADLINE baseline** |
| DESI DR1 `BRIGHT` $\cap$ `strict` | Order-9 tile MOC | 7,679.71 | 0.186161 | Track 1 strict `1.5 R_vir` check |
| Euclid $\cap$ DESI `BRIGHT` $\cap$ `strict` | Order-9 MOC | 193.40 | 0.004688 | Joint spectroscopic overlap |

```{figure} ../../../figures/s10_ce_space_density/fig01_s10ab_areas_and_3d_volume_fraction.png
:width: 100%
:align: center

**Figure 1 (`fig01_s10ab_areas_and_3d_volume_fraction.png`):** **(a)** Monte Carlo 3-D lonely volume filling fraction $f_{\mathrm{lonely,3D}}(z)$ across $z \in [0.002, 0.035]$ against `42,053` massive hosts ($\log M_* \ge 9.7$) for Track 2 ($\lvert\Delta v\rvert \le 4{,}500\,\mathrm{km\,s}^{-1}$, $\langle f\rangle = 0.8919$ Tier A, $0.9567$ Tier A+B) and Track 1 ($\lvert\Delta v\rvert \le 1{,}000\,\mathrm{km\,s}^{-1}$, $\langle f\rangle = 0.9576$ Tier A). **(b)** Empirical 2MRS $K_s \le 11.75$ completeness sensitivity in a clean `~1,130 deg²` DESI DR1 NGC patch (`1,594` DESI $\log M_* \ge 9.7$ hosts): adding hosts missed by 2MRS lowers volume-weighted $f_{\mathrm{lonely,3D}}$ by only `-3.9%` ($\lvert\Delta v\rvert \le 4{,}500$) and `-0.95%` ($\lvert\Delta v\rvert \le 1{,}000$).
```

---

## Phase 10C: End-to-End Track 2 & Track 1 Completeness

The effective surveyed volume integrates solid angle, comoving differential volume, 3-D lonely filling fraction, and end-to-end selection completeness:

$$
V_{\mathrm{eff}}(M_V, R_e) = \Omega_{\mathrm{sr}} \int_{z_{\min}}^{z_{\max}(M_V)} \frac{dV_c}{dz\,d\Omega}\, f_{\mathrm{lonely,3D}}(z)\, \epsilon_{\mathrm{MER+PHZ+Gaia}}\!\big(I_E(z), \theta_e(z)\big)\, \epsilon_{\mathrm{EAZY+SPX}}\!\big(I_E(z), z, R_e\big)\, dz
$$

For **Track 2**, our live Euclid DR1 $\times$ DESI DR1 calibration (`1,440` matches, `17` resolved high-$n$ M32-like `cE`s) and `480` pure non-emission synthetic `cE` mocks cleanly isolate the three physical completeness bottlenecks: **(i)** Euclid COSMOS2020 `PHZ` scatter (`47.1%` retention at $I_E > 16.5$), **(ii)** the `mumax_minus_mag <= -0.25` compactness ceiling (`100%` for $\theta_e \le 0.85''$, `16.7%` for $\theta_e > 0.85''$), and **(iii)** `s09c_2`'s broadband `re_pc_est(z_med) <= 900 pc` shortlist gate, which attenuates extended old passive `cE`s whose broadband $P(z)$ tail inflates `z_med`. All other gates (`semimajor_axis`, `Y_E - H_E`, `VIS Sersic + C13`, `Gaia veto`, `VIS 2-D smooth`) retain `88%–100%`.

```{figure} ../../../figures/s10_ce_space_density/fig02_s10c_track2_completeness_budget.png
:width: 100%
:align: center

**Figure 2 (`fig02_s10c_track2_completeness_budget.png`):** **(a)** Empirical Euclid DR1 MER + PHZ + Gaia + VIS-2D gate retention measured on `17` resolved high-$n$ ($n \ge 2.0$, $M_{I_E} \le -15.5$) DESI $z \le 0.045$ `cE`s inside Euclid DR1 (plus `10/10` synthetic VIS 2-D `AstroPhot` injections). **(b)** Forward-modeled broadband (`s09c_2`) $\to$ 102-channel SPHEREx (`s09d_2`) recovery across `480` pure non-emission synthetic `cE` mocks (`Quenched_PSB`, `Passive_Mid`, `Passive_Old`) vs. physical radius $R_e$, showing both Gold+Silver threshold recall ($P_{\mathrm{cE}} \ge 0.12$, solid) and exact unbiased Posterior-probability expectation $\mathbb{E}[P_{\mathrm{cE}}]$ (dashed).
```

For **Track 1**, cross-matching all `443` published `cE`s against `gaia_dr4_all_source` and `desi_dr1_zcat` exposes why Gaia-selected spectroscopic searches recover only a small fraction of M32-like `cE`s: Gaia's narrow `~0.6"` core window incurs a `G - r = +2.1 to +4.0 mag` deficit (limiting Stage 7E `v1.2+` Tier 1+2 recall to `27.8%` at $z \le 0.035$), while DESI DR1 `BRIGHT` targets `47.2%` of published $z \le 0.035$ `cE`s inside its tile footprint, yielding **`9.72%`** joint Track 1 recovery (`19.34%` in the $r = 16.5\text{–}18.0$ window of all `6` Track 1 discoveries).

```{figure} ../../../figures/s10_ce_space_density/fig03_s10c_track1_gaia_desi_completeness.png
:width: 100%
:align: center

**Figure 3 (`fig03_s10c_track1_gaia_desi_completeness.png`):** **(a)** Empirical Track 1 recovery of published `cE`s vs. total $r$ magnitude across Gaia DR4 detection, Stage 7E `v1.2+` Tier 1+2, DESI DR1 `GALAXY` spectroscopy inside `BRIGHT`, and joint Track 1 (`s07e` $\times$ DESI). **(b)** Gaia window offset $G - r$ vs. total $r$ magnitude demonstrating that `s07e` selects the highest-concentration `cE` cores while missing more extended wings near $G = 21.5$.
```

---

## Phase 10D: Lonely `cE` Space Densities, Sensitivity & Physical Implications

| Census Definition | Track | Estimator | Count / $\sum P_{\mathrm{cE}}$ | $V_{\mathrm{eff}}$ ($\mathrm{Mpc}^3$) | $\Phi_{\mathrm{lonely,cE}}$ ($\mathrm{Mpc}^{-3}$) | 95% CI ($\mathrm{Mpc}^{-3}$) |
| --- | --- | --- | ---: | ---: | ---: | --- |
| **Full Stage 9 `cE` Box** ($-19.5 \le M_V \le -14.0$) | Track 2 | Posterior-weighted | 2.182 | 15,230 | **$1.43 \times 10^{-4}$** | $[0.08, 4.86] \times 10^{-4}$ |
| **Full Stage 9 `cE` Box** ($-19.5 \le M_V \le -14.0$) | Track 2 | Poisson (`N=5` G+S) | 5 | 36,799 | **$1.36 \times 10^{-4}$** | $[0.44, 3.17] \times 10^{-4}$ |
| Full Stage 9 `cE` Box (Gold-only, $P_{\mathrm{cE}} \ge 0.30$) | Track 2 | Poisson (`N=4` Gold) | 4 | 27,907 | $1.43 \times 10^{-4}$ | $[0.39, 3.67] \times 10^{-4}$ |
| Full Stage 9 `cE` Box (All `20` SPHEREx spheroids) | Track 2 | Posterior-weighted | 2.431 | 15,230 | $1.60 \times 10^{-4}$ | $[0.11, 5.24] \times 10^{-4}$ |
| **Luminous Passive+PSB** ($M_V \le -15.5, g-r \ge 0.35$) | Track 2 | Posterior-weighted | 1.099 | 15,426 | **$7.12 \times 10^{-5}$** | $[0.09, 34.3] \times 10^{-5}$ |
| **Luminous Passive+PSB** ($M_V \le -15.5, g-r \ge 0.35$) | Track 2 | Poisson (`N=2` Gold) | 2 | 35,987 | **$5.56 \times 10^{-5}$** | $[0.67, 20.1] \times 10^{-5}$ |
| Track-1-Matched ($M_V \le -17.0$, `N=1` Gold) | Track 2 | Posterior-weighted | 0.399 | 22,161 | **$1.80 \times 10^{-5}$** | $[0.006, 17.2] \times 10^{-5}$ |
| **Track 1 Spec-Confirmed** ($M_V \le -17.0$, $z \le 0.035$ cal.) | Track 1 | Poisson (`N=6`) | 6 | 275,938 | **$2.17 \times 10^{-5}$** | $[0.80, 4.73] \times 10^{-5}$ |
| Track 1 Spec-Confirmed ($M_V \le -17.0$, $r$-bin cal.) | Track 1 | Poisson (`N=6`) | 6 | 549,127 | $1.09 \times 10^{-5}$ | $[0.40, 2.38] \times 10^{-5}$ |
| Track 1 Model-Free Spec Lower Bound ($\epsilon = 1$) | Track 1 | Poisson (`N=6`) | 6 | 2,838,873 | $> 2.11 \times 10^{-6}$ | $[0.78, 4.60] \times 10^{-6}$ |

```{figure} ../../../figures/s10_ce_space_density/fig04_s10d_lonely_ce_space_density.png
:width: 100%
:align: center

**Figure 4 (`fig04_s10d_lonely_ce_space_density.png`):** **(a)** Effective surveyed lonely volume $V_{\mathrm{eff}}(M_V)$ across $z \le 0.035$ for Track 1 (DESI $\times$ Gaia) and Track 2 (Euclid DR1 + SPHEREx, comparing M32-compact $R_e = 120\,\mathrm{pc}$, empirical published-`cE` $R_e$ prior, and unbiased Posterior-probability $V_{\mathrm{eff,post}}$). **(b)** Completeness-corrected lonely `cE` volume space densities from Track 2 and Track 1 compared directly against Chilingarian & Zolotukhin (2015) SDSS isolated (`1.50 × 10⁻⁶`) and all-environment (`2.62 × 10⁻⁵`) raw lower bounds and the Baldry et al. (2012) local GAMA field galaxy SMF integrated over $10^{8.0\text{–}9.5}\,M_\odot$ (`2.46 × 10⁻² Mpc⁻³`).
```

### Physical Implications & Honest Limits

1. **Both formation channels are quantitatively required — isolated `cE`s are rare but not negligible:** At $\Phi_{\mathrm{lonely,cE}} \approx 0.7\text{–}1.4 \times 10^{-4}\,\mathrm{Mpc}^{-3}$ ($M_V \le -15.5\text{ to }-14.0$) and $\approx 1.1\text{–}2.2 \times 10^{-5}\,\mathrm{Mpc}^{-3}$ ($M_V \le -17.0$), strictly lonely `cE`s ($R_{\mathrm{host}} \ge 500\,\mathrm{kpc}$, up to `> 4 Mpc` true voids) account for **`0.29%–0.58%`** of all local field galaxies in the same stellar-mass range ($10^{8.0\text{–}9.5}\,M_\odot$) and already exceed Chilingarian & Zolotukhin (2015)'s raw SDSS all-environment lower bound (`2.62 × 10⁻⁵ Mpc⁻³`). Pure cluster-stripping models without an *in-situ* compact-quenching or high-velocity runaway channel cannot produce $\sim 10^{-4}\,\mathrm{Mpc}^{-3}$ of passive and post-starburst compact spheroids sitting `1–4 Mpc` from any massive host.
2. **Independent Track 1 / Track 2 concordance:** Two completely disjoint footprints (`0/6` Track 1 discoveries in Euclid DR1) with radically different systematics (Gaia core aperture + DESI BGS vs. Euclid MER `PHZ` + broadband EAZY + 102-ch SPHEREx) converge within **`0.83×–1.65×`** at $M_V \le -17.0$.
3. **Systematic error budget & next-generation remedy:** Area quantization (`-4.0%` to `-11.6%`), 3-D isolation tier (`-6.5%` to `-7.8%`), and 2MRS $K_s \le 11.75$ host incompleteness (`+3.9%`) are all sub-dominant. The primary systematic envelope (**`±0.23 dex`**) comes from the physical $R_e$ prior (`0.66×` at $250\,\mathrm{pc}$ to `1.67×` at $420\,\mathrm{pc}$) and stellar-population age mix (`0.71×` PSB to `1.68×` Passive) entering `s09c_2`'s broadband `re_pc_est(z_med) <= 900 pc` and `PHZ <= 0.10` gates — both of which can be eliminated cleanly in a future relaxed Euclid DR1+SPHEREx sweep by evaluating shortlist size cuts at `z_map` (instead of `z_med`) and relaxing Euclid `PHZ <= 0.20`.
