# Knowledgebase & Gaia DR4 Physics

Technical reference notes grounding `bubbletea_dr4`'s first-principles
selection in Gaia DR4 hardware, window geometry, and UCD astrophysics.
Primary DR4 paper summaries live in the companion `gaia_fun` repository
(`docs/extragalactic/extended_sources.md`, `docs/core/astrometry.md`,
`docs/core/photometry.md`, `docs/core/non_single_stars.md`, and
`docs/release/known_issues.md`).

Planned project-specific tutorials (authored as Stages 1–2 progress):

- **Gaia DR4 Marginally Resolved Sources**: Quantitative mapping from physical
  UCD $(M_V, R_e, D)$ to `astrometric_gof_al`, `astrometric_excess_noise`,
  `ipd_frac_high_gof`, `sea_env_flag`, and $(F_{BP} + F_{RP}) / F_G$.
- **Legacy Survey DR10.1 + unWISE Optical–IR Separation**: Separating
  $D < 18\,\mathrm{Mpc}$ old stellar systems from $z > 0.05$ compact galaxies,
  QSOs, and faint Galactic dwarfs.
- **Gaia DR4 Epoch Astrometry & Scan-Angle Physics**: Testing static extended
  structure ($\cos 2\psi, \sin 2\psi$) against true stellar proper motion
  ($\mu \cdot t$).
