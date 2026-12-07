# D001: Clean Gaia DR4 Sandbox & Adopted Project Standards

**Date:** 2026-12-07  
**Status:** Active (pending PI review of `docs/SPEC.md`)

## Context

The legacy `bubbletea` repository combined Gaia DR3 research pipelines with an
extensive three-part undergraduate Observational Astronomy course, accumulated
unrepaired reference-label bugs (BT-038 Voggel Rank-E/star misclassifications),
and relied on DR3 columns removed or rescaled in Gaia DR4
(`astrometric_excess_noise_sig`, `phot_bp_rp_excess_factor`, `ruwe`).

## Decisions

1. **Clean, git-versioned sandbox (`~/data/gaia/bubbletea_dr4/`):** Start a
   clean, general-purpose Gaia DR4 + UCD research framework outside legacy
   `bubbletea`, keeping bulk catalogs and cutouts separate in
   `~/data/gaia/storage/` (100 MB hard pre-commit repo guard).
2. **General-purpose core + Lonely UCD fast-track:** Structure reusable modules
   for any Gaia DR4 + imaging UCD search ($D \lesssim 30\,\mathrm{Mpc}$), with
   "lonely" UCDs closer than Virgo ($D < 18\,\mathrm{Mpc}$) implemented as
   Science Case 1.
3. **Strict spectroscopic-only positive truth & first-principles physics:**
   Exclude unconfirmed literature candidates from training/calibration; derive
   selectors from Gaia DR4 hardware and data-reduction physics (`gaia_fun`).
4. **Dual data-access stack:** Use LSDB HATS (`gaia_dr4`,
   `gaia_dr4_all_source`, `legacysurvey_dr10.1`, `desi_dr1_zcat`,
   `sdss_dr18_specphotoall`) as the primary bulk/regional engine and
   authenticated ESA Gaia Archive TAP + DataLink (`ESA_DATA_USER` /
   `ESA_DATA_PASS`) for companion extragalactic tables and epoch products.
5. **Adopted `muse_fun` / `star_forming_clusters` standards:**
   * **`note-style` v0.6 HTML documentation** (Sphinx + MyST + customized Furo,
     bundled Source Sans 3 / Source Code Pro fonts + MathJax 4.1.3, dark-first
     theme, 2-column card grids, `.record_badge` evidence links, `-E -W` build
     gate, dedicated preview port `8772`).
   * **Progress + evidence discipline:** `docs/progress/`, `docs/evidence/`,
     `docs/decisions/`, `docs/integrity_checklist.md`, committed `records/`,
     locked YAML `config/runs/`, and lock-safe SHA-256 `provenance.csv`.
   * **Publication-ready visualization:** PNG-only output, LaTeX fonts,
     `cmcrameri` Scientific Colour Maps, 1:1 journal print widths at 300 dpi,
     and programmatic $\ge 9.0\,\mathrm{pt}$ font-floor verification.
