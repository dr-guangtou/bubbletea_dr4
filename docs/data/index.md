# Data Organization & Provenance

Bulk catalogs, HATS caches, image cutouts, and intermediate products are stored
**outside Git** under `~/data/gaia/storage/` (configurable via the
`BUBBLETEA_DR4_DATA` environment variable), strictly respecting the **30 GB**
cumulative disk cap across `~/data/gaia/` (`6.49 GiB` total as of 2026-12-10:
`4.9 GiB` storage + `1.6 GiB` repository). A hard **100 MB** pre-commit hook
enforces repository cleanliness.

## External Storage Layout (`~/data/gaia/storage/`)

| Subdirectory | Contents | Provenance tracking |
| --- | --- | --- |
| `raw/` | Immutable downloaded catalog tables (HECATE, Kourkchi+17, Harris, DR4 slices) | `manifests/provenance.csv` |
| `benchmarks/` | Stage 1 DR4 + Legacy DR10.1 spectroscopic UCD & control tables (`6,284` rows) | `manifests/provenance.csv` |
| `catalogs/` | Derived isolation catalogs, HEALPix order-8 lonely-sky masks, and host catalogs | `manifests/provenance.csv` |
| `s04_lonely_search/` | Stage 4A Euclid-South pilot (`327.3 deg²`) and Stage 4B full bright (`14,850 deg²`) tile caches | Reproducible from Stage 4 scripts |
| `s05_verification/` | DR4 DataLink `EPOCH_ASTROMETRY` & `MEAN_SPECTRUM_XP` XML/VOTable products, Euclid-North audit tables | Reproducible from Stage 5 scripts |
| `s05_spherex/` | Deblended `spherex_psb` forced ePSF spectrophotometry (`0.75–5.0 µm`) for `36` master objects | Cached JSON/parquet results |
| `s06_photoz/` | `eazy-photoz` templates (`201 MB`), `557`-filter `s06b_filters.res`, `24` Euclid NISP `RGS` 1-D FITS, `36` compact VIS+PSF bundles (`<15 MB`), and Stage 6C/6D fit tables | `records/s06_photoz_structure/` |
| `s07_allsky/` | Phase 7A order-6 density/crowding/dust map, Phase 7B `9,816`-host $D \le 50\,\mathrm{Mpc}$ atlas & locked mask, Phase 7C.1 vetted faint anchor, Phase 7D `1,810 deg²` Euclid audit, Phase 7E `550`-tile all-sky archive (`6.85M` rows) & `203,891`-row 5-survey cross-matched catalog | `records/s07_allsky_census/`, `manifests/provenance.csv` |
| `cutouts/` & `cache/` | Legacy Survey DR10 / Euclid VIS cutouts and local LSDB HATS partition caches | Reproducible from queries |
| `manifests/` | Lock-safe SHA-256 `provenance.csv` ledger | Managed by `bubbletea_dr4.provenance` |

## Verified Live Backends (Stages 0–7)

* **NOIRLab Astro Data Lab TAP (`ls_dr10.tractor`):** Fast Q3C-indexed (`q3c_radial_query(...) = 't'`)
  endpoint (`https://datalab.noirlab.edu/tap/sync`) used in Stage 7 for spatially sorted,
  super-chunk-checkpointed all-sky Legacy Survey DR10.1 + unWISE cross-matching (`155,238 / 157,098`
  matched at `98.8%` reliability without LSDB HATS HTTP drop-outs).

* **Primary bulk/regional catalog backend:** LSDB HATS (`https://data.lsdb.io/hats/`),
  serving `gaia_dr4` (2.00B rows, 123 cols), `gaia_dr4_all_source` (2.79B
  pre-merged rows, 230 cols including SEAPipe `sea_env_flag`), `gaia_dr4_nss_*`,
  `gaia_dr4_vari_*`, `gaia_dr4_dr3_neighbourhood`, `legacysurvey_dr10.1`
  (2.83B rows, 60.7% sky with forced unWISE), `desi/desi_dr1_zcat_2026-10`, and
  `sdss_dr18_specphotoall`.
* **ESA Gaia Archive TAP + DataLink:** Authenticated ESA Gaia TAP
  (`https://gea.esac.esa.int/tap-server/tap`, using `ESA_DATA_USER` / `ESA_DATA_PASS`
  from `~/.zprofile`, never logged or committed) for primary-key HEALPix `source_id`
  sweeps and per-source DataLink `EPOCH_ASTROMETRY` + `MEAN_SPECTRUM_XP` retrievals.
* **ESA Euclid DR1 Archive:** Anonymous Euclid TAP (`dr1.mer_catalogue_wide_survey`,
  `dr1.mer_morphology_wide_survey`, `dr1.phz_photo_z_wide`, `dr1.spectro_z_spe_galaxy_candidates_wide`),
  `sas-cutout` VIS/FLAG cutouts, HTTP `Range` partial reads of `GRID-PSF-VIS` FITS tiles,
  and ESA DataLink 1-D NISP Red Grism (`RGS`) spectra.
* **SPHEREx DR1 + QR3 + Calibration:** Local/IRSA R7 SPHEREx spectral images and
  official `dr1_spectral_channels_spx_cal-sch-v2-2026-229.fits` LVF response metadata
  processed via `spherex_psb` joint neighbor-deblended ePSF photometry.
