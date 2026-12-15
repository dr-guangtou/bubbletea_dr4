# Data Organization & Provenance

Bulk catalogs, HATS caches, image cutouts, and intermediate products are stored
**outside Git and Dropbox** under `~/data/gaia/storage/` (configurable via the
`BUBBLETEA_DR4_DATA` environment variable), with the local `uv` virtual
environment placed alongside them at `~/data/gaia/venvs/bubbletea_dr4`
(`UV_PROJECT_ENVIRONMENT`), strictly respecting the **30 GB** cumulative disk
cap across `~/data/gaia/` (`7.18 GiB` total as of 2026-12-15: `5.71 GiB`
storage + `1.47 GiB` external venv after migrating the repository to
`~/Dropbox/work/project/bubbletea_dr4/`, leaving `22.82 GiB` free headroom). A
hard **100 MB** pre-commit hook enforces repository cleanliness.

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
| `s07_allsky/` | Phase 7A order-6 density/crowding/dust map, Phase 7B `9,816`-host $D \le 50\,\mathrm{Mpc}$ atlas & locked mask, Phase 7C.1 vetted faint anchor, Phase 7D `1,810 deg²` Euclid audit, Phase 7E `550`-tile all-sky archive (`6.85M` rows) & `203,891`-row 5-survey cross-matched catalog, Phase 7F Top 3 full-depth SPHEREx | `records/s07_allsky_census/`, `manifests/provenance.csv` |
| `s08_faint_census/` | Stage 8A expanded Tier 1+2 Euclid VIS 2-D fits & `96`-exp NIR-deblended SPHEREx verification (`+2` new premier UCDs); Stage 8B faint ($G \le 21.5$) space-density products | `records/s08_faint_census/` |
| `s09_lonely_ce/` | Unified `42,925`-host 3-D catalog (`2MRS` + cleaned Stage 7B), Track 1 DESI DR1 1-D spectra (`track1_desi_spectra/`), Track 2 `112`-cell Euclid DR1 MER sweep (`261,918` rows), VIS 2-D fits, and `64`-exp SPHEREx `EAZY` cache | `records/s09_lonely_ce/` |
| `s10_ce_space_density/` | Official DESI DR1 `tiles-iron.csv`, `1,594`-host DESI NGC completeness patch, `1,440`-row real Euclid $\times$ DESI $z \le 0.045$ calibration table, `443`-`cE` Gaia+DESI cross-match cache, and VIS 2-D injection receipt (`2.1 MB` total) | `records/s10_ce_space_density/` |
| `atlas/` | Cached 4-band Euclid & Legacy Survey cutouts and `1.35 MB` 17-candidate JSON payload (`candidate_atlas_data_v1.json`) compiled into `docs/atlas/candidate_atlas.html` | `scripts/atlas/` |
| `cutouts/` & `cache/` | Legacy Survey DR10 / Euclid VIS cutouts and local LSDB HATS partition caches | Reproducible from queries |
| `manifests/` | Lock-safe SHA-256 `provenance.csv` ledger | Managed by `bubbletea_dr4.provenance` |

## Verified Live Backends (Stages 0–9)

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
