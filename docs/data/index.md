# Data Organization & Provenance

Bulk catalogs, HATS caches, image cutouts, and large QA libraries are stored
**outside Git** under `~/data/gaia/storage/` (configurable via the
`BUBBLETEA_DR4_DATA` environment variable). A hard **100 MB** pre-commit hook
enforces repository cleanliness.

## External Storage Layout (`~/data/gaia/storage/`)

| Subdirectory | Contents | Provenance tracking |
| --- | --- | --- |
| `raw/` | Immutable downloaded catalog tables (HECATE, NED-LVS, LVG, DR4 slices) | `manifests/provenance.csv` |
| `benchmarks/` | Stage 1 DR4 + Legacy DR10.1 spectroscopic UCD & control tables | `manifests/provenance.csv` |
| `catalogs/` | Derived isolation catalogs, HEALPix masks, and candidate tables | `manifests/provenance.csv` |
| `cutouts/` | Legacy Survey DR10/DR11 FITS/JPEG cutouts and DataLink products | `manifests/provenance.csv` |
| `cache/` | Local cache of LSDB HATS partitions and TAP query responses | Reproducible from queries |
| `qa/` | Standardized per-candidate QA figure galleries (outside Git) | Linked from stage reports |
| `manifests/` | Lock-safe SHA-256 `provenance.csv` ledger | Managed by `bubbletea_dr4.provenance` |

## Verified Live Backends (2026-12-07)

* **Primary bulk/regional backend:** LSDB HATS (`https://data.lsdb.io/hats/`),
  serving `gaia_dr4` (2.00B rows, 123 cols), `gaia_dr4_all_source` (2.79B
  pre-merged rows, 230 cols including SEAPipe `sea_env_flag`), `gaia_dr4_nss_*`,
  `gaia_dr4_vari_*`, `gaia_dr4_dr3_neighbourhood`, `legacysurvey_dr10.1`
  (2.83B rows, 60.7% sky with forced unWISE), `desi/desi_dr1_zcat_2026-10`, and
  `sdss_dr18_specphotoall`.
* **Authoritative TAP + DataLink backend:** Authenticated ESA Gaia Archive
  (`https://gea.esac.esa.int/tap-server/tap`), using `ESA_DATA_USER` and
  `ESA_DATA_PASS` from `~/.zprofile` (never logged or committed).
