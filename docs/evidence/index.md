# Evidence & Claims Ledger

Traceable registry linking every verified quantitative finding in
`bubbletea_dr4` directly to its committed record table (`records/`), external
SHA-256 artifact (`~/data/gaia/storage/manifests/provenance.csv`), locked YAML
run config, and integrity stress-test status. Hover over any record badge to
view its full repository path, or click to inspect the CSV.

## Stage 0 — Infrastructure & Live DR4 Access Baseline

| Claim ID | Quantitative finding | Record | Config & script | Status |
| --- | --- | --- | --- | --- |
| `E000` | Live 2026-12-07 backend verification confirms LSDB HATS `gaia_dr4` (2.00B rows, 123 cols), `gaia_dr4_all_source` (2.79B pre-merged rows, 230 cols incl. `sea_env_flag`), and `legacysurvey_dr10.1` (2.83B rows, 60.7% sky, 227 cols incl. forced unWISE), plus authenticated ESA DR4 TAP (`HTTP 200`); M60-UCD1 (`3927659910436411136`, $G = 18.15$) measures `astrometric_gof_al = 27.62`, `astrometric_excess_noise = 2.25 mas`, and `ipd_frac_high_gof = 0` | <a class="record_badge" href="../records/s00_setup/stage0_backend_smoke_check.csv" title="records/s00_setup/stage0_backend_smoke_check.csv">stage0_smoke.csv</a> | `scripts/core/smoke_test_access.py` | Verified |

Stage 1–5 quantitative findings (`E001`+) will be appended here as each stage
clears the {doc}`../integrity_checklist` gate.
