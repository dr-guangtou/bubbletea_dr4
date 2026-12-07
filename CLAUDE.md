# CLAUDE.md — BubbleTea DR4 Project Rules

## Identity & Scope

- **Project:** General-purpose Gaia DR4 + wide-field imaging research framework
  for searching and characterizing Ultra-Compact Dwarf (UCD) galaxies in the
  local Universe ($D \lesssim 30$ Mpc).
- **Active Science Case 1:** Fast-track search for **"lonely" UCDs** closer
  than the Virgo Cluster ($D < 18$ Mpc) located outside massive galaxy halos.
- **Source of Truth:** `docs/SPEC.md`. Update it before implementing any new
  architectural or methodological change.

## Non-Negotiable Scientific & Engineering Rules

1. **English only; `snake_case` everywhere** (files, functions, variables,
   columns, JSON keys). Never use `camelCase`.
2. **Branch strategy:** Never work on `main`. Always create feature branches
   (e.g., `stage1_dr4_benchmark`). Do not merge without explicit approval.
3. **Package & lint hygiene:** Use `uv` exclusively (`uv sync`, `uv run`,
   `uv add`). Use `ruff` + `pre-commit` as the single linting/formatting
   truth.
4. **Small-scale first; always measure:** Benchmark every query, cross-match,
   and selection stage on a sub-minute pilot patch before scaling. Never
   estimate counts, sizes, or runtimes — measure and log them.
5. **Gaia identifier safety:** Always store 19-digit Gaia `source_id` as
   `int64` in Parquet and as strings (`dtype=str`) in CSV/JSON. Never pass
   through float64.
6. **Strict label hygiene:** Never treat unconfirmed literature UCD candidates
   or legacy heuristic labels as positive training truth. Only
   spectroscopically confirmed UCDs (with verified Gaia DR4 counterparts) are
   trusted positive references.
7. **First-principles selection first:** Anchor Gaia DR4 selection in Gaia
   hardware, window geometry, and data-reduction physics (`gaia_fun`
   knowledgebase). Treat ML models only as transparent comparisons against
   physically interpretable baselines.
8. **Provenance & credentials:** Every external query/download saves exact
   query text, timestamp, mirror URL, row count, and SHA-256 digest. Read ESA
   credentials strictly from `ESA_DATA_USER` / `ESA_DATA_PASS` in environment
   (sourced from `~/.zprofile`); never print, log, or commit credentials or
   session cookies.
9. **Data separation:** Bulk catalogs, Parquet shards, and image cutouts live
   in `~/data/gaia/storage/` (`BUBBLETEA_DR4_DATA`), never inside git.
10. **Knowledge loops:** Append every operational or scientific surprise to
    `docs/lessons.md`, track progress in `docs/todo.md`, and write dated
    stage summaries in `docs/notes/`.
11. **Gaia DR4 credit:** Every publication-facing output must include the
    official ESA/Gaia/DPAC credit and cite Gaia Collaboration (2016) plus the
    relevant DR4 papers (see `gaia_fun/docs/release/overview.md`).
