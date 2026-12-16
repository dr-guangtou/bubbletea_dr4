# BubbleTea DR4 — General-Purpose Gaia DR4 + Imaging UCD Research Framework

A clean, reproducible research framework for discovering and characterizing
Ultra-Compact Dwarf (UCD) galaxies in the local Universe ($D \lesssim 30$ Mpc)
using **Gaia DR4** astrometry, photometry, environment diagnostics, and
wide-field imaging (**Legacy Surveys DR10.1 + unWISE**, with optional **DESI**
and **SDSS** spectroscopic verification).

## Online Documentation

- **Documentation Portal (GitHub Pages):** https://dr-guangtou.github.io/bubbletea_dr4/
- **Interactive UCD & cE Candidate Atlas:** https://dr-guangtou.github.io/bubbletea_dr4/atlas/candidate_atlas.html

The HTML portal is automatically built from `docs/` via
[`.github/workflows/docs.yml`](.github/workflows/docs.yml) on pushes to `main`.

## Architecture

This repository is designed as a **general-purpose Gaia DR4 + UCD research
framework**:

- **Core framework (`src/bubbletea_dr4/`, `scripts/core/`)**: Gaia DR4 data
  access (LSDB HATS + authenticated ESA Gaia Archive TAP/DataLink),
  spectroscopically confirmed UCD reference catalog, first-principles
  physical extension/non-star/non-QSO selectors, Legacy Survey + WISE
  multi-wavelength integration, and verification/completeness tools.
- **Science Case 1 (`scripts/lonely_ucd/`, active fast-track)**: Systematic
  search for **"lonely" UCDs** closer than the Virgo Cluster ($D < 18$ Mpc)
  located well outside massive galaxy halos ($d_{\mathrm{proj}} > \max(200\text{ kpc},\, 1\,R_{\mathrm{vir}})$).
- **Science Case 2 (planned)**: Host-centered UCD radial overdensity profiles
  and population statistics across nearby galaxies.

## Source of Truth

- [docs/SPEC.md](docs/SPEC.md) — Scientific specification, first-principles DR4
  selection physics, data strategy, isolation definition, and multi-stage
  auto-research plan.
- [docs/todo.md](docs/todo.md) — Stage-by-stage task checklist and review log.
- [docs/lessons.md](docs/lessons.md) — Append-only operational and scientific
  lessons learned.
- [CLAUDE.md](CLAUDE.md) / [AGENTS.md](AGENTS.md) — Project rules and coding
  conventions.

## Data Storage & External Environment

- Bulk downloaded catalogs, HATS caches, and cutouts live outside Git and
  Dropbox in `~/data/gaia/storage/` (configurable via the `BUBBLETEA_DR4_DATA`
  environment variable).
- To avoid syncing virtual-environment files through Dropbox, keep the `uv`
  environment outside the repository at
  `~/data/gaia/venvs/bubbletea_dr4` via `UV_PROJECT_ENVIRONMENT`.

## Quick Start

```bash
export UV_PROJECT_ENVIRONMENT="$HOME/data/gaia/venvs/bubbletea_dr4"
uv sync --locked
uv run pre-commit run --all-files
uv run pytest
```
