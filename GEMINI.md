# Project Agent Manual: `bubbletea_dr4`

General-purpose research framework for discovering and characterizing
Ultra-Compact Dwarf (UCD) galaxies in the local Universe ($D \lesssim 30$ Mpc)
using **Gaia DR4** astrometry, photometry, image/environment diagnostics, and
wide-field imaging (**Legacy Surveys DR10.1 + unWISE**, plus optional **DESI
DR1** / **SDSS DR18** spectroscopy). Active fast-track Science Case 1 targets
**"lonely" UCDs** closer than the Virgo Cluster ($D < 18$ Mpc) located outside
massive galaxy halos.

## Inherited Core Mandates

- **English only**: All code, documentation, commits, and logs must be written
  in English.
- **Branch strategy**: Never work on `main`. Always create feature branches,
  and never merge without explicit user permission.
- **Spec-driven architecture**: Maintain `docs/SPEC.md` as the source of truth
  for architecture and scientific/technical conventions.
- **Small-scale validation and measurement**: Validate every query,
  cross-match, and selection stage on a sub-minute pilot subset before scaling.
  Never estimate numerical values; always benchmark and measure.
- **Constraint persistence**: Persist every new standing rule ("always X",
  "never Y") to `GEMINI.md` immediately.
- **Code style**: Strict `snake_case` everywhere (never `camelCase`); use
  specific, complete words; avoid redundant comments that restate names.
- **Workflow discipline**: Track plans, progress, and completion reviews in
  `docs/todo.md`. Log mistakes and rationale in `docs/lessons.md` and review it
  at session start. Review 3–5 similar existing files before writing new code,
  and perform an elegance check on non-trivial changes.
- **Python tooling & external virtualenv (Dropbox-safe)**: Manage dependencies
  exclusively with `uv` (`sync`, `lock`, `add`/`remove`; never `pip`, `poetry`,
  or `conda`). Because this repository lives inside Dropbox
  (`~/Dropbox/work/project/bubbletea_dr4/`), **always** keep the `uv` virtual
  environment outside Dropbox by setting
  `UV_PROJECT_ENVIRONMENT="$HOME/data/gaia/venvs/bubbletea_dr4"` for every
  `uv sync` / `uv run` command — **never** create a `.venv/` inside the
  repository directory. Mark local build/cache directories (`_build/`,
  `.ruff_cache/`, `.pytest_cache/`) with `xattr -w com.dropbox.ignored 1` on
  macOS so Dropbox does not sync build churn. Enforce linting and formatting
  with `pre-commit` + `Ruff` as the single source of truth.

## Project-Specific Ground Rules

### 1. HTML Documentation (`note-style`)

- Documentation (project overview, Gaia DR4 / UCD knowledgebase, methods,
  progress board, evidence ledger, decision records, specifications, lessons)
  is a first-class deliverable organized as a static HTML site with a single
  entry point (`_build/html/index.html`) from day 1.
- For science and technical HTML documentation, use **`note-style`** (v0.6) as
  defined in `docs/html_documentation_guide.md`.
  - Implementation: Sphinx + ordinary `.md` files via MyST + customized Furo
    (`sphinx-design`, bundled Source Sans 3 / Source Code Pro fonts under
    `docs/_static/fonts/`, bundled MathJax 4.1.3 under `docs/_static/vendor/`,
    dark-first theme with saved light/dark toggle).
  - Reconcile with repo rules: content language is **English only**;
    `docs/SPEC.md`, `docs/integrity_checklist.md`, `docs/todo.md`, and
    `docs/lessons.md` live in a separate **Project Context** sidebar category
    so science pages stay clean.
  - Record the adopted `note-style` version, publisher stack, and
    project-specific decisions in `docs/SPEC.md`. Preserve source provenance,
    stable document identifiers, and working links.
  - In summary and evidence pages, **never place multi-sentence prose inside
    narrow multi-column Markdown tables**: reserve tables strictly for compact
    numeric comparisons or short key–value rows. Present prose-rich records
    (such as the Evidence & Claims Ledger `E000`+, layered selection specs, and
    the 7-mode integrity checklist) as structured full-width `.claim_card`
    boxes with a crisp header strip, full-width body, and provenance footer
    carrying short clickable `.record_badge` links
    (`<a class="record_badge" href="../records/..." title="records/...">short.csv</a>`).
  - **Methods & pipeline flowcharts**: Illustrate multi-stage workflows and
    frozen selection criteria in `docs/methods/` with publication-grade TikZ
    flowcharts following the `tikz-flowcharts` skill standard (`flowchart_style.tex`,
    Okabe–Ito role colors, sentence-case text, hand-broken lines, bottom legend,
    compiled to 300 dpi PNG and inspected at full size).
  - **Card grid readability & honest link styling**: Lay out `sphinx-design`
    summary and overview card grids as at most 2 columns (`::::{grid} 1 1 2 2`,
    `:gutter: 3`). Reserve link color and hover underline strictly for
    clickable linked cards (`.sd-card.sd-card-hover` with `:link:`); static
    summary cards must use neutral foreground heading color.
  - Gate commits and deliveries with a fresh warnings-as-errors build:
    `uv run --locked sphinx-build -E -W --keep-going -b html docs _build/html`
    (never rely on incremental builds as a gate), plus Ruff checks on
    `docs/conf.py`.
  - **LaTeX math hygiene & post-build HTML audit**: Reserve inline math
    (`$...$`) strictly for short symbols, variables, or brief scalar values —
    place multi-term equations on their own display-math block (`$$ ... $$`)
    with a **blank line before opening `$$` and a blank line after closing
    `$$`** (especially inside lists and admonitions). Inside Markdown tables,
    never write raw `|` pipes inside math (use `\lvert ... \rvert`). After
    every Sphinx build touching math-heavy docs, programmatically audit
    `_build/html/` for stray literal `$` signs, raw LaTeX commands in prose, or
    prose swallowed into MathJax spans.
  - When opening HTML documentation for the user, serve `_build/html` cleanly
    on dedicated port **`8772`** (avoiding `8766`–`8770` used by sibling
    projects), verify HTTP 200, open `http://127.0.0.1:8772/index.html`, and
    summarize what was updated.

### 2. Publication-Ready Visualization

- Generate clear, publication-ready, visually appealing figures to illustrate
  methods, diagnostics, ablations, and scientific results.
- **Format**: Save figures in **PNG format only** — **never save PDF** (keep
  `.tex` sources and rendered 300 dpi `.png` outputs for any TikZ flowcharts;
  delete temporary `.pdf`/`.aux`/`.log` build files).
- **Fonts & native 1:1 print-scale typography**: Always use LaTeX fonts
  (`text.usetex=True` when TeX is available). Design publication figures
  directly at exact target journal physical width (**`3.46 in` / `88 mm`**
  single-column or **`7.09 in` / `180 mm`** two-column for *A&A*, or
  `3.35 in` / `7.00 in` for *MNRAS*, saved at `300 dpi` PNG), and enforce a
  **hard minimum font size $\ge 9.0\,\mathrm{pt}$** across every visible
  `Text` artist (verified programmatically via `audit_figure_fonts()`). Never
  build oversized `14–16 in` canvases whose `7–8 pt` labels shrink to
  unreadable micro-text in print.
- **Fabio Crameri Scientific Colour Maps & restrained craft**: Use
  perceptually uniform, colorblind-safe `cmcrameri` colormaps (`batlow`,
  `lipari`, `oslo`, `navia`, `grayC_r` sequential; `vik`, `berlin`, `broc`
  diverging) paired with a restrained 4-color colorblind-safe discrete palette
  using crisp open/light-tinted markers (`markeredgewidth >= 1.1`), shared
  multi-panel axes (`wspace=0`/`hspace=0`), frameless legends
  (`frameon=False`), tight data-driven axis ranges, tight title padding
  (`pad=4–6`), generous multi-line spacing (`linespacing=1.25–1.35`), and zero
  redundant internal suptitles (captions generated alongside scripts).
- **2D Images & Sky Maps**: Orient astronomical cutouts North-up, East-left
  (`origin='lower'`), include a clear angular + kpc **scale bar** with a round
  length, and tune `vmin`/`vmax` tightly via outlier-trimmed percentiles
  (`robust_color_limits`).
- **1D Radial Profiles**: Plot as **data points with error bars** (never bare
  lines), highlight/shade inner seeing or host-contamination exclusion zones,
  start the x-axis where the data start, and include physical radius (kpc) on
  an axis or twin top axis.
- **Observed Spectra (Gaia XP / DESI / SDSS)**: Render observed spectra as a
  **step function (`steps-mid`)** or scatter points with error bars (never bare
  connecting lines; reserve smooth curves for fitted models/templates), using
  clean vertical offsets when comparing multiple spectra.
- **Visual inspection gate**: Visually inspect every generated PNG figure via
  `read_file` to verify zero overlapping labels, ticks, legends, or scale bars
  before accepting it.
- **Standardized QA Libraries (Outside Git)**: Store large per-candidate
  cutout, epoch-astrometry, and XP-spectrum QA galleries under
  `~/data/gaia/storage/qa/`, never bloating Git, and link/cite them from the
  HTML docs.

### 3. No Large Data in the Repository & Strict Provenance

- **Hard size limit**: Never track or commit any file larger than **100 MB**
  (enforced via `.gitignore` and `.pre-commit-config.yaml`). Keep bulk Gaia
  DR4 / Legacy Survey Parquet slices, FITS catalogs, cutouts, and caches
  outside Git and Dropbox under `~/data/gaia/storage/` (resolved via
  `bubbletea_dr4.config.STORAGE_DIR` / `BUBBLETEA_DR4_DATA`), and keep the
  local Python environment under `~/data/gaia/venvs/bubbletea_dr4` via
  `UV_PROJECT_ENVIRONMENT`.
- **Cumulative sandbox disk cap (30 GB)**: Monitor cumulative disk usage across
  `~/data/gaia/` before and after every major data download. If total volume
  exceeds **30 GB**, pause immediately and notify the PI before downloading
  further data.
- **End-to-end reproducibility**: Pin environments (`uv.lock`), record locked
  YAML run configs under `config/runs/<stage>/<run>.yaml`, commit compact
  quantitative evidence tables under `records/<stage>/`, and log SHA-256
  receipts for external files in `~/data/gaia/storage/manifests/provenance.csv`
  via `bubbletea_dr4.provenance.record_outputs()`.
- **Credentials safety**: Read ESA Gaia Archive credentials strictly from
  `ESA_DATA_USER` and `ESA_DATA_PASS` in the environment (sourced from
  `~/.zprofile`). Never print, log, or commit credentials or session cookies.

### 4. Gaia DR4 & UCD Domain Guardrails

- **Gaia identifier safety**: Store 19-digit Gaia `source_id` as `int64` in
  Parquet and as strings (`dtype=str`) in CSV/JSON. Never pass through float64.
- **Strict label hygiene**: Never treat unconfirmed literature UCD candidates
  or legacy heuristic labels as positive training truth. Only
  spectroscopically confirmed UCDs (with verified Gaia DR4 counterparts) are
  trusted positive references.
- **First-principles selection first**: Anchor Gaia DR4 selection in Gaia
  hardware, window geometry, and data-reduction physics (`gaia_fun`
  knowledgebase) rather than black-box ML on biased catalogs.
- **Gaia DR4 credit**: Every publication-facing output must include the
  official ESA/Gaia/DPAC acknowledgement and cite Gaia Collaboration (2016)
  plus the relevant DR4 papers.

### 5. Progress, Evidence & Scientific Integrity Discipline

- **Claim–evidence traceability**: Every quantitative finding promoted to a
  milestone summary or paper draft receives a numbered claim ID (`E001`, ...)
  in `docs/evidence/index.md` linking its value, `.record_badge` CSV, YAML run
  config, producing script, and stress-test status.
- **7-mode scientific integrity gate (`docs/integrity_checklist.md`)**: Run at
  the close of every science stage — verifying every number against `records/`,
  every citation against ADS/arXiv, treating surprising anomalies as bugs
  first, and running explicit sensitivity & Devil's Advocate checks.
- **Continuous intermediate diagnostics & default interactive candidate viewer**:
  Visualize early and often at every stage. Use the self-contained **Interactive
  Candidate Atlas** (`docs/atlas/candidate_atlas.html`, generated via
  `scripts/atlas/build_candidate_atlas_data.py`, `scripts/atlas/atlas_template.html`,
  and `scripts/atlas/render_interactive_atlas_html.py`) as the **default
  interactive candidate viewer** for all future UCD, `cE`, and compact-galaxy
  candidate inspections (side-by-side 3-color Euclid DR1 + Legacy Survey cutouts
  with VIS/wide toggles, structured telemetry cards, interactive SED + SPHEREx
  / `P(z)` / 1-D spectrum / $(M_V, R_e)$ tabs, tangent-plane nearby-host radar
  + table, and direct Legacy Survey viewer links).
- **Active academic writing & complete 4-step logic loops**: In all stage
  reports, synthesis notes, and manuscript drafts, write in concise, active
  voice and complete all four steps for every physical claim: (1) physical
  question/concept, (2) observational measurement/test, (3) quantitative result
  benchmarked against controls/literature, and (4) physical implication and
  honest limits.

### 6. Always Report Git Branch Status

- At the end of every response, display the current Git branch name and its
  status relative to `main` (commits ahead/behind `main`, working-tree
  cleanliness, and remote sync status when relevant).

### 7. Repository Scope Boundaries

- **No observation proposals or observing-run preparation:** Telescope
  observing proposals, finding-chart observing packets, airmass schedules, and
  exposure-time calculations are outside the scope of this repository. Keep
  deliverables focused on data analysis, reproducible catalogs, statistical
  constraints, and scientific synthesis.
