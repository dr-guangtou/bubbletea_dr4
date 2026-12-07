# Methods & Pipelines

Reproducible methodology pages and locked YAML parameter specifications for
`bubbletea_dr4`.

- **Core selection architecture:** Defined in {doc}`../SPEC` (Sections 2 and 4)
  across Layers `L0`–`L5`: sky/brightness domain, Gaia DR4 multi-channel
  extension, non-star/non-NSS/non-QSO filtering, Legacy DR10.1 + unWISE
  morphology and optical–IR SED filtering, spectroscopic veto, and DR4 DataLink
  epoch-astrometry / XP-spectrum verification.
- **Locked run configurations:** Stored under `config/runs/<stage>/<run>.yaml`
  starting in Stage 1 so every prose statement in Methods can be audited
  verbatim against the executed parameters.
- **Publication-grade figure system:** Implemented in
  `src/bubbletea_dr4/plotting.py` (LaTeX typography, Fabio Crameri
  `cmcrameri` colormaps, 1:1 journal print widths at 300 dpi, programmatic
  $\ge 9.0\,\mathrm{pt}$ font-floor verification, PNG-only output).
