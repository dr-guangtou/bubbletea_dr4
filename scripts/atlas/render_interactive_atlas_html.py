"""Render Self-Contained Interactive UCD & cE Candidate Atlas HTML.

Reads ``~/data/gaia/storage/atlas/candidate_atlas_data_v1.json`` and merges it
into ``scripts/atlas/atlas_template.html`` to produce a single, offline-capable
interactive HTML workbench at ``docs/atlas/candidate_atlas.html`` featuring:

  1. Side-by-side 3-color Euclid DR1 RGB (15"x15", 0.1"/px, VIS mono toggle) and
     3-color Legacy Survey optical RGB (15"x15" close-up + 2'x2' wide toggle)
     with open crosshair reticle, N/E orientation compass, and physical scalebar.
  2. Structured telemetry cards (photometry, redshift/P(z), 2-D structure,
     stellar mass/density, spectral indices, and 3-D host isolation).
  3. Interactive multi-wavelength SVG workbench:
       - Overall SED (Optical + Euclid + unWISE + 102-ch SPHEREx raw & 15-bin)
         with flux (uJy) / AB mag toggle and redshifted 1.6 um H- bump marker,
       - Calibrated EAZY P(z) posterior OR rest-frame 1-D DESI DR1 spectrum,
       - Clickable (M_V, R_e) population context plane linking all 17 objects.
  4. Interactive tangent-plane nearby-host proximity radar (North UP, East LEFT,
     true scaled R_vir halos) cross-highlighted with the Top 6 hosts table and
     direct Legacy Survey viewer links for every candidate and host galaxy.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

from bubbletea_dr4.config import PROJECT_ROOT, STORAGE_DIR

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("render_atlas_html")

DATA_JSON = STORAGE_DIR / "atlas" / "candidate_atlas_data_v1.json"
TEMPLATE_HTML = Path(__file__).resolve().parent / "atlas_template.html"
OUT_HTML = PROJECT_ROOT / "docs" / "atlas" / "candidate_atlas.html"


def main() -> None:
    if not DATA_JSON.exists():
        raise FileNotFoundError(
            f"Atlas payload not found: {DATA_JSON}. Run build_candidate_atlas_data.py first."
        )
    if not TEMPLATE_HTML.exists():
        raise FileNotFoundError(f"Atlas HTML template not found: {TEMPLATE_HTML}")

    raw_json = DATA_JSON.read_text(encoding="utf-8")
    parsed = json.loads(raw_json)
    safe_json = raw_json.replace("</", "<\\/")

    template = TEMPLATE_HTML.read_text(encoding="utf-8")
    OUT_HTML.parent.mkdir(parents=True, exist_ok=True)
    OUT_HTML.write_text(template.replace("__ATLAS_JSON_PAYLOAD__", safe_json), encoding="utf-8")

    mb = OUT_HTML.stat().st_size / (1024 * 1024)
    logger.info(
        "Rendered %d-candidate interactive atlas HTML (%.2f MB) to %s",
        int(parsed["n_candidates"]),
        mb,
        OUT_HTML,
    )


if __name__ == "__main__":
    main()
