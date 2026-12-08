"""Compile TikZ method flowcharts under ``docs/methods/flowcharts/`` to 300 dpi PNGs.

Follows the ``tikz-flowcharts`` skill compilation pipeline (``pdflatex`` + ``pdftoppm``)
while respecting ``bubbletea_dr4``'s PNG-only figure rule (keeps version-controlled ``.tex``
sources and rendered 300 dpi ``.png`` figures, removing temporary PDF/aux/log files).
"""

from __future__ import annotations

import logging
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

from bubbletea_dr4.config import FIGURES_DIR, PROJECT_ROOT

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)

SOURCE_DIR = PROJECT_ROOT / "docs" / "methods" / "flowcharts"
OUTPUT_DIR = FIGURES_DIR / "methods"


def compile_tikz_to_png(source: Path, output_dir: Path, dpi: int = 300) -> Path:
    """Compile a standalone TikZ ``.tex`` source into a 300 dpi PNG via scratch pdflatex."""
    output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as scratch:
        scratch_dir = Path(scratch)
        env = os.environ | {"TEXINPUTS": f"{source.parent}{os.pathsep}"}
        res = subprocess.run(
            [
                "pdflatex",
                "-interaction=nonstopmode",
                "-halt-on-error",
                f"-output-directory={scratch_dir}",
                str(source),
            ],
            cwd=source.parent,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        pdf_path = scratch_dir / f"{source.stem}.pdf"
        if res.returncode != 0 or not pdf_path.exists():
            errs = [ln for ln in res.stdout.splitlines() if ln.startswith("!")]
            raise RuntimeError(f"{source.name}: pdflatex failed: {' | '.join(errs[:5])}")

        png_stem = output_dir / source.stem
        subprocess.run(
            ["pdftoppm", "-png", "-r", str(dpi), "-singlefile", str(pdf_path), str(png_stem)],
            check=True,
        )
    out_png = png_stem.with_suffix(".png")
    logger.info("Built %s from %s (%d dpi)", out_png, source.name, dpi)
    return out_png


def main() -> None:
    for tool in ("pdflatex", "pdftoppm"):
        if shutil.which(tool) is None:
            raise RuntimeError(f"Required tool `{tool}` is not on PATH")

    sources = sorted(p for p in SOURCE_DIR.glob("*.tex") if p.stem != "flowchart_style")
    if not sources:
        raise RuntimeError(f"No TikZ sources found in {SOURCE_DIR}")

    for src in sources:
        compile_tikz_to_png(src.resolve(), OUTPUT_DIR.resolve(), dpi=300)


if __name__ == "__main__":
    main()
