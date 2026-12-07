"""Unit tests for provenance logging and publication figure QA gates."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pytest

from bubbletea_dr4.plotting import (
    AA_SINGLE_COL_IN,
    CRAMERI_MAPS,
    audit_figure_fonts,
    robust_color_limits,
    save_png,
    use_paper_style,
)
from bubbletea_dr4.provenance import record_outputs, sha256_file


def test_provenance_records_sha256(tmp_path: Path) -> None:
    sample = tmp_path / "sample.csv"
    sample.write_text("source_id,g\n3927659910436411136,18.15\n", encoding="utf-8")
    log_path = tmp_path / "provenance.csv"

    record_outputs([sample], inputs=["lsdb:gaia_dr4"], log_path=log_path)

    with log_path.open("r", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 1
    assert rows[0]["sha256"] == sha256_file(sample)
    assert int(rows[0]["size_bytes"]) == sample.stat().st_size


def test_plotting_font_gate_and_png_only(tmp_path: Path) -> None:
    use_paper_style(dpi=150)
    assert "div_velocity" in CRAMERI_MAPS

    # Verify font-floor rejection on tiny labels
    fig_bad, ax_bad = plt.subplots(figsize=(AA_SINGLE_COL_IN, 2.4))
    ax_bad.plot([0, 1], [0, 1])
    ax_bad.text(0.5, 0.5, "too small", fontsize=6.5)
    violations = audit_figure_fonts(fig_bad, min_font_pt=9.0)
    assert len(violations) >= 1
    with pytest.raises(ValueError, match="Font-size floor violation"):
        save_png(fig_bad, tmp_path / "bad.png")
    plt.close(fig_bad)

    # Verify PDF rejection and clean PNG save
    fig_ok, ax_ok = plt.subplots(figsize=(AA_SINGLE_COL_IN, 2.4))
    ax_ok.plot([0, 1], [0, 1])
    ax_ok.set_xlabel("x")
    ax_ok.set_ylabel("y")
    with pytest.raises(ValueError, match="Only PNG figures are allowed"):
        save_png(fig_ok, tmp_path / "not_allowed.pdf")

    receipt = save_png(fig_ok, tmp_path / "good.png", dpi=150)
    assert Path(str(receipt["png_path"])).exists()
    assert receipt["font_violations"] == 0


def test_robust_color_limits() -> None:
    arr = np.concatenate([np.linspace(-2.0, 2.0, 100), [1000.0, -1000.0]])
    lo, hi = robust_color_limits(arr, pct=(5.0, 95.0), symmetric=True)
    assert lo == pytest.approx(-hi)
    assert 1.5 < hi < 2.5
