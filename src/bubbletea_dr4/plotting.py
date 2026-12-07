"""Publication-ready figure styling, Crameri colormaps, and font-floor QA gate.

Modeled directly on the shared `muse_fun` / `star_forming_clusters` visualization
standards:
- PNG output only (never save PDF).
- LaTeX fonts (`text.usetex=True` when TeX is available).
- Native 1:1 journal physical widths (A&A 88/180 mm or MNRAS 3.35/7.00 in) at 300 dpi
  with programmatic minimum font-size enforcement (>= 9.0 pt across every visible Text).
- Fabio Crameri perceptually uniform scientific colormaps (`cmcrameri`) paired with a
  restrained 4-color colorblind-safe categorical palette and open/tinted markers.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import cmcrameri.cm as cmc
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Colormap, to_rgba
from matplotlib.figure import Figure
from matplotlib.text import Text

AA_SINGLE_COL_IN = 88.0 / 25.4
AA_DOUBLE_COL_IN = 180.0 / 25.4
MNRAS_SINGLE_COL_IN = 3.35
MNRAS_DOUBLE_COL_IN = 7.00
MIN_FONT_PT = 9.0
PAPER_DPI = 300
HTML_DPI = 180

PALETTE = {
    "blue": "#0072B2",
    "teal": "#009E73",
    "vermilion": "#D55E00",
    "magenta": "#CC3366",
    "charcoal": "#222222",
    "slate": "#555555",
    "ochre": "#C79100",
    "sky": "#56B4E9",
    "grey": "#777777",
    "light_grey": "#D4D4D8",
    "overlay_cyan": "#00E5FF",
    "overlay_gold": "#FFE066",
}

CRAMERI_MAPS: dict[str, Colormap] = {
    "seq_density": cmc.oslo_r,
    "seq_intensity": cmc.batlow,
    "seq_intensity_r": cmc.batlow_r,
    "seq_emission": cmc.lipari,
    "seq_navia": cmc.navia_r,
    "seq_gray": cmc.grayC_r,
    "div_velocity": cmc.vik,
    "div_residual": cmc.berlin,
    "div_color": cmc.broc,
}


def has_latex() -> bool:
    """Return True when a ``latex`` binary is available on ``PATH``."""
    return shutil.which("latex") is not None


def use_paper_style(
    dpi: int = PAPER_DPI,
    for_html: bool = False,
) -> bool:
    """Configure Matplotlib for publication-grade LaTeX PNG figures.

    When ``for_html=False`` (default), configures exact 1:1 print typography
    (>= 9 pt floor at 300 dpi). When ``for_html=True``, bumps base sizes gently
    for comfortable reading in `note-style` web pages.
    """
    plt.switch_backend("Agg")
    usetex = has_latex()
    scale = 1.08 if for_html else 1.0
    rc_params = {
        "text.usetex": usetex,
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "axes.grid": False,
        "axes.linewidth": 0.95,
        "image.interpolation": "nearest",
        "font.size": round(10.0 * scale, 2),
        "axes.labelsize": round(10.5 * scale, 2),
        "axes.titlesize": round(10.5 * scale, 2),
        "axes.titlepad": 5.0,
        "legend.fontsize": round(9.4 * scale, 2),
        "legend.frameon": False,
        "legend.borderaxespad": 0.3,
        "legend.handlelength": 1.6,
        "legend.handletextpad": 0.45,
        "legend.columnspacing": 1.1,
        "legend.labelspacing": 0.35,
        "xtick.labelsize": round(9.5 * scale, 2),
        "ytick.labelsize": round(9.5 * scale, 2),
        "xtick.major.pad": 3.5,
        "ytick.major.pad": 3.5,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "xtick.major.width": 0.9,
        "ytick.major.width": 0.9,
        "xtick.minor.width": 0.65,
        "ytick.minor.width": 0.65,
        "xtick.major.size": 4.0,
        "ytick.major.size": 4.0,
        "xtick.minor.size": 2.1,
        "ytick.minor.size": 2.1,
        "lines.linewidth": 1.35,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "figure.dpi": dpi,
        "savefig.dpi": dpi,
    }
    if usetex:
        rc_params["text.latex.preamble"] = (
            r"\usepackage{amsmath}\usepackage{amssymb}\usepackage{xcolor}"
        )
    mpl.rcParams.update(rc_params)
    return usetex


def tinted_face(hex_color: str, blend: float = 0.20) -> tuple[float, float, float, float]:
    """Blend a hex color toward white for clean open/tinted markers."""
    red, green, blue, _ = to_rgba(hex_color)
    return (
        1.0 - blend * (1.0 - red),
        1.0 - blend * (1.0 - green),
        1.0 - blend * (1.0 - blue),
        1.0,
    )


def open_marker_kwargs(
    color_key: str,
    marker: str = "o",
    markersize: float = 4.8,
    fill_blend: float = 0.20,
    edge_width: float = 1.15,
    zorder: int = 5,
) -> dict[str, object]:
    """Return open/lightly tinted marker styling for scatter and errorbar plots."""
    color = PALETTE.get(color_key, color_key)
    return {
        "marker": marker,
        "markersize": markersize,
        "markeredgecolor": color,
        "markerfacecolor": tinted_face(color, blend=fill_blend),
        "markeredgewidth": edge_width,
        "color": color,
        "zorder": zorder,
    }


def add_panel_label(
    axis,
    label: str,
    loc: str = "upper left",
    on_dark: bool = False,
    fontsize: float = 10.0,
    pill: bool = False,
) -> Text:
    """Place a bold panel label such as ``(a)`` inside an axis corner."""
    x_pos, ha = (0.04, "left") if "left" in loc else (0.96, "right")
    y_pos, va = (0.95, "top") if "upper" in loc else (0.05, "bottom")
    fg = "white" if on_dark else "black"
    bg = "black" if on_dark else "white"
    bbox = {"boxstyle": "round,pad=0.14", "fc": bg, "ec": "none", "alpha": 0.65} if pill else None
    text_str = rf"\textbf{{{label}}}" if mpl.rcParams.get("text.usetex") else label
    return axis.text(
        x_pos,
        y_pos,
        text_str,
        transform=axis.transAxes,
        ha=ha,
        va=va,
        fontsize=fontsize,
        color=fg,
        bbox=bbox,
        zorder=20,
    )


def add_scale_bar(
    axis,
    length_arcsec: float,
    kpc_per_arcsec: float | None = None,
    location: str = "lower right",
    on_dark: bool = True,
    fontsize: float = 9.5,
) -> None:
    """Draw a print-legible angular (+ optional kpc) scale bar on a 2D astronomical image."""
    x0, x1 = axis.get_xlim()
    y0, y1 = axis.get_ylim()
    x_span = abs(x1 - x0)
    y_span = abs(y1 - y0)
    x_dir = 1.0 if x1 > x0 else -1.0
    y_dir = 1.0 if y1 > y0 else -1.0

    margin_x = 0.06 * x_span
    margin_y = 0.07 * y_span
    if "right" in location:
        x_end = x1 - x_dir * margin_x
        x_start = x_end - x_dir * length_arcsec
        x_txt, ha = x_end, "right"
    else:
        x_start = x0 + x_dir * margin_x
        x_end = x_start + x_dir * length_arcsec
        x_txt, ha = x_start, "left"

    if "lower" in location:
        y_bar = y0 + y_dir * margin_y
        y_txt = y_bar + y_dir * (0.03 * y_span)
        va = "bottom"
    else:
        y_bar = y1 - y_dir * margin_y
        y_txt = y_bar - y_dir * (0.03 * y_span)
        va = "top"

    fg = "white" if on_dark else "black"
    bg = "black" if on_dark else "white"
    if kpc_per_arcsec is not None:
        kpc_val = length_arcsec * kpc_per_arcsec
        kpc_str = f"{kpc_val:.0f}" if kpc_val >= 9.5 else f"{kpc_val:.1f}"
        label = rf"${length_arcsec:g}''\ ({kpc_str}\,\mathrm{{kpc}})$"
    else:
        label = rf"${length_arcsec:g}''$"

    axis.plot([x_start, x_end], [y_bar, y_bar], color=bg, lw=3.8, alpha=0.55, zorder=15)
    axis.plot([x_start, x_end], [y_bar, y_bar], color=fg, lw=2.0, zorder=16)
    axis.text(
        x_txt,
        y_txt,
        label,
        color=fg,
        ha=ha,
        va=va,
        fontsize=fontsize,
        zorder=17,
        bbox={"boxstyle": "round,pad=0.14", "fc": bg, "ec": "none", "alpha": 0.50},
    )


def robust_color_limits(
    values: np.ndarray,
    pct: tuple[float, float] = (2.0, 98.0),
    symmetric: bool = False,
) -> tuple[float, float]:
    """Compute outlier-trimmed ``(vmin, vmax)`` for crisp 2D image contrast."""
    arr = np.asarray(values, dtype=np.float64)
    finite = arr[np.isfinite(arr)]
    if finite.size == 0:
        return (-1.0, 1.0) if symmetric else (0.0, 1.0)
    lo, hi = np.percentile(finite, pct)
    if symmetric:
        vmax = max(abs(float(lo)), abs(float(hi)), 1e-6)
        return (-vmax, vmax)
    if hi <= lo:
        hi = lo + max(abs(float(lo)) * 0.1, 1.0)
    return (float(lo), float(hi))


def plot_spectrum_step(
    axis,
    wavelength: np.ndarray,
    flux: np.ndarray,
    error: np.ndarray | None = None,
    color: str = "charcoal",
    label: str | None = None,
    lw: float = 1.05,
    zorder: int = 3,
) -> None:
    """Plot an observed spectrum strictly as a step function with optional 1-sigma band."""
    resolved_color = PALETTE.get(color, color)
    axis.step(
        wavelength, flux, where="mid", color=resolved_color, lw=lw, label=label, zorder=zorder
    )
    if error is not None:
        axis.fill_between(
            wavelength,
            flux - error,
            flux + error,
            step="mid",
            color=resolved_color,
            alpha=0.22,
            lw=0.0,
            zorder=max(zorder - 1, 1),
        )


def audit_figure_fonts(figure: Figure, min_font_pt: float = MIN_FONT_PT) -> list[tuple[float, str]]:
    """Inspect every visible non-empty Text artist and return any below ``min_font_pt``."""
    figure.canvas.draw()
    violations: list[tuple[float, str]] = []
    for artist in figure.findobj(Text):
        if not artist.get_visible():
            continue
        text = artist.get_text().strip()
        if not text:
            continue
        size = float(artist.get_fontsize())
        if size < min_font_pt - 1e-6:
            violations.append((size, text[:60]))
    return violations


def save_png(
    figure: Figure,
    out_png: Path,
    min_font_pt: float = MIN_FONT_PT,
    dpi: int = PAPER_DPI,
    strict_exact_canvas: bool = False,
    caption_tex: str | None = None,
    caption_path: Path | None = None,
) -> dict[str, object]:
    """Audit minimum font size, save strictly as PNG (never PDF), and optionally write caption."""
    output_path = Path(out_png)
    if output_path.suffix.lower() != ".png":
        raise ValueError(f"Only PNG figures are allowed; got {output_path.name}")

    violations = audit_figure_fonts(figure, min_font_pt=min_font_pt)
    if violations:
        preview = "; ".join(f"{sz:.1f}pt '{txt}'" for sz, txt in violations[:8])
        raise ValueError(
            f"Font-size floor violation (< {min_font_pt:.1f} pt) in {output_path.name}: {preview}"
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    save_kwargs: dict[str, object] = {"format": "png", "dpi": dpi, "facecolor": "white"}
    if not strict_exact_canvas:
        save_kwargs["bbox_inches"] = "tight"
        save_kwargs["pad_inches"] = 0.04
    figure.savefig(output_path, **save_kwargs)

    width_in, height_in = figure.get_size_inches()
    plt.close(figure)

    if caption_tex is not None and caption_path is not None:
        cap_file = Path(caption_path)
        cap_file.parent.mkdir(parents=True, exist_ok=True)
        cap_file.write_text(caption_tex.strip() + "\n", encoding="utf-8")

    return {
        "png_path": str(output_path),
        "caption_path": str(caption_path) if caption_path else None,
        "width_in": round(float(width_in), 4),
        "height_in": round(float(height_in), 4),
        "dpi": dpi,
        "min_font_pt": min_font_pt,
        "font_violations": 0,
    }


def write_figure_manifest(entries: list[dict[str, object]], manifest_path: Path) -> None:
    """Persist a machine-readable JSON manifest of generated figures."""
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(entries, indent=2) + "\n", encoding="utf-8")
