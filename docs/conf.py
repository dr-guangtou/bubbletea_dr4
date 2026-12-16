"""Sphinx configuration for bubbletea_dr4 (note-style v0.6)."""

import shutil
from pathlib import Path

project = "bubbletea_dr4"
copyright = "2026, bubbletea_dr4 contributors"
extensions = ["myst_parser", "sphinx.ext.githubpages", "sphinx.ext.mathjax", "sphinx_design"]
source_suffix = {".md": "markdown"}
root_doc = "index"
language = "en"
exclude_patterns = ["html_documentation_guide.md", "atlas", "journal"]
nitpicky = True
myst_enable_extensions = ["dollarmath", "colon_fence"]
myst_heading_anchors = 3
numfig = True
math_numfig = True
mathjax_path = "vendor/mathjax/tex-mml-chtml.js"
mathjax_config_path = "mathjax_config.js"

html_theme = "furo"
html_title = "bubbletea_dr4"
html_baseurl = "https://dr-guangtou.github.io/bubbletea_dr4/"
html_static_path = ["_static"]
templates_path = ["_templates"]
html_css_files = ["note_style.css"]
html_js_files = ["note_style_theme.js", "note_style_interactive.js"]
html_theme_options = {
    "top_of_page_buttons": [],
    "light_css_variables": {
        "font-stack": (
            '"Source Sans 3", "Source Han Sans SC", "Noto Sans CJK SC", '
            '"PingFang SC", "Microsoft YaHei", sans-serif'
        ),
        "font-stack--monospace": (
            '"Source Code Pro", "SFMono-Regular", Consolas, "PingFang SC", monospace'
        ),
        "color-brand-primary": "#236b69",
        "color-brand-content": "#236b69",
        "color-background-primary": "#fafaf8",
        "color-background-secondary": "#f0f1ee",
        "color-foreground-primary": "#262d31",
    },
    "dark_css_variables": {
        "color-brand-primary": "#83b5b2",
        "color-brand-content": "#83b5b2",
        "color-background-primary": "#171b20",
        "color-background-secondary": "#1d2329",
        "color-foreground-primary": "#dce1e5",
        "color-foreground-secondary": "#b0bac2",
    },
}


def _copy_records_into_html(app, exception) -> None:
    """Copy tracked CSV/JSON evidence tables and standalone atlas into ``_build/html/``."""
    if exception is not None or app.builder.name != "html":
        return
    repo_root = Path(app.srcdir).parent
    records_src = repo_root / "records"
    records_dst = Path(app.outdir) / "records"
    if records_src.is_dir():
        if records_dst.exists():
            shutil.rmtree(records_dst)
        shutil.copytree(records_src, records_dst)
    atlas_src = Path(app.srcdir) / "atlas"
    atlas_dst = Path(app.outdir) / "atlas"
    if atlas_src.is_dir():
        if atlas_dst.exists():
            shutil.rmtree(atlas_dst)
        shutil.copytree(atlas_src, atlas_dst)


def setup(app) -> None:
    """Register post-build hooks for static evidence records."""
    app.connect("build-finished", _copy_records_into_html)
