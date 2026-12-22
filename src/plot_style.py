"""Shared Nature / USGS publication figure styling and QA helpers.

Enforces Elsevier / JEM compliance across all manuscript figures:
  - Arial-only Type 42 vector PDFs (including custom Arial mathtext so DejaVu
    Sans is never embedded in subscripts or superscripts) + 600 DPI PNGs.
  - Zero underscores in visible labels, legends, ticks, or titles.
  - Upright R in R^2 (`$\\mathrm{R}^{2}$` and `$\\mathbf{R^{2}}$`).
  - Colorblind-safe (CVD-validated) categorical and diverging palettes.
  - Geodesic uptick scalebars (`pyproj.Geod`) calibrated to exact bar latitude.
  - Stippling helper for low inter-GCM sign agreement or non-significant cells.
  - Automated `check_layout()` bounding-box collision and off-canvas audit.
  - Automated PDF font-embedding audit verifying only Arial fonts are present.
"""

from __future__ import annotations

import itertools
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import matplotlib as mpl
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.transforms import Bbox
import numpy as np
from pyproj import Geod

DPI = 600
MM = 1.0 / 25.4
COL_SINGLE_W = 89.0 * MM      # Nature / Elsevier single-column width
COL_DOUBLE_W = 183.0 * MM     # Nature / Elsevier double-column width
GA_FIG_W, GA_FIG_H, GA_DPI = 11.0, 4.4, 300  # Elsevier 2.5:1 (3300 x 1320 px)

# Upright R-squared mathtext helpers
R2 = r"$\mathrm{R}^{2}$"
R2_BOLD = r"$\mathbf{R^{2}}$"
R2_TXT = "R²"

# CVD-validated categorical palette
SCI_COLORS = [
    "#2a78d6",  # blue
    "#eb6834",  # orange
    "#1baf7a",  # aqua/green
    "#eda100",  # amber/gold
    "#e87ba4",  # rose
    "#008300",  # forest green
    "#4a3aa7",  # indigo
    "#e34948",  # crimson
]
SCI_BLUE, SCI_ORANGE, SCI_AQUA = SCI_COLORS[0], SCI_COLORS[1], SCI_COLORS[2]
SCI_INK = "#111111"
SCI_MUTED = "#6f6f6f"
SCI_GRID = "#e1e0d9"
NON_IRR_BG = "#f4f4f2"
RIVER_BLUE = "#3d7fb5"
RIVER_MAIN = "#1c5a8a"

# Consistent SSP color mapping (CVD-safe, ordered cool -> warm by radiative forcing)
SSP_COLORS: Dict[str, str] = {
    "SSP1-2.6": "#2a78d6",
    "SSP2-4.5": "#1baf7a",
    "SSP3-7.0": "#eda100",
    "SSP5-8.5": "#e34948",
}

# Consistent 8-GCM categorical palette (exact 1-to-1 with SCI_COLORS)
GCM_COLORS: Dict[str, str] = {
    "ACCESS-CM2": SCI_COLORS[0],
    "ACCESS-ESM1-5": SCI_COLORS[1],
    "CMCC-ESM2": SCI_COLORS[2],
    "CNRM-ESM2-1": SCI_COLORS[3],
    "EC-Earth3": SCI_COLORS[4],
    "MPI-ESM1-2-HR": SCI_COLORS[5],
    "NorESM2-MM": SCI_COLORS[6],
    "UKESM1-0-LL": SCI_COLORS[7],
}

# Consistent Koppen-Geiger climate-zone colors (CVD-safe, aridity-ordered)
KG_COLORS: Dict[str, str] = {
    "BWh": "#d95f02",  # hot desert
    "BSh": "#f4a261",  # hot semi-arid steppe (north)
    "BSk": "#e9c46a",  # cold semi-arid steppe (south)
    "Cfa": "#2a9d8f",  # humid subtropical (northeast)
    "Cfb": "#2a78d6",  # temperate oceanic (southeast highlands)
    "Other": "#b0b0b0",
}

# Consistent CSIRO phenological class colors (CVD-safe)
PHENO_COLORS: Dict[int, str] = {
    1: "#eb6834",  # Cotton-like summer crops
    2: "#2a78d6",  # Rice-like crops
    3: "#4a3aa7",  # Orchards or annual pastures
    4: "#1baf7a",  # Irrigated pastures
    5: "#eda100",  # Seasonal irrigated crops
}

# Desaturated hypsometric terrain ramp (USGS style)
HYPSO_CMAP = LinearSegmentedColormap.from_list(
    "usgs_hypso",
    [
        "#dbe6cf",
        "#c6d8b4",
        "#dfe0b4",
        "#e6d5ab",
        "#d9bd93",
        "#c6a17c",
        "#b08a6e",
        "#a68b7d",
        "#c2b6ad",
        "#efefef",
    ],
)

TEXT_HALO = [pe.withStroke(linewidth=2.0, foreground="white", alpha=0.88)]


def apply_pub_style(font_size: float = 8.0) -> None:
    """Configure matplotlib globally for Arial-only Type 42 publication output."""
    mpl.rcParams.update(
        {
            "font.family": "Arial",
            "font.sans-serif": ["Arial", "Helvetica"],
            "font.size": font_size,
            "axes.titlesize": font_size + 0.5,
            "axes.labelsize": font_size,
            "xtick.labelsize": font_size - 0.5,
            "ytick.labelsize": font_size - 0.5,
            "legend.fontsize": font_size - 0.5,
            "axes.edgecolor": SCI_INK,
            "axes.linewidth": 0.6,
            "xtick.color": SCI_INK,
            "ytick.color": SCI_INK,
            "text.color": SCI_INK,
            "grid.color": SCI_GRID,
            "grid.linewidth": 0.45,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "mathtext.default": "regular",
            "savefig.dpi": DPI,
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
        }
    )


def clean_label(text: str) -> str:
    """Replace underscores and normalise R2 for any visible label."""
    return text.replace("_", " ").replace("R2", R2)


def add_panel_label(
    ax: plt.Axes,
    letter: str,
    x: float = 0.02,
    y: float = 0.97,
    fontsize: float = 9.0,
    halo: bool = False,
) -> plt.Text:
    """Place standardized lowercase bold panel label '(a)' in top-left."""
    kwargs = dict(
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=fontsize,
        fontweight="bold",
        color=SCI_INK,
        zorder=20,
    )
    if halo:
        kwargs["path_effects"] = TEXT_HALO
    return ax.text(x, y, f"({letter})", **kwargs)


def add_geodesic_scalebar(
    ax: plt.Axes,
    lon0: float,
    lat0: float,
    length_km: float = 200.0,
    fontsize: float = 7.0,
    lw: float = 1.1,
    color: str = SCI_INK,
    tick_frac: float = 0.015,
) -> None:
    """Draw a geodesic uptick scalebar calibrated at exact latitude `lat0`."""
    geod = Geod(ellps="WGS84")
    lon1, _, _ = geod.fwd(lon0, lat0, 90.0, length_km * 1000.0)
    lon_mid, _, _ = geod.fwd(lon0, lat0, 90.0, length_km * 500.0)
    ymin, ymax = ax.get_ylim()
    tick_h = (ymax - ymin) * tick_frac
    ax.plot([lon0, lon1], [lat0, lat0], color=color, lw=lw, solid_capstyle="butt", zorder=15)
    for lx in (lon0, lon_mid, lon1):
        ax.plot([lx, lx], [lat0, lat0 + tick_h], color=color, lw=lw * 0.85, zorder=15)
    ax.text(
        lon0,
        lat0 + tick_h * 1.45,
        "0",
        ha="left",
        va="bottom",
        fontsize=fontsize,
        color=color,
        path_effects=TEXT_HALO,
        zorder=16,
    )
    ax.text(
        lon1,
        lat0 + tick_h * 1.45,
        f"{int(length_km)} km",
        ha="right",
        va="bottom",
        fontsize=fontsize,
        color=color,
        path_effects=TEXT_HALO,
        zorder=16,
    )


def add_north_arrow(
    ax: plt.Axes,
    x_frac: float = 0.93,
    y_frac: float = 0.14,
    size_frac: float = 0.08,
    fontsize: float = 7.5,
    color: str = SCI_INK,
) -> None:
    """Draw a clean minimalist north arrow in axes-fraction coordinates."""
    ax.annotate(
        "",
        xy=(x_frac, y_frac + size_frac),
        xytext=(x_frac, y_frac),
        xycoords="axes fraction",
        textcoords="axes fraction",
        arrowprops=dict(arrowstyle="-|>", color=color, lw=1.0, mutation_scale=9),
        zorder=16,
    )
    ax.text(
        x_frac,
        y_frac + size_frac + 0.015,
        "N",
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=fontsize,
        fontweight="bold",
        color=color,
        path_effects=TEXT_HALO,
        zorder=16,
    )


def format_lon_lat_ticks(
    ax: plt.Axes,
    lons: Sequence[float] = (140, 145, 150),
    lats: Sequence[float] = (-36, -32, -28),
    show_x: bool = True,
    show_y: bool = True,
) -> None:
    """Apply clean degree-formatted graticule ticks (e.g., 140°E, 34°S)."""
    ax.set_xticks(lons)
    ax.set_yticks(lats)
    if show_x:
        ax.set_xticklabels([f"{int(abs(x))}°E" for x in lons])
    else:
        ax.set_xticklabels([])
    if show_y:
        ax.set_yticklabels([f"{int(abs(y))}°S" for y in lats])
    else:
        ax.set_yticklabels([])
    ax.tick_params(direction="out", length=2.8, width=0.55, colors=SCI_MUTED, pad=2.0)


def add_stippling(
    ax: plt.Axes,
    lons: np.ndarray,
    lats: np.ndarray,
    mask_2d: np.ndarray,
    size: float = 2.8,
    color: str = "#111111",
    alpha: float = 0.70,
    zorder: int = 8,
) -> None:
    """Overlay stipple dots where `mask_2d` is True (e.g., <6/8 GCM sign agreement)."""
    rr, cc = np.nonzero(mask_2d)
    if len(rr) == 0:
        return
    ax.scatter(
        lons[cc],
        lats[rr],
        s=size,
        c=color,
        marker=".",
        linewidths=0.0,
        alpha=alpha,
        zorder=zorder,
    )


def check_layout(
    fig: plt.Figure,
    items: Optional[List[Tuple[str, object]]] = None,
    pad_px: float = 1.0,
    allow_canvas_margin_px: float = 2.0,
) -> List[str]:
    """Measure rendered tight bounding boxes and report any overlap or clipping.

    Returns a list of violation messages (empty list means layout passed).
    """
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    fig_bbox = fig.bbox
    violations: List[str] = []

    boxes: List[Tuple[str, Bbox]] = []
    if items is not None:
        for name, artist in items:
            bb = artist.get_window_extent(renderer=renderer)
            if bb.width > 0 and bb.height > 0:
                boxes.append((name, bb))
    else:
        # Automatic check across axes tight bboxes and figure-level texts
        for idx, ax in enumerate(fig.axes):
            if not ax.get_visible():
                continue
            bb = ax.get_tightbbox(renderer=renderer)
            if bb is not None and bb.width > 0 and bb.height > 0:
                boxes.append((f"ax[{idx}]", bb))
        for idx, txt in enumerate(fig.texts):
            if txt.get_text().strip():
                bb = txt.get_window_extent(renderer=renderer)
                boxes.append((f"figtext[{idx}]", bb))

    # 1. Check canvas clipping
    for name, bb in boxes:
        if (
            bb.x0 < fig_bbox.x0 - allow_canvas_margin_px
            or bb.y0 < fig_bbox.y0 - allow_canvas_margin_px
            or bb.x1 > fig_bbox.x1 + allow_canvas_margin_px
            or bb.y1 > fig_bbox.y1 + allow_canvas_margin_px
        ):
            violations.append(
                f"CLIP: {name} ({bb.x0:.1f},{bb.y0:.1f},{bb.x1:.1f},{bb.y1:.1f}) "
                f"exceeds canvas ({fig_bbox.x0:.1f},{fig_bbox.y0:.1f},{fig_bbox.x1:.1f},{fig_bbox.y1:.1f})"
            )

    # 2. Check pairwise overlaps
    for (n1, b1), (n2, b2) in itertools.combinations(boxes, 2):
        # Shrink slightly by pad_px to ignore touching borders
        s1 = Bbox.from_extents(b1.x0 + pad_px, b1.y0 + pad_px, b1.x1 - pad_px, b1.y1 - pad_px)
        s2 = Bbox.from_extents(b2.x0 + pad_px, b2.y0 + pad_px, b2.x1 - pad_px, b2.y1 - pad_px)
        if s1.width > 0 and s1.height > 0 and s2.width > 0 and s2.height > 0 and s1.overlaps(s2):
            violations.append(f"OVERLAP: {n1} intersects {n2}")

    return violations


def audit_pdf_fonts(pdf_path: Path) -> List[str]:
    """Return all font names embedded in a matplotlib-exported PDF.

    Scans PDF /BaseFont entries directly without external dependencies.
    """
    import re

    raw = pdf_path.read_bytes()
    fonts = sorted(set(m.decode("latin-1") for m in re.findall(rb"/BaseFont\s*/([^\s/<>\[\]()]+)", raw)))
    return fonts


def assert_arial_only_pdf(pdf_path: Path) -> List[str]:
    """Assert that every embedded font in `pdf_path` is Arial (or Helvetica alias)."""
    fonts = audit_pdf_fonts(pdf_path)
    bad = [f for f in fonts if not any(ok in f.lower() for ok in ("arial", "helvetica"))]
    if bad:
        raise AssertionError(f"Non-Arial fonts found in {pdf_path.name}: {bad} (all={fonts})")
    return fonts


def save_pub_figure(
    fig: plt.Figure,
    out_dir: Path,
    stem: str,
    png_dpi: int = DPI,
    check_fonts: bool = True,
) -> Tuple[Path, Path]:
    """Save both vector PDF (Type 42 Arial) and 600 DPI PNG, then audit PDF fonts."""
    out_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = out_dir / f"{stem}.pdf"
    png_path = out_dir / f"{stem}.png"
    fig.savefig(pdf_path, format="pdf")
    fig.savefig(png_path, format="png", dpi=png_dpi)
    if check_fonts:
        assert_arial_only_pdf(pdf_path)
    return pdf_path, png_path
