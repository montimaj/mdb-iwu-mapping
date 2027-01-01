"""Figure 2: Spatial distribution of modal irrigated crop phenological classes.

Nature / USGS 4-panel double-column (183 mm) cartographic redesign:
  (a) MDB-wide modal phenological class (2001-2024, 0.005 deg) with HydroRIVERS,
      ABS state boundaries, Griffith-Leeton callout box, geodesic scalebar, and
      minimalist north arrow.
  (b-d) Exact 30 m modal phenological classes across Griffith-Leeton
      (145.3E-146.7E, 35.1S-34.1S) during Early (2001-2008), Middle (2009-2016),
      and Late (2017-2024) periods illustrating the rice-to-cotton transition.
"""

from __future__ import annotations

from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch, Rectangle
import numpy as np
import rasterio

from src import config as cfg
from src import plot_style as ps

MAP_BOUNDS = (138.4, -37.8, 152.6, -24.4)


def _find_first(folder: Path, pattern: str) -> Path:
    hits = sorted(folder.rglob(pattern))
    if not hits:
        raise FileNotFoundError(f"Missing {pattern} under {folder}")
    return hits[0]


def build_fig2(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig4_phenology_maps"):
    ps.apply_pub_style(font_size=7.5)
    mdb = gpd.read_file(cfg.MDB_BOUNDARY_SHP).to_crs(4326)
    states = gpd.read_file(_find_first(cfg.FIGURES_DATA_DIR / "abs_states", "*.shp")).to_crs(4326)
    if "STE_NAME21" in states.columns:
        states = states[~states["STE_NAME21"].str.contains("Other|Outside", case=False, na=False)]
    states["geometry"] = states.geometry.simplify(0.02, preserve_topology=True)

    riv = gpd.read_file(
        _find_first(cfg.FIGURES_DATA_DIR / "hydrorivers", "*.shp"),
        bbox=tuple(mdb.total_bounds),
    ).to_crs(4326)
    riv_major = gpd.clip(riv[riv["DIS_AV_CMS"] >= 25.0], mdb)
    from shapely.geometry import box as sbox
    gl_w, gl_s, gl_e, gl_n = cfg.GRIFFITH_LEETON_BOUNDS_4326
    riv_gl = gpd.clip(riv[riv["DIS_AV_CMS"] >= 25.0], gpd.GeoDataFrame(geometry=[sbox(gl_w, gl_s, gl_e, gl_n)], crs=4326))

    with rasterio.open(cfg.PROCESSED_DIR / "modal_phenology_mdb_0p005deg.tif") as src_m:
        mdb_modal = src_m.read(1)
        mb = src_m.bounds
        mdb_ext = (mb.left, mb.right, mb.bottom, mb.top)

    with rasterio.open(cfg.PROCESSED_DIR / "modal_phenology_griffith_30m.tif") as src_g:
        # Subsample mildly (4x -> ~120 m) for fast crisp PDF rendering of 30 m Griffith inset
        oh, ow = src_g.height // 4, src_g.width // 4
        gl_early = src_g.read(2, out_shape=(oh, ow), resampling=rasterio.enums.Resampling.mode)
        gl_mid = src_g.read(3, out_shape=(oh, ow), resampling=rasterio.enums.Resampling.mode)
        gl_late = src_g.read(4, out_shape=(oh, ow), resampling=rasterio.enums.Resampling.mode)
        gb = src_g.bounds
        gl_ext = (gb.left, gb.right, gb.bottom, gb.top)

    # CVD-safe 5-class crop phenology palette (0 = transparent/background)
    cmap_crop = ListedColormap([
        ps.PHENO_COLORS[1],
        ps.PHENO_COLORS[2],
        ps.PHENO_COLORS[3],
        ps.PHENO_COLORS[4],
        ps.PHENO_COLORS[5],
    ])
    norm_crop = BoundaryNorm([0.5, 1.5, 2.5, 3.5, 4.5, 5.5], cmap_crop.N)

    fig = plt.figure(figsize=(ps.COL_DOUBLE_W, 128.0 * ps.MM))
    # Layout: (a) tall left panel; (b), (c), (d) stacked cleanly on the right (no sub-fig headings)
    ax_a = fig.add_axes([0.060, 0.130, 0.505, 0.840])
    ax_b = fig.add_axes([0.625, 0.708, 0.345, 0.262])
    ax_c = fig.add_axes([0.625, 0.419, 0.345, 0.262])
    ax_d = fig.add_axes([0.625, 0.130, 0.345, 0.262])

    w, s, e, n = MAP_BOUNDS

    # Panel (a): MDB modal phenology (2001-2024)
    ax_a.set_facecolor("#eef3f7")
    states.plot(ax=ax_a, facecolor="#f4f4f0", edgecolor="#888888", lw=0.45, ls="--", zorder=1)
    mdb.plot(ax=ax_a, facecolor="#fafaf7", edgecolor="none", zorder=2)
    riv_major.plot(ax=ax_a, color=ps.RIVER_BLUE, lw=0.65, alpha=0.65, zorder=3)

    mdb_ma = np.ma.masked_where(mdb_modal == 0, mdb_modal)
    ax_a.imshow(mdb_ma, extent=mdb_ext, origin="upper", cmap=cmap_crop, norm=norm_crop, aspect="auto", interpolation="nearest", zorder=4)
    mdb.boundary.plot(ax=ax_a, color=ps.SCI_INK, lw=1.0, zorder=5)
    ax_a.add_patch(
        Rectangle((gl_w, gl_s), gl_e - gl_w, gl_n - gl_s, fill=False, edgecolor="#111111", lw=1.25, zorder=6)
    )
    ax_a.annotate(
        "Griffith-Leeton\n(panels b-d)",
        xy=(gl_e, gl_s),
        xytext=(149.8, -36.85),
        ha="center",
        fontsize=6.4,
        fontweight="bold",
        color=ps.SCI_INK,
        path_effects=ps.TEXT_HALO,
        arrowprops=dict(arrowstyle="-", color=ps.SCI_INK, lw=0.75),
        zorder=7,
    )
    # Subtle italic river-corridor labels on panel (a) for catchment orientation
    for rx, ry, rlbl, rrot in (
        (144.35, -31.15, "Darling R.", 34),
        (144.75, -34.18, "Murrumbidgee R.", 12),
        (141.65, -34.25, "Murray R.", -12),
    ):
        ax_a.text(
            rx, ry, rlbl, fontsize=5.6, fontstyle="italic", color="#1b4f72",
            rotation=rrot, ha="center", va="center", path_effects=ps.TEXT_HALO, zorder=7,
        )
    ax_a.set_xlim(w, e)
    ax_a.set_ylim(s, n)
    ps.format_lon_lat_ticks(ax_a, lons=(140, 145, 150), lats=(-36, -32, -28, -24))
    ps.add_geodesic_scalebar(ax_a, lon0=138.85, lat0=-30.45, length_km=200, fontsize=6.5)
    ps.add_north_arrow(ax_a, x_frac=0.92, y_frac=0.20, size_frac=0.07, fontsize=7.0)
    ps.add_panel_label(ax_a, "a", halo=True)

    # Panels (b-d): Griffith-Leeton Early, Middle, Late (described in caption)
    for ax_p, arr_p, letter, show_x in (
        (ax_b, gl_early, "b", False),
        (ax_c, gl_mid, "c", False),
        (ax_d, gl_late, "d", True),
    ):
        ax_p.set_facecolor(ps.NON_IRR_BG)
        ma = np.ma.masked_where(arr_p == 0, arr_p)
        ax_p.imshow(ma, extent=gl_ext, origin="upper", cmap=cmap_crop, norm=norm_crop, aspect="auto", interpolation="nearest", zorder=2)
        if len(riv_gl):
            riv_gl.plot(ax=ax_p, color=ps.RIVER_BLUE, lw=0.70, alpha=0.68, zorder=3)
        ax_p.set_xlim(gl_w, gl_e)
        ax_p.set_ylim(gl_s, gl_n)
        ps.format_lon_lat_ticks(ax_p, lons=(145.5, 146.0, 146.5), lats=(-35.0, -34.5, -34.2), show_x=show_x)
        ax_p.set_xticks([145.5, 146.0, 146.5])
        ax_p.set_yticks([-35.0, -34.6, -34.2])
        if show_x:
            ax_p.set_xticklabels(["145.5°E", "146.0°E", "146.5°E"])
        else:
            ax_p.set_xticklabels([])
            ax_p.tick_params(axis="x", bottom=False)
        ax_p.set_yticklabels(["35.0°S", "34.6°S", "34.2°S"])
        ps.add_panel_label(ax_p, letter, x=0.025, y=0.95, fontsize=8.0, halo=True)

    # Local place & irrigation-area reference labels on panel (b) only (keeping c-d uncluttered)
    for tx, ty, lx, ly, lbl in (
        (146.04, -34.29, 145.68, -34.20, "Griffith"),
        (146.40, -34.56, 146.52, -34.34, "Leeton"),
    ):
        ax_b.plot(tx, ty, marker="o", ms=2.6, mfc="#111111", mec="white", mew=0.45, zorder=6)
        ax_b.annotate(
            lbl, xy=(tx, ty), xytext=(lx, ly),
            ha="center", va="center", fontsize=5.3, fontweight="bold", color="#111111",
            path_effects=ps.TEXT_HALO,
            arrowprops=dict(arrowstyle="-", color="#333333", lw=0.55, shrinkA=1, shrinkB=2.5),
            zorder=7,
        )
    ax_b.annotate(
        "Murrumbidgee\nIrrigation Area",
        xy=(145.92, -34.44), xytext=(145.60, -34.43),
        ha="center", va="center", fontsize=4.85, fontweight="bold", color="#262626",
        linespacing=1.05, path_effects=ps.TEXT_HALO,
        arrowprops=dict(arrowstyle="-", color="#444444", lw=0.55, shrinkA=1, shrinkB=2),
        zorder=7,
    )
    ax_b.annotate(
        "Coleambally\nIrrigation Area",
        xy=(146.02, -34.86), xytext=(146.44, -34.90),
        ha="center", va="center", fontsize=4.85, fontweight="bold", color="#262626",
        linespacing=1.05, path_effects=ps.TEXT_HALO,
        arrowprops=dict(arrowstyle="-", color="#444444", lw=0.55, shrinkA=1, shrinkB=2),
        zorder=7,
    )
    ax_b.text(
        145.59, -34.62, "Murrumbidgee R.",
        ha="center", va="center", fontsize=4.65, fontstyle="italic", color="#1b4f72",
        rotation=12, path_effects=ps.TEXT_HALO, zorder=7,
    )
    ps.add_geodesic_scalebar(ax_d, lon0=145.34, lat0=-35.04, length_km=25, fontsize=6.0, tick_frac=0.03)

    # Shared bottom legend across all 5 phenological classes
    handles = [
        Patch(facecolor=ps.PHENO_COLORS[c], edgecolor="#444444", lw=0.4, label=f"Class {c}: {cfg.CSIRO_IRRIGATED_CLASSES[c]}")
        for c in range(1, 6)
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.51, 0.012),
        ncol=3,
        frameon=False,
        fontsize=6.6,
        handlelength=1.2,
        columnspacing=1.2,
    )

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name} (fonts={ps.audit_pdf_fonts(pdf_p)})", flush=True)


if __name__ == "__main__":
    build_fig2()
