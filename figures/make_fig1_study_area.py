"""Figure 1: Study Area, Koppen-Geiger Climate Gradient, and Resolution Gap.

Nature / USGS 3-panel double-column (183 mm) cartographic figure:
  (a) MDB hydrography & 24-season CSIRO irrigated footprint over desaturated
      HydroSHEDS 15-arcsecond DEM + hillshade, HydroRIVERS v1.0 (two-tier
      discharge weights), ABS Australian state boundaries, Griffith-Leeton
      callout box, geodesic uptick scalebar, and minimalist north arrow.
  (b) Australia locator inset showing MDB location and state/territory codes.
  (c) 1 km Beck et al. (2023) Koppen-Geiger climate zones across the MDB with
      a zoomed inset over Griffith-Leeton illustrating the spatial resolution
      gap (30 m CSIRO/CMRSET -> 5 km SILO -> 0.25 deg NEX-GDDP-CMIP6).
"""

from __future__ import annotations

from pathlib import Path
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, LightSource, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import rasterio
from rasterio.windows import from_bounds
import xarray as xr

from src import config as cfg
from src import plot_style as ps

MAP_BOUNDS = (138.5, -37.75, 152.5, -24.5)  # (west, south, east, north) matching KG & CMIP6 grid


def _find_first(folder: Path, pattern: str) -> Path:
    hits = sorted(folder.rglob(pattern))
    if not hits:
        raise FileNotFoundError(f"Missing {pattern} under {folder}. Run `python3 -m figures.fetch_data`.")
    return hits[0]


def _load_dem_hillshade(bounds):
    dem_tif = _find_first(cfg.FIGURES_DATA_DIR / "dem", "*.tif")
    w, s, e, n = bounds
    with rasterio.open(dem_tif) as src:
        win = from_bounds(w, s, e, n, src.transform)
        # Subsample mildly (factor ~3) for clean crisp terrain without massive PDF raster bloat
        out_h = min(900, int(win.height))
        out_w = min(1000, int(win.width))
        dem = src.read(1, window=win, out_shape=(out_h, out_w)).astype(np.float64)
        nodata = src.nodata
    if nodata is not None:
        dem[dem == nodata] = np.nan
    dem = np.where(dem < -50, np.nan, dem)
    ls = LightSource(azdeg=315, altdeg=45)
    # Desaturated hypsometric shading
    dem_fill = np.where(np.isfinite(dem), dem, 0.0)
    vmin, vmax = 0.0, 1400.0
    rgb = ls.shade(
        np.clip(dem_fill, vmin, vmax),
        cmap=ps.HYPSO_CMAP,
        blend_mode="soft",
        vert_exag=2.0,
        vmin=vmin,
        vmax=vmax,
    )
    # Blend subtly with white so ocean/nodata stays clean pale blue-grey and terrain stays quiet
    rgb = rgb[:, :, :3] * 0.78 + 0.22
    ocean = ~np.isfinite(dem)
    rgb[ocean] = [0.91, 0.94, 0.96]
    return rgb, (w, e, s, n)


def _load_rivers_mdb(mdb_gdf: gpd.GeoDataFrame):
    riv_shp = _find_first(cfg.FIGURES_DATA_DIR / "hydrorivers", "*.shp")
    bbox = tuple(mdb_gdf.total_bounds)
    riv = gpd.read_file(riv_shp, bbox=bbox).to_crs(4326)
    riv = gpd.clip(riv, mdb_gdf)
    # Two-tier hydrography by stream order / discharge (ORD_STRA / DIS_AV_CMS)
    major = riv[riv["DIS_AV_CMS"] >= 25.0]
    minor = riv[(riv["DIS_AV_CMS"] >= 3.0) & (riv["DIS_AV_CMS"] < 25.0)]
    return major, minor


def _load_abs_states():
    shp = _find_first(cfg.FIGURES_DATA_DIR / "abs_states", "*.shp")
    gdf = gpd.read_file(shp).to_crs(4326)
    # Exclude offshore territories for clean mainland + Tasmania view
    if "STE_NAME21" in gdf.columns:
        gdf = gdf[~gdf["STE_NAME21"].str.contains("Other|Outside", case=False, na=False)]
    gdf["geometry"] = gdf.geometry.simplify(0.02, preserve_topology=True)
    return gdf


def build_fig1(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig1_study_area"):
    ps.apply_pub_style(font_size=7.5)
    mdb = gpd.read_file(cfg.MDB_BOUNDARY_SHP).to_crs(4326)
    states = _load_abs_states()
    dem_rgb, dem_ext = _load_dem_hillshade(MAP_BOUNDS)
    riv_major, riv_minor = _load_rivers_mdb(mdb)

    # Load 24-yr mean irrigated area on 0.05 deg SILO grid
    ds_a = xr.open_dataset(cfg.PROCESSED_DIR / "irrigated_area_0p05deg_annual.nc")
    irr_005 = ds_a["mean_irrigated_area_km2"].values
    s_lats = ds_a["lat"].values
    s_lons = ds_a["lon"].values
    ds_a.close()

    # Load 1 km historical KG raster
    with rasterio.open(cfg.RAW_DIR / "koppen_geiger" / "mdb_kg_1km_1991_2020.tif") as skg:
        kg_arr = skg.read(1)
        kg_b = skg.bounds
        kg_ext = (kg_b.left, kg_b.right, kg_b.bottom, kg_b.top)

    # Load Griffith-Leeton 30 m modal phenology (for resolution inset in panel c!)
    with rasterio.open(cfg.PROCESSED_DIR / "modal_phenology_griffith_30m.tif") as sgl:
        gl_arr = sgl.read(1)
        gl_b = sgl.bounds
        gl_ext = (gl_b.left, gl_b.right, gl_b.bottom, gl_b.top)

    fig = plt.figure(figsize=(ps.COL_DOUBLE_W, 106.0 * ps.MM))
    # Explicit non-overlapping layout boxes (no redundant panel titles; described in caption)
    ax_a = fig.add_axes([0.058, 0.145, 0.415, 0.825])
    ax_c = fig.add_axes([0.545, 0.145, 0.415, 0.825])
    # Australia locator inset (panel b) tucked cleanly in top-left empty NW corner of panel (a)
    ax_b = fig.add_axes([0.068, 0.745, 0.148, 0.210])
    # Resolution-gap inset inside panel (c) (top-left empty NW corner outside MDB)
    ax_ins = fig.add_axes([0.554, 0.760, 0.142, 0.188])

    w, s, e, n = MAP_BOUNDS
    gl_w, gl_s, gl_e, gl_n = cfg.GRIFFITH_LEETON_BOUNDS_4326

    # -----------------------------------------------------------------------
    # Panel (a): Terrain + Rivers + State Borders + 24-yr Irrigated Footprint
    # -----------------------------------------------------------------------
    ax_a.imshow(dem_rgb, extent=dem_ext, origin="upper", aspect="auto", zorder=1)
    states.boundary.plot(ax=ax_a, color="#7a7a7a", lw=0.45, ls="--", zorder=2)
    riv_minor.plot(ax=ax_a, color=ps.RIVER_BLUE, lw=0.35, alpha=0.65, zorder=3)
    riv_major.plot(ax=ax_a, color=ps.RIVER_MAIN, lw=0.85, alpha=0.90, zorder=4)

    # Overlay 24-yr mean irrigated footprint (masked where 0)
    irr_plot = np.where(irr_005 > 0.05, irr_005, np.nan)
    ax_a.imshow(
        irr_plot,
        extent=(s_lons.min() - 0.025, s_lons.max() + 0.025, s_lats.min() - 0.025, s_lats.max() + 0.025),
        origin="upper",
        cmap=ListedColormap(["#006d2c"]),
        alpha=0.82,
        aspect="auto",
        zorder=5,
    )
    mdb.boundary.plot(ax=ax_a, color=ps.SCI_INK, lw=1.05, zorder=6)

    # Griffith-Leeton callout box
    ax_a.add_patch(
        Rectangle(
            (gl_w, gl_s), gl_e - gl_w, gl_n - gl_s,
            fill=False, edgecolor="#c1272d", lw=1.15, zorder=8,
        )
    )
    ax_a.annotate(
        "Griffith-Leeton",
        xy=(gl_e, gl_s),
        xytext=(149.8, -37.15),
        ha="center",
        fontsize=6.4,
        fontweight="bold",
        color="#c1272d",
        path_effects=ps.TEXT_HALO,
        arrowprops=dict(arrowstyle="-", color="#c1272d", lw=0.75),
        zorder=9,
    )

    # Key regional district callouts (matching text & Fig. 6 geographic references)
    for (tx, ty), (lx, ly), lbl, ha in [
        ((151.35, -27.70), (149.75, -25.15), "Darling Downs", "center"),
        ((142.15, -34.20), (142.15, -32.55), "Sunraysia", "center"),
        ((140.25, -34.35), (140.65, -36.20), "Lower Murray", "center"),
    ]:
        ax_a.annotate(
            lbl,
            xy=(tx, ty),
            xytext=(lx, ly),
            ha=ha,
            va="center",
            fontsize=5.6,
            fontweight="bold",
            color="#333333",
            path_effects=ps.TEXT_HALO,
            arrowprops=dict(arrowstyle="-", color="#444444", lw=0.65, shrinkA=1, shrinkB=2),
            zorder=9,
        )
    ax_a.text(
        151.15, -33.25, "Eastern\nuplands", fontsize=5.5, style="italic", color="#555555",
        ha="center", va="center", path_effects=ps.TEXT_HALO, zorder=9,
    )

    # Key river labels & state abbreviations (placed cleanly with zero overlap)
    for lon_t, lat_t, txt, rot in [
        (144.3, -30.5, "Darling R.", 36),
        (141.5, -34.15, "Murray R.", -8),
        (144.8, -34.25, "Murrumbidgee R.", 10),
        (145.6, -36.55, "Goulburn R.", 0),
    ]:
        ax_a.text(
            lon_t, lat_t, txt, fontsize=5.8, style="italic", color=ps.RIVER_MAIN,
            rotation=rot, ha="center", va="center", path_effects=ps.TEXT_HALO, zorder=9,
        )
    for lon_s, lat_s, st in [
        (147.8, -26.2, "QLD"),
        (147.2, -32.2, "NSW"),
        (143.5, -37.25, "VIC"),
        (139.05, -32.4, "SA"),
    ]:
        ax_a.text(
            lon_s, lat_s, st, fontsize=6.5, fontweight="bold", color="#555555",
            ha="center", va="center", path_effects=ps.TEXT_HALO, zorder=8,
        )

    ps.format_lon_lat_ticks(ax_a, lons=(140, 145, 150), lats=(-36, -32, -28))
    ax_a.set_xlim(w, e)
    ax_a.set_ylim(s, n)
    ps.add_geodesic_scalebar(ax_a, lon0=138.80, lat0=-37.45, length_km=200, fontsize=6.2)
    ps.add_north_arrow(ax_a, x_frac=0.92, y_frac=0.17, size_frac=0.075, fontsize=7.0)
    ps.add_panel_label(ax_a, "a", x=0.40, y=0.965, halo=True)

    # Panel (a) legend below panel (a)
    leg_a = [
        Line2D([0], [0], color=ps.SCI_INK, lw=1.1, label="MDB boundary"),
        Line2D([0], [0], color=ps.RIVER_MAIN, lw=0.9, label="Major rivers"),
        Patch(facecolor="#006d2c", edgecolor="none", alpha=0.85, label="Irrigated footprint (2001-2024)"),
        Patch(facecolor="none", edgecolor="#c1272d", lw=1.0, label="Griffith-Leeton"),
    ]
    ax_a.legend(
        handles=leg_a, loc="upper center", bbox_to_anchor=(0.50, -0.075),
        ncol=2, frameon=False, fontsize=6.4, handlelength=1.4, columnspacing=1.0,
    )

    # -----------------------------------------------------------------------
    # Panel (b): Australia Locator Inset
    # -----------------------------------------------------------------------
    ax_b.set_facecolor("#eef3f7")
    states.plot(ax=ax_b, facecolor="#e6e6e1", edgecolor="#777777", lw=0.35, zorder=2)
    mdb.plot(ax=ax_b, facecolor="#eb6834", edgecolor=ps.SCI_INK, lw=0.55, alpha=0.85, zorder=3)
    ax_b.set_xlim(112.0, 155.5)
    ax_b.set_ylim(-44.5, -9.5)
    ax_b.set_xticks([])
    ax_b.set_yticks([])
    for sp in ax_b.spines.values():
        sp.set_linewidth(0.6)
        sp.set_edgecolor(ps.SCI_INK)
    ax_b.text(133.5, -24.0, "Australia", fontsize=5.8, color="#444444", ha="center", va="center", zorder=4)
    ps.add_panel_label(ax_b, "b", x=0.04, y=0.96, fontsize=7.5, halo=True)

    # -----------------------------------------------------------------------
    # Panel (c): 1 km Koppen-Geiger Climate Zones + Resolution Gap Inset
    # -----------------------------------------------------------------------
    # Reclassify Beck 1..30 into 6 clean display categories:
    # 0=non-land, 1=BWh, 2=BSh, 3=BSk(+BWk/Csa), 4=Cfa(+Cwa), 5=Cfb(+Csb/Cwb), 6=Other
    kg_disp = np.zeros_like(kg_arr, dtype=np.uint8)
    kg_disp[kg_arr == 4] = 1
    kg_disp[kg_arr == 6] = 2
    kg_disp[np.isin(kg_arr, [5, 7, 8])] = 3
    kg_disp[np.isin(kg_arr, [11, 14])] = 4
    kg_disp[np.isin(kg_arr, [9, 12, 15])] = 5
    kg_disp[(kg_arr > 0) & (kg_disp == 0)] = 6

    # Mask outside MDB gently by fading outside via white overlay
    kg_cmap = ListedColormap([
        "#eef3f7",            # 0 ocean/nodata
        ps.KG_COLORS["BWh"],  # 1 BWh
        ps.KG_COLORS["BSh"],  # 2 BSh
        ps.KG_COLORS["BSk"],  # 3 BSk
        ps.KG_COLORS["Cfa"],  # 4 Cfa
        ps.KG_COLORS["Cfb"],  # 5 Cfb
        "#cccccc",            # 6 Other
    ])
    norm_kg = BoundaryNorm(np.arange(-0.5, 7.5, 1.0), kg_cmap.N)
    ax_c.imshow(kg_disp, extent=kg_ext, origin="upper", cmap=kg_cmap, norm=norm_kg, alpha=0.82, aspect="auto", zorder=1)
    # Overlay light semi-transparent mask outside MDB so basin climate pops
    from shapely.geometry import box as sbox
    frame_poly = gpd.GeoDataFrame(geometry=[sbox(w - 1, s - 1, e + 1, n + 1)], crs=4326)
    outside = gpd.overlay(frame_poly, mdb, how="difference")
    outside.plot(ax=ax_c, facecolor="white", edgecolor="none", alpha=0.68, zorder=2)

    states.boundary.plot(ax=ax_c, color="#777777", lw=0.40, ls="--", zorder=3)
    # Subtle irrigated hatching/dots inside MDB on KG map
    ax_c.imshow(
        irr_plot,
        extent=(s_lons.min() - 0.025, s_lons.max() + 0.025, s_lats.min() - 0.025, s_lats.max() + 0.025),
        origin="upper",
        cmap=ListedColormap(["#111111"]),
        alpha=0.35,
        aspect="auto",
        zorder=4,
    )
    mdb.boundary.plot(ax=ax_c, color=ps.SCI_INK, lw=1.05, zorder=5)
    ax_c.add_patch(
        Rectangle(
            (gl_w, gl_s), gl_e - gl_w, gl_n - gl_s,
            fill=False, edgecolor="#c1272d", lw=1.15, zorder=6,
        )
    )
    ps.format_lon_lat_ticks(ax_c, lons=(140, 145, 150), lats=(-36, -32, -28), show_y=False)
    ax_c.set_xlim(w, e)
    ax_c.set_ylim(s, n)
    ps.add_panel_label(ax_c, "c", x=0.91, y=0.965, halo=True)

    leg_c = [
        Patch(facecolor=ps.KG_COLORS["BWh"], edgecolor="none", label="BWh (hot desert)"),
        Patch(facecolor=ps.KG_COLORS["BSh"], edgecolor="none", label="BSh (hot steppe)"),
        Patch(facecolor=ps.KG_COLORS["BSk"], edgecolor="none", label="BSk (cold steppe)"),
        Patch(facecolor=ps.KG_COLORS["Cfa"], edgecolor="none", label="Cfa (humid subtrop.)"),
        Patch(facecolor=ps.KG_COLORS["Cfb"], edgecolor="none", label="Cfb (temp. oceanic)"),
        Patch(facecolor="#555555", edgecolor="none", label="Irrigated footprint"),
    ]
    ax_c.legend(
        handles=leg_c, loc="upper center", bbox_to_anchor=(0.50, -0.075),
        ncol=3, frameon=False, fontsize=6.1, handlelength=1.1, columnspacing=0.8,
    )

    # -----------------------------------------------------------------------
    # Resolution-gap zoom inset inside Panel (c): Griffith-Leeton
    # Shows 30 m CSIRO fields + 5 km SILO grid + 0.25 deg CMIP6 grid
    # -----------------------------------------------------------------------
    ax_ins.set_facecolor("white")
    gl_bin = np.where(gl_arr > 0, 1.0, np.nan)
    ax_ins.imshow(
        gl_bin, extent=gl_ext, origin="upper", cmap=ListedColormap(["#006d2c"]),
        alpha=0.85, aspect="auto", zorder=2,
    )
    # Draw 0.05 deg SILO grid (thin grey) & 0.25 deg CMIP6 grid (bold crimson)
    for lx in np.arange(145.30, 146.71, 0.05):
        ax_ins.axvline(lx, color="#999999", lw=0.25, alpha=0.55, zorder=3)
    for ly in np.arange(-35.10, -34.09, 0.05):
        ax_ins.axhline(ly, color="#999999", lw=0.25, alpha=0.55, zorder=3)
    for lx in np.arange(145.25, 146.76, 0.25):
        ax_ins.axvline(lx, color="#c1272d", lw=0.85, zorder=4)
    for ly in np.arange(-35.25, -34.00, 0.25):
        ax_ins.axhline(ly, color="#c1272d", lw=0.85, zorder=4)
    ax_ins.set_xlim(145.50, 146.50)
    ax_ins.set_ylim(-34.75, -34.00)
    ax_ins.set_xticks([])
    ax_ins.set_yticks([])
    for sp in ax_ins.spines.values():
        sp.set_linewidth(0.85)
        sp.set_edgecolor("#c1272d")
    ax_ins.text(
        0.5, 0.96, "30 m | 5 km | 0.25°", transform=ax_ins.transAxes,
        ha="center", va="top", fontsize=5.6, fontweight="bold", color=ps.SCI_INK,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.0),
        zorder=6,
    )
    from matplotlib.patches import ConnectionPatch
    con = ConnectionPatch(
        xyA=(gl_w, gl_n), coordsA=ax_c.transData,
        xyB=(146.50, -34.75), coordsB=ax_ins.transData,
        color="#c1272d", lw=0.75, ls="--", alpha=0.85, zorder=7,
    )
    fig.add_artist(con)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name} (fonts={ps.audit_pdf_fonts(pdf_p)})", flush=True)


if __name__ == "__main__":
    build_fig1()
