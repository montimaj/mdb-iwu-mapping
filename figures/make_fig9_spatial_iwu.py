"""Figure 9: Spatial ensemble mean projected IWU and future changes with stippling.

Nature / USGS 4x3 multi-panel cartographic figure (183 mm wide):
  - Rows: SSP1-2.6, SSP2-4.5, SSP3-7.0, SSP5-8.5.
  - Col 1: Ensemble mean seasonal IWU (GL per 0.25-deg cell) in Early (2025-2050),
    sequential YlGnBu with non-irrigated cells cleanly masked (#f4f4f2).
  - Col 2: Middle (2051-2075) minus Early change (GL per cell), symmetric
    zero-centered RdBu_r (TwoSlopeNorm(vcenter=0), extend='both'), with stippling
    where fewer than 6 of 8 GCMs agree on the sign of change.
  - Col 3: Late (2076-2100) minus Early change (GL per cell), same diverging ramp
    and inter-GCM sign-agreement stippling (<6/8).
  - Context: MDB boundary, ABS state borders, major HydroRIVERS, geodesic
    uptick scalebar, and north arrow.
"""

from __future__ import annotations

from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import xarray as xr

from src import config as cfg
from src import plot_style as ps

MAP_BOUNDS = (138.5, -37.75, 152.5, -24.5)


def _find_first(folder: Path, pattern: str) -> Path:
    hits = sorted(folder.rglob(pattern))
    if not hits:
        raise FileNotFoundError(f"Missing {pattern} under {folder}")
    return hits[0]


def build_fig9_spatial(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig9_spatial_projected_iwu"):
    ps.apply_pub_style(font_size=7.2)
    mdb = gpd.read_file(cfg.MDB_BOUNDARY_SHP).to_crs(4326)
    states = gpd.read_file(_find_first(cfg.FIGURES_DATA_DIR / "abs_states", "*.shp")).to_crs(4326)
    if "STE_NAME21" in states.columns:
        states = states[~states["STE_NAME21"].str.contains("Other|Outside", case=False, na=False)]
    states["geometry"] = states.geometry.simplify(0.03, preserve_topology=True)
    riv = gpd.read_file(
        _find_first(cfg.FIGURES_DATA_DIR / "hydrorivers", "*.shp"),
        bbox=tuple(mdb.total_bounds),
    ).to_crs(4326)
    riv_major = gpd.clip(riv[riv["DIS_AV_CMS"] >= 35.0], mdb)

    ds = xr.open_dataset(cfg.RESULTS_DIR / "projected_spatial_period_maps.nc")
    iwu_3d = ds["ens_mean_iwu_gl"].values        # (3, 4, H, W)
    delta_3d = ds["ens_delta_iwu_gl"].values     # (3, 4, H, W)
    agree_3d = ds["gcm_sign_agreement"].values   # (3, 4, H, W)
    ia_2d = ds["irrigated_area_24yr_km2"].values
    lats = ds["lat"].values
    lons = ds["lon"].values
    ds.close()

    irr_mask = ia_2d > 0
    extent = (lons.min() - 0.125, lons.max() + 0.125, lats.min() - 0.125, lats.max() + 0.125)

    # Robust color limits (98th percentile for crisp detail + extend='max'/'both' arrows)
    abs_vmax = float(np.nanpercentile(iwu_3d[0][:, irr_mask], 98))
    abs_vmax = max(20.0, np.ceil(abs_vmax / 10.0) * 10.0)
    del_lim = float(np.nanpercentile(np.abs(delta_3d[1:][:, :, irr_mask]), 97))
    del_lim = max(2.0, np.ceil(del_lim))

    cmap_abs = plt.get_cmap("YlGnBu").copy()
    cmap_abs.set_bad(color=ps.NON_IRR_BG, alpha=0.0)
    cmap_div = plt.get_cmap("RdBu_r").copy()
    cmap_div.set_bad(color=ps.NON_IRR_BG, alpha=0.0)
    norm_div = TwoSlopeNorm(vmin=-del_lim, vcenter=0.0, vmax=del_lim)

    fig, axes = plt.subplots(4, 3, figsize=(ps.COL_DOUBLE_W, 214.0 * ps.MM))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.955, bottom=0.112, hspace=0.07, wspace=0.06)

    col_titles = [
        "Early mean IWU (2025-2050)",
        "Middle change (2051-2075 vs. Early)",
        "Late change (2076-2100 vs. Early)",
    ]
    w, s, e, n = MAP_BOUNDS
    im_abs = None
    im_div = None

    for si, ssp in enumerate(cfg.ACTIVE_SSPS):
        for ci in range(3):
            ax = axes[si, ci]
            ax.set_facecolor("white")
            mdb.plot(ax=ax, facecolor=ps.NON_IRR_BG, edgecolor="none", zorder=1)
            states.boundary.plot(ax=ax, color="#b8b8b8", lw=0.32, ls="--", zorder=2)
            riv_major.plot(ax=ax, color=ps.RIVER_BLUE, lw=0.35, alpha=0.45, zorder=3)

            if ci == 0:
                arr = np.where(irr_mask, iwu_3d[0, si], np.nan)
                im_abs = ax.imshow(arr, extent=extent, origin="upper", cmap=cmap_abs, vmin=0.0, vmax=abs_vmax, aspect="auto", interpolation="nearest", zorder=4)
            else:
                pi = ci  # 1=Middle, 2=Late
                arr = np.where(irr_mask, delta_3d[pi, si], np.nan)
                im_div = ax.imshow(arr, extent=extent, origin="upper", cmap=cmap_div, norm=norm_div, aspect="auto", interpolation="nearest", zorder=4)
                # Stipple irrigated cells with weak inter-GCM sign agreement (<6 of 8 GCMs)
                low_agree = irr_mask & (agree_3d[pi, si] < 6)
                ps.add_stippling(ax, lons, lats, low_agree, size=1.8, color="#111111", alpha=0.72, zorder=5)

            mdb.boundary.plot(ax=ax, color=ps.SCI_INK, lw=0.65, zorder=6)
            ax.set_xlim(w, e)
            ax.set_ylim(s, n)
            ps.format_lon_lat_ticks(
                ax,
                lons=(140, 145, 150),
                lats=(-36, -32, -28),
                show_x=(si == 3),
                show_y=(ci == 0),
            )
            if si == 0:
                ax.set_title(col_titles[ci], fontsize=7.3, fontweight="bold", pad=4)
            if ci == 0:
                ax.text(
                    -0.21, 0.5, ssp, transform=ax.transAxes,
                    ha="center", va="center", rotation=90,
                    fontsize=7.5, fontweight="bold", color=ps.SSP_COLORS[ssp],
                )
            letter = chr(ord("a") + si * 3 + ci)
            ps.add_panel_label(ax, letter, x=0.03, y=0.96, fontsize=7.5, halo=True)

    # Scalebar & north arrow on bottom-left panel
    ps.add_geodesic_scalebar(axes[3, 0], lon0=138.85, lat0=-29.85, length_km=300, fontsize=5.2, lw=0.9)
    ps.add_north_arrow(axes[3, 0], x_frac=0.91, y_frac=0.10, size_frac=0.09, fontsize=6.2)

    # Regional callout on panel (e) highlighting the northern summer-rainfall low-agreement zone referenced in Section 3.3
    axes[1, 1].annotate(
        "Northern\nsummer-rainfall\nzone",
        xy=(148.35, -30.25),
        xytext=(141.35, -28.80),
        ha="center",
        va="center",
        fontsize=4.65,
        fontweight="bold",
        color="#262626",
        linespacing=1.05,
        path_effects=ps.TEXT_HALO,
        arrowprops=dict(arrowstyle="-", color="#444444", lw=0.55, shrinkA=1, shrinkB=2),
        zorder=8,
    )

    # Two clean bottom colorbars (Col 1 absolute; Cols 2-3 diverging change)
    cax1 = fig.add_axes([0.085, 0.056, 0.270, 0.013])
    cb1 = fig.colorbar(im_abs, cax=cax1, orientation="horizontal", extend="max")
    cb1.set_label("Mean seasonal IWU (GL per 0.25° cell)", fontsize=6.8)
    cb1.ax.tick_params(labelsize=6.2)

    cax2 = fig.add_axes([0.435, 0.056, 0.515, 0.013])
    cb2 = fig.colorbar(im_div, cax=cax2, orientation="horizontal", extend="both")
    cb2.set_label("Projected IWU change vs. 2025-2050 (GL per 0.25° cell; stippling: < 6 of 8 GCMs agree on sign)", fontsize=6.8)
    cb2.ax.tick_params(labelsize=6.2)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


if __name__ == "__main__":
    build_fig9_spatial()
