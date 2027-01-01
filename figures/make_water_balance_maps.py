"""Historical 0.05-deg water-balance primary dataset maps (Fig. 6) and
6-method effective precipitation spatial comparison (Fig. S5).

Single-source-of-truth design: reads directly from
`data/processed/historical_monthly_0p05deg_2001_2024.nc`,
`data/processed/historical_otter_0p05deg_2001_2024.nc`,
`data/processed/irrigated_area_0p05deg_annual.nc`, and
`results/historical_seasonal_table_s1.csv`.

Exports Arial-only Type 42 vector PDFs and 600 DPI PNGs with HydroRIVERS v1.0,
ABS state borders, geodesic uptick scalebar, and north arrow.
"""

from __future__ import annotations

from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

from src import climate_math as cm
from src import config as cfg
from src import plot_style as ps

MAP_BOUNDS = (138.5, -37.75, 152.5, -24.5)


def _find_first(folder: Path, pattern: str) -> Path:
    hits = sorted(folder.rglob(pattern))
    if not hits:
        raise FileNotFoundError(f"Missing {pattern} under {folder}")
    return hits[0]


def _load_basemaps():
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
    return mdb, states, riv_major


def _compute_24yr_005_surfaces():
    """Compute 24-season (2001-2024) active-area-weighted cell means on the 0.05-deg grid."""
    with xr.open_dataset(cfg.PROCESSED_DIR / "historical_monthly_0p05deg_2001_2024.nc") as ds_m, \
         xr.open_dataset(cfg.PROCESSED_DIR / "historical_otter_0p05deg_2001_2024.nc") as ds_o, \
         xr.open_dataset(cfg.PROCESSED_DIR / "irrigated_area_0p05deg_annual.nc") as ds_a:
        times = pd.to_datetime(ds_m["time"].values)
        rain_m = ds_m["rain_silo_mm"].values.astype(np.float64)
        eta_m = ds_m["eta_cmrset_mm"].values.astype(np.float64)
        awc_hwsd = ds_m["awc_vol_frac"].values.astype(np.float64)
        lats = ds_m["lat"].values.astype(np.float64)
        lons = ds_m["lon"].values.astype(np.float64)
        ot_peff = ds_o["otter_peff_mm"].values.astype(np.float64)
        ot_iwr = ds_o["otter_iwr_mm"].values.astype(np.float64)
        area_3d = ds_a["irrigated_area_km2"].values.astype(np.float64)
        mean_a = ds_a["mean_irrigated_area_km2"].values.astype(np.float64)
        seasons = ds_a["season"].values.astype(int)

    n_s, h, w = area_3d.shape
    eta_s = np.zeros((n_s, h, w), dtype=np.float64)
    pe_cw = np.zeros((n_s, h, w), dtype=np.float64)
    pe_f70 = np.zeros((n_s, h, w), dtype=np.float64)
    pe_aglw = np.zeros((n_s, h, w), dtype=np.float64)
    pe_scs76 = np.zeros((n_s, h, w), dtype=np.float64)
    pe_scshw = np.zeros((n_s, h, w), dtype=np.float64)

    for si, s_yr in enumerate(seasons):
        for cy, mo in cfg.season_months(int(s_yr)):
            ti = int(np.where((times.year == cy) & (times.month == mo))[0][0])
            p = np.where(np.isfinite(rain_m[ti]), rain_m[ti], 0.0)
            e = np.where(np.isfinite(eta_m[ti]), eta_m[ti], 0.0)
            eta_s[si] += e
            pe_cw[si] += cm.peff_cropwat(p)
            pe_f70[si] += cm.peff_fixed_70(p, 0.70)
            pe_aglw[si] += cm.peff_fao_aglw(p)
            pe_scs76[si] += cm.peff_usda_scs_tr21(p, e, storage_mm=76.2)
            pe_scshw[si] += cm.peff_usda_scs_awc(p, e, awc_hwsd)

    w_sum = area_3d.sum(axis=0)
    irr = mean_a > 0

    def _cell_mean_and_season_mean(arr3d: np.ndarray):
        cell_mu = np.where(
            w_sum > 0,
            np.sum(np.where(np.isfinite(arr3d), arr3d, 0.0) * area_3d, axis=0) / np.where(w_sum > 0, w_sum, 1.0),
            np.nan,
        )
        # Unweighted mean of 24 annual irrigated-area-weighted MDB depths (exact Table S1 convention)
        ann_depths = [
            float(np.nansum(arr3d[i] * area_3d[i]) / np.nansum(area_3d[i]))
            for i in range(n_s)
        ]
        return np.where(irr, cell_mu, np.nan), float(np.mean(ann_depths))

    surfaces = {
        "eta": _cell_mean_and_season_mean(eta_s),
        "otter_peff": _cell_mean_and_season_mean(ot_peff),
        "otter_iwr": _cell_mean_and_season_mean(ot_iwr),
        "cropwat_peff": _cell_mean_and_season_mean(pe_cw),
        "fixed70_peff": _cell_mean_and_season_mean(pe_f70),
        "aglw_peff": _cell_mean_and_season_mean(pe_aglw),
        "scs76_peff": _cell_mean_and_season_mean(pe_scs76),
        "scshwsd_peff": _cell_mean_and_season_mean(pe_scshw),
    }

    # Single-source-of-truth assertion against Table S1
    s1 = pd.read_csv(cfg.RESULTS_DIR / "historical_seasonal_table_s1.csv")
    assert np.isclose(surfaces["eta"][1], float(s1["eta_mm"].mean()), atol=0.5)
    assert np.isclose(surfaces["otter_peff"][1], float(s1["otter_peff_mm"].mean()), atol=0.5)
    assert np.isclose(surfaces["otter_iwr"][1], float(s1["otter_iwr_mm"].mean()), atol=0.5)

    # Save 24-season 0.05-deg mean summary for single-source-of-truth captions & prose
    peff_summary_rows = [
        ("OTTER (daily 2-layer, SLGA)", surfaces["otter_peff"][1]),
        ("FAO CROPWAT", surfaces["cropwat_peff"][1]),
        ("Fixed 70%", surfaces["fixed70_peff"][1]),
        ("FAO/AGLW", surfaces["aglw_peff"][1]),
        ("USDA-SCS (76.2 mm)", surfaces["scs76_peff"][1]),
        ("USDA-SCS (FAO HWSD v2 AWC)", surfaces["scshwsd_peff"][1]),
    ]
    ot_ref = surfaces["otter_peff"][1]
    pd.DataFrame(
        [
            {
                "method": name,
                "mean_24yr_peff_mm": round(val, 2),
                "diff_vs_otter_mm": round(val - ot_ref, 2),
                "diff_vs_otter_pct": round(100.0 * (val - ot_ref) / ot_ref, 2),
            }
            for name, val in peff_summary_rows
        ]
    ).to_csv(cfg.RESULTS_DIR / "historical_peff_methods_24yr_means.csv", index=False)

    extent = (lons.min() - 0.025, lons.max() + 0.025, lats.min() - 0.025, lats.max() + 0.025)
    return surfaces, extent


def _draw_mdb_panel(ax, arr, extent, mdb, states, riv_major, cmap, vmin, vmax, *, show_x=True, show_y=True):
    w, s, e, n = MAP_BOUNDS
    ax.set_facecolor("white")
    mdb.plot(ax=ax, facecolor=ps.NON_IRR_BG, edgecolor="none", zorder=1)
    states.boundary.plot(ax=ax, color="#b8b8b8", lw=0.35, ls="--", zorder=2)
    riv_major.plot(ax=ax, color=ps.RIVER_BLUE, lw=0.38, alpha=0.45, zorder=3)
    cm_obj = plt.get_cmap(cmap).copy()
    cm_obj.set_bad(alpha=0.0)
    im = ax.imshow(
        arr,
        extent=extent,
        origin="upper",
        cmap=cm_obj,
        vmin=vmin,
        vmax=vmax,
        aspect="auto",
        interpolation="nearest",
        zorder=4,
    )
    mdb.boundary.plot(ax=ax, color=ps.SCI_INK, lw=0.72, zorder=5)
    ax.set_xlim(w, e)
    ax.set_ylim(s, n)
    ps.format_lon_lat_ticks(
        ax,
        lons=(140, 145, 150),
        lats=(-36, -32, -28),
        show_x=show_x,
        show_y=show_y,
    )
    return im


def build_fig6_primary_maps(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig6_historical_water_balance_maps"):
    """Figure 6 (Main): 3-panel 0.05-deg historical primary datasets (ETa, OTTER Peff, IWU)."""
    ps.apply_pub_style(font_size=7.4)
    mdb, states, riv_major = _load_basemaps()
    surfaces, extent = _compute_24yr_005_surfaces()

    fig, axes = plt.subplots(1, 3, figsize=(ps.COL_DOUBLE_W, 88.0 * ps.MM))
    fig.subplots_adjust(left=0.068, right=0.988, top=0.975, bottom=0.238, wspace=0.075)

    panel_specs = [
        ("a", surfaces["eta"], "YlGn", 450.0, 950.0, [500, 650, 800, 950], r"Actual $\mathrm{ET}_{a}$ (mm)"),
        ("b", surfaces["otter_peff"], "BuPu", 120.0, 500.0, [150, 250, 350, 450], r"OTTER $P_{\mathrm{eff}}$ (mm)"),
        ("c", surfaces["otter_iwr"], "YlGnBu", 120.0, 620.0, [150, 300, 450, 600], "Irrigation water use (IWU; mm)"),
    ]

    for idx, (ax, (letter, (arr, bmean), cmap, vmin, vmax, ticks, cb_lbl)) in enumerate(zip(axes, panel_specs)):
        im = _draw_mdb_panel(
            ax, arr, extent, mdb, states, riv_major, cmap, vmin, vmax,
            show_x=True, show_y=(idx == 0),
        )
        ps.add_panel_label(ax, letter, x=0.03, y=0.96, fontsize=8.5, halo=True)
        # Clean basin-mean readout in empty NW corner outside basin polygon
        ax.text(
            0.03, 0.855, f"Mean: {bmean:.0f} mm",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.0,
            color=ps.SCI_INK,
            bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.45, alpha=0.92, pad=1.8),
            zorder=7,
        )
        if idx == 0:
            ps.add_geodesic_scalebar(ax, lon0=138.85, lat0=-30.15, length_km=300.0, fontsize=5.4, lw=0.95)
            ps.add_north_arrow(ax, x_frac=0.91, y_frac=0.11, size_frac=0.085, fontsize=6.2)

        # Panel-specific regional callouts matching Results Section 3.1 text directly
        panel_callouts = {
            0: [
                ((151.35, -27.70), (150.05, -25.15), "Darling\nDowns"),
                ((145.40, -35.10), (143.65, -32.90), "Murray-\nMurrumbidgee"),
            ],
            1: [
                ((150.35, -31.20), (151.15, -34.25), "Eastern\nuplands"),
                ((142.15, -34.20), (142.75, -32.75), "Sunraysia"),
                ((140.20, -34.35), (141.15, -36.85), "Lower\nMurray"),
            ],
            2: [
                ((148.65, -29.65), (145.85, -27.95), "Western\nnorthern\nvalleys"),
                ((145.80, -34.55), (145.95, -32.65), "Murrumbidgee"),
                ((142.15, -34.20), (142.20, -32.85), "Sunraysia"),
                ((140.20, -34.35), (141.15, -36.85), "Lower\nMurray"),
            ],
        }
        for (tx, ty), (lx, ly), lbl in panel_callouts.get(idx, []):
            ax.annotate(
                lbl,
                xy=(tx, ty),
                xytext=(lx, ly),
                ha="center",
                va="center",
                fontsize=5.05,
                fontweight="bold",
                color="#262626",
                linespacing=1.05,
                path_effects=ps.TEXT_HALO,
                arrowprops=dict(arrowstyle="-", color="#444444", lw=0.60, shrinkA=1, shrinkB=2),
                zorder=8,
            )

        # Individual crisp horizontal colorbar aligned to each panel
        pos = ax.get_position()
        cax = fig.add_axes([pos.x0 + 0.008, 0.108, pos.width - 0.016, 0.024])
        cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both")
        cb.set_ticks(ticks)
        cb.ax.tick_params(labelsize=6.4, length=2.2, pad=1.8)
        cb.set_label(cb_lbl, fontsize=7.0, labelpad=2.5)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name} (fonts={ps.audit_pdf_fonts(pdf_p)})", flush=True)


def build_fig_s5_peff_comparison_maps(out_dir=cfg.FIGURES_OUT_DIR, stem="FigS5_peff_method_maps"):
    """Figure S5 (SI): 2x3 spatial comparison of all 6 gridded 0.05-deg Peff methods."""
    ps.apply_pub_style(font_size=7.3)
    mdb, states, riv_major = _load_basemaps()
    surfaces, extent = _compute_24yr_005_surfaces()
    ot_mean = surfaces["otter_peff"][1]

    fig, axes = plt.subplots(2, 3, figsize=(ps.COL_DOUBLE_W, 152.0 * ps.MM))
    fig.subplots_adjust(left=0.068, right=0.988, top=0.982, bottom=0.148, hspace=0.075, wspace=0.065)

    specs = [
        ("a", "OTTER (daily 2-layer)", surfaces["otter_peff"]),
        ("b", "FAO CROPWAT", surfaces["cropwat_peff"]),
        ("c", "Fixed 70%", surfaces["fixed70_peff"]),
        ("d", "FAO/AGLW", surfaces["aglw_peff"]),
        ("e", "USDA-SCS (76.2 mm)", surfaces["scs76_peff"]),
        ("f", "USDA-SCS (HWSD v2)", surfaces["scshwsd_peff"]),
    ]

    im_ref = None
    for idx, (ax, (letter, label, (arr, bmean))) in enumerate(zip(axes.flat, specs)):
        row, col = divmod(idx, 3)
        im_ref = _draw_mdb_panel(
            ax, arr, extent, mdb, states, riv_major, "BuPu", 50.0, 500.0,
            show_x=(row == 1), show_y=(col == 0),
        )
        ps.add_panel_label(ax, letter, x=0.03, y=0.96, fontsize=8.3, halo=True)
        delta_i = int(round(bmean - ot_mean))
        delta_txt = " (ref.)" if idx == 0 else f" ({delta_i:+d} mm)".replace("-", "\u2212")
        ax.text(
            0.03, 0.862, f"{label}\n{int(round(bmean))} mm{delta_txt}",
            transform=ax.transAxes, ha="left", va="top", fontsize=5.35,
            color=ps.SCI_INK, linespacing=1.22,
            bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.42, alpha=0.94, pad=1.6),
            zorder=7,
        )
        if idx == 3:
            ps.add_geodesic_scalebar(ax, lon0=138.85, lat0=-30.15, length_km=300.0, fontsize=5.4, lw=0.95)
            ps.add_north_arrow(ax, x_frac=0.91, y_frac=0.11, size_frac=0.085, fontsize=6.2)

        # Panel-specific regional callouts matching Section 3.1 and Fig. S5 caption
        s5_callouts = {
            1: [
                ((150.25, -31.30), (151.15, -34.25), "Humid\nuplands"),
            ],
            3: [
                ((148.85, -29.65), (146.65, -27.85), "Northern\nplains"),
                ((145.45, -35.15), (143.35, -32.80), "Riverina"),
            ],
        }
        for (tx, ty), (lx, ly), clbl in s5_callouts.get(idx, []):
            ax.annotate(
                clbl,
                xy=(tx, ty),
                xytext=(lx, ly),
                ha="center",
                va="center",
                fontsize=5.05,
                fontweight="bold",
                color="#262626",
                linespacing=1.05,
                path_effects=ps.TEXT_HALO,
                arrowprops=dict(arrowstyle="-", color="#444444", lw=0.60, shrinkA=1, shrinkB=2),
                zorder=8,
            )

    cax = fig.add_axes([0.22, 0.068, 0.58, 0.016])
    cb = fig.colorbar(im_ref, cax=cax, orientation="horizontal", extend="both")
    cb.set_ticks([50, 125, 200, 275, 350, 425, 500])
    cb.ax.tick_params(labelsize=6.8, length=2.4, pad=2.0)
    cb.set_label(r"24-season mean effective precipitation, $P_{\mathrm{eff}}$ (mm season$^{-1}$)", fontsize=7.4, labelpad=2.5)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name} (fonts={ps.audit_pdf_fonts(pdf_p)})", flush=True)


def build_all() -> None:
    build_fig6_primary_maps()
    build_fig_s5_peff_comparison_maps()


if __name__ == "__main__":
    build_all()
