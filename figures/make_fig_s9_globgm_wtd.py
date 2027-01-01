"""Supplementary Figure S9: 1 km GLOBGM historical and projected water table depth (WTD)
and shallow groundwater subsidy zones across the Murray-Darling Basin.

Single-source-of-truth design: reads from `data/processed/mdb_globgm_wtd_1km.nc`
(clipped from GLOBGM_CMIP6 v1.1 30 arc-second ensemble averages; van Jaarsveld et al., 2026;
https://doi.org/10.5194/esd-17-1201-2026; Yoda DOI 10.24416/UU01-SLRFI7) and
`results/globgm_wtd_mdb_summary.csv`.

Exports Arial-only Type 42 vector PDF and 600 DPI PNG with HydroRIVERS v1.0,
ABS state borders, geodesic uptick scalebar, and north arrow.
"""

from __future__ import annotations

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from rasterio.features import geometry_mask
from rasterio.transform import from_bounds
import xarray as xr

from src import config as cfg
from src import plot_style as ps

MAP_BOUNDS = (138.5, -37.75, 152.5, -24.5)


def prepare_mdb_globgm_subset() -> tuple[xr.Dataset, pd.DataFrame]:
    """Clip raw global GLOBGM WTD NetCDFs in `data/raw/globgm_wtd/` to MDB if needed."""
    out_nc = cfg.PROCESSED_DIR / "mdb_globgm_wtd_1km.nc"
    out_csv = cfg.RESULTS_DIR / "globgm_wtd_mdb_summary.csv"
    if out_nc.exists() and out_csv.exists():
        return xr.open_dataset(out_nc), pd.read_csv(out_csv)

    wtd_dir = cfg.RAW_DIR / "globgm_wtd"
    nc_files = sorted(wtd_dir.glob("*.nc")) if wtd_dir.exists() else []
    if not nc_files:
        raise FileNotFoundError(
            f"Missing clipped {out_nc} and raw GLOBGM files under {wtd_dir}. "
            "Download ensemble_average NetCDFs from https://vanjaarsveldbarry.github.io/globgm_cmip6/data_catalogue/data_catalogue.html"
        )

    scen_map = {}
    for p in nc_files:
        n = p.name.lower()
        for key in ("historical", "ssp126", "ssp370", "ssp585"):
            if key in n:
                scen_map[key] = p

    data_vars = {}
    lats = lons = None
    for key in ("historical", "ssp126", "ssp370", "ssp585"):
        if key not in scen_map:
            continue
        with xr.open_dataset(scen_map[key]) as ds:
            sub = ds.sel(latitude=slice(-24.0, -38.0), longitude=slice(138.0, 153.0)).load()
            l1 = sub["l1_wtd"].values.astype(np.float32)
            l2 = sub["l2_wtd"].values.astype(np.float32)
            if lats is None:
                lats = sub["latitude"].values.astype(np.float64)
                lons = sub["longitude"].values.astype(np.float64)
            wtd_top = np.where(np.isfinite(l1), l1, l2).astype(np.float32)
            data_vars[f"wtd_{key}_m"] = (("lat", "lon"), wtd_top)
            if key == "historical":
                data_vars["confined_mask"] = (("lat", "lon"), np.isfinite(l1).astype(np.uint8))

    dlat = abs(float(lats[1] - lats[0]))
    dlon = abs(float(lons[1] - lons[0]))
    tf = from_bounds(lons.min() - dlon / 2, lats.min() - dlat / 2, lons.max() + dlon / 2, lats.max() + dlat / 2, len(lons), len(lats))
    mdb = gpd.read_file(cfg.MDB_BOUNDARY_SHP).to_crs(4326)
    in_mdb = ~geometry_mask(mdb.geometry, out_shape=(len(lats), len(lons)), transform=tf, invert=False)
    data_vars["mdb_mask"] = (("lat", "lon"), in_mdb.astype(np.uint8))

    with xr.open_dataset(cfg.PROCESSED_DIR / "irrigated_area_0p05deg_annual.nc") as ds_a, \
         xr.open_dataset(cfg.PROCESSED_DIR / "otter_soil_crop_params_0p05deg.nc") as ds_o:
        ia05 = ds_a["mean_irrigated_area_km2"].values.astype(np.float32)
        rz05 = (ds_o["rz_cm"].values / 100.0).astype(np.float32)
        lats05 = ds_a["lat"].values
        lons05 = ds_a["lon"].values

    ri = np.round((lats05[0] - lats) / 0.05).astype(int)
    ci = np.round((lons - lons05[0]) / 0.05).astype(int)
    vrc = (ri[:, None] >= 0) & (ri[:, None] < len(lats05)) & (ci[None, :] >= 0) & (ci[None, :] < len(lons05))
    ia1 = np.zeros((len(lats), len(lons)), dtype=np.float32)
    rz1 = np.full((len(lats), len(lons)), np.nan, dtype=np.float32)
    rr, cc = np.nonzero(vrc)
    ia1[rr, cc] = ia05[ri[rr], ci[cc]]
    rz1[rr, cc] = rz05[ri[rr], ci[cc]]

    data_vars["ia_0p05deg_km2"] = (("lat", "lon"), ia1)
    data_vars["crop_rz_m"] = (("lat", "lon"), rz1)

    ds_out = xr.Dataset(
        data_vars,
        coords={"lat": lats, "lon": lons},
        attrs={
            "source": "GLOBGM_CMIP6 v1.1 ensemble average 30 arc-second (~1 km) water table depth (van Jaarsveld et al., 2026; https://doi.org/10.5194/esd-17-1201-2026; Yoda DOI 10.24416/UU01-SLRFI7)",
            "layer_rule": "Uppermost water table depth: l1_wtd where confining layer exists, l2_wtd where unconfined",
            "crs": "EPSG:4326",
            "units": "m below land surface (positive downward)",
        },
    )
    ds_out.to_netcdf(out_nc, encoding={v: {"zlib": True, "complevel": 4} for v in ds_out.data_vars})

    hist_wtd = data_vars["wtd_historical_m"][1]
    rows = []
    for key in ("historical", "ssp126", "ssp370", "ssp585"):
        if f"wtd_{key}_m" not in data_vars:
            continue
        arr = data_vars[f"wtd_{key}_m"][1]
        for dom_name, mask, weights in (
            ("Whole MDB", in_mdb, None),
            ("MDB Irrigated (area-weighted)", in_mdb & (ia1 > 0), ia1),
        ):
            m = mask & np.isfinite(arr)
            v = arr[m].astype(np.float64)
            w = np.ones_like(v) if weights is None else weights[m].astype(np.float64)
            w /= w.sum()
            order = np.argsort(v)
            w_med = float(v[order][np.searchsorted(np.cumsum(w[order]), 0.5)])
            rz_m = rz1[m]
            fin_rz = np.isfinite(rz_m)
            row = {
                "scenario": key,
                "domain": dom_name,
                "n_cells": int(v.size),
                "median_wtd_m": round(w_med, 2),
                "mean_wtd_m": round(float(np.sum(v * w)), 2),
                "pct_le_2m": round(100.0 * w[v <= 2.0].sum(), 2),
                "pct_le_4m": round(100.0 * w[v <= 4.0].sum(), 2),
                "pct_le_5m": round(100.0 * w[v <= 5.0].sum(), 2),
                "pct_le_10m": round(100.0 * w[v <= 10.0].sum(), 2),
                "pct_le_rz": round(100.0 * w[fin_rz & (v <= rz_m)].sum(), 2) if fin_rz.any() else np.nan,
                "pct_le_rz_plus_1m": round(100.0 * w[fin_rz & (v <= rz_m + 1.0)].sum(), 2) if fin_rz.any() else np.nan,
                "pct_le_rz_plus_2m": round(100.0 * w[fin_rz & (v <= rz_m + 2.0)].sum(), 2) if fin_rz.any() else np.nan,
            }
            if key != "historical":
                dh = (arr[m] - hist_wtd[m]).astype(np.float64)
                fin_d = np.isfinite(dh)
                wd = w[fin_d]; wd /= wd.sum()
                dv = dh[fin_d]
                od = np.argsort(dv)
                row["delta_median_m"] = round(float(dv[od][np.searchsorted(np.cumsum(wd[od]), 0.5)]), 3)
                row["delta_mean_m"] = round(float(np.sum(dv * wd)), 3)
                row["pct_deepening_gt_0p5m"] = round(100.0 * wd[dv > 0.5].sum(), 2)
                row["pct_deepening_gt_1m"] = round(100.0 * wd[dv > 1.0].sum(), 2)
                row["pct_shallowing_gt_0p5m"] = round(100.0 * wd[dv < -0.5].sum(), 2)
                row["pct_deepening_any"] = round(100.0 * wd[dv > 0.0].sum(), 2)
            else:
                for k0 in ("delta_median_m", "delta_mean_m", "pct_deepening_gt_0p5m", "pct_deepening_gt_1m", "pct_shallowing_gt_0p5m", "pct_deepening_any"):
                    row[k0] = 0.0
            rows.append(row)
    df_sum = pd.DataFrame(rows)
    df_sum.to_csv(out_csv, index=False)
    return xr.open_dataset(out_nc), df_sum


def _load_mdb_context():
    mdb = gpd.read_file(cfg.MDB_BOUNDARY_SHP).to_crs(4326)
    st_hits = sorted((cfg.FIGURES_DATA_DIR / "abs_states").rglob("*.shp"))
    states = gpd.read_file(st_hits[0]).to_crs(4326)
    if "STE_NAME21" in states.columns:
        states = states[~states["STE_NAME21"].str.contains("Other|Outside", case=False, na=False)]
    states["geometry"] = states.geometry.simplify(0.03, preserve_topology=True)
    riv_hits = sorted((cfg.FIGURES_DATA_DIR / "hydrorivers").rglob("*.shp"))
    riv = gpd.read_file(riv_hits[0], bbox=tuple(mdb.total_bounds)).to_crs(4326)
    riv_major = gpd.clip(riv[riv["DIS_AV_CMS"] >= 35.0], mdb)
    return mdb, states, riv_major


def build_fig_s9_globgm_wtd(out_dir=cfg.FIGURES_OUT_DIR, stem="FigS9_globgm_shallow_wtd") -> None:
    """Figure S9: 6-panel 1 km GLOBGM WTD, crop-rooting shallow subsidy zones, and CMIP6 WTD changes."""
    ps.apply_pub_style(font_size=7.2)
    ds, df_sum = prepare_mdb_globgm_subset()
    mdb, states, riv_major = _load_mdb_context()

    with ds:
        lats = ds["lat"].values
        lons = ds["lon"].values
        in_mdb = ds["mdb_mask"].values.astype(bool)
        ia = ds["ia_0p05deg_km2"].values
        rz = ds["crop_rz_m"].values
        w_hist = ds["wtd_historical_m"].values
        w_126 = ds["wtd_ssp126_m"].values
        w_370 = ds["wtd_ssp370_m"].values
        w_585 = ds["wtd_ssp585_m"].values

    # Downsample 2x (from 1680x1800 to 840x900, ~2 km display pixels) for crisp anti-aliased PDF embedding while preserving river-corridor detail
    sl = slice(None, None, 2)
    dlat = abs(float(lats[1] - lats[0]))
    dlon = abs(float(lons[1] - lons[0]))
    extent = (lons.min() - dlon / 2, lons.max() + dlon / 2, lats.min() - dlat / 2, lats.max() + dlat / 2)
    w_lim, s_lim, e_lim, n_lim = MAP_BOUNDS

    hist_mdb = np.where(in_mdb, w_hist, np.nan)[sl, sl]
    irr_mask = in_mdb & (ia > 0) & np.isfinite(w_hist) & np.isfinite(rz)

    # Categorical shallow groundwater subsidy zonation over irrigated footprint relative to crop rooting depth rz (0.75-1.70 m)
    # 0 = WTD <= rz (direct root-zone intersection)
    # 1 = rz < WTD <= rz + 2 m (active capillary-rise subsidy zone for cotton/orchards/crops)
    # 2 = rz + 2 m < WTD <= 5 m (deep-rooted lucerne/alfalfa & alluvial corridor zone)
    # 3 = WTD > 5 m (decoupled from crop root zones)
    zone_arr = np.full(w_hist.shape, np.nan, dtype=np.float32)
    zone_arr[irr_mask & (w_hist <= rz)] = 0.0
    zone_arr[irr_mask & (w_hist > rz) & (w_hist <= rz + 2.0)] = 1.0
    zone_arr[irr_mask & (w_hist > rz + 2.0) & (w_hist <= 5.0)] = 2.0
    zone_arr[irr_mask & (w_hist > 5.0)] = 3.0
    zone_disp = zone_arr[sl, sl]

    # Projected WTD changes (positive = water-table deepening / decline; negative = shallowing / rise)
    d126 = np.where(in_mdb, w_126 - w_hist, np.nan)[sl, sl]
    d370 = np.where(in_mdb, w_370 - w_hist, np.nan)[sl, sl]
    d585 = np.where(in_mdb, w_585 - w_hist, np.nan)[sl, sl]

    # Weighted CDFs for Panel (c) using exact full-resolution 1 km arrays
    grid_x = np.linspace(0.0, 15.0, 301)

    def _weighted_cdf(vals, mask, weights=None):
        m = mask & np.isfinite(vals)
        v = vals[m].astype(np.float64)
        w = np.ones_like(v) if weights is None else weights[m].astype(np.float64)
        w /= w.sum()
        idx = np.argsort(v)
        vs = v[idx]
        cs = np.cumsum(w[idx]) * 100.0
        pos = np.searchsorted(vs, grid_x, side="right") - 1
        return np.where(pos >= 0, cs[np.clip(pos, 0, len(cs) - 1)], 0.0)

    cdf_mdb_h = _weighted_cdf(w_hist, in_mdb)
    cdf_irr_h = _weighted_cdf(w_hist, in_mdb & (ia > 0), ia)
    cdf_irr_585 = _weighted_cdf(w_585, in_mdb & (ia > 0), ia)

    s_irr = df_sum[df_sum["domain"] == "MDB Irrigated (area-weighted)"].set_index("scenario")
    s_mdb = df_sum[df_sum["domain"] == "Whole MDB"].set_index("scenario")

    fig = plt.figure(figsize=(ps.COL_DOUBLE_W, 158.0 * ps.MM))

    # Row 1: (a) Historical 1 km WTD map, (b) Irrigated shallow-subsidy zones, (c) WTD cumulative distribution
    ax_a = fig.add_axes([0.062, 0.605, 0.268, 0.355])
    ax_b = fig.add_axes([0.358, 0.605, 0.268, 0.355])
    ax_c = fig.add_axes([0.700, 0.620, 0.275, 0.330])

    # Row 2: (d) SSP1-2.6, (e) SSP3-7.0, (f) SSP5-8.5 WTD change maps (2015-2100 minus 1960-2014)
    ax_d = fig.add_axes([0.062, 0.148, 0.268, 0.335])
    ax_e = fig.add_axes([0.376, 0.148, 0.268, 0.335])
    ax_f = fig.add_axes([0.690, 0.148, 0.268, 0.335])

    def _base_map(ax, show_y=True, show_x=True):
        ax.set_facecolor("white")
        mdb.plot(ax=ax, facecolor=ps.NON_IRR_BG, edgecolor="none", zorder=1)
        states.boundary.plot(ax=ax, color="#a8a8a8", lw=0.30, ls="--", zorder=2)
        ax.set_xlim(w_lim, e_lim)
        ax.set_ylim(s_lim, n_lim)
        ps.format_lon_lat_ticks(ax, lons=(140, 145, 150), lats=(-36, -32, -28), show_x=show_x, show_y=show_y)

    # --- Panel (a): Historical 1 km GLOBGM WTD across MDB ---
    wtd_bounds = [0.0, 1.5, 3.0, 5.0, 10.0, 20.0, 50.0]
    wtd_cols = ["#08519c", "#2b8cbe", "#66c2a4", "#d9f0a3", "#fed98e", "#d98c45", "#8c510a"]
    cmap_wtd = ListedColormap(wtd_cols[:-1])
    cmap_wtd.set_over(wtd_cols[-1])
    cmap_wtd.set_bad(alpha=0.0)
    norm_wtd = BoundaryNorm(wtd_bounds, cmap_wtd.N)

    _base_map(ax_a, show_y=True, show_x=True)
    im_a = ax_a.imshow(hist_mdb, extent=extent, origin="upper", cmap=cmap_wtd, norm=norm_wtd, aspect="auto", interpolation="nearest", zorder=3)
    riv_major.plot(ax=ax_a, color="#08306b", lw=0.36, alpha=0.58, zorder=4)
    mdb.boundary.plot(ax=ax_a, color=ps.SCI_INK, lw=0.70, zorder=5)
    ax_a.text(
        0.03, 0.855, f"Basin median:\n{s_mdb.loc['historical', 'median_wtd_m']:.1f} m",
        transform=ax_a.transAxes, ha="left", va="top", fontsize=5.4, color=ps.SCI_INK,
        bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.4, alpha=0.92, pad=1.5), zorder=7,
    )
    ps.add_geodesic_scalebar(ax_a, lon0=138.85, lat0=-29.65, length_km=300.0, fontsize=4.9, lw=0.88)
    ps.add_north_arrow(ax_a, x_frac=0.90, y_frac=0.11, size_frac=0.085, fontsize=5.8)
    ps.add_panel_label(ax_a, "a", x=0.03, y=0.96, fontsize=8.4, halo=True)

    cax_a = fig.add_axes([0.066, 0.530, 0.260, 0.015])
    cb_a = fig.colorbar(im_a, cax=cax_a, orientation="horizontal", extend="max", ticks=wtd_bounds)
    cb_a.set_ticklabels(["0", "1.5", "3", "5", "10", "20", "50"])
    cb_a.ax.tick_params(labelsize=5.7, length=2.0, pad=1.5)
    cb_a.set_label("Historical WTD, 1960-2014 (m)", fontsize=6.3, labelpad=2.0)

    # --- Panel (b): Shallow groundwater subsidy classes over irrigated footprint ---
    z_cols = ["#005a7d", "#1b9e77", "#e6ab02", "#9e9e9e"]
    cmap_z = ListedColormap(z_cols)
    cmap_z.set_bad(alpha=0.0)
    norm_z = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap_z.N)

    _base_map(ax_b, show_y=False, show_x=True)
    riv_major.plot(ax=ax_b, color=ps.RIVER_BLUE, lw=0.38, alpha=0.48, zorder=3)
    ax_b.imshow(zone_disp, extent=extent, origin="upper", cmap=cmap_z, norm=norm_z, aspect="auto", interpolation="nearest", zorder=4)
    mdb.boundary.plot(ax=ax_b, color=ps.SCI_INK, lw=0.70, zorder=5)
    ax_b.text(
        0.03, 0.855, f"Irrigated median:\n{s_irr.loc['historical', 'median_wtd_m']:.2f} m",
        transform=ax_b.transAxes, ha="left", va="top", fontsize=5.4, color=ps.SCI_INK,
        bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.4, alpha=0.92, pad=1.5), zorder=7,
    )
    ps.add_panel_label(ax_b, "b", x=0.03, y=0.96, fontsize=8.4, halo=True)
    # Subtle river-corridor labels on panel (b) illustrating shallow water tables along major corridors
    for rx, ry, rlbl, rrot in (
        (144.35, -31.15, "Darling R.", 34),
        (145.20, -33.75, "Murrumbidgee R.", 12),
        (141.55, -33.72, "Murray R.", -12),
    ):
        ax_b.text(
            rx, ry, rlbl, fontsize=4.6, fontstyle="italic", color="#1b4f72",
            rotation=rrot, ha="center", va="center", path_effects=ps.TEXT_HALO, zorder=7,
        )

    p_rz = s_irr.loc["historical", "pct_le_rz"]
    p_cap = s_irr.loc["historical", "pct_le_rz_plus_2m"] - p_rz
    p_deep_luc = s_irr.loc["historical", "pct_le_5m"] - s_irr.loc["historical", "pct_le_rz_plus_2m"]
    p_gt5 = 100.0 - s_irr.loc["historical", "pct_le_5m"]
    leg_b = [
        Patch(facecolor=z_cols[0], label=rf"$\leq r_z$ ({p_rz:.1f}%)"),
        Patch(facecolor=z_cols[1], label=rf"$r_z$ to $r_z+2\,$m ({p_cap:.1f}%)"),
        Patch(facecolor=z_cols[2], label=rf"$r_z+2\,$m to 5 m ({p_deep_luc:.1f}%)"),
        Patch(facecolor=z_cols[3], label=f"> 5 m ({p_gt5:.1f}%)"),
    ]
    ax_b.legend(
        handles=leg_b, loc="upper center", bbox_to_anchor=(0.50, -0.145),
        ncol=2, frameon=False, fontsize=5.4, handlelength=0.95, columnspacing=0.65, handletextpad=0.35,
    )

    # --- Panel (c): Cumulative WTD distribution (Irrigated vs Whole MDB) ---
    ax_c.axvspan(0.0, 1.70, color="#005a7d", alpha=0.10, zorder=1)
    ax_c.axvspan(1.70, 3.70, color="#1b9e77", alpha=0.10, zorder=1)
    ax_c.axvline(1.70, color="#005a7d", lw=0.65, ls=":", zorder=2)
    ax_c.axvline(3.70, color="#1b9e77", lw=0.65, ls=":", zorder=2)
    ax_c.plot(grid_x, cdf_mdb_h, color="#666666", lw=1.30, ls="--", label="Whole MDB (1960-2014)", zorder=3)
    ax_c.plot(grid_x, cdf_irr_h, color=ps.SCI_BLUE, lw=1.65, label="Irrigated (1960-2014)", zorder=4)
    ax_c.plot(grid_x, cdf_irr_585, color=ps.SCI_ORANGE, lw=1.35, ls="-.", label="Irrigated (2015-2100, SSP5-8.5)", zorder=4)
    ax_c.text(0.85, 74.0, "Root\nzone", ha="center", va="top", fontsize=5.1, color="#005a7d", fontweight="bold")
    ax_c.annotate(
        "Capillary fringe\n(+2 m)",
        xy=(2.75, 86.0),
        xytext=(4.45, 95.5),
        ha="left",
        va="top",
        fontsize=5.2,
        color="#147a5c",
        fontweight="bold",
        arrowprops=dict(arrowstyle="-|>", color="#147a5c", lw=0.65, shrinkA=1, shrinkB=1),
    )
    ax_c.set_xlim(0.0, 15.0)
    ax_c.set_xticks([0, 2, 4, 6, 8, 10, 12, 15])
    ax_c.set_ylim(0, 102)
    ax_c.set_yticks([0, 20, 40, 60, 80, 100])
    ax_c.set_xlabel("Water table depth, WTD (m)", fontsize=6.6)
    ax_c.set_ylabel("Cumulative area share (%)", fontsize=6.6)
    ax_c.grid(True, axis="y", alpha=0.45)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#dddddd", fontsize=5.4, handlelength=1.8)
    ps.add_panel_label(ax_c, "c", x=0.03, y=0.985, fontsize=8.4)

    # --- Bottom Row: Projected WTD change maps (BrBG_r: teal = shallowing, brown = deepening; zero red) ---
    cmap_d = plt.get_cmap("BrBG_r").copy()
    cmap_d.set_bad(alpha=0.0)

    diff_specs = [
        (ax_d, d126, "d", "SSP1-2.6", s_irr.loc["ssp126"], True),
        (ax_e, d370, "e", "SSP3-7.0", s_irr.loc["ssp370"], False),
        (ax_f, d585, "f", "SSP5-8.5", s_irr.loc["ssp585"], False),
    ]
    im_ref = None
    for ax_p, d_arr, letter, ssp_lbl, row_i, sy in diff_specs:
        _base_map(ax_p, show_y=sy, show_x=True)
        im_ref = ax_p.imshow(d_arr, extent=extent, origin="upper", cmap=cmap_d, vmin=-3.0, vmax=3.0, aspect="auto", interpolation="nearest", zorder=3)
        riv_major.plot(ax=ax_p, color="#08306b", lw=0.34, alpha=0.50, zorder=4)
        mdb.boundary.plot(ax=ax_p, color=ps.SCI_INK, lw=0.70, zorder=5)
        ax_p.text(
            0.03, 0.855,
            f"{ssp_lbl}\nIrr.: {row_i['pct_deepening_any']:.0f}% deeper\n(mean {row_i['delta_mean_m']:+.2f} m)",
            transform=ax_p.transAxes, ha="left", va="top", fontsize=5.2, color=ps.SCI_INK,
            linespacing=1.18,
            bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.4, alpha=0.92, pad=1.5), zorder=7,
        )
        ps.add_panel_label(ax_p, letter, x=0.03, y=0.96, fontsize=8.4, halo=True)

    # Highlight southern alluvial drawdown hotspots on panel (f) (SSP5-8.5) matching Section 4.2 & Fig. S9 caption
    ax_f.annotate(
        "Southern alluvial\ndrawdown hotspots",
        xy=(146.55, -35.85),
        xytext=(144.35, -32.55),
        ha="center",
        va="center",
        fontsize=4.75,
        fontweight="bold",
        color="#262626",
        linespacing=1.05,
        path_effects=ps.TEXT_HALO,
        arrowprops=dict(arrowstyle="-", color="#333333", lw=0.58, shrinkA=1, shrinkB=2),
        zorder=8,
    )

    cax_d = fig.add_axes([0.24, 0.072, 0.54, 0.016])
    cb_d = fig.colorbar(im_ref, cax=cax_d, orientation="horizontal", extend="both")
    cb_d.set_ticks([-3, -2, -1, 0, 1, 2, 3])
    cb_d.set_ticklabels(["-3\n(shallower)", "-2", "-1", "0", "+1", "+2", "+3\n(deeper)"])
    cb_d.ax.tick_params(labelsize=6.1, length=2.2, pad=1.6)
    cb_d.set_label("Projected WTD change, 2015-2100 minus 1960-2014 (m; positive = deepening)", fontsize=6.6, labelpad=2.0)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name} (fonts={ps.audit_pdf_fonts(pdf_p)})", flush=True)


if __name__ == "__main__":
    build_fig_s9_globgm_wtd()
