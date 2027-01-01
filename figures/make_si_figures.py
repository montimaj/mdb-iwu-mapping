"""Supplementary Figures S1-S4, S6-S8 (all single-source-of-truth from results/; paired with FigS5_peff_method_maps).

  - FigS1_otter_mechanics       : 0.05-deg SLGA root-zone AWS_max map, OTTER MAD sensitivity, and OTTER vs. CROPWAT + deep perc.
  - FigS2_silo_harmonisation    : 6-panel SILO bias-adjustment diagnostics (spatial ET0/rain bias maps, KG QDM curves, zone bars + 8-GCM spread)
  - FigS3_anova_area_sensitivity: ANOVA method sensitivity (raw eta^2, unbiased, Bosshard-4, annual internal) + +/-10% IA bounds
  - FigS4_validation_peff_mk    : Seasonal IWU validation (depth RMSD across 7 water-balance / Peff methods) + month-specific MK slopes
  - FigS6_kg_aridification      : 1991-2020 vs 2071-2099 Koppen-Geiger shifts over MDB irrigated land (SSP5-8.5 + shift bars)
  - FigS7_individual_gcms       : Individual 8-GCM projected IWU trajectories across all 4 SSPs
  - FigS8_spatial_anova_gradient: North-to-south KG-zone unbiased ANOVA bars + 0.25-deg spatial Late SSP/(GCM+SSP) map
"""

from __future__ import annotations

import calendar
from pathlib import Path

import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import rasterio
import xarray as xr

from src import climate_math as cm
from src import config as cfg
from src import plot_style as ps

MONTH_ABBR = [calendar.month_abbr[m] for m in cfg.IRRIGATION_MONTHS]


def build_fig_s2_harmonisation(out_dir=cfg.FIGURES_OUT_DIR, stem="FigS2_silo_harmonisation"):
    """Figure S2: Spatial raw bias maps (ET0 and rainfall), KG-zone QDM curves, and zone bars with 8-GCM spread."""
    ps.apply_pub_style(font_size=7.2)
    diag = pd.read_csv(cfg.RESULTS_DIR / "silo_vs_cmip6_overlap_diagnostics.csv")
    fit = diag[diag["window"] == "Historical fit (2001-2014)"]
    oos = diag[diag["window"] == "Continuity check (2015-2024)"]
    regs = ["MDB"] + cfg.KG_MAJOR_ZONES

    mdb, states, riv_major = _load_mdb_context()

    with xr.open_dataset(cfg.PROCESSED_DIR / "cmip6_overlap_monthly_0p25deg_2001_2024.nc") as ds_c:
        times = ds_c["time"].to_index()
        months = times.month.values
        years = times.year.values
        seas_yr = np.where(months >= 9, years + 1, years)
        fit_m = np.isin(months, cfg.IRRIGATION_MONTHS) & (seas_yr >= 2001) & (seas_yr <= 2014)
        et0_raw_m = np.nanmean(ds_c["et0_gcm_pm_mm"].values[:, fit_m], axis=(0, 1))
        pr_raw_m = np.nanmean(ds_c["rain_gcm_mm"].values[:, fit_m], axis=(0, 1))
        lats = ds_c["lat"].values
        lons = ds_c["lon"].values
    with xr.open_dataset(cfg.PROCESSED_DIR / "silo_reference_0p25deg_2001_2024.nc") as ds_s:
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=RuntimeWarning)
            et0_obs_m = np.nanmean(ds_s["et0_silo_pm_mm"].values[fit_m], axis=0)
            pr_obs_m = np.nanmean(ds_s["rain_silo_mm"].values[fit_m], axis=0)
    with xr.open_dataset(cfg.PROCESSED_DIR / "irrigated_area_0p25deg_annual.nc") as ds_a:
        ia_mean = ds_a["mean_irrigated_area_km2"].values.astype(np.float64)
    with xr.open_dataset(cfg.PROCESSED_DIR / "silo_qdm_harmonisation_params.nc") as ds_p:
        q_all = ds_p["q"].values
        q_sel = (q_all >= 0.05) & (q_all <= 0.95)
        q_vals = q_all[q_sel]
        kz_idx = ds_p["kg_zone_idx"].values
        qdm_curves = {}
        for zi, z in enumerate(ds_p["kg_zone"].values):
            z_str = str(z)
            zm = (kz_idx == zi) & np.isfinite(ia_mean) & (ia_mean > 0)
            w = ia_mean[zm] / ia_mean[zm].sum()
            sc = ds_p["et0_scale"].sel(month=cfg.IRRIGATION_MONTHS).values[:, :, zm]
            sc_z = np.tensordot(sc, w, axes=([2], [0]))  # (gcm=8, month=8)
            qs = ds_p["et0_q_silo"].sel(month=cfg.IRRIGATION_MONTHS, kg_zone=z_str).values[:, q_sel]
            qg = ds_p["et0_q_gcm"].sel(month=cfg.IRRIGATION_MONTHS, kg_zone=z_str).values[:, :, q_sel]
            # Ensemble-pooled Sep-Apr mean multiplicative QDM adjustment (%)
            adj = np.nanmean((sc_z[:, :, None] * (qs[None, :, :] / np.maximum(qg, 0.25)) - 1.0) * 100.0, axis=(0, 1))
            qdm_curves[z_str] = adj

    irr_mask = np.isfinite(ia_mean) & (ia_mean > 0)
    et0_bias_map = np.where(irr_mask & (et0_obs_m > 1e-6), 100.0 * (et0_raw_m - et0_obs_m) / np.where(et0_obs_m > 1e-6, et0_obs_m, np.nan), np.nan)
    pr_bias_map = np.where(irr_mask & (pr_obs_m > 1e-6), 100.0 * (pr_raw_m - pr_obs_m) / np.where(pr_obs_m > 1e-6, pr_obs_m, np.nan), np.nan)
    origin_dir = "upper" if lats[0] > lats[-1] else "lower"
    extent = (lons.min() - 0.125, lons.max() + 0.125, lats.min() - 0.125, lats.max() + 0.125)
    w_lim, s_lim, e_lim, n_lim = 138.5, -37.75, 152.5, -24.5

    fig = plt.figure(figsize=(ps.COL_DOUBLE_W, 146.0 * ps.MM))

    # Top row: (a) Raw ET0 bias map, (b) Raw rainfall bias map, (c) QDM adjustment curves by KG zone
    ax_a = fig.add_axes([0.062, 0.595, 0.258, 0.365])
    ax_b = fig.add_axes([0.352, 0.595, 0.258, 0.365])
    ax_c = fig.add_axes([0.700, 0.595, 0.285, 0.365])

    # Bottom row: (d) 2001-2014 ET0 bars + GCM dots, (e) 2015-2024 ET0 continuity, (f) 2001-2014 rainfall
    ax_d = fig.add_axes([0.068, 0.115, 0.258, 0.285])
    ax_e = fig.add_axes([0.398, 0.115, 0.258, 0.285])
    ax_f = fig.add_axes([0.727, 0.115, 0.258, 0.285])

    # --- Panel (a): Spatial Raw ASCE-PM ET0 bias vs SILO (2001-2014) ---
    cmap_et0 = plt.get_cmap("RdBu_r").copy()
    cmap_et0.set_bad(color=ps.NON_IRR_BG, alpha=0.0)
    ax_a.set_facecolor("white")
    mdb.plot(ax=ax_a, facecolor=ps.NON_IRR_BG, edgecolor="none", zorder=1)
    states.boundary.plot(ax=ax_a, color="#b8b8b8", lw=0.32, ls="--", zorder=2)
    riv_major.plot(ax=ax_a, color=ps.RIVER_BLUE, lw=0.35, alpha=0.45, zorder=3)
    im_a = ax_a.imshow(et0_bias_map, extent=extent, origin=origin_dir, cmap=cmap_et0, vmin=-14.0, vmax=14.0, aspect="auto", interpolation="nearest", zorder=4)
    mdb.boundary.plot(ax=ax_a, color=ps.SCI_INK, lw=0.70, zorder=5)
    ax_a.set_xlim(w_lim, e_lim); ax_a.set_ylim(s_lim, n_lim)
    ps.format_lon_lat_ticks(ax_a, lons=(140, 145, 150), lats=(-36, -32, -28), show_x=True, show_y=True)
    ps.add_geodesic_scalebar(ax_a, lon0=138.85, lat0=-29.55, length_km=300.0, fontsize=5.0, lw=0.9)
    ps.add_north_arrow(ax_a, x_frac=0.90, y_frac=0.11, size_frac=0.085, fontsize=5.8)
    ps.add_panel_label(ax_a, "a", x=0.03, y=0.96, fontsize=8.5, halo=True)
    # Regional KG-zone bias callouts matching Section 2.4 and Fig. S2 caption
    for (tx, ty), (lx, ly), clbl in (
        ((148.65, -29.20), (146.20, -27.25), "Northern\nBSh"),
        ((150.25, -31.25), (151.15, -33.55), "Eastern\nCfa"),
        ((144.30, -34.90), (143.55, -31.80), "Southern\nBSk"),
        ((146.55, -36.45), (148.75, -35.85), "Cfb"),
    ):
        ax_a.annotate(
            clbl, xy=(tx, ty), xytext=(lx, ly),
            ha="center", va="center", fontsize=4.8, fontweight="bold", color="#262626",
            linespacing=1.05, path_effects=ps.TEXT_HALO,
            arrowprops=dict(arrowstyle="-", color="#444444", lw=0.55, shrinkA=1, shrinkB=2),
            zorder=8,
        )

    cax_a = fig.add_axes([0.067, 0.515, 0.248, 0.015])
    cb_a = fig.colorbar(im_a, cax=cax_a, orientation="horizontal", extend="both")
    cb_a.set_ticks([-12, -6, 0, 6, 12])
    cb_a.ax.tick_params(labelsize=5.9, length=2.0, pad=1.5)
    cb_a.set_label(r"Raw ASCE-PM $\mathrm{ET}_{0}$ bias, 2001-2014 (%)", fontsize=6.3, labelpad=2.0)

    # --- Panel (b): Spatial Raw Rainfall bias vs SILO (2001-2014) ---
    cmap_pr = plt.get_cmap("BrBG").copy()
    cmap_pr.set_bad(color=ps.NON_IRR_BG, alpha=0.0)
    ax_b.set_facecolor("white")
    mdb.plot(ax=ax_b, facecolor=ps.NON_IRR_BG, edgecolor="none", zorder=1)
    states.boundary.plot(ax=ax_b, color="#b8b8b8", lw=0.32, ls="--", zorder=2)
    riv_major.plot(ax=ax_b, color=ps.RIVER_BLUE, lw=0.35, alpha=0.45, zorder=3)
    im_b = ax_b.imshow(pr_bias_map, extent=extent, origin=origin_dir, cmap=cmap_pr, vmin=-20.0, vmax=20.0, aspect="auto", interpolation="nearest", zorder=4)
    mdb.boundary.plot(ax=ax_b, color=ps.SCI_INK, lw=0.70, zorder=5)
    ax_b.set_xlim(w_lim, e_lim); ax_b.set_ylim(s_lim, n_lim)
    ps.format_lon_lat_ticks(ax_b, lons=(140, 145, 150), lats=(-36, -32, -28), show_x=True, show_y=False)
    ps.add_panel_label(ax_b, "b", x=0.03, y=0.96, fontsize=8.5, halo=True)

    cax_b = fig.add_axes([0.357, 0.515, 0.248, 0.015])
    cb_b = fig.colorbar(im_b, cax=cax_b, orientation="horizontal", extend="both")
    cb_b.set_ticks([-20, -10, 0, 10, 20])
    cb_b.ax.tick_params(labelsize=5.9, length=2.0, pad=1.5)
    cb_b.set_label("Raw rainfall bias, 2001-2014 (%)", fontsize=6.3, labelpad=2.0)

    # --- Panel (c): KG-zone quantile-mapping ET0 adjustment curves (Sep-Apr pooled) ---
    markers_kg = {"BSh": "o", "BSk": "s", "Cfa": "^", "Cfb": "D"}
    z_labels_kg = {"BSh": "BSh (north)", "BSk": "BSk (south-west)", "Cfa": "Cfa (east)", "Cfb": "Cfb (south-east)"}
    ax_c.axhline(0.0, color=ps.SCI_INK, lw=0.65, ls="--", zorder=1)
    for z in ("Cfa", "BSh", "BSk", "Cfb"):
        ax_c.plot(
            q_vals, qdm_curves[z],
            color=ps.KG_COLORS[z], lw=1.45,
            marker=markers_kg[z], ms=3.0, markevery=6,
            markeredgecolor="white", markeredgewidth=0.35,
            label=z_labels_kg[z], zorder=3,
        )
    ax_c.set_xlim(0.04, 0.96)
    ax_c.set_xticks([0.1, 0.3, 0.5, 0.7, 0.9])
    ax_c.set_ylim(-11.2, 2.8)
    ax_c.set_xlabel(r"Empirical quantile probability ($\tau$)", fontsize=6.6)
    ax_c.set_ylabel(r"QDM $\mathrm{ET}_{0}$ adjustment (%)", fontsize=6.8)
    ax_c.grid(True, axis="y", alpha=0.5)
    ax_c.spines["top"].set_visible(False); ax_c.spines["right"].set_visible(False)
    ax_c.legend(
        loc="upper center", bbox_to_anchor=(0.48, -0.185), ncol=2,
        frameon=False, fontsize=6.0, handlelength=1.5, columnspacing=0.9,
    )
    ps.add_panel_label(ax_c, "c", x=0.03, y=0.96, fontsize=8.5)

    # --- Bottom row: Zone-level bars + individual 8-GCM dots ---
    x = np.arange(len(regs))
    gcm_offsets = np.linspace(-0.085, 0.085, len(cfg.ACTIVE_GCMS))

    def _plot_bar_panel(ax, df_win, raw_col, harm_col, ylabel, panel_lbl):
        g_mean = df_win.groupby("region").mean(numeric_only=True).reindex(regs)
        ax.bar(x - 0.19, g_mean[raw_col], width=0.35, color=ps.SCI_ORANGE, alpha=0.88, zorder=2)
        ax.bar(x + 0.19, g_mean[harm_col], width=0.35, color=ps.SCI_BLUE, alpha=0.92, zorder=2)
        for ri, reg in enumerate(regs):
            sub_r = df_win[df_win["region"] == reg].set_index("gcm").reindex(cfg.ACTIVE_GCMS)
            ax.scatter(
                ri - 0.19 + gcm_offsets, sub_r[raw_col].values,
                s=8.5, facecolor="#5a2100", edgecolor="white", lw=0.35, alpha=0.88, zorder=4,
            )
            ax.scatter(
                ri + 0.19 + gcm_offsets, sub_r[harm_col].values,
                s=8.5, facecolor="#08306b", edgecolor="white", lw=0.35, alpha=0.88, zorder=4,
            )
        ax.axhline(0.0, color=ps.SCI_INK, lw=0.65, zorder=3)
        ax.margins(y=0.14)
        ax.set_xticks(x); ax.set_xticklabels(regs, fontsize=6.6)
        ax.set_ylabel(ylabel, fontsize=6.8)
        ax.grid(True, axis="y", alpha=0.5)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ps.add_panel_label(ax, panel_lbl, x=0.02, y=0.96, fontsize=8.5)

    _plot_bar_panel(ax_d, fit, "et0_raw_bias_pct", "et0_harm_bias_pct", r"ASCE-PM $\mathrm{ET}_{0}$ bias, 2001-2014 (%)", "d")
    _plot_bar_panel(ax_e, oos, "et0_raw_bias_pct", "et0_harm_bias_pct", r"ASCE-PM $\mathrm{ET}_{0}$ bias, 2015-2024 (%)", "e")
    _plot_bar_panel(ax_f, fit, "rain_raw_bias_pct", "rain_harm_bias_pct", "Rainfall bias, 2001-2014 (%)", "f")

    leg_h = [
        Patch(facecolor=ps.SCI_ORANGE, alpha=0.88, label="Raw NEX-GDDP-CMIP6 (8-GCM mean)"),
        Patch(facecolor=ps.SCI_BLUE, alpha=0.92, label="SILO-harmonised NEX-GDDP-CMIP6 (8-GCM mean)"),
        Line2D([0], [0], marker="o", linestyle="none", ms=3.8, markerfacecolor="#222222", markeredgecolor="white", markeredgewidth=0.4, label="Individual GCMs (n = 8)"),
    ]
    fig.legend(handles=leg_h, loc="lower center", bbox_to_anchor=(0.52, 0.008), ncol=3, frameon=False, fontsize=6.4, columnspacing=1.2)
    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name} (fonts={ps.audit_pdf_fonts(pdf_p)})", flush=True)


def build_fig_s7_individual_gcms(out_dir=cfg.FIGURES_OUT_DIR, stem="FigS7_individual_gcms"):
    ps.apply_pub_style(font_size=7.4)
    proj = pd.read_csv(cfg.RESULTS_DIR / "projected_seasonal_mdb_2025_2100.csv")

    fig, axes = plt.subplots(2, 2, figsize=(ps.COL_DOUBLE_W, 114.0 * ps.MM), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.085, right=0.960, top=0.905, bottom=0.115, hspace=0.12, wspace=0.14)

    for idx, (ax, ssp) in enumerate(zip(axes.flat, cfg.ACTIVE_SSPS)):
        sub = proj[proj["SSP"] == ssp]
        for gcm in cfg.ACTIVE_GCMS:
            sg = sub[sub["GCM"] == gcm].sort_values("Season")
            # 11-year centred rolling average to make individual 8-GCM trajectories clearly distinguishable
            roll = sg["IWU_GL"].rolling(11, center=True, min_periods=5).mean()
            ax.plot(sg["Season"], roll, color=ps.GCM_COLORS[gcm], lw=1.15, alpha=0.90, label=gcm)
        ax.axvline(2050.5, color="#888888", lw=0.55, ls=":")
        ax.axvline(2075.5, color="#888888", lw=0.55, ls=":")
        ax.text(
            0.02, 0.96, f"({chr(ord('a') + idx)}) {ssp}",
            transform=ax.transAxes, ha="left", va="top",
            fontsize=8.2, fontweight="bold", color=ps.SSP_COLORS[ssp],
            path_effects=ps.TEXT_HALO, zorder=6,
        )
        ax.grid(True, axis="y", alpha=0.5); ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.set_xlim(2025, 2100)
        ax.set_xticks([2025, 2040, 2055, 2070, 2085, 2100])

    axes[0, 0].set_ylabel("11-yr rolling seasonal IWU (GL)")
    axes[1, 0].set_ylabel("11-yr rolling seasonal IWU (GL)")
    axes[1, 0].set_xlabel("Irrigation season (ending year)")
    axes[1, 1].set_xlabel("Irrigation season (ending year)")
    handles = [Line2D([0], [0], color=ps.GCM_COLORS[g], lw=1.35, label=g) for g in cfg.ACTIVE_GCMS]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.53, 0.992), ncol=4, frameon=False, fontsize=6.5, columnspacing=1.1)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


def build_fig_s4_validation_mk(out_dir=cfg.FIGURES_OUT_DIR, stem="FigS4_validation_peff_mk"):
    ps.apply_pub_style(font_size=7.4)
    val = pd.read_csv(cfg.RESULTS_DIR / "validation_iwu_peff_methods_2017_2024.csv")
    stat = pd.read_csv(cfg.RESULTS_DIR / "historical_etof_stationarity.csv")

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(ps.COL_DOUBLE_W, 88.0 * ps.MM), gridspec_kw={"width_ratios": [1.22, 1.0]})
    fig.subplots_adjust(left=0.195, right=0.985, top=0.955, bottom=0.17, wspace=0.26)

    # (a) Depth RMSD across all 7 water-balance / Peff methods: Lumped vs KG-stratified ET0F
    sub = val[val["peff_scale"] == "Gridded 0.05 deg"]
    methods = sub["peff_method"].unique().tolist()
    ym = np.arange(len(methods))
    lump = sub[sub["etof_scheme"] == "Lumped basin ET0F"].set_index("peff_method").reindex(methods)
    kg = sub[sub["etof_scheme"] == "KG-stratified ET0F"].set_index("peff_method").reindex(methods)
    ax_a.barh(ym - 0.18, lump["depth_RMSD_mm"], height=0.34, color=ps.SCI_BLUE, label=r"Lumped basin $\mathrm{ET}_{0}\mathrm{F}$")
    ax_a.barh(ym + 0.18, kg["depth_RMSD_mm"], height=0.34, color=ps.SCI_AQUA, label=r"KG-stratified $\mathrm{ET}_{0}\mathrm{F}$")
    disp_methods = [
        m.replace(" (daily 2-layer, SLGA)", "\n(daily 2-layer, SLGA)")
        .replace(" + NWI carry-forward", "\n+ 12-mo carry-forward")
        .replace(" (FAO HWSD v2 AWC)", "\n(FAO HWSD v2 AWC)")
        .replace(" (76.2 mm)", "\n(76.2 mm)")
        for m in methods
    ]
    ax_a.set_yticks(ym); ax_a.set_yticklabels(disp_methods, fontsize=5.9)
    ax_a.set_ylim(len(methods) - 0.35, -1.05)
    ax_a.set_xlim(0, 212)
    ax_a.set_xlabel("Validation IWU depth RMSD (mm, 2017-2024)")
    ax_a.grid(True, axis="x", alpha=0.5); ax_a.spines["top"].set_visible(False); ax_a.spines["right"].set_visible(False)
    ax_a.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cccccc", fontsize=6.2)
    ps.add_panel_label(ax_a, "a", x=0.02, y=0.985, fontsize=8.5)

    # (b) Month-specific Mann-Kendall Sen's slopes (2001-2024) for MDB
    mk_m = stat[(stat["region"] == "MDB") & (stat["month"] > 0)].set_index("month").reindex(cfg.IRRIGATION_MONTHS)
    xm = np.arange(8)
    colors = [ps.SCI_ORANGE if p < 0.05 else "#7f8c8d" for p in mk_m["p_value"]]
    ax_b.bar(xm, mk_m["sen_slope"] * 10.0, width=0.55, color=colors, edgecolor="white", lw=0.4)
    ax_b.axhline(0, color=ps.SCI_INK, lw=0.7)
    for i, (sl, pv) in enumerate(zip(mk_m["sen_slope"] * 10.0, mk_m["p_value"])):
        star = "*" if pv < 0.05 else ""
        va = "bottom" if sl >= 0 else "top"
        off = 0.0018 if sl >= 0 else -0.0018
        ax_b.text(i, sl + off, f"p={pv:.2f}{star}", ha="center", va=va, fontsize=5.6, color=ps.SCI_INK)
    ax_b.set_ylim(-0.027, 0.047)
    ax_b.set_xticks(xm); ax_b.set_xticklabels(MONTH_ABBR)
    ax_b.set_xlabel("Irrigation-season month")
    ax_b.set_ylabel(r"Sen's slope of $\mathrm{ET}_{0}\mathrm{F}$ (decade$^{-1}$)")
    ax_b.grid(True, axis="y", alpha=0.5); ax_b.spines["top"].set_visible(False); ax_b.spines["right"].set_visible(False)
    ps.add_panel_label(ax_b, "b", x=0.02, y=0.97, fontsize=8.5)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


def build_fig_s6_kg_aridification(out_dir=cfg.FIGURES_OUT_DIR, stem="FigS6_kg_aridification"):
    ps.apply_pub_style(font_size=7.4)
    mdb, states, riv_major = _load_mdb_context()
    with xr.open_dataset(cfg.PROCESSED_DIR / "irrigated_area_0p05deg_annual.nc") as ds_a:
        ia_mean = ds_a["mean_irrigated_area_km2"].values.astype(np.float64)
        ia_lats = ds_a["lat"].values
        ia_lons = ds_a["lon"].values
    irr_plot = np.where(ia_mean > 0.0, 1.0, np.nan)
    irr_ext = (ia_lons.min() - 0.025, ia_lons.max() + 0.025, ia_lats.min() - 0.025, ia_lats.max() + 0.025)

    tr = pd.read_csv(cfg.PROCESSED_DIR / "kg_aridification_transitions.csv")
    tr_late = tr[tr["future_period"] == "2071-2099"]

    fig = plt.figure(figsize=(ps.COL_DOUBLE_W, 90.0 * ps.MM))
    ax_a = fig.add_axes([0.055, 0.190, 0.270, 0.760])
    ax_b = fig.add_axes([0.340, 0.190, 0.270, 0.760])
    ax_c = fig.add_axes([0.680, 0.210, 0.300, 0.740])

    kg_cmap = ListedColormap([
        "#eef3f7", ps.KG_COLORS["BWh"], ps.KG_COLORS["BSh"],
        ps.KG_COLORS["BSk"], ps.KG_COLORS["Cfa"], ps.KG_COLORS["Cfb"], "#cccccc",
    ])
    norm_kg = BoundaryNorm(np.arange(-0.5, 7.5, 1.0), kg_cmap.N)

    from shapely.geometry import box as sbox
    w, s, e, n = 138.5, -37.75, 152.5, -24.5
    outside = gpd.overlay(gpd.GeoDataFrame(geometry=[sbox(w - 1, s - 1, e + 1, n + 1)], crs=4326), mdb, how="difference")

    for ax_p, tag, letter in (
        (ax_a, "1991_2020", "a"),
        (ax_b, "2071_2099_ssp585", "b"),
    ):
        with rasterio.open(cfg.RAW_DIR / "koppen_geiger" / f"mdb_kg_1km_{tag}.tif") as src:
            arr = src.read(1)
            b = src.bounds
            ext = (b.left, b.right, b.bottom, b.top)
        disp = np.zeros_like(arr, dtype=np.uint8)
        disp[arr == 4] = 1
        disp[arr == 6] = 2
        disp[np.isin(arr, [5, 7, 8])] = 3
        disp[np.isin(arr, [11, 14])] = 4
        disp[np.isin(arr, [9, 12, 15])] = 5
        disp[(arr > 0) & (disp == 0)] = 6
        ax_p.imshow(disp, extent=ext, origin="upper", cmap=kg_cmap, norm=norm_kg, alpha=0.84, aspect="auto", zorder=1)
        outside.plot(ax=ax_p, facecolor="white", edgecolor="none", alpha=0.82, zorder=2)
        states.boundary.plot(ax=ax_p, color="#777777", lw=0.35, ls="--", zorder=3)
        riv_major.plot(ax=ax_p, color=ps.RIVER_BLUE, lw=0.35, alpha=0.45, zorder=3)
        ax_p.imshow(irr_plot, extent=irr_ext, origin="upper", cmap=ListedColormap(["#111111"]), alpha=0.35, aspect="auto", interpolation="nearest", zorder=4)
        mdb.boundary.plot(ax=ax_p, color=ps.SCI_INK, lw=0.85, zorder=5)
        ax_p.set_xlim(w, e); ax_p.set_ylim(s, n)
        ps.format_lon_lat_ticks(ax_p, lons=(140, 145, 150), lats=(-36, -32, -28), show_y=(letter == "a"))
        ps.add_panel_label(ax_p, letter, x=0.03, y=0.96, fontsize=8.0, halo=True)
    ps.add_geodesic_scalebar(ax_a, lon0=138.85, lat0=-30.15, length_km=300.0, fontsize=5.2, lw=0.90)
    ps.add_north_arrow(ax_a, x_frac=0.91, y_frac=0.11, size_frac=0.085, fontsize=6.0)
    # Period badges in empty NW corner + key aridification transition callouts on (b)
    for ax_p, btxt in ((ax_a, "1991-2020"), (ax_b, "2071-2099\n(SSP5-8.5)")):
        ax_p.text(
            0.03, 0.855, btxt,
            transform=ax_p.transAxes, ha="left", va="top", fontsize=5.3,
            color=ps.SCI_INK, linespacing=1.15,
            bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.4, alpha=0.92, pad=1.5),
            zorder=7,
        )
    for (tx, ty), (lx, ly), clbl in (
        ((149.40, -29.50), (146.75, -27.15), "Northern plains\n(Cfa→BSh)"),
        ((145.55, -35.05), (143.75, -32.25), "Riverina\n(BSk→BSh)"),
        ((140.45, -34.30), (140.95, -37.05), "Lower Murray\n(BSk→BWh)"),
    ):
        ax_b.annotate(
            clbl, xy=(tx, ty), xytext=(lx, ly),
            ha="center", va="center", fontsize=4.65, fontweight="bold", color="#1a1a1a",
            linespacing=1.05, path_effects=ps.TEXT_HALO,
            arrowprops=dict(arrowstyle="-", color="#333333", lw=0.55, shrinkA=1, shrinkB=2),
            zorder=8,
        )

    # Panel (c): % of MDB irrigated footprint shifting KG class by 2071-2099 across SSPs
    sh = tr_late[tr_late["shifted"]].groupby("SSP")["area_pct_of_mdb_irrigated"].sum().reindex(cfg.ACTIVE_SSPS)
    xc = np.arange(4)
    bars = ax_c.bar(xc, sh.values, width=0.56, color=[ps.SSP_COLORS[s] for s in cfg.ACTIVE_SSPS], edgecolor="white", lw=0.5)
    for rect in bars:
        h = rect.get_height()
        ax_c.text(rect.get_x() + rect.get_width() / 2, h + 1.2, f"{h:.1f}%", ha="center", va="bottom", fontsize=6.6, fontweight="bold")
    ax_c.set_xticks(xc); ax_c.set_xticklabels(["SSP1-2.6", "SSP2-4.5", "SSP3-7.0", "SSP5-8.5"], fontsize=6.3, rotation=15)
    ax_c.set_ylim(0, 72)
    ax_c.set_ylabel("Irrigated area shifting KG zone (%)")
    ax_c.grid(True, axis="y", alpha=0.5); ax_c.spines["top"].set_visible(False); ax_c.spines["right"].set_visible(False)
    ps.add_panel_label(ax_c, "c", x=0.03, y=0.96, fontsize=8.0)

    leg_h = [
        Patch(facecolor=ps.KG_COLORS[z], label=z) for z in ("BWh", "BSh", "BSk", "Cfa", "Cfb")
    ] + [Patch(facecolor="#555555", label="Irrigated footprint")]
    fig.legend(handles=leg_h, loc="lower left", bbox_to_anchor=(0.04, 0.022), ncol=6, frameon=False, fontsize=6.4, handlelength=1.0, columnspacing=0.85)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


def build_fig_s3_anova_area(out_dir=cfg.FIGURES_OUT_DIR, stem="FigS3_anova_area_sensitivity"):
    ps.apply_pub_style(font_size=7.4)
    anv = pd.read_csv(cfg.RESULTS_DIR / "uncertainty_anova_summary.csv")
    mdb_a = anv[anv["Region"] == "MDB"].set_index("Period")
    t5 = pd.read_csv(cfg.RESULTS_DIR / "projected_period_summary_table5_s3.csv")

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(ps.COL_DOUBLE_W, 84.0 * ps.MM))
    fig.subplots_adjust(left=0.080, right=0.985, top=0.955, bottom=0.27, wspace=0.26)

    # (a) Late-century ANOVA sensitivity across 4 methods
    late = mdb_a.loc["Late (2076-2100)"]
    m_labels = ["Raw\n" + r"$\eta^{2}$", "Unbiased\nvar.", "Bosshard\n4-GCM", "Annual\n(w/ internal)"]
    g_vals = [late["eta2_gcm_pct"], late["unbiased_var_gcm_pct"], late["bosshard4_gcm_pct"], late["annual_share_gcm_pct"]]
    s_vals = [late["eta2_ssp_pct"], late["unbiased_var_ssp_pct"], late["bosshard4_ssp_pct"], late["annual_share_ssp_pct"]]
    i_vals = [late["eta2_int_pct"], late["unbiased_var_int_pct"], late["bosshard4_int_pct"], late["annual_share_int_pct"]]
    int_ann = [0.0, 0.0, 0.0, late["annual_share_internal_pct"]]

    x = np.arange(4)
    ax_a.bar(x, g_vals, width=0.52, color=ps.SCI_BLUE, label="GCM")
    ax_a.bar(x, s_vals, width=0.52, bottom=g_vals, color=ps.SCI_ORANGE, label="SSP")
    ax_a.bar(x, i_vals, width=0.52, bottom=np.array(g_vals) + np.array(s_vals), color="#9ca3af", label="GCM × SSP / residual")
    ax_a.bar(x, int_ann, width=0.52, bottom=np.array(g_vals) + np.array(s_vals) + np.array(i_vals), color="#d1d5db", hatch="///", edgecolor="#666666", lw=0.4, label="Interannual internal var.")
    ax_a.set_xticks(x); ax_a.set_xticklabels(m_labels, fontsize=6.6)
    ax_a.set_ylim(0, 114)
    ax_a.set_yticks([0, 20, 40, 60, 80, 100])
    ax_a.set_ylabel("Variance share in Late 2076-2100 (%)")
    ax_a.grid(True, axis="y", alpha=0.5); ax_a.spines["top"].set_visible(False); ax_a.spines["right"].set_visible(False)
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False, fontsize=6.1)
    ps.add_panel_label(ax_a, "a", x=0.02, y=0.985, fontsize=8.5)

    # (b) +/-10% irrigated-area sensitivity bounds for Late (2076-2100) vs Early baseline
    late_t5 = t5[t5["Period"].str.startswith("Late")].set_index("SSP").reindex(cfg.ACTIVE_SSPS)
    early_t5 = t5[t5["Period"].str.startswith("Early")].set_index("SSP").reindex(cfg.ACTIVE_SSPS)
    xs = np.arange(4)
    bw = 0.24
    ax_b.bar(xs - bw, late_t5["Mean_Minus10_GL"], width=bw, color=ps.SCI_AQUA, label="-10% irrigated area")
    ax_b.bar(xs, late_t5["Mean_IWU_GL"], width=bw, color=ps.SCI_BLUE, label="Fixed 2001-2024 mean area")
    ax_b.bar(xs + bw, late_t5["Mean_Plus10_GL"], width=bw, color=ps.SCI_ORANGE, label="+10% irrigated area")
    ax_b.plot(xs, early_t5["Mean_IWU_GL"], color=ps.SCI_INK, lw=1.1, ls="--", marker="D", ms=3.5, label="Early (2025-2050) mean")
    ax_b.set_xticks(xs); ax_b.set_xticklabels(cfg.ACTIVE_SSPS, fontsize=6.5)
    ax_b.set_ylabel("Late-century mean IWU (GL)")
    ax_b.grid(True, axis="y", alpha=0.5); ax_b.spines["top"].set_visible(False); ax_b.spines["right"].set_visible(False)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False, fontsize=6.1)
    ps.add_panel_label(ax_b, "b", x=0.02, y=0.96, fontsize=8.5)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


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


def build_fig_s8_spatial_anova(out_dir=cfg.FIGURES_OUT_DIR, stem="FigS8_spatial_anova_gradient"):
    """Figure S8: North-to-south KG-zone unbiased ANOVA + 0.25-deg spatial Late SSP dominance map."""
    ps.apply_pub_style(font_size=7.4)
    anv = pd.read_csv(cfg.RESULTS_DIR / "uncertainty_anova_summary.csv")
    mdb, states, riv_major = _load_mdb_context()

    # Compute cell-level Late (2076-2100) unbiased GCM & SSP variance directly from projected cube
    with xr.open_dataset(cfg.PROCESSED_DIR / "projected_seasonal_cubes_0p25deg_2025_2100.nc") as ds:
        seasons = ds["season"].values.astype(int)
        late_mask = (seasons >= 2076) & (seasons <= 2100)
        # Mean across late seasons -> shape (ssp=4, gcm=8, H=53, W=56)
        late_iwu = np.nanmean(ds["iwu_gl"].values[late_mask], axis=0)
        lats = ds["lat"].values
        lons = ds["lon"].values
    with xr.open_dataset(cfg.PROCESSED_DIR / "irrigated_area_0p25deg_annual.nc") as ds_a:
        irr_mask = ds_a["mean_irrigated_area_km2"].values > 0

    H, W = irr_mask.shape
    ssp_rel = np.full((H, W), np.nan, dtype=np.float64)
    for r, c in zip(*np.nonzero(irr_mask)):
        # matrix shape (n_gcm=8, n_ssp=4); exact df-adjusted unbiased variance components
        mat = late_iwu[:, :, r, c].T
        if np.all(np.isfinite(mat)) and np.nanstd(mat) > 1e-9:
            grand = mat.mean()
            g_m = mat.mean(axis=1, keepdims=True)
            s_m = mat.mean(axis=0, keepdims=True)
            ss_g = float(np.sum((g_m - grand) ** 2) * mat.shape[1])
            ss_s = float(np.sum((s_m - grand) ** 2) * mat.shape[0])
            ss_i = float(np.sum((mat - g_m - s_m + grand) ** 2))
            ms_g = ss_g / (mat.shape[0] - 1)
            ms_s = ss_s / (mat.shape[1] - 1)
            ms_i = ss_i / ((mat.shape[0] - 1) * (mat.shape[1] - 1))
            vg = max(0.0, (ms_g - ms_i) / mat.shape[1])
            vs = max(0.0, (ms_s - ms_i) / mat.shape[0])
            if (vg + vs) > 1e-12:
                ssp_rel[r, c] = 100.0 * vs / (vg + vs)

    fig = plt.figure(figsize=(ps.COL_DOUBLE_W, 99.0 * ps.MM))
    ax_a = fig.add_axes([0.075, 0.250, 0.435, 0.705])
    ax_b = fig.add_axes([0.585, 0.240, 0.395, 0.720])

    # (a) North-to-south KG-zone Late (2076-2100) unbiased ANOVA stacked bars
    zones_ns = ["KG:BSh", "KG:Cfa", "KG:BSk", "KG:Cfb"]
    z_labels = ["BSh\n(north)", "Cfa\n(east)", "BSk\n(south-west)", "Cfb\n(south-east)"]
    late_kg = anv[anv["Period"].str.startswith("Late")].set_index("Region").reindex(zones_ns)
    g_v = late_kg["unbiased_var_gcm_pct"].to_numpy()
    s_v = late_kg["unbiased_var_ssp_pct"].to_numpy()
    r_v = late_kg["unbiased_var_int_pct"].to_numpy()

    x = np.arange(4)
    bw = 0.54
    ax_a.bar(x, g_v, width=bw, color=ps.SCI_BLUE, edgecolor="white", lw=0.4, label="GCM (climate model)")
    ax_a.bar(x, s_v, width=bw, bottom=g_v, color=ps.SCI_ORANGE, edgecolor="white", lw=0.4, label="SSP (emissions pathway)")
    ax_a.bar(x, r_v, width=bw, bottom=g_v + s_v, color="#9ca3af", edgecolor="white", lw=0.4, label="GCM × SSP / residual")

    for i in range(4):
        ax_a.text(i, g_v[i] / 2.0, f"{g_v[i]:.1f}%", ha="center", va="center", fontsize=6.4, fontweight="bold", color="white")
        ax_a.text(i, g_v[i] + s_v[i] / 2.0, f"{s_v[i]:.1f}%", ha="center", va="center", fontsize=6.4, fontweight="bold", color="white")
        ax_a.text(i, g_v[i] + s_v[i] + r_v[i] / 2.0, f"{r_v[i]:.1f}%", ha="center", va="center", fontsize=6.1, color="#1a1a1a")

    ax_a.set_xticks(x)
    ax_a.set_xticklabels(z_labels, fontsize=6.6)
    ax_a.set_ylim(0, 112)
    ax_a.set_yticks([0, 20, 40, 60, 80, 100])
    ax_a.set_ylabel("Unbiased variance share in Late 2076-2100 (%)")
    ax_a.grid(True, axis="y", alpha=0.5)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.50, -0.175), ncol=2, frameon=False, fontsize=6.2, columnspacing=1.0)
    ps.add_panel_label(ax_a, "a", x=0.02, y=0.985, fontsize=8.5)

    # (b) Spatial map of Late SSP / (GCM + SSP) dominance (blue = GCM-led, orange = SSP-led)
    cmap_dom = LinearSegmentedColormap.from_list(
        "gcm_ssp_div",
        ["#0c4a8a", ps.SCI_BLUE, "#8ec1ea", "#f7f7f7", "#f4a582", ps.SCI_ORANGE, "#9a2b06"],
        N=256,
    )
    cmap_dom.set_bad(color=ps.NON_IRR_BG, alpha=0.0)
    extent = (lons.min() - 0.125, lons.max() + 0.125, lats.min() - 0.125, lats.max() + 0.125)
    w, s, e, n = 138.5, -37.75, 152.5, -24.5

    ax_b.set_facecolor("white")
    mdb.plot(ax=ax_b, facecolor=ps.NON_IRR_BG, edgecolor="none", zorder=1)
    states.boundary.plot(ax=ax_b, color="#b8b8b8", lw=0.35, ls="--", zorder=2)
    riv_major.plot(ax=ax_b, color=ps.RIVER_BLUE, lw=0.40, alpha=0.50, zorder=3)
    im = ax_b.imshow(ssp_rel, extent=extent, origin="upper", cmap=cmap_dom, vmin=0.0, vmax=100.0, aspect="auto", interpolation="nearest", zorder=4)
    mdb.boundary.plot(ax=ax_b, color=ps.SCI_INK, lw=0.75, zorder=5)
    ax_b.set_xlim(w, e); ax_b.set_ylim(s, n)
    ps.format_lon_lat_ticks(ax_b, lons=(140, 145, 150), lats=(-36, -32, -28), show_x=True, show_y=True)
    ps.add_geodesic_scalebar(ax_b, lon0=138.85, lat0=-30.15, length_km=300.0, fontsize=5.4, lw=0.95)
    ps.add_north_arrow(ax_b, x_frac=0.91, y_frac=0.11, size_frac=0.085, fontsize=6.2)
    ps.add_panel_label(ax_b, "b", x=0.03, y=0.96, fontsize=8.5, halo=True)
    # Regional callouts matching Fig. S8 caption verbatim
    for (tx, ty), (lx, ly), clbl in (
        ((148.90, -29.30), (146.60, -27.35), "Northern Darling\ncatchments"),
        ((142.15, -34.20), (142.75, -32.65), "Sunraysia"),
        ((140.25, -34.55), (140.95, -36.90), "Lower\nMurray"),
        ((145.35, -36.45), (148.15, -35.80), "Goulburn"),
    ):
        ax_b.annotate(
            clbl, xy=(tx, ty), xytext=(lx, ly),
            ha="center", va="center", fontsize=5.2, fontweight="bold", color="#262626",
            linespacing=1.05, path_effects=ps.TEXT_HALO,
            arrowprops=dict(arrowstyle="-", color="#444444", lw=0.60, shrinkA=1, shrinkB=2),
            zorder=8,
        )

    cax = fig.add_axes([0.595, 0.118, 0.375, 0.024])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_ticks([0, 25, 50, 75, 100])
    cb.set_ticklabels(["0%\n(GCM)", "25%", "50%\n(equal)", "75%", "100%\n(SSP)"])
    cb.ax.tick_params(labelsize=6.1, length=2.2, pad=1.8)
    cb.set_label("Late SSP share of GCM + SSP variance (%)", fontsize=6.6, labelpad=2.0)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name} (fonts={ps.audit_pdf_fonts(pdf_p)})", flush=True)


def build_fig_s1_otter_mechanics(out_dir=cfg.FIGURES_OUT_DIR, stem="FigS1_otter_mechanics"):
    """Figure S1: SLGA AWS_max map, OTTER MAD sensitivity, and OTTER vs. CROPWAT + deep perc."""
    ps.apply_pub_style(font_size=7.2)
    mdb, states, riv_major = _load_mdb_context()

    with xr.open_dataset(cfg.PROCESSED_DIR / "otter_soil_crop_params_0p05deg.nc") as ds_p:
        aws_max = ds_p["aws_max_mm"].values.astype(np.float64)
        lats = ds_p["lat"].values
        lons = ds_p["lon"].values
    with xr.open_dataset(cfg.PROCESSED_DIR / "irrigated_area_0p05deg_annual.nc") as ds_a:
        ia_mean = ds_a["mean_irrigated_area_km2"].values.astype(np.float64)
    irr_mask = np.isfinite(ia_mean) & (ia_mean > 0) & np.isfinite(aws_max)
    aws_disp = np.where(irr_mask, aws_max, np.nan)
    aws_med = float(np.nanmedian(aws_disp))

    mad_df = pd.read_csv(cfg.RESULTS_DIR / "validation_otter_mad_sensitivity_2017_2024.csv")
    proj = pd.read_csv(cfg.RESULTS_DIR / "projected_seasonal_mdb_2025_2100.csv")

    fig = plt.figure(figsize=(ps.COL_DOUBLE_W, 92.0 * ps.MM))
    ax_a = fig.add_axes([0.062, 0.265, 0.270, 0.695])
    ax_b = fig.add_axes([0.405, 0.275, 0.245, 0.680])
    ax_c = fig.add_axes([0.725, 0.275, 0.220, 0.680])

    # (a) 0.05-deg map of SLGA root-zone AWS_max over irrigated land (earth-ochre YlOrBr, zero red)
    cmap_soil = plt.get_cmap("YlOrBr").copy()
    cmap_soil.set_bad(color=ps.NON_IRR_BG, alpha=0.0)
    extent = (lons.min() - 0.025, lons.max() + 0.025, lats.min() - 0.025, lats.max() + 0.025)
    w, s, e, n = 138.5, -37.75, 152.5, -24.5

    ax_a.set_facecolor("white")
    mdb.plot(ax=ax_a, facecolor=ps.NON_IRR_BG, edgecolor="none", zorder=1)
    states.boundary.plot(ax=ax_a, color="#b8b8b8", lw=0.32, ls="--", zorder=2)
    riv_major.plot(ax=ax_a, color=ps.RIVER_BLUE, lw=0.35, alpha=0.45, zorder=3)
    im_s = ax_a.imshow(aws_disp, extent=extent, origin="upper", cmap=cmap_soil, vmin=160.0, vmax=340.0, aspect="auto", interpolation="nearest", zorder=4)
    mdb.boundary.plot(ax=ax_a, color=ps.SCI_INK, lw=0.70, zorder=5)
    ax_a.set_xlim(w, e); ax_a.set_ylim(s, n)
    ps.format_lon_lat_ticks(ax_a, lons=(140, 145, 150), lats=(-36, -32, -28), show_x=True, show_y=True)
    ax_a.text(
        0.03, 0.855, f"Median: {aws_med:.1f} mm",
        transform=ax_a.transAxes, ha="left", va="top", fontsize=5.8,
        color=ps.SCI_INK,
        bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.45, alpha=0.92, pad=1.8),
        zorder=7,
    )
    ps.add_geodesic_scalebar(ax_a, lon0=138.85, lat0=-30.15, length_km=300.0, fontsize=5.2, lw=0.90)
    ps.add_north_arrow(ax_a, x_frac=0.91, y_frac=0.11, size_frac=0.085, fontsize=6.0)
    # Period badges in empty NW corner + key aridification transition callouts on (b)
    for ax_p, btxt in ((ax_a, "1991-2020"), (ax_b, "2071-2099\n(SSP5-8.5)")):
        ax_p.text(
            0.03, 0.855, btxt,
            transform=ax_p.transAxes, ha="left", va="top", fontsize=5.3,
            color=ps.SCI_INK, linespacing=1.15,
            bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.4, alpha=0.92, pad=1.5),
            zorder=7,
        )
    for (tx, ty), (lx, ly), clbl in (
        ((149.40, -29.50), (146.75, -27.15), "Northern plains\n(Cfa→BSh)"),
        ((145.55, -35.05), (143.75, -32.25), "Riverina\n(BSk→BSh)"),
        ((140.45, -34.30), (140.95, -37.05), "Lower Murray\n(BSk→BWh)"),
    ):
        ax_b.annotate(
            clbl, xy=(tx, ty), xytext=(lx, ly),
            ha="center", va="center", fontsize=4.65, fontweight="bold", color="#1a1a1a",
            linespacing=1.05, path_effects=ps.TEXT_HALO,
            arrowprops=dict(arrowstyle="-", color="#333333", lw=0.55, shrinkA=1, shrinkB=2),
            zorder=8,
        )
    ps.add_panel_label(ax_a, "a", x=0.03, y=0.96, fontsize=8.3, halo=True)

    cax_a = fig.add_axes([0.070, 0.120, 0.254, 0.024])
    cb_a = fig.colorbar(im_s, cax=cax_a, orientation="horizontal", extend="both")
    cb_a.set_ticks([180, 220, 260, 300, 340])
    cb_a.ax.tick_params(labelsize=6.0, length=2.0, pad=1.6)
    cb_a.set_label(r"SLGA root-zone $\mathrm{AWS}_{\max}$ (mm)", fontsize=6.5, labelpad=2.0)

    # (b) OTTER MAD trigger sensitivity (2017-2024 validation NSE)
    pred_m = mad_df[mad_df["eta_source"] == "Predicted KG-ET0F"].sort_values("mad_frac")
    obs_m = mad_df[mad_df["eta_source"] == "Observed CMRSET ETa"].sort_values("mad_frac")
    ax_b.axvline(0.50, color="#666666", lw=0.85, ls=":", zorder=1)
    ax_b.plot(pred_m["mad_frac"], pred_m["vol_NSE"], color=ps.SCI_BLUE, lw=1.45, marker="o", ms=4.2, label=r"KG $\mathrm{ET}_{0}\mathrm{F}$ (vol.)")
    ax_b.plot(pred_m["mad_frac"], pred_m["depth_NSE"], color=ps.SCI_BLUE, lw=1.15, ls="--", marker="s", ms=3.5, label=r"KG $\mathrm{ET}_{0}\mathrm{F}$ (depth)")
    ax_b.plot(obs_m["mad_frac"], obs_m["vol_NSE"], color=ps.SCI_AQUA, lw=1.45, marker="o", ms=4.2, label=r"Obs. $\mathrm{ET}_{a}$ (vol.)")
    ax_b.plot(obs_m["mad_frac"], obs_m["depth_NSE"], color=ps.SCI_AQUA, lw=1.15, ls="--", marker="s", ms=3.5, label=r"Obs. $\mathrm{ET}_{a}$ (depth)")
    ax_b.text(0.515, 0.26, "Default\nMAD = 0.5", fontsize=5.8, color="#444444", ha="left", va="bottom")
    ax_b.set_xlim(0.25, 1.05)
    ax_b.set_xticks([0.3, 0.5, 0.7, 1.0])
    ax_b.set_ylim(0.20, 0.94)
    ax_b.set_xlabel("MAD irrigation-trigger fraction")
    ax_b.set_ylabel("Validation NSE (2017-2024)")
    ax_b.grid(True, axis="y", alpha=0.5)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.48, -0.21), ncol=2, frameon=False, fontsize=5.7, columnspacing=0.8, handlelength=1.8)
    ps.add_panel_label(ax_b, "b", x=0.03, y=0.96, fontsize=8.3)

    # (c) Projected SSP5-8.5 OTTER vs. monthly CROPWAT IWU + declining deep percolation
    s585 = proj[proj["SSP"] == "SSP5-8.5"].groupby("Season", as_index=False)[["IWU_GL", "IWU_CROPWAT_GL", "DeepPerc_mm"]].mean()
    s585 = s585.sort_values("Season")
    r_ot = s585["IWU_GL"].rolling(7, center=True, min_periods=3).mean()
    r_cw = s585["IWU_CROPWAT_GL"].rolling(7, center=True, min_periods=3).mean()
    r_dp = s585["DeepPerc_mm"].rolling(11, center=True, min_periods=5).mean()

    l1, = ax_c.plot(s585["Season"], r_cw, color=ps.SCI_ORANGE, lw=1.35, ls="--", label="CROPWAT")
    l2, = ax_c.plot(s585["Season"], r_ot, color=ps.SCI_BLUE, lw=1.50, label="OTTER")
    ax_c.set_xlim(2025, 2100)
    ax_c.set_xticks([2025, 2050, 2075, 2100])
    ax_c.set_ylim(3100, 4950)
    ax_c.set_xlabel("Irrigation season (SSP5-8.5)")
    ax_c.set_ylabel("7-yr rolling IWU (GL)")
    ax_c.grid(True, axis="y", alpha=0.45)
    ax_c.spines["top"].set_visible(False)

    ax_c2 = ax_c.twinx()
    l3, = ax_c2.plot(s585["Season"], r_dp, color=ps.SCI_AQUA, lw=1.15, ls="-.", label="Deep perc.")
    ax_c2.fill_between(s585["Season"], 0.0, r_dp, color=ps.SCI_AQUA, alpha=0.12)
    ax_c2.set_ylim(0, 32)
    ax_c2.set_yticks([0, 10, 20, 30])
    ax_c2.set_ylabel("11-yr deep perc. (mm)", color="#006b4f", fontsize=6.8)
    ax_c2.tick_params(axis="y", colors="#006b4f", labelsize=6.2)
    ax_c2.spines["top"].set_visible(False)

    ax_c.legend(
        handles=[l2, l1, l3],
        loc="upper center",
        bbox_to_anchor=(0.50, -0.21),
        ncol=2,
        frameon=False,
        fontsize=5.7,
        columnspacing=0.8,
        handlelength=2.6,
    )
    ps.add_panel_label(ax_c, "c", x=0.03, y=0.96, fontsize=8.3)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name} (fonts={ps.audit_pdf_fonts(pdf_p)})", flush=True)


def build_all_si_figures() -> None:
    build_fig_s1_otter_mechanics()
    build_fig_s2_harmonisation()
    build_fig_s3_anova_area()
    build_fig_s4_validation_mk()
    build_fig_s6_kg_aridification()
    build_fig_s7_individual_gcms()
    build_fig_s8_spatial_anova()


if __name__ == "__main__":
    build_all_si_figures()
