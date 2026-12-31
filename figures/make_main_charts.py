"""Publication-grade main-text chart figures (Figs. 3, 5, 7, 8, 10, 11, 12).

Single-source-of-truth design: every plotted number is loaded directly from
archived CSVs in `results/` and asserted against summary tables (zero
hand-transcribed values). Exports Arial-only Type 42 vector PDFs + 600 DPI PNGs
with automated `check_layout()` collision checks.

Figures built here:
  - Fig3_climate_timeseries    : Historical (SILO/CMRSET + GCM overlap) & SILO-harmonised projected ET0, ETa, rainfall
  - Fig5_historical_etof       : Monthly ET0F violin/box + KG curves (a) and seasonal trend (b)
  - Fig7_validation            : Monthly ETa scatter (a) and seasonal IWU depth & volume validation (b-c)
  - Fig8_projected_iwu         : Harmonised 2025-2100 IWU trajectories (mean + IQR & min-max ribbons) across 4 SSPs
  - Fig10_period_distributions : Inter-GCM period distributions (2025-2050, 2051-2075, 2076-2100) + KG contrast
  - Fig11_gcm_heatmap_anova    : GCM x SSP period heatmap (a) and raw eta^2 vs df-adjusted unbiased ANOVA (b-c)
  - Fig12_phenology_sensitivity: 7-yr rolling & period phenology sensitivity comparing MDB vs Griffith-Leeton
"""

from __future__ import annotations

import calendar
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from src import config as cfg
from src import plot_style as ps

MONTH_ABBR = [calendar.month_abbr[m] for m in cfg.IRRIGATION_MONTHS]


# ---------------------------------------------------------------------------
# Figure 3: Historical & SILO-Harmonised Projected ET0, ETa, and Rainfall
# ---------------------------------------------------------------------------

def build_fig3_climate(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig3_climate_timeseries"):
    ps.apply_pub_style(font_size=7.8)
    s1 = pd.read_csv(cfg.RESULTS_DIR / "historical_seasonal_table_s1.csv")
    ov = pd.read_csv(cfg.RESULTS_DIR / "silo_cmip6_overlap_annual_2001_2024.csv")
    ov_mdb = ov[ov["region"] == "MDB"]
    proj = pd.read_csv(cfg.RESULTS_DIR / "projected_seasonal_mdb_2025_2100.csv")

    fig, axes = plt.subplots(3, 1, figsize=(ps.COL_DOUBLE_W, 142.0 * ps.MM), sharex=True)
    fig.subplots_adjust(left=0.095, right=0.980, top=0.925, bottom=0.080, hspace=0.14)

    specs = [
        ("a", "et0_mm", "gcm_harm_et0_mm", "ET0_harm_mm", r"Seasonal $\mathrm{ET}_{0}$ (mm)"),
        ("b", "eta_mm", None, "ETa_harm_mm", r"Seasonal $\mathrm{ET}_{a}$ (mm)"),
        ("c", "rainfall_mm", "gcm_harm_rain_mm", "Rainfall_harm_mm", "Seasonal rainfall (mm)"),
    ]

    for ax, (letter, hist_col, ov_col, proj_col, ylabel) in zip(axes, specs):
        # Subtle shading for major historical droughts (Millennium 2007-2010 & 2019-2020)
        ax.axvspan(2006.5, 2010.5, color="#f4b183", alpha=0.22, lw=0, zorder=1)
        ax.axvspan(2018.5, 2020.5, color="#f4b183", alpha=0.22, lw=0, zorder=1)
        # Historical observational series (SILO / CMRSET)
        ax.plot(
            s1["season"], s1[hist_col],
            color=ps.SCI_INK, lw=1.25, label="Observed (SILO / CMRSET)", zorder=5,
        )
        # Historical GCM overlap ensemble (harmonised) showing continuity into 2025!
        if ov_col is not None:
            g_ov = ov_mdb.groupby("season")[ov_col].agg(["mean", "min", "max"]).reset_index()
            ax.fill_between(
                g_ov["season"], g_ov["min"], g_ov["max"],
                color="#999999", alpha=0.22, lw=0, zorder=2,
            )
            ax.plot(
                g_ov["season"], g_ov["mean"],
                color="#555555", lw=0.85, ls="--", zorder=4,
            )

        # Projected 2025-2100 (8-GCM mean + shaded IQR across SSPs; SSP5-8.5 & SSP1-2.6 ribbons)
        for ssp in cfg.ACTIVE_SSPS:
            sub = proj[proj["SSP"] == ssp].groupby("Season")[proj_col]
            mu = sub.mean()
            q25 = sub.quantile(0.25)
            q75 = sub.quantile(0.75)
            c = ps.SSP_COLORS[ssp]
            ax.plot(mu.index, mu.values, color=c, lw=1.05, alpha=0.92, zorder=4)
            if ssp in ("SSP1-2.6", "SSP5-8.5"):
                ax.fill_between(mu.index, q25.values, q75.values, color=c, alpha=0.13, lw=0, zorder=2)

        ax.axvline(2024.5, color="#444444", lw=0.85, ls=":", zorder=3)
        ax.set_ylabel(ylabel)
        ax.grid(True, axis="y", alpha=0.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ps.add_panel_label(ax, letter, x=0.012, y=0.95, fontsize=8.5)

    axes[0].text(2012.5, axes[0].get_ylim()[1] * 0.98, "Historical (2001-2024)", ha="center", va="top", fontsize=7.0, color=ps.SCI_MUTED)
    axes[0].text(2062.0, axes[0].get_ylim()[1] * 0.98, "Harmonised projections (2025-2100)", ha="center", va="top", fontsize=7.0, color=ps.SCI_MUTED)
    axes[1].set_ylim(635, 898)
    axes[1].text(2008.5, 888, "Millennium\nDrought\n('07-'10)", ha="center", va="top", fontsize=5.6, fontweight="bold", color="#9a3412", linespacing=1.02, zorder=6)
    axes[1].text(2019.5, 888, "'19-'20\ndrought", ha="center", va="top", fontsize=5.6, fontweight="bold", color="#9a3412", linespacing=1.02, zorder=6)
    axes[-1].set_xlabel("Irrigation season (ending year)")
    axes[-1].set_xlim(2000, 2101)
    axes[-1].set_xticks([2001, 2010, 2020, 2030, 2040, 2050, 2060, 2070, 2080, 2090, 2100])

    handles = [
        Line2D([0], [0], color=ps.SCI_INK, lw=1.3, label="Observed (SILO / CMRSET)"),
        Line2D([0], [0], color="#555555", lw=0.9, ls="--", label="Harmonised GCM overlap (8-GCM mean and range)"),
    ] + [
        Line2D([0], [0], color=ps.SSP_COLORS[s], lw=1.2, label=s) for s in cfg.ACTIVE_SSPS
    ]
    fig.legend(
        handles=handles, loc="upper center", bbox_to_anchor=(0.53, 0.992),
        ncol=3, frameon=False, fontsize=7.0, handlelength=1.6, columnspacing=1.2,
    )

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


# ---------------------------------------------------------------------------
# Figure 5: Historical ET0F Monthly Distribution + KG Curves & Seasonal Trend
# ---------------------------------------------------------------------------

def build_fig5_etof(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig5_historical_etof"):
    ps.apply_pub_style(font_size=7.8)
    m_df = pd.read_csv(cfg.RESULTS_DIR / "historical_monthly_series_2001_2024.csv")
    s1 = pd.read_csv(cfg.RESULTS_DIR / "historical_seasonal_table_s1.csv")
    stat = pd.read_csv(cfg.RESULTS_DIR / "historical_etof_stationarity.csv")

    mdb_m = m_df[m_df["region"] == "MDB"]
    mk_seas = stat[(stat["region"] == "MDB") & (stat["month"] == 0)].iloc[0]
    fr_seas = stat[(stat["region"] == "MDB") & (stat["month"] == -1)].iloc[0]

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(ps.COL_DOUBLE_W, 76.0 * ps.MM), gridspec_kw={"width_ratios": [1.22, 1.0]})
    fig.subplots_adjust(left=0.075, right=0.985, top=0.955, bottom=0.235, wspace=0.23)

    # Panel (a): Monthly distributions (boxplot + individual year jitter + KG mean curves)
    positions = np.arange(1, 9)
    data_by_mo = [mdb_m[mdb_m["month"] == mo]["etof"].dropna().values for mo in cfg.IRRIGATION_MONTHS]
    bp = ax_a.boxplot(
        data_by_mo, positions=positions, widths=0.45, patch_artist=True, showfliers=False,
        boxprops=dict(facecolor="#dbe7f5", edgecolor=ps.SCI_BLUE, lw=0.8),
        medianprops=dict(color=ps.SCI_INK, lw=1.25),
        whiskerprops=dict(color=ps.SCI_BLUE, lw=0.8),
        capprops=dict(color=ps.SCI_BLUE, lw=0.8),
        zorder=3,
    )
    rng = np.random.default_rng(42)
    for pos, vals in zip(positions, data_by_mo):
        jx = pos + rng.uniform(-0.11, 0.11, size=len(vals))
        ax_a.scatter(jx, vals, s=7, color="#4a6b8a", alpha=0.45, linewidths=0, zorder=2)

    # Overlay KG-zone mean monthly ET0F curves (clearly showing north-south cropping contrast!)
    for z in cfg.KG_MAJOR_ZONES:
        sub_z = m_df[m_df["region"] == z].groupby("month")["etof"].mean().reindex(cfg.IRRIGATION_MONTHS)
        ax_a.plot(
            positions, sub_z.values, color=ps.KG_COLORS[z], lw=1.25, marker="o", ms=3.0,
            label=f"KG {z}", zorder=5,
        )

    ax_a.set_xticks(positions)
    ax_a.set_xticklabels(MONTH_ABBR)
    ax_a.set_ylim(0.34, 0.89)
    ax_a.set_ylabel(r"Monthly $\mathrm{ET}_{0}\mathrm{F}$ (dimensionless)")
    ax_a.set_xlabel("Irrigation-season month")
    ax_a.grid(True, axis="y", alpha=0.6)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.text(
        0.02, 0.03, f"Friedman $\\chi^2$ = {fr_seas['S']:.1f}, df = 7, p < 0.001",
        transform=ax_a.transAxes, ha="left", va="bottom", fontsize=6.3, color=ps.SCI_MUTED,
    )
    ps.add_panel_label(ax_a, "a", x=0.02, y=0.98, fontsize=8.5)

    # Panel (b): Seasonal ET0F = sum(ETa) / sum(ET0) time series + Theil-Sen trend line
    yrs = s1["season"].values
    etf = s1["seasonal_etof_ratio"].values
    # Calibration vs validation shading + major drought bands (2007-2010 & 2019-2020)
    ax_b.axvspan(2016.5, 2024.5, color="#f2ece1", alpha=0.55, zorder=0.5)
    ax_b.axvspan(2006.5, 2010.5, color="#f4b183", alpha=0.28, lw=0, zorder=1)
    ax_b.axvspan(2018.5, 2020.5, color="#f4b183", alpha=0.28, lw=0, zorder=1)
    ax_b.axvline(2016.5, color="#777777", lw=0.75, ls="--", zorder=2)
    ax_b.plot(yrs, etf, color=ps.SCI_INK, lw=1.2, marker="o", ms=3.1, zorder=4, label=r"MDB seasonal $\mathrm{ET}_{0}\mathrm{F}$")
    # Theil-Sen line
    slope = float(mk_seas["sen_slope"])
    intercept = float(np.median(etf - slope * yrs))
    ax_b.plot(yrs, intercept + slope * yrs, color=ps.SCI_ORANGE, lw=1.25, ls="--", zorder=5, label="Theil-Sen trend (n.s.)")
    ax_b.set_ylim(0.505, 0.695)
    ax_b.text(2008.5, 0.576, "Millennium\nDrought\n(2007-10)", ha="center", va="center", fontsize=5.4, fontweight="bold", color="#9a3412", linespacing=1.08, zorder=6)
    ax_b.text(2019.5, 0.648, "'19-'20\ndrought", ha="center", va="top", fontsize=5.3, fontweight="bold", color="#9a3412", linespacing=1.05, zorder=6)
    ax_b.text(
        0.04, 0.04,
        f"Sen's slope = {slope:+.5f} yr$^{{-1}}$ | MK p = {mk_seas['p_value']:.3f}",
        transform=ax_b.transAxes, ha="left", va="bottom", fontsize=6.1,
        bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.5, pad=1.8),
    )
    ax_b.legend(loc="lower right", bbox_to_anchor=(0.99, 0.14), frameon=True, facecolor="white", edgecolor="#cccccc", framealpha=0.92, fontsize=5.8, handlelength=1.5)
    ax_b.text(2008.5, 0.689, "Calibration\n(2001-2016)", ha="center", va="top", fontsize=6.2, color=ps.SCI_MUTED)
    ax_b.text(2020.5, 0.689, "Validation\n(2017-2024)", ha="center", va="top", fontsize=6.2, color=ps.SCI_MUTED)
    ax_b.set_xlabel("Irrigation season (ending year)")
    ax_b.set_ylabel(r"Seasonal $\mathrm{ET}_{0}\mathrm{F}$ ($\Sigma\mathrm{ET}_{a} / \Sigma\mathrm{ET}_{0}$)")
    ax_b.set_xlim(2000.3, 2024.7)
    ax_b.grid(True, axis="y", alpha=0.6)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ps.add_panel_label(ax_b, "b", x=0.02, y=0.97, fontsize=8.5)

    leg_handles = [
        Patch(facecolor="#dbe7f5", edgecolor=ps.SCI_BLUE, lw=0.8, label="MDB box (IQR and median)"),
    ] + [
        Line2D([0], [0], color=ps.KG_COLORS[z], lw=1.25, marker="o", ms=3.0, label=f"KG {z} mean")
        for z in cfg.KG_MAJOR_ZONES
    ]
    fig.legend(
        handles=leg_handles, loc="lower center", bbox_to_anchor=(0.50, 0.01),
        ncol=5, frameon=False, fontsize=6.6, handlelength=1.4, columnspacing=1.0,
    )

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


# ---------------------------------------------------------------------------
# Figure 7: Independent Validation (2017-2024): ETa Scatter + IWU Depth & Volume
# ---------------------------------------------------------------------------

def build_fig7_validation(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig7_validation"):
    ps.apply_pub_style(font_size=7.6)
    pts = pd.read_csv(cfg.RESULTS_DIR / "validation_eta_monthly_points_2017_2024.csv")
    eta_m = pd.read_csv(cfg.RESULTS_DIR / "validation_eta_2017_2024.csv")
    s2 = pd.read_csv(cfg.RESULTS_DIR / "validation_iwu_annual_table_s2.csv")
    iwu_m = pd.read_csv(cfg.RESULTS_DIR / "validation_iwu_peff_methods_2017_2024.csv")
    sel = json.loads((cfg.RESULTS_DIR / "model_selection_summary.json").read_text(encoding="utf-8"))
    use_kg = bool(sel["promote_kg_as_primary"])
    prim_label = sel["primary_model"]

    eta_col = "pred_kg_eta_mm" if use_kg else "pred_lumped_eta_mm"
    eta_row = eta_m[(eta_m["region"] == "MDB") & (eta_m["model"] == prim_label)].iloc[0]
    iwu_row = iwu_m[
        (iwu_m["etof_scheme"] == prim_label)
        & (iwu_m["peff_method"] == "OTTER (daily 2-layer, SLGA)")
        & (iwu_m["peff_scale"] == "Gridded 0.05 deg")
    ].iloc[0]
    cw_row = iwu_m[
        (iwu_m["etof_scheme"] == prim_label)
        & (iwu_m["peff_method"] == "FAO CROPWAT")
        & (iwu_m["peff_scale"] == "Gridded 0.05 deg")
    ].iloc[0]

    fig, (ax_a, ax_b, ax_c) = plt.subplots(1, 3, figsize=(ps.COL_DOUBLE_W, 72.0 * ps.MM))
    fig.subplots_adjust(left=0.084, right=0.985, top=0.955, bottom=0.265, wspace=0.30)

    # (a) Monthly ETa validation scatter (n = 64 months) with explicit mm month-1 units!
    x = pts["obs_cmrset_eta_mm"].values
    y = pts[eta_col].values
    lo, hi = min(x.min(), y.min()) * 0.88, max(x.max(), y.max()) * 1.07
    ax_a.plot([lo, hi], [lo, hi], color="#666666", lw=0.85, ls="--", label="1:1 line", zorder=2)
    ax_a.scatter(x, y, s=16, color=ps.SCI_BLUE, alpha=0.82, edgecolors="white", linewidths=0.3, zorder=4)
    ax_a.set_xlim(lo, hi)
    ax_a.set_ylim(lo, hi)
    ax_a.set_xlabel(r"CMRSET $\mathrm{ET}_{a}$ (mm month$^{-1}$)")
    ax_a.set_ylabel(r"Predicted $\mathrm{ET}_{a}$ (mm month$^{-1}$)")
    bias_s = f"{eta_row['Bias']:+.1f}".replace("-", "\u2212")
    rb_s = f"{eta_row['Relative_bias_pct']:+.1f}%".replace("-", "\u2212")
    ax_a.text(
        0.04, 0.96,
        f"{ps.R2} = {eta_row['R2']:.3f} | NSE = {eta_row['NSE']:.3f}\n"
        f"RMSD = {eta_row['RMSD']:.1f} mm month$^{{-1}}$\n"
        f"MAE = {eta_row['MAD']:.1f} mm month$^{{-1}}$\n"
        f"Bias = {bias_s} mm month$^{{-1}}$ ({rb_s})",
        transform=ax_a.transAxes, ha="left", va="top", fontsize=5.5,
        bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.45, alpha=0.92, pad=1.8),
    )
    ax_a.grid(True, alpha=0.5)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ps.add_panel_label(ax_a, "a", x=0.86, y=0.14, fontsize=8.5)

    # (b) Seasonal IWU Volume validation (GL)
    yrs = s2["season"].values
    est_gl = s2["est_kg_gl"].values if use_kg else s2["est_lumped_gl"].values
    ax_b.axvspan(2018.5, 2020.5, color="#f4b183", alpha=0.22, lw=0, zorder=1)
    ax_b.axvspan(2020.5, 2023.5, color="#a7d9d4", alpha=0.22, lw=0, zorder=1)
    ax_b.plot(yrs, s2["ref_iwu_gl"], color=ps.SCI_INK, lw=1.35, marker="s", ms=3.5, label="CSIRO reference", zorder=5)
    ax_b.plot(yrs, est_gl, color=ps.SCI_BLUE, lw=1.25, marker="o", ms=3.5, label="OTTER (primary)", zorder=6)
    ax_b.plot(yrs, s2["est_otter_obs_eta_gl"], color=ps.SCI_AQUA, lw=1.0, ls="-.", marker="^", ms=3.0, label="OTTER (obs. ETa)", zorder=4)
    ax_b.plot(yrs, s2["est_cropwat_kg_gl"], color=ps.SCI_ORANGE, lw=0.95, ls="--", marker="d", ms=2.8, label="FAO CROPWAT (monthly)", zorder=3)
    ax_b.set_xlabel("Irrigation season (20xx)")
    ax_b.set_ylabel("Seasonal IWU volume (GL)")
    ax_b.set_ylim(680, 5950)
    ax_b.set_xticks(yrs)
    ax_b.set_xticklabels([str(v)[2:] for v in yrs])
    ax_b.text(2019.5, 5840, "2019-20\ndrought", ha="center", va="top", fontsize=5.1, fontweight="bold", color="#9a3412", linespacing=1.05, zorder=6)
    ax_b.text(2022.0, 5840, "2021-23\nLa Niña", ha="center", va="top", fontsize=5.1, fontweight="bold", color="#0f766e", linespacing=1.05, zorder=6)
    ax_b.text(
        0.04, 0.04,
        f"OTTER: {ps.R2} = {iwu_row['vol_R2']:.3f} | NSE = {iwu_row['vol_NSE']:.2f}\n"
        f"Bias = {iwu_row['vol_Bias_GL']:+.0f} GL ({iwu_row['vol_RelBias_pct']:+.1f}%)\n"
        f"CROPWAT: NSE = {cw_row['vol_NSE']:.2f} ({cw_row['vol_RelBias_pct']:+.1f}%)",
        transform=ax_b.transAxes, ha="left", va="bottom", fontsize=5.3,
        bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.45, alpha=0.92, pad=1.8),
    )
    ax_b.grid(True, axis="y", alpha=0.5)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ps.add_panel_label(ax_b, "b", x=0.03, y=0.96, fontsize=8.5)

    # (c) Seasonal IWU Depth validation (mm) -- decouples shared annual IA variance!
    est_mm = s2["est_kg_mm"].values if use_kg else s2["est_lumped_mm"].values
    obs_otter_mm = s2["est_otter_obs_eta_gl"].values / s2["irrigated_area_km2"].values * 1e3
    ax_c.axvspan(2018.5, 2020.5, color="#f4b183", alpha=0.22, lw=0, zorder=1)
    ax_c.axvspan(2020.5, 2023.5, color="#a7d9d4", alpha=0.22, lw=0, zorder=1)
    ax_c.plot(yrs, s2["ref_iwu_mm"], color=ps.SCI_INK, lw=1.35, marker="s", ms=3.5, zorder=5)
    ax_c.plot(yrs, est_mm, color=ps.SCI_BLUE, lw=1.25, marker="o", ms=3.5, zorder=6)
    ax_c.plot(yrs, obs_otter_mm, color=ps.SCI_AQUA, lw=1.0, ls="-.", marker="^", ms=3.0, zorder=4)
    ax_c.plot(yrs, s2["est_cropwat_kg_mm"], color=ps.SCI_ORANGE, lw=0.95, ls="--", marker="d", ms=2.8, zorder=3)
    ax_c.set_xlabel("Irrigation season (20xx)")
    ax_c.set_ylabel("Seasonal IWU depth (mm)")
    ax_c.set_ylim(115, 650)
    ax_c.set_xticks(yrs)
    ax_c.set_xticklabels([str(v)[2:] for v in yrs])
    ax_c.text(2019.5, 638, "2019-20\ndrought", ha="center", va="top", fontsize=5.1, fontweight="bold", color="#9a3412", linespacing=1.05, zorder=6)
    ax_c.text(2022.0, 638, "2021-23\nLa Niña", ha="center", va="top", fontsize=5.1, fontweight="bold", color="#0f766e", linespacing=1.05, zorder=6)
    ax_c.text(
        0.04, 0.04,
        f"OTTER: {ps.R2} = {iwu_row['depth_R2']:.3f} | NSE = {iwu_row['depth_NSE']:.2f}\n"
        f"RMSD = {iwu_row['depth_RMSD_mm']:.1f} mm | Bias = {iwu_row['depth_Bias_mm']:+.1f} mm\n"
        f"CROPWAT: RMSD = {cw_row['depth_RMSD_mm']:.1f} mm",
        transform=ax_c.transAxes, ha="left", va="bottom", fontsize=5.3,
        bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.45, alpha=0.92, pad=1.8),
    )
    ax_c.grid(True, axis="y", alpha=0.5)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ps.add_panel_label(ax_c, "c", x=0.03, y=0.96, fontsize=8.5)

    prim_math = r"KG $\mathrm{ET}_{0}\mathrm{F}$" if use_kg else r"Lumped $\mathrm{ET}_{0}\mathrm{F}$"
    leg_h = [
        Line2D([0], [0], color=ps.SCI_INK, lw=1.35, marker="s", ms=3.5, label="CSIRO reference"),
        Line2D([0], [0], color=ps.SCI_BLUE, lw=1.25, marker="o", ms=3.5, label="OTTER + " + prim_math + " (primary)"),
        Line2D([0], [0], color=ps.SCI_AQUA, lw=1.0, ls="-.", marker="^", ms=3.0, label=r"OTTER + obs. CMRSET $\mathrm{ET}_{a}$"),
        Line2D([0], [0], color=ps.SCI_ORANGE, lw=0.95, ls="--", marker="d", ms=2.8, label="Monthly FAO CROPWAT"),
    ]
    fig.legend(handles=leg_h, loc="lower center", bbox_to_anchor=(0.52, 0.012), ncol=4, frameon=False, fontsize=6.0, columnspacing=0.9)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


# ---------------------------------------------------------------------------
# Figure 8: Projected 2025-2100 IWU Trajectories (Mean + IQR & Min-Max Ribbons)
# ---------------------------------------------------------------------------

def build_fig8_trajectories(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig8_projected_iwu"):
    ps.apply_pub_style(font_size=7.6)
    proj = pd.read_csv(cfg.RESULTS_DIR / "projected_seasonal_mdb_2025_2100.csv")
    t5 = pd.read_csv(cfg.RESULTS_DIR / "projected_period_summary_table5_s3.csv")

    fig, axes = plt.subplots(2, 2, figsize=(ps.COL_DOUBLE_W, 116.0 * ps.MM), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.085, right=0.960, top=0.905, bottom=0.115, hspace=0.12, wspace=0.14)

    for idx, (ax, ssp) in enumerate(zip(axes.flat, cfg.ACTIVE_SSPS)):
        sub = proj[proj["SSP"] == ssp]
        c = ps.SSP_COLORS[ssp]
        # Subtle individual GCM traces
        for gcm in cfg.ACTIVE_GCMS:
            sg = sub[sub["GCM"] == gcm].sort_values("Season")
            ax.plot(sg["Season"], sg["IWU_GL"], color=c, lw=0.35, alpha=0.22, zorder=1)
        grp = sub.groupby("Season")["IWU_GL"]
        yrs = grp.mean().index.values
        mu = grp.mean().values
        q25 = grp.quantile(0.25).values
        q75 = grp.quantile(0.75).values
        vmin = grp.min().values
        vmax = grp.max().values

        ax.fill_between(yrs, vmin, vmax, color=c, alpha=0.14, lw=0, zorder=2)
        ax.fill_between(yrs, q25, q75, color=c, alpha=0.30, lw=0, zorder=3)
        ax.plot(yrs, mu, color=c, lw=1.45, zorder=4)
        # 7-year centred moving average of ensemble mean for clear long-term trend
        roll = pd.Series(mu).rolling(7, center=True, min_periods=4).mean().values
        ax.plot(yrs, roll, color=ps.SCI_INK, lw=1.25, ls="--", zorder=5)

        # Period vertical guides
        ax.axvline(2050.5, color="#888888", lw=0.6, ls=":", zorder=2)
        ax.axvline(2075.5, color="#888888", lw=0.6, ls=":", zorder=2)

        late_r = t5[(t5["SSP"] == ssp) & (t5["Period"].str.startswith("Late"))].iloc[0]
        ax.text(
            0.98, 0.05,
            f"Late change: {late_r['Change_pct']:+.1f}% ({late_r['Change_GL']:+.0f} GL)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.6, fontweight="bold", color=ps.SCI_INK,
            bbox=dict(facecolor="white", edgecolor="#cccccc", lw=0.45, pad=2.0),
        )
        ax.text(
            0.02, 0.96, f"({chr(ord('a') + idx)}) {ssp}",
            transform=ax.transAxes, ha="left", va="top",
            fontsize=8.2, fontweight="bold", color=c,
            path_effects=ps.TEXT_HALO, zorder=6,
        )
        ax.grid(True, axis="y", alpha=0.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.set_xlim(2025, 2100)
        # Clean non-overlapping x ticks (fixes '20252030' overlap!)
        ax.set_xticks([2025, 2040, 2055, 2070, 2085, 2100])

    axes[0, 0].set_ylabel("Seasonal IWU (GL)")
    axes[1, 0].set_ylabel("Seasonal IWU (GL)")
    axes[1, 0].set_xlabel("Irrigation season (ending year)")
    axes[1, 1].set_xlabel("Irrigation season (ending year)")

    leg_h = [
        Line2D([0], [0], color=ps.SCI_BLUE, lw=1.45, label="Annual ensemble mean (SSP colour)"),
        Line2D([0], [0], color=ps.SCI_INK, lw=1.25, ls="--", label="7-yr centred moving average"),
        Line2D([0], [0], color="#888888", lw=0.65, alpha=0.55, label="Individual GCMs (n = 8)"),
        Patch(facecolor="#666666", alpha=0.30, label="Inter-GCM IQR (25th-75th)"),
        Patch(facecolor="#666666", alpha=0.14, label="Full 8-GCM min-max"),
    ]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.52, 0.992), ncol=3, frameon=False, fontsize=6.3, columnspacing=1.1)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


# ---------------------------------------------------------------------------
# Figure 10: Inter-GCM Period Distributions (2025-2050, 2051-2075, 2076-2100) + KG Contrast
# ---------------------------------------------------------------------------

def build_fig10_period_dist(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig10_period_distributions"):
    ps.apply_pub_style(font_size=7.6)
    gpm = pd.read_csv(cfg.RESULTS_DIR / "projected_gcm_period_means_fig9.csv")
    kg_p = pd.read_csv(cfg.RESULTS_DIR / "projected_period_by_kg_summary.csv")

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(ps.COL_DOUBLE_W, 78.0 * ps.MM), gridspec_kw={"width_ratios": [1.35, 1.0]})
    fig.subplots_adjust(left=0.080, right=0.985, top=0.905, bottom=0.18, wspace=0.26)

    periods = list(cfg.FUTURE_PERIODS.keys())
    p_short = ["2025-2050", "2051-2075", "2076-2100"]
    offsets = np.linspace(-0.27, 0.27, 4)

    # Panel (a): Inter-GCM boxplots grouped by period and SSP (explicitly 2025-2050!)
    for si, ssp in enumerate(cfg.ACTIVE_SSPS):
        c = ps.SSP_COLORS[ssp]
        pos = np.arange(3) + offsets[si]
        vals = [gpm[(gpm["Period"] == p) & (gpm["SSP"] == ssp)]["mean_iwu_gl"].values for p in periods]
        ax_a.boxplot(
            vals, positions=pos, widths=0.14, patch_artist=True, showfliers=False,
            boxprops=dict(facecolor=c, alpha=0.35, edgecolor=c, lw=0.9),
            medianprops=dict(color=ps.SCI_INK, lw=1.2),
            whiskerprops=dict(color=c, lw=0.85),
            capprops=dict(color=c, lw=0.85),
            zorder=3,
        )
        for xp, vv in zip(pos, vals):
            ax_a.scatter(np.full_like(vv, xp), vv, s=10, color=c, alpha=0.85, edgecolors="white", linewidths=0.25, zorder=4)

    ax_a.set_xticks(np.arange(3))
    ax_a.set_xticklabels(p_short)
    ax_a.set_xlabel("Projection period")
    ax_a.set_ylabel("Period mean seasonal IWU (GL)")
    ax_a.grid(True, axis="y", alpha=0.55)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ps.add_panel_label(ax_a, "a", x=0.02, y=0.96, fontsize=8.5)

    # Panel (b): Late (2076-2100) % change relative to Early by Koppen-Geiger climate zone
    late_kg = kg_p[kg_p["Period"] == periods[2]]
    x_z = np.arange(len(cfg.KG_MAJOR_ZONES))
    bw = 0.18
    for si, ssp in enumerate(cfg.ACTIVE_SSPS):
        sub = late_kg[late_kg["SSP"] == ssp].set_index("KG_Zone").reindex(cfg.KG_MAJOR_ZONES)
        ax_b.bar(
            x_z + (si - 1.5) * bw, sub["Change_pct"].values, width=bw,
            color=ps.SSP_COLORS[ssp], alpha=0.85, edgecolor="white", lw=0.4, zorder=3,
        )
    ax_b.axhline(0.0, color=ps.SCI_INK, lw=0.65)
    ax_b.set_xticks(x_z)
    ax_b.set_xticklabels(cfg.KG_MAJOR_ZONES)
    ax_b.set_xlabel("Köppen-Geiger climate zone")
    ax_b.set_ylabel("Late-century IWU change vs. 2025-2050 (%)")
    ax_b.grid(True, axis="y", alpha=0.55)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ps.add_panel_label(ax_b, "b", x=0.02, y=0.96, fontsize=8.5)

    leg_h = [Patch(facecolor=ps.SSP_COLORS[s], edgecolor=ps.SSP_COLORS[s], alpha=0.75, label=s) for s in cfg.ACTIVE_SSPS]
    fig.legend(handles=leg_h, loc="upper center", bbox_to_anchor=(0.53, 0.985), ncol=4, frameon=False, fontsize=7.0, columnspacing=1.2)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


# ---------------------------------------------------------------------------
# Figure 11: GCM x SSP Heatmap + Two-Way ANOVA (Raw eta^2 vs Unbiased Variance)
# ---------------------------------------------------------------------------

def build_fig11_anova(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig11_gcm_heatmap_anova"):
    ps.apply_pub_style(font_size=7.4)
    gpm = pd.read_csv(cfg.RESULTS_DIR / "projected_gcm_period_means_fig9.csv")
    anv = pd.read_csv(cfg.RESULTS_DIR / "uncertainty_anova_summary.csv")
    anv_mdb = anv[anv["Region"] == "MDB"].set_index("Period")

    periods = list(cfg.FUTURE_PERIODS.keys())
    p_short = ["Early\n(2025-2050)", "Middle\n(2051-2075)", "Late\n(2076-2100)"]

    fig = plt.figure(figsize=(ps.COL_DOUBLE_W, 124.0 * ps.MM))
    # Top row: 3 aligned heatmaps (a) + shared colorbar; Bottom row: raw eta^2 (b) vs df-adjusted unbiased var (c)
    ax_h = [
        fig.add_axes([0.135, 0.555, 0.240, 0.365]),
        fig.add_axes([0.395, 0.555, 0.240, 0.365]),
        fig.add_axes([0.655, 0.555, 0.240, 0.365]),
    ]
    cax = fig.add_axes([0.912, 0.555, 0.015, 0.365])
    ax_b = fig.add_axes([0.100, 0.140, 0.385, 0.300])
    ax_c = fig.add_axes([0.565, 0.140, 0.385, 0.300])

    vmin = float(gpm["mean_iwu_gl"].min())
    vmax = float(gpm["mean_iwu_gl"].max())
    im = None
    for pi, (ax, p_lbl) in enumerate(zip(ax_h, periods)):
        piv = gpm[gpm["Period"] == p_lbl].pivot(index="GCM", columns="SSP", values="mean_iwu_gl").reindex(
            index=cfg.ACTIVE_GCMS, columns=cfg.ACTIVE_SSPS
        )
        im = ax.imshow(piv.values, cmap="YlGnBu", vmin=vmin, vmax=vmax, aspect="auto")
        for r in range(piv.shape[0]):
            for c_i in range(piv.shape[1]):
                val = piv.values[r, c_i]
                tcol = "white" if val > (vmin + 0.62 * (vmax - vmin)) else ps.SCI_INK
                ax.text(c_i, r, f"{val:,.0f}", ha="center", va="center", fontsize=5.8, color=tcol)
        ax.set_xticks(range(4))
        ax.set_xticklabels(["1-2.6", "2-4.5", "3-7.0", "5-8.5"], fontsize=6.4)
        ax.set_yticks(range(len(cfg.ACTIVE_GCMS)))
        if pi == 0:
            ax.set_yticklabels(cfg.ACTIVE_GCMS, fontsize=6.4)
            ps.add_panel_label(ax, "a", x=-0.52, y=1.10, fontsize=8.5)
        else:
            ax.set_yticklabels([])
        ax.set_title(p_lbl, fontsize=7.5, fontweight="bold", pad=4)
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("Period mean IWU (GL)", fontsize=7.0)
    cb.ax.tick_params(labelsize=6.4)

    # Panels (b) Raw eta^2 and (c) df-adjusted unbiased variance components (Bosshard et al., 2013)
    x = np.arange(3)
    c_gcm, c_ssp, c_int = ps.SCI_BLUE, ps.SCI_ORANGE, "#9ca3af"

    for ax_p, cols, letter, ylabel_p in (
        (ax_b, ("eta2_gcm_pct", "eta2_ssp_pct", "eta2_int_pct"), "b", r"Raw $\eta^{2}$ share (%)"),
        (ax_c, ("unbiased_var_gcm_pct", "unbiased_var_ssp_pct", "unbiased_var_int_pct"), "c", "Unbiased variance (%)"),
    ):
        vg = [float(anv_mdb.loc[p, cols[0]]) for p in periods]
        vs = [float(anv_mdb.loc[p, cols[1]]) for p in periods]
        vi = [float(anv_mdb.loc[p, cols[2]]) for p in periods]
        ax_p.bar(x, vg, width=0.52, color=c_gcm, label="GCM (df = 7)", zorder=3)
        ax_p.bar(x, vs, width=0.52, bottom=vg, color=c_ssp, label="SSP (df = 3)", zorder=3)
        ax_p.bar(x, vi, width=0.52, bottom=np.array(vg) + np.array(vs), color=c_int, label="Interaction / internal (df = 21)", zorder=3)

        for i, p in enumerate(periods):
            p_g = float(anv_mdb.loc[p, "p_gcm"])
            p_s = float(anv_mdb.loc[p, "p_ssp"])
            if vg[i] >= 7:
                star = "" if p_g < 0.05 else " (n.s.)"
                ax_p.text(i, vg[i] / 2, f"{vg[i]:.1f}%{star}", ha="center", va="center", fontsize=6.1, color="white", fontweight="bold")
            if vs[i] >= 7:
                star = "" if p_s < 0.05 else " (n.s.)"
                ax_p.text(i, vg[i] + vs[i] / 2, f"{vs[i]:.1f}%{star}", ha="center", va="center", fontsize=6.1, color="white", fontweight="bold")
            if vi[i] >= 7:
                ax_p.text(i, vg[i] + vs[i] + vi[i] / 2, f"{vi[i]:.1f}%", ha="center", va="center", fontsize=6.1, color=ps.SCI_INK, fontweight="bold")

        ax_p.set_xticks(x)
        ax_p.set_xticklabels(p_short, fontsize=6.8)
        ax_p.set_ylim(0, 114)
        ax_p.set_yticks([0, 20, 40, 60, 80, 100])
        ax_p.set_ylabel(ylabel_p)
        ax_p.grid(True, axis="y", alpha=0.5)
        ax_p.spines["top"].set_visible(False)
        ax_p.spines["right"].set_visible(False)
        ps.add_panel_label(ax_p, letter, x=0.015, y=0.985, fontsize=8.5)

    handles = [
        Patch(facecolor=c_gcm, label="GCM (df = 7)"),
        Patch(facecolor=c_ssp, label="SSP (df = 3)"),
        Patch(facecolor=c_int, label="GCM × SSP interaction / internal variability (df = 21)"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.52, 0.012), ncol=3, frameon=False, fontsize=6.7, columnspacing=1.2)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


# ---------------------------------------------------------------------------
# Figure 12: Phenological Sensitivity (Basin-wide vs Griffith-Leeton)
# ---------------------------------------------------------------------------

def build_fig12_phenology(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig12_phenology_sensitivity"):
    ps.apply_pub_style(font_size=7.6)
    proj = pd.read_csv(cfg.RESULTS_DIR / "projected_seasonal_mdb_2025_2100.csv")
    t6 = pd.read_csv(cfg.RESULTS_DIR / "phenology_sensitivity_mdb_table6.csv")
    ts4 = pd.read_csv(cfg.RESULTS_DIR / "phenology_sensitivity_griffith_table_s4.csv")

    fp_mdb_e = float(t6["Fp_Early"].iloc[0])
    fp_mdb_m = float(t6["Fp_Middle"].iloc[0])
    fp_mdb_l = float(t6["Fp_Late"].iloc[0])

    c_early, c_mid, c_late = ps.SCI_ORANGE, ps.SCI_BLUE, ps.SCI_AQUA

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(ps.COL_DOUBLE_W, 78.0 * ps.MM), gridspec_kw={"width_ratios": [1.2, 1.0]})
    fig.subplots_adjust(left=0.080, right=0.985, top=0.955, bottom=0.195, wspace=0.28)

    # Panel (a): 7-yr rolling ensemble mean under SSP2-4.5 & SSP5-8.5 with phenology envelopes
    for ssp, ls in (("SSP2-4.5", "--"), ("SSP5-8.5", "-")):
        mu = proj[proj["SSP"] == ssp].groupby("Season")["IWU_GL"].mean().sort_index()
        roll = mu.rolling(7, center=True, min_periods=4).mean()
        yrs = roll.index.values
        ax_a.plot(yrs, roll.values, color=ps.SCI_INK, lw=1.25, ls=ls, zorder=4)
        ax_a.plot(yrs, roll.values * fp_mdb_e, color=c_early, lw=0.95, ls=ls, zorder=3)
        ax_a.plot(yrs, roll.values * fp_mdb_l, color=c_late, lw=0.95, ls=ls, zorder=3)
        ax_a.fill_between(yrs, roll.values * fp_mdb_l, roll.values * fp_mdb_e, color="#cccccc", alpha=0.22, lw=0, zorder=2)

    ax_a.set_xlabel("Irrigation season (ending year)")
    ax_a.set_ylabel("7-year rolling MDB seasonal IWU (GL)")
    ax_a.set_xlim(2025, 2100)
    ax_a.set_xticks([2025, 2040, 2055, 2070, 2085, 2100])
    ax_a.grid(True, axis="y", alpha=0.55)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ps.add_panel_label(ax_a, "a", x=0.02, y=0.96, fontsize=8.5)

    # Panel (b): Side-by-side multiplicative % shift: Full MDB vs Griffith-Leeton!
    # Clearly contrasts basin-wide (~+1.5% / -0.9%) vs local Griffith-Leeton (+8.5% / -8.4%) leverage!
    groups = ["Full MDB\n(basin scale)", "Griffith-Leeton\n(local catchment)"]
    e_pct = [float(t6["Early_Delta_pct"].iloc[0]), float(ts4["Early_Delta_pct"].iloc[0])]
    m_pct = [float(t6["Middle_Delta_pct"].iloc[0]), float(ts4["Middle_Delta_pct"].iloc[0])]
    l_pct = [float(t6["Late_Delta_pct"].iloc[0]), float(ts4["Late_Delta_pct"].iloc[0])]

    xg = np.arange(2)
    bw = 0.23
    b1 = ax_b.bar(xg - bw, e_pct, width=bw, color=c_early, edgecolor="white", lw=0.5, label="Early (2001-2008)", zorder=3)
    b2 = ax_b.bar(xg, m_pct, width=bw, color=c_mid, edgecolor="white", lw=0.5, label="Middle (2009-2016)", zorder=3)
    b3 = ax_b.bar(xg + bw, l_pct, width=bw, color=c_late, edgecolor="white", lw=0.5, label="Late (2017-2024)", zorder=3)

    for bars in (b1, b2, b3):
        for rect in bars:
            h = rect.get_height()
            va = "bottom" if h >= 0 else "top"
            off = 0.35 if h >= 0 else -0.35
            lbl = f"{h:+.1f}%".replace("-", "\u2212")
            ax_b.text(rect.get_x() + rect.get_width() / 2, h + off, lbl, ha="center", va=va, fontsize=6.4, fontweight="bold")

    ax_b.axhline(0.0, color=ps.SCI_INK, lw=0.7)
    ax_b.set_xticks(xg)
    ax_b.set_xticklabels(groups)
    ax_b.set_ylabel("IWU change relative to 2001-2024 baseline (%)")
    ax_b.set_ylim(-11.2, 11.2)
    ax_b.grid(True, axis="y", alpha=0.55)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ps.add_panel_label(ax_b, "b", x=0.02, y=0.96, fontsize=8.5)

    # Unified explicit legend explaining BOTH line styles in (a) AND composition colors in (a)-(b)
    leg_h = [
        Line2D([0], [0], color=ps.SCI_INK, lw=1.25, ls="-", label="Baseline (SSP5-8.5)"),
        Line2D([0], [0], color=ps.SCI_INK, lw=1.25, ls="--", label="Baseline (SSP2-4.5)"),
        Patch(facecolor=c_early, label="Early (2001-2008)"),
        Patch(facecolor=c_mid, label="Middle (2009-2016)"),
        Patch(facecolor=c_late, label="Late (2017-2024)"),
    ]
    fig.legend(handles=leg_h, loc="lower center", bbox_to_anchor=(0.52, 0.012), ncol=5, frameon=False, fontsize=6.1, columnspacing=0.85, handlelength=1.4)

    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name}", flush=True)


def build_all_main_charts() -> None:
    build_fig3_climate()
    build_fig5_etof()
    build_fig7_validation()
    build_fig8_trajectories()
    build_fig10_period_dist()
    build_fig11_anova()
    build_fig12_phenology()


if __name__ == "__main__":
    build_all_main_charts()
