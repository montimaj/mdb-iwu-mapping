"""Figure 2 (Workflow): Clean 4-tier pure-vector methodological schematic.

Uses a colorblind-safe 4-stage palette (sage-teal inputs, indigo harmonisation
and validation, amber projection and analysis, plum archive and management),
simplified to 8 crisp boxes with generous breathing room, orthogonal connectors,
and bold Arial Type 42 mathtext in all headings.
"""

from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from src import config as cfg
from src import plot_style as ps

FIG_W = ps.COL_DOUBLE_W
FIG_H = 112.0 * ps.MM

INK = ps.SCI_INK
MUTED = "#555555"
LINE = "#4a5568"

# CVD-safe 4-stage MDB palette
STAGE_STYLES = {
    "inputs": ("#e6f4f0", "#267a6b", "#185248"),     # sage-teal
    "harmonise": ("#eaeff9", "#3f5896", "#273a6b"),  # slate-indigo
    "project": ("#fcf3e3", "#b8741c", "#7c4c0e"),    # warm amber-ochre
    "outputs": ("#f2ebf7", "#6f4987", "#4a2e5c"),    # deep plum
}

L, RIGHT = 0.140, 0.982
FULL = RIGHT - L


def _box(ax, x, y, w, h, title, detail, *, stage: str, fs_t=7.8, fs_d=6.5):
    fill, edge, title_col = STAGE_STYLES[stage]
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.004,rounding_size=0.012",
            linewidth=1.05,
            edgecolor=edge,
            facecolor=fill,
            zorder=3,
        )
    )
    ax.text(
        x + w / 2.0,
        y + h - 0.016,
        title,
        ha="center",
        va="top",
        fontsize=fs_t,
        fontweight="bold",
        color=title_col,
        zorder=4,
    )
    ax.text(
        x + w / 2.0,
        y + h - 0.056,
        detail,
        ha="center",
        va="top",
        fontsize=fs_d,
        color=INK,
        linespacing=1.40,
        zorder=4,
    )


def _bus(ax, xs_in, y_top, y_bus, xs_out, y_bot):
    for x in xs_in:
        ax.plot([x, x], [y_top, y_bus], color=LINE, lw=0.95, zorder=2)
    all_x = list(xs_in) + list(xs_out)
    ax.plot([min(all_x), max(all_x)], [y_bus, y_bus], color=LINE, lw=0.95, zorder=2)
    for xo in xs_out:
        ax.add_patch(
            FancyArrowPatch(
                (xo, y_bus),
                (xo, y_bot),
                arrowstyle="-|>",
                mutation_scale=9.0,
                lw=0.95,
                color=LINE,
                shrinkA=0,
                shrinkB=1.5,
                zorder=2,
            )
        )


def _lane(ax, y_mid, num_lbl, stage: str):
    _, edge, title_col = STAGE_STYLES[stage]
    ax.text(
        L - 0.018,
        y_mid,
        num_lbl,
        ha="right",
        va="center",
        fontsize=7.3,
        fontweight="bold",
        color=title_col,
        linespacing=1.25,
    )
    # Subtle stage accent bar beside lane label
    ax.plot([L - 0.009, L - 0.009], [y_mid - 0.048, y_mid + 0.048], color=edge, lw=2.0, solid_capstyle="round")


def build_workflow(out_dir=cfg.FIGURES_OUT_DIR, stem="Fig2_workflow"):
    ps.apply_pub_style(font_size=8.0)
    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    gap_x = 0.018

    # -----------------------------------------------------------------------
    # Tier 1: Upstream Inputs (3 clean boxes)
    # -----------------------------------------------------------------------
    y1, h1 = 0.785, 0.185
    _lane(ax, y1 + h1 / 2, "1. Datasets\n(2000-2100)", "inputs")
    w1 = (FULL - 2 * gap_x) / 3.0
    xs1 = [L + i * (w1 + gap_x) for i in range(3)]

    _box(
        ax, xs1[0], y1, w1, h1,
        r"Historical EO and Climate",
        r"CMRSET v2.2 30 m $\mathrm{ET}_{a}$ (GEE, 12-mo)" + "\n"
        + r"SILO 5 km daily ASCE/FAO-56 $\mathrm{ET}_{0}$, $P$" + "\n"
        + "24 seasons (2000-2024)",
        stage="inputs",
    )
    _box(
        ax, xs1[1], y1, w1, h1,
        "Irrigated Extent, Soils, and DEM",
        "CSIRO Coll. 73785 30 m classes and IWU\n"
        "SLGA 6-depth soils, MERIT DEM, HWSD v2\n"
        "Beck et al. (2023) 1 km KG zones",
        stage="inputs",
    )
    _box(
        ax, xs1[2], y1, w1, h1,
        "NASA NEX-GDDP-CMIP6",
        r"0.25° daily $T_{\max}$, $T_{\min}$, $R_{s}$, $q$, $u_{10}$, $P$" + "\n"
        r"8 GCMs $\times$ 4 SSPs (no CESM2)" + "\n"
        "Overlap (2000-2024) and future (2023-2100)",
        stage="inputs",
    )

    # -----------------------------------------------------------------------
    # Tier 2: Harmonisation and Reference Validation (2 crisp boxes)
    # -----------------------------------------------------------------------
    y2, h2 = 0.520, 0.190
    _lane(ax, y2 + h2 / 2, "2. Harmonise\nand Validate", "harmonise")
    w2 = (FULL - gap_x) / 2.0
    xs2 = [L, L + w2 + gap_x]

    _box(
        ax, xs2[0], y2, w2, h2,
        r"Area Aggregation, $\mathbf{ET_{0}F}$, and OTTER Validation",
        r"Exact geodesic aggregation (30 m $\rightarrow$ 0.05° and 0.25°)" + "\n"
        r"12-mo KG $\mathrm{ET}_{0}\mathrm{F}$ (2001-2016 cal. $\rightarrow$ 2017-2024 val.)" + "\n"
        r"Continuous daily OTTER v1.0.1 vs. 6 $P_{\mathrm{eff}}$ methods",
        stage="harmonise",
    )
    _box(
        ax, xs2[1], y2, w2, h2,
        r"ASCE-PM $\mathbf{ET_{0}}$ and SILO Quantile Harmonisation",
        r"ASCE-EWRI (2005, 2025) PM $\mathrm{ET}_{0}$ (openet-refet-gee, refet)" + "\n"
        r"Rain-conserving calendar mapping + MERIT elevation" + "\n"
        "Ensemble-pooled quantile scaling (2001-2014 fit; 2015-2024 check)",
        stage="harmonise",
    )

    # Symmetric orthogonal bus Tier 1 (3 boxes) -> Tier 2 (2 boxes)
    _bus(
        ax,
        [xs1[0] + w1 / 2, xs1[1] + w1 / 2, xs1[2] + w1 / 2],
        y1,
        0.748,
        [xs2[0] + w2 / 2, xs2[1] + w2 / 2],
        y2 + h2,
    )

    # -----------------------------------------------------------------------
    # Tier 3: Continuous Daily OTTER Projections (1 sleek full-width box)
    # -----------------------------------------------------------------------
    y3, h3 = 0.300, 0.145
    _lane(ax, y3 + h3 / 2, "3. Project IWU\n(2025-2100)", "project")

    _box(
        ax, L, y3, FULL, h3,
        "Continuous Daily Two-Layer OTTER Water-Balance Projections (2025-2100)",
        r"SLGA 6-depth soil hydraulics with 2023-2024 warm-up (no seasonal resets)  |  Daily $P_{\mathrm{eff}}$, runoff, deep perc., and $\mathrm{ET}_{\mathrm{aw}}$ (Sep-Apr)" + "\n"
        r"Fixed 24-yr irrigated footprint (8,630.5 km$^{2}$) + $\pm$10% area bounds across 8 GCMs $\times$ 4 SSPs (32 continuous runs)",
        stage="project",
        fs_t=7.7,
        fs_d=6.4,
    )

    # Symmetric orthogonal bus Tier 2 (2 boxes) -> Tier 3 (1 full-width box)
    _bus(
        ax,
        [xs2[0] + w2 / 2, xs2[1] + w2 / 2],
        y2,
        0.483,
        [L + FULL / 2],
        y3 + h3,
    )

    # -----------------------------------------------------------------------
    # Tier 4: Uncertainty Diagnostics & Open Decision Support (2 symmetric boxes)
    # -----------------------------------------------------------------------
    y4, h4 = 0.032, 0.190
    _lane(ax, y4 + h4 / 2, "4. Diagnose\nand Support", "outputs")
    w4 = (FULL - gap_x) / 2.0
    xs4 = [L, L + w4 + gap_x]

    _box(
        ax, xs4[0], y4, w4, h4,
        r"Uncertainty, Aridification, and $\mathbf{F_{p}}$ Sensitivity",
        "Unbiased and Bosshard-4 ANOVA (MDB + 4 KG zones)\n"
        r"Multiplicative $F_{p}$: full MDB vs. Griffith-Leeton" + "\n"
        "2071-2099 KG shifts and <6/8 GCM agreement stippling",
        stage="outputs",
    )
    _box(
        ax, xs4[1], y4, w4, h4,
        "Open Archive and Water Management",
        "GitHub and Zenodo (DOI: 10.5281/zenodo.25514394)\n"
        "Public GEE Explorer App, COGs, NetCDFs, and 18 tests\n"
        "SDL reviews, drought fallowing, and market governance",
        stage="outputs",
    )

    # Symmetric orthogonal bus Tier 3 (1 box) -> Tier 4 (2 boxes)
    _bus(
        ax,
        [L + FULL / 2],
        y3,
        0.261,
        [xs4[0] + w4 / 2, xs4[1] + w4 / 2],
        y4 + h4,
    )

    fig.subplots_adjust(left=0.0, right=1.0, top=1.0, bottom=0.0)
    violations = ps.check_layout(fig)
    if violations:
        raise RuntimeError(f"Layout violations in {stem}: {violations}")
    pdf_p, png_p = ps.save_pub_figure(fig, out_dir, stem)
    plt.close(fig)
    print(f"[FIG] Saved {pdf_p.name} & {png_p.name} (fonts={ps.audit_pdf_fonts(pdf_p)})", flush=True)


if __name__ == "__main__":
    build_workflow()
