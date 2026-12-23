"""Unit and mass-balance tests for the MDB IWU pipeline."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from src import climate_math as cm
from src import config as cfg
from src import otter_wb as owb


def test_otter_daily_water_balance_and_conservation():
    """Verify OTTER v1.0.1 daily mass balance, non-negative fluxes, and multi-cell parity."""
    rng = np.random.default_rng(42)
    n_days = 730
    pr = rng.exponential(scale=1.8, size=n_days).astype(np.float32)
    pr[rng.random(n_days) < 0.7] = 0.0
    et = rng.uniform(1.0, 7.5, size=n_days).astype(np.float32)
    eto = (et / 0.7).astype(np.float32)
    aws_max = 260.0
    aws_u = np.full(n_days, 180.0, dtype=np.float32)
    cn = np.full(n_days, 82.0, dtype=np.float32)

    dru, drl, perc, dperc, ro, etaw, peff, _ = owb.do_wb_interp(
        aws_max, aws_u, cn, pr, et, eto,
        init_dru_frac=0.5, init_drl_frac=0.5, mad_frac=0.5,
        crop_switch_rule="boundary_transfer", interp_et=False,
    )
    assert np.all(etaw >= -1e-5)
    assert np.all(peff >= -1e-5)
    assert np.all(ro >= -1e-5)
    assert np.all(dperc >= -1e-5)
    assert np.all(dru <= 0.5 * 180.0 + 1e-4)
    # Exact daily water-balance identity: P - RO - DPerc == Peff
    np.testing.assert_allclose(pr - ro - dperc, peff, atol=1e-4)
    # Multi-cell fast kernel matches single-cell do_wb_interp identically
    peff_m, etaw_m, ro_m, dperc_m, dru_m = owb.run_otter_cells_daily(
        pr[:, None], et[:, None],
        np.array([aws_max], dtype=np.float32),
        np.array([180.0], dtype=np.float32),
        np.array([82.0], dtype=np.float32),
        init_dru_frac=0.5, init_drl_frac=0.5, mad_frac=0.5,
    )
    np.testing.assert_allclose(etaw_m[:, 0], etaw, atol=1e-4)
    np.testing.assert_allclose(peff_m[:, 0], peff, atol=1e-4)
    np.testing.assert_allclose(dru_m[:, 0], dru, atol=1e-4)


def test_slga_aws_and_hsg_mapping():
    """Verify 6-layer SLGA depth integration and USDA-NRCS Hydrologic Soil Group rules."""
    # Uniform 15% volumetric AWC across all 6 horizons -> 150 mm over 100 cm, 300 mm over 200 cm
    awc6 = np.full((6, 2), 15.0)
    np.testing.assert_allclose(owb.slga_aws_at_depth(awc6, 100.0), 150.0, rtol=1e-12)
    np.testing.assert_allclose(owb.slga_aws_at_depth(awc6, 200.0), 300.0, rtol=1e-12)
    np.testing.assert_allclose(owb.slga_aws_at_depth(awc6, 75.0), 112.5, rtol=1e-12)
    hsg = owb.slga_texture_to_hsg(
        np.array([8.0, 15.0, 32.0, 46.0]),
        np.array([82.0, 55.0, 40.0, 30.0]),
    )
    np.testing.assert_array_equal(hsg, [1, 2, 3, 4])


def test_monthly_carryforward_bucket():
    """Verify NWI monthly soil-moisture carry-forward reduces dry-month deficit by wet surplus."""
    # Month 1 wet surplus (-40 mm) stored in 100 mm bucket reduces Month 2 (+70 mm) to +30 mm
    x = np.array([-40.0, 70.0, 20.0])[:, None]
    out = owb.monthly_soil_carryforward(x, np.array([100.0]))
    np.testing.assert_allclose(out[:, 0], [0.0, 30.0, 20.0], atol=1e-12)


def test_unit_conversions():
    assert np.isclose(cm.kelvin_to_celsius(273.15), 0.0)
    assert np.isclose(cm.kelvin_to_celsius(300.15), 27.0)
    # 1 kg m-2 s-1 = 86400 mm day-1
    assert np.isclose(cm.precip_flux_to_mm_day(1.0 / 86400.0), 1.0)
    assert cm.precip_flux_to_mm_day(-1e-9) == 0.0
    # 100 mm over 10 km2 = 1.0 GL
    assert np.isclose(cm.depth_area_to_gl(100.0, 10.0), 1.0)


def test_calendar_harmonisation_conserves_rainfall():
    rng = np.random.default_rng(2026)
    for src_days in (28, 29, 30, 31):
        rain = rng.uniform(0.0, 40.0, size=(src_days, 4, 5))
        for tgt_days in (28, 29, 30, 31):
            remapped = cm.harmonise_calendar_month(rain, tgt_days, accumulated=True)
            assert remapped.shape == (tgt_days, 4, 5)
            assert np.all(remapped >= -1e-12)
            np.testing.assert_allclose(remapped.sum(axis=0), rain.sum(axis=0), rtol=1e-12, atol=1e-12)


def test_calendar_harmonisation_preserves_constant_temperature():
    for src_days in (28, 30):
        temp = np.full((src_days, 2, 3), 25.5)
        for tgt_days in (28, 29, 31):
            out = cm.harmonise_calendar_month(temp, tgt_days, accumulated=False)
            np.testing.assert_allclose(out, 25.5, rtol=1e-12, atol=1e-12)


def test_asce_pm_daily_reference_et():
    """Verify ASCE-EWRI (2005) short-crop Penman-Monteith ETo via refet for Griffith summer day."""
    # Jan 15 (DOY 15) at Griffith, NSW (-34.29 deg, 134 m): Tmax=34C, Tmin=18C, Rs=26 MJ/m2/d, q=0.0085, u10=3.5 m/s
    eto = cm.asce_pm_daily(
        tmax_c=np.array([34.0]),
        tmin_c=np.array([18.0]),
        rs_mj=np.array([26.0]),
        huss=np.array([0.0085]),
        uz_10m=np.array([3.5]),
        elev_m=np.array([134.0]),
        lat_deg=np.array([-34.29]),
        day_of_year=15,
    )
    assert 6.0 < eto[0] < 10.0
    # Higher wind speed or lower humidity must monotonically increase ETo under hot dry conditions
    eto_windy = cm.asce_pm_daily(
        tmax_c=np.array([34.0]),
        tmin_c=np.array([18.0]),
        rs_mj=np.array([26.0]),
        huss=np.array([0.0085]),
        uz_10m=np.array([6.0]),
        elev_m=np.array([134.0]),
        lat_deg=np.array([-34.29]),
        day_of_year=15,
    )
    assert eto_windy[0] > eto[0]


def test_extraterrestrial_radiation_and_hargreaves():
    # Southern hemisphere summer (Jan 15, DOY 15, lat -34 deg ~ Griffith)
    lat_rad = np.deg2rad(np.array([-34.0]))
    ra_mj, ra_mm = cm.extraterrestrial_radiation(lat_rad, 15)
    assert 40.0 < ra_mj[0] < 46.0
    assert np.isclose(ra_mm[0], ra_mj[0] * 0.408)
    eto = cm.hargreaves_samani_daily(np.array([34.0]), np.array([18.0]), lat_rad, 15)
    assert 5.5 < eto[0] < 9.5


def test_peff_methods_bounds_and_continuity():
    p = np.array([0.0, 10.0, 50.0, 70.0, 150.0, 250.0, 350.0])
    # FAO CROPWAT continuity at 250 mm: 250*(125-50)/125 = 150 == 125 + 25
    cw = cm.peff_cropwat(p)
    assert np.isclose(cw[0], 0.0)
    assert np.isclose(cw[5], 150.0)
    assert np.isclose(cw[6], 160.0)
    assert np.all((cw >= 0.0) & (cw <= p + 1e-6))

    # Fixed 70%
    f70 = cm.peff_fixed_70(p)
    np.testing.assert_allclose(f70, 0.7 * p, rtol=1e-6)

    # FAO/AGLW continuity at 70 mm: 0.6*70 - 10 = 32 == 0.8*70 - 24
    ag = cm.peff_fao_aglw(p)
    assert ag[0] == 0.0
    assert np.isclose(ag[3], 32.0)
    assert np.all((ag >= 0.0) & (ag <= p + 1e-6))

    # USDA-SCS TR-21 (3-inch = 76.2 mm storage)
    et = np.full_like(p, 150.0)
    scs = cm.peff_usda_scs_tr21(p, et, storage_mm=76.2)
    assert np.all((scs >= 0.0) & (scs <= np.minimum(p, et) + 1e-6))


def test_net_iwr_mass_balance_clipping():
    eta = np.array([100.0, 50.0, 120.0])
    peff = np.array([30.0, 80.0, 120.0])
    iwr = cm.net_iwr_mm(eta, peff)
    np.testing.assert_allclose(iwr, [70.0, 0.0, 0.0])
    # Cell-level volume reconciliation with area-weighted mean depth
    area = np.array([10.0, 25.0, 15.0])
    vol_gl = cm.depth_area_to_gl(iwr, area).sum()
    mean_iwr = cm.area_weighted_mean(iwr, area)
    assert np.isclose(vol_gl, mean_iwr * area.sum() * 1e-3, rtol=1e-12)


def test_two_way_anova_variance_sums():
    rng = np.random.default_rng(7)
    rows = []
    for g_i, g in enumerate(cfg.ACTIVE_GCMS):
        for s_i, s in enumerate(cfg.ACTIVE_SSPS):
            val = 4000.0 + 150.0 * g_i + 200.0 * s_i + rng.normal(0.0, 40.0)
            rows.append({"GCM": g, "SSP": s, "mean_iwu_gl": val})
    df = pd.DataFrame(rows)
    res = cm.two_way_anova_uncertainty(df)
    assert np.isclose(res["SS_gcm"] + res["SS_ssp"] + res["SS_int"], res["SS_total"], rtol=1e-10)
    assert np.isclose(
        res["eta2_gcm_pct"] + res["eta2_ssp_pct"] + res["eta2_int_pct"], 100.0, atol=1e-9
    )
    assert np.isclose(
        res["unbiased_var_gcm_pct"] + res["unbiased_var_ssp_pct"] + res["unbiased_var_int_pct"],
        100.0,
        atol=1e-9,
    )
    assert np.isclose(
        res["bosshard4_gcm_pct"] + res["bosshard4_ssp_pct"] + res["bosshard4_int_pct"],
        100.0,
        atol=1e-9,
    )


def test_annual_three_component_anova_sums():
    rng = np.random.default_rng(11)
    rows = []
    for g_i, g in enumerate(cfg.ACTIVE_GCMS):
        for s_i, s in enumerate(cfg.ACTIVE_SSPS):
            for yr in range(2025, 2051):
                rows.append({
                    "GCM": g,
                    "SSP": s,
                    "Season Ending Year": yr,
                    "Seasonal IWU GL": 4000.0 + 80.0 * g_i + 40.0 * s_i + rng.normal(0, 500),
                })
    res = cm.annual_three_component_anova(pd.DataFrame(rows))
    assert np.isclose(
        res["SS_gcm"] + res["SS_ssp"] + res["SS_int"] + res["SS_internal"],
        res["SS_total"],
        rtol=1e-10,
    )
    assert np.isclose(
        res["share_gcm_pct"] + res["share_ssp_pct"] + res["share_int_pct"] + res["share_internal_pct"],
        100.0,
        atol=1e-9,
    )


def test_multiplicative_phenology_factor():
    wb = np.array([0.3, 0.2, 0.1, 0.2, 0.2])
    wp = np.array([0.4, 0.1, 0.1, 0.2, 0.2])
    dc = np.array([500.0, 800.0, 400.0, 300.0, 350.0])
    fp, iwu_p, iwu_b = cm.phenology_adjustment_factor(wp, wb, dc)
    assert np.isclose(fp, iwu_p / iwu_b)
    # Scaling both mean and SD multiplicatively keeps CV invariant
    mean0, sd0 = 500.0, 25.0
    assert np.isclose((sd0 * fp) / (mean0 * fp), sd0 / mean0)


# ---------------------------------------------------------------------------
# End-to-End Integration Assertions on Archived Pipeline Outputs & Figures
# ---------------------------------------------------------------------------

def test_archived_area_conservation():
    """Verify 30 m native CSIRO total irrigated area is preserved exactly on 0.05 & 0.25 deg grids."""
    p_csv = cfg.PROCESSED_DIR / "csiro_annual_summary_2001_2024.csv"
    if not p_csv.exists():
        pytest.skip("Processed spatial outputs not yet generated")
    import xarray as xr

    df = pd.read_csv(p_csv)
    assert len(df) == 24
    mean_native = float(df["mdb_irrigated_area_km2"].mean())
    for nc_name in ("irrigated_area_0p05deg_annual.nc", "irrigated_area_0p25deg_annual.nc"):
        with xr.open_dataset(cfg.PROCESSED_DIR / nc_name) as ds:
            grid_mean = float(ds["mean_irrigated_area_km2"].sum())
            assert np.isclose(grid_mean, mean_native, rtol=1e-6)


def test_archived_anova_and_phenology_consistency():
    """Verify ANOVA variance shares sum to 100% and multiplicative Fp preserves CV in Tables 7 & S4."""
    p_anv = cfg.RESULTS_DIR / "uncertainty_anova_summary.csv"
    p_t6 = cfg.RESULTS_DIR / "phenology_sensitivity_mdb_table6.csv"
    p_s4 = cfg.RESULTS_DIR / "phenology_sensitivity_griffith_table_s4.csv"
    if not (p_anv.exists() and p_t6.exists() and p_s4.exists()):
        pytest.skip("Phase 4 projection outputs not yet generated")

    anv = pd.read_csv(p_anv)
    np.testing.assert_allclose(
        anv["eta2_gcm_pct"] + anv["eta2_ssp_pct"] + anv["eta2_int_pct"], 100.0, atol=1e-6
    )
    np.testing.assert_allclose(
        anv["unbiased_var_gcm_pct"] + anv["unbiased_var_ssp_pct"] + anv["unbiased_var_int_pct"],
        100.0,
        atol=1e-6,
    )
    np.testing.assert_allclose(
        anv["annual_share_gcm_pct"]
        + anv["annual_share_ssp_pct"]
        + anv["annual_share_int_pct"]
        + anv["annual_share_internal_pct"],
        100.0,
        atol=1e-6,
    )

    for df in (pd.read_csv(p_t6), pd.read_csv(p_s4)):
        cv_base = df["Baseline_SD_GL"] / df["Baseline_Mean_GL"]
        for col_m, col_s in (
            ("Early_Mean_GL", "Early_SD_GL"),
            ("Middle_Mean_GL", "Middle_SD_GL"),
            ("Late_Mean_GL", "Late_SD_GL"),
        ):
            np.testing.assert_allclose(df[col_s] / df[col_m], cv_base, rtol=1e-9)


def test_zero_em_dashes_in_repo_code_and_docs():
    """Enforce zero em dashes (U+2014) across committed source code, GEE JS, and documentation."""
    root = cfg.REPO_ROOT
    checked_paths = (
        list((root / "src").rglob("*.py"))
        + list((root / "src").rglob("*.js"))
        + list((root / "figures").glob("*.py"))
        + list((root / "tests").glob("*.py"))
        + [p for p in root.rglob("*.md") if "zenodo_release" not in p.parts and "data/mdb-future-climate-iwu-code2025" not in p.as_posix()]
    )
    offenders = [str(p.relative_to(root)) for p in checked_paths if "\u2014" in p.read_text(encoding="utf-8")]
    assert not offenders, f"Em dashes found in: {offenders}"


def test_gee_explorer_script_es5_and_asset_hygiene():
    """Verify src/gee/mdb_iwu_explorer.js targets irrigation-status-474718 and avoids ES6 syntax."""
    import re

    js_path = cfg.REPO_ROOT / "src" / "gee" / "mdb_iwu_explorer.js"
    assert js_path.exists()
    txt = js_path.read_text(encoding="utf-8")
    assert "projects/irrigation-status-474718/assets/mdb_iwu" in txt
    assert "\u2014" not in txt
    code_only = re.sub(r"/\*.*?\*/", "", txt, flags=re.DOTALL)
    code_only = re.sub(r"//.*", "", code_only)
    assert "Math.log10" not in code_only
    assert "=>" not in code_only, "Arrow functions are unsupported in GEE Code Editor ES5 parser"
    assert "`" not in code_only, "Template literals are unsupported in GEE Code Editor ES5 parser"
    assert not re.search(r"^\s*(const|let)\s+", code_only, flags=re.MULTILINE), "Use var in GEE Code Editor JS"


def test_exported_figure_pdfs_are_arial_only():
    """Verify every generated figure PDF embeds strictly Arial Type 42 fonts (no DejaVu fallback)."""
    from src import plot_style as ps

    pdfs = sorted(cfg.FIGURES_OUT_DIR.glob("*.pdf"))
    if not pdfs:
        pytest.skip("No figure PDFs exported yet")
    for pdf_p in pdfs:
        ps.assert_arial_only_pdf(pdf_p)
