"""Phase 2 & 3A: 12-month historical ET0F derivation, stationarity, and OTTER + multi-method validation.

Reads single-source-of-truth processed historical datasets (2000-2024) on the
0.05-deg SILO grid (plus 0.25-deg scale check):
  - CSIRO Collection 73785 annual irrigated area & reference IWU (2001-2024)
  - 30 m annual-masked CMRSET Landsat v2.2 12-month ETa (2000-01 through 2024-08)
  - SILO 5 km 12-month daily rainfall and FAO-56 short-crop ET0 (2000-2024)
  - CSIRO/SLGA 6-depth soil hydraulics + CSIRO 5-class crop parameters for OTTER v1.0.1
  - FAO HWSD v2 AWC (GEE Community Catalog; Roy et al., 2026) for USDA-SCS benchmarking

Evaluates continuous 12-month daily OTTER v1.0.1 (Doherty et al., 2026; WATRS Lab,
CSUMB, Apache-2.0) head-to-head against NWI monthly soil-moisture carry-forward
and five monthly pyCropWat v1.3.0 effective-rainfall formulations across 2017-2024
out-of-sample validation (calibrated on 2001-2016), plus OTTER MAD sensitivity
and exact 0.05-deg vs. 0.25-deg scale consistency checks.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import rasterio
from scipy import stats
import xarray as xr

from src import climate_math as cm
from src import config as cfg
from src import otter_wb as owb
from src.spatial_harmonise import CMIP_H, CMIP_LATS, CMIP_LONS, CMIP_W_N, SILO_H, SILO_LATS, SILO_LONS, SILO_W_N


def _load_silo_daily_aligned(
    var: str,
    start_year: int = 2000,
    end_year: int = 2024,
    end_date: str = "2024-08-31",
) -> xr.DataArray:
    """Load continuous 12-month daily SILO MDB NetCDFs aligned to SILO_LATS/LONS."""
    silo_dir = cfg.SILO_DAILY_DIR / var
    parts = []
    for yr in range(start_year, end_year + 1):
        p = silo_dir / f"mdb_{yr}.{var}.nc"
        if not p.exists():
            raise FileNotFoundError(f"Missing 12-month daily SILO file: {p}")
        with xr.open_dataset(p, engine="netcdf4") as ds:
            da = ds[var].reindex(lat=SILO_LATS, lon=SILO_LONS, method="nearest", tolerance=1e-3).load()
        parts.append(da)
    full = xr.concat(parts, dim="time").sortby("time")
    full = full.sel(time=slice(f"{start_year}-01-01", end_date))
    return full


def _load_fao_awc_on_silo() -> np.ndarray:
    """Load FAO HWSD v2 AWC (mm/m -> vol frac) aligned to SILO_LATS/LONS."""
    awc_tif = cfg.RAW_DIR / "soil_awc" / "mdb_fao_hwsd_v2_awc_0p05deg.tif"
    with rasterio.open(awc_tif) as src:
        raw = src.read(1).astype(np.float64)
        tf = src.transform
        h, w = src.height, src.width
    lats = tf.f + (np.arange(h) + 0.5) * tf.e
    lons = tf.c + (np.arange(w) + 0.5) * tf.a
    da = xr.DataArray(raw, dims=("lat", "lon"), coords={"lat": lats, "lon": lons})
    aligned = da.reindex(lat=SILO_LATS, lon=SILO_LONS, method="nearest", tolerance=0.06).values
    return np.where(np.isfinite(aligned) & (aligned > 0), aligned / 1000.0, 0.15)


def _kg_group_grid(dom_kg_codes: np.ndarray) -> np.ndarray:
    out = np.full(dom_kg_codes.shape, "", dtype=object)
    for code, lbl in cfg.KG_CODE_TO_LABEL.items():
        out[dom_kg_codes == code] = cfg.KG_MINOR_MERGE_MAP.get(lbl, lbl)
    return out


def _aggregate_daily_005_to_025(
    arr_daily: np.ndarray,  # (n_days, SILO_H, SILO_W_N)
    w_005: np.ndarray,      # (SILO_H, SILO_W_N)
) -> np.ndarray:
    """Irrigated-area-weighted daily aggregation from 0.05 deg SILO to 0.25 deg CMIP6."""
    silo_to_cmip_r = np.floor((-24.5 - SILO_LATS) / 0.25).astype(np.int32)
    silo_to_cmip_c = np.floor((SILO_LONS - 138.5) / 0.25).astype(np.int32)

    valid_w = np.isfinite(w_005) & (w_005 > 0)
    rr, cc = np.nonzero(valid_w)
    cr = silo_to_cmip_r[rr]
    cc25 = silo_to_cmip_c[cc]
    in_b = (cr >= 0) & (cr < CMIP_H) & (cc25 >= 0) & (cc25 < CMIP_W_N)
    rr, cc, cr, cc25 = rr[in_b], cc[in_b], cr[in_b], cc25[in_b]
    w_vec = w_005[rr, cc].astype(np.float64)

    flat_25 = cr * CMIP_W_N + cc25
    den = np.bincount(flat_25, weights=w_vec, minlength=CMIP_H * CMIP_W_N).reshape(CMIP_H, CMIP_W_N)

    n_days = arr_daily.shape[0]
    out = np.full((n_days, CMIP_H, CMIP_W_N), np.nan, dtype=np.float32)
    vals_irr = np.where(np.isfinite(arr_daily[:, rr, cc]), arr_daily[:, rr, cc], 0.0).astype(np.float64)
    # Vectorized sparse aggregation using unique active cells
    uniq_cells = np.unique(flat_25)
    # Pre-build index lists per active 0.25 cell (only ~270 cells -> super fast!)
    for cid in uniq_cells:
        m = flat_25 == cid
        r25, c25 = divmod(int(cid), CMIP_W_N)
        wm = w_vec[m]
        out[:, r25, c25] = (vals_irr[:, m] @ wm / wm.sum()).astype(np.float32)
    return out


def run_historical_validation() -> Dict:
    t0 = time.time()
    cfg.ensure_dirs()
    out_dir = cfg.RESULTS_DIR
    proc_dir = cfg.PROCESSED_DIR

    print("[HIST-VAL] Loading 12-month daily SILO, CMRSET ETa, CSIRO areas, and SLGA OTTER params...", flush=True)
    ds_area = xr.open_dataset(proc_dir / "irrigated_area_0p05deg_annual.nc")
    ds_area25 = xr.open_dataset(proc_dir / "irrigated_area_0p25deg_annual.nc")
    ds_eta12 = xr.open_dataset(proc_dir / "cmrset_eta_0p05deg_monthly_all12_2000_2024.nc")
    ds_otter05 = xr.open_dataset(proc_dir / "otter_soil_crop_params_0p05deg.nc")
    ds_otter25 = xr.open_dataset(proc_dir / "otter_soil_crop_params_0p25deg.nc")

    da_et0_d = _load_silo_daily_aligned("et_short_crop", 2000, 2024, "2024-08-31")
    da_rain_d = _load_silo_daily_aligned("daily_rain", 2000, 2024, "2024-08-31")
    awc_hwsd = _load_fao_awc_on_silo()

    daily_times = pd.to_datetime(da_et0_d["time"].values)
    n_days = len(daily_times)
    d_years = daily_times.year.values
    d_months = daily_times.month.values
    # Ending-year convention for irrigation seasons (Sep..Apr); May..Aug tagged to upcoming season
    d_water_season = np.where(d_months >= 5, d_years + 1, d_years)
    d_is_irr_month = np.isin(d_months, cfg.IRRIGATION_MONTHS)

    et0_daily = da_et0_d.values.astype(np.float32)   # (n_days, 266, 281)
    rain_daily = da_rain_d.values.astype(np.float32)

    # Aggregate daily SILO -> monthly sums over all 296 months (2000-01 .. 2024-08)
    m_times = pd.to_datetime(ds_eta12["time"].values)
    n_m_all = len(m_times)
    m_years = m_times.year.values
    m_months = m_times.month.values
    m_water_season = np.where(m_months >= 5, m_years + 1, m_years)

    et0_m_all = np.zeros((n_m_all, SILO_H, SILO_W_N), dtype=np.float64)
    rain_m_all = np.zeros((n_m_all, SILO_H, SILO_W_N), dtype=np.float64)
    for mi in range(n_m_all):
        sel = (d_years == m_years[mi]) & (d_months == m_months[mi])
        et0_m_all[mi] = np.sum(et0_daily[sel], axis=0, dtype=np.float64)
        rain_m_all[mi] = np.sum(rain_daily[sel], axis=0, dtype=np.float64)

    eta_m_all = ds_eta12["eta_mm"].values.astype(np.float64)

    seasons = ds_area["season"].values.astype(int)
    area_3d = ds_area["irrigated_area_km2"].values.astype(np.float64)  # (24, H, W)
    ref_iwu_3d = ds_area["ref_iwu_gl"].values.astype(np.float64)
    mean_area_2d = ds_area["mean_irrigated_area_km2"].values.astype(np.float64)
    kg_grp_2d = _kg_group_grid(ds_area["dominant_kg_code"].values)
    s_to_idx = {int(s): i for i, s in enumerate(seasons)}

    # Save aligned 192-month (Sep-Apr) cube for backward compatibility with GEE exporter & figures
    irr_m_idx = [
        mi for mi in range(n_m_all)
        if (m_months[mi] in cfg.IRRIGATION_MONTHS) and (cfg.HIST_SEASON_START <= m_water_season[mi] <= cfg.HIST_SEASON_END)
    ]
    assert len(irr_m_idx) == 192
    xr.Dataset(
        {
            "et0_silo_mm": (("time", "lat", "lon"), et0_m_all[irr_m_idx].astype(np.float32)),
            "rain_silo_mm": (("time", "lat", "lon"), rain_m_all[irr_m_idx].astype(np.float32)),
            "eta_cmrset_mm": (("time", "lat", "lon"), eta_m_all[irr_m_idx].astype(np.float32)),
            "awc_vol_frac": (("lat", "lon"), awc_hwsd.astype(np.float32)),
        },
        coords={
            "time": m_times[irr_m_idx],
            "season": ("time", m_water_season[irr_m_idx].astype(np.int32)),
            "month": ("time", m_months[irr_m_idx].astype(np.int32)),
            "lat": SILO_LATS,
            "lon": SILO_LONS,
        },
        attrs={
            "description": "Harmonised historical monthly climate (from daily SILO) & CMRSET ETa on 0.05-deg grid (Sep 2000 - Apr 2024)",
            "crs": "EPSG:4326",
        },
    ).to_netcdf(
        proc_dir / "historical_monthly_0p05deg_2001_2024.nc",
        encoding={k: {"zlib": True, "complevel": 4} for k in ("et0_silo_mm", "rain_silo_mm", "eta_cmrset_mm", "awc_vol_frac")},
    )

    # -----------------------------------------------------------------------
    # 1. Monthly historical series across ALL 12 months (seasons 2001-2024)
    #    May-Aug of year Y belongs to pre-season winter of upcoming season Y+1
    # -----------------------------------------------------------------------
    regions = ["MDB"] + cfg.KG_MAJOR_ZONES
    monthly_records = []
    for mi in range(n_m_all):
        ws = int(m_water_season[mi])
        if ws < cfg.HIST_SEASON_START or ws > cfg.HIST_SEASON_END:
            continue
        mo = int(m_months[mi])
        w_all = area_3d[s_to_idx[ws]]
        for reg in regions:
            w = w_all if reg == "MDB" else np.where(kg_grp_2d == reg, w_all, 0.0)
            a_sum = float(w.sum())
            if a_sum <= 0:
                continue
            eta_m = cm.area_weighted_mean(eta_m_all[mi], w)
            et0_m = cm.area_weighted_mean(et0_m_all[mi], w)
            rain_m = cm.area_weighted_mean(rain_m_all[mi], w)
            monthly_records.append(
                {
                    "region": reg,
                    "season": ws,
                    "calendar_year": int(m_years[mi]),
                    "month": mo,
                    "is_irrigation_month": mo in cfg.IRRIGATION_MONTHS,
                    "irrigated_area_km2": a_sum,
                    "eta_mm": eta_m,
                    "et0_mm": et0_m,
                    "rainfall_mm": rain_m,
                    "etof": eta_m / et0_m if et0_m > 0 else np.nan,
                }
            )
    monthly_all12_df = pd.DataFrame(monthly_records)
    monthly_all12_df.to_csv(out_dir / "historical_monthly_all12_series_2001_2024.csv", index=False)
    monthly_irr_df = monthly_all12_df[monthly_all12_df["is_irrigation_month"]].copy()
    monthly_irr_df.to_csv(out_dir / "historical_monthly_series_2001_2024.csv", index=False)

    # -----------------------------------------------------------------------
    # 2. 12-month ET0F tables (2001-2016 calibration & 2001-2024 baseline; MDB + KG)
    # -----------------------------------------------------------------------
    etof_rows = []
    for period_lbl, y0, y1 in (
        ("Calibration (2001-2016)", cfg.CAL_SEASON_START, cfg.CAL_SEASON_END),
        ("Baseline (2001-2024)", cfg.HIST_SEASON_START, cfg.HIST_SEASON_END),
    ):
        sub_p = monthly_all12_df[(monthly_all12_df["season"] >= y0) & (monthly_all12_df["season"] <= y1)]
        for (reg, mo), grp in sub_p.groupby(["region", "month"]):
            vals = grp["etof"].dropna().to_numpy()
            mean_v = float(np.mean(vals))
            sd_v = float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan
            etof_rows.append(
                {
                    "period": period_lbl,
                    "region": reg,
                    "month": int(mo),
                    "is_irrigation_month": int(mo) in cfg.IRRIGATION_MONTHS,
                    "n_years": len(vals),
                    "mean_etof": mean_v,
                    "sd_etof": sd_v,
                    "cv_pct": 100.0 * sd_v / mean_v if mean_v > 0 else np.nan,
                    "min_etof": float(np.min(vals)),
                    "median_etof": float(np.median(vals)),
                    "max_etof": float(np.max(vals)),
                }
            )
    etof_stats_df = pd.DataFrame(etof_rows)
    etof_stats_df.to_csv(out_dir / "historical_monthly_etof_stats.csv", index=False)

    # -----------------------------------------------------------------------
    # 3. Stationarity tests: seasonal + each irrigation month Sep-Apr + Friedman (df=7)
    # -----------------------------------------------------------------------
    stat_rows = []
    for reg in regions:
        rm = monthly_irr_df[monthly_irr_df["region"] == reg]
        rs = rm.groupby("season").agg(eta=("eta_mm", "sum"), et0=("et0_mm", "sum")).reset_index()
        rs["etof"] = rs["eta"] / rs["et0"]
        mk_s = cm.mann_kendall_sen(rs["season"].values, rs["etof"].values)
        stat_rows.append({"region": reg, "series": "Seasonal (sum ETa / sum ET0)", "month": 0, **mk_s})
        for mo in cfg.IRRIGATION_MONTHS:
            sub_m = rm[rm["month"] == mo].sort_values("season")
            mk_m = cm.mann_kendall_sen(sub_m["season"].values, sub_m["etof"].values)
            stat_rows.append({"region": reg, "series": f"Month {mo:02d}", "month": mo, **mk_m})
        piv = rm.pivot(index="season", columns="month", values="etof")[cfg.IRRIGATION_MONTHS].dropna()
        chi2, p_fr = stats.friedmanchisquare(*[piv[m].values for m in cfg.IRRIGATION_MONTHS])
        stat_rows.append(
            {
                "region": reg,
                "series": "Friedman (k=8 months, df=7)",
                "month": -1,
                "n": len(piv),
                "tau": np.nan,
                "S": float(chi2),
                "Z": 7.0,
                "p_value": float(p_fr),
                "sen_slope": np.nan,
            }
        )
    pd.DataFrame(stat_rows).to_csv(out_dir / "historical_etof_stationarity.csv", index=False)

    # -----------------------------------------------------------------------
    # 4. Out-of-sample ETa Validation (2017-2024, 64 irrigation months)
    # -----------------------------------------------------------------------
    cal_df = etof_stats_df[etof_stats_df["period"] == "Calibration (2001-2016)"]
    base_df = etof_stats_df[etof_stats_df["period"] == "Baseline (2001-2024)"]
    lump_cal = dict(cal_df[cal_df["region"] == "MDB"].set_index("month")["mean_etof"].items())
    kg_cal = {(r["region"], int(r["month"])): float(r["mean_etof"]) for _, r in cal_df[cal_df["region"] != "MDB"].iterrows()}
    lump_base = dict(base_df[base_df["region"] == "MDB"].set_index("month")["mean_etof"].items())
    kg_base = {(r["region"], int(r["month"])): float(r["mean_etof"]) for _, r in base_df[base_df["region"] != "MDB"].iterrows()}

    def _etof_grid_for_month(mo: int, use_kg: bool, use_cal: bool) -> np.ndarray:
        l_map = lump_cal if use_cal else lump_base
        k_map = kg_cal if use_cal else kg_base
        g = np.full((SILO_H, SILO_W_N), l_map[mo], dtype=np.float64)
        if use_kg:
            for z in cfg.KG_MAJOR_ZONES:
                if (z, mo) in k_map:
                    g[kg_grp_2d == z] = k_map[(z, mo)]
        return g

    val_seasons = list(range(cfg.VAL_SEASON_START, cfg.VAL_SEASON_END + 1))
    val_m_indices = [
        mi for mi in irr_m_idx if cfg.VAL_SEASON_START <= int(m_water_season[mi]) <= cfg.VAL_SEASON_END
    ]
    assert len(val_m_indices) == 64

    eta_pred_lumped_3d = np.full((64, SILO_H, SILO_W_N), np.nan)
    eta_pred_kg_3d = np.full((64, SILO_H, SILO_W_N), np.nan)
    eta_val_obs, eta_val_lump, eta_val_kg, eta_val_meta = [], [], [], []
    for vi, mi in enumerate(val_m_indices):
        mo = int(m_months[mi])
        ws = int(m_water_season[mi])
        w = area_3d[s_to_idx[ws]]
        pred_l = et0_m_all[mi] * _etof_grid_for_month(mo, use_kg=False, use_cal=True)
        pred_k = et0_m_all[mi] * _etof_grid_for_month(mo, use_kg=True, use_cal=True)
        eta_pred_lumped_3d[vi] = pred_l
        eta_pred_kg_3d[vi] = pred_k
        eta_val_obs.append(cm.area_weighted_mean(eta_m_all[mi], w))
        eta_val_lump.append(cm.area_weighted_mean(pred_l, w))
        eta_val_kg.append(cm.area_weighted_mean(pred_k, w))
        eta_val_meta.append((ws, mo))

    eta_val_rows = []
    for m_name, vec in (("Lumped basin ET0F", eta_val_lump), ("KG-stratified ET0F", eta_val_kg)):
        eta_val_rows.append({"model": m_name, "region": "MDB", **cm.validation_metrics(eta_val_obs, vec)})
    for z in cfg.KG_MAJOR_ZONES:
        zo, zl, zk = [], [], []
        for vi, mi in enumerate(val_m_indices):
            ws = int(m_water_season[mi])
            wz = np.where(kg_grp_2d == z, area_3d[s_to_idx[ws]], 0.0)
            if wz.sum() <= 0:
                continue
            zo.append(cm.area_weighted_mean(eta_m_all[mi], wz))
            zl.append(cm.area_weighted_mean(eta_pred_lumped_3d[vi], wz))
            zk.append(cm.area_weighted_mean(eta_pred_kg_3d[vi], wz))
        eta_val_rows.append({"model": "Lumped basin ET0F", "region": f"KG:{z}", **cm.validation_metrics(zo, zl)})
        eta_val_rows.append({"model": "KG-stratified ET0F", "region": f"KG:{z}", **cm.validation_metrics(zo, zk)})
    pd.DataFrame(eta_val_rows).to_csv(out_dir / "validation_eta_2017_2024.csv", index=False)

    pd.DataFrame(
        {
            "season": [x[0] for x in eta_val_meta],
            "month": [x[1] for x in eta_val_meta],
            "obs_cmrset_eta_mm": eta_val_obs,
            "pred_lumped_eta_mm": eta_val_lump,
            "pred_kg_eta_mm": eta_val_kg,
        }
    ).to_csv(out_dir / "validation_eta_monthly_points_2017_2024.csv", index=False)

    # -----------------------------------------------------------------------
    # 5. Continuous Daily OTTER v1.0.1 (2000-01-01 to 2024-04-30) on 0.05 deg & 0.25 deg
    # -----------------------------------------------------------------------
    print("[HIST-VAL] Running continuous 12-month daily OTTER v1.0.1 (2000-2024) on 0.05 & 0.25 deg...", flush=True)
    ever_irr_05 = np.any(area_3d > 0, axis=0)
    rr05, cc05 = np.nonzero(ever_irr_05)
    n_c05 = len(rr05)

    aws_max_05 = ds_otter05["aws_max_mm"].values[rr05, cc05].astype(np.float32)
    aws_u_05 = ds_otter05["aws_u_mm"].values[rr05, cc05].astype(np.float32)
    aws_100_05 = ds_otter05["aws_100_mm"].values[rr05, cc05].astype(np.float32)
    cn_05 = ds_otter05["cn"].values[rr05, cc05].astype(np.float32)

    # Slice daily SILO to active irrigated cells up to 2024-04-30 (end of season 2024)
    d_keep = daily_times <= pd.Timestamp("2024-04-30")
    d_times_24 = daily_times[d_keep]
    d_yr_24 = d_years[d_keep]
    d_mo_24 = d_months[d_keep]
    d_ws_24 = d_water_season[d_keep]
    d_irr_24 = d_is_irr_month[d_keep]
    n_d24 = int(d_keep.sum())

    pr_c05 = np.where(np.isfinite(rain_daily[d_keep][:, rr05, cc05]), rain_daily[d_keep][:, rr05, cc05], 0.0).astype(np.float32)
    et0_c05 = np.where(np.isfinite(et0_daily[d_keep][:, rr05, cc05]), et0_daily[d_keep][:, rr05, cc05], 0.0).astype(np.float32)

    # Build daily ETa arrays for active cells:
    # (a) KG-stratified calibration ET0F (2001-2016) for strict out-of-sample 2017-2024 validation
    # (b) Lumped calibration ET0F
    # (c) KG-stratified baseline ET0F (2001-2024) for full 24-yr historical context
    # (d) Observed CMRSET ETa disaggregated daily via observed monthly EToF = eta_obs / et0_silo
    et_cal_kg = np.empty((n_d24, n_c05), dtype=np.float32)
    et_cal_lump = np.empty((n_d24, n_c05), dtype=np.float32)
    et_base_kg = np.empty((n_d24, n_c05), dtype=np.float32)
    et_obs_d = np.empty((n_d24, n_c05), dtype=np.float32)

    for mo in cfg.ALL_MONTHS:
        m_sel = d_mo_24 == mo
        g_ck = _etof_grid_for_month(mo, use_kg=True, use_cal=True)[rr05, cc05].astype(np.float32)
        g_cl = _etof_grid_for_month(mo, use_kg=False, use_cal=True)[rr05, cc05].astype(np.float32)
        g_bk = _etof_grid_for_month(mo, use_kg=True, use_cal=False)[rr05, cc05].astype(np.float32)
        et_cal_kg[m_sel] = et0_c05[m_sel] * g_ck[None, :]
        et_cal_lump[m_sel] = et0_c05[m_sel] * g_cl[None, :]
        et_base_kg[m_sel] = et0_c05[m_sel] * g_bk[None, :]

    # Observed daily ETa = (obs_monthly_ETa / obs_monthly_ET0) * daily_ET0 (fallback to baseline KG EToF where missing)
    for mi in range(n_m_all):
        cy, mo = int(m_years[mi]), int(m_months[mi])
        if cy == 2024 and mo > 4:
            continue
        sel = (d_yr_24 == cy) & (d_mo_24 == mo)
        obs_e = eta_m_all[mi, rr05, cc05]
        obs_et0 = et0_m_all[mi, rr05, cc05]
        fallback_f = _etof_grid_for_month(mo, use_kg=True, use_cal=False)[rr05, cc05]
        ratio = np.where(np.isfinite(obs_e) & np.isfinite(obs_et0) & (obs_et0 > 0.1), np.clip(obs_e / obs_et0, 0.0, 2.0), fallback_f).astype(np.float32)
        et_obs_d[sel] = et0_c05[sel] * ratio[None, :]

    def _summarize_otter_24seasons(et_daily_cells: np.ndarray, mad_frac: float = cfg.OTTER_MAD_FRAC):
        init_d = min(cfg.OTTER_INIT_DRU_FRAC, mad_frac)
        peff_d, etaw_d, ro_d, dperc_d, _ = owb.run_otter_cells_daily(
            pr_c05, et_daily_cells, aws_max_05, aws_u_05, cn_05,
            init_dru_frac=init_d, init_drl_frac=cfg.OTTER_INIT_DRL_FRAC, mad_frac=mad_frac,
        )
        seas_iwu_gl = np.zeros(len(seasons), dtype=np.float64)
        seas_iwr_mm = np.zeros(len(seasons), dtype=np.float64)
        seas_peff_mm = np.zeros(len(seasons), dtype=np.float64)
        seas_ro_mm = np.zeros(len(seasons), dtype=np.float64)
        seas_dperc_mm = np.zeros(len(seasons), dtype=np.float64)
        grid_iwr = np.zeros((len(seasons), SILO_H, SILO_W_N), dtype=np.float32)
        grid_peff = np.zeros((len(seasons), SILO_H, SILO_W_N), dtype=np.float32)
        grid_ro = np.zeros((len(seasons), SILO_H, SILO_W_N), dtype=np.float32)
        grid_dperc = np.zeros((len(seasons), SILO_H, SILO_W_N), dtype=np.float32)
        for si, s_yr in enumerate(seasons):
            ms = (d_ws_24 == s_yr) & d_irr_24
            w_cells = area_3d[si, rr05, cc05]
            a_tot = float(w_cells.sum())
            c_etaw = etaw_d[ms].sum(axis=0, dtype=np.float64)
            c_peff = peff_d[ms].sum(axis=0, dtype=np.float64)
            c_ro = ro_d[ms].sum(axis=0, dtype=np.float64)
            c_dperc = dperc_d[ms].sum(axis=0, dtype=np.float64)
            seas_iwu_gl[si] = float(np.sum(c_etaw * w_cells) * 1e-3)
            seas_iwr_mm[si] = seas_iwu_gl[si] / a_tot * 1e3
            seas_peff_mm[si] = float(np.sum(c_peff * w_cells) / a_tot)
            seas_ro_mm[si] = float(np.sum(c_ro * w_cells) / a_tot)
            seas_dperc_mm[si] = float(np.sum(c_dperc * w_cells) / a_tot)
            grid_iwr[si, rr05, cc05] = c_etaw.astype(np.float32)
            grid_peff[si, rr05, cc05] = c_peff.astype(np.float32)
            grid_ro[si, rr05, cc05] = c_ro.astype(np.float32)
            grid_dperc[si, rr05, cc05] = c_dperc.astype(np.float32)
        return {
            "iwu_gl": seas_iwu_gl,
            "iwr_mm": seas_iwr_mm,
            "peff_mm": seas_peff_mm,
            "ro_mm": seas_ro_mm,
            "dperc_mm": seas_dperc_mm,
            "grid_iwr": grid_iwr,
            "grid_peff": grid_peff,
            "grid_ro": grid_ro,
            "grid_dperc": grid_dperc,
        }

    otter_cal_kg = _summarize_otter_24seasons(et_cal_kg, mad_frac=cfg.OTTER_MAD_FRAC)
    otter_cal_lump = _summarize_otter_24seasons(et_cal_lump, mad_frac=cfg.OTTER_MAD_FRAC)
    otter_base_kg = _summarize_otter_24seasons(et_base_kg, mad_frac=cfg.OTTER_MAD_FRAC)
    otter_obs = _summarize_otter_24seasons(et_obs_d, mad_frac=cfg.OTTER_MAD_FRAC)

    # Save 24-season 0.05-deg historical OTTER NetCDF for GEE Explorer App & Figures!
    xr.Dataset(
        {
            "otter_iwr_mm": (("season", "lat", "lon"), otter_base_kg["grid_iwr"]),
            "otter_iwu_gl": (("season", "lat", "lon"), (otter_base_kg["grid_iwr"] * area_3d * 1e-3).astype(np.float32)),
            "otter_peff_mm": (("season", "lat", "lon"), otter_base_kg["grid_peff"]),
            "otter_ro_mm": (("season", "lat", "lon"), otter_base_kg["grid_ro"]),
            "otter_dperc_mm": (("season", "lat", "lon"), otter_base_kg["grid_dperc"]),
            "otter_obs_eta_iwr_mm": (("season", "lat", "lon"), otter_obs["grid_iwr"]),
        },
        coords={"season": seasons, "lat": SILO_LATS, "lon": SILO_LONS},
        attrs={
            "description": "Continuous 12-month daily OTTER v1.0.1 historical irrigation-season (Sep-Apr) water balance on 0.05 deg SILO grid",
            "mad_frac": cfg.OTTER_MAD_FRAC,
            "soil_source": "CSIRO/SLGA (GEE Main Catalog, CC BY 4.0)",
            "otter_reference": "Doherty et al. (2026), https://doi.org/10.2139/ssrn.6986440",
        },
    ).to_netcdf(
        proc_dir / "historical_otter_0p05deg_2001_2024.nc",
        encoding={v: {"zlib": True, "complevel": 4} for v in ("otter_iwr_mm", "otter_iwu_gl", "otter_peff_mm", "otter_ro_mm", "otter_dperc_mm", "otter_obs_eta_iwr_mm")},
    )

    # Save Table S1 enriched with historical OTTER modeled IWU & Peff
    mdb_m = monthly_irr_df[monthly_irr_df["region"] == "MDB"]
    seas_s1 = (
        mdb_m.groupby("season")
        .agg(
            irrigated_area_km2=("irrigated_area_km2", "first"),
            eta_mm=("eta_mm", "sum"),
            et0_mm=("et0_mm", "sum"),
            rainfall_mm=("rainfall_mm", "sum"),
            mean_monthly_etof=("etof", "mean"),
        )
        .reset_index()
    )
    seas_s1["seasonal_etof_ratio"] = seas_s1["eta_mm"] / seas_s1["et0_mm"]
    csiro_ann = pd.read_csv(proc_dir / "csiro_annual_summary_2001_2024.csv")
    seas_s1 = seas_s1.merge(
        csiro_ann[["season", "mdb_ref_iwu_gl", "mdb_ref_iwu_depth_mm"]], on="season", how="left"
    )
    seas_s1["otter_iwu_gl"] = otter_base_kg["iwu_gl"]
    seas_s1["otter_iwr_mm"] = otter_base_kg["iwr_mm"]
    seas_s1["otter_peff_mm"] = otter_base_kg["peff_mm"]
    seas_s1["otter_ro_mm"] = otter_base_kg["ro_mm"]
    seas_s1["otter_dperc_mm"] = otter_base_kg["dperc_mm"]
    seas_s1.to_csv(out_dir / "historical_seasonal_table_s1.csv", index=False)

    # OTTER MAD sensitivity over 2017-2024 validation (0.3, 0.5, 0.7, 1.0)
    val_s_idxs = np.array([s_to_idx[s] for s in val_seasons])
    ref_gl_val = np.array([ref_iwu_3d[i].sum() for i in val_s_idxs])
    area_val = np.array([area_3d[i].sum() for i in val_s_idxs])
    ref_mm_val = ref_gl_val / area_val * 1e3

    mad_rows = []
    for mad in cfg.OTTER_MAD_SENSITIVITY:
        r_pred = _summarize_otter_24seasons(et_cal_kg, mad_frac=mad)
        r_obs = _summarize_otter_24seasons(et_obs_d, mad_frac=mad)
        for src_lbl, res_d in (("Predicted KG-ET0F", r_pred), ("Observed CMRSET ETa", r_obs)):
            mv = cm.validation_metrics(ref_gl_val, res_d["iwu_gl"][val_s_idxs])
            md = cm.validation_metrics(ref_mm_val, res_d["iwr_mm"][val_s_idxs])
            mad_rows.append(
                {
                    "eta_source": src_lbl,
                    "mad_frac": mad,
                    "vol_R2": mv["R2"],
                    "vol_RMSD_GL": mv["RMSD"],
                    "vol_Bias_GL": mv["Bias"],
                    "vol_RelBias_pct": mv["Relative_bias_pct"],
                    "vol_NSE": mv["NSE"],
                    "depth_R2": md["R2"],
                    "depth_RMSD_mm": md["RMSD"],
                    "depth_Bias_mm": md["Bias"],
                    "depth_NSE": md["NSE"],
                    "mean_peff_mm": float(res_d["peff_mm"][val_s_idxs].mean()),
                    "mean_ro_mm": float(res_d["ro_mm"][val_s_idxs].mean()),
                    "mean_dperc_mm": float(res_d["dperc_mm"][val_s_idxs].mean()),
                }
            )
    pd.DataFrame(mad_rows).to_csv(out_dir / "validation_otter_mad_sensitivity_2017_2024.csv", index=False)

    # Exact 0.25-deg historical OTTER scale check (2017-2024) verifying 0.05 deg <-> 0.25 deg parity!
    area25_3d = ds_area25["irrigated_area_km2"].values.astype(np.float64)
    kg25_grp = _kg_group_grid(ds_area25["dominant_kg_code"].values)
    ever_irr_25 = np.any(area25_3d > 0, axis=0)
    rr25, cc25 = np.nonzero(ever_irr_25)
    et0_d25 = _aggregate_daily_005_to_025(et0_daily[d_keep], mean_area_2d)[:, rr25, cc25]
    pr_d25 = _aggregate_daily_005_to_025(rain_daily[d_keep], mean_area_2d)[:, rr25, cc25]
    et_cal_kg_25 = np.empty_like(et0_d25, dtype=np.float32)
    for mo in cfg.ALL_MONTHS:
        m_sel = d_mo_24 == mo
        g25 = np.full((CMIP_H, CMIP_W_N), lump_cal[mo], dtype=np.float64)
        for z in cfg.KG_MAJOR_ZONES:
            if (z, mo) in kg_cal:
                g25[kg25_grp == z] = kg_cal[(z, mo)]
        et_cal_kg_25[m_sel] = et0_d25[m_sel] * g25[rr25, cc25].astype(np.float32)[None, :]
    aws_max_25 = ds_otter25["aws_max_mm"].values[rr25, cc25].astype(np.float32)
    aws_u_25 = ds_otter25["aws_u_mm"].values[rr25, cc25].astype(np.float32)
    cn_25 = ds_otter25["cn"].values[rr25, cc25].astype(np.float32)
    _, etaw_d25, _, _, _ = owb.run_otter_cells_daily(
        pr_d25, et_cal_kg_25, aws_max_25, aws_u_25, cn_25,
        init_dru_frac=cfg.OTTER_INIT_DRU_FRAC, init_drl_frac=cfg.OTTER_INIT_DRL_FRAC, mad_frac=cfg.OTTER_MAD_FRAC,
    )
    otter25_val_gl = np.zeros(len(val_seasons), dtype=np.float64)
    for si, s_yr in enumerate(val_seasons):
        ms = (d_ws_24 == s_yr) & d_irr_24
        w25_cells = area25_3d[s_to_idx[s_yr], rr25, cc25]
        otter25_val_gl[si] = float(np.sum(etaw_d25[ms].sum(axis=0, dtype=np.float64) * w25_cells) * 1e-3)

    # -----------------------------------------------------------------------
    # 6. Complete 7-Method Validation Table (Table 4: OTTER, CROPWAT+CF, 5 pyCropWat + Jensen)
    # -----------------------------------------------------------------------
    iwu_val_rows = []

    def _add_val_row(scheme: str, method: str, scale: str, est_gl_vec: np.ndarray) -> None:
        est_mm_vec = est_gl_vec / area_val * 1e3
        mv = cm.validation_metrics(ref_gl_val, est_gl_vec)
        md = cm.validation_metrics(ref_mm_val, est_mm_vec)
        iwu_val_rows.append(
            {
                "etof_scheme": scheme,
                "peff_method": method,
                "peff_scale": scale,
                "vol_R2": mv["R2"],
                "vol_RMSD_GL": mv["RMSD"],
                "vol_MAD_GL": mv["MAD"],
                "vol_Bias_GL": mv["Bias"],
                "vol_RelBias_pct": mv["Relative_bias_pct"],
                "vol_NSE": mv["NSE"],
                "depth_R2": md["R2"],
                "depth_RMSD_mm": md["RMSD"],
                "depth_MAD_mm": md["MAD"],
                "depth_Bias_mm": md["Bias"],
                "depth_RelBias_pct": md["Relative_bias_pct"],
                "depth_NSE": md["NSE"],
            }
        )

    # (a) Primary: Continuous 12-month daily OTTER v1.0.1 (SLGA soils, MAD = 0.5)
    _add_val_row("KG-stratified ET0F", "OTTER (daily 2-layer, SLGA)", "Gridded 0.05 deg", otter_cal_kg["iwu_gl"][val_s_idxs])
    _add_val_row("Lumped basin ET0F", "OTTER (daily 2-layer, SLGA)", "Gridded 0.05 deg", otter_cal_lump["iwu_gl"][val_s_idxs])
    _add_val_row("KG-stratified ET0F", "OTTER (daily 2-layer, SLGA)", "Gridded 0.25 deg (scale check)", otter25_val_gl)

    # (b) Monthly FAO CROPWAT + NWI continuous 12-month carry-forward (SLGA 1 m AWS cap)
    cap_100_2d = ds_otter05["aws_100_mm"].values.astype(np.float64)
    for scheme, use_kg in (("KG-stratified ET0F", True), ("Lumped basin ET0F", False)):
        x_all = np.zeros((n_m_all, SILO_H, SILO_W_N), dtype=np.float64)
        for mi in range(n_m_all):
            mo = int(m_months[mi])
            ep = et0_m_all[mi] * _etof_grid_for_month(mo, use_kg=use_kg, use_cal=True)
            pe = cm.peff_cropwat(rain_m_all[mi])
            x_all[mi] = ep - pe
        net_cf = owb.monthly_soil_carryforward(x_all, cap_100_2d, reset_mask=None)
        est_cf_gl = np.zeros(len(val_seasons), dtype=np.float64)
        for si, s_yr in enumerate(val_seasons):
            w = area_3d[s_to_idx[s_yr]]
            ms_idx = [mi for mi in val_m_indices if int(m_water_season[mi]) == s_yr]
            est_cf_gl[si] = sum(float(np.nansum(cm.depth_area_to_gl(net_cf[mi], w))) for mi in ms_idx)
        _add_val_row(scheme, "FAO CROPWAT + NWI carry-forward", "Gridded 0.05 deg", est_cf_gl)

    # (c) Five memoryless monthly pyCropWat v1.3.0 methods (Sep-Apr only)
    peff_methods = [
        ("FAO CROPWAT", lambda p, e: cm.peff_cropwat(p)),
        ("Fixed 70%", lambda p, e: cm.peff_fixed_70(p, 0.70)),
        ("FAO/AGLW", lambda p, e: cm.peff_fao_aglw(p)),
        ("USDA-SCS (76.2 mm)", lambda p, e: cm.peff_usda_scs_tr21(p, e, storage_mm=76.2)),
        ("USDA-SCS (FAO HWSD v2 AWC)", lambda p, e: cm.peff_usda_scs_awc(p, e, awc_hwsd)),
    ]
    cw_store: Dict[str, np.ndarray] = {}
    for scheme, eta_pred_3d in (("KG-stratified ET0F", eta_pred_kg_3d), ("Lumped basin ET0F", eta_pred_lumped_3d)):
        for pe_name, pe_fn in peff_methods:
            est_gl = np.zeros(len(val_seasons), dtype=np.float64)
            est_uncred = np.zeros(len(val_seasons), dtype=np.float64)
            est_obs_eta = np.zeros(len(val_seasons), dtype=np.float64)
            for si, s_yr in enumerate(val_seasons):
                s_vis = [vi for vi, (sy, _) in enumerate(eta_val_meta) if sy == s_yr]
                w = area_3d[s_to_idx[s_yr]]
                for vi in s_vis:
                    mi = val_m_indices[vi]
                    p_m = rain_m_all[mi]
                    ep = eta_pred_3d[vi]
                    eo = eta_m_all[mi]
                    pe = pe_fn(p_m, ep)
                    est_gl[si] += float(np.nansum(cm.depth_area_to_gl(cm.net_iwr_mm(ep, pe), w)))
                    pe_o = pe_fn(p_m, eo)
                    est_obs_eta[si] += float(np.nansum(cm.depth_area_to_gl(cm.net_iwr_mm(eo, pe_o), w)))
                    est_uncred[si] += float(np.nansum(cm.depth_area_to_gl(np.maximum(0.0, p_m - pe), w)))
            _add_val_row(scheme, pe_name, "Gridded 0.05 deg", est_gl)
            if pe_name == "FAO CROPWAT":
                cw_store[f"{scheme}_gl"] = est_gl
                cw_store[f"{scheme}_uncred"] = est_uncred
                cw_store[f"{scheme}_obs_eta"] = est_obs_eta

    # (d) Lumped basin-mean CROPWAT Jensen's inequality diagnostic
    est_gl_lump_peff = np.zeros(len(val_seasons), dtype=np.float64)
    est_gl_cw_005_noclamp = np.zeros(len(val_seasons), dtype=np.float64)
    est_gl_lump_noclamp = np.zeros(len(val_seasons), dtype=np.float64)
    for si, s_yr in enumerate(val_seasons):
        s_vis = [vi for vi, (sy, _) in enumerate(eta_val_meta) if sy == s_yr]
        w = area_3d[s_to_idx[s_yr]]
        for vi in s_vis:
            mi = val_m_indices[vi]
            p_m = rain_m_all[mi]
            ep = eta_pred_kg_3d[vi]
            pe_m = cm.peff_cropwat(p_m)
            est_gl_cw_005_noclamp[si] += float(np.nansum((ep - pe_m) * w) * 1e-3)
            p_bar = cm.area_weighted_mean(p_m, w)
            e_bar = cm.area_weighted_mean(ep, w)
            pe_bar = float(cm.peff_cropwat(np.array([p_bar]))[0])
            est_gl_lump_peff[si] += float(max(0.0, e_bar - pe_bar) * w.sum() * 1e-3)
            est_gl_lump_noclamp[si] += float((e_bar - pe_bar) * w.sum() * 1e-3)
    _add_val_row("KG-stratified ET0F", "FAO CROPWAT", "Lumped basin mean (Jensen diagnostic)", est_gl_lump_peff)

    iwu_val_df = pd.DataFrame(iwu_val_rows)
    iwu_val_df.to_csv(out_dir / "validation_iwu_peff_methods_2017_2024.csv", index=False)

    # Scale & carryover diagnostic table
    o05_mean = float(otter_cal_kg["iwu_gl"][val_s_idxs].mean())
    o25_mean = float(otter25_val_gl.mean())
    cw05_mean = float(cw_store["KG-stratified ET0F_gl"].mean())
    cw05_nc_mean = float(est_gl_cw_005_noclamp.mean())
    lump_mean = float(est_gl_lump_peff.mean())
    lump_nc_mean = float(est_gl_lump_noclamp.mean())
    ref_mean = float(ref_gl_val.mean())
    jensen_df = pd.DataFrame([
        {"formulation": "CSIRO Collection 73785 reference", "mean_iwu_gl": ref_mean, "diff_vs_ref_gl": 0.0, "diff_vs_ref_pct": 0.0},
        {"formulation": "OTTER daily 2-layer 0.05 deg (KG ET0F, MAD=0.5)", "mean_iwu_gl": o05_mean, "diff_vs_ref_gl": o05_mean - ref_mean, "diff_vs_ref_pct": 100.0 * (o05_mean - ref_mean) / ref_mean},
        {"formulation": "OTTER daily 2-layer 0.25 deg (KG ET0F, MAD=0.5)", "mean_iwu_gl": o25_mean, "diff_vs_ref_gl": o25_mean - ref_mean, "diff_vs_ref_pct": 100.0 * (o25_mean - ref_mean) / ref_mean},
        {"formulation": "Gridded 0.05 deg max(0, ETa-Peff) CROPWAT", "mean_iwu_gl": cw05_mean, "diff_vs_ref_gl": cw05_mean - ref_mean, "diff_vs_ref_pct": 100.0 * (cw05_mean - ref_mean) / ref_mean},
        {"formulation": "Gridded 0.05 deg unclamped (ETa-Peff) CROPWAT", "mean_iwu_gl": cw05_nc_mean, "diff_vs_ref_gl": cw05_nc_mean - ref_mean, "diff_vs_ref_pct": 100.0 * (cw05_nc_mean - ref_mean) / ref_mean},
        {"formulation": "Lumped basin max(0, ETa-Peff) CROPWAT", "mean_iwu_gl": lump_mean, "diff_vs_ref_gl": lump_mean - ref_mean, "diff_vs_ref_pct": 100.0 * (lump_mean - ref_mean) / ref_mean},
        {"formulation": "Lumped basin unclamped (ETa-Peff) CROPWAT", "mean_iwu_gl": lump_nc_mean, "diff_vs_ref_gl": lump_nc_mean - ref_mean, "diff_vs_ref_pct": 100.0 * (lump_nc_mean - ref_mean) / ref_mean},
    ])
    jensen_df.to_csv(out_dir / "validation_jensen_scale_decomposition.csv", index=False)

    # Annual Table S2 comparing CSIRO Reference, OTTER (primary), OTTER (obs ETa), and FAO CROPWAT
    o_kg_gl = otter_cal_kg["iwu_gl"][val_s_idxs]
    o_kg_mm = otter_cal_kg["iwr_mm"][val_s_idxs]
    o_lu_gl = otter_cal_lump["iwu_gl"][val_s_idxs]
    o_lu_mm = otter_cal_lump["iwr_mm"][val_s_idxs]
    o_obs_gl = otter_obs["iwu_gl"][val_s_idxs]
    cw_kg_gl = cw_store["KG-stratified ET0F_gl"]
    cw_kg_mm = cw_kg_gl / area_val * 1e3
    s2_df = pd.DataFrame(
        {
            "season": val_seasons,
            "irrigated_area_km2": area_val,
            "ref_iwu_gl": ref_gl_val,
            "ref_iwu_mm": ref_mm_val,
            "est_kg_gl": o_kg_gl,
            "est_kg_mm": o_kg_mm,
            "diff_kg_gl": o_kg_gl - ref_gl_val,
            "est_lumped_gl": o_lu_gl,
            "est_lumped_mm": o_lu_mm,
            "diff_lumped_gl": o_lu_gl - ref_gl_val,
            "est_otter_obs_eta_gl": o_obs_gl,
            "diff_otter_obs_eta_gl": o_obs_gl - ref_gl_val,
            "est_cropwat_kg_gl": cw_kg_gl,
            "est_cropwat_kg_mm": cw_kg_mm,
            "diff_cropwat_kg_gl": cw_kg_gl - ref_gl_val,
            "otter_peff_mm": otter_cal_kg["peff_mm"][val_s_idxs],
            "otter_ro_mm": otter_cal_kg["ro_mm"][val_s_idxs],
            "otter_dperc_mm": otter_cal_kg["dperc_mm"][val_s_idxs],
            "uncredited_inseason_rain_gl": cw_store["KG-stratified ET0F_uncred"],
            "obs_eta_minus_peff_gl": cw_store["KG-stratified ET0F_obs_eta"],
            "structural_water_balance_bias_gl": cw_store["KG-stratified ET0F_obs_eta"] - ref_gl_val,
        }
    )
    s2_df.to_csv(out_dir / "validation_iwu_annual_table_s2.csv", index=False)

    # -----------------------------------------------------------------------
    # 7. Primary Model Selection Summary (OTTER + KG-stratified vs Lumped ET0F)
    # -----------------------------------------------------------------------
    ot_grid = iwu_val_df[
        (iwu_val_df["peff_method"] == "OTTER (daily 2-layer, SLGA)")
        & (iwu_val_df["peff_scale"] == "Gridded 0.05 deg")
    ].set_index("etof_scheme")
    lump_r = ot_grid.loc["Lumped basin ET0F"]
    kg_r = ot_grid.loc["KG-stratified ET0F"]
    eta_kg_r = pd.DataFrame(eta_val_rows)
    eta_cfb_kg = float(eta_kg_r[(eta_kg_r["region"] == "KG:Cfb") & (eta_kg_r["model"] == "KG-stratified ET0F")]["NSE"].iloc[0])
    eta_cfb_lu = float(eta_kg_r[(eta_kg_r["region"] == "KG:Cfb") & (eta_kg_r["model"] == "Lumped basin ET0F")]["NSE"].iloc[0])
    # Promote KG-stratified if it improves or matches basin OTTER NSE/RMSD AND improves regional ETa
    promote_kg = bool(
        ((kg_r["vol_NSE"] >= lump_r["vol_NSE"] - 0.01) and (eta_cfb_kg > eta_cfb_lu))
        or ((kg_r["vol_NSE"] > lump_r["vol_NSE"]) and (kg_r["depth_RMSD_mm"] < lump_r["depth_RMSD_mm"]))
    )
    sel_summary = {
        "primary_water_balance": "OTTER v1.0.1 (daily 2-layer root zone, CSIRO/SLGA soils, MAD=0.5)",
        "primary_model": "KG-stratified ET0F" if promote_kg else "Lumped basin ET0F",
        "promote_kg_as_primary": promote_kg,
        "otter_005_vs_025_diff_pct": float(100.0 * (o25_mean - o05_mean) / o05_mean),
        "otter_kg_vol_NSE": float(kg_r["vol_NSE"]),
        "otter_lumped_vol_NSE": float(lump_r["vol_NSE"]),
        "otter_kg_depth_NSE": float(kg_r["depth_NSE"]),
        "otter_kg_depth_RMSD_mm": float(kg_r["depth_RMSD_mm"]),
        "otter_kg_rel_bias_pct": float(kg_r["vol_RelBias_pct"]),
        "cropwat_kg_vol_NSE": float(iwu_val_df[(iwu_val_df["peff_method"] == "FAO CROPWAT") & (iwu_val_df["etof_scheme"] == "KG-stratified ET0F") & (iwu_val_df["peff_scale"] == "Gridded 0.05 deg")]["vol_NSE"].iloc[0]),
        "cropwat_kg_rel_bias_pct": float(iwu_val_df[(iwu_val_df["peff_method"] == "FAO CROPWAT") & (iwu_val_df["etof_scheme"] == "KG-stratified ET0F") & (iwu_val_df["peff_scale"] == "Gridded 0.05 deg")]["vol_RelBias_pct"].iloc[0]),
    }
    (out_dir / "model_selection_summary.json").write_text(json.dumps(sel_summary, indent=2), encoding="utf-8")
    # Remove legacy internal-label filename if present
    (out_dir / "d3_kg_promotion_decision.json").unlink(missing_ok=True)
    print(f"[HIST-VAL] Completed in {time.time() - t0:.1f}s | Selection:", json.dumps(sel_summary, indent=2), flush=True)
    return sel_summary


if __name__ == "__main__":
    run_historical_validation()
