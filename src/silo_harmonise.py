"""Phase 1: 12-month multi-source SILO Quantile Delta Mapping harmonisation.

Harmonises daily NEX-GDDP-CMIP6 ASCE-EWRI (2005) Penman-Monteith reference
evapotranspiration (`et0_pm`, computed via `openet-refet-gee` / `refet` from
`tasmax`, `tasmin`, `rsds`, `huss`, `sfcWind`, and MERIT DEM) and precipitation
(`pr_mm`) to the common 5 km SILO observational reference (`et_short_crop`
ASCE/FAO-56 Penman-Monteith ET0 and `daily_rain`) across ALL 12 calendar months
(`Jan-Dec`) over the CMIP6 `historical` overlap (`2001-2014`, identical across
all four SSPs), and checks continuity over `2015-2024` (`ssp245` vs. SILO).
"""

from __future__ import annotations

import time
from typing import Dict, Tuple

import numpy as np
import pandas as pd
import xarray as xr

from src import climate_math as cm
from src import config as cfg
from src.spatial_harmonise import (
    CMIP_H,
    CMIP_LATS,
    CMIP_LONS,
    CMIP_W_N,
    SILO_LATS,
    SILO_LONS,
)

N_QUANTILES = 41
Q_PROBS = np.linspace(0.0, 1.0, N_QUANTILES)


def _kg_group_2d(codes: np.ndarray) -> np.ndarray:
    out = np.full(codes.shape, "", dtype=object)
    for code, lbl in cfg.KG_CODE_TO_LABEL.items():
        out[codes == code] = cfg.KG_MINOR_MERGE_MAP.get(lbl, lbl)
    return out


def _aggregate_silo_to_025(
    arr_005: np.ndarray,
    weights_005: np.ndarray,
    silo_to_cmip_r: np.ndarray,
    silo_to_cmip_c: np.ndarray,
) -> np.ndarray:
    """Exact irrigated-area-weighted aggregation from 0.05 deg SILO to 0.25 deg CMIP6."""
    num = np.zeros((CMIP_H, CMIP_W_N), dtype=np.float64)
    den = np.zeros((CMIP_H, CMIP_W_N), dtype=np.float64)
    num_all = np.zeros((CMIP_H, CMIP_W_N), dtype=np.float64)
    cnt_all = np.zeros((CMIP_H, CMIP_W_N), dtype=np.float64)

    fin = np.isfinite(arr_005)
    if not fin.any():
        return np.full((CMIP_H, CMIP_W_N), np.nan)
    rr_a, cc_a = np.nonzero(fin)
    cr_a = silo_to_cmip_r[rr_a]
    cc25_a = silo_to_cmip_c[cc_a]
    in_a = (cr_a >= 0) & (cr_a < CMIP_H) & (cc25_a >= 0) & (cc25_a < CMIP_W_N)
    rr_a, cc_a, cr_a, cc25_a = rr_a[in_a], cc_a[in_a], cr_a[in_a], cc25_a[in_a]
    np.add.at(num_all, (cr_a, cc25_a), arr_005[rr_a, cc_a])
    np.add.at(cnt_all, (cr_a, cc25_a), 1.0)

    valid = fin & np.isfinite(weights_005) & (weights_005 > 0)
    if valid.any():
        rr, cc = np.nonzero(valid)
        cr = silo_to_cmip_r[rr]
        cc025 = silo_to_cmip_c[cc]
        in_bounds = (cr >= 0) & (cr < CMIP_H) & (cc025 >= 0) & (cc025 < CMIP_W_N)
        rr, cc, cr, cc025 = rr[in_bounds], cc[in_bounds], cr[in_bounds], cc025[in_bounds]
        w = weights_005[rr, cc]
        np.add.at(num, (cr, cc025), arr_005[rr, cc] * w)
        np.add.at(den, (cr, cc025), w)

    unweighted = np.divide(num_all, cnt_all, out=np.full((CMIP_H, CMIP_W_N), np.nan), where=cnt_all > 0)
    return np.where(den > 0, np.divide(num, den, out=np.zeros_like(num), where=den > 0), unweighted)


def _build_silo_reference_025_all12() -> xr.Dataset:
    """Aggregate 12-month SILO FAO-56 PM ET0, SILO-HS ET0, and rainfall (2000-2024) to 0.25 deg."""
    proc_dir = cfg.PROCESSED_DIR
    silo_dir = cfg.SILO_DAILY_DIR
    with xr.open_dataset(proc_dir / "irrigated_area_0p05deg_annual.nc") as ds_a005:
        mean_w005 = ds_a005["mean_irrigated_area_km2"].values.astype(np.float64)

    silo_to_cmip_r = np.floor((-24.5 - SILO_LATS) / 0.25).astype(np.int32)
    silo_to_cmip_c = np.floor((SILO_LONS - 138.5) / 0.25).astype(np.int32)
    silo_lat_rad_2d = np.deg2rad(SILO_LATS)[:, None] * np.ones((1, len(SILO_LONS)))

    ym_list = [(cy, mo) for cy in range(2000, 2025) for mo in range(1, 13)]
    n_m = len(ym_list)

    pm_025 = np.full((n_m, CMIP_H, CMIP_W_N), np.nan, dtype=np.float64)
    hs_025 = np.full((n_m, CMIP_H, CMIP_W_N), np.nan, dtype=np.float64)
    rain_025 = np.full((n_m, CMIP_H, CMIP_W_N), np.nan, dtype=np.float64)
    tmax_025 = np.full((n_m, CMIP_H, CMIP_W_N), np.nan, dtype=np.float64)
    tmin_025 = np.full((n_m, CMIP_H, CMIP_W_N), np.nan, dtype=np.float64)

    temp_dir = silo_dir if (silo_dir / "max_temp" / "mdb_2001.max_temp.nc").exists() else (cfg.RAW_DIR / "silo_mdb")
    has_temps = (temp_dir / "max_temp" / "mdb_2001.max_temp.nc").exists() and (
        temp_dir / "min_temp" / "mdb_2001.min_temp.nc"
    ).exists()

    idx = 0
    for cy in range(2000, 2025):
        with xr.open_dataset(silo_dir / "et_short_crop" / f"mdb_{cy}.et_short_crop.nc") as ds_et, \
             xr.open_dataset(silo_dir / "daily_rain" / f"mdb_{cy}.daily_rain.nc") as ds_pr:
            et_da = ds_et["et_short_crop"].reindex(lat=SILO_LATS, lon=SILO_LONS, method="nearest", tolerance=1e-3).load()
            pr_da = ds_pr["daily_rain"].reindex(lat=SILO_LATS, lon=SILO_LONS, method="nearest", tolerance=1e-3).load()

        if has_temps:
            with xr.open_dataset(temp_dir / "max_temp" / f"mdb_{cy}.max_temp.nc") as ds_tx, \
                 xr.open_dataset(temp_dir / "min_temp" / f"mdb_{cy}.min_temp.nc") as ds_tn:
                tx_da = ds_tx["max_temp"].reindex(lat=SILO_LATS, lon=SILO_LONS, method="nearest", tolerance=1e-3).load()
                tn_da = ds_tn["min_temp"].reindex(lat=SILO_LATS, lon=SILO_LONS, method="nearest", tolerance=1e-3).load()

        for mo in range(1, 13):
            et_m = et_da.sel(time=et_da.time.dt.month == mo).sum(dim="time", skipna=False).values
            pr_m = pr_da.sel(time=pr_da.time.dt.month == mo).sum(dim="time", skipna=False).values
            pm_025[idx] = _aggregate_silo_to_025(et_m, mean_w005, silo_to_cmip_r, silo_to_cmip_c)
            rain_025[idx] = _aggregate_silo_to_025(pr_m, mean_w005, silo_to_cmip_r, silo_to_cmip_c)
            if has_temps:
                tx_sel = tx_da.sel(time=tx_da.time.dt.month == mo)
                tn_sel = tn_da.sel(time=tn_da.time.dt.month == mo)
                if tx_sel.sizes.get("time", 0) > 0:
                    tx_v = tx_sel.values.astype(np.float64)
                    tn_v = tn_sel.values.astype(np.float64)
                    doys = tx_sel.time.dt.dayofyear.values
                    hs_sum = np.zeros_like(et_m, dtype=np.float64)
                    for di, doy in enumerate(doys):
                        hs_sum += cm.hargreaves_samani_daily(tx_v[di], tn_v[di], silo_lat_rad_2d, int(doy))
                    hs_025[idx] = _aggregate_silo_to_025(hs_sum, mean_w005, silo_to_cmip_r, silo_to_cmip_c)
                    with np.errstate(all="ignore"):
                        tx_m = np.where(np.any(np.isfinite(tx_v), axis=0), np.nanmean(tx_v, axis=0), np.nan)
                        tn_m = np.where(np.any(np.isfinite(tn_v), axis=0), np.nanmean(tn_v, axis=0), np.nan)
                    tmax_025[idx] = _aggregate_silo_to_025(tx_m, mean_w005, silo_to_cmip_r, silo_to_cmip_c)
                    tmin_025[idx] = _aggregate_silo_to_025(tn_m, mean_w005, silo_to_cmip_r, silo_to_cmip_c)
            idx += 1

    times = pd.to_datetime([f"{cy}-{mo:02d}-01" for cy, mo in ym_list])
    months = np.array([mo for _, mo in ym_list], dtype=np.int32)
    years = np.array([cy for cy, _ in ym_list], dtype=np.int32)
    seasons = np.where(months >= 9, years + 1, years).astype(np.int32)

    ds_out = xr.Dataset(
        {
            "et0_silo_pm_mm": (("time", "lat", "lon"), pm_025.astype(np.float32)),
            "et0_silo_hs_mm": (("time", "lat", "lon"), hs_025.astype(np.float32)),
            "rain_silo_mm": (("time", "lat", "lon"), rain_025.astype(np.float32)),
            "tmax_silo_c": (("time", "lat", "lon"), tmax_025.astype(np.float32)),
            "tmin_silo_c": (("time", "lat", "lon"), tmin_025.astype(np.float32)),
        },
        coords={
            "time": times,
            "year": ("time", years),
            "season": ("time", seasons),
            "month": ("time", months),
            "lat": CMIP_LATS,
            "lon": CMIP_LONS,
        },
        attrs={"has_silo_temps": int(has_temps)},
    )
    ds_out.to_netcdf(
        proc_dir / "silo_reference_0p25deg_2001_2024.nc",
        encoding={v: {"zlib": True, "complevel": 4} for v in ds_out.data_vars},
    )
    return ds_out


def _build_cmip6_overlap_monthly_all12() -> xr.Dataset:
    """Aggregate 12-month daily NEX-GDDP-CMIP6 ASCE-PM ETo and rain (2000-2024) to monthly sums."""
    asce_dir = cfg.CMIP6_DAILY_ASCE_DIR
    proc_dir = cfg.PROCESSED_DIR
    ym_list = [(cy, mo) for cy in range(2000, 2025) for mo in range(1, 13)]
    n_g = len(cfg.ACTIVE_GCMS)
    n_m = len(ym_list)

    et0_cube = np.full((n_g, n_m, CMIP_H, CMIP_W_N), np.nan, dtype=np.float32)
    rain_cube = np.full((n_g, n_m, CMIP_H, CMIP_W_N), np.nan, dtype=np.float32)

    for gi, gcm in enumerate(cfg.ACTIVE_GCMS):
        idx = 0
        for cy in range(2000, 2025):
            scen = "historical" if cy <= 2014 else "ssp245"
            p = asce_dir / gcm / scen / f"{gcm}_{scen}_{cy}.nc"
            with xr.open_dataset(p, engine="netcdf4") as ds:
                et0_d = ds["et0_pm"].load()
                pr_d = ds["pr_mm"].load()
            for mo in range(1, 13):
                et0_cube[gi, idx] = et0_d.sel(time=et0_d.time.dt.month == mo).sum(dim="time").values.astype(np.float32)
                rain_cube[gi, idx] = pr_d.sel(time=pr_d.time.dt.month == mo).sum(dim="time").values.astype(np.float32)
                idx += 1

    times = pd.to_datetime([f"{cy}-{mo:02d}-01" for cy, mo in ym_list])
    months = np.array([mo for _, mo in ym_list], dtype=np.int32)
    years = np.array([cy for cy, _ in ym_list], dtype=np.int32)
    seasons = np.where(months >= 9, years + 1, years).astype(np.int32)

    ds_out = xr.Dataset(
        {
            "et0_gcm_pm_mm": (("gcm", "time", "lat", "lon"), et0_cube),
            "rain_gcm_mm": (("gcm", "time", "lat", "lon"), rain_cube),
        },
        coords={
            "gcm": cfg.ACTIVE_GCMS,
            "time": times,
            "year": ("time", years),
            "season": ("time", seasons),
            "month": ("time", months),
            "lat": CMIP_LATS,
            "lon": CMIP_LONS,
        },
    )
    ds_out.to_netcdf(
        proc_dir / "cmip6_overlap_monthly_0p25deg_2001_2024.nc",
        encoding={v: {"zlib": True, "complevel": 4} for v in ds_out.data_vars},
    )
    return ds_out


def apply_qdm_field(
    x_fut: np.ndarray,
    cell_scale_ratio: np.ndarray,
    gcm_hist_mean: np.ndarray,
    q_gcm_norm: np.ndarray,
    q_silo_norm: np.ndarray,
    kg_zone_idx_2d: np.ndarray,
    is_precip: bool = False,
) -> np.ndarray:
    """Apply cell-mean-anchored KG-zone empirical quantile mapping with
    multiplicative tail-ratio preservation beyond historical bounds
    (following the tail-preserving principle of Cannon et al., 2015).
    """
    out = np.full_like(x_fut, np.nan, dtype=np.float64)
    silo_mean = gcm_hist_mean * cell_scale_ratio
    valid = np.isfinite(x_fut) & np.isfinite(silo_mean) & (gcm_hist_mean > 0) & (kg_zone_idx_2d >= 0)
    if not valid.any():
        return out

    rr, cc = np.nonzero(valid)
    z_ids = kg_zone_idx_2d[rr, cc]
    a_val = np.maximum(x_fut[rr, cc], 0.0) / np.maximum(gcm_hist_mean[rr, cc], 1e-6)
    s_mu = silo_mean[rr, cc]

    mapped = np.empty_like(a_val)
    for zi in np.unique(z_ids):
        m = z_ids == zi
        qg = q_gcm_norm[zi]
        qs = q_silo_norm[zi]
        av = a_val[m]
        tau = np.interp(av, qg, Q_PROBS, left=0.0, right=1.0)
        qg_tau = np.interp(tau, Q_PROBS, qg)
        qs_tau = np.interp(tau, Q_PROBS, qs)
        if is_precip:
            tau_eff = np.minimum(tau, 0.95)
            qg_t = np.interp(tau_eff, Q_PROBS, qg)
            qs_t = np.interp(tau_eff, Q_PROBS, qs)
            q_ratio = np.clip(qs_t / np.maximum(qg_t, 0.15), 0.85, 1.15)
            safe = qg_tau >= 0.15
            a_mapped = np.where(safe, av * q_ratio, np.maximum(0.0, qs_tau + (av - qg_tau)))
        else:
            delta_m = np.clip(av / np.maximum(qg_tau, 0.25), 0.5, 2.0)
            a_mapped = qs_tau * delta_m
        mapped[m] = np.maximum(0.0, s_mu[m] * a_mapped)

    out[rr, cc] = mapped
    return out


def fit_and_verify_silo_harmonisation() -> None:
    t0 = time.time()
    cfg.ensure_dirs()
    proc_dir = cfg.PROCESSED_DIR
    out_dir = cfg.RESULTS_DIR

    print("[HARMONISE] Aggregating 12-month daily SILO reference (2000-2024) to 0.25 deg...", flush=True)
    ds_silo = _build_silo_reference_025_all12()
    print("[HARMONISE] Aggregating 12-month daily ASCE-PM NEX-GDDP-CMIP6 overlap (2000-2024)...", flush=True)
    ds_gcm = _build_cmip6_overlap_monthly_all12()

    with xr.open_dataset(proc_dir / "irrigated_area_0p25deg_annual.nc") as ds_area:
        w_24 = ds_area["mean_irrigated_area_km2"].values.astype(np.float64)
        dom_kg = ds_area["dominant_kg_code"].values
    kg_2d = _kg_group_2d(dom_kg)

    zones = cfg.KG_MAJOR_ZONES
    z_to_idx = {z: i for i, z in enumerate(zones)}
    kg_idx_2d = np.full((CMIP_H, CMIP_W_N), -1, dtype=np.int16)
    for z, zi in z_to_idx.items():
        kg_idx_2d[kg_2d == z] = zi
    kg_idx_2d[(w_24 > 0) & (kg_idx_2d < 0)] = z_to_idx["BSk"]

    years = ds_silo["year"].values.astype(int)
    seasons = ds_silo["season"].values.astype(int)
    months = ds_silo["month"].values.astype(int)

    # Fit strictly on CMIP6 `historical` experiment water-seasons 2001-2014 (Sep 2000 - Aug 2014; 14 yrs x 8 GCMs = 112 model-years per month)
    fit_mask_t = (seasons >= 2001) & (seasons <= 2014)
    # Irrigation-season evaluation windows (Sep-Apr seasons 2001-2014 fit & 2015-2024 OOS check)
    is_irr_mo = np.isin(months, cfg.IRRIGATION_MONTHS)
    irr_fit_mask = is_irr_mo & (seasons >= 2001) & (seasons <= 2014)
    irr_oos_mask = is_irr_mo & (seasons >= 2015) & (seasons <= 2024)
    irr_full_mask = is_irr_mo & (seasons >= 2001) & (seasons <= 2024)

    n_g = len(cfg.ACTIVE_GCMS)
    n_mo = 12
    n_z = len(zones)

    et0_gcm_mean = np.full((n_g, n_mo, CMIP_H, CMIP_W_N), np.nan, dtype=np.float64)
    et0_scale = np.full((n_g, n_mo, CMIP_H, CMIP_W_N), np.nan, dtype=np.float64)
    et0_q_gcm = np.full((n_g, n_mo, n_z, N_QUANTILES), np.nan, dtype=np.float64)
    et0_q_silo = np.full((n_mo, n_z, N_QUANTILES), np.nan, dtype=np.float64)

    pr_gcm_mean = np.full((n_g, n_mo, CMIP_H, CMIP_W_N), np.nan, dtype=np.float64)
    pr_scale = np.full((n_g, n_mo, CMIP_H, CMIP_W_N), np.nan, dtype=np.float64)
    pr_q_gcm = np.full((n_g, n_mo, n_z, N_QUANTILES), np.nan, dtype=np.float64)
    pr_q_silo = np.full((n_mo, n_z, N_QUANTILES), np.nan, dtype=np.float64)

    silo_pm = ds_silo["et0_silo_pm_mm"].values.astype(np.float64)
    silo_hs = ds_silo["et0_silo_hs_mm"].values.astype(np.float64)
    silo_pr = ds_silo["rain_silo_mm"].values.astype(np.float64)
    gcm_pm = ds_gcm["et0_gcm_pm_mm"].values.astype(np.float64)
    gcm_pr = ds_gcm["rain_gcm_mm"].values.astype(np.float64)

    irr_mask = w_24 > 0

    for mo in cfg.ALL_MONTHS:
        mi = mo - 1
        tm = fit_mask_t & (months == mo)
        s_pm_m = silo_pm[tm]
        s_pr_m = silo_pr[tm]
        s_pm_mu = np.nanmean(s_pm_m, axis=0)
        s_pr_mu = np.nanmean(s_pr_m, axis=0)

        g_et_pool_mu = np.nanmean(gcm_pm[:, tm], axis=(0, 1))
        g_pr_pool_mu = np.nanmean(gcm_pr[:, tm], axis=(0, 1))
        et0_ratio_pool = np.where(
            irr_mask & (g_et_pool_mu > 0) & np.isfinite(s_pm_mu),
            np.clip(s_pm_mu / np.maximum(g_et_pool_mu, 1e-6), 0.70, 1.35),
            np.nan,
        )
        pr_ratio_pool = np.where(
            irr_mask & (g_pr_pool_mu > 0) & np.isfinite(s_pr_mu),
            np.clip(s_pr_mu / np.maximum(g_pr_pool_mu, 0.5), 0.75, 1.35),
            np.nan,
        )

        for zi in range(n_z):
            zm = irr_mask & (kg_idx_2d == zi)
            if not zm.any():
                et0_q_silo[mi, zi] = np.ones(N_QUANTILES)
                pr_q_silo[mi, zi] = np.ones(N_QUANTILES)
                for gi in range(n_g):
                    et0_q_gcm[gi, mi, zi] = np.ones(N_QUANTILES)
                    pr_q_gcm[gi, mi, zi] = np.ones(N_QUANTILES)
                continue
            norm_et0 = (s_pm_m[:, zm] / np.maximum(s_pm_mu[zm][None, :], 1e-6)).ravel()
            norm_et0 = norm_et0[np.isfinite(norm_et0)]
            et0_q_silo[mi, zi] = np.quantile(norm_et0, Q_PROBS)
            norm_pr = (s_pr_m[:, zm] / np.maximum(s_pr_mu[zm][None, :], 0.5)).ravel()
            norm_pr = norm_pr[np.isfinite(norm_pr)]
            pr_q_silo[mi, zi] = np.quantile(norm_pr, Q_PROBS)

            ne_pool = (gcm_pm[:, tm][:, :, zm] / np.maximum(g_et_pool_mu[zm][None, None, :], 1e-6)).ravel()
            ne_pool = ne_pool[np.isfinite(ne_pool)]
            q_et_pool = np.quantile(ne_pool, Q_PROBS)
            np_pool = (gcm_pr[:, tm][:, :, zm] / np.maximum(g_pr_pool_mu[zm][None, None, :], 0.5)).ravel()
            np_pool = np_pool[np.isfinite(np_pool)]
            q_pr_pool = np.quantile(np_pool, Q_PROBS)
            for gi in range(n_g):
                et0_q_gcm[gi, mi, zi] = q_et_pool
                pr_q_gcm[gi, mi, zi] = q_pr_pool

        for gi in range(n_g):
            et0_gcm_mean[gi, mi] = g_et_pool_mu
            et0_scale[gi, mi] = et0_ratio_pool
            pr_gcm_mean[gi, mi] = g_pr_pool_mu
            pr_scale[gi, mi] = pr_ratio_pool

    ds_params = xr.Dataset(
        {
            "et0_gcm_mean": (("gcm", "month", "lat", "lon"), et0_gcm_mean.astype(np.float32)),
            "et0_scale": (("gcm", "month", "lat", "lon"), et0_scale.astype(np.float32)),
            "et0_q_gcm": (("gcm", "month", "kg_zone", "q"), et0_q_gcm.astype(np.float32)),
            "et0_q_silo": (("month", "kg_zone", "q"), et0_q_silo.astype(np.float32)),
            "pr_gcm_mean": (("gcm", "month", "lat", "lon"), pr_gcm_mean.astype(np.float32)),
            "pr_scale": (("gcm", "month", "lat", "lon"), pr_scale.astype(np.float32)),
            "pr_q_gcm": (("gcm", "month", "kg_zone", "q"), pr_q_gcm.astype(np.float32)),
            "pr_q_silo": (("month", "kg_zone", "q"), pr_q_silo.astype(np.float32)),
            "kg_zone_idx": (("lat", "lon"), kg_idx_2d),
        },
        coords={
            "gcm": cfg.ACTIVE_GCMS,
            "month": cfg.ALL_MONTHS,
            "kg_zone": zones,
            "q": Q_PROBS,
            "lat": CMIP_LATS,
            "lon": CMIP_LONS,
        },
        attrs={
            "fit_window": "All 12 calendar months across 2001-2014 (CMIP6 historical experiment vs. SILO FAO-56 PM & daily_rain)",
            "method": "Ensemble-pooled cell-mean anchored + KG-zone multiplicative Quantile Delta Mapping (Cannon et al., 2015)",
        },
    )
    ds_params.to_netcdf(proc_dir / "silo_qdm_harmonisation_params.nc")

    # Apply harmonisation across all 300 overlap months (2000-2024)
    gcm_et0_harm = np.full_like(gcm_pm, np.nan)
    gcm_pr_harm = np.full_like(gcm_pr, np.nan)
    for gi in range(n_g):
        for t_i in range(len(months)):
            mi = int(months[t_i]) - 1
            gcm_et0_harm[gi, t_i] = apply_qdm_field(
                gcm_pm[gi, t_i],
                et0_scale[gi, mi],
                et0_gcm_mean[gi, mi],
                et0_q_gcm[gi, mi],
                et0_q_silo[mi],
                kg_idx_2d,
                is_precip=False,
            )
            gcm_pr_harm[gi, t_i] = apply_qdm_field(
                gcm_pr[gi, t_i],
                pr_scale[gi, mi],
                pr_gcm_mean[gi, mi],
                pr_q_gcm[gi, mi],
                pr_q_silo[mi],
                kg_idx_2d,
                is_precip=True,
            )

    # Evaluate irrigation-season (Sep-Apr) diagnostics for Fig. 3 & Fig. S2
    diag_rows = []
    overlap_series_rows = []
    for reg in ["MDB"] + zones:
        w = w_24 if reg == "MDB" else np.where(kg_2d == reg, w_24, 0.0)
        if w.sum() <= 0:
            continue
        for window_lbl, tmask in (
            ("Historical fit (2001-2014)", irr_fit_mask),
            ("Continuity check (2015-2024)", irr_oos_mask),
            ("Full overlap (2001-2024)", irr_full_mask),
        ):
            t_idxs = np.where(tmask)[0]
            s_pm_s = pd.Series([cm.area_weighted_mean(silo_pm[i], w) for i in t_idxs], index=seasons[t_idxs]).groupby(level=0).sum()
            s_hs_s = pd.Series([cm.area_weighted_mean(silo_hs[i], w) for i in t_idxs], index=seasons[t_idxs]).groupby(level=0).sum()
            s_pr_s = pd.Series([cm.area_weighted_mean(silo_pr[i], w) for i in t_idxs], index=seasons[t_idxs]).groupby(level=0).sum()

            for gi, gcm in enumerate(cfg.ACTIVE_GCMS):
                g_raw_et = pd.Series([cm.area_weighted_mean(gcm_pm[gi, i], w) for i in t_idxs], index=seasons[t_idxs]).groupby(level=0).sum()
                g_hrm_et = pd.Series([cm.area_weighted_mean(gcm_et0_harm[gi, i], w) for i in t_idxs], index=seasons[t_idxs]).groupby(level=0).sum()
                g_raw_pr = pd.Series([cm.area_weighted_mean(gcm_pr[gi, i], w) for i in t_idxs], index=seasons[t_idxs]).groupby(level=0).sum()
                g_hrm_pr = pd.Series([cm.area_weighted_mean(gcm_pr_harm[gi, i], w) for i in t_idxs], index=seasons[t_idxs]).groupby(level=0).sum()

                diag_rows.append(
                    {
                        "region": reg,
                        "window": window_lbl,
                        "gcm": gcm,
                        "silo_pm_et0_mm": float(s_pm_s.mean()),
                        "silo_hs_et0_mm": float(s_hs_s.mean()),
                        "hs_minus_pm_structural_bias_mm": float(s_hs_s.mean() - s_pm_s.mean()),
                        "hs_minus_pm_structural_bias_pct": 100.0 * float((s_hs_s.mean() - s_pm_s.mean()) / s_pm_s.mean()),
                        "gcm_raw_et0_mm": float(g_raw_et.mean()),
                        "gcm_harm_et0_mm": float(g_hrm_et.mean()),
                        "et0_raw_bias_mm": float(g_raw_et.mean() - s_pm_s.mean()),
                        "et0_raw_bias_pct": 100.0 * float((g_raw_et.mean() - s_pm_s.mean()) / s_pm_s.mean()),
                        "et0_harm_bias_mm": float(g_hrm_et.mean() - s_pm_s.mean()),
                        "et0_harm_bias_pct": 100.0 * float((g_hrm_et.mean() - s_pm_s.mean()) / s_pm_s.mean()),
                        "silo_rain_mm": float(s_pr_s.mean()),
                        "gcm_raw_rain_mm": float(g_raw_pr.mean()),
                        "gcm_harm_rain_mm": float(g_hrm_pr.mean()),
                        "rain_raw_bias_mm": float(g_raw_pr.mean() - s_pr_s.mean()),
                        "rain_raw_bias_pct": 100.0 * float((g_raw_pr.mean() - s_pr_s.mean()) / s_pr_s.mean()),
                        "rain_harm_bias_mm": float(g_hrm_pr.mean() - s_pr_s.mean()),
                        "rain_harm_bias_pct": 100.0 * float((g_hrm_pr.mean() - s_pr_s.mean()) / s_pr_s.mean()),
                    }
                )

        for s_yr in range(2001, 2025):
            sm = np.where(is_irr_mo & (seasons == s_yr))[0]
            s_pm_y = sum(cm.area_weighted_mean(silo_pm[i], w) for i in sm)
            s_hs_y = sum(cm.area_weighted_mean(silo_hs[i], w) for i in sm)
            s_pr_y = sum(cm.area_weighted_mean(silo_pr[i], w) for i in sm)
            for gi, gcm in enumerate(cfg.ACTIVE_GCMS):
                overlap_series_rows.append(
                    {
                        "region": reg,
                        "season": s_yr,
                        "gcm": gcm,
                        "silo_pm_et0_mm": s_pm_y,
                        "silo_hs_et0_mm": s_hs_y,
                        "silo_rain_mm": s_pr_y,
                        "gcm_raw_et0_mm": sum(cm.area_weighted_mean(gcm_pm[gi, i], w) for i in sm),
                        "gcm_harm_et0_mm": sum(cm.area_weighted_mean(gcm_et0_harm[gi, i], w) for i in sm),
                        "gcm_raw_rain_mm": sum(cm.area_weighted_mean(gcm_pr[gi, i], w) for i in sm),
                        "gcm_harm_rain_mm": sum(cm.area_weighted_mean(gcm_pr_harm[gi, i], w) for i in sm),
                    }
                )

    diag_df = pd.DataFrame(diag_rows)
    diag_df.to_csv(out_dir / "silo_vs_cmip6_overlap_diagnostics.csv", index=False)
    pd.DataFrame(overlap_series_rows).to_csv(out_dir / "silo_cmip6_overlap_annual_2001_2024.csv", index=False)

    mdb_fit = diag_df[(diag_df["region"] == "MDB") & (diag_df["window"] == "Historical fit (2001-2014)")]
    mdb_chk = diag_df[(diag_df["region"] == "MDB") & (diag_df["window"] == "Continuity check (2015-2024)")]
    print(
        f"[HARMONISE] Completed 12-month QDM in {time.time() - t0:.1f}s\n"
        f"  MDB 2001-2014 fit:  ET0 raw = {mdb_fit['et0_raw_bias_pct'].mean():+.2f}% -> harm = {mdb_fit['et0_harm_bias_pct'].mean():+.2f}% | "
        f"Rain raw = {mdb_fit['rain_raw_bias_pct'].mean():+.2f}% -> harm = {mdb_fit['rain_harm_bias_pct'].mean():+.2f}%\n"
        f"  MDB 2015-2024 OOS:  ET0 raw = {mdb_chk['et0_raw_bias_pct'].mean():+.2f}% -> harm = {mdb_chk['et0_harm_bias_pct'].mean():+.2f}% | "
        f"Rain raw = {mdb_chk['rain_raw_bias_pct'].mean():+.2f}% -> harm = {mdb_chk['rain_harm_bias_pct'].mean():+.2f}%",
        flush=True,
    )


if __name__ == "__main__":
    fit_and_verify_silo_harmonisation()
