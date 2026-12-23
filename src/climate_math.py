"""Pure, unit-tested hydrological and statistical equations for MDB IWU.

All equations follow ASCE-EWRI (2005, 2025), FAO-56 (Allen et al., 1998),
refet (ASCE Standardized Penman-Monteith), pyCropWat (Majumdar et al., 2026),
and Bosshard et al. (2013).
"""

from __future__ import annotations

import itertools
from typing import Dict, Tuple

import numpy as np
import pandas as pd
from scipy import stats

# Import pyCropWat effective-precipitation formulas directly when available so
# calculations remain identical to the published package (Majumdar et al., 2026).
try:
    from pycropwat.methods import (
        cropwat_effective_precip as _pycw_cropwat,
        fao_aglw_effective_precip as _pycw_fao_aglw,
        fixed_percentage_effective_precip as _pycw_fixed_pct,
        usda_scs_effective_precip as _pycw_usda_scs,
    )
    HAS_PYCROPWAT = True
except ImportError:  # pragma: no cover
    HAS_PYCROPWAT = False


# ---------------------------------------------------------------------------
# Unit conversions
# ---------------------------------------------------------------------------

def kelvin_to_celsius(temp_k: np.ndarray) -> np.ndarray:
    """Convert temperature from Kelvin to degrees Celsius."""
    return np.asarray(temp_k, dtype=np.float64) - 273.15


def precip_flux_to_mm_day(pr_kg_m2_s: np.ndarray) -> np.ndarray:
    """Convert precipitation flux (kg m-2 s-1) to daily depth (mm day-1)."""
    return np.maximum(np.asarray(pr_kg_m2_s, dtype=np.float64) * 86400.0, 0.0)


def depth_area_to_gl(depth_mm: np.ndarray, area_km2: np.ndarray) -> np.ndarray:
    """Convert water depth (mm) x area (km2) to volume in gigalitres (GL).

    1 mm over 1 km2 = 1e-3 m * 1e6 m2 = 1e3 m3 = 1e6 L = 1e-3 GL.
    """
    return np.asarray(depth_mm, dtype=np.float64) * np.asarray(area_km2, dtype=np.float64) * 1e-3


# ---------------------------------------------------------------------------
# Calendar harmonisation (non-Gregorian CMIP6 -> Gregorian day counts)
# ---------------------------------------------------------------------------

def harmonise_calendar_month(
    values: np.ndarray,
    target_days: int,
    accumulated: bool = False,
) -> np.ndarray:
    """Map native daily values (360-day or no-leap) to Gregorian month length.

    For temperatures (accumulated=False): linear interpolation at fractional-month
    day centres with edge clamping.
    For precipitation (accumulated=True): day-interval overlap redistribution that
    exactly conserves the monthly rainfall total.
    """
    arr = np.asarray(values, dtype=np.float64)
    source_days = arr.shape[0]
    if source_days == target_days:
        return arr.copy()

    if accumulated:
        source_edges = np.linspace(0.0, 1.0, source_days + 1)
        target_edges = np.linspace(0.0, 1.0, target_days + 1)
        overlap = np.maximum(
            0.0,
            np.minimum(target_edges[1:, None], source_edges[None, 1:])
            - np.maximum(target_edges[:-1, None], source_edges[None, :-1]),
        )
        matrix = overlap * source_days
    else:
        source_centres = (np.arange(source_days) + 0.5) / source_days
        target_centres = (np.arange(target_days) + 0.5) / target_days
        matrix = np.stack(
            [np.interp(target_centres, source_centres, col) for col in np.eye(source_days).T],
            axis=1,
        )

    orig_shape = arr.shape[1:]
    flat = arr.reshape(source_days, -1)
    finite = np.isfinite(flat)
    result = matrix @ np.where(finite, flat, 0.0)
    missing = (matrix > 0.0).astype(np.float64) @ (~finite).astype(np.float64)
    out = np.where(missing > 0.0, np.nan, result)
    return out.reshape((target_days,) + orig_shape)


# ---------------------------------------------------------------------------
# Extraterrestrial radiation (Ra) and Hargreaves-Samani ET0 (FAO-56)
# ---------------------------------------------------------------------------

def extraterrestrial_radiation(
    latitude_rad: np.ndarray,
    day_of_year: int | np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute FAO-56 daily extraterrestrial radiation Ra (MJ m-2 day-1 and mm day-1).

    Follows Allen et al. (1998), Equations 21-25, with 0.408 mm (MJ m-2)-1.
    """
    lat = np.asarray(latitude_rad, dtype=np.float64)
    doy = np.asarray(day_of_year, dtype=np.float64)
    dr = 1.0 + 0.033 * np.cos(2.0 * np.pi * doy / 365.0)
    delta = 0.409 * np.sin(2.0 * np.pi * doy / 365.0 - 1.39)
    acos_arg = np.clip(-np.tan(lat) * np.tan(delta), -1.0, 1.0)
    ws = np.arccos(acos_arg)
    ra_mj = (
        (24.0 * 60.0 / np.pi)
        * 0.0820
        * dr
        * (
            ws * np.sin(lat) * np.sin(delta)
            + np.cos(lat) * np.cos(delta) * np.sin(ws)
        )
    )
    ra_mj = np.maximum(ra_mj, 0.0)
    return ra_mj, ra_mj * 0.408


def asce_pm_daily(
    tmax_c: np.ndarray,
    tmin_c: np.ndarray,
    rs_mj: np.ndarray,
    huss: np.ndarray,
    uz_10m: np.ndarray,
    elev_m: np.ndarray,
    lat_deg: np.ndarray,
    day_of_year: int | np.ndarray,
    zw_m: float = 10.0,
) -> np.ndarray:
    """Compute daily ASCE-EWRI (2005) standardized short-crop PM ETo (mm day-1) via `refet`."""
    import refet

    tmax = np.maximum(np.asarray(tmax_c, dtype=np.float64), np.asarray(tmin_c, dtype=np.float64))
    tmin = np.asarray(tmin_c, dtype=np.float64)
    rs = np.maximum(0.0, np.asarray(rs_mj, dtype=np.float64))
    q = np.maximum(0.0, np.asarray(huss, dtype=np.float64))
    uz = np.maximum(0.0, np.asarray(uz_10m, dtype=np.float64))
    elev = np.asarray(elev_m, dtype=np.float64)
    pair = refet.calcs.air_pressure(elev, method="asce")
    ea = refet.calcs.actual_vapor_pressure(q=q, pair=pair)
    eto = refet.Daily(
        tmin=tmin,
        tmax=tmax,
        ea=ea,
        rs=rs,
        uz=uz,
        zw=zw_m,
        elev=elev,
        lat=np.asarray(lat_deg, dtype=np.float64),
        doy=day_of_year,
        method="asce",
    ).eto()
    return np.where(np.isfinite(eto), np.maximum(0.0, eto), np.nan)


def hargreaves_samani_daily(
    tmax_c: np.ndarray,
    tmin_c: np.ndarray,
    latitude_rad: np.ndarray,
    day_of_year: int | np.ndarray,
    coeff: float = 0.0023,
) -> np.ndarray:
    """Compute daily Hargreaves-Samani ET0 (mm day-1) using Tmean = (Tmax + Tmin)/2."""
    tmax = np.asarray(tmax_c, dtype=np.float64)
    tmin = np.asarray(tmin_c, dtype=np.float64)
    _, ra_mm = extraterrestrial_radiation(latitude_rad, day_of_year)
    tmean = 0.5 * (tmax + tmin)
    tdiff = np.maximum(tmax - tmin, 0.0)
    eto = coeff * ra_mm * (tmean + 17.8) * np.sqrt(tdiff)
    return np.maximum(eto, 0.0)


# ---------------------------------------------------------------------------
# Effective precipitation (Peff) formulations (consistent gridded scale)
# ---------------------------------------------------------------------------

def peff_cropwat(pr_mm: np.ndarray) -> np.ndarray:
    """FAO CROPWAT monthly effective precipitation (Smith, 1992; pyCropWat)."""
    pr = np.maximum(np.asarray(pr_mm, dtype=np.float64), 0.0)
    if HAS_PYCROPWAT:
        out = _pycw_cropwat(pr).astype(np.float64)
        return np.where(np.isfinite(pr_mm), out, np.nan)
    out = np.where(pr <= 250.0, pr * (125.0 - 0.2 * pr) / 125.0, 125.0 + 0.1 * pr)
    return np.where(np.isfinite(pr_mm), out, np.nan)


def peff_fixed_70(pr_mm: np.ndarray, fraction: float = 0.70) -> np.ndarray:
    """Fixed percentage (70%) monthly effective precipitation."""
    pr = np.maximum(np.asarray(pr_mm, dtype=np.float64), 0.0)
    if HAS_PYCROPWAT:
        out = _pycw_fixed_pct(pr, percentage=fraction).astype(np.float64)
        return np.where(np.isfinite(pr_mm), out, np.nan)
    return np.where(np.isfinite(pr_mm), pr * fraction, np.nan)


def peff_fao_aglw(pr_mm: np.ndarray) -> np.ndarray:
    """FAO/AGLW dependable rainfall (80% exceedance) effective precipitation."""
    pr = np.maximum(np.asarray(pr_mm, dtype=np.float64), 0.0)
    if HAS_PYCROPWAT:
        out = _pycw_fao_aglw(pr).astype(np.float64)
        return np.where(np.isfinite(pr_mm), out, np.nan)
    out = np.where(pr <= 70.0, np.maximum(0.6 * pr - 10.0, 0.0), 0.8 * pr - 24.0)
    return np.where(np.isfinite(pr_mm), out, np.nan)


def peff_usda_scs_tr21(
    pr_mm: np.ndarray,
    et_mm: np.ndarray,
    storage_mm: float | np.ndarray = 76.2,
) -> np.ndarray:
    """USDA-SCS TR-21 monthly effective precipitation (NEH Part 623, Ch. 2).

    Parameters
    ----------
    pr_mm : array-like
        Monthly total precipitation (mm).
    et_mm : array-like
        Monthly crop/reference evapotranspiration (mm).
    storage_mm : float or array-like, default 76.2
        Net irrigation storage depth d in mm (76.2 mm = 3 inches standard, or
        spatially varying AWC * MAD * rooting_depth from FAO HWSD v2 via pyCropWat).
    """
    pr = np.maximum(np.asarray(pr_mm, dtype=np.float64), 0.0)
    et = np.maximum(np.asarray(et_mm, dtype=np.float64), 0.0)
    d_in = np.asarray(storage_mm, dtype=np.float64) / 25.4
    pr_in = pr / 25.4
    et_in = et / 25.4
    sf = 0.531747 + 0.295164 * d_in - 0.057697 * (d_in ** 2) + 0.003804 * (d_in ** 3)
    pr_term = np.maximum((np.maximum(pr_in, 1e-3) ** 0.82416) * 0.70917 - 0.11556, 0.0)
    et_term = np.power(10.0, et_in * 0.02426)
    pe_in = np.clip(sf * pr_term * et_term, 0.0, np.minimum(pr_in, et_in))
    pe_mm = pe_in * 25.4
    valid = np.isfinite(pr_mm) & np.isfinite(et_mm) & np.isfinite(storage_mm)
    return np.where(valid, pe_mm, np.nan)


def peff_usda_scs_awc(
    pr_mm: np.ndarray,
    et_mm: np.ndarray,
    awc_vol_frac: np.ndarray,
    rooting_depth_m: float = 1.0,
    mad_factor: float = 0.5,
) -> np.ndarray:
    """USDA-SCS TR-21 with spatially varying AWC (pyCropWat / FAO HWSD v2)."""
    if HAS_PYCROPWAT:
        out = _pycw_usda_scs(
            np.asarray(pr_mm, dtype=np.float64),
            np.asarray(et_mm, dtype=np.float64),
            np.asarray(awc_vol_frac, dtype=np.float64),
            rooting_depth=rooting_depth_m,
            mad_factor=mad_factor,
        ).astype(np.float64)
        valid = np.isfinite(pr_mm) & np.isfinite(et_mm) & np.isfinite(awc_vol_frac)
        return np.where(valid, out, np.nan)
    storage_mm = np.asarray(awc_vol_frac, dtype=np.float64) * mad_factor * rooting_depth_m * 1000.0
    return peff_usda_scs_tr21(pr_mm, et_mm, storage_mm=storage_mm)


# ---------------------------------------------------------------------------
# Net irrigation requirement and area-weighted aggregation
# ---------------------------------------------------------------------------

def net_iwr_mm(eta_mm: np.ndarray, peff_mm: np.ndarray) -> np.ndarray:
    """Monthly net irrigation water requirement: max(0, ETa - Peff)."""
    eta = np.asarray(eta_mm, dtype=np.float64)
    pe = np.asarray(peff_mm, dtype=np.float64)
    return np.where(np.isfinite(eta) & np.isfinite(pe), np.maximum(0.0, eta - pe), np.nan)


def area_weighted_mean(values: np.ndarray, area_weights: np.ndarray) -> float:
    """Compute area-weighted mean over finite cells with positive weight."""
    v = np.asarray(values, dtype=np.float64)
    w = np.asarray(area_weights, dtype=np.float64)
    valid = np.isfinite(v) & np.isfinite(w) & (w > 0.0)
    if not np.any(valid):
        return float("nan")
    return float(np.sum(v[valid] * w[valid]) / np.sum(w[valid]))


# ---------------------------------------------------------------------------
# Validation metrics, trend tests, and ANOVA uncertainty partitioning
# ---------------------------------------------------------------------------

def validation_metrics(obs: np.ndarray, pred: np.ndarray) -> Dict[str, float]:
    """Compute R2, RMSD, MAD, Bias, Relative Bias (%), and NSE."""
    y = np.asarray(obs, dtype=np.float64)
    yhat = np.asarray(pred, dtype=np.float64)
    mask = np.isfinite(y) & np.isfinite(yhat)
    y, yhat = y[mask], yhat[mask]
    diff = yhat - y
    r = float(np.corrcoef(y, yhat)[0, 1]) if len(y) > 1 else float("nan")
    r2 = r * r
    rmsd = float(np.sqrt(np.mean(diff ** 2)))
    mad = float(np.mean(np.abs(diff)))
    bias = float(np.mean(diff))
    rel_bias = float(100.0 * bias / np.mean(y)) if np.mean(y) != 0 else float("nan")
    denom = float(np.sum((y - np.mean(y)) ** 2))
    nse = float(1.0 - np.sum(diff ** 2) / denom) if denom > 0 else float("nan")
    return {
        "n": int(len(y)),
        "R2": r2,
        "RMSD": rmsd,
        "MAD": mad,
        "Bias": bias,
        "Relative_bias_pct": rel_bias,
        "NSE": nse,
    }


def mann_kendall_sen(years: np.ndarray, values: np.ndarray) -> Dict[str, float]:
    """Two-sided Mann-Kendall trend test and Theil-Sen slope."""
    x = np.asarray(years, dtype=np.float64)
    y = np.asarray(values, dtype=np.float64)
    mask = np.isfinite(x) & np.isfinite(y)
    x, y = x[mask], y[mask]
    order = np.argsort(x)
    x, y = x[order], y[order]
    n = len(y)
    if n < 4:
        return {"n": n, "tau": float("nan"), "S": float("nan"), "Z": float("nan"),
                "p_value": float("nan"), "sen_slope": float("nan")}
    # Exact Kendall S and variance with tie correction
    s = 0
    for i in range(n - 1):
        s += int(np.sum(np.sign(y[i + 1:] - y[i])))
    _, counts = np.unique(y, return_counts=True)
    tie_term = np.sum(counts * (counts - 1) * (2 * counts + 5))
    var_s = (n * (n - 1) * (2 * n + 5) - tie_term) / 18.0
    if s > 0:
        z = (s - 1.0) / np.sqrt(var_s)
    elif s < 0:
        z = (s + 1.0) / np.sqrt(var_s)
    else:
        z = 0.0
    p_val = float(2.0 * stats.norm.sf(abs(z)))
    tau = float(s / (0.5 * n * (n - 1)))
    slope = float(stats.theilslopes(y, x).slope)
    return {
        "n": int(n),
        "tau": tau,
        "S": float(s),
        "Z": float(z),
        "p_value": p_val,
        "sen_slope": slope,
    }


def two_way_anova_uncertainty(
    df: pd.DataFrame,
    value_col: str = "mean_iwu_gl",
    gcm_col: str = "GCM",
    ssp_col: str = "SSP",
) -> Dict[str, float]:
    """Two-way factorial ANOVA (n=1 per GCM x SSP cell) with raw eta2, F, p,
    and df-adjusted unbiased variance-component shares (Bosshard et al., 2013).
    """
    pivot = df.pivot(index=gcm_col, columns=ssp_col, values=value_col)
    if pivot.isna().any().any():
        raise ValueError("Balanced GCM x SSP design required for two-way ANOVA.")
    y = pivot.to_numpy(dtype=np.float64)
    a, b = y.shape  # a = n_GCM (8), b = n_SSP (4)
    grand = float(np.mean(y))
    row_means = np.mean(y, axis=1, keepdims=True)
    col_means = np.mean(y, axis=0, keepdims=True)

    ss_total = float(np.sum((y - grand) ** 2))
    ss_gcm = float(b * np.sum((row_means - grand) ** 2))
    ss_ssp = float(a * np.sum((col_means - grand) ** 2))
    ss_int = float(np.sum((y - row_means - col_means + grand) ** 2))

    df_gcm = a - 1
    df_ssp = b - 1
    df_int = (a - 1) * (b - 1)
    df_total = a * b - 1

    ms_gcm = ss_gcm / df_gcm
    ms_ssp = ss_ssp / df_ssp
    ms_int = ss_int / df_int

    f_gcm = ms_gcm / ms_int if ms_int > 0 else float("nan")
    f_ssp = ms_ssp / ms_int if ms_int > 0 else float("nan")
    p_gcm = float(stats.f.sf(f_gcm, df_gcm, df_int)) if np.isfinite(f_gcm) else float("nan")
    p_ssp = float(stats.f.sf(f_ssp, df_ssp, df_int)) if np.isfinite(f_ssp) else float("nan")

    # Unbiased random-effects / EMS variance components (clamped >= 0):
    # E[MS_int] = sigma_int^2
    # E[MS_gcm] = sigma_int^2 + b * sigma_gcm^2
    # E[MS_ssp] = sigma_int^2 + a * sigma_ssp^2
    var_int = max(0.0, ms_int)
    var_gcm = max(0.0, (ms_gcm - ms_int) / b)
    var_ssp = max(0.0, (ms_ssp - ms_int) / a)
    var_sum = var_gcm + var_ssp + var_int

    # Bosshard et al. (2013) balanced subsampling: average raw eta2 across all
    # C(a, b) subsets of size b GCMs (4 GCMs vs 4 SSPs, equal df=3 vs df=3).
    sub_eta_g, sub_eta_s, sub_eta_i = [], [], []
    if a > b:
        for idx in itertools.combinations(range(a), b):
            ys = y[list(idx), :]
            g = np.mean(ys)
            rm = np.mean(ys, axis=1, keepdims=True)
            cm = np.mean(ys, axis=0, keepdims=True)
            sst = float(np.sum((ys - g) ** 2))
            if sst <= 0:
                continue
            sub_eta_g.append(float(b * np.sum((rm - g) ** 2)) / sst)
            sub_eta_s.append(float(b * np.sum((cm - g) ** 2)) / sst)
            sub_eta_i.append(float(np.sum((ys - rm - cm + g) ** 2)) / sst)
    else:
        sub_eta_g = [ss_gcm / ss_total]
        sub_eta_s = [ss_ssp / ss_total]
        sub_eta_i = [ss_int / ss_total]

    return {
        "n_gcm": a,
        "n_ssp": b,
        "df_gcm": df_gcm,
        "df_ssp": df_ssp,
        "df_int": df_int,
        "df_total": df_total,
        "SS_total": ss_total,
        "SS_gcm": ss_gcm,
        "SS_ssp": ss_ssp,
        "SS_int": ss_int,
        "MS_gcm": ms_gcm,
        "MS_ssp": ms_ssp,
        "MS_int": ms_int,
        "F_gcm": f_gcm,
        "p_gcm": p_gcm,
        "F_ssp": f_ssp,
        "p_ssp": p_ssp,
        "eta2_gcm_pct": 100.0 * ss_gcm / ss_total if ss_total > 0 else float("nan"),
        "eta2_ssp_pct": 100.0 * ss_ssp / ss_total if ss_total > 0 else float("nan"),
        "eta2_int_pct": 100.0 * ss_int / ss_total if ss_total > 0 else float("nan"),
        "unbiased_var_gcm_pct": 100.0 * var_gcm / var_sum if var_sum > 0 else float("nan"),
        "unbiased_var_ssp_pct": 100.0 * var_ssp / var_sum if var_sum > 0 else float("nan"),
        "unbiased_var_int_pct": 100.0 * var_int / var_sum if var_sum > 0 else float("nan"),
        "bosshard4_gcm_pct": 100.0 * float(np.mean(sub_eta_g)),
        "bosshard4_ssp_pct": 100.0 * float(np.mean(sub_eta_s)),
        "bosshard4_int_pct": 100.0 * float(np.mean(sub_eta_i)),
    }


def annual_three_component_anova(
    df: pd.DataFrame,
    value_col: str = "Seasonal IWU GL",
    gcm_col: str = "GCM",
    ssp_col: str = "SSP",
    year_col: str = "Season Ending Year",
) -> Dict[str, float]:
    """Decompose annual seasonal IWU within a multi-year period into GCM, SSP,
    GCM x SSP interaction, and within-cell interannual (internal) variability.
    """
    grouped = df.groupby([gcm_col, ssp_col])[value_col]
    cell_means = grouped.mean().unstack(ssp_col)
    cell_counts = grouped.count().unstack(ssp_col)
    if cell_means.isna().any().any():
        raise ValueError("Missing GCM x SSP cells in annual decomposition.")
    n_years = int(cell_counts.iloc[0, 0])
    if not (cell_counts == n_years).all().all():
        raise ValueError("Unbalanced season counts across GCM x SSP cells.")

    y_all = df[value_col].to_numpy(dtype=np.float64)
    grand = float(np.mean(y_all))
    a, b = cell_means.shape
    cm = cell_means.to_numpy(dtype=np.float64)
    row_m = np.mean(cm, axis=1, keepdims=True)
    col_m = np.mean(cm, axis=0, keepdims=True)

    ss_total = float(np.sum((y_all - grand) ** 2))
    ss_gcm = float(n_years * b * np.sum((row_m - grand) ** 2))
    ss_ssp = float(n_years * a * np.sum((col_m - grand) ** 2))
    ss_int = float(n_years * np.sum((cm - row_m - col_m + grand) ** 2))
    # Within-cell sum of squares = interannual / internal variability
    cell_mean_map = df.groupby([gcm_col, ssp_col])[value_col].transform("mean").to_numpy(dtype=np.float64)
    ss_internal = float(np.sum((y_all - cell_mean_map) ** 2))

    df_gcm = a - 1
    df_ssp = b - 1
    df_int = (a - 1) * (b - 1)
    df_internal = a * b * (n_years - 1)
    ms_gcm = ss_gcm / df_gcm
    ms_ssp = ss_ssp / df_ssp
    ms_int = ss_int / df_int
    ms_internal = ss_internal / df_internal

    return {
        "n_years": n_years,
        "df_gcm": df_gcm,
        "df_ssp": df_ssp,
        "df_int": df_int,
        "df_internal": df_internal,
        "SS_total": ss_total,
        "SS_gcm": ss_gcm,
        "SS_ssp": ss_ssp,
        "SS_int": ss_int,
        "SS_internal": ss_internal,
        "F_gcm_vs_int": ms_gcm / ms_int if ms_int > 0 else float("nan"),
        "F_ssp_vs_int": ms_ssp / ms_int if ms_int > 0 else float("nan"),
        "F_int_vs_internal": ms_int / ms_internal if ms_internal > 0 else float("nan"),
        "p_int_vs_internal": float(stats.f.sf(ms_int / ms_internal, df_int, df_internal))
        if ms_internal > 0 else float("nan"),
        "share_gcm_pct": 100.0 * ss_gcm / ss_total,
        "share_ssp_pct": 100.0 * ss_ssp / ss_total,
        "share_int_pct": 100.0 * ss_int / ss_total,
        "share_internal_pct": 100.0 * ss_internal / ss_total,
    }


def phenology_adjustment_factor(
    period_weights: np.ndarray,
    baseline_weights: np.ndarray,
    class_depths_mm: np.ndarray,
) -> Tuple[float, float, float]:
    """Compute multiplicative phenology factor Fp = sum(w_c,p * d_c) / sum(w_c,base * d_c)."""
    wp = np.asarray(period_weights, dtype=np.float64)
    wb = np.asarray(baseline_weights, dtype=np.float64)
    dc = np.asarray(class_depths_mm, dtype=np.float64)
    iwu_p = float(np.sum(wp * dc))
    iwu_b = float(np.sum(wb * dc))
    return iwu_p / iwu_b, iwu_p, iwu_b
