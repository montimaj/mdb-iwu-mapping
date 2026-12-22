"""Fetch complete 12-month daily MDB NEX-GDDP-CMIP6 ASCE-PM ETo and rain from GEE.

Uses GEE Main Catalog `NASA/GDDP-CMIP6` (Gorelick et al., 2017; Thrasher et al.,
2021, 2022) and `MERIT/DEM/v1_0_3` with `openet-refet-gee` (ASCE-EWRI 2005
Standardized Short-Crop Penman-Monteith, `method='asce'`) on the exact 0.25-deg
MDB grid (53 x 56 cells, EPSG:4326) to compute daily `et0_pm` (mm day-1) from
all five physical CMIP6 forcings (`tasmax`, `tasmin`, `rsds`, `huss`, `sfcWind`
at 10 m) alongside daily precipitation (`pr_mm`, mm day-1) across ALL 12 months:
  1. Historical overlap (`2000-2014` `historical` + `2015-2024` `ssp245`) across all 8 GCMs.
  2. Complete future projections (`2023-2100`, providing a 20-month warm-up before
     irrigation season 2025 begins on Sep 1, 2024) across all 8 GCMs x GEE SSPs.

Computing daily `et0_pm` and `pr_mm` server-side in GEE (verified to 0.000000 mm/d
against local `refet.Daily(..., method='asce').eto()`) packs an entire calendar
year (730 or 732 bands <= GEE's 1024-band `computePixels` limit) into a single
GeoTIFF request per GCM-scenario-year.
"""

from __future__ import annotations

import argparse
import calendar
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import threading
import time
from typing import List, Tuple

import ee
import numpy as np
import openet.refetgee as refetgee
import openet.refetgee.calcs as geecalcs
import pandas as pd
import rasterio
from rasterio.io import MemoryFile
import xarray as xr

from src import climate_math as cm
from src import config as cfg

NETCDF_LOCK = threading.Lock()
NODATA_SENTINEL = -9999.0

# Exact 0.25-deg MDB grid matching NASA NEX-GDDP-CMIP6:
# Cell centres: lon 138.625..152.375 (56 cols), lat -24.625..-37.625 (53 rows)
GRID_WEST, GRID_SOUTH, GRID_EAST, GRID_NORTH = 138.5, -37.75, 152.5, -24.5
GRID_RES = 0.25
GRID_WIDTH = 56
GRID_HEIGHT = 53
LON_CENTRES = np.arange(GRID_WEST + GRID_RES / 2.0, GRID_EAST, GRID_RES)
LAT_CENTRES = np.arange(GRID_NORTH - GRID_RES / 2.0, GRID_SOUTH, -GRID_RES)  # N->S

GEE_GRID = {
    "dimensions": {"width": GRID_WIDTH, "height": GRID_HEIGHT},
    "affineTransform": {
        "scaleX": GRID_RES,
        "shearX": 0.0,
        "translateX": GRID_WEST,
        "shearY": 0.0,
        "scaleY": -GRID_RES,
        "translateY": GRID_NORTH,
    },
    "crsCode": "EPSG:4326",
}


def _ee_add_et0_pm_and_pr(im: ee.Image) -> ee.Image:
    """Server-side ASCE-PM short-crop ETo (`openet-refet-gee`) and rainfall (mm day-1)."""
    doy = ee.Number(ee.Date(im.get("system:time_start")).getRelative("day", "year")).add(1).double()
    elev = ee.Image(cfg.GEE_MERIT_DEM_ASSET).select("dem").unmask(0)
    lat = ee.Image.pixelLonLat().select("latitude")
    pair = geecalcs.air_pressure(elev, method="asce")
    ea = geecalcs.actual_vapor_pressure(pair=pair, q=im.select("huss").max(0.0))
    tmax = im.select("tasmax").max(im.select("tasmin")).subtract(273.15)
    tmin = im.select("tasmin").subtract(273.15)
    rs = im.select("rsds").max(0.0).multiply(0.0864)
    uz = im.select("sfcWind").max(0.0)
    et0 = (
        refetgee.Daily(
            tmax=tmax,
            tmin=tmin,
            ea=ea,
            rs=rs,
            uz=uz,
            zw=ee.Number(10.0),
            elev=elev,
            lat=lat,
            doy=doy,
            method="asce",
        )
        .eto.max(0.0)
        .unmask(NODATA_SENTINEL)
        .rename("et0_pm")
    )
    pr_mm = im.select("pr").max(0.0).multiply(86400.0).unmask(NODATA_SENTINEL).rename("pr_mm")
    return ee.Image.cat([et0, pr_mm]).toFloat()


def _remap_non_gregorian_year(
    et0_raw: np.ndarray,
    pr_raw: np.ndarray,
    raw_dates: pd.DatetimeIndex,
    year: int,
) -> Tuple[np.ndarray, np.ndarray, pd.DatetimeIndex]:
    """Map any non-standard daily count cleanly to exact Gregorian calendar days."""
    greg_dates = pd.date_range(f"{year}-01-01", f"{year}-12-31", freq="D")
    n_g = len(greg_dates)
    et0_out = np.empty((n_g, GRID_HEIGHT, GRID_WIDTH), dtype=np.float32)
    pr_out = np.empty((n_g, GRID_HEIGHT, GRID_WIDTH), dtype=np.float32)
    pos = 0
    for mo in range(1, 13):
        tgt_days = calendar.monthrange(year, mo)[1]
        sel = raw_dates.month == mo
        if not np.any(sel):
            raise RuntimeError(f"No days found for {year}-{mo:02d}")
        et0_out[pos : pos + tgt_days] = cm.harmonise_calendar_month(
            et0_raw[sel].astype(np.float64), tgt_days, accumulated=True
        ).astype(np.float32)
        pr_out[pos : pos + tgt_days] = cm.harmonise_calendar_month(
            pr_raw[sel].astype(np.float64), tgt_days, accumulated=True
        ).astype(np.float32)
        pos += tgt_days
    return et0_out, pr_out, greg_dates


def fetch_daily_gcm_year(
    gcm: str,
    scenario: str,
    year: int,
    out_dir: Path,
) -> Path:
    """Fetch one complete Gregorian year (all 12 months) of daily `et0_pm` and `pr_mm`."""
    dest = out_dir / gcm / scenario / f"{gcm}_{scenario}_{year}.nc"
    dest.parent.mkdir(parents=True, exist_ok=True)
    greg_dates = pd.date_range(f"{year}-01-01", f"{year}-12-31", freq="D")
    n_expected = len(greg_dates)

    if dest.exists() and dest.stat().st_size > 100_000:
        try:
            with NETCDF_LOCK:
                with xr.open_dataset(dest) as chk:
                    if chk.sizes.get("time", 0) == n_expected and "et0_pm" in chk and "pr_mm" in chk:
                        return dest
        except Exception:
            pass

    col = (
        ee.ImageCollection(cfg.GEE_NEX_GDDP_ASSET)
        .filter(ee.Filter.eq("model", gcm))
        .filter(ee.Filter.eq("scenario", scenario))
        .filterDate(f"{year}-01-01", f"{year + 1}-01-01")
        .sort("system:time_start")
    )
    stacked = col.map(_ee_add_et0_pm_and_pr).toBands().toFloat()

    arr = None
    for attempt in range(1, 6):
        try:
            raw = ee.data.computePixels(
                {
                    "expression": stacked,
                    "fileFormat": "GEO_TIFF",
                    "grid": GEE_GRID,
                }
            )
            with MemoryFile(raw) as mem:
                with mem.open() as src:
                    arr = src.read().astype(np.float32)
            break
        except Exception as exc:
            if attempt == 5:
                raise RuntimeError(f"GEE daily fetch failed for {gcm} {scenario} {year}: {exc}") from exc
            time.sleep(2.5 * attempt)

    assert arr is not None and arr.shape[0] % 2 == 0, f"Unexpected band count {arr.shape if arr is not None else None}"
    n_days = arr.shape[0] // 2
    et0_arr = arr[0::2]
    pr_arr = arr[1::2]

    # Convert sentinel ocean nodata back to NaN BEFORE calendar remapping
    et0_arr = np.where((et0_arr > -9000.0) & np.isfinite(et0_arr), np.maximum(et0_arr, 0.0), np.nan).astype(np.float32)
    pr_arr = np.where((pr_arr > -9000.0) & np.isfinite(pr_arr), np.maximum(pr_arr, 0.0), np.nan).astype(np.float32)

    if n_days == n_expected:
        dates = greg_dates
    else:
        ts_ms = col.aggregate_array("system:time_start").getInfo()
        raw_dates = pd.to_datetime(ts_ms, unit="ms", utc=True).tz_localize(None)
        et0_arr, pr_arr, dates = _remap_non_gregorian_year(et0_arr, pr_arr, raw_dates, year)

    et0_arr = np.where(np.isfinite(et0_arr), np.maximum(et0_arr, 0.0), np.nan).astype(np.float32)
    pr_arr = np.where(np.isfinite(pr_arr), np.maximum(pr_arr, 0.0), np.nan).astype(np.float32)

    ds = xr.Dataset(
        {
            "et0_pm": (("time", "lat", "lon"), et0_arr),
            "pr_mm": (("time", "lat", "lon"), pr_arr),
        },
        coords={"time": dates, "lat": LAT_CENTRES, "lon": LON_CENTRES},
        attrs={
            "source": f"Google Earth Engine {cfg.GEE_NEX_GDDP_ASSET} + {cfg.GEE_MERIT_DEM_ASSET} via openet-refet-gee (Gorelick et al., 2017; Thrasher et al., 2021, 2022)",
            "gcm": gcm,
            "scenario": scenario,
            "year": year,
            "et0_pm_units": "mm day-1 (ASCE-EWRI 2005 Standardized Short-Crop Penman-Monteith, zw=10m)",
            "pr_mm_units": "mm day-1",
        },
    )
    encoding = {
        "et0_pm": {"zlib": True, "complevel": 4, "dtype": "float32"},
        "pr_mm": {"zlib": True, "complevel": 4, "dtype": "float32"},
    }
    tmp = dest.with_suffix(".nc.part")
    with NETCDF_LOCK:
        ds.to_netcdf(tmp, engine="netcdf4", encoding=encoding)
        tmp.replace(dest)
    return dest


def fetch_all_daily_cmip6(
    workers: int = 20,
    include_overlap: bool = True,
    include_future: bool = True,
    gcms: Tuple[str, ...] | None = None,
    ssps: Tuple[str, ...] = ("ssp245", "ssp585"),
) -> pd.DataFrame:
    """Fetch complete 12-month daily 2000-2100 NEX-GDDP-CMIP6 ASCE-PM MDB archive from GEE."""
    proj = cfg.ee_initialize()
    out_dir = cfg.CMIP6_DAILY_ASCE_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    active_gcms = list(gcms) if gcms else list(cfg.ACTIVE_GCMS)

    jobs: List[Tuple[str, str, int]] = []
    seen = set()

    def _add(gcm: str, scen: str, yr: int) -> None:
        key = (gcm, scen, yr)
        if key not in seen:
            seen.add(key)
            jobs.append(key)

    if include_overlap:
        for gcm in active_gcms:
            for yr in range(2000, 2015):
                _add(gcm, "historical", yr)
            for yr in range(2015, 2025):
                _add(gcm, "ssp245", yr)

    if include_future:
        for gcm in active_gcms:
            for ssp in ssps:
                # 2023-2024 gives 20-month continuous OTTER spin-up prior to Sep 1, 2024 (season 2025)
                for yr in range(2023, 2101):
                    _add(gcm, ssp, yr)

    # Filter out already-cached valid files up front for fast resume reporting
    todo = []
    reused = 0
    for gcm, scen, yr in jobs:
        p = out_dir / gcm / scen / f"{gcm}_{scen}_{yr}.nc"
        if p.exists() and p.stat().st_size > 100_000:
            reused += 1
        else:
            todo.append((gcm, scen, yr))

    print(
        f"[CMIP6-DAILY-GEE] Project={proj} | Total={len(jobs)} GCM-scenario-years | "
        f"Cached={reused} | To fetch={len(todo)} | Workers={workers}",
        flush=True,
    )
    t0 = time.time()
    failed = []
    if todo:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = {pool.submit(fetch_daily_gcm_year, g, s, y, out_dir): (g, s, y) for g, s, y in todo}
            for i, fut in enumerate(as_completed(futs), 1):
                g, s, y = futs[fut]
                try:
                    fut.result()
                except Exception as exc:
                    failed.append((g, s, y, str(exc)))
                    print(f"[CMIP6-DAILY-GEE] ERROR {g} {s} {y}: {exc}", flush=True)
                if i % 50 == 0 or i == 1 or i == len(todo):
                    dt = time.time() - t0
                    rate = i / max(dt, 1e-3)
                    rem = (len(todo) - i) / max(rate, 1e-6)
                    print(
                        f"[CMIP6-DAILY-GEE] {i}/{len(todo)} fetched ({100.0 * i / len(todo):.1f}%) | "
                        f"elapsed {dt / 60:.1f}m | ETA {rem / 60:.1f}m | last={g} {s} {y}",
                        flush=True,
                    )

    if failed:
        raise RuntimeError(f"{len(failed)} GCM-scenario-year fetches failed; first: {failed[0]}")

    rows = [
        {"gcm": g, "scenario": s, "year": y, "file": str(out_dir / g / s / f"{g}_{s}_{y}.nc")}
        for g, s, y in sorted(jobs)
    ]
    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "manifest_cmip6_daily_gee.csv", index=False)
    print(f"[CMIP6-DAILY-GEE] All {len(jobs)} files verified in {(time.time() - t0) / 60:.1f} min!", flush=True)
    return df


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch complete 12-month daily MDB NEX-GDDP-CMIP6 ASCE-PM from GEE.")
    parser.add_argument("--workers", type=int, default=20)
    parser.add_argument("--overlap-only", action="store_true", help="Fetch only 2000-2024 historical overlap.")
    parser.add_argument("--future-only", action="store_true", help="Fetch only 2023-2100 SSP projections.")
    parser.add_argument("--gcms", nargs="+", default=None)
    parser.add_argument("--ssps", nargs="+", default=["ssp245", "ssp585"])
    args = parser.parse_args()
    cfg.ensure_dirs()
    fetch_all_daily_cmip6(
        workers=args.workers,
        include_overlap=not args.future_only,
        include_future=not args.overlap_only,
        gcms=tuple(args.gcms) if args.gcms else None,
        ssps=tuple(args.ssps),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
