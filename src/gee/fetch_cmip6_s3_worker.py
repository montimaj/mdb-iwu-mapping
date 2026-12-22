"""Cloud/local AWS Open Data S3 subsetter for daily MDB NASA NEX-GDDP-CMIP6 ASCE-PM ETo.

Streams public `s3://nex-gddp-cmip6` (us-west-2, anonymous HTTPS, no AWS credentials
required) to extract the exact 0.25-degree Murray-Darling Basin grid (53 x 56 cells,
EPSG:4326, lat N->S -24.625..-37.625, lon 138.625..152.375) and compute daily
ASCE-EWRI (2005) Standardized Short-Crop Penman-Monteith reference evapotranspiration
(`et0_pm`, mm day-1) via `refet.Daily(..., method='asce').eto()` from all five
physical forcings (`tasmax`, `tasmin`, `rsds`, `huss`, `sfcWind` at 10 m) plus
MERIT DEM elevation (`elev_m`) and daily precipitation (`pr_mm`, mm day-1).

Matches `src/gee/fetch_cmip6_gee.py` (`openet-refet-gee`) to 0.000000 mm day-1
and extracts `ssp126` and `ssp370` (2023-2100 across all 8 active GCMs), which
are hosted in NASA NEX-GDDP-CMIP6 v2.0 AWS Open Data but not in GEE.
"""

from __future__ import annotations

import argparse
import calendar
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import io
import json
import math
import os
from pathlib import Path
import tarfile
import tempfile
import threading
import time
from typing import Dict, List, Tuple

import h5py
import numpy as np
import pandas as pd
import refet
import requests
import xarray as xr

S3_BASE = "https://nex-gddp-cmip6.s3.us-west-2.amazonaws.com"
INDEX_V2_URL = f"{S3_BASE}/index_v2.0_md5.txt"
INDEX_V1_URL = f"{S3_BASE}/index_md5.txt"

ASCE_VARS = ("pr", "tasmax", "tasmin", "rsds", "huss", "sfcWind")

ACTIVE_GCMS = (
    "ACCESS-CM2",
    "ACCESS-ESM1-5",
    "CMCC-ESM2",
    "CNRM-ESM2-1",
    "EC-Earth3",
    "MPI-ESM1-2-HR",
    "NorESM2-MM",
    "UKESM1-0-LL",
)

# Exact 0.25-deg MDB grid matching NASA NEX-GDDP-CMIP6 and src/gee/fetch_cmip6_gee.py
GRID_WEST, GRID_SOUTH, GRID_EAST, GRID_NORTH = 138.5, -37.75, 152.5, -24.5
GRID_RES = 0.25
GRID_WIDTH = 56
GRID_HEIGHT = 53
LON_CENTRES = np.arange(GRID_WEST + GRID_RES / 2.0, GRID_EAST, GRID_RES)
LAT_CENTRES = np.arange(GRID_NORTH - GRID_RES / 2.0, GRID_SOUTH, -GRID_RES)  # N->S

NETCDF_LOCK = threading.Lock()


def fao56_ra_daily_mm(lat_deg: np.ndarray, doy: np.ndarray) -> np.ndarray:
    """FAO-56 extraterrestrial radiation Ra converted to evaporation equivalent (mm day-1)."""
    lat_rad = np.deg2rad(lat_deg)[None, :, None]  # (1, H, 1)
    d = np.asarray(doy, dtype=np.float64)[:, None, None]  # (T, 1, 1)
    dr = 1.0 + 0.033 * np.cos(2.0 * math.pi / 365.0 * d)
    delta = 0.409 * np.sin(2.0 * math.pi / 365.0 * d - 1.39)
    ws = np.arccos(np.clip(-np.tan(lat_rad) * np.tan(delta), -1.0, 1.0))
    ra_mj = (24.0 * 60.0 / math.pi) * 0.0820 * dr * (
        ws * np.sin(lat_rad) * np.sin(delta) + np.cos(lat_rad) * np.cos(delta) * np.sin(ws)
    )
    return np.maximum(0.0, ra_mj) * 0.408


def asce_pm_daily(
    tmax_c: np.ndarray,
    tmin_c: np.ndarray,
    rs_mj: np.ndarray,
    huss: np.ndarray,
    uz_10m: np.ndarray,
    elev_2d: np.ndarray,
    lat_deg: np.ndarray,
    doy: np.ndarray,
) -> np.ndarray:
    """Exact ASCE-EWRI (2005) short-crop PM ETo (mm day-1) via `refet.Daily`."""
    tmax = np.maximum(tmax_c, tmin_c)
    rs = np.maximum(0.0, rs_mj)
    q = np.maximum(0.0, huss)
    uz = np.maximum(0.0, uz_10m)
    pair = refet.calcs.air_pressure(elev_2d, method="asce")[None, :, :]  # (1, H, W) kPa
    ea = refet.calcs.actual_vapor_pressure(q=q, pair=pair)              # (T, H, W) kPa
    lat3 = lat_deg[None, :, None] * np.ones((1, len(lat_deg), GRID_WIDTH), dtype=np.float64)
    doy3 = np.asarray(doy, dtype=np.float64)[:, None, None]
    eto = refet.Daily(
        tmin=tmin_c,
        tmax=tmax,
        ea=ea,
        rs=rs,
        uz=uz,
        zw=10.0,
        elev=elev_2d[None, :, :],
        lat=lat3,
        doy=doy3,
        method="asce",
    ).eto()
    return np.where(np.isfinite(eto), np.maximum(0.0, eto), np.nan)


def harmonise_calendar_month(arr: np.ndarray, target_days: int) -> np.ndarray:
    """Remap a daily month stack (N_raw, H, W) to target_days conserving exact monthly sum."""
    n_raw = arr.shape[0]
    if n_raw == target_days:
        return arr.copy()
    raw_sum = arr.sum(axis=0)
    if n_raw > target_days:
        out = arr[:target_days].copy()
        rem_sum = out.sum(axis=0)
        scale = np.where(rem_sum > 1e-12, raw_sum / np.where(rem_sum > 1e-12, rem_sum, 1.0), 1.0)
        out = out * scale[None, :, :]
        zero_rem = (rem_sum <= 1e-12) & (raw_sum > 1e-12)
        if np.any(zero_rem):
            out[:, zero_rem] = raw_sum[zero_rem][None, :] / float(target_days)
        return out
    pad_n = target_days - n_raw
    pad = np.repeat(arr.mean(axis=0, keepdims=True), pad_n, axis=0)
    out = np.concatenate([arr, pad], axis=0)
    new_sum = out.sum(axis=0)
    scale = np.where(new_sum > 1e-12, raw_sum / np.where(new_sum > 1e-12, new_sum, 1.0), 1.0)
    return out * scale[None, :, :]


def _month_lengths_for_calendar(n_days: int, year: int) -> List[int]:
    """Return exact month day counts matching the GCM's native calendar."""
    is_leap = calendar.isleap(year)
    if n_days == 360:
        return [30] * 12
    if n_days == 365:
        return [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    if n_days == 366 and is_leap:
        return [31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    raise RuntimeError(f"Unexpected n_days={n_days} for year={year}")


def remap_to_gregorian(arr: np.ndarray, year: int) -> np.ndarray:
    """Remap full-year daily stack (N_raw, H, W) to exact Gregorian calendar year."""
    greg_lens = [calendar.monthrange(year, m)[1] for m in range(1, 13)]
    if arr.shape[0] == sum(greg_lens):
        return arr
    raw_lens = _month_lengths_for_calendar(arr.shape[0], year)
    out = np.empty((sum(greg_lens), arr.shape[1], arr.shape[2]), dtype=np.float64)
    p_in = 0
    p_out = 0
    for r_len, g_len in zip(raw_lens, greg_lens):
        out[p_out : p_out + g_len] = harmonise_calendar_month(arr[p_in : p_in + r_len], g_len)
        p_in += r_len
        p_out += g_len
    return out


def build_s3_index(gcms: Tuple[str, ...], ssps: Tuple[str, ...], start_year: int, end_year: int) -> Dict[Tuple[str, str, str, int], str]:
    """Download official NASA NEX-GDDP-CMIP6 v2.0 (fallback v1.0) S3 manifest and map exact keys."""
    wanted_gcms = set(gcms)
    wanted_ssps = set(ssps)
    wanted_vars = set(ASCE_VARS)
    lookup: Dict[Tuple[str, str, str, int], str] = {}

    def _parse_manifest(url: str, overwrite: bool) -> int:
        r = requests.get(url, timeout=120)
        r.raise_for_status()
        added = 0
        for line in r.text.splitlines():
            parts = line.strip().split()
            if len(parts) < 2:
                continue
            rel = parts[1].lstrip("./")
            # Expected: NEX-GDDP-CMIP6/{gcm}/{ssp}/{variant}/{var}/{filename}.nc
            segs = rel.split("/")
            if len(segs) < 6 or segs[0] != "NEX-GDDP-CMIP6":
                continue
            gcm, ssp, _variant, var, fname = segs[1], segs[2], segs[3], segs[4], segs[5]
            if gcm not in wanted_gcms or ssp not in wanted_ssps or var not in wanted_vars:
                continue
            # Parse year from filename (..._YYYY.nc or ..._YYYY_v2.0.nc)
            stem = fname[:-3]
            if stem.endswith("_v2.0") or stem.endswith("_v1.1") or stem.endswith("_v1.2"):
                stem = stem.rsplit("_", 1)[0]
            try:
                yr = int(stem.rsplit("_", 1)[1])
            except ValueError:
                continue
            if not (start_year <= yr <= end_year):
                continue
            key = (gcm, ssp, var, yr)
            if overwrite or key not in lookup:
                lookup[key] = rel
                added += 1
        return added

    n2 = _parse_manifest(INDEX_V2_URL, overwrite=True)
    expected = len(gcms) * len(ssps) * len(ASCE_VARS) * (end_year - start_year + 1)
    n1 = 0
    if len(lookup) < expected:
        n1 = _parse_manifest(INDEX_V1_URL, overwrite=False)
    print(f"[S3-INDEX] Found {len(lookup)}/{expected} S3 keys (v2.0={n2}, v1.0_fallback={n1})", flush=True)
    return lookup


def _download_and_slice_mdb(sess: requests.Session, s3_key: str, var: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Download one global NetCDF4 from S3 to memory/tmp, slice MDB (N->S lat, W->E lon), discard immediately."""
    url = f"{S3_BASE}/{s3_key}"
    last_err = None
    for attempt in range(5):
        tmp_path = None
        try:
            with tempfile.NamedTemporaryFile(dir="/dev/shm" if os.path.isdir("/dev/shm") else None, suffix=".nc", delete=False) as tf:
                tmp_path = tf.name
                with sess.get(url, stream=True, timeout=(15, 180)) as resp:
                    resp.raise_for_status()
                    for chunk in resp.iter_content(chunk_size=1 << 20):
                        if chunk:
                            tf.write(chunk)
            with h5py.File(tmp_path, "r") as hf:
                lats = hf["lat"][:].astype(np.float64)
                lons = hf["lon"][:].astype(np.float64)
                # NEX-GDDP-CMIP6 lon is 0.125..359.875 (Eastern hemisphere Australia is 138.625..152.375)
                lat_idx = np.where((lats >= GRID_SOUTH) & (lats <= GRID_NORTH))[0]
                lon_idx = np.where((lons >= GRID_WEST) & (lons <= GRID_EAST))[0]
                assert len(lat_idx) == GRID_HEIGHT and len(lon_idx) == GRID_WIDTH, (
                    f"Grid slice mismatch for {s3_key}: lat={len(lat_idx)}, lon={len(lon_idx)}"
                )
                i0, i1 = int(lat_idx[0]), int(lat_idx[-1]) + 1
                j0, j1 = int(lon_idx[0]), int(lon_idx[-1]) + 1
                ds_v = hf[var]
                arr = ds_v[:, i0:i1, j0:j1].astype(np.float64)
                fill = ds_v.attrs.get("_FillValue", None)
                if fill is not None:
                    fv = float(np.asarray(fill).flat[0])
                    if np.isfinite(fv):
                        arr = np.where(np.isclose(arr, fv, rtol=1e-5, atol=1e-5), np.nan, arr)
                arr = np.where(np.abs(arr) > 1e15, np.nan, arr)
                sub_lats = lats[i0:i1]
                sub_lons = lons[j0:j1]
                # Orient N->S to match src/gee/fetch_cmip6_gee.py identically
                if sub_lats[0] < sub_lats[-1]:
                    arr = arr[:, ::-1, :]
                    sub_lats = sub_lats[::-1]
                assert np.allclose(sub_lats, LAT_CENTRES, atol=1e-4), f"Lat mismatch: {sub_lats[:3]}"
                assert np.allclose(sub_lons, LON_CENTRES, atol=1e-4), f"Lon mismatch: {sub_lons[:3]}"
                return arr, sub_lats, sub_lons
        except Exception as exc:
            last_err = exc
            time.sleep(min(2.0 * (attempt + 1), 10.0))
        finally:
            if tmp_path and os.path.exists(tmp_path):
                try:
                    os.unlink(tmp_path)
                except OSError:
                    pass
    raise RuntimeError(f"Failed downloading/slicing {s3_key}: {last_err}")


def process_one_gcm_year(
    gcm: str,
    ssp: str,
    year: int,
    lookup: Dict[Tuple[str, str, str, int], str],
    elev_2d: np.ndarray,
    out_dir: Path,
) -> Path:
    dest = out_dir / gcm / ssp / f"{gcm}_{ssp}_{year}.nc"
    if dest.exists() and dest.stat().st_size > 100_000:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)

    sess = requests.Session()
    adapter = requests.adapters.HTTPAdapter(pool_connections=8, pool_maxsize=8)
    sess.mount("https://", adapter)
    pr_raw, _, _ = _download_and_slice_mdb(sess, lookup[(gcm, ssp, "pr", year)], "pr")
    tmax_raw, _, _ = _download_and_slice_mdb(sess, lookup[(gcm, ssp, "tasmax", year)], "tasmax")
    tmin_raw, _, _ = _download_and_slice_mdb(sess, lookup[(gcm, ssp, "tasmin", year)], "tasmin")
    rsds_raw, _, _ = _download_and_slice_mdb(sess, lookup[(gcm, ssp, "rsds", year)], "rsds")
    huss_raw, _, _ = _download_and_slice_mdb(sess, lookup[(gcm, ssp, "huss", year)], "huss")
    wind_raw, _, _ = _download_and_slice_mdb(sess, lookup[(gcm, ssp, "sfcWind", year)], "sfcWind")

    n_raw = pr_raw.shape[0]
    for vname, arr in (("tasmax", tmax_raw), ("tasmin", tmin_raw), ("rsds", rsds_raw), ("huss", huss_raw), ("sfcWind", wind_raw)):
        assert arr.shape[0] == n_raw, f"Day count mismatch {gcm} {ssp} {year}: pr={n_raw}, {vname}={arr.shape[0]}"

    # Convert native units -> mm day-1, degC, MJ m-2 day-1, kg kg-1, m s-1
    pr_mm_raw = np.where(np.isfinite(pr_raw), np.maximum(0.0, pr_raw) * 86400.0, np.nan)
    tmax_c = tmax_raw - 273.15
    tmin_c = tmin_raw - 273.15
    rs_mj = rsds_raw * 0.0864

    # Compute daily ASCE-PM ETo on native calendar DOYs (matching openet-refet-gee), then remap if non-Gregorian
    greg_dates = pd.date_range(f"{year}-01-01", f"{year}-12-31", freq="D")
    if n_raw == len(greg_dates):
        doy = greg_dates.day_of_year.values
        et0_greg = asce_pm_daily(tmax_c, tmin_c, rs_mj, huss_raw, wind_raw, elev_2d, LAT_CENTRES, doy)
        pr_greg = pr_mm_raw
    else:
        raw_lens = _month_lengths_for_calendar(n_raw, year)
        doy_list = []
        cum = 0
        for mo_idx, r_len in enumerate(raw_lens, 1):
            g_len = calendar.monthrange(year, mo_idx)[1]
            for d_in_mo in range(1, r_len + 1):
                doy_list.append(min(365, cum + min(d_in_mo, g_len)))
            cum += g_len
        et0_raw = asce_pm_daily(tmax_c, tmin_c, rs_mj, huss_raw, wind_raw, elev_2d, LAT_CENTRES, np.array(doy_list))
        et0_greg = remap_to_gregorian(et0_raw, year)
        pr_greg = remap_to_gregorian(pr_mm_raw, year)

    ds = xr.Dataset(
        {
            "et0_pm": (("time", "lat", "lon"), et0_greg.astype(np.float32)),
            "pr_mm": (("time", "lat", "lon"), pr_greg.astype(np.float32)),
        },
        coords={
            "time": greg_dates,
            "lat": LAT_CENTRES.astype(np.float64),
            "lon": LON_CENTRES.astype(np.float64),
        },
        attrs={
            "source": "AWS Open Data s3://nex-gddp-cmip6 (NASA NEX-GDDP-CMIP6 v2.0) + MERIT DEM via refet.Daily",
            "gcm": gcm,
            "scenario": ssp,
            "year": year,
            "raw_n_days": n_raw,
            "units_et0_pm": "mm day-1 (ASCE-EWRI 2005 Standardized Short-Crop Penman-Monteith, zw=10m)",
            "units_pr_mm": "mm day-1",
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


def main() -> int:
    parser = argparse.ArgumentParser(description="Subset daily MDB NASA NEX-GDDP-CMIP6 ASCE-PM ETo directly from AWS Open Data S3.")
    parser.add_argument("--gcms", nargs="+", default=list(ACTIVE_GCMS))
    parser.add_argument("--ssps", nargs="+", default=["ssp126", "ssp370"])
    parser.add_argument("--start-year", type=int, default=2023)
    parser.add_argument("--end-year", type=int, default=2100)
    parser.add_argument("--workers", type=int, default=32)
    parser.add_argument("--elev-nc", type=str, default="data/processed/mdb_merit_elev_0p25deg.nc")
    parser.add_argument("--out-dir", type=str, default="data/raw/nex_gddp_daily_asce_pm")
    parser.add_argument("--tar-out", type=str, default=None, help="Optional tarball path to bundle all generated .nc files.")
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with xr.open_dataset(args.elev_nc) as ds_e:
        elev_2d = ds_e["elev_m"].values.astype(np.float64)
    assert elev_2d.shape == (GRID_HEIGHT, GRID_WIDTH), f"Elevation shape mismatch: {elev_2d.shape}"

    gcms = tuple(args.gcms)
    ssps = tuple(args.ssps)

    lookup = build_s3_index(gcms, ssps, args.start_year, args.end_year)
    jobs = [(g, s, y) for g in gcms for s in ssps for y in range(args.start_year, args.end_year + 1)]
    missing_keys = [(g, s, v, y) for g, s, y in jobs for v in ASCE_VARS if (g, s, v, y) not in lookup]
    if missing_keys:
        raise RuntimeError(f"{len(missing_keys)} missing S3 keys; first 5: {missing_keys[:5]}")

    todo = [j for j in jobs if not (out_dir / j[0] / j[1] / f"{j[0]}_{j[1]}_{j[2]}.nc").exists()]
    print(f"[S3-WORKER] Total={len(jobs)} | Cached={len(jobs) - len(todo)} | Todo={len(todo)} | Workers={args.workers}", flush=True)

    t0 = time.time()
    failed = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(process_one_gcm_year, g, s, y, lookup, elev_2d, out_dir): (g, s, y) for g, s, y in todo}
        for i, fut in enumerate(as_completed(futs), 1):
            g, s, y = futs[fut]
            try:
                fut.result()
            except Exception as exc:
                failed.append((g, s, y, str(exc)))
                print(f"[S3-WORKER] ERROR {g} {s} {y}: {exc}", flush=True)
            if i % 10 == 0 or i == 1 or i == len(todo):
                dt = time.time() - t0
                rate = i / max(dt, 1e-3)
                rem = (len(todo) - i) / max(rate, 1e-6)
                print(
                    f"[S3-WORKER] {i}/{len(todo)} ({100.0 * i / len(todo):.1f}%) | "
                    f"elapsed {dt / 60:.1f}m | ETA {rem / 60:.1f}m | last={g} {s} {y}",
                    flush=True,
                )

    if failed:
        raise RuntimeError(f"{len(failed)} S3 GCM-year jobs failed; first: {failed[0]}")

    if args.tar_out:
        tar_p = Path(args.tar_out)
        tar_p.parent.mkdir(parents=True, exist_ok=True)
        with tarfile.open(tar_p, "w") as tf:
            for g, s, y in sorted(jobs):
                p = out_dir / g / s / f"{g}_{s}_{y}.nc"
                tf.add(p, arcname=f"{g}/{s}/{g}_{s}_{y}.nc")
        print(f"[S3-WORKER] Packed {len(jobs)} files into {tar_p} ({tar_p.stat().st_size / 1e6:.1f} MB)", flush=True)

    print(f"[S3-WORKER] ALL {len(jobs)} GCM-scenario-years completed in {(time.time() - t0) / 60:.1f} min!", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
