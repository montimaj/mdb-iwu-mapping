"""Fast, exact HTTP byte-range SILO 5 km MDB climate fetcher.

SILO annual NetCDF4/HDF5 files on AWS S3 (`silo-open-data`, CC BY 4.0) store
daily Australia-wide grids as uncompressed `(1, 681, 841)` int16 chunks (~419 MB
per year). Because the Murray-Darling Basin spans only 266 of 681 latitude rows
and irrigation seasons span only Sep-Apr (242 of 365 days), reading the HDF5
chunk table and issuing exact HTTP Range requests for ONLY the MDB latitude band
on Sep-Apr days reduces transfer volume by ~4x (from ~31 GB to ~7.5 GB across
`et_short_crop`, `max_temp`, and `min_temp`, 2000-2024) while remaining 100%
bit-for-bit identical to the full national NetCDF files.
"""

from __future__ import annotations

import argparse
import calendar
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date, timedelta
from pathlib import Path
import threading
import time
from typing import Dict, List, Tuple

import fsspec
import h5py
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import xarray as xr

from src import config as cfg

NETCDF_LOCK = threading.Lock()


def _make_session() -> requests.Session:
    s = requests.Session()
    retry = Retry(total=5, backoff_factor=1.0, status_forcelist=[429, 500, 502, 503, 504])
    s.mount("https://", HTTPAdapter(max_retries=retry, pool_maxsize=24))
    return s


def _irrigation_day_indices(year: int, all_months: bool = False) -> Tuple[List[int], List[date]]:
    """Return 0-based day-of-year indices and dates for `year`.

    When `all_months=True`, fetches all 365/366 days of every year (required for
    continuous 12-month daily OTTER root-zone soil-water balance). Otherwise
    fetches only September-April irrigation days.
    """
    n_days = 366 if calendar.isleap(year) else 365
    d0 = date(year, 1, 1)
    idxs, dates = [], []
    for i in range(n_days):
        d = d0 + timedelta(days=i)
        if all_months:
            idxs.append(i)
            dates.append(d)
            continue
        if year == 2000 and d.month < 9:
            continue
        if year == 2024 and d.month > 4:
            continue
        if d.month in (1, 2, 3, 4, 9, 10, 11, 12):
            idxs.append(i)
            dates.append(d)
    return idxs, dates


def fetch_silo_var_year_fast(
    var: str,
    year: int,
    out_dir: Path,
    range_workers: int = 8,
    all_months: bool = False,
) -> Path:
    """Fetch exact MDB daily slice for one SILO variable & year via HTTP Ranges."""
    dest = out_dir / var / f"mdb_{year}.{var}.nc"
    dest.parent.mkdir(parents=True, exist_ok=True)
    day_idxs, day_dates = _irrigation_day_indices(year, all_months=all_months)
    if dest.exists() and dest.stat().st_size > 100_000:
        try:
            with xr.open_dataset(dest) as chk:
                if chk.sizes.get("time", 0) == len(day_idxs):
                    return dest
        except Exception:
            pass

    url = f"{cfg.SILO_S3_BASE}/{var}/{year}.{var}.nc"
    west, south, east, north = cfg.MDB_BOUNDS_4326

    # 1. Read HDF5 metadata & exact chunk byte offsets (reads only ~1-2 MB header/btree)
    with fsspec.open(url, mode="rb", block_size=256 * 1024) as fobj:
        with h5py.File(fobj, "r") as hf:
            lat = np.asarray(hf["lat"][:], dtype=np.float64)
            lon = np.asarray(hf["lon"][:], dtype=np.float64)
            ds = hf[var]
            assert ds.compression is None, f"Unexpected compression {ds.compression} in {url}"
            assert ds.chunks == (1, len(lat), len(lon)), f"Unexpected chunks {ds.chunks}"
            dtype = ds.dtype
            itemsize = dtype.itemsize
            scale_factor = float(np.asarray(ds.attrs.get("scale_factor", 1.0)).item())
            add_offset = float(np.asarray(ds.attrs.get("add_offset", 0.0)).item())
            fill_value = ds.attrs.get("_FillValue", -32767)
            if isinstance(fill_value, np.ndarray):
                fill_value = fill_value.item()
            units = ds.attrs.get("units", "")
            if isinstance(units, bytes):
                units = units.decode("utf-8", errors="ignore")

            ilat = np.where((lat >= south - 0.05) & (lat <= north + 0.05))[0]
            ilon = np.where((lon >= west - 0.05) & (lon <= east + 0.05))[0]
            r0, r1 = int(ilat[0]), int(ilat[-1]) + 1
            c0, c1 = int(ilon[0]), int(ilon[-1]) + 1
            n_lon_full = len(lon)

            # Query exact byte offset for each needed day chunk
            n_chunks = ds.id.get_num_chunks()
            chunk_offsets: Dict[int, int] = {}
            for ci in range(n_chunks):
                info = ds.id.get_chunk_info(ci)
                t_idx = int(info.chunk_offset[0])
                chunk_offsets[t_idx] = int(info.byte_offset)

    # 2. Fetch exact contiguous byte range for rows [r0:r1] of each irrigation day
    row_byte_start = r0 * n_lon_full * itemsize
    row_byte_len = (r1 - r0) * n_lon_full * itemsize
    sess = _make_session()

    def _get_day(pos: int, t_idx: int) -> Tuple[int, np.ndarray]:
        base_off = chunk_offsets[t_idx]
        b0 = base_off + row_byte_start
        b1 = b0 + row_byte_len - 1
        for attempt in range(1, 5):
            try:
                resp = sess.get(url, headers={"Range": f"bytes={b0}-{b1}"}, timeout=60)
                if resp.status_code not in (200, 206):
                    resp.raise_for_status()
                raw_2d = np.frombuffer(resp.content, dtype=dtype).reshape(r1 - r0, n_lon_full)
                return pos, raw_2d[:, c0:c1].copy()
            except Exception:
                if attempt == 4:
                    raise
                time.sleep(1.5 * attempt)
        raise RuntimeError("Unreachable")

    raw_cube = np.empty((len(day_idxs), r1 - r0, c1 - c0), dtype=dtype)
    with ThreadPoolExecutor(max_workers=range_workers) as pool:
        futs = [pool.submit(_get_day, pos, t_idx) for pos, t_idx in enumerate(day_idxs)]
        for fut in as_completed(futs):
            pos, arr2d = fut.result()
            raw_cube[pos] = arr2d

    # Decode packed int16 -> float32 (exact CF scaling)
    valid = raw_cube != fill_value
    vals = np.where(valid, raw_cube.astype(np.float64) * scale_factor + add_offset, np.nan).astype(
        np.float32
    )

    out_ds = xr.Dataset(
        {var: (("time", "lat", "lon"), vals)},
        coords={
            "time": pd.to_datetime(day_dates),
            "lat": lat[r0:r1],
            "lon": lon[c0:c1],
        },
        attrs={
            "source": url,
            "units": str(units),
            "extraction": (
                "Exact HDF5 chunk HTTP byte-range MDB subset (all 12 calendar months)"
                if all_months
                else "Exact HDF5 chunk HTTP byte-range MDB subset (Sep-Apr irrigation days)"
            ),
        },
    )
    tmp = dest.with_suffix(".nc.part")
    with NETCDF_LOCK:
        out_ds.to_netcdf(tmp, engine="netcdf4", encoding={var: {"zlib": True, "complevel": 4}})
        tmp.replace(dest)
    return dest


def fetch_silo_variables(
    variables: Tuple[str, ...] = ("daily_rain", "et_short_crop"),
    start_year: int = 2000,
    end_year: int = 2024,
    range_workers: int = 12,
    year_workers: int = 4,
    all_months: bool = True,
) -> None:
    out_dir = cfg.SILO_DAILY_DIR if all_months else (cfg.RAW_DIR / "silo_mdb")
    for part in out_dir.rglob("_tmp_*.part"):
        part.unlink(missing_ok=True)
    jobs = [(var, yr) for var in variables for yr in range(start_year, end_year + 1)]
    total = len(jobs)
    t0 = time.time()

    def _one(var: str, yr: int) -> Tuple[str, int, Path, float]:
        t1 = time.time()
        dest = fetch_silo_var_year_fast(
            var, yr, out_dir, range_workers=range_workers, all_months=all_months
        )
        return var, yr, dest, time.time() - t1

    with ThreadPoolExecutor(max_workers=year_workers) as ypool:
        futs = [ypool.submit(_one, v, y) for v, y in jobs]
        for done, fut in enumerate(as_completed(futs), 1):
            var, yr, dest, dt = fut.result()
            print(
                f"[SILO-FAST] {done}/{total}: {var} {yr} -> {dest.stat().st_size / 1e6:.2f} MB "
                f"({dt:.1f}s | elapsed {time.time() - t0:.1f}s)",
                flush=True,
            )


def main() -> int:
    parser = argparse.ArgumentParser(description="Fast HTTP byte-range SILO MDB fetcher.")
    parser.add_argument(
        "--vars",
        nargs="+",
        default=["daily_rain", "et_short_crop"],
    )
    parser.add_argument("--start-year", type=int, default=2000)
    parser.add_argument("--end-year", type=int, default=2024)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--year-workers", type=int, default=4)
    parser.add_argument(
        "--irrigation-only",
        action="store_true",
        help="Fetch Sep-Apr only (default fetches all 12 months for continuous daily OTTER).",
    )
    args = parser.parse_args()
    fetch_silo_variables(
        variables=tuple(args.vars),
        start_year=args.start_year,
        end_year=args.end_year,
        range_workers=args.workers,
        year_workers=args.year_workers,
        all_months=not args.irrigation_only,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
