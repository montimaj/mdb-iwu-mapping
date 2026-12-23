"""Reproducible, resumable data acquisition for the MDB IWU pipeline.

Fetches all required upstream datasets into gitignored `data/raw/` and writes
SHA256 provenance manifests:
  1. Beck et al. (2023) 1 km Koppen-Geiger maps (Figshare, CC BY 4.0)
  2. FAO HWSD v2 AWC via GEE Community Catalog (Roy et al., 2026)
  3. CSIRO Collection 73785 30 m annual irrigated area & IWU (2001-2024, CC BY 4.0)
  4. SILO 5 km climate (2000-2024 monthly_rain, et_short_crop, max_temp, min_temp; CC BY 4.0)
  5. NASA NEX-GDDP-CMIP6 historical overlap (2000-2014) + 2015-2100 (GEE + NASA S3/NCSS)
  6. CMRSET Landsat v2.2 30 m ETa via GEE Main Catalog (Gorelick et al., 2017)
"""

from __future__ import annotations

import argparse
import calendar
import hashlib
import io
import json
import os
import shutil
import threading
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Tuple

import ee
import netCDF4
import numpy as np
import pandas as pd
import rasterio
from rasterio.windows import from_bounds
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import xarray as xr

from src import config as cfg

NETCDF_LOCK = threading.Lock()


def _http_session() -> requests.Session:
    sess = requests.Session()
    retry = Retry(
        total=5,
        backoff_factor=1.5,
        status_forcelist=[429, 500, 502, 503, 504],
    )
    sess.mount("https://", HTTPAdapter(max_retries=retry, pool_maxsize=16))
    sess.mount("http://", HTTPAdapter(max_retries=retry, pool_maxsize=16))
    return sess


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _download_file(url: str, dest: Path, timeout: int = 300) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1024:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    sess = _http_session()
    with sess.get(url, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        with tmp.open("wb") as fh:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fh.write(chunk)
    tmp.replace(dest)
    return dest


# ---------------------------------------------------------------------------
# 1. Beck et al. (2023) 1 km Koppen-Geiger maps (clipped to MDB)
# ---------------------------------------------------------------------------

def fetch_koppen_geiger() -> Dict[str, str]:
    """Download Beck et al. (2023) 1 km KG zip and clip MDB rasters to COG."""
    kg_dir = cfg.RAW_DIR / "koppen_geiger"
    kg_dir.mkdir(parents=True, exist_ok=True)
    zip_path = kg_dir / "koppen_geiger_tif.zip"
    if not zip_path.exists():
        print("[KG] Downloading Beck et al. (2023) koppen_geiger_tif.zip (130.6 MB)...", flush=True)
        _download_file(cfg.BECK_KG_FIGSHARE_URL, zip_path, timeout=600)

    # Extract only 0p00833333 (~1 km) GeoTIFFs for 1991_2020, 2041_2070, 2071_2099
    # and clip immediately to MDB bounding box so storage stays tiny.
    wanted = {
        "1991_2020": "1991_2020/koppen_geiger_0p00833333.tif",
        "2041_2070_ssp126": "2041_2070/ssp126/koppen_geiger_0p00833333.tif",
        "2041_2070_ssp245": "2041_2070/ssp245/koppen_geiger_0p00833333.tif",
        "2041_2070_ssp370": "2041_2070/ssp370/koppen_geiger_0p00833333.tif",
        "2041_2070_ssp585": "2041_2070/ssp585/koppen_geiger_0p00833333.tif",
        "2071_2099_ssp126": "2071_2099/ssp126/koppen_geiger_0p00833333.tif",
        "2071_2099_ssp245": "2071_2099/ssp245/koppen_geiger_0p00833333.tif",
        "2071_2099_ssp370": "2071_2099/ssp370/koppen_geiger_0p00833333.tif",
        "2071_2099_ssp585": "2071_2099/ssp585/koppen_geiger_0p00833333.tif",
    }
    west, south, east, north = cfg.MDB_BOUNDS_4326
    outputs: Dict[str, str] = {}
    with zipfile.ZipFile(zip_path) as zf:
        names = set(zf.namelist())
        if "legend.txt" in names and not (kg_dir / "legend.txt").exists():
            zf.extract("legend.txt", kg_dir)
        for tag, member in wanted.items():
            out_tif = kg_dir / f"mdb_kg_1km_{tag}.tif"
            if out_tif.exists() and out_tif.stat().st_size > 1024:
                outputs[tag] = str(out_tif)
                continue
            if member not in names:
                # Match by suffix in case zip has a leading folder
                matches = [n for n in names if n.endswith(member)]
                if not matches:
                    print(f"[KG] Warning: {member} not found in zip", flush=True)
                    continue
                member = matches[0]
            raw_bytes = zf.read(member)
            with rasterio.io.MemoryFile(raw_bytes) as mem:
                with mem.open() as src:
                    win = from_bounds(west, south, east, north, src.transform)
                    win = win.round_offsets().round_lengths()
                    data = src.read(1, window=win)
                    transform = src.window_transform(win)
                    profile = src.profile.copy()
                    profile.update(
                        driver="GTiff",
                        height=data.shape[0],
                        width=data.shape[1],
                        transform=transform,
                        compress="deflate",
                        tiled=True,
                    )
                    with rasterio.open(out_tif, "w", **profile) as dst:
                        dst.write(data, 1)
            outputs[tag] = str(out_tif)
    print(f"[KG] Prepared {len(outputs)} clipped 1 km Koppen-Geiger GeoTIFFs.", flush=True)
    return outputs


# ---------------------------------------------------------------------------
# 2. FAO HWSD v2 AWC from GEE Community Catalog (Roy et al., 2026)
# ---------------------------------------------------------------------------

def fetch_fao_awc_gee() -> Path:
    """Fetch FAO HWSD v2 AWC (mm/m) over MDB at 0.05 deg from GEE Community Catalog."""
    out_dir = cfg.RAW_DIR / "soil_awc"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_tif = out_dir / "mdb_fao_hwsd_v2_awc_0p05deg.tif"
    if out_tif.exists() and out_tif.stat().st_size > 1024:
        return out_tif

    proj = cfg.ee_initialize()
    print(f"[AWC] Fetching {cfg.GEE_COMM_FAO_AWC_ASSET} via GEE ({proj})...", flush=True)
    # Match SILO 0.05 deg grid covering MDB_BOUNDS_4326
    west, south, east, north = cfg.MDB_BOUNDS_4326
    width = int(round((east - west) / 0.05))
    height = int(round((north - south) / 0.05))
    img = ee.Image(cfg.GEE_COMM_FAO_AWC_ASSET).select("AWC").toFloat()
    grid = {
        "dimensions": {"width": width, "height": height},
        "affineTransform": {
            "scaleX": 0.05,
            "shearX": 0.0,
            "translateX": west,
            "shearY": 0.0,
            "scaleY": -0.05,
            "translateY": north,
        },
        "crsCode": "EPSG:4326",
    }
    raw = ee.data.computePixels({"expression": img, "fileFormat": "GEO_TIFF", "grid": grid})
    out_tif.write_bytes(raw)
    print(f"[AWC] Saved {out_tif} ({out_tif.stat().st_size / 1e3:.1f} KB)", flush=True)
    return out_tif


# ---------------------------------------------------------------------------
# 2b. CSIRO Soil and Landscape Grid of Australia (SLGA; GEE Main Catalog, CC BY 4.0)
# ---------------------------------------------------------------------------

def fetch_slga_soils_gee() -> Dict[str, Path]:
    """Fetch 6-depth CSIRO/SLGA AWC, Clay, Sand, and Soil Depth onto 0.05 & 0.25 deg MDB grids.

    Uses GEE Main Catalog `CSIRO/SLGA` (Grundy et al., 2015; Gorelick et al., 2017; CC BY 4.0)
    with exact grid alignment matching SILO (0.05 deg, 266x281) and CMIP6 (0.25 deg, 53x56).
    """
    out_dir = cfg.SLGA_SOILS_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    out_005 = out_dir / "mdb_slga_soils_0p05deg.nc"
    out_025 = out_dir / "mdb_slga_soils_0p25deg.nc"
    if out_005.exists() and out_025.exists() and out_005.stat().st_size > 10_000:
        return {"0p05deg": out_005, "0p25deg": out_025}

    proj = cfg.ee_initialize()
    print(f"[SLGA] Fetching {cfg.GEE_SLGA_ASSET_ROOT} 6-depth soil profiles via GEE ({proj})...", flush=True)

    depth_tags = ["000_005", "005_015", "015_030", "030_060", "060_100", "100_200"]
    awc_bands = [f"AWC_{d}_EV" for d in depth_tags]
    cly_bands = [f"CLY_{d}_EV" for d in depth_tags]
    snd_bands = [f"SND_{d}_EV" for d in depth_tags]

    # Exact grid specifications matching src/spatial_harmonise.py
    grid_specs = [
        ("0p05deg", out_005, 0.05, 281, 266, 138.475, -24.475, np.round(np.arange(-24.50, -37.76, -0.05), 4), np.round(np.arange(138.50, 152.51, 0.05), 4)),
        ("0p25deg", out_025, 0.25, 56, 53, 138.5, -24.5, np.arange(-24.625, -37.75, -0.25), np.arange(138.625, 152.5, 0.25)),
    ]

    for tag, out_nc, res, width, height, x0, y0, lats, lons in grid_specs:
        grid = {
            "dimensions": {"width": width, "height": height},
            "affineTransform": {
                "scaleX": res,
                "shearX": 0.0,
                "translateX": x0,
                "shearY": 0.0,
                "scaleY": -res,
                "translateY": y0,
            },
            "crsCode": "EPSG:4326",
        }

        def _fetch_slga_var(asset_name: str, bands: List[str]) -> np.ndarray:
            # CSIRO/SLGA pyramids use MEAN aggregation natively; fetching one variable
            # per call stays well below GEE interactive memory limits.
            im = ee.Image(f"{cfg.GEE_SLGA_ASSET_ROOT}/{asset_name}").select(bands).toFloat()
            raw = ee.data.computePixels({"expression": im, "fileFormat": "GEO_TIFF", "grid": grid})
            with rasterio.io.MemoryFile(raw) as mem:
                with mem.open() as src:
                    return src.read().astype(np.float32)

        awc_6 = _fetch_slga_var("AWC", awc_bands)
        cly_6 = _fetch_slga_var("CLY", cly_bands)
        snd_6 = _fetch_slga_var("SND", snd_bands)
        des_1 = _fetch_slga_var("DES", ["DES_000_200_EV"])[0]
        # Clean invalid / sentinel values
        awc_6 = np.where((awc_6 > 0) & (awc_6 <= 100.0) & np.isfinite(awc_6), awc_6, np.nan)
        cly_6 = np.where((cly_6 >= 0) & (cly_6 <= 100.0) & np.isfinite(cly_6), cly_6, np.nan)
        snd_6 = np.where((snd_6 >= 0) & (snd_6 <= 100.0) & np.isfinite(snd_6), snd_6, np.nan)
        des_m = np.where((des_1 > 0) & (des_1 <= 5.0) & np.isfinite(des_1), des_1, 2.0)

        # Depth-weighted 0-100 cm clay and sand (%) for USDA-NRCS Hydrologic Soil Group
        w5 = np.array([5.0, 10.0, 15.0, 30.0, 40.0], dtype=np.float32)[:, None, None] / 100.0
        cly_0_100 = np.nansum(cly_6[:5] * w5, axis=0) / np.where(np.isfinite(cly_6[:5]).any(axis=0), np.nansum(np.isfinite(cly_6[:5]) * w5, axis=0), np.nan)
        snd_0_100 = np.nansum(snd_6[:5] * w5, axis=0) / np.where(np.isfinite(snd_6[:5]).any(axis=0), np.nansum(np.isfinite(snd_6[:5]) * w5, axis=0), np.nan)

        ds = xr.Dataset(
            {
                "awc_pct": (("depth", "lat", "lon"), awc_6.astype(np.float32)),
                "clay_pct": (("depth", "lat", "lon"), cly_6.astype(np.float32)),
                "sand_pct": (("depth", "lat", "lon"), snd_6.astype(np.float32)),
                "clay_0_100_pct": (("lat", "lon"), cly_0_100.astype(np.float32)),
                "sand_0_100_pct": (("lat", "lon"), snd_0_100.astype(np.float32)),
                "soil_depth_m": (("lat", "lon"), des_m.astype(np.float32)),
            },
            coords={"depth": depth_tags, "lat": lats, "lon": lons},
            attrs={
                "source": "CSIRO Soil and Landscape Grid of Australia (GEE CSIRO/SLGA; Grundy et al., 2015; CC BY 4.0)",
                "awc_units": "percent volumetric (m3 m-3 * 100)",
                "texture_units": "percent mass",
                "soil_depth_units": "m",
            },
        )
        ds.to_netcdf(out_nc, encoding={v: {"zlib": True, "complevel": 4} for v in ds.data_vars})
        print(f"[SLGA] Saved {out_nc} ({out_nc.stat().st_size / 1e3:.1f} KB) | median 0-100cm AWC={float(np.nanmedian(awc_6[:5])):.2f}%, clay={float(np.nanmedian(cly_0_100)):.1f}%", flush=True)

    return {"0p05deg": out_005, "0p25deg": out_025}


def fetch_merit_elev_gee() -> Path:
    """Fetch ~90 m MERIT DEM v1.0.3 elevation on the exact 0.25-deg CMIP6 grid via GEE.

    Used for barometric-pressure and clear-sky radiation terms in daily ASCE-PM ET0
    (ASCE-EWRI, 2005, 2025; Yamazaki et al., 2017).
    """
    import ee
    import rasterio
    import xarray as xr

    out_nc = cfg.MERIT_ELEV_025_NC
    out_nc.parent.mkdir(parents=True, exist_ok=True)
    if out_nc.exists() and out_nc.stat().st_size > 2_000:
        print(f"[MERIT] Reusing existing {out_nc}", flush=True)
        return out_nc

    proj = cfg.ee_initialize()
    print(f"[MERIT] Fetching {cfg.GEE_MERIT_DEM_ASSET} onto 0.25-deg CMIP6 grid via GEE ({proj})...", flush=True)
    grid = {
        "dimensions": {"width": 56, "height": 53},
        "affineTransform": {
            "scaleX": 0.25,
            "shearX": 0.0,
            "translateX": 138.5,
            "shearY": 0.0,
            "scaleY": -0.25,
            "translateY": -24.5,
        },
        "crsCode": "EPSG:4326",
    }
    im = ee.Image(cfg.GEE_MERIT_DEM_ASSET).select(["dem"]).toFloat()
    raw = ee.data.computePixels({"expression": im, "fileFormat": "GEO_TIFF", "grid": grid})
    with rasterio.io.MemoryFile(raw) as mem:
        with mem.open() as src:
            elev = src.read(1).astype(np.float32)
    elev = np.where(np.isfinite(elev) & (elev > -100.0) & (elev < 3000.0), np.maximum(elev, 0.0), 0.0)
    lats = np.arange(-24.625, -37.75, -0.25)
    lons = np.arange(138.625, 152.5, 0.25)
    ds = xr.Dataset(
        {"elev_m": (("lat", "lon"), elev.astype(np.float32))},
        coords={"lat": lats, "lon": lons},
        attrs={
            "source": "MERIT DEM v1.0.3 via GEE (MERIT/DEM/v1_0_3; Yamazaki et al., 2017)",
            "units": "m above sea level",
        },
    )
    ds.to_netcdf(out_nc, encoding={"elev_m": {"zlib": True, "complevel": 4}})
    print(f"[MERIT] Saved {out_nc} ({out_nc.stat().st_size / 1e3:.1f} KB)", flush=True)
    return out_nc


# ---------------------------------------------------------------------------
# 3. CSIRO Collection 73785 (2001-2024 annual irrigated area + reference IWU)
# ---------------------------------------------------------------------------

def fetch_csiro_73785(
    start_season: int = cfg.HIST_SEASON_START,
    end_season: int = cfg.HIST_SEASON_END,
    workers: int = 4,
) -> pd.DataFrame:
    """Download 30 m CSIRO MDB irrigated-class & water-use rasters (CC BY 4.0)."""
    out_dir = cfg.RAW_DIR / "csiro_73785"
    out_dir.mkdir(parents=True, exist_ok=True)

    sess = _http_session()
    meta = sess.get(cfg.CSIRO_DAP_URL, headers={"Accept": "application/json"}, timeout=60).json()
    listing = sess.get(meta["data"], headers={"Accept": "application/json"}, timeout=60).json()
    files = listing.get("file", [])

    wanted_tags = {f"{y - 1}_{y}" for y in range(start_season, end_season + 1)}
    targets = []
    for f in files:
        fn = f.get("filename", "")
        if not fn.endswith(".tif"):
            continue
        if any(tag in fn for tag in wanted_tags):
            targets.append((fn, f["link"]["href"], int(f.get("fileSize", 0))))
    targets.sort()
    print(f"[CSIRO] {len(targets)} rasters queued for seasons {start_season}-{end_season}.", flush=True)

    def _get(item):
        fn, url, expected_size = item
        dest = out_dir / fn
        if dest.exists() and (expected_size == 0 or dest.stat().st_size == expected_size):
            status = "reused"
        else:
            _download_file(url, dest, timeout=600)
            if expected_size > 0 and dest.stat().st_size != expected_size:
                raise IOError(f"Size mismatch for {fn}: {dest.stat().st_size} != {expected_size}")
            status = "downloaded"
        return {
            "filename": fn,
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "url": url,
            "status": status,
        }

    records = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = {pool.submit(_get, item): item[0] for item in targets}
        for i, fut in enumerate(as_completed(futs), 1):
            rec = fut.result()
            records.append(rec)
            if i % 8 == 0 or i == len(targets):
                print(f"[CSIRO] {i}/{len(targets)}: {rec['filename']} ({rec['status']})", flush=True)

    df = pd.DataFrame(records).sort_values("filename").reset_index(drop=True)
    df.to_csv(out_dir / "manifest_csiro_73785.csv", index=False)
    return df


# ---------------------------------------------------------------------------
# 4. SILO 5 km climate (2000-2024, clipped to MDB)
# ---------------------------------------------------------------------------

def fetch_silo_mdb(
    start_year: int = cfg.HIST_SEASON_START - 1,
    end_year: int = cfg.HIST_SEASON_END,
    variables: Tuple[str, ...] = ("monthly_rain", "et_short_crop", "max_temp", "min_temp"),
    workers: int = 3,
) -> pd.DataFrame:
    """Download SILO annual NetCDFs from Queensland DES S3 and clip to MDB.

    Full-Australia daily files (~419 MB each) are clipped to MDB_BOUNDS_4326
    immediately on disk and temporary national files are removed to keep local
    storage compact while preserving exact native 0.05 deg grids.
    """
    out_dir = cfg.RAW_DIR / "silo_mdb"
    out_dir.mkdir(parents=True, exist_ok=True)
    west, south, east, north = cfg.MDB_BOUNDS_4326

    jobs = [(var, yr) for var in variables for yr in range(start_year, end_year + 1)]
    print(f"[SILO] {len(jobs)} variable-years queued ({start_year}-{end_year}).", flush=True)

    def _fetch_one(var: str, yr: int) -> Dict:
        out_nc = out_dir / var / f"mdb_{yr}.{var}.nc"
        out_nc.parent.mkdir(parents=True, exist_ok=True)
        url = f"{cfg.SILO_S3_BASE}/{var}/{yr}.{var}.nc"
        if out_nc.exists() and out_nc.stat().st_size > 10_000:
            return {"variable": var, "year": yr, "file": str(out_nc), "status": "reused"}

        tmp_nat = out_dir / var / f"_tmp_{yr}.{var}.nc"
        _download_file(url, tmp_nat, timeout=600)
        try:
            with NETCDF_LOCK:
                with xr.open_dataset(tmp_nat, engine="netcdf4") as ds:
                    # SILO lat is ascending (-44 to -10), lon ascending (112 to 154)
                    sub = ds.sel(
                        lat=slice(south - 0.05, north + 0.05),
                        lon=slice(west - 0.05, east + 0.05),
                    )
                    out_ds = sub.load()
                encoding = {v: {"zlib": True, "complevel": 4} for v in out_ds.data_vars}
                tmp_out = out_nc.with_suffix(".nc.part")
                out_ds.to_netcdf(tmp_out, engine="netcdf4", encoding=encoding)
                tmp_out.replace(out_nc)
        finally:
            tmp_nat.unlink(missing_ok=True)
        return {"variable": var, "year": yr, "file": str(out_nc), "status": "downloaded"}

    rows = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futs = {pool.submit(_fetch_one, var, yr): (var, yr) for var, yr in jobs}
        for i, fut in enumerate(as_completed(futs), 1):
            rec = fut.result()
            rows.append(rec)
            if i % 10 == 0 or i == len(jobs):
                print(f"[SILO] {i}/{len(jobs)}: {rec['variable']} {rec['year']} ({rec['status']})", flush=True)

    df = pd.DataFrame(rows).sort_values(["variable", "year"]).reset_index(drop=True)
    df.to_csv(out_dir / "manifest_silo_mdb.csv", index=False)
    return df


def main() -> int:
    parser = argparse.ArgumentParser(description="Fetch MDB IWU upstream datasets.")
    parser.add_argument(
        "--only",
        nargs="+",
        choices=["kg", "awc", "slga", "merit", "csiro", "silo", "all"],
        default=["all"],
    )
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    cfg.ensure_dirs()
    targets = set(args.only)
    if "all" in targets or "kg" in targets:
        fetch_koppen_geiger()
    if "all" in targets or "awc" in targets:
        fetch_fao_awc_gee()
    if "all" in targets or "slga" in targets:
        fetch_slga_soils_gee()
    if "all" in targets or "merit" in targets:
        fetch_merit_elev_gee()
    if "all" in targets or "csiro" in targets:
        fetch_csiro_73785(workers=args.workers)
    if "all" in targets or "silo" in targets:
        fetch_silo_mdb(workers=min(args.workers, 3))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
