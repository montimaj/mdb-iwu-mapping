"""Extract 30 m annual-masked CMRSET Landsat v2.2 ETa via GEE server-side sampling.

Uses Google Earth Engine Main Catalog `TERN/AET/CMRSET_LANDSAT_V2_2`
(Guerschman et al., 2022; Gorelick et al., 2017) across all 24 irrigation
seasons (Sep 2000 - Apr 2024; 192 months).

Stratified Horvitz-Thompson 30 m extraction design (100% cell coverage, zero
non-irrigated pixel contamination):
  - For every season `y` (2001-2024) and EVERY 0.05-deg SILO cell containing
    irrigated pixels (CSIRO classes 1-5 inside the MDB boundary), samples exact
    30 m irrigated pixel centroids (1-5 pixels per 0.05-deg cell scaled by
    irrigated intensity; ~7,000-10,000 exact 30 m irrigated pixels per season).
  - Evaluates native 30 m monthly `ETa` (mm day-1) server-side in GEE via
    `reduceRegions(..., scale=30)` and multiplies by exact Gregorian calendar
    day counts (`mm month-1`).
  - Weights every cell by its exact 30 m geodesic CSIRO irrigated area so
    spatial means are strictly unbiased across the full MDB, Griffith-Leeton,
    every Koppen-Geiger zone, and every irrigated 0.05-deg and 0.25-deg cell.
"""

from __future__ import annotations

import argparse
import calendar
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import time
from typing import Dict, List, Tuple

import ee
import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import geometry_mask
import xarray as xr

from src import config as cfg
from src.spatial_harmonise import (
    CMIP_H,
    CMIP_LATS,
    CMIP_LONS,
    CMIP_W_N,
    SILO_H,
    SILO_LATS,
    SILO_LONS,
    SILO_W_N,
)

ALL_MONTH_SPECS: List[Tuple[int, int, int, int]] = []
for _s in range(cfg.HIST_SEASON_START, cfg.HIST_SEASON_END + 1):
    for _cy, _mo in cfg.season_months(_s):
        ALL_MONTH_SPECS.append((_s, _cy, _mo, calendar.monthrange(_cy, _mo)[1]))
assert len(ALL_MONTH_SPECS) == 192


def _sample_season_points(
    season: int,
    csiro_dir: Path,
    silo_area_2d: np.ndarray,
    mdb_geom: list,
    kg_hist: np.ndarray,
    kg_tf: rasterio.Affine,
) -> pd.DataFrame:
    """Sample exact 30 m CSIRO irrigated pixel centroids covering 100% of irrigated 0.05-deg cells."""
    p_irri = csiro_dir / f"MDB_irri_{season - 1}_{season}_summer.tif"
    rng = np.random.default_rng(10_000 + season)

    with rasterio.open(p_irri) as src:
        H, W = src.height, src.width
        tf = src.transform
        row_lats = tf.f - (np.arange(H) + 0.5) * abs(tf.e)
        col_lons = tf.c + (np.arange(W) + 0.5) * tf.a
        silo_r_all = np.floor((-24.475 - row_lats) / 0.05).astype(np.int32)
        silo_c_all = np.floor((col_lons - 138.475) / 0.05).astype(np.int32)

        # Target samples per 0.05-deg cell based on irrigated area
        def _target_n(a_km2: float) -> int:
            if a_km2 <= 0:
                return 0
            if a_km2 < 0.5:
                return 1
            if a_km2 < 2.0:
                return 2
            if a_km2 < 6.0:
                return 3
            return 5

        gl_w, gl_s, gl_e, gl_n = cfg.GRIFFITH_LEETON_BOUNDS_4326
        pts_lon, pts_lat, pts_sr, pts_sc, pts_kg, pts_gl, pts_w = [], [], [], [], [], [], []

        # Scan in 2400-row strips (= 0.50 deg, 21 strips -> ~12s per season!)
        strip_h = 2400
        for r0 in range(0, H, strip_h):
            h_cur = min(strip_h, H - r0)
            win = rasterio.windows.Window(0, r0, W, h_cur)
            stf = rasterio.windows.transform(win, tf)
            ir = src.read(1, window=win)
            irr = (ir >= 1) & (ir <= 5)
            if not irr.any():
                continue
            in_mdb = geometry_mask(mdb_geom, out_shape=(h_cur, W), transform=stf, invert=True)
            irr &= in_mdb
            if not irr.any():
                continue

            rr, cc = np.nonzero(irr)
            sr = silo_r_all[r0 + rr]
            sc = silo_c_all[cc]
            cell_keys = sr.astype(np.int64) * SILO_W_N + sc.astype(np.int64)

            # Group irrigated pixels by 0.05-deg SILO cell via argsort (vectorized, fast!)
            order = np.argsort(cell_keys)
            keys_sorted = cell_keys[order]
            rr_s = rr[order]
            cc_s = cc[order]
            uniq_keys, start_idx, counts = np.unique(keys_sorted, return_index=True, return_counts=True)

            for k_val, s_i, cnt in zip(uniq_keys, start_idx, counts):
                sr_i = int(k_val // SILO_W_N)
                sc_i = int(k_val % SILO_W_N)
                a_cell = float(silo_area_2d[sr_i, sc_i])
                if a_cell <= 0:
                    continue
                n_want = min(int(cnt), _target_n(a_cell))
                if n_want == int(cnt):
                    chosen = np.arange(s_i, s_i + cnt)
                else:
                    chosen = s_i + rng.choice(int(cnt), size=n_want, replace=False)

                w_each = a_cell / len(chosen)
                for idx in chosen:
                    r_abs = r0 + int(rr_s[idx])
                    c_abs = int(cc_s[idx])
                    lat = float(row_lats[r_abs])
                    lon = float(col_lons[c_abs])
                    kr = int(np.clip(np.floor((kg_tf.f - lat) / abs(kg_tf.e)), 0, kg_hist.shape[0] - 1))
                    kc = int(np.clip(np.floor((lon - kg_tf.c) / kg_tf.a), 0, kg_hist.shape[1] - 1))
                    pts_lon.append(lon)
                    pts_lat.append(lat)
                    pts_sr.append(sr_i)
                    pts_sc.append(sc_i)
                    pts_kg.append(int(kg_hist[kr, kc]))
                    pts_gl.append(int((gl_w <= lon <= gl_e) and (gl_s <= lat <= gl_n)))
                    pts_w.append(w_each)

    return pd.DataFrame(
        {
            "lon": pts_lon,
            "lat": pts_lat,
            "sr": pts_sr,
            "sc": pts_sc,
            "kg_code": pts_kg,
            "in_gl": pts_gl,
            "area_w_km2": pts_w,
        }
    )


def _query_gee_batch(
    season: int,
    pts_df: pd.DataFrame,
    batch_indices: np.ndarray,
) -> np.ndarray:
    """Query GEE 30 m CMRSET ETa (8 monthly bands -> mm month-1) for one point batch."""
    months_s = cfg.season_months(season)
    band_names = [f"m{cy}_{mo:02d}" for cy, mo in months_s]
    days_vec = np.array([calendar.monthrange(cy, mo)[1] for cy, mo in months_s], dtype=np.float64)

    imgs = [
        ee.Image(f"{cfg.GEE_CMRSET_ASSET}/{cy}_{mo:02d}_01").select("ETa").rename(bn)
        for (cy, mo), bn in zip(months_s, band_names)
    ]
    stack = ee.Image.cat(imgs)

    sub = pts_df.iloc[batch_indices]
    feats = [
        ee.Feature(ee.Geometry.Point([float(r.lon), float(r.lat)]), {"pid": int(pid)})
        for pid, r in zip(batch_indices, sub.itertuples(index=False))
    ]
    fc = ee.FeatureCollection(feats)

    for attempt in range(1, 5):
        try:
            res = stack.reduceRegions(collection=fc, reducer=ee.Reducer.first(), scale=30).getInfo()
            out = np.full((len(batch_indices), 8), np.nan, dtype=np.float64)
            pid_to_pos = {int(pid): pos for pos, pid in enumerate(batch_indices)}
            for f in res["features"]:
                pr = f["properties"]
                pos = pid_to_pos[int(pr["pid"])]
                for bi, bn in enumerate(band_names):
                    v = pr.get(bn)
                    if v is not None:
                        out[pos, bi] = float(v) * days_vec[bi]
            return out
        except Exception as exc:
            if attempt == 4:
                raise RuntimeError(f"GEE CMRSET reduceRegions failed for season {season}: {exc}") from exc
            time.sleep(3.0 * attempt)
    raise RuntimeError("Unreachable")


def _extract_one_season(
    season: int,
    csiro_dir: Path,
    cache_dir: Path,
    silo_area_2d: np.ndarray,
    mdb_geom: list,
    kg_hist: np.ndarray,
    kg_tf: rasterio.Affine,
    batch_size: int = 2500,
    gee_workers: int = 4,
) -> Path:
    cache_p = cache_dir / f"cmrset_season_{season}.npz"
    if cache_p.exists() and cache_p.stat().st_size > 10_000:
        return cache_p

    t0 = time.time()
    pts_df = _sample_season_points(season, csiro_dir, silo_area_2d, mdb_geom, kg_hist, kg_tf)
    n_pts = len(pts_df)
    eta_mm = np.full((n_pts, 8), np.nan, dtype=np.float64)

    batches = [np.arange(i, min(i + batch_size, n_pts)) for i in range(0, n_pts, batch_size)]
    with ThreadPoolExecutor(max_workers=gee_workers) as pool:
        futs = {pool.submit(_query_gee_batch, season, pts_df, b): b for b in batches}
        for fut in as_completed(futs):
            b = futs[fut]
            eta_mm[b] = fut.result()

    # Exact area-weighted seasonal MDB mean check
    w = pts_df["area_w_km2"].to_numpy()
    seas_eta = np.nansum(eta_mm, axis=1)
    valid_s = np.isfinite(eta_mm).all(axis=1)
    mdb_seas_mean = float(np.sum(seas_eta[valid_s] * w[valid_s]) / np.sum(w[valid_s]))

    np.savez_compressed(
        cache_p,
        season=season,
        lon=pts_df["lon"].to_numpy(dtype=np.float64),
        lat=pts_df["lat"].to_numpy(dtype=np.float64),
        sr=pts_df["sr"].to_numpy(dtype=np.int32),
        sc=pts_df["sc"].to_numpy(dtype=np.int32),
        kg_code=pts_df["kg_code"].to_numpy(dtype=np.int16),
        in_gl=pts_df["in_gl"].to_numpy(dtype=np.int8),
        area_w_km2=w,
        eta_mm=eta_mm.astype(np.float32),
    )
    print(
        f"[CMRSET-30m] Season {season}: {n_pts} pts ({valid_s.sum()} valid) | "
        f"MDB seasonal ETa = {mdb_seas_mean:.1f} mm ({time.time() - t0:.1f}s)",
        flush=True,
    )
    return cache_p


def extract_cmrset_eta(season_workers: int = 3, gee_workers: int = 3) -> None:
    t0 = time.time()
    cfg.ensure_dirs()
    proj = cfg.ee_initialize()
    csiro_dir = cfg.RAW_DIR / "csiro_73785"
    cache_dir = cfg.INTERIM_DIR / "cmrset_seasons"
    cache_dir.mkdir(parents=True, exist_ok=True)
    out_dir = cfg.PROCESSED_DIR

    ds_silo = xr.open_dataset(out_dir / "irrigated_area_0p05deg_annual.nc")
    seasons = ds_silo["season"].values.astype(int)
    silo_area_3d = ds_silo["irrigated_area_km2"].values.astype(np.float64)
    ds_silo.close()

    mdb_geom = list(gpd.read_file(cfg.MDB_BOUNDARY_SHP).to_crs(4326).geometry)
    with rasterio.open(cfg.RAW_DIR / "koppen_geiger" / "mdb_kg_1km_1991_2020.tif") as skg:
        kg_hist, kg_tf = skg.read(1), skg.transform

    print(
        f"[CMRSET-30m] Project={proj} | Extracting 24 annual-masked seasons (192 months) at native 30 m...",
        flush=True,
    )
    cache_files: Dict[int, Path] = {}
    with ThreadPoolExecutor(max_workers=season_workers) as pool:
        futs = {
            pool.submit(
                _extract_one_season,
                int(s),
                csiro_dir,
                cache_dir,
                silo_area_3d[si],
                mdb_geom,
                kg_hist,
                kg_tf,
                2500,
                gee_workers,
            ): int(s)
            for si, s in enumerate(seasons)
        }
        for fut in as_completed(futs):
            s = futs[fut]
            cache_files[s] = fut.result()

    # Aggregate into 0.05-deg NetCDF, 0.25-deg NetCDF, and monthly summary CSV
    print("[CMRSET-30m] Aggregating 24 seasons into 0.05-deg & 0.25-deg NetCDFs and CSV...", flush=True)
    silo_ew = np.zeros((192, SILO_H, SILO_W_N), dtype=np.float64)
    silo_w = np.zeros((192, SILO_H, SILO_W_N), dtype=np.float64)
    cmip_ew = np.zeros((192, CMIP_H, CMIP_W_N), dtype=np.float64)
    cmip_w = np.zeros((192, CMIP_H, CMIP_W_N), dtype=np.float64)
    summary_rows = []

    for si, s in enumerate(seasons):
        d = np.load(cache_files[int(s)])
        sr = d["sr"]
        sc = d["sc"]
        lat = d["lat"]
        lon = d["lon"]
        kg_c = d["kg_code"]
        in_gl = d["in_gl"] == 1
        w = d["area_w_km2"]
        eta_8 = d["eta_mm"].astype(np.float64)

        cr = np.clip(np.floor((-24.5 - lat) / 0.25).astype(np.int32), 0, CMIP_H - 1)
        cc = np.clip(np.floor((lon - 138.5) / 0.25).astype(np.int32), 0, CMIP_W_N - 1)

        # Map KG codes to merged modeling strata
        kg_grp = np.array([cfg.KG_MINOR_MERGE_MAP.get(cfg.KG_CODE_TO_LABEL.get(int(k), ""), cfg.KG_CODE_TO_LABEL.get(int(k), "")) for k in kg_c])

        for m_off in range(8):
            m_idx = si * 8 + m_off
            seas_yr, cy, mo, days = ALL_MONTH_SPECS[m_idx]
            ev = eta_8[:, m_off]
            ok = np.isfinite(ev)
            if not ok.any():
                continue
            ew = ev[ok] * w[ok]
            wk = w[ok]
            np.add.at(silo_ew[m_idx], (sr[ok], sc[ok]), ew)
            np.add.at(silo_w[m_idx], (sr[ok], sc[ok]), wk)
            np.add.at(cmip_ew[m_idx], (cr[ok], cc[ok]), ew)
            np.add.at(cmip_w[m_idx], (cr[ok], cc[ok]), wk)

            # MDB summary + weighted sampling SE
            mdb_mean = float(ew.sum() / wk.sum())
            mdb_se = float(np.sqrt(np.sum((wk / wk.sum()) ** 2 * (ev[ok] - mdb_mean) ** 2)))
            summary_rows.append(
                {
                    "region": "MDB",
                    "season": seas_yr,
                    "calendar_year": cy,
                    "month": mo,
                    "days": days,
                    "eta_mm": mdb_mean,
                    "se_mm": mdb_se,
                    "valid_area_km2": float(wk.sum()),
                    "n_samples": int(ok.sum()),
                }
            )
            # Griffith-Leeton
            ok_gl = ok & in_gl
            if ok_gl.any():
                g_mean = float((ev[ok_gl] * w[ok_gl]).sum() / w[ok_gl].sum())
                summary_rows.append(
                    {
                        "region": "Griffith-Leeton",
                        "season": seas_yr,
                        "calendar_year": cy,
                        "month": mo,
                        "days": days,
                        "eta_mm": g_mean,
                        "se_mm": float(np.sqrt(np.sum((w[ok_gl] / w[ok_gl].sum()) ** 2 * (ev[ok_gl] - g_mean) ** 2))),
                        "valid_area_km2": float(w[ok_gl].sum()),
                        "n_samples": int(ok_gl.sum()),
                    }
                )
            # Major KG zones
            for z in cfg.KG_MAJOR_ZONES:
                ok_z = ok & (kg_grp == z)
                if ok_z.any():
                    z_mean = float((ev[ok_z] * w[ok_z]).sum() / w[ok_z].sum())
                    summary_rows.append(
                        {
                            "region": f"KG:{z}",
                            "season": seas_yr,
                            "calendar_year": cy,
                            "month": mo,
                            "days": days,
                            "eta_mm": z_mean,
                            "se_mm": float(np.sqrt(np.sum((w[ok_z] / w[ok_z].sum()) ** 2 * (ev[ok_z] - z_mean) ** 2))),
                            "valid_area_km2": float(w[ok_z].sum()),
                            "n_samples": int(ok_z.sum()),
                        }
                    )

    silo_eta = np.divide(silo_ew, silo_w, out=np.full_like(silo_ew, np.nan), where=silo_w > 0)
    cmip_eta = np.divide(cmip_ew, cmip_w, out=np.full_like(cmip_ew, np.nan), where=cmip_w > 0)
    times = pd.to_datetime([f"{cy}-{mo:02d}-01" for _, cy, mo, _ in ALL_MONTH_SPECS])
    season_coord = np.array([s for s, _, _, _ in ALL_MONTH_SPECS], dtype=np.int32)

    xr.Dataset(
        {
            "eta_mm": (("time", "lat", "lon"), silo_eta.astype(np.float32)),
            "valid_irrigated_area_km2": (("time", "lat", "lon"), silo_w.astype(np.float32)),
        },
        coords={"time": times, "season": ("time", season_coord), "lat": SILO_LATS, "lon": SILO_LONS},
        attrs={
            "source": f"Google Earth Engine {cfg.GEE_CMRSET_ASSET} (Guerschman et al., 2022; Gorelick et al., 2017)",
            "masking": "Annual 30 m CSIRO Collection 73785 irrigated classes 1-5 inside MDB boundary (stratified 30 m GEE sampling, 100% 0.05-deg irrigated cell coverage)",
            "units": "mm month-1",
        },
    ).to_netcdf(
        out_dir / "cmrset_eta_0p05deg_monthly_2001_2024.nc",
        encoding={"eta_mm": {"zlib": True, "complevel": 4}, "valid_irrigated_area_km2": {"zlib": True, "complevel": 4}},
    )

    xr.Dataset(
        {
            "eta_mm": (("time", "lat", "lon"), cmip_eta.astype(np.float32)),
            "valid_irrigated_area_km2": (("time", "lat", "lon"), cmip_w.astype(np.float32)),
        },
        coords={"time": times, "season": ("time", season_coord), "lat": CMIP_LATS, "lon": CMIP_LONS},
        attrs={
            "source": f"Google Earth Engine {cfg.GEE_CMRSET_ASSET} (Guerschman et al., 2022; Gorelick et al., 2017)",
            "units": "mm month-1",
        },
    ).to_netcdf(
        out_dir / "cmrset_eta_0p25deg_monthly_2001_2024.nc",
        encoding={"eta_mm": {"zlib": True, "complevel": 4}, "valid_irrigated_area_km2": {"zlib": True, "complevel": 4}},
    )

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(out_dir / "cmrset_eta_monthly_summary_2001_2024.csv", index=False)
    mdb_s = summary[summary["region"] == "MDB"].groupby("season")["eta_mm"].sum()
    print(
        f"[CMRSET-30m] Completed all 24 seasons in {time.time() - t0:.1f}s | "
        f"MDB seasonal ETa: mean={mdb_s.mean():.1f} mm, min={mdb_s.min():.1f}, max={mdb_s.max():.1f}",
        flush=True,
    )


def _query_gee_months_batch(
    tag: str,
    months_list: List[Tuple[int, int]],
    pts_df: pd.DataFrame,
    batch_indices: np.ndarray,
) -> np.ndarray:
    """Query GEE 30 m CMRSET ETa (monthly bands -> mm month-1) for one point batch."""
    band_names = [f"m{cy}_{mo:02d}" for cy, mo in months_list]
    days_vec = np.array([calendar.monthrange(cy, mo)[1] for cy, mo in months_list], dtype=np.float64)

    imgs = [
        ee.Image(f"{cfg.GEE_CMRSET_ASSET}/{cy}_{mo:02d}_01").select("ETa").rename(bn)
        for (cy, mo), bn in zip(months_list, band_names)
    ]
    stack = ee.Image.cat(imgs)

    sub = pts_df.iloc[batch_indices]
    feats = [
        ee.Feature(ee.Geometry.Point([float(r.lon), float(r.lat)]), {"pid": int(pid)})
        for pid, r in zip(batch_indices, sub.itertuples(index=False))
    ]
    fc = ee.FeatureCollection(feats)

    for attempt in range(1, 5):
        try:
            res = stack.reduceRegions(collection=fc, reducer=ee.Reducer.first(), scale=30).getInfo()
            out = np.full((len(batch_indices), len(months_list)), np.nan, dtype=np.float64)
            pid_to_pos = {int(pid): pos for pos, pid in enumerate(batch_indices)}
            for f in res["features"]:
                pr = f["properties"]
                pos = pid_to_pos[int(pr["pid"])]
                for bi, bn in enumerate(band_names):
                    v = pr.get(bn)
                    if v is not None:
                        out[pos, bi] = float(v) * days_vec[bi]
            return out
        except Exception as exc:
            if attempt == 4:
                raise RuntimeError(f"GEE CMRSET reduceRegions failed for {tag}: {exc}") from exc
            time.sleep(3.0 * attempt)
    raise RuntimeError("Unreachable")


def extract_cmrset_offseason_all12(season_workers: int = 4, gee_workers: int = 4) -> None:
    """Extract May-Aug off-season 30 m CMRSET ETa (2000-2024 + Jan-Apr 2000 spin-up) and build 12-month cube.

    Reuses the exact 30 m annual irrigated sample points cached in `data/interim/cmrset_seasons/`
    so May-Aug of year Y uses the active irrigated parcels of upcoming summer season Y+1
    (and Jan-Apr 2000 spin-up uses season 2001 parcels; May-Aug 2024 uses season 2024 parcels).
    Combines all 296 monthly grids (2000-01 through 2024-08) into:
      - `data/processed/cmrset_eta_0p05deg_monthly_all12_2000_2024.nc`
      - `data/processed/cmrset_eta_0p25deg_monthly_all12_2000_2024.nc`
      - `data/processed/cmrset_eta_monthly_all12_summary_2000_2024.csv`
    """
    t0 = time.time()
    cfg.ensure_dirs()
    proj = cfg.ee_initialize()
    cache_dir = cfg.INTERIM_DIR / "cmrset_seasons"
    off_dir = cfg.INTERIM_DIR / "cmrset_offseason"
    off_dir.mkdir(parents=True, exist_ok=True)
    out_dir = cfg.PROCESSED_DIR

    # Ensure primary Sep-Apr extraction exists first
    if not (out_dir / "cmrset_eta_0p05deg_monthly_2001_2024.nc").exists():
        extract_cmrset_eta(season_workers=3, gee_workers=3)

    # Off-season tasks: (tag, mask_season, list_of_(cy, mo))
    # 2000 Jan-Aug uses season 2001 irrigated parcels; May-Aug Y (2001..2023) uses upcoming Y+1;
    # May-Aug 2024 uses season 2024 parcels (completing calendar year 2024 spin-up to Sep 2024).
    tasks: List[Tuple[str, int, List[Tuple[int, int]]]] = [
        ("spinup_2000_jfma", 2001, [(2000, 1), (2000, 2), (2000, 3), (2000, 4)]),
    ]
    for cy in range(2000, 2024):
        tasks.append((f"offseason_{cy}_mjja", cy + 1, [(cy, 5), (cy, 6), (cy, 7), (cy, 8)]))
    tasks.append(("offseason_2024_mjja", 2024, [(2024, 5), (2024, 6), (2024, 7), (2024, 8)]))

    print(f"[CMRSET-12M] Project={proj} | Extracting {len(tasks)} off-season blocks (104 months) at 30 m...", flush=True)

    def _run_block(tag: str, mask_season: int, mlist: List[Tuple[int, int]]) -> Path:
        out_npz = off_dir / f"{tag}.npz"
        if out_npz.exists() and out_npz.stat().st_size > 10_000:
            return out_npz
        base = np.load(cache_dir / f"cmrset_season_{mask_season}.npz")
        pts_df = pd.DataFrame({
            "lon": base["lon"],
            "lat": base["lat"],
            "sr": base["sr"],
            "sc": base["sc"],
            "kg_code": base["kg_code"],
            "in_gl": base["in_gl"],
            "area_w_km2": base["area_w_km2"],
        })
        n_pts = len(pts_df)
        eta_blk = np.full((n_pts, len(mlist)), np.nan, dtype=np.float64)
        batches = [np.arange(i, min(i + 2500, n_pts)) for i in range(0, n_pts, 2500)]
        with ThreadPoolExecutor(max_workers=gee_workers) as gpool:
            futs = {gpool.submit(_query_gee_months_batch, tag, mlist, pts_df, b): b for b in batches}
            for fut in as_completed(futs):
                eta_blk[futs[fut]] = fut.result()
        np.savez_compressed(
            out_npz,
            mask_season=mask_season,
            lon=base["lon"],
            lat=base["lat"],
            sr=base["sr"],
            sc=base["sc"],
            kg_code=base["kg_code"],
            in_gl=base["in_gl"],
            area_w_km2=base["area_w_km2"],
            eta_mm=eta_blk.astype(np.float32),
        )
        print(f"[CMRSET-12M] Done {tag} (mask={mask_season}, n={n_pts}, mean={float(np.nanmean(eta_blk)):.1f} mm/mo)", flush=True)
        return out_npz

    off_paths: Dict[str, Path] = {}
    with ThreadPoolExecutor(max_workers=season_workers) as pool:
        futs = {pool.submit(_run_block, tag, ms, ml): (tag, ml) for tag, ms, ml in tasks}
        for fut in as_completed(futs):
            tag, _ = futs[fut]
            off_paths[tag] = fut.result()

    # Build continuous 2000-01 .. 2024-08 (296 months) cubes on 0.05 deg and 0.25 deg
    all_ym = [(cy, mo) for cy in range(2000, 2025) for mo in range(1, 13) if not (cy == 2024 and mo > 8)]
    ym_to_idx = {ym: i for i, ym in enumerate(all_ym)}
    n_t = len(all_ym)
    silo_ew = np.zeros((n_t, SILO_H, SILO_W_N), dtype=np.float64)
    silo_w = np.zeros((n_t, SILO_H, SILO_W_N), dtype=np.float64)
    cmip_ew = np.zeros((n_t, CMIP_H, CMIP_W_N), dtype=np.float64)
    cmip_w = np.zeros((n_t, CMIP_H, CMIP_W_N), dtype=np.float64)
    summary_rows = []

    def _ingest_npz(npz_path: Path, mlist: List[Tuple[int, int]], season_for_row: int) -> None:
        d = np.load(npz_path)
        sr, sc, lat, lon = d["sr"], d["sc"], d["lat"], d["lon"]
        kg_c, in_gl, w = d["kg_code"], d["in_gl"] == 1, d["area_w_km2"]
        eta_mat = d["eta_mm"].astype(np.float64)
        cr = np.clip(np.floor((-24.5 - lat) / 0.25).astype(np.int32), 0, CMIP_H - 1)
        cc = np.clip(np.floor((lon - 138.5) / 0.25).astype(np.int32), 0, CMIP_W_N - 1)
        kg_grp = np.array([
            cfg.KG_MINOR_MERGE_MAP.get(cfg.KG_CODE_TO_LABEL.get(int(k), ""), cfg.KG_CODE_TO_LABEL.get(int(k), ""))
            for k in kg_c
        ])
        for col_i, (cy, mo) in enumerate(mlist):
            t_idx = ym_to_idx[(cy, mo)]
            days = calendar.monthrange(cy, mo)[1]
            ev = eta_mat[:, col_i]
            ok = np.isfinite(ev)
            if not ok.any():
                continue
            ew = ev[ok] * w[ok]
            wk = w[ok]
            np.add.at(silo_ew[t_idx], (sr[ok], sc[ok]), ew)
            np.add.at(silo_w[t_idx], (sr[ok], sc[ok]), wk)
            np.add.at(cmip_ew[t_idx], (cr[ok], cc[ok]), ew)
            np.add.at(cmip_w[t_idx], (cr[ok], cc[ok]), wk)
            mdb_mean = float(ew.sum() / wk.sum())
            summary_rows.append({
                "region": "MDB",
                "season": season_for_row,
                "calendar_year": cy,
                "month": mo,
                "days": days,
                "eta_mm": mdb_mean,
                "valid_area_km2": float(wk.sum()),
                "n_samples": int(ok.sum()),
            })
            ok_gl = ok & in_gl
            if ok_gl.any():
                summary_rows.append({
                    "region": "Griffith-Leeton",
                    "season": season_for_row,
                    "calendar_year": cy,
                    "month": mo,
                    "days": days,
                    "eta_mm": float((ev[ok_gl] * w[ok_gl]).sum() / w[ok_gl].sum()),
                    "valid_area_km2": float(w[ok_gl].sum()),
                    "n_samples": int(ok_gl.sum()),
                })
            for z in cfg.KG_MAJOR_ZONES:
                ok_z = ok & (kg_grp == z)
                if ok_z.any():
                    summary_rows.append({
                        "region": f"KG:{z}",
                        "season": season_for_row,
                        "calendar_year": cy,
                        "month": mo,
                        "days": days,
                        "eta_mm": float((ev[ok_z] * w[ok_z]).sum() / w[ok_z].sum()),
                        "valid_area_km2": float(w[ok_z].sum()),
                        "n_samples": int(ok_z.sum()),
                    })

    # Ingest all 24 irrigation-season caches (Sep-Apr)
    for s in range(cfg.HIST_SEASON_START, cfg.HIST_SEASON_END + 1):
        _ingest_npz(cache_dir / f"cmrset_season_{s}.npz", cfg.season_months(s), s)
    # Ingest all 26 off-season caches
    for tag, ms, ml in tasks:
        _ingest_npz(off_paths[tag], ml, ms)

    silo_eta = np.divide(silo_ew, silo_w, out=np.full_like(silo_ew, np.nan), where=silo_w > 0)
    cmip_eta = np.divide(cmip_ew, cmip_w, out=np.full_like(cmip_ew, np.nan), where=cmip_w > 0)
    times = pd.to_datetime([f"{cy}-{mo:02d}-01" for cy, mo in all_ym])

    xr.Dataset(
        {
            "eta_mm": (("time", "lat", "lon"), silo_eta.astype(np.float32)),
            "valid_irrigated_area_km2": (("time", "lat", "lon"), silo_w.astype(np.float32)),
        },
        coords={"time": times, "lat": SILO_LATS, "lon": SILO_LONS},
        attrs={
            "source": f"Google Earth Engine {cfg.GEE_CMRSET_ASSET} (Guerschman et al., 2022; Gorelick et al., 2017)",
            "coverage": "Continuous 12-month monthly ETa (2000-01 through 2024-08) over annual 30 m CSIRO irrigated masks",
            "units": "mm month-1",
        },
    ).to_netcdf(
        out_dir / "cmrset_eta_0p05deg_monthly_all12_2000_2024.nc",
        encoding={"eta_mm": {"zlib": True, "complevel": 4}, "valid_irrigated_area_km2": {"zlib": True, "complevel": 4}},
    )

    xr.Dataset(
        {
            "eta_mm": (("time", "lat", "lon"), cmip_eta.astype(np.float32)),
            "valid_irrigated_area_km2": (("time", "lat", "lon"), cmip_w.astype(np.float32)),
        },
        coords={"time": times, "lat": CMIP_LATS, "lon": CMIP_LONS},
        attrs={
            "source": f"Google Earth Engine {cfg.GEE_CMRSET_ASSET} (Guerschman et al., 2022; Gorelick et al., 2017)",
            "units": "mm month-1",
        },
    ).to_netcdf(
        out_dir / "cmrset_eta_0p25deg_monthly_all12_2000_2024.nc",
        encoding={"eta_mm": {"zlib": True, "complevel": 4}, "valid_irrigated_area_km2": {"zlib": True, "complevel": 4}},
    )

    pd.DataFrame(summary_rows).sort_values(["region", "calendar_year", "month"]).to_csv(
        out_dir / "cmrset_eta_monthly_all12_summary_2000_2024.csv", index=False
    )
    print(f"[CMRSET-12M] Completed 296-month cube (2000-01..2024-08) in {time.time() - t0:.1f}s!", flush=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Extract 30 m annual-masked CMRSET ETa from GEE.")
    parser.add_argument("--season-workers", type=int, default=3)
    parser.add_argument("--gee-workers", type=int, default=3)
    parser.add_argument("--all-months", action="store_true", help="Also fetch May-Aug off-season & 2000 spin-up months.")
    args = parser.parse_args()
    if args.all_months:
        extract_cmrset_offseason_all12(season_workers=max(args.season_workers, 4), gee_workers=max(args.gee_workers, 4))
    else:
        extract_cmrset_eta(season_workers=args.season_workers, gee_workers=args.gee_workers)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
