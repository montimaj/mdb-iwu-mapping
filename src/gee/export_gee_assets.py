"""Build Cloud-Optimized GeoTIFFs (COGs) and vector/summary tables for GEE hosting.

Packages the complete Murray-Darling Basin (MDB) Irrigation Water Use (IWU)
dataset (2001-2100) into COG rasters (internal tiling, DEFLATE compression,
overviews, exact NaN or 0 nodata) and FeatureCollection tables under
`data/processed/gee_staging/`, alongside a deterministic `gee_asset_manifest.json`
consumed by `src/gee/upload_gee_assets.py`.

Asset Inventory (under `projects/mdb-iwu/assets/`):
  1. `historical_seasonal_0p05deg`       (ImageCollection, 24 images, WY2001-WY2024, 11 bands)
  2. `historical_monthly_clim_0p05deg`   (ImageCollection, 8 images, Sep-Apr 24-yr mean, 8 bands)
  3. `projected_period_summary_0p25deg`  (ImageCollection, 12 images, 4 SSPs x 3 periods, 16 bands)
  4. `projected_seasonal_0p25deg`        (ImageCollection, 76 images, WY2025-WY2100, 20 bands)
  5. `static_historical_context_0p05deg` (Image, 11 bands: 24-yr means, IA, bias, Theil-Sen trend)
  6. `anova_uncertainty_0p25deg`         (Image, 12 bands: per-cell unbiased ANOVA shares + dominant source)
  7. `koppen_geiger_1km`                 (Image, 13 uint8 bands: 1991-2020, 2041-2070, 2071-2099 + aridification flags)
  8. `modal_phenology_mdb_500m`          (Image, 4 uint8 bands: CSIRO modal crop class 2001-2024 & 3 sub-periods)
  9. `modal_phenology_griffith_30m`      (Image, 4 uint8 bands: native 30 m Griffith-Leeton modal crop classes)
 10. `mdb_boundary`                      (FeatureCollection, EPSG:4326 basin polygon)
 11. `griffith_leeton_bbox`              (FeatureCollection, EPSG:4326 case-study polygon)
 12. `basin_summary_seasonal`            (FeatureCollection table: exact 2001-2100 basin & KG seasonal series)
 13. `basin_summary_periods_anova`       (FeatureCollection table: exact period IWU, ANOVA, and Fp sensitivity)
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import time
from typing import Dict, List, Sequence, Tuple
import zipfile

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.features import geometry_mask
from rasterio.shutil import copy as rio_copy
from rasterio.transform import from_origin
from scipy.stats import kendalltau, theilslopes
from shapely.geometry import box
import xarray as xr

from src import climate_math as cm
from src import config as cfg
from src.spatial_harmonise import (
    CMIP_H,
    CMIP_N,
    CMIP_RES,
    CMIP_W,
    CMIP_W_N,
    SILO_H,
    SILO_W_N,
)

# Exact 0.05-deg SILO pixel edge origin (centres at -24.50..-37.75, 138.50..152.50)
SILO_ORIGIN_X = 138.475
SILO_ORIGIN_Y = -24.475
SILO_RES = 0.05

# Aridity/warmth rank for Beck et al. (2023) Koppen-Geiger codes present in MDB
# Higher rank = warmer and/or drier (for aridification shift flagging)
KG_ARIDITY_RANK: Dict[int, int] = {
    27: 1,  # Dfc (subarctic alpine)
    26: 2,  # Dfb (warm-summer continental)
    15: 3,  # Cfb (temperate oceanic)
    9: 4,   # Csb (warm-summer Mediterranean)
    12: 4,  # Cwb
    14: 5,  # Cfa (humid subtropical)
    11: 5,  # Cwa
    8: 6,   # Csa (hot-summer Mediterranean)
    7: 7,   # BSk (cold semi-arid)
    6: 8,   # BSh (hot semi-arid)
    5: 9,   # BWk (cold desert)
    4: 10,  # BWh (hot desert)
    3: 6,   # Aw
}


def _kg_group_2d(codes: np.ndarray) -> np.ndarray:
    out = np.full(codes.shape, "", dtype=object)
    for code, lbl in cfg.KG_CODE_TO_LABEL.items():
        out[codes == code] = cfg.KG_MINOR_MERGE_MAP.get(lbl, lbl)
    return out


def _period_code(season: int) -> Tuple[str, str]:
    if season <= 2050:
        return "early", "Early (2025-2050)"
    if season <= 2075:
        return "middle", "Middle (2051-2075)"
    return "late", "Late (2076-2100)"


def write_cog(
    arrays: Sequence[np.ndarray],
    band_names: Sequence[str],
    out_path: Path,
    transform: rasterio.Affine,
    crs: str = "EPSG:4326",
    dtype: str = "float32",
    nodata: float | int = np.nan,
    categorical: bool = False,
) -> None:
    """Write a verified Cloud-Optimized GeoTIFF with internal tiling and overviews."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    h, w = arrays[0].shape
    tmp_path = out_path.with_suffix(".tmp.tif")
    resamp = Resampling.nearest if categorical else Resampling.average
    ovr_resamp_str = "nearest" if categorical else "average"

    profile = {
        "driver": "GTiff",
        "dtype": dtype,
        "count": len(arrays),
        "height": h,
        "width": w,
        "crs": crs,
        "transform": transform,
        "nodata": np.float32(np.nan) if (dtype == "float32" and np.isnan(nodata)) else nodata,
        "tiled": True,
        "blockxsize": 256,
        "blockysize": 256,
        "compress": "deflate",
        "predictor": 1 if categorical else 2,
        "zlevel": 6,
    }
    with rasterio.open(tmp_path, "w", **profile) as dst:
        for idx, (arr, name) in enumerate(zip(arrays, band_names), start=1):
            dst.write(np.asarray(arr, dtype=dtype), idx)
            dst.set_band_description(idx, name)
        factors = [f for f in (2, 4, 8, 16) if h // f >= 16 and w // f >= 16]
        if factors:
            dst.build_overviews(factors, resamp)
            dst.update_tags(ns="rio_overview", resampling=ovr_resamp_str)

    copy_opts = {
        "driver": "COG",
        "compress": "deflate",
        "predictor": 1 if categorical else 2,
        "overview_resampling": ovr_resamp_str,
    }
    rio_copy(str(tmp_path), str(out_path), **copy_opts)
    os.remove(tmp_path)

    with rasterio.open(out_path) as chk:
        assert chk.count == len(band_names), f"{out_path}: band count mismatch"
        assert tuple(chk.descriptions) == tuple(band_names), f"{out_path}: description mismatch"


def _write_shapefile_zip(gdf: gpd.GeoDataFrame, out_zip: Path, stem: str) -> None:
    """Write a WGS84 shapefile bundle zipped cleanly for GEE table ingestion."""
    out_zip.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = out_zip.parent / f"_tmp_{stem}"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    shp_path = tmp_dir / f"{stem}.shp"
    gdf.to_crs("EPSG:4326").to_file(shp_path)
    with zipfile.ZipFile(out_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for ext in (".shp", ".shx", ".dbf", ".prj", ".cpg"):
            p = tmp_dir / f"{stem}{ext}"
            if p.exists():
                zf.write(p, arcname=p.name)
    for p in tmp_dir.iterdir():
        p.unlink()
    tmp_dir.rmdir()


def _unbiased_anova_per_cell(vals_sg: np.ndarray) -> Tuple[float, float, float, int]:
    """Unbiased two-way ANOVA variance shares (%) on (n_ssp=4, n_gcm=8) matrix."""
    if not np.all(np.isfinite(vals_sg)):
        return np.nan, np.nan, np.nan, 0
    s_cnt, g_cnt = vals_sg.shape
    grand = float(np.mean(vals_sg))
    g_means = np.mean(vals_sg, axis=0)
    s_means = np.mean(vals_sg, axis=1)
    ss_gcm = float(s_cnt * np.sum((g_means - grand) ** 2))
    ss_ssp = float(g_cnt * np.sum((s_means - grand) ** 2))
    resid = vals_sg - s_means[:, None] - g_means[None, :] + grand
    ss_int = float(np.sum(resid ** 2))
    ms_gcm = ss_gcm / (g_cnt - 1)
    ms_ssp = ss_ssp / (s_cnt - 1)
    ms_int = ss_int / ((g_cnt - 1) * (s_cnt - 1))
    var_gcm = max(0.0, (ms_gcm - ms_int) / s_cnt)
    var_ssp = max(0.0, (ms_ssp - ms_int) / g_cnt)
    var_int = max(0.0, ms_int)
    tot = var_gcm + var_ssp + var_int
    if tot <= 1e-12:
        return 0.0, 0.0, 100.0, 3
    p_gcm = 100.0 * var_gcm / tot
    p_ssp = 100.0 * var_ssp / tot
    p_int = 100.0 * var_int / tot
    dom = int(np.argmax([p_gcm, p_ssp, p_int]) + 1)  # 1=GCM, 2=SSP, 3=Residual
    return p_gcm, p_ssp, p_int, dom


def build_historical_assets(
    staging_dir: Path,
    asset_root: str,
    manifest: Dict[str, list],
) -> None:
    """Export 0.05-deg historical seasonal (24), monthly clim (8), and static context (1)."""
    print("[GEE-EXPORT] Building 0.05-deg historical seasonal, monthly clim, and static context...", flush=True)
    tf_silo = from_origin(SILO_ORIGIN_X, SILO_ORIGIN_Y, SILO_RES, SILO_RES)

    ds_hist = xr.open_dataset(cfg.PROCESSED_DIR / "historical_monthly_0p05deg_2001_2024.nc")
    ds_ia = xr.open_dataset(cfg.PROCESSED_DIR / "irrigated_area_0p05deg_annual.nc")

    times = pd.to_datetime(ds_hist["time"].values)
    et0_m = ds_hist["et0_silo_mm"].values.astype(np.float64)
    rain_m = ds_hist["rain_silo_mm"].values.astype(np.float64)
    eta_m = ds_hist["eta_cmrset_mm"].values.astype(np.float64)
    ds_hist.close()

    ia_ann = ds_ia["irrigated_area_km2"].values.astype(np.float64)  # (24, H, W)
    ref_iwu_ann = ds_ia["ref_iwu_gl"].values.astype(np.float64)     # (24, H, W)
    ia_mean_24 = ds_ia["mean_irrigated_area_km2"].values.astype(np.float64)
    seasons_arr = ds_ia["season"].values.astype(int)
    ds_ia.close()

    # Load Table S1 for verification check
    s1 = pd.read_csv(cfg.RESULTS_DIR / "historical_seasonal_table_s1.csv").set_index("season")

    # 1. Historical Seasonal Collection (24 images: WY2001-WY2024)
    hist_bands = [
        ("iwu_gl", "MEAN"),
        ("iwr_mm", "MEAN"),
        ("ref_iwu_gl", "MEAN"),
        ("ref_iwr_mm", "MEAN"),
        ("bias_iwu_gl", "MEAN"),
        ("eta_mm", "MEAN"),
        ("et0_mm", "MEAN"),
        ("rain_mm", "MEAN"),
        ("peff_mm", "MEAN"),
        ("etof", "MEAN"),
        ("irrigated_area_km2", "MEAN"),
    ]
    b_names = [b for b, _ in hist_bands]

    # Store monthly arrays for climatology & seasonal arrays for static summary/trend
    mo_idx_map = {m: i for i, m in enumerate(cfg.IRRIGATION_MONTHS)}
    mo_etof_all = np.full((24, 8, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    mo_eta_all = np.full((24, 8, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    mo_et0_all = np.full((24, 8, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    mo_rain_all = np.full((24, 8, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    mo_peff_all = np.full((24, 8, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    mo_iwr_all = np.full((24, 8, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    mo_iwu_all = np.full((24, 8, SILO_H, SILO_W_N), np.nan, dtype=np.float32)

    seas_iwu_all = np.full((24, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    seas_ref_all = np.full((24, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    seas_iwr_all = np.full((24, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    seas_eta_all = np.full((24, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    seas_et0_all = np.full((24, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    seas_rain_all = np.full((24, SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    seas_etof_all = np.full((24, SILO_H, SILO_W_N), np.nan, dtype=np.float32)

    col_id = f"{asset_root}/historical_seasonal_0p05deg"
    manifest["collections"].append(col_id)

    # Load daily OTTER seasonal outputs on 0.05 deg (single source of truth matching Table S1/S3)
    with xr.open_dataset(cfg.PROCESSED_DIR / "historical_otter_0p05deg_2001_2024.nc") as ds_ot:
        otter_iwr_ann = ds_ot["otter_iwr_mm"].values.astype(np.float64)
        otter_peff_ann = ds_ot["otter_peff_mm"].values.astype(np.float64)

    for si, s_yr in enumerate(seasons_arr):
        w_s = ia_ann[si]
        mask_s = w_s > 0
        s_eta = np.zeros((SILO_H, SILO_W_N), dtype=np.float64)
        s_et0 = np.zeros((SILO_H, SILO_W_N), dtype=np.float64)
        s_rain = np.zeros((SILO_H, SILO_W_N), dtype=np.float64)

        for cy, mo in cfg.season_months(int(s_yr)):
            matches = np.where((times.year == cy) & (times.month == mo))[0]
            assert len(matches) == 1
            ti = int(matches[0])
            mi = mo_idx_map[mo]

            e0 = et0_m[ti]
            rn = rain_m[ti]
            ea = eta_m[ti]
            pe = cm.peff_cropwat(rn)
            iwr = cm.net_iwr_mm(ea, pe)
            iwu = cm.depth_area_to_gl(iwr, w_s)
            ef = np.where((e0 > 0) & np.isfinite(ea) & mask_s, ea / e0, np.nan)

            mo_etof_all[si, mi] = np.where(mask_s, ef, np.nan)
            mo_eta_all[si, mi] = np.where(mask_s, ea, np.nan)
            mo_et0_all[si, mi] = np.where(mask_s, e0, np.nan)
            mo_rain_all[si, mi] = np.where(mask_s, rn, np.nan)
            mo_peff_all[si, mi] = np.where(mask_s, pe, np.nan)
            mo_iwr_all[si, mi] = np.where(mask_s, iwr, np.nan)
            mo_iwu_all[si, mi] = np.where(mask_s, iwu, np.nan)

            s_eta += np.where(mask_s & np.isfinite(ea), ea, 0.0)
            s_et0 += np.where(mask_s & np.isfinite(e0), e0, 0.0)
            s_rain += np.where(mask_s & np.isfinite(rn), rn, 0.0)

        # Seasonal Peff & IWR directly from continuous daily OTTER v1.0.1
        s_peff = np.where(mask_s & np.isfinite(otter_peff_ann[si]), otter_peff_ann[si], 0.0)
        s_iwr = np.where(mask_s & np.isfinite(otter_iwr_ann[si]), otter_iwr_ann[si], 0.0)

        s_iwu = cm.depth_area_to_gl(s_iwr, w_s)
        s_ref = ref_iwu_ann[si]
        s_ref_mm = np.where(mask_s, s_ref / np.where(mask_s, w_s, 1.0) * 1e3, np.nan)
        s_bias = s_iwu - s_ref
        s_etof = np.where(mask_s & (s_et0 > 0), s_eta / s_et0, np.nan)

        # Mask non-irrigated pixels cleanly as NaN
        arrays = [
            np.where(mask_s, s_iwu, np.nan),
            np.where(mask_s, s_iwr, np.nan),
            np.where(mask_s, s_ref, np.nan),
            np.where(mask_s, s_ref_mm, np.nan),
            np.where(mask_s, s_bias, np.nan),
            np.where(mask_s, s_eta, np.nan),
            np.where(mask_s, s_et0, np.nan),
            np.where(mask_s, s_rain, np.nan),
            np.where(mask_s, s_peff, np.nan),
            np.where(mask_s, s_etof, np.nan),
            np.where(mask_s, w_s, np.nan),
        ]

        # Single-source-of-truth check against Table S1
        ref_tot = float(np.nansum(arrays[2]))
        assert np.isclose(ref_tot, float(s1.loc[int(s_yr), "mdb_ref_iwu_gl"]), rtol=1e-3, atol=0.5), (
            f"Season {s_yr} ref IWU mismatch: {ref_tot} vs {s1.loc[int(s_yr), 'mdb_ref_iwu_gl']}"
        )

        seas_iwu_all[si] = arrays[0]
        seas_ref_all[si] = arrays[2]
        seas_iwr_all[si] = arrays[1]
        seas_eta_all[si] = arrays[5]
        seas_et0_all[si] = arrays[6]
        seas_rain_all[si] = arrays[7]
        seas_etof_all[si] = arrays[9]

        out_tif = staging_dir / "historical_seasonal_0p05deg" / f"mdb_hist_season_{int(s_yr)}.tif"
        write_cog(arrays, b_names, out_tif, tf_silo)

        sub_p = (
            "Early (2001-2008)"
            if s_yr <= 2008
            else ("Middle (2009-2016)" if s_yr <= 2016 else "Late (2017-2024)")
        )
        split = "calibration" if s_yr <= 2016 else "validation"
        manifest["images"].append(
            {
                "local_path": str(out_tif),
                "gcs_blob": f"cogs/historical_seasonal_0p05deg/{out_tif.name}",
                "asset_id": f"{col_id}/WY{int(s_yr)}",
                "bands": hist_bands,
                "start_time": f"{int(s_yr) - 1}-09-01T00:00:00Z",
                "end_time": f"{int(s_yr)}-05-01T00:00:00Z",
                "categorical": False,
                "properties": {
                    "season": int(s_yr),
                    "period_8yr": sub_p,
                    "split": split,
                    "basin_iwu_gl": round(float(np.nansum(arrays[0])), 2),
                    "basin_ref_iwu_gl": round(ref_tot, 2),
                    "basin_area_km2": round(float(np.nansum(arrays[10])), 2),
                },
            }
        )

    # 2. Historical Monthly Climatology (8 images: Sep-Apr 24-yr mean)
    mo_bands = [
        ("etof_mean", "MEAN"),
        ("etof_iqr", "MEAN"),
        ("eta_mm", "MEAN"),
        ("et0_mm", "MEAN"),
        ("rain_mm", "MEAN"),
        ("peff_mm", "MEAN"),
        ("iwr_mm", "MEAN"),
        ("iwu_gl", "MEAN"),
    ]
    mo_b_names = [b for b, _ in mo_bands]
    mo_col_id = f"{asset_root}/historical_monthly_clim_0p05deg"
    manifest["collections"].append(mo_col_id)
    month_labels = {9: "Sep", 10: "Oct", 11: "Nov", 12: "Dec", 1: "Jan", 2: "Feb", 3: "Mar", 4: "Apr"}

    for mi, mo in enumerate(cfg.IRRIGATION_MONTHS):
        ef_slice = mo_etof_all[:, mi]
        q75 = np.nanpercentile(ef_slice, 75, axis=0)
        q25 = np.nanpercentile(ef_slice, 25, axis=0)
        arrays_mo = [
            np.nanmean(ef_slice, axis=0),
            q75 - q25,
            np.nanmean(mo_eta_all[:, mi], axis=0),
            np.nanmean(mo_et0_all[:, mi], axis=0),
            np.nanmean(mo_rain_all[:, mi], axis=0),
            np.nanmean(mo_peff_all[:, mi], axis=0),
            np.nanmean(mo_iwr_all[:, mi], axis=0),
            np.nanmean(mo_iwu_all[:, mi], axis=0),
        ]
        # Keep masked outside 24-yr ever-irrigated footprint
        ever_irr = ia_mean_24 > 0
        arrays_mo = [np.where(ever_irr, a, np.nan) for a in arrays_mo]
        out_tif = staging_dir / "historical_monthly_clim_0p05deg" / f"mdb_hist_clim_m{mo:02d}_{month_labels[mo]}.tif"
        write_cog(arrays_mo, mo_b_names, out_tif, tf_silo)
        # Order chronologically within a synthetic irrigation season (2000-09..2001-04)
        yr_syn = 2000 if mo >= 9 else 2001
        manifest["images"].append(
            {
                "local_path": str(out_tif),
                "gcs_blob": f"cogs/historical_monthly_clim_0p05deg/{out_tif.name}",
                "asset_id": f"{mo_col_id}/m{mi + 1:02d}_{month_labels[mo]}",
                "bands": mo_bands,
                "start_time": f"{yr_syn}-{mo:02d}-01T00:00:00Z",
                "categorical": False,
                "properties": {
                    "month": int(mo),
                    "season_order": int(mi + 1),
                    "month_label": month_labels[mo],
                },
            }
        )

    # 3. Static Historical Summary & Per-Cell 24-Yr Trend (1 image at 0.05 deg)
    ever_irr = ia_mean_24 > 0
    sen_slope = np.full((SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    mk_pval = np.full((SILO_H, SILO_W_N), np.nan, dtype=np.float32)
    x_yr = np.arange(2001, 2025, dtype=np.float64)
    rr, cc = np.nonzero(ever_irr)
    for r, c in zip(rr, cc):
        y = seas_iwu_all[:, r, c].astype(np.float64)
        ok = np.isfinite(y)
        if ok.sum() >= 10:
            res_ts = theilslopes(y[ok], x_yr[ok])
            _, pval = kendalltau(x_yr[ok], y[ok])
            sen_slope[r, c] = float(res_ts.slope)
            mk_pval[r, c] = float(pval) if np.isfinite(pval) else 1.0

    # Treat un-irrigated season in a sometimes-irrigated cell as 0 for 24-yr mean volume
    iwu_zero_fill = np.where(np.isfinite(seas_iwu_all), seas_iwu_all, 0.0)
    ref_zero_fill = np.where(np.isfinite(seas_ref_all), seas_ref_all, 0.0)
    mean_iwu_24 = np.where(ever_irr, np.mean(iwu_zero_fill, axis=0), np.nan)
    mean_ref_24 = np.where(ever_irr, np.mean(ref_zero_fill, axis=0), np.nan)
    mean_bias_24 = mean_iwu_24 - mean_ref_24

    static_bands = [
        ("mean_irrigated_area_km2", "MEAN"),
        ("hist_mean_iwu_gl", "MEAN"),
        ("hist_mean_ref_iwu_gl", "MEAN"),
        ("hist_mean_bias_gl", "MEAN"),
        ("hist_mean_iwr_mm", "MEAN"),
        ("hist_mean_eta_mm", "MEAN"),
        ("hist_mean_et0_mm", "MEAN"),
        ("hist_mean_rain_mm", "MEAN"),
        ("hist_mean_etof", "MEAN"),
        ("hist_iwu_sen_slope_gl_yr", "MEAN"),
        ("hist_iwu_mk_p", "MEAN"),
    ]
    static_arrs = [
        np.where(ever_irr, ia_mean_24, np.nan),
        mean_iwu_24,
        mean_ref_24,
        mean_bias_24,
        np.where(ever_irr, np.nanmean(seas_iwr_all, axis=0), np.nan),
        np.where(ever_irr, np.nanmean(seas_eta_all, axis=0), np.nan),
        np.where(ever_irr, np.nanmean(seas_et0_all, axis=0), np.nan),
        np.where(ever_irr, np.nanmean(seas_rain_all, axis=0), np.nan),
        np.where(ever_irr, np.nanmean(seas_etof_all, axis=0), np.nan),
        sen_slope,
        mk_pval,
    ]
    out_static = staging_dir / "static" / "mdb_static_historical_context_0p05deg.tif"
    write_cog(static_arrs, [b for b, _ in static_bands], out_static, tf_silo)
    manifest["images"].append(
        {
            "local_path": str(out_static),
            "gcs_blob": f"cogs/static/{out_static.name}",
            "asset_id": f"{asset_root}/static_historical_context_0p05deg",
            "bands": static_bands,
            "start_time": "2000-09-01T00:00:00Z",
            "end_time": "2024-05-01T00:00:00Z",
            "categorical": False,
            "properties": {
                "record": "WY2001-WY2024",
                "mean_basin_area_km2": round(float(np.nansum(static_arrs[0])), 2),
                "mean_basin_iwu_gl": round(float(np.nansum(static_arrs[1])), 2),
                "mean_basin_ref_iwu_gl": round(float(np.nansum(static_arrs[2])), 2),
            },
        }
    )
    print(
        f"[GEE-EXPORT] Historical 0.05-deg ready: 24 seasonal + 8 monthly + 1 static "
        f"(24-yr mean IWU = {np.nansum(mean_iwu_24):.1f} GL, Ref = {np.nansum(mean_ref_24):.1f} GL).",
        flush=True,
    )


def build_projected_and_anova_assets(
    staging_dir: Path,
    asset_root: str,
    manifest: Dict[str, list],
) -> None:
    """Export 0.25-deg projected period atlas (12), seasonal series (76), and spatial ANOVA (1)."""
    print("[GEE-EXPORT] Building 0.25-deg projected period atlas, 76-yr seasonal series, and spatial ANOVA...", flush=True)
    t0 = time.time()
    tf_cmip = from_origin(CMIP_W, CMIP_N, CMIP_RES, CMIP_RES)

    with xr.open_dataset(cfg.PROCESSED_DIR / "irrigated_area_0p25deg_annual.nc") as ds_area:
        w_mdb = ds_area["mean_irrigated_area_km2"].values.astype(np.float64)
    irr_mask = w_mdb > 0

    fp_df = pd.read_csv(cfg.RESULTS_DIR / "phenology_fp_factors_and_depths.csv")
    fp_mdb = fp_df[fp_df["region"] == "MDB"].drop_duplicates("period").set_index("period")["Fp"]
    fp_early = float(fp_mdb["Early (2001-2008)"])
    fp_late = float(fp_mdb["Late (2017-2024)"])

    with xr.open_dataset(cfg.RESULTS_DIR / "projected_spatial_period_maps.nc") as ds_ref_sp:
        ref_ens_iwu = ds_ref_sp["ens_mean_iwu_gl"].values

    # Load single-source-of-truth 76-yr daily OTTER seasonal cubes produced by src/run_projections.py
    with xr.open_dataset(cfg.PROCESSED_DIR / "projected_seasonal_cubes_0p25deg_2025_2100.nc") as ds_c:
        seasons = [int(s) for s in ds_c["season"].values]
        cube_iwu = ds_c["iwu_gl"].values.astype(np.float32)
        cube_iwr = ds_c["iwr_mm"].values.astype(np.float32)
        cube_et0 = ds_c["et0_harm_mm"].values.astype(np.float32)
        cube_rain = ds_c["rain_harm_mm"].values.astype(np.float32)
        cube_eta = ds_c["eta_harm_mm"].values.astype(np.float32)
    n_t = len(seasons)
    n_s = len(cfg.ACTIVE_SSPS)
    n_g = len(cfg.ACTIVE_GCMS)
    print(f"  [GEE-EXPORT] Loaded verified daily OTTER seasonal cubes {cube_iwu.shape} in {time.time() - t0:.1f}s.", flush=True)

    # ------------------------------------------------------------------
    # A. Projected Period Summary Atlas (12 images = 3 periods x 4 SSPs)
    # ------------------------------------------------------------------
    period_defs = [
        ("early", "Early (2025-2050)", 2025, 2050, "2024-09-01T00:00:00Z", "2050-05-01T00:00:00Z"),
        ("middle", "Middle (2051-2075)", 2051, 2075, "2050-09-01T00:00:00Z", "2075-05-01T00:00:00Z"),
        ("late", "Late (2076-2100)", 2076, 2100, "2075-09-01T00:00:00Z", "2100-05-01T00:00:00Z"),
    ]
    s_arr = np.array(seasons)
    # Per-period per-GCM means: (3, 4, 8, H, W)
    p_iwu = np.zeros((3, n_s, n_g, CMIP_H, CMIP_W_N), dtype=np.float64)
    p_iwr = np.zeros((3, n_s, n_g, CMIP_H, CMIP_W_N), dtype=np.float64)
    p_et0 = np.zeros((3, n_s, n_g, CMIP_H, CMIP_W_N), dtype=np.float64)
    p_rain = np.zeros((3, n_s, n_g, CMIP_H, CMIP_W_N), dtype=np.float64)
    p_eta = np.zeros((3, n_s, n_g, CMIP_H, CMIP_W_N), dtype=np.float64)

    for pi, (_, _, y0, y1, _, _) in enumerate(period_defs):
        sel = (s_arr >= y0) & (s_arr <= y1)
        p_iwu[pi] = np.mean(cube_iwu[sel], axis=0)
        p_iwr[pi] = np.mean(cube_iwr[sel], axis=0)
        p_et0[pi] = np.mean(cube_et0[sel], axis=0)
        p_rain[pi] = np.mean(cube_rain[sel], axis=0)
        p_eta[pi] = np.mean(cube_eta[sel], axis=0)

    ens_iwu = np.mean(p_iwu, axis=2)  # (3, 4, H, W)
    # Single-source-of-truth assertion against results/projected_spatial_period_maps.nc
    max_diff = float(np.nanmax(np.abs(ens_iwu - ref_ens_iwu)))
    assert max_diff < 1e-4, f"Period ensemble IWU mismatch vs NetCDF: max_diff={max_diff}"
    print(f"  [GEE-EXPORT] Verified period ensemble maps against NetCDF (max abs diff = {max_diff:.2e} GL).", flush=True)

    ens_sd = np.std(p_iwu, axis=2, ddof=1)
    ens_min = np.min(p_iwu, axis=2)
    ens_max = np.max(p_iwu, axis=2)
    ens_iwr = np.mean(p_iwr, axis=2)
    ens_et0 = np.mean(p_et0, axis=2)
    ens_rain = np.mean(p_rain, axis=2)
    ens_eta = np.mean(p_eta, axis=2)

    gcm_delta_iwu = p_iwu - p_iwu[0:1]
    ens_delta_iwu = ens_iwu - ens_iwu[0:1]
    ens_delta_pct = np.where(ens_iwu[0:1] > 0, 100.0 * ens_delta_iwu / ens_iwu[0:1], np.nan)
    ens_delta_iwr = ens_iwr - ens_iwr[0:1]
    ens_sign = np.sign(ens_delta_iwu)[:, :, None, :, :]
    sign_agree = np.sum((np.sign(gcm_delta_iwu) == ens_sign) & np.isfinite(gcm_delta_iwu), axis=2).astype(np.float32)
    sign_agree[:, :, ~irr_mask] = np.nan

    p_bands = [
        ("iwu_gl", "MEAN"),
        ("iwu_sd_gl", "MEAN"),
        ("iwu_min_gl", "MEAN"),
        ("iwu_max_gl", "MEAN"),
        ("iwr_mm", "MEAN"),
        ("delta_iwu_gl", "MEAN"),
        ("delta_iwu_pct", "MEAN"),
        ("delta_iwr_mm", "MEAN"),
        ("sign_agree", "MODE"),
        ("et0_harm_mm", "MEAN"),
        ("rain_harm_mm", "MEAN"),
        ("eta_harm_mm", "MEAN"),
        ("iwu_fp_early_gl", "MEAN"),
        ("iwu_fp_late_gl", "MEAN"),
        ("iwu_area_minus10_gl", "MEAN"),
        ("iwu_area_plus10_gl", "MEAN"),
    ]
    p_b_names = [b for b, _ in p_bands]
    p_col_id = f"{asset_root}/projected_period_summary_0p25deg"
    manifest["collections"].append(p_col_id)

    for pi, (p_code, p_lbl, y0, y1, ts_start, ts_end) in enumerate(period_defs):
        for si, ssp_lbl in enumerate(cfg.ACTIVE_SSPS):
            ssp_code = cfg.SSP_LABEL_TO_CODE[ssp_lbl]
            iwu_cur = ens_iwu[pi, si]
            arrs = [
                iwu_cur,
                ens_sd[pi, si],
                ens_min[pi, si],
                ens_max[pi, si],
                ens_iwr[pi, si],
                ens_delta_iwu[pi, si],
                ens_delta_pct[pi, si],
                ens_delta_iwr[pi, si],
                sign_agree[pi, si],
                ens_et0[pi, si],
                ens_rain[pi, si],
                ens_eta[pi, si],
                iwu_cur * fp_early,
                iwu_cur * fp_late,
                iwu_cur * 0.9,
                iwu_cur * 1.1,
            ]
            arrs = [np.where(irr_mask, a, np.nan) for a in arrs]
            out_tif = staging_dir / "projected_period_summary_0p25deg" / f"mdb_proj_{p_code}_{ssp_code}.tif"
            write_cog(arrs, p_b_names, out_tif, tf_cmip)
            manifest["images"].append(
                {
                    "local_path": str(out_tif),
                    "gcs_blob": f"cogs/projected_period_summary_0p25deg/{out_tif.name}",
                    "asset_id": f"{p_col_id}/{p_code}_{ssp_code}",
                    "bands": p_bands,
                    "start_time": ts_start,
                    "end_time": ts_end,
                    "categorical": False,
                    "properties": {
                        "period_code": p_code,
                        "period": p_lbl,
                        "ssp_code": ssp_code,
                        "ssp": ssp_lbl,
                        "year_start": y0,
                        "year_end": y1,
                        "basin_mean_iwu_gl": round(float(np.nansum(arrs[0])), 2),
                        "basin_delta_iwu_gl": round(float(np.nansum(arrs[5])), 2),
                    },
                }
            )

    # ------------------------------------------------------------------
    # B. Projected Annual Seasonal Ensemble Time Series (76 images, 4 SSPs)
    # ------------------------------------------------------------------
    seas_bands: List[Tuple[str, str]] = []
    for ssp_lbl in cfg.ACTIVE_SSPS:
        sc = cfg.SSP_LABEL_TO_CODE[ssp_lbl]
        for suffix in ("iwu_gl", "iwu_sd_gl", "iwr_mm", "et0_mm", "rain_mm"):
            seas_bands.append((f"{sc}_{suffix}", "MEAN"))
    seas_b_names = [b for b, _ in seas_bands]
    seas_col_id = f"{asset_root}/projected_seasonal_0p25deg"
    manifest["collections"].append(seas_col_id)

    for ti, s_yr in enumerate(seasons):
        p_code, p_lbl = _period_code(s_yr)
        arrs = []
        props = {"season": int(s_yr), "period_code": p_code, "period": p_lbl}
        for si, ssp_lbl in enumerate(cfg.ACTIVE_SSPS):
            sc = cfg.SSP_LABEL_TO_CODE[ssp_lbl]
            iwu_m = np.mean(cube_iwu[ti, si], axis=0)
            iwu_s = np.std(cube_iwu[ti, si], axis=0, ddof=1)
            iwr_m = np.mean(cube_iwr[ti, si], axis=0)
            et0_m = np.mean(cube_et0[ti, si], axis=0)
            rn_m = np.mean(cube_rain[ti, si], axis=0)
            arrs.extend([
                np.where(irr_mask, iwu_m, np.nan),
                np.where(irr_mask, iwu_s, np.nan),
                np.where(irr_mask, iwr_m, np.nan),
                np.where(irr_mask, et0_m, np.nan),
                np.where(irr_mask, rn_m, np.nan),
            ])
            props[f"{sc}_basin_iwu_gl"] = round(float(np.nansum(np.where(irr_mask, iwu_m, np.nan))), 2)

        out_tif = staging_dir / "projected_seasonal_0p25deg" / f"mdb_proj_season_{int(s_yr)}.tif"
        write_cog(arrs, seas_b_names, out_tif, tf_cmip)
        manifest["images"].append(
            {
                "local_path": str(out_tif),
                "gcs_blob": f"cogs/projected_seasonal_0p25deg/{out_tif.name}",
                "asset_id": f"{seas_col_id}/WY{int(s_yr)}",
                "bands": seas_bands,
                "start_time": f"{int(s_yr) - 1}-09-01T00:00:00Z",
                "end_time": f"{int(s_yr)}-05-01T00:00:00Z",
                "categorical": False,
                "properties": props,
            }
        )

    # ------------------------------------------------------------------
    # C. Spatial 2-Way Unbiased ANOVA Uncertainty Decomposition (1 image)
    # ------------------------------------------------------------------
    anova_bands = [
        ("early_gcm_pct", "MEAN"),
        ("early_ssp_pct", "MEAN"),
        ("early_resid_pct", "MEAN"),
        ("early_dom_src", "MODE"),
        ("middle_gcm_pct", "MEAN"),
        ("middle_ssp_pct", "MEAN"),
        ("middle_resid_pct", "MEAN"),
        ("middle_dom_src", "MODE"),
        ("late_gcm_pct", "MEAN"),
        ("late_ssp_pct", "MEAN"),
        ("late_resid_pct", "MEAN"),
        ("late_dom_src", "MODE"),
    ]
    anova_arrs = [np.full((CMIP_H, CMIP_W_N), np.nan, dtype=np.float32) for _ in anova_bands]
    rr, cc = np.nonzero(irr_mask)
    for pi in range(3):
        base_idx = pi * 4
        for r, c in zip(rr, cc):
            pg, ps, pr, dom = _unbiased_anova_per_cell(p_iwu[pi, :, :, r, c])
            anova_arrs[base_idx + 0][r, c] = pg
            anova_arrs[base_idx + 1][r, c] = ps
            anova_arrs[base_idx + 2][r, c] = pr
            anova_arrs[base_idx + 3][r, c] = float(dom) if dom > 0 else np.nan

    out_anova = staging_dir / "static" / "mdb_anova_uncertainty_0p25deg.tif"
    write_cog(anova_arrs, [b for b, _ in anova_bands], out_anova, tf_cmip)
    manifest["images"].append(
        {
            "local_path": str(out_anova),
            "gcs_blob": f"cogs/static/{out_anova.name}",
            "asset_id": f"{asset_root}/anova_uncertainty_0p25deg",
            "bands": anova_bands,
            "start_time": "2024-09-01T00:00:00Z",
            "end_time": "2100-05-01T00:00:00Z",
            "categorical": False,
            "properties": {
                "method": "Unbiased two-way ANOVA variance components (8 GCMs x 4 SSPs)",
                "dom_src_legend": "1=GCM, 2=SSP, 3=Residual/Internal",
            },
        }
    )
    print(f"[GEE-EXPORT] Projected 0.25-deg assets ready in {time.time() - t0:.1f}s.", flush=True)


def build_kg_and_phenology_assets(
    staging_dir: Path,
    asset_root: str,
    manifest: Dict[str, list],
) -> None:
    """Export 1 km Koppen-Geiger stack + 500 m MDB & 30 m Griffith-Leeton phenology COGs."""
    print("[GEE-EXPORT] Building 1 km Koppen-Geiger and 500 m / 30 m modal phenology COGs...", flush=True)
    mdb_gdf = gpd.read_file(cfg.MDB_BOUNDARY_SHP).to_crs("EPSG:4326")
    mdb_geoms = list(mdb_gdf.geometry)

    # 1. 1 km Koppen-Geiger Climate-Zone & Aridification Shift Stack (13 uint8 bands)
    kg_dir = cfg.RAW_DIR / "koppen_geiger"
    kg_specs = [
        ("kg_1991_2020", "1991_2020"),
        ("kg_2041_2070_ssp126", "2041_2070_ssp126"),
        ("kg_2041_2070_ssp245", "2041_2070_ssp245"),
        ("kg_2041_2070_ssp370", "2041_2070_ssp370"),
        ("kg_2041_2070_ssp585", "2041_2070_ssp585"),
        ("kg_2071_2099_ssp126", "2071_2099_ssp126"),
        ("kg_2071_2099_ssp245", "2071_2099_ssp245"),
        ("kg_2071_2099_ssp370", "2071_2099_ssp370"),
        ("kg_2071_2099_ssp585", "2071_2099_ssp585"),
    ]
    kg_arrs = []
    kg_bands = []
    with rasterio.open(kg_dir / "mdb_kg_1km_1991_2020.tif") as src0:
        tf_kg = src0.transform
        h_kg, w_kg = src0.height, src0.width
    inside_mdb = ~geometry_mask(mdb_geoms, out_shape=(h_kg, w_kg), transform=tf_kg, invert=False)

    rank_lut = np.zeros(32, dtype=np.int16)
    for k, v in KG_ARIDITY_RANK.items():
        rank_lut[k] = v

    raw_by_name: Dict[str, np.ndarray] = {}
    for bname, tag in kg_specs:
        with rasterio.open(kg_dir / f"mdb_kg_1km_{tag}.tif") as src:
            arr = src.read(1).astype(np.uint8)
        arr = np.where(inside_mdb, arr, 0).astype(np.uint8)
        raw_by_name[bname] = arr
        kg_arrs.append(arr)
        kg_bands.append((bname, "MODE"))

    # Add aridification shift bands (1 = unchanged, 2 = warmer/drier shift, 3 = other change; 0 = outside MDB)
    base_kg = raw_by_name["kg_1991_2020"]
    base_rank = rank_lut[np.clip(base_kg, 0, 31)]
    for sc in ("ssp126", "ssp245", "ssp370", "ssp585"):
        fut = raw_by_name[f"kg_2071_2099_{sc}"]
        fut_rank = rank_lut[np.clip(fut, 0, 31)]
        shift = np.zeros_like(base_kg, dtype=np.uint8)
        valid = inside_mdb & (base_kg > 0) & (fut > 0)
        shift[valid & (fut == base_kg)] = 1               # Unchanged
        shift[valid & (fut_rank > base_rank)] = 2         # Warmer/drier shift
        shift[valid & (fut != base_kg) & (fut_rank <= base_rank)] = 3  # Other shift
        kg_arrs.append(shift)
        kg_bands.append((f"shift_2071_2099_{sc}", "MODE"))

    out_kg = staging_dir / "static" / "mdb_koppen_geiger_1km.tif"
    write_cog(
        kg_arrs,
        [b for b, _ in kg_bands],
        out_kg,
        tf_kg,
        dtype="uint8",
        nodata=0,
        categorical=True,
    )
    manifest["images"].append(
        {
            "local_path": str(out_kg),
            "gcs_blob": f"cogs/static/{out_kg.name}",
            "asset_id": f"{asset_root}/koppen_geiger_1km",
            "bands": kg_bands,
            "start_time": "1991-01-01T00:00:00Z",
            "end_time": "2099-12-31T00:00:00Z",
            "categorical": True,
            "nodata_value": 0,
            "properties": {
                "source": "Beck et al. (2023), Scientific Data (CC BY 4.0)",
                "shift_legend": "1=Unchanged, 2=Warmer or drier shift, 3=Other shift",
            },
        }
    )

    # 2. 500 m MDB & 30 m Griffith-Leeton Modal Crop Phenology COGs
    pheno_bands = [
        ("modal_2001_2024", "MODE"),
        ("modal_2001_2008", "MODE"),
        ("modal_2009_2016", "MODE"),
        ("modal_2017_2024", "MODE"),
    ]
    for src_name, asset_name, desc in (
        ("modal_phenology_mdb_0p005deg.tif", "modal_phenology_mdb_500m", "MDB-wide 500 m CSIRO modal crop phenology"),
        ("modal_phenology_griffith_30m.tif", "modal_phenology_griffith_30m", "Griffith-Leeton 30 m CSIRO modal crop phenology"),
    ):
        src_p = cfg.PROCESSED_DIR / src_name
        with rasterio.open(src_p) as src:
            arrs = [src.read(i).astype(np.uint8) for i in range(1, 5)]
            tf = src.transform
        out_p = staging_dir / "static" / f"{asset_name}.tif"
        write_cog(arrs, [b for b, _ in pheno_bands], out_p, tf, dtype="uint8", nodata=0, categorical=True)
        manifest["images"].append(
            {
                "local_path": str(out_p),
                "gcs_blob": f"cogs/static/{out_p.name}",
                "asset_id": f"{asset_root}/{asset_name}",
                "bands": pheno_bands,
                "start_time": "2000-09-01T00:00:00Z",
                "end_time": "2024-05-01T00:00:00Z",
                "categorical": True,
                "nodata_value": 0,
                "properties": {
                    "description": desc,
                    "source": "Derived from CSIRO Collection 73785 (CC BY 4.0)",
                    "classes": "1=Cotton-like, 2=Rice-like, 3=Orchards/annual pastures, 4=Irrigated pastures, 5=Seasonal crops",
                },
            }
        )


def build_globgm_wtd_asset(
    staging_dir: Path,
    asset_root: str,
    manifest: Dict[str, list],
) -> None:
    """Export 1 km GLOBGM_CMIP6 shallow water table depth & subsidy-zone 9-band COG."""
    wtd_nc = cfg.PROCESSED_DIR / "mdb_globgm_wtd_1km.nc"
    if not wtd_nc.exists():
        print(f"[GEE-EXPORT] Skipping optional {wtd_nc.name} (not found).", flush=True)
        return
    print("[GEE-EXPORT] Building 1 km GLOBGM_CMIP6 shallow water table depth COG...", flush=True)
    with xr.open_dataset(wtd_nc) as ds:
        lats = ds["lat"].values.astype(np.float64)
        lons = ds["lon"].values.astype(np.float64)
        in_mdb = ds["mdb_mask"].values.astype(bool)
        ia = ds["ia_0p05deg_km2"].values.astype(np.float32)
        rz = ds["crop_rz_m"].values.astype(np.float32)
        w_hist = ds["wtd_historical_m"].values.astype(np.float32)
        w_126 = ds["wtd_ssp126_m"].values.astype(np.float32)
        w_370 = ds["wtd_ssp370_m"].values.astype(np.float32)
        w_585 = ds["wtd_ssp585_m"].values.astype(np.float32)

    dlat = abs(float(lats[1] - lats[0]))
    dlon = abs(float(lons[1] - lons[0]))
    tf_wtd = rasterio.transform.from_bounds(
        lons.min() - dlon / 2.0,
        lats.min() - dlat / 2.0,
        lons.max() + dlon / 2.0,
        lats.max() + dlat / 2.0,
        len(lons),
        len(lats),
    )

    def _mask_mdb(arr: np.ndarray) -> np.ndarray:
        return np.where(in_mdb & np.isfinite(arr), arr, np.nan).astype(np.float32)

    hist_m = _mask_mdb(w_hist)
    s126_m = _mask_mdb(w_126)
    s370_m = _mask_mdb(w_370)
    s585_m = _mask_mdb(w_585)
    d126_m = _mask_mdb(w_126 - w_hist)
    d370_m = _mask_mdb(w_370 - w_hist)
    d585_m = _mask_mdb(w_585 - w_hist)

    irr_ok = in_mdb & (ia > 0) & np.isfinite(w_hist) & np.isfinite(rz)
    sub_zone = np.full(w_hist.shape, np.nan, dtype=np.float32)
    sub_zone[irr_ok & (w_hist <= rz)] = 1.0
    sub_zone[irr_ok & (w_hist > rz) & (w_hist <= rz + 2.0)] = 2.0
    sub_zone[irr_ok & (w_hist > rz + 2.0) & (w_hist <= 5.0)] = 3.0
    sub_zone[irr_ok & (w_hist > 5.0)] = 4.0
    rz_irr = np.where(irr_ok, rz, np.nan).astype(np.float32)

    wtd_bands = [
        ("wtd_hist_m", "MEAN"),
        ("wtd_ssp126_m", "MEAN"),
        ("wtd_ssp370_m", "MEAN"),
        ("wtd_ssp585_m", "MEAN"),
        ("delta_wtd_ssp126_m", "MEAN"),
        ("delta_wtd_ssp370_m", "MEAN"),
        ("delta_wtd_ssp585_m", "MEAN"),
        ("subsidy_zone_irr", "MODE"),
        ("crop_rz_m", "MEAN"),
    ]
    wtd_arrs = [hist_m, s126_m, s370_m, s585_m, d126_m, d370_m, d585_m, sub_zone, rz_irr]

    out_wtd = staging_dir / "static" / "mdb_globgm_shallow_wtd_1km.tif"
    write_cog(
        wtd_arrs,
        [b for b, _ in wtd_bands],
        out_wtd,
        tf_wtd,
        dtype="float32",
        nodata=np.nan,
        categorical=False,
    )
    manifest["images"].append(
        {
            "local_path": str(out_wtd),
            "gcs_blob": f"cogs/static/{out_wtd.name}",
            "asset_id": f"{asset_root}/globgm_shallow_wtd_1km",
            "bands": wtd_bands,
            "start_time": "1960-01-01T00:00:00Z",
            "end_time": "2100-12-31T00:00:00Z",
            "categorical": False,
            "properties": {
                "description": "Derived 1 km MDB uppermost water table depth (1960-2014 & 2015-2100 CMIP6 SSPs) and irrigated shallow groundwater subsidy classes",
                "source": "GLOBGM_CMIP6 v1.1 (van Jaarsveld et al., 2026; 10.5194/esd-17-1201-2026; Yoda 10.24416/UU01-SLRFI7; CC BY 4.0)",
                "subsidy_zone_legend": "1=WTD<=rz, 2=rz<WTD<=rz+2m, 3=rz+2m<WTD<=5m, 4=WTD>5m",
            },
        }
    )


def build_vector_and_summary_tables(
    staging_dir: Path,
    asset_root: str,
    manifest: Dict[str, list],
) -> None:
    """Export MDB boundary, Griffith-Leeton focus box, and single-source-of-truth CSV tables."""
    print("[GEE-EXPORT] Building vector boundaries and exact basin summary FeatureCollection tables...", flush=True)
    vec_dir = staging_dir / "tables"
    vec_dir.mkdir(parents=True, exist_ok=True)

    # 1. MDB Boundary polygon
    mdb_gdf = gpd.read_file(cfg.MDB_BOUNDARY_SHP).to_crs("EPSG:4326")
    mdb_gdf = gpd.GeoDataFrame(
        {"name": ["Murray-Darling Basin"], "area_km2": [1058821.0]},
        geometry=[mdb_gdf.geometry.unary_union],
        crs="EPSG:4326",
    )
    mdb_zip = vec_dir / "mdb_boundary.zip"
    _write_shapefile_zip(mdb_gdf, mdb_zip, "mdb_boundary")
    manifest["tables"].append(
        {
            "local_path": str(mdb_zip),
            "gcs_blob": "tables/mdb_boundary.zip",
            "asset_id": f"{asset_root}/mdb_boundary",
            "format": "SHP_ZIP",
        }
    )

    # 2. Griffith-Leeton focus box
    w, s, e, n = cfg.GRIFFITH_LEETON_BOUNDS_4326
    gl_gdf = gpd.GeoDataFrame(
        {"name": ["Griffith-Leeton Case Study"], "ia_24yr_km2": [893.20]},
        geometry=[box(w, s, e, n)],
        crs="EPSG:4326",
    )
    gl_zip = vec_dir / "griffith_leeton_bbox.zip"
    _write_shapefile_zip(gl_gdf, gl_zip, "griffith_leeton_bbox")
    manifest["tables"].append(
        {
            "local_path": str(gl_zip),
            "gcs_blob": "tables/griffith_leeton_bbox.zip",
            "asset_id": f"{asset_root}/griffith_leeton_bbox",
            "format": "SHP_ZIP",
        }
    )

    # 3. Exact 2001-2100 Basin & KG Seasonal Summary CSV (for instant dashboard charts!)
    s1 = pd.read_csv(cfg.RESULTS_DIR / "historical_seasonal_table_s1.csv")
    val_s2 = pd.read_csv(cfg.RESULTS_DIR / "validation_iwu_annual_table_s2.csv")
    proj_mdb = pd.read_csv(cfg.RESULTS_DIR / "projected_seasonal_mdb_2025_2100.csv")
    proj_kg = pd.read_csv(cfg.RESULTS_DIR / "projected_seasonal_by_kg_2025_2100.csv")

    rows = []
    # Historical MDB (2001-2024): exact daily OTTER v1.0.1 IWU directly from Table S1
    for _, r in s1.iterrows():
        yr = int(r["season"])
        rows.append(
            {
                "region": "MDB",
                "season": yr,
                "record": "historical",
                "hist_mod_iwu_gl": round(float(r["otter_iwu_gl"]), 2),
                "hist_ref_iwu_gl": round(float(r["mdb_ref_iwu_gl"]), 2),
                "hist_area_km2": round(float(r["irrigated_area_km2"]), 2),
                "hist_et0_mm": round(float(r["et0_mm"]), 1),
                "hist_eta_mm": round(float(r["eta_mm"]), 1),
                "hist_rain_mm": round(float(r["rainfall_mm"]), 1),
                "hist_etof": round(float(r["seasonal_etof_ratio"]), 4),
                "ssp126_mean_gl": -9999.0,
                "ssp126_sd_gl": -9999.0,
                "ssp245_mean_gl": -9999.0,
                "ssp245_sd_gl": -9999.0,
                "ssp370_mean_gl": -9999.0,
                "ssp370_sd_gl": -9999.0,
                "ssp585_mean_gl": -9999.0,
                "ssp585_sd_gl": -9999.0,
            }
        )

    # Projected MDB (2025-2100)
    g_mdb = proj_mdb.groupby(["Season", "SSP"])["IWU_GL"].agg(["mean", "std"]).unstack("SSP")
    for yr in range(cfg.PROJ_SEASON_START, cfg.PROJ_SEASON_END + 1):
        rec = {
            "region": "MDB",
            "season": int(yr),
            "record": "projected",
            "hist_mod_iwu_gl": -9999.0,
            "hist_ref_iwu_gl": -9999.0,
            "hist_area_km2": 8630.47,
            "hist_et0_mm": -9999.0,
            "hist_eta_mm": -9999.0,
            "hist_rain_mm": -9999.0,
            "hist_etof": -9999.0,
        }
        for ssp_lbl in cfg.ACTIVE_SSPS:
            sc = cfg.SSP_LABEL_TO_CODE[ssp_lbl]
            rec[f"{sc}_mean_gl"] = round(float(g_mdb.loc[yr, ("mean", ssp_lbl)]), 2)
            rec[f"{sc}_sd_gl"] = round(float(g_mdb.loc[yr, ("std", ssp_lbl)]), 2)
        rows.append(rec)

    # Projected per KG zone (2025-2100)
    for z in cfg.KG_MAJOR_ZONES:
        sub_z = proj_kg[proj_kg["KG_Zone"] == z]
        g_z = sub_z.groupby(["Season", "SSP"])["IWU_GL"].agg(["mean", "std"]).unstack("SSP")
        az = float(sub_z["Area_km2"].iloc[0])
        for yr in range(cfg.PROJ_SEASON_START, cfg.PROJ_SEASON_END + 1):
            rec = {
                "region": f"KG_{z}",
                "season": int(yr),
                "record": "projected",
                "hist_mod_iwu_gl": -9999.0,
                "hist_ref_iwu_gl": -9999.0,
                "hist_area_km2": round(az, 2),
                "hist_et0_mm": -9999.0,
                "hist_eta_mm": -9999.0,
                "hist_rain_mm": -9999.0,
                "hist_etof": -9999.0,
            }
            for ssp_lbl in cfg.ACTIVE_SSPS:
                sc = cfg.SSP_LABEL_TO_CODE[ssp_lbl]
                rec[f"{sc}_mean_gl"] = round(float(g_z.loc[yr, ("mean", ssp_lbl)]), 2)
                rec[f"{sc}_sd_gl"] = round(float(g_z.loc[yr, ("std", ssp_lbl)]), 2)
            rows.append(rec)

    seas_csv = vec_dir / "basin_summary_seasonal.csv"
    pd.DataFrame(rows).to_csv(seas_csv, index=False)
    manifest["tables"].append(
        {
            "local_path": str(seas_csv),
            "gcs_blob": "tables/basin_summary_seasonal.csv",
            "asset_id": f"{asset_root}/basin_summary_seasonal",
            "format": "CSV",
        }
    )

    # 4. Exact Period ANOVA & Summary CSV
    anova_df = pd.read_csv(cfg.RESULTS_DIR / "uncertainty_anova_summary.csv")
    anova_clean = anova_df[
        [
            "Region", "Period", "unbiased_var_gcm_pct", "unbiased_var_ssp_pct",
            "unbiased_var_int_pct", "eta2_gcm_pct", "eta2_ssp_pct", "eta2_int_pct",
            "annual_share_gcm_pct", "annual_share_ssp_pct", "annual_share_int_pct",
            "annual_share_internal_pct",
        ]
    ].copy()
    anova_clean["region_key"] = anova_clean["Region"].str.replace(":", "_", regex=False)
    anova_clean["period_order"] = anova_clean["Period"].map(
        lambda p: 1 if str(p).startswith("Early") else (2 if str(p).startswith("Middle") else 3)
    )
    anova_csv = vec_dir / "basin_summary_periods_anova.csv"
    anova_clean.to_csv(anova_csv, index=False)
    manifest["tables"].append(
        {
            "local_path": str(anova_csv),
            "gcs_blob": "tables/basin_summary_periods_anova.csv",
            "asset_id": f"{asset_root}/basin_summary_periods_anova",
            "format": "CSV",
        }
    )


def export_all_gee_assets() -> Path:
    t0 = time.time()
    staging_dir = cfg.GEE_STAGING_DIR
    staging_dir.mkdir(parents=True, exist_ok=True)
    asset_root = cfg.GEE_ASSET_ROOT

    manifest: Dict[str, object] = {
        "project": cfg.resolve_ee_project(),
        "gcs_bucket": cfg.GCS_STAGING_BUCKET,
        "asset_root": asset_root,
        "collections": [],
        "images": [],
        "tables": [],
    }

    build_historical_assets(staging_dir, asset_root, manifest)
    build_projected_and_anova_assets(staging_dir, asset_root, manifest)
    build_kg_and_phenology_assets(staging_dir, asset_root, manifest)
    build_globgm_wtd_asset(staging_dir, asset_root, manifest)
    build_vector_and_summary_tables(staging_dir, asset_root, manifest)

    manifest_path = staging_dir / "gee_asset_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    total_mb = sum(
        Path(x["local_path"]).stat().st_size
        for x in (manifest["images"] + manifest["tables"])
    ) / 1e6
    print(
        f"\n[GEE-EXPORT] Complete in {time.time() - t0:.1f}s | "
        f"{len(manifest['collections'])} collections, {len(manifest['images'])} images, "
        f"{len(manifest['tables'])} tables ({total_mb:.2f} MB total) -> {manifest_path}",
        flush=True,
    )
    return manifest_path


if __name__ == "__main__":
    export_all_gee_assets()
