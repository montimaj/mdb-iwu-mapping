"""Exact 30 m CSIRO irrigated-area, reference-IWU, phenology, KG, and OTTER soil-crop harmonisation.

Processes all 24 summer seasons (WY2001-WY2024) of CSIRO Collection 73785
(`10.25919/te6k-s377`, native 1/4800 deg EPSG:4326) with exact WGS84 geodesic
pixel areas and zero-approximation area-conservative aggregation onto:
  - 0.05 deg SILO climate grid (exact integer 240x240 block alignment)
  - 0.25 deg NEX-GDDP-CMIP6 grid (exact integer 1200x1200 block alignment)
  - 1 km Beck et al. (2023) Koppen-Geiger climate zones (1991-2020 & CMIP6 futures)
  - Griffith-Leeton sub-region (145.3E-146.7E, 35.1S-34.1S)
  - OTTER v1.0.1 SLGA soil hydraulic + crop-mix parameters on 0.05 & 0.25 deg grids
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path
from typing import Dict, List, Tuple

import geopandas as gpd
import numpy as np
import pandas as pd
from pyproj import Geod
import rasterio
from rasterio.features import geometry_mask
from rasterio.transform import from_origin
import xarray as xr

from src import config as cfg
from src import otter_wb as owb

# Exact 0.25-deg CMIP6 grid (53 x 56, N->S, W->E)
CMIP_W, CMIP_S, CMIP_E, CMIP_N = 138.5, -37.75, 152.5, -24.5
CMIP_RES = 0.25
CMIP_H, CMIP_W_N = 53, 56
CMIP_LATS = np.arange(CMIP_N - CMIP_RES / 2.0, CMIP_S, -CMIP_RES)
CMIP_LONS = np.arange(CMIP_W + CMIP_RES / 2.0, CMIP_E, CMIP_RES)

# Exact 0.05-deg SILO grid covering MDB (centres on multiples of 0.05 deg):
# SILO lats: -37.75, -37.70, ..., -24.50 (266 rows); lons: 138.50, 138.55, ..., 152.50 (281 cols)
SILO_LATS = np.round(np.arange(-24.50, -37.75 - 1e-9, -0.05), 4)  # N->S (266)
SILO_LONS = np.round(np.arange(138.50, 152.50 + 1e-9, 0.05), 4)   # W->E (281)
SILO_H, SILO_W_N = len(SILO_LATS), len(SILO_LONS)


def _compute_row_geodesic_areas_km2(transform: rasterio.Affine, height: int) -> np.ndarray:
    """Exact WGS84 geodesic area (km2) of one pixel in each latitude row."""
    geod = Geod(ellps="WGS84")
    dx = transform.a
    dy = abs(transform.e)
    areas = np.zeros(height, dtype=np.float64)
    for r in range(height):
        top = transform.f - r * dy
        bot = top - dy
        a_m2, _ = geod.polygon_area_perimeter(
            [145.0, 145.0 + dx, 145.0 + dx, 145.0],
            [bot, bot, top, top],
        )
        areas[r] = abs(a_m2) / 1e6
    return areas


def _load_kg_raster(tag: str) -> Tuple[np.ndarray, rasterio.Affine]:
    path = cfg.RAW_DIR / "koppen_geiger" / f"mdb_kg_1km_{tag}.tif"
    with rasterio.open(path) as src:
        return src.read(1), src.transform


def _map_kg_strip(
    kg_arr: np.ndarray,
    kg_tf: rasterio.Affine,
    row_lats: np.ndarray,
    col_lons: np.ndarray,
) -> np.ndarray:
    """Map 1 km KG codes onto a strip of CSIRO 30 m pixel centres (nearest 1 km cell)."""
    kr = np.floor((kg_tf.f - row_lats) / abs(kg_tf.e)).astype(np.int32)
    kc = np.floor((col_lons - kg_tf.c) / kg_tf.a).astype(np.int32)
    kr = np.clip(kr, 0, kg_arr.shape[0] - 1)
    kc = np.clip(kc, 0, kg_arr.shape[1] - 1)
    return kg_arr[kr[:, None], kc[None, :]]


def run_spatial_harmonisation() -> None:
    t0 = time.time()
    cfg.ensure_dirs()
    csiro_dir = cfg.RAW_DIR / "csiro_73785"
    out_dir = cfg.PROCESSED_DIR
    seasons = list(range(cfg.HIST_SEASON_START, cfg.HIST_SEASON_END + 1))
    n_seasons = len(seasons)

    # Open first raster to verify exact geometry
    sample_irri = csiro_dir / f"MDB_irri_{seasons[0] - 1}_{seasons[0]}_summer.tif"
    with rasterio.open(sample_irri) as src0:
        H, W = src0.height, src0.width
        tf = src0.transform
        crs = src0.crs
    assert H == 50400 and W == 67200, f"Unexpected CSIRO shape: {(H, W)}"
    assert np.isclose(tf.a, 1.0 / 4800.0) and np.isclose(tf.e, -1.0 / 4800.0)
    assert np.isclose(tf.c, 138.5) and np.isclose(tf.f, -26.5)

    print(f"[SPATIAL] Precomputing geodesic pixel areas & MDB boundary mask ({H}x{W})...", flush=True)
    row_areas = _compute_row_geodesic_areas_km2(tf, H)
    row_lats = tf.f - (np.arange(H) + 0.5) * abs(tf.e)
    col_lons = tf.c + (np.arange(W) + 0.5) * tf.a

    # Griffith-Leeton exact index bounds on CSIRO 30 m grid
    gl_w, gl_s, gl_e, gl_n = cfg.GRIFFITH_LEETON_BOUNDS_4326
    gl_r0 = int(np.searchsorted(-row_lats, -gl_n))
    gl_r1 = int(np.searchsorted(-row_lats, -gl_s))
    gl_c0 = int(np.searchsorted(col_lons, gl_w))
    gl_c1 = int(np.searchsorted(col_lons, gl_e))
    gl_h, gl_w_px = gl_r1 - gl_r0, gl_c1 - gl_c0
    print(
        f"[SPATIAL] Griffith-Leeton 30m window: rows [{gl_r0}:{gl_r1}] ({gl_h}), cols [{gl_c0}:{gl_c1}] ({gl_w_px})",
        flush=True,
    )

    # Pre-load MDB boundary geometry in EPSG:4326
    mdb_geom = list(gpd.read_file(cfg.MDB_BOUNDARY_SHP).to_crs(4326).geometry)

    # Load 1991-2020 historical KG 1 km map
    kg_hist, kg_tf = _load_kg_raster("1991_2020")

    # Precompute SILO index mapping for each CSIRO row & col (exact integer bins!)
    # SILO centres: SILO_LATS[i] = -24.50 - 0.05*i, edges [-24.50+0.025 .. -37.75-0.025]
    silo_r_idx = np.floor((-24.475 - row_lats) / 0.05).astype(np.int32)
    silo_c_idx = np.floor((col_lons - 138.475) / 0.05).astype(np.int32)
    assert silo_r_idx.min() >= 0 and silo_r_idx.max() < SILO_H
    assert silo_c_idx.min() >= 0 and silo_c_idx.max() < SILO_W_N

    # CMIP6 0.25-deg index mapping (exact 1200x1200 blocks!)
    cmip_r_idx = np.floor((-24.5 - row_lats) / 0.25).astype(np.int32)
    cmip_c_idx = np.floor((col_lons - 138.5) / 0.25).astype(np.int32)
    assert cmip_r_idx.min() == 8 and cmip_r_idx.max() == 49
    assert cmip_c_idx.min() == 0 and cmip_c_idx.max() == 55

    # Allocate annual output cubes
    silo_area = np.zeros((n_seasons, SILO_H, SILO_W_N), dtype=np.float64)
    silo_iwu_gl = np.zeros((n_seasons, SILO_H, SILO_W_N), dtype=np.float64)
    cmip_area = np.zeros((n_seasons, CMIP_H, CMIP_W_N), dtype=np.float64)
    cmip_iwu_gl = np.zeros((n_seasons, CMIP_H, CMIP_W_N), dtype=np.float64)
    cmip_area_gl_sub = np.zeros((n_seasons, CMIP_H, CMIP_W_N), dtype=np.float64)
    cmip_iwu_gl_sub = np.zeros((n_seasons, CMIP_H, CMIP_W_N), dtype=np.float64)

    # Track per-cell KG area weighting across all 24 seasons (to assign irrigated KG class to 0.25 & 0.05 deg cells)
    cmip_kg_area = np.zeros((31, CMIP_H, CMIP_W_N), dtype=np.float64)
    silo_kg_area = np.zeros((31, SILO_H, SILO_W_N), dtype=np.float64)

    # Modal phenology accumulators:
    # 0.005 deg MDB grid (24x24 CSIRO pixels -> 2100 x 2800) for clean publication Fig 2
    coarse_h, coarse_w = H // 24, W // 24
    # Counts per class (1..5) for 3 historical periods (Early, Middle, Late); total = sum of 3
    coarse_counts = np.zeros((3, 5, coarse_h, coarse_w), dtype=np.uint16)
    gl_counts = np.zeros((3, 5, gl_h, gl_w_px), dtype=np.uint8)

    # Accumulator for 24-yr mean irrigated fraction at 1 km (aligned to KG 1 km grid) for aridification transitions
    kg_mean_irr_area = np.zeros(kg_hist.shape, dtype=np.float64)

    # Pre-rasterize MDB boundary per 1200-row strip (only 42 strips, cached once!)
    print("[SPATIAL] Processing 42 latitude strips across all 24 CSIRO seasons...", flush=True)
    strip_h = 1200
    n_strips = H // strip_h  # 42 strips of 0.25 deg each

    # Collect tabular records per season
    annual_mdb_area = np.zeros(n_seasons, dtype=np.float64)
    annual_mdb_area_unclipped = np.zeros(n_seasons, dtype=np.float64)
    annual_mdb_iwu = np.zeros(n_seasons, dtype=np.float64)
    annual_gl_area = np.zeros(n_seasons, dtype=np.float64)
    annual_gl_iwu = np.zeros(n_seasons, dtype=np.float64)

    # Phenology: (n_seasons, 5) for MDB and Griffith-Leeton
    pheno_mdb_area = np.zeros((n_seasons, 5), dtype=np.float64)
    pheno_mdb_iwu = np.zeros((n_seasons, 5), dtype=np.float64)
    pheno_gl_area = np.zeros((n_seasons, 5), dtype=np.float64)
    pheno_gl_iwu = np.zeros((n_seasons, 5), dtype=np.float64)

    # KG annual: (n_seasons, 31)
    kg_ann_area = np.zeros((n_seasons, 31), dtype=np.float64)
    kg_ann_iwu = np.zeros((n_seasons, 31), dtype=np.float64)

    # Open all 48 rasters once? No, open per season inside strip loop or per strip?
    # Opening 48 files once (48 file handles << ulimit 256) lets us read 1 strip across all 24 years
    # while computing the MDB boundary mask and KG lookup ONLY ONCE per strip! That is 24x faster!
    irri_srcs = [
        rasterio.open(csiro_dir / f"MDB_irri_{y - 1}_{y}_summer.tif") for y in seasons
    ]
    wu_srcs = [
        rasterio.open(csiro_dir / f"MDB_water_use_{y - 1}_{y}_summer.tif") for y in seasons
    ]

    try:
        for s_idx in range(n_strips):
            r0 = s_idx * strip_h
            r1 = r0 + strip_h
            win = rasterio.windows.Window(0, r0, W, strip_h)
            strip_tf = rasterio.windows.transform(win, tf)

            # 1. Exact MDB boundary mask for this 1200 x 67200 strip
            in_mdb = geometry_mask(
                mdb_geom, out_shape=(strip_h, W), transform=strip_tf, invert=True
            )
            if not in_mdb.any():
                continue

            s_row_areas = row_areas[r0:r1]
            s_row_lats = row_lats[r0:r1]

            # 2. KG 1 km indices for this strip
            kr = np.clip(
                np.floor((kg_tf.f - s_row_lats) / abs(kg_tf.e)).astype(np.int32),
                0,
                kg_hist.shape[0] - 1,
            )
            kc = np.clip(
                np.floor((col_lons - kg_tf.c) / kg_tf.a).astype(np.int32),
                0,
                kg_hist.shape[1] - 1,
            )
            kg_strip = kg_hist[kr[:, None], kc[None, :]]

            # 3. Precompute SILO & CMIP indices for this strip
            s_silo_r = silo_r_idx[r0:r1]
            cmip_r = int(cmip_r_idx[r0])  # Constant across this 1200-row 0.25 deg strip!

            # Does this strip overlap Griffith-Leeton?
            gl_overlap = (r1 > gl_r0) and (r0 < gl_r1)
            if gl_overlap:
                lr0 = max(0, gl_r0 - r0)
                lr1 = min(strip_h, gl_r1 - r0)

            for yi, yr in enumerate(seasons):
                ir = irri_srcs[yi].read(1, window=win)
                irr_raw = (ir >= 1) & (ir <= 5)
                if not irr_raw.any():
                    continue

                # Unclipped area check (diagnostic only)
                annual_mdb_area_unclipped[yi] += float((irr_raw.sum(axis=1) * s_row_areas).sum())

                irr = irr_raw & in_mdb
                if not irr.any():
                    continue

                wu = wu_srcs[yi].read(1, window=win)  # uint16 mm depth

                # Extract sparse coordinates of irrigated pixels (only ~0.8% of strip -> super fast!)
                rr, cc = np.nonzero(irr)
                px_area = s_row_areas[rr]                     # km2 per irrigated pixel
                px_cls = ir[rr, cc]                           # 1..5
                px_wu_mm = wu[rr, cc].astype(np.float64)      # mm
                px_iwu_gl = px_wu_mm * px_area * 1e-3         # GL = mm * km2 * 1e-3
                px_kg = kg_strip[rr, cc]                      # 0..30

                # Basin totals
                annual_mdb_area[yi] += float(px_area.sum())
                annual_mdb_iwu[yi] += float(px_iwu_gl.sum())

                # Phenology classes 1..5
                for c_id in range(1, 6):
                    m = px_cls == c_id
                    if m.any():
                        pheno_mdb_area[yi, c_id - 1] += float(px_area[m].sum())
                        pheno_mdb_iwu[yi, c_id - 1] += float(px_iwu_gl[m].sum())

                # KG totals
                kg_ann_area[yi] += np.bincount(px_kg, weights=px_area, minlength=31)
                kg_ann_iwu[yi] += np.bincount(px_kg, weights=px_iwu_gl, minlength=31)

                # Accumulate 1 km KG irrigated footprint (mean across 24 seasons)
                kg_flat_idx = kr[rr] * kg_hist.shape[1] + kc[cc]
                kg_mean_irr_area.ravel()[kg_flat_idx] += 0.0  # ensure writeable
                np.add.at(kg_mean_irr_area, (kr[rr], kc[cc]), px_area / n_seasons)

                # Exact area-conservative aggregation to 0.25 deg CMIP6 cells
                c025 = cmip_c_idx[cc]
                cmip_area[yi, cmip_r] += np.bincount(c025, weights=px_area, minlength=CMIP_W_N)
                cmip_iwu_gl[yi, cmip_r] += np.bincount(c025, weights=px_iwu_gl, minlength=CMIP_W_N)
                # KG weights per 0.25 deg cell
                np.add.at(cmip_kg_area[:, cmip_r, :], (px_kg, c025), px_area)

                # Exact area-conservative aggregation to 0.05 deg SILO cells
                sr = s_silo_r[rr]
                sc = silo_c_idx[cc]
                flat_silo = sr * SILO_W_N + sc
                np.add.at(silo_area[yi].ravel(), flat_silo, px_area)
                np.add.at(silo_iwu_gl[yi].ravel(), flat_silo, px_iwu_gl)
                np.add.at(silo_kg_area, (px_kg, sr, sc), px_area)

                # Coarse 0.005 deg modal phenology counts (period 0: 2001-08, 1: 2009-16, 2: 2017-24)
                p_idx = 0 if yr <= 2008 else (1 if yr <= 2016 else 2)
                cr = (r0 + rr) // 24
                cc_coarse = cc // 24
                np.add.at(coarse_counts[p_idx], (px_cls - 1, cr, cc_coarse), 1)

                # Griffith-Leeton sub-region exact 30 m stats
                if gl_overlap:
                    in_gl = (rr >= lr0) & (rr < lr1) & (cc >= gl_c0) & (cc < gl_c1)
                    if in_gl.any():
                        g_area = px_area[in_gl]
                        g_iwu = px_iwu_gl[in_gl]
                        g_cls = px_cls[in_gl]
                        g_c025 = c025[in_gl]
                        annual_gl_area[yi] += float(g_area.sum())
                        annual_gl_iwu[yi] += float(g_iwu.sum())
                        cmip_area_gl_sub[yi, cmip_r] += np.bincount(
                            g_c025, weights=g_area, minlength=CMIP_W_N
                        )
                        cmip_iwu_gl_sub[yi, cmip_r] += np.bincount(
                            g_c025, weights=g_iwu, minlength=CMIP_W_N
                        )
                        for c_id in range(1, 6):
                            mg = g_cls == c_id
                            if mg.any():
                                pheno_gl_area[yi, c_id - 1] += float(g_area[mg].sum())
                                pheno_gl_iwu[yi, c_id - 1] += float(g_iwu[mg].sum())
                        # Exact 30 m Griffith-Leeton modal counts
                        gr_local = (r0 + rr[in_gl]) - gl_r0
                        gc_local = cc[in_gl] - gl_c0
                        np.add.at(gl_counts[p_idx], (g_cls - 1, gr_local, gc_local), 1)

            if (s_idx + 1) % 7 == 0 or s_idx == n_strips - 1:
                print(
                    f"[SPATIAL] Strip {s_idx + 1}/{n_strips} done ({time.time() - t0:.1f}s)",
                    flush=True,
                )
    finally:
        for s in irri_srcs + wu_srcs:
            s.close()

    # -----------------------------------------------------------------------
    # Verify exact area & volume conservation across all aggregations
    # -----------------------------------------------------------------------
    np.testing.assert_allclose(cmip_area.sum(axis=(1, 2)), annual_mdb_area, rtol=1e-10, atol=1e-6)
    np.testing.assert_allclose(silo_area.sum(axis=(1, 2)), annual_mdb_area, rtol=1e-10, atol=1e-6)
    np.testing.assert_allclose(cmip_iwu_gl.sum(axis=(1, 2)), annual_mdb_iwu, rtol=1e-10, atol=1e-6)
    np.testing.assert_allclose(silo_iwu_gl.sum(axis=(1, 2)), annual_mdb_iwu, rtol=1e-10, atol=1e-6)
    np.testing.assert_allclose(cmip_area_gl_sub.sum(axis=(1, 2)), annual_gl_area, rtol=1e-10, atol=1e-6)
    np.testing.assert_allclose(pheno_mdb_area.sum(axis=1), annual_mdb_area, rtol=1e-10, atol=1e-6)
    np.testing.assert_allclose(kg_ann_area.sum(axis=1), annual_mdb_area, rtol=1e-10, atol=1e-6)
    print("[SPATIAL] Exact area & volume conservation assertions PASSED (1e-10 rel tol).", flush=True)

    # -----------------------------------------------------------------------
    # 1. Save annual MDB & Griffith-Leeton summary CSV
    # -----------------------------------------------------------------------
    ann_df = pd.DataFrame(
        {
            "season": seasons,
            "mdb_irrigated_area_km2": annual_mdb_area,
            "mdb_irrigated_area_unclipped_km2": annual_mdb_area_unclipped,
            "mdb_ref_iwu_gl": annual_mdb_iwu,
            "mdb_ref_iwu_depth_mm": np.where(
                annual_mdb_area > 0, annual_mdb_iwu / annual_mdb_area * 1e3, np.nan
            ),
            "griffith_leeton_area_km2": annual_gl_area,
            "griffith_leeton_ref_iwu_gl": annual_gl_iwu,
            "griffith_leeton_ref_iwu_depth_mm": np.where(
                annual_gl_area > 0, annual_gl_iwu / annual_gl_area * 1e3, np.nan
            ),
        }
    )
    ann_df.to_csv(out_dir / "csiro_annual_summary_2001_2024.csv", index=False)

    mean_24 = ann_df["mdb_irrigated_area_km2"].mean()
    mean_15 = ann_df.loc[ann_df["season"] >= 2010, "mdb_irrigated_area_km2"].mean()
    gl_mean_24 = ann_df["griffith_leeton_area_km2"].mean()
    print(
        f"[SPATIAL] MDB mean irrigated area: 2001-2024 = {mean_24:.2f} km2 | "
        f"2010-2024 = {mean_15:.2f} km2 | Griffith-Leeton 2001-2024 = {gl_mean_24:.2f} km2",
        flush=True,
    )

    # -----------------------------------------------------------------------
    # 2. Save annual phenological breakdown CSV (MDB + Griffith-Leeton)
    # -----------------------------------------------------------------------
    p_rows = []
    for yi, yr in enumerate(seasons):
        for c_id in range(1, 6):
            for region, a_arr, w_arr, tot_a in (
                ("MDB", pheno_mdb_area, pheno_mdb_iwu, annual_mdb_area[yi]),
                ("Griffith-Leeton", pheno_gl_area, pheno_gl_iwu, annual_gl_area[yi]),
            ):
                a_c = a_arr[yi, c_id - 1]
                w_c = w_arr[yi, c_id - 1]
                p_rows.append(
                    {
                        "region": region,
                        "season": yr,
                        "class_id": c_id,
                        "class_name": cfg.CSIRO_IRRIGATED_CLASSES[c_id],
                        "area_km2": a_c,
                        "area_proportion": a_c / tot_a if tot_a > 0 else 0.0,
                        "ref_iwu_gl": w_c,
                        "ref_iwu_depth_mm": (w_c / a_c * 1e3) if a_c > 0 else np.nan,
                    }
                )
    pd.DataFrame(p_rows).to_csv(out_dir / "csiro_phenology_annual_2001_2024.csv", index=False)

    # -----------------------------------------------------------------------
    # 3. Save annual KG breakdown CSV + 2041-2070 / 2071-2099 aridification table
    # -----------------------------------------------------------------------
    kg_rows = []
    for yi, yr in enumerate(seasons):
        for code in range(1, 31):
            a_k = kg_ann_area[yi, code]
            if a_k <= 0:
                continue
            raw_lbl = cfg.KG_CODE_TO_LABEL.get(code, f"KG_{code}")
            grp_lbl = cfg.KG_MINOR_MERGE_MAP.get(raw_lbl, raw_lbl)
            w_k = kg_ann_iwu[yi, code]
            kg_rows.append(
                {
                    "season": yr,
                    "kg_code": code,
                    "kg_raw": raw_lbl,
                    "kg_group": grp_lbl,
                    "area_km2": a_k,
                    "area_pct": 100.0 * a_k / annual_mdb_area[yi],
                    "ref_iwu_gl": w_k,
                    "ref_iwu_depth_mm": w_k / a_k * 1e3,
                }
            )
    pd.DataFrame(kg_rows).to_csv(out_dir / "csiro_kg_annual_2001_2024.csv", index=False)

    # Future KG aridification over the 24-yr mean irrigated footprint (1 km)
    irr_mask_1km = kg_mean_irr_area > 0
    total_1km_area = float(kg_mean_irr_area.sum())
    assert np.isclose(total_1km_area, mean_24, rtol=1e-6)
    trans_rows = []
    for period in ("2041_2070", "2071_2099"):
        for ssp_code, ssp_lbl in cfg.SSP_CODE_TO_LABEL.items():
            kg_fut, _ = _load_kg_raster(f"{period}_{ssp_code}")
            h_codes = kg_hist[irr_mask_1km]
            f_codes = kg_fut[irr_mask_1km]
            w_1km = kg_mean_irr_area[irr_mask_1km]
            for hc in np.unique(h_codes):
                for fc in np.unique(f_codes[h_codes == hc]):
                    m = (h_codes == hc) & (f_codes == fc)
                    a_km2 = float(w_1km[m].sum())
                    h_lbl = cfg.KG_CODE_TO_LABEL.get(int(hc), f"KG_{hc}")
                    f_lbl = cfg.KG_CODE_TO_LABEL.get(int(fc), f"KG_{fc}")
                    trans_rows.append(
                        {
                            "future_period": period.replace("_", "-"),
                            "SSP": ssp_lbl,
                            "from_kg": h_lbl,
                            "to_kg": f_lbl,
                            "shifted": h_lbl != f_lbl,
                            "area_km2": a_km2,
                            "area_pct_of_mdb_irrigated": 100.0 * a_km2 / total_1km_area,
                        }
                    )
    pd.DataFrame(trans_rows).to_csv(out_dir / "kg_aridification_transitions.csv", index=False)

    # -----------------------------------------------------------------------
    # 4. Save NetCDF irrigated-area grids (0.05 deg SILO & 0.25 deg CMIP6)
    # -----------------------------------------------------------------------
    # Dominant irrigated KG code per cell (weighted by 24-yr irrigated area)
    silo_dom_kg = np.argmax(silo_kg_area, axis=0).astype(np.int16)
    silo_dom_kg[silo_kg_area.sum(axis=0) <= 0] = 0
    cmip_dom_kg = np.argmax(cmip_kg_area, axis=0).astype(np.int16)
    cmip_dom_kg[cmip_kg_area.sum(axis=0) <= 0] = 0

    ds_silo = xr.Dataset(
        {
            "irrigated_area_km2": (("season", "lat", "lon"), silo_area.astype(np.float32)),
            "ref_iwu_gl": (("season", "lat", "lon"), silo_iwu_gl.astype(np.float32)),
            "mean_irrigated_area_km2": (("lat", "lon"), silo_area.mean(axis=0).astype(np.float32)),
            "dominant_kg_code": (("lat", "lon"), silo_dom_kg),
        },
        coords={"season": seasons, "lat": SILO_LATS, "lon": SILO_LONS},
        attrs={
            "description": "Exact area-conservative CSIRO Collection 73785 irrigated area and reference IWU on SILO 0.05 deg grid",
            "seasons": "2001-2024 (24 summer seasons, WY2001-WY2024)",
            "crs": "EPSG:4326",
        },
    )
    ds_silo.to_netcdf(
        out_dir / "irrigated_area_0p05deg_annual.nc",
        encoding={v: {"zlib": True, "complevel": 4} for v in ds_silo.data_vars},
    )

    ds_cmip = xr.Dataset(
        {
            "irrigated_area_km2": (("season", "lat", "lon"), cmip_area.astype(np.float32)),
            "ref_iwu_gl": (("season", "lat", "lon"), cmip_iwu_gl.astype(np.float32)),
            "mean_irrigated_area_km2": (("lat", "lon"), cmip_area.mean(axis=0).astype(np.float32)),
            "mean_irrigated_area_2010_2024_km2": (
                ("lat", "lon"),
                cmip_area[9:].mean(axis=0).astype(np.float32),
            ),
            "griffith_leeton_area_km2": (("season", "lat", "lon"), cmip_area_gl_sub.astype(np.float32)),
            "griffith_leeton_mean_area_km2": (
                ("lat", "lon"),
                cmip_area_gl_sub.mean(axis=0).astype(np.float32),
            ),
            "griffith_leeton_ref_iwu_gl": (("season", "lat", "lon"), cmip_iwu_gl_sub.astype(np.float32)),
            "dominant_kg_code": (("lat", "lon"), cmip_dom_kg),
        },
        coords={"season": seasons, "lat": CMIP_LATS, "lon": CMIP_LONS},
        attrs={
            "description": "Exact area-conservative CSIRO Collection 73785 irrigated area and reference IWU on 0.25 deg NEX-GDDP-CMIP6 grid",
            "seasons": "2001-2024 (24 summer seasons, WY2001-WY2024)",
            "crs": "EPSG:4326",
        },
    )
    ds_cmip.to_netcdf(
        out_dir / "irrigated_area_0p25deg_annual.nc",
        encoding={v: {"zlib": True, "complevel": 4} for v in ds_cmip.data_vars},
    )

    # -----------------------------------------------------------------------
    # 5. Save modal phenological GeoTIFFs for Figure 4 (MDB 0.005 deg + Griffith 30 m)
    # -----------------------------------------------------------------------
    def _modal_from_counts(counts_5hw: np.ndarray) -> np.ndarray:
        tot = counts_5hw.sum(axis=0)
        mod = (np.argmax(counts_5hw, axis=0) + 1).astype(np.uint8)
        mod[tot == 0] = 0
        return mod

    mdb_bands = [
        _modal_from_counts(coarse_counts.sum(axis=0)),
        _modal_from_counts(coarse_counts[0]),
        _modal_from_counts(coarse_counts[1]),
        _modal_from_counts(coarse_counts[2]),
    ]
    mdb_tf = from_origin(tf.c, tf.f, tf.a * 24, abs(tf.e) * 24)
    with rasterio.open(
        out_dir / "modal_phenology_mdb_0p005deg.tif",
        "w",
        driver="GTiff",
        height=coarse_h,
        width=coarse_w,
        count=4,
        dtype="uint8",
        crs="EPSG:4326",
        transform=mdb_tf,
        nodata=0,
        compress="deflate",
        tiled=True,
    ) as dst:
        for b_i, (arr, desc) in enumerate(
            zip(mdb_bands, ["Modal 2001-2024", "Modal 2001-2008", "Modal 2009-2016", "Modal 2017-2024"]),
            start=1,
        ):
            dst.write(arr, b_i)
            dst.set_band_description(b_i, desc)

    gl_bands = [
        _modal_from_counts(gl_counts.sum(axis=0)),
        _modal_from_counts(gl_counts[0]),
        _modal_from_counts(gl_counts[1]),
        _modal_from_counts(gl_counts[2]),
    ]
    gl_tf = rasterio.windows.transform(
        rasterio.windows.Window(gl_c0, gl_r0, gl_w_px, gl_h), tf
    )
    with rasterio.open(
        out_dir / "modal_phenology_griffith_30m.tif",
        "w",
        driver="GTiff",
        height=gl_h,
        width=gl_w_px,
        count=4,
        dtype="uint8",
        crs="EPSG:4326",
        transform=gl_tf,
        nodata=0,
        compress="deflate",
        tiled=True,
    ) as dst:
        for b_i, (arr, desc) in enumerate(
            zip(gl_bands, ["Modal 2001-2024", "Modal 2001-2008", "Modal 2009-2016", "Modal 2017-2024"]),
            start=1,
        ):
            dst.write(arr, b_i)
            dst.set_band_description(b_i, desc)

    print(f"[SPATIAL] Completed all CSIRO + KG harmonisation outputs in {time.time() - t0:.1f}s.", flush=True)
    build_otter_soil_crop_params()


def build_otter_soil_crop_params() -> None:
    """Derive SLGA soil hydraulic + CSIRO 5-class crop OTTER parameters on 0.05 & 0.25 deg grids.

    Combines 6-depth `CSIRO/SLGA` AWC, clay, and sand profiles (`data/raw/slga_soils/`)
    with exact 24-season irrigated-area-weighted crop phenological class shares from
    CSIRO Collection 73785 to compute per-cell `hsg`, `rz_cm`, `cn`, `aws_max_mm`, and
    `aws_u_mm` for OTTER v1.0.1.
    """
    t0 = time.time()
    out_dir = cfg.PROCESSED_DIR
    slga_dir = cfg.SLGA_SOILS_DIR
    csiro_dir = cfg.RAW_DIR / "csiro_73785"
    seasons = list(range(cfg.HIST_SEASON_START, cfg.HIST_SEASON_END + 1))

    # Aggregate 24-season per-cell 5-class irrigated areas onto 0.05 deg and 0.25 deg
    sample_irri = csiro_dir / f"MDB_irri_{seasons[0] - 1}_{seasons[0]}_summer.tif"
    with rasterio.open(sample_irri) as src0:
        H, W = src0.height, src0.width
        tf = src0.transform

    row_areas = _compute_row_geodesic_areas_km2(tf, H)
    row_lats = tf.f - (np.arange(H) + 0.5) * abs(tf.e)
    col_lons = tf.c + (np.arange(W) + 0.5) * tf.a
    silo_r_idx = np.floor((-24.475 - row_lats) / 0.05).astype(np.int32)
    silo_c_idx = np.floor((col_lons - 138.475) / 0.05).astype(np.int32)
    cmip_r_idx = np.floor((-24.5 - row_lats) / 0.25).astype(np.int32)
    cmip_c_idx = np.floor((col_lons - 138.5) / 0.25).astype(np.int32)
    mdb_geom = list(gpd.read_file(cfg.MDB_BOUNDARY_SHP).to_crs(4326).geometry)

    silo_cls_area = np.zeros((5, SILO_H, SILO_W_N), dtype=np.float64)
    cmip_cls_area = np.zeros((5, CMIP_H, CMIP_W_N), dtype=np.float64)

    strip_h = 1200
    n_strips = H // strip_h
    irri_srcs = [rasterio.open(csiro_dir / f"MDB_irri_{y - 1}_{y}_summer.tif") for y in seasons]
    try:
        for s_idx in range(n_strips):
            r0 = s_idx * strip_h
            win = rasterio.windows.Window(0, r0, W, strip_h)
            strip_tf = rasterio.windows.transform(win, tf)
            in_mdb = geometry_mask(mdb_geom, out_shape=(strip_h, W), transform=strip_tf, invert=True)
            if not in_mdb.any():
                continue
            s_row_areas = row_areas[r0 : r0 + strip_h]
            s_silo_r = silo_r_idx[r0 : r0 + strip_h]
            cmip_r = int(cmip_r_idx[r0])
            for src in irri_srcs:
                ir = src.read(1, window=win)
                irr = (ir >= 1) & (ir <= 5) & in_mdb
                if not irr.any():
                    continue
                rr, cc = np.nonzero(irr)
                pa = s_row_areas[rr]
                pc = ir[rr, cc] - 1  # 0..4
                sr = s_silo_r[rr]
                sc = silo_c_idx[cc]
                c25 = cmip_c_idx[cc]
                np.add.at(silo_cls_area, (pc, sr, sc), pa)
                np.add.at(cmip_cls_area[:, cmip_r, :], (pc, c25), pa)
    finally:
        for src in irri_srcs:
            src.close()

    # Build SLGA + crop OTTER parameter NetCDFs for both grids
    for tag, slga_fn, cls_area, lats, lons, out_fn in (
        ("0p05deg", slga_dir / "mdb_slga_soils_0p05deg.nc", silo_cls_area, SILO_LATS, SILO_LONS, out_dir / "otter_soil_crop_params_0p05deg.nc"),
        ("0p25deg", slga_dir / "mdb_slga_soils_0p25deg.nc", cmip_cls_area, CMIP_LATS, CMIP_LONS, out_dir / "otter_soil_crop_params_0p25deg.nc"),
    ):
        with xr.open_dataset(slga_fn) as ds_s:
            awc_6 = ds_s["awc_pct"].values.astype(np.float64)
            cly_100 = ds_s["clay_0_100_pct"].values.astype(np.float64)
            snd_100 = ds_s["sand_0_100_pct"].values.astype(np.float64)

        # Fill rare coastal/water-edge NaNs in SLGA with MDB median per depth layer
        for k in range(6):
            med_k = float(np.nanmedian(awc_6[k]))
            awc_6[k] = np.where(np.isfinite(awc_6[k]) & (awc_6[k] > 0), awc_6[k], med_k)
        cly_100 = np.where(np.isfinite(cly_100), cly_100, float(np.nanmedian(cly_100)))
        snd_100 = np.where(np.isfinite(snd_100), snd_100, float(np.nanmedian(snd_100)))

        hsg = owb.slga_texture_to_hsg(cly_100, snd_100)
        tot_a = cls_area.sum(axis=0)
        cls_shares = np.divide(cls_area, np.where(tot_a > 0, tot_a, 1.0)[None, :, :])
        rz_cm, cn = owb.cell_crop_otter_params(cls_shares, hsg)
        aws_max_mm = owb.slga_aws_at_depth(awc_6, owb.OTTER_MAX_PROFILE_DEPTH_CM)
        aws_u_mm = owb.slga_aws_at_depth(awc_6, rz_cm)
        aws_100_mm = owb.slga_aws_at_depth(awc_6, 100.0)
        aws_u_mm = np.minimum(aws_u_mm, aws_max_mm)

        ds_out = xr.Dataset(
            {
                "aws_max_mm": (("lat", "lon"), aws_max_mm.astype(np.float32)),
                "aws_u_mm": (("lat", "lon"), aws_u_mm.astype(np.float32)),
                "aws_100_mm": (("lat", "lon"), aws_100_mm.astype(np.float32)),
                "rz_cm": (("lat", "lon"), rz_cm.astype(np.float32)),
                "cn": (("lat", "lon"), cn.astype(np.float32)),
                "hsg": (("lat", "lon"), hsg.astype(np.int16)),
                "class_shares": (("crop_class", "lat", "lon"), cls_shares.astype(np.float32)),
            },
            coords={"crop_class": [1, 2, 3, 4, 5], "lat": lats, "lon": lons},
            attrs={
                "soil_source": "CSIRO Soil and Landscape Grid of Australia (GEE CSIRO/SLGA; Grundy et al., 2015; CC BY 4.0)",
                "crop_source": "CSIRO Collection 73785 24-season irrigated phenological class shares (2001-2024)",
                "otter_reference": "Doherty et al. (2026), https://doi.org/10.2139/ssrn.6986440",
            },
        )
        ds_out.to_netcdf(out_fn, encoding={v: {"zlib": True, "complevel": 4} for v in ds_out.data_vars})
        irr = tot_a > 0
        print(
            f"[OTTER-PARAMS] {tag}: median irrigated aws_max={np.median(aws_max_mm[irr]):.1f} mm, "
            f"aws_u={np.median(aws_u_mm[irr]):.1f} mm, rz={np.median(rz_cm[irr]):.1f} cm, "
            f"cn={np.median(cn[irr]):.1f} ({time.time() - t0:.1f}s)",
            flush=True,
        )


def main() -> int:
    parser = argparse.ArgumentParser(description="CSIRO spatial, KG, and OTTER soil-crop harmonisation.")
    parser.add_argument("--otter-params-only", action="store_true", help="Only build SLGA + CSIRO OTTER parameter grids.")
    args = parser.parse_args()
    if args.otter_params_only:
        build_otter_soil_crop_params()
    else:
        run_spatial_harmonisation()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
