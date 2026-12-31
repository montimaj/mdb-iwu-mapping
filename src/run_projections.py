"""Phase 4: Harmonised 2025-2100 daily OTTER IWU projections, ANOVA, and phenology sensitivity.

Applies 12-month SILO Quantile Delta Mapping (`src/silo_harmonise.py`) and
12-month baseline (2001-2024) KG-stratified `ET0F` directly to the daily ASCE-PM
`NASA/GDDP-CMIP6` climate archive (`data/raw/nex_gddp_daily_asce_pm/`,
2023-2100; zero reliance on any local third-party archive), then executes
continuous 12-month daily OTTER v1.0.1 two-layer root-zone soil-water balance
(Doherty et al., 2026; CSIRO/SLGA soil hydraulics; 20-month spin-up in 2023-2024
with no annual resets) across all 8 complete GCMs x 4 SSPs x 76 seasons (2025-2100).

Produces single-source-of-truth CSVs, NetCDFs, and COG GeoTIFFs in `results/`
and `data/processed/` covering:
  - Full MDB, 4 Koppen-Geiger climate zones, and Griffith-Leeton sub-region
  - Primary daily OTTER (KG-stratified ET0F) alongside parallel ablations:
    lumped-ET0F OTTER, monthly memoryless FAO CROPWAT, and unharmonised OTTER
  - +/-10% irrigated-area sensitivity bounds
  - Two-way ANOVA (df, F, p, raw eta2, unbiased variance, Bosshard 4-GCM, annual internal)
  - Multiplicative Fp phenological sensitivity for MDB (Table 7) and Griffith-Leeton (Table S7)
  - Spatial ensemble-mean maps, inter-GCM sign-agreement counts, and 76-yr seasonal cubes
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin
import xarray as xr

from src import climate_math as cm
from src import config as cfg
from src import otter_wb as owb
from src.silo_harmonise import apply_qdm_field
from src.spatial_harmonise import CMIP_H, CMIP_LATS, CMIP_LONS, CMIP_N, CMIP_RES, CMIP_W, CMIP_W_N


def _kg_group_2d(codes: np.ndarray) -> np.ndarray:
    out = np.full(codes.shape, "", dtype=object)
    for code, lbl in cfg.KG_CODE_TO_LABEL.items():
        out[codes == code] = cfg.KG_MINOR_MERGE_MAP.get(lbl, lbl)
    return out


def _period_label(season: int) -> str:
    for lbl, (y0, y1) in cfg.FUTURE_PERIODS.items():
        if y0 <= season <= y1:
            return lbl
    raise ValueError(f"Season {season} outside configured future periods")


def _write_cog_tif(path: Path, arrays: List[np.ndarray], descriptions: List[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tf = from_origin(CMIP_W, CMIP_N, CMIP_RES, CMIP_RES)
    profile = {
        "driver": "GTiff",
        "height": CMIP_H,
        "width": CMIP_W_N,
        "count": len(arrays),
        "dtype": "float32",
        "crs": "EPSG:4326",
        "transform": tf,
        "nodata": -9999.0,
        "compress": "deflate",
        "predictor": 3,
        "tiled": True,
    }
    with rasterio.open(path, "w", **profile) as dst:
        for i, (arr, desc) in enumerate(zip(arrays, descriptions), start=1):
            clean = np.where(np.isfinite(arr), arr, -9999.0).astype(np.float32)
            dst.write(clean, i)
            dst.set_band_description(i, desc)


def compute_phenology_factors() -> Tuple[pd.DataFrame, Dict[Tuple[str, str], float]]:
    """Compute class proportions w_c,p, 2001-2024 depths d_c, and multiplicative Fp."""
    pheno = pd.read_csv(cfg.PROCESSED_DIR / "csiro_phenology_annual_2001_2024.csv")
    rows = []
    fp_lookup: Dict[Tuple[str, str], float] = {}

    for region in ("MDB", "Griffith-Leeton"):
        sub = pheno[pheno["region"] == region]
        base_cls = (
            sub.groupby("class_id")
            .agg(
                tot_area=("area_km2", "sum"),
                tot_iwu_gl=("ref_iwu_gl", "sum"),
                mean_prop=("area_proportion", "mean"),
            )
            .reindex([1, 2, 3, 4, 5])
        )
        d_c = (base_cls["tot_iwu_gl"] / base_cls["tot_area"] * 1e3).to_numpy(dtype=np.float64)
        w_base = base_cls["mean_prop"].to_numpy(dtype=np.float64)
        assert np.isclose(w_base.sum(), 1.0, atol=1e-6)

        period_defs = [("Baseline (2001-2024)", 2001, 2024)] + [
            (k, v[0], v[1]) for k, v in cfg.PHENOLOGY_PERIODS.items()
        ]
        for p_lbl, y0, y1 in period_defs:
            sp = sub[(sub["season"] >= y0) & (sub["season"] <= y1)]
            w_p = (
                sp.groupby("class_id")["area_proportion"]
                .mean()
                .reindex([1, 2, 3, 4, 5])
                .fillna(0.0)
                .to_numpy(dtype=np.float64)
            )
            assert np.isclose(w_p.sum(), 1.0, atol=1e-6)
            fp, iwu_p, iwu_b = cm.phenology_adjustment_factor(w_p, w_base, d_c)
            fp_lookup[(region, p_lbl)] = fp
            for ci in range(5):
                c_id = ci + 1
                rows.append(
                    {
                        "region": region,
                        "period": p_lbl,
                        "class_id": c_id,
                        "class_name": cfg.CSIRO_IRRIGATED_CLASSES[c_id],
                        "mean_proportion_pct": 100.0 * w_p[ci],
                        "class_depth_2001_2024_mm": d_c[ci],
                        "composition_weighted_depth_mm": iwu_p,
                        "baseline_depth_mm": iwu_b,
                        "Fp": fp,
                        "pct_change_vs_baseline": 100.0 * (fp - 1.0),
                    }
                )
    df = pd.DataFrame(rows)
    df.to_csv(cfg.RESULTS_DIR / "phenology_fp_factors_and_depths.csv", index=False)
    return df, fp_lookup


def _load_daily_gcm_ssp_2023_2100(
    gcm: str,
    ssp_code: str,
    rr_irr: np.ndarray,
    cc_irr: np.ndarray,
) -> Tuple[pd.DatetimeIndex, np.ndarray, np.ndarray]:
    """Load continuous daily (2023-01-01 to 2100-04-30) ASCE-PM `et0_pm` and `pr_mm` on full 2D grid."""
    base_dir = cfg.CMIP6_DAILY_ASCE_DIR / gcm / ssp_code
    dates_parts = []
    et0_parts = []
    pr_parts = []
    for yr in range(2023, 2101):
        p = base_dir / f"{gcm}_{ssp_code}_{yr}.nc"
        if not p.exists():
            raise FileNotFoundError(f"Missing daily ASCE-PM CMIP6 file: {p}")
        with xr.open_dataset(p, engine="netcdf4") as ds:
            t_idx = pd.to_datetime(ds["time"].values)
            if yr == 2100:
                keep = t_idx.month <= 4
                t_idx = t_idx[keep]
                e = ds["et0_pm"].values[keep].astype(np.float32)
                pr = ds["pr_mm"].values[keep].astype(np.float32)
            else:
                e = ds["et0_pm"].values.astype(np.float32)
                pr = ds["pr_mm"].values.astype(np.float32)
        dates_parts.append(t_idx)
        et0_parts.append(e)
        pr_parts.append(pr)

    all_dates = pd.DatetimeIndex(np.concatenate([d.values for d in dates_parts]))
    et0_3d = np.concatenate(et0_parts, axis=0)
    pr_3d = np.concatenate(pr_parts, axis=0)

    # Guard rare NaN edge cell using 3x3 neighbor mean
    bad_e = ~np.isfinite(et0_3d[:, rr_irr, cc_irr])
    if bad_e.any():
        for k in np.unique(np.nonzero(bad_e)[1]):
            rm, cm_i = int(rr_irr[k]), int(cc_irr[k])
            r0, r1 = max(0, rm - 1), min(CMIP_H, rm + 2)
            c0, c1 = max(0, cm_i - 1), min(CMIP_W_N, cm_i + 2)
            et0_3d[:, rm, cm_i] = np.nanmean(et0_3d[:, r0:r1, c0:c1], axis=(1, 2))
            pr_3d[:, rm, cm_i] = np.nanmean(pr_3d[:, r0:r1, c0:c1], axis=(1, 2))

    return all_dates, et0_3d, pr_3d


def run_projections() -> None:
    t0 = time.time()
    cfg.ensure_dirs()
    proc_dir = cfg.PROCESSED_DIR
    out_dir = cfg.RESULTS_DIR

    # 1. Load exact 24-season irrigated areas, KG strata, and SLGA OTTER params on 0.25 deg
    with xr.open_dataset(proc_dir / "irrigated_area_0p25deg_annual.nc") as ds_area:
        w_mdb = ds_area["mean_irrigated_area_km2"].values.astype(np.float64)
        w_gl = ds_area["griffith_leeton_mean_area_km2"].values.astype(np.float64)
        dom_kg = ds_area["dominant_kg_code"].values
    with xr.open_dataset(proc_dir / "otter_soil_crop_params_0p25deg.nc") as ds_ot:
        aws_max_2d = ds_ot["aws_max_mm"].values.astype(np.float32)
        aws_u_2d = ds_ot["aws_u_mm"].values.astype(np.float32)
        cn_2d = ds_ot["cn"].values.astype(np.float32)

    kg_2d = _kg_group_2d(dom_kg)
    irr_mask = w_mdb > 0
    rr_irr, cc_irr = np.nonzero(irr_mask)
    n_cells = len(rr_irr)
    w_cells = w_mdb[rr_irr, cc_irr]
    w_gl_cells = w_gl[rr_irr, cc_irr]
    mdb_total_area = float(w_cells.sum())
    gl_total_area = float(w_gl_cells.sum())

    aws_max_c = aws_max_2d[rr_irr, cc_irr]
    aws_u_c = aws_u_2d[rr_irr, cc_irr]
    cn_c = cn_2d[rr_irr, cc_irr]

    kg_cell_masks = {z: (kg_2d[rr_irr, cc_irr] == z) for z in cfg.KG_MAJOR_ZONES}
    kg_cell_weights = {z: np.where(kg_cell_masks[z], w_cells, 0.0) for z in cfg.KG_MAJOR_ZONES}

    # 2. Load 12-month SILO QDM harmonisation parameters
    with xr.open_dataset(proc_dir / "silo_qdm_harmonisation_params.nc") as ds_p:
        et0_gcm_mean = ds_p["et0_gcm_mean"].values.astype(np.float64)
        et0_scale = ds_p["et0_scale"].values.astype(np.float64)
        et0_q_gcm = ds_p["et0_q_gcm"].values.astype(np.float64)
        et0_q_silo = ds_p["et0_q_silo"].values.astype(np.float64)
        pr_gcm_mean = ds_p["pr_gcm_mean"].values.astype(np.float64)
        pr_scale = ds_p["pr_scale"].values.astype(np.float64)
        pr_q_gcm = ds_p["pr_q_gcm"].values.astype(np.float64)
        pr_q_silo = ds_p["pr_q_silo"].values.astype(np.float64)
        kg_idx_2d = ds_p["kg_zone_idx"].values.astype(np.int16)

    # 3. Load 2001-2024 baseline 12-month ET0F & primary model choice
    etof_df = pd.read_csv(out_dir / "historical_monthly_etof_stats.csv")
    base_etof = etof_df[etof_df["period"] == "Baseline (2001-2024)"]
    sel_info = json.loads((out_dir / "model_selection_summary.json").read_text(encoding="utf-8"))
    use_kg_primary = bool(sel_info["promote_kg_as_primary"])
    print(f"[PROJ] Primary water balance: OTTER v1.0.1 (MAD={cfg.OTTER_MAD_FRAC}) | ET0F: {sel_info['primary_model']}", flush=True)

    lumped_etof = dict(base_etof[base_etof["region"] == "MDB"].set_index("month")["mean_etof"].items())
    kg_etof_map = {
        (r["region"], int(r["month"])): float(r["mean_etof"])
        for _, r in base_etof[base_etof["region"] != "MDB"].iterrows()
    }
    etof_lump_c = np.zeros((12, n_cells), dtype=np.float32)
    etof_kg_c = np.zeros((12, n_cells), dtype=np.float32)
    for mo in cfg.ALL_MONTHS:
        mi = mo - 1
        etof_lump_c[mi] = lumped_etof[mo]
        g = np.full((CMIP_H, CMIP_W_N), lumped_etof[mo], dtype=np.float64)
        for z in cfg.KG_MAJOR_ZONES:
            if (z, mo) in kg_etof_map:
                g[kg_2d == z] = kg_etof_map[(z, mo)]
        etof_kg_c[mi] = g[rr_irr, cc_irr].astype(np.float32)

    etof_prim_c = etof_kg_c if use_kg_primary else etof_lump_c
    etof_alt_c = etof_lump_c if use_kg_primary else etof_kg_c

    seasons = list(range(cfg.PROJ_SEASON_START, cfg.PROJ_SEASON_END + 1))
    n_t = len(seasons)
    n_g = len(cfg.ACTIVE_GCMS)
    n_s = len(cfg.ACTIVE_SSPS)
    period_names = list(cfg.FUTURE_PERIODS.keys())
    p_to_idx = {p: i for i, p in enumerate(period_names)}

    # Store full 76-yr seasonal spatial cubes for single-source-of-truth GEE asset export & period maps
    cube_iwu = np.full((n_t, n_s, n_g, CMIP_H, CMIP_W_N), np.nan, dtype=np.float32)
    cube_iwr = np.full((n_t, n_s, n_g, CMIP_H, CMIP_W_N), np.nan, dtype=np.float32)
    cube_et0 = np.full((n_t, n_s, n_g, CMIP_H, CMIP_W_N), np.nan, dtype=np.float32)
    cube_rain = np.full((n_t, n_s, n_g, CMIP_H, CMIP_W_N), np.nan, dtype=np.float32)
    cube_eta = np.full((n_t, n_s, n_g, CMIP_H, CMIP_W_N), np.nan, dtype=np.float32)
    cube_peff = np.full((n_t, n_s, n_g, CMIP_H, CMIP_W_N), np.nan, dtype=np.float32)

    spatial_iwu_sum = np.zeros((3, n_s, n_g, CMIP_H, CMIP_W_N), dtype=np.float64)
    spatial_iwr_sum = np.zeros((3, n_s, n_g, CMIP_H, CMIP_W_N), dtype=np.float64)
    spatial_counts = np.zeros((3, n_s, n_g), dtype=np.int32)

    seas_rows = []
    kg_seas_rows = []

    for gi, gcm in enumerate(cfg.ACTIVE_GCMS):
        t_g = time.time()
        for si, ssp_lbl in enumerate(cfg.ACTIVE_SSPS):
            ssp_code = cfg.SSP_LABEL_TO_CODE[ssp_lbl]
            dates, et0_raw_3d, pr_raw_3d = _load_daily_gcm_ssp_2023_2100(gcm, ssp_code, rr_irr, cc_irr)
            d_yr = dates.year.values
            d_mo = dates.month.values
            d_seas = np.where(d_mo >= 9, d_yr + 1, d_yr)
            d_is_irr = np.isin(d_mo, cfg.IRRIGATION_MONTHS)
            n_days = len(dates)

            # Daily SILO QDM scaling on active irrigated cells (conserving exact monthly QDM mass!)
            et0_raw_c = et0_raw_3d[:, rr_irr, cc_irr].astype(np.float32)
            pr_raw_c = pr_raw_3d[:, rr_irr, cc_irr].astype(np.float32)
            et0_hrm_c = np.empty_like(et0_raw_c)
            pr_hrm_c = np.empty_like(pr_raw_c)

            # Also track monthly CROPWAT (no carryover) ablation for clean OTTER-vs-CROPWAT comparison
            cw_seas_iwr = np.zeros((n_t, n_cells), dtype=np.float64)

            ym_keys = d_yr * 100 + d_mo
            uniq_ym, ym_starts, ym_counts = np.unique(ym_keys, return_index=True, return_counts=True)
            for ym_val, s_idx, cnt in zip(uniq_ym, ym_starts, ym_counts):
                cy = int(ym_val // 100)
                mo = int(ym_val % 100)
                mi = mo - 1
                sl = slice(int(s_idx), int(s_idx + cnt))

                m_et0_raw_2d = np.sum(et0_raw_3d[sl], axis=0, dtype=np.float64)
                m_pr_raw_2d = np.sum(pr_raw_3d[sl], axis=0, dtype=np.float64)

                m_et0_hrm_2d = apply_qdm_field(
                    m_et0_raw_2d, et0_scale[gi, mi], et0_gcm_mean[gi, mi],
                    et0_q_gcm[gi, mi], et0_q_silo[mi], kg_idx_2d, is_precip=False,
                )
                m_pr_hrm_2d = apply_qdm_field(
                    m_pr_raw_2d, pr_scale[gi, mi], pr_gcm_mean[gi, mi],
                    pr_q_gcm[gi, mi], pr_q_silo[mi], kg_idx_2d, is_precip=True,
                )

                raw_e_c = m_et0_raw_2d[rr_irr, cc_irr]
                hrm_e_c = m_et0_hrm_2d[rr_irr, cc_irr]
                k_e = np.where(raw_e_c > 1e-6, hrm_e_c / np.maximum(raw_e_c, 1e-6), 1.0).astype(np.float32)
                et0_hrm_c[sl] = et0_raw_c[sl] * k_e[None, :]

                raw_p_c = m_pr_raw_2d[rr_irr, cc_irr]
                hrm_p_c = m_pr_hrm_2d[rr_irr, cc_irr]
                k_p = np.where(raw_p_c > 1e-6, hrm_p_c / np.maximum(raw_p_c, 1e-6), 1.0).astype(np.float32)
                pr_hrm_c[sl] = pr_raw_c[sl] * k_p[None, :]

                # Monthly CROPWAT ablation over irrigation seasons 2025..2100
                seas_y = cy + 1 if mo >= 9 else cy
                if (mo in cfg.IRRIGATION_MONTHS) and (cfg.PROJ_SEASON_START <= seas_y <= cfg.PROJ_SEASON_END):
                    ti = seas_y - cfg.PROJ_SEASON_START
                    eta_m_c = hrm_e_c * etof_prim_c[mi].astype(np.float64)
                    pe_cw_c = cm.peff_cropwat(hrm_p_c)
                    cw_seas_iwr[ti] += cm.net_iwr_mm(eta_m_c, pe_cw_c)

            # Daily predicted ETa (primary KG-stratified, alt lumped, and unharmonised)
            mo_idx_vec = d_mo - 1
            eta_prim_c = et0_hrm_c * etof_prim_c[mo_idx_vec]
            eta_alt_c = et0_hrm_c * etof_alt_c[mo_idx_vec]
            eta_unharm_c = et0_raw_c * etof_lump_c[mo_idx_vec]

            # Continuous 78-year daily OTTER v1.0.1 (2023-2024 spin-up + 2025-2100 projections, NO annual reset!)
            peff_d, etaw_d, ro_d, dperc_d, _ = owb.run_otter_cells_daily(
                pr_hrm_c, eta_prim_c, aws_max_c, aws_u_c, cn_c,
                init_dru_frac=cfg.OTTER_INIT_DRU_FRAC,
                init_drl_frac=cfg.OTTER_INIT_DRL_FRAC,
                mad_frac=cfg.OTTER_MAD_FRAC,
            )
            _, etaw_alt_d, _, _, _ = owb.run_otter_cells_daily(
                pr_hrm_c, eta_alt_c, aws_max_c, aws_u_c, cn_c,
                init_dru_frac=cfg.OTTER_INIT_DRU_FRAC,
                init_drl_frac=cfg.OTTER_INIT_DRL_FRAC,
                mad_frac=cfg.OTTER_MAD_FRAC,
            )
            _, etaw_unharm_d, _, _, _ = owb.run_otter_cells_daily(
                pr_raw_c, eta_unharm_c, aws_max_c, aws_u_c, cn_c,
                init_dru_frac=cfg.OTTER_INIT_DRU_FRAC,
                init_drl_frac=cfg.OTTER_INIT_DRL_FRAC,
                mad_frac=cfg.OTTER_MAD_FRAC,
            )

            # Aggregate daily OTTER outputs to irrigation seasons (Sep-Apr) 2025..2100
            for ti, s_yr in enumerate(seasons):
                p_lbl = _period_label(s_yr)
                pi = p_to_idx[p_lbl]
                ms = (d_seas == s_yr) & d_is_irr

                c_et0_raw = et0_raw_c[ms].sum(axis=0, dtype=np.float64)
                c_et0_hrm = et0_hrm_c[ms].sum(axis=0, dtype=np.float64)
                c_pr_raw = pr_raw_c[ms].sum(axis=0, dtype=np.float64)
                c_pr_hrm = pr_hrm_c[ms].sum(axis=0, dtype=np.float64)
                c_eta = eta_prim_c[ms].sum(axis=0, dtype=np.float64)
                c_peff = peff_d[ms].sum(axis=0, dtype=np.float64)
                c_ro = ro_d[ms].sum(axis=0, dtype=np.float64)
                c_dperc = dperc_d[ms].sum(axis=0, dtype=np.float64)
                c_iwr = etaw_d[ms].sum(axis=0, dtype=np.float64)
                c_iwr_alt = etaw_alt_d[ms].sum(axis=0, dtype=np.float64)
                c_iwr_unh = etaw_unharm_d[ms].sum(axis=0, dtype=np.float64)
                c_iwr_cw = cw_seas_iwr[ti]

                c_iwu_gl = c_iwr * w_cells * 1e-3
                mdb_iwu_gl = float(c_iwu_gl.sum())
                mean_iwr_mm = float(np.sum(c_iwr * w_cells) / mdb_total_area)
                assert np.isclose(mdb_iwu_gl, mean_iwr_mm * mdb_total_area * 1e-3, rtol=1e-6, atol=1e-6)

                # Store in spatial cubes
                cube_iwu[ti, si, gi, rr_irr, cc_irr] = c_iwu_gl.astype(np.float32)
                cube_iwr[ti, si, gi, rr_irr, cc_irr] = c_iwr.astype(np.float32)
                cube_et0[ti, si, gi, rr_irr, cc_irr] = c_et0_hrm.astype(np.float32)
                cube_rain[ti, si, gi, rr_irr, cc_irr] = c_pr_hrm.astype(np.float32)
                cube_eta[ti, si, gi, rr_irr, cc_irr] = c_eta.astype(np.float32)
                cube_peff[ti, si, gi, rr_irr, cc_irr] = c_peff.astype(np.float32)

                spatial_iwu_sum[pi, si, gi, rr_irr, cc_irr] += c_iwu_gl
                spatial_iwr_sum[pi, si, gi, rr_irr, cc_irr] += c_iwr
                spatial_counts[pi, si, gi] += 1

                mdb_iwu_alt_gl = float(np.sum(c_iwr_alt * w_cells) * 1e-3)
                mdb_iwu_unh_gl = float(np.sum(c_iwr_unh * w_cells) * 1e-3)
                mdb_iwu_cw_gl = float(np.sum(c_iwr_cw * w_cells) * 1e-3)
                gl_iwu_gl = float(np.sum(c_iwr * w_gl_cells) * 1e-3)

                seas_rows.append(
                    {
                        "GCM": gcm,
                        "SSP": ssp_lbl,
                        "Season": s_yr,
                        "Period": p_lbl,
                        "Irrigated_Area_km2": mdb_total_area,
                        "IWU_GL": mdb_iwu_gl,
                        "IWU_Minus10_GL": mdb_iwu_gl * 0.9,
                        "IWU_Plus10_GL": mdb_iwu_gl * 1.1,
                        "IWU_AltET0F_GL": mdb_iwu_alt_gl,
                        "IWU_CROPWAT_GL": mdb_iwu_cw_gl,
                        "IWU_Unharmonised_GL": mdb_iwu_unh_gl,
                        "ET0_raw_mm": float(np.sum(c_et0_raw * w_cells) / mdb_total_area),
                        "ET0_harm_mm": float(np.sum(c_et0_hrm * w_cells) / mdb_total_area),
                        "Rainfall_raw_mm": float(np.sum(c_pr_raw * w_cells) / mdb_total_area),
                        "Rainfall_harm_mm": float(np.sum(c_pr_hrm * w_cells) / mdb_total_area),
                        "ETa_harm_mm": float(np.sum(c_eta * w_cells) / mdb_total_area),
                        "Peff_harm_mm": float(np.sum(c_peff * w_cells) / mdb_total_area),
                        "Runoff_mm": float(np.sum(c_ro * w_cells) / mdb_total_area),
                        "DeepPerc_mm": float(np.sum(c_dperc * w_cells) / mdb_total_area),
                        "IWR_mm": mean_iwr_mm,
                        "Griffith_Leeton_Area_km2": gl_total_area,
                        "Griffith_Leeton_IWU_GL": gl_iwu_gl,
                        "Griffith_Leeton_IWR_mm": gl_iwu_gl / gl_total_area * 1e3,
                    }
                )

                for z in cfg.KG_MAJOR_ZONES:
                    wz = kg_cell_weights[z]
                    az = float(wz.sum())
                    if az <= 0:
                        continue
                    iwu_z = float(np.sum(c_iwr * wz) * 1e-3)
                    kg_seas_rows.append(
                        {
                            "KG_Zone": z,
                            "GCM": gcm,
                            "SSP": ssp_lbl,
                            "Season": s_yr,
                            "Period": p_lbl,
                            "Area_km2": az,
                            "IWU_GL": iwu_z,
                            "IWR_mm": iwu_z / az * 1e3,
                            "ET0_harm_mm": float(np.sum(c_et0_hrm * wz) / az),
                            "Rainfall_harm_mm": float(np.sum(c_pr_hrm * wz) / az),
                            "ETa_harm_mm": float(np.sum(c_eta * wz) / az),
                            "Peff_harm_mm": float(np.sum(c_peff * wz) / az),
                        }
                    )
        print(f"[PROJ] Finished GCM {gi + 1}/{n_g}: {gcm} ({time.time() - t_g:.1f}s | elapsed {time.time() - t0:.1f}s)", flush=True)

    seas_df = pd.DataFrame(seas_rows)
    kg_seas_df = pd.DataFrame(kg_seas_rows)
    seas_df.to_csv(out_dir / "projected_seasonal_mdb_2025_2100.csv", index=False)
    kg_seas_df.to_csv(out_dir / "projected_seasonal_by_kg_2025_2100.csv", index=False)

    # Save 76-yr seasonal spatial cube for direct reuse by GEE asset exporter (zero duplicated math!)
    xr.Dataset(
        {
            "iwu_gl": (("season", "ssp", "gcm", "lat", "lon"), cube_iwu),
            "iwr_mm": (("season", "ssp", "gcm", "lat", "lon"), cube_iwr),
            "et0_harm_mm": (("season", "ssp", "gcm", "lat", "lon"), cube_et0),
            "rain_harm_mm": (("season", "ssp", "gcm", "lat", "lon"), cube_rain),
            "eta_harm_mm": (("season", "ssp", "gcm", "lat", "lon"), cube_eta),
            "peff_harm_mm": (("season", "ssp", "gcm", "lat", "lon"), cube_peff),
        },
        coords={
            "season": seasons,
            "ssp": cfg.ACTIVE_SSPS,
            "gcm": cfg.ACTIVE_GCMS,
            "lat": CMIP_LATS,
            "lon": CMIP_LONS,
        },
        attrs={
            "description": "Single-source-of-truth 2025-2100 daily OTTER v1.0.1 seasonal cubes on 0.25-deg grid",
            "mad_frac": cfg.OTTER_MAD_FRAC,
            "primary_etof_model": sel_info["primary_model"],
        },
    ).to_netcdf(
        proc_dir / "projected_seasonal_cubes_0p25deg_2025_2100.nc",
        encoding={v: {"zlib": True, "complevel": 4} for v in ("iwu_gl", "iwr_mm", "et0_harm_mm", "rain_harm_mm", "eta_harm_mm", "peff_harm_mm")},
    )

    # 4. Period summary tables (Table 5 & Table S5) + KG period summary
    gcm_p_means = (
        seas_df.groupby(["Period", "SSP", "GCM"], sort=False)
        .agg(
            mean_iwu_gl=("IWU_GL", "mean"),
            interannual_sd_gl=("IWU_GL", lambda x: float(x.std(ddof=1))),
            mean_gl_sub_iwu_gl=("Griffith_Leeton_IWU_GL", "mean"),
            mean_alt_iwu_gl=("IWU_AltET0F_GL", "mean"),
            mean_cw_iwu_gl=("IWU_CROPWAT_GL", "mean"),
            mean_unharm_iwu_gl=("IWU_Unharmonised_GL", "mean"),
        )
        .reset_index()
    )
    gcm_p_means["interannual_cv_pct"] = 100.0 * gcm_p_means["interannual_sd_gl"] / gcm_p_means["mean_iwu_gl"]
    gcm_p_means.to_csv(out_dir / "projected_gcm_period_means_fig9.csv", index=False)

    early_lbl = period_names[0]
    early_ssp_means = gcm_p_means[gcm_p_means["Period"] == early_lbl].groupby("SSP")["mean_iwu_gl"].mean().to_dict()

    t5_rows = []
    for p_lbl in period_names:
        for ssp_lbl in cfg.ACTIVE_SSPS:
            sub = gcm_p_means[(gcm_p_means["Period"] == p_lbl) & (gcm_p_means["SSP"] == ssp_lbl)]
            mean_v = float(sub["mean_iwu_gl"].mean())
            sd_v = float(sub["mean_iwu_gl"].std(ddof=1))
            cv_v = 100.0 * sd_v / mean_v
            idx_min = sub["mean_iwu_gl"].idxmin()
            idx_max = sub["mean_iwu_gl"].idxmax()
            chg_gl = mean_v - early_ssp_means[ssp_lbl]
            chg_pct = 100.0 * chg_gl / early_ssp_means[ssp_lbl]
            t5_rows.append(
                {
                    "Period": p_lbl,
                    "SSP": ssp_lbl,
                    "Mean_IWU_GL": mean_v,
                    "Change_GL": chg_gl,
                    "Change_pct": chg_pct,
                    "Intermodel_SD_GL": sd_v,
                    "Intermodel_CV_pct": cv_v,
                    "Min_GCM": str(sub.loc[idx_min, "GCM"]),
                    "Min_GCM_GL": float(sub.loc[idx_min, "mean_iwu_gl"]),
                    "Max_GCM": str(sub.loc[idx_max, "GCM"]),
                    "Max_GCM_GL": float(sub.loc[idx_max, "mean_iwu_gl"]),
                    "Interannual_SD_GL": float(sub["interannual_sd_gl"].mean()),
                    "Interannual_CV_pct": float(sub["interannual_cv_pct"].mean()),
                    "Mean_Minus10_GL": mean_v * 0.9,
                    "Mean_Plus10_GL": mean_v * 1.1,
                    "Mean_AltET0F_GL": float(sub["mean_alt_iwu_gl"].mean()),
                    "Mean_CROPWAT_GL": float(sub["mean_cw_iwu_gl"].mean()),
                    "Mean_Unharmonised_GL": float(sub["mean_unharm_iwu_gl"].mean()),
                }
            )
    pd.DataFrame(t5_rows).to_csv(out_dir / "projected_period_summary_table5_s3.csv", index=False)

    # KG period summary
    kg_gcm_means = (
        kg_seas_df.groupby(["KG_Zone", "Period", "SSP", "GCM"], sort=False)
        .agg(mean_iwu_gl=("IWU_GL", "mean"), mean_iwr_mm=("IWR_mm", "mean"))
        .reset_index()
    )
    kg_early = kg_gcm_means[kg_gcm_means["Period"] == early_lbl].groupby(["KG_Zone", "SSP"])["mean_iwu_gl"].mean().to_dict()
    kg_p_rows = []
    for z in cfg.KG_MAJOR_ZONES:
        for p_lbl in period_names:
            for ssp_lbl in cfg.ACTIVE_SSPS:
                sub = kg_gcm_means[
                    (kg_gcm_means["KG_Zone"] == z) & (kg_gcm_means["Period"] == p_lbl) & (kg_gcm_means["SSP"] == ssp_lbl)
                ]
                mv = float(sub["mean_iwu_gl"].mean())
                sv = float(sub["mean_iwu_gl"].std(ddof=1))
                e0 = kg_early[(z, ssp_lbl)]
                kg_p_rows.append(
                    {
                        "KG_Zone": z,
                        "Period": p_lbl,
                        "SSP": ssp_lbl,
                        "Mean_IWU_GL": mv,
                        "Change_GL": mv - e0,
                        "Change_pct": 100.0 * (mv - e0) / e0,
                        "Mean_IWR_mm": float(sub["mean_iwr_mm"].mean()),
                        "Intermodel_SD_GL": sv,
                        "Intermodel_CV_pct": 100.0 * sv / mv,
                    }
                )
    pd.DataFrame(kg_p_rows).to_csv(out_dir / "projected_period_by_kg_summary.csv", index=False)

    # 5. Uncertainty ANOVA Suite (MDB + all 4 KG zones)
    anova_rows = []
    for p_lbl in period_names:
        sub_m = gcm_p_means[gcm_p_means["Period"] == p_lbl]
        a2 = cm.two_way_anova_uncertainty(sub_m, value_col="mean_iwu_gl")
        sub_ann = seas_df[seas_df["Period"] == p_lbl]
        a3 = cm.annual_three_component_anova(sub_ann, value_col="IWU_GL", year_col="Season")
        anova_rows.append(
            {
                "Region": "MDB",
                "Period": p_lbl,
                **a2,
                "annual_share_gcm_pct": a3["share_gcm_pct"],
                "annual_share_ssp_pct": a3["share_ssp_pct"],
                "annual_share_int_pct": a3["share_int_pct"],
                "annual_share_internal_pct": a3["share_internal_pct"],
                "annual_F_int_vs_internal": a3["F_int_vs_internal"],
                "annual_p_int_vs_internal": a3["p_int_vs_internal"],
            }
        )
        for z in cfg.KG_MAJOR_ZONES:
            sub_z = kg_gcm_means[(kg_gcm_means["KG_Zone"] == z) & (kg_gcm_means["Period"] == p_lbl)]
            az2 = cm.two_way_anova_uncertainty(sub_z, value_col="mean_iwu_gl")
            sub_z_ann = kg_seas_df[(kg_seas_df["KG_Zone"] == z) & (kg_seas_df["Period"] == p_lbl)]
            az3 = cm.annual_three_component_anova(sub_z_ann, value_col="IWU_GL", year_col="Season")
            anova_rows.append(
                {
                    "Region": f"KG:{z}",
                    "Period": p_lbl,
                    **az2,
                    "annual_share_gcm_pct": az3["share_gcm_pct"],
                    "annual_share_ssp_pct": az3["share_ssp_pct"],
                    "annual_share_int_pct": az3["share_int_pct"],
                    "annual_share_internal_pct": az3["share_internal_pct"],
                    "annual_F_int_vs_internal": az3["F_int_vs_internal"],
                    "annual_p_int_vs_internal": az3["p_int_vs_internal"],
                }
            )
    pd.DataFrame(anova_rows).to_csv(out_dir / "uncertainty_anova_summary.csv", index=False)

    # 6. Multiplicative Fp Phenological Sensitivity (Table 7 MDB & Table S7 Griffith-Leeton)
    _, fp_lookup = compute_phenology_factors()
    for region, col_val, out_name in (
        ("MDB", "mean_iwu_gl", "phenology_sensitivity_mdb_table6.csv"),
        ("Griffith-Leeton", "mean_gl_sub_iwu_gl", "phenology_sensitivity_griffith_table_s4.csv"),
    ):
        fp_e = fp_lookup[(region, "Early (2001-2008)")]
        fp_m = fp_lookup[(region, "Middle (2009-2016)")]
        fp_l = fp_lookup[(region, "Late (2017-2024)")]
        rows = []
        for ssp_lbl in cfg.ACTIVE_SSPS:
            for p_lbl in period_names:
                sub = gcm_p_means[(gcm_p_means["Period"] == p_lbl) & (gcm_p_means["SSP"] == ssp_lbl)]
                vals = sub[col_val].to_numpy(dtype=np.float64)
                mu_b = float(np.mean(vals))
                sd_b = float(np.std(vals, ddof=1))
                rows.append(
                    {
                        "Region": region,
                        "SSP": ssp_lbl,
                        "Period": p_lbl,
                        "Baseline_Mean_GL": mu_b,
                        "Baseline_SD_GL": sd_b,
                        "Early_Mean_GL": mu_b * fp_e,
                        "Early_SD_GL": sd_b * fp_e,
                        "Early_Delta_GL": mu_b * (fp_e - 1.0),
                        "Early_Delta_pct": 100.0 * (fp_e - 1.0),
                        "Middle_Mean_GL": mu_b * fp_m,
                        "Middle_SD_GL": sd_b * fp_m,
                        "Middle_Delta_GL": mu_b * (fp_m - 1.0),
                        "Middle_Delta_pct": 100.0 * (fp_m - 1.0),
                        "Late_Mean_GL": mu_b * fp_l,
                        "Late_SD_GL": sd_b * fp_l,
                        "Late_Delta_GL": mu_b * (fp_l - 1.0),
                        "Late_Delta_pct": 100.0 * (fp_l - 1.0),
                        "Early_minus_Late_GL": mu_b * (fp_e - fp_l),
                        "Fp_Early": fp_e,
                        "Fp_Middle": fp_m,
                        "Fp_Late": fp_l,
                    }
                )
        pd.DataFrame(rows).to_csv(out_dir / out_name, index=False)

    # 7. Spatial Ensemble Maps & Inter-GCM Sign Agreement (<6/8 stippling) + COGs
    gcm_period_iwu = spatial_iwu_sum / spatial_counts[:, :, :, None, None]
    gcm_period_iwr = spatial_iwr_sum / spatial_counts[:, :, :, None, None]
    gcm_period_iwu[:, :, :, ~irr_mask] = np.nan
    gcm_period_iwr[:, :, :, ~irr_mask] = np.nan

    ens_mean_iwu = np.mean(gcm_period_iwu, axis=2)
    ens_mean_iwr = np.mean(gcm_period_iwr, axis=2)
    gcm_delta_iwu = gcm_period_iwu - gcm_period_iwu[0:1]
    ens_delta_iwu = ens_mean_iwu - ens_mean_iwu[0:1]
    ens_delta_pct = np.where(ens_mean_iwu[0:1] > 0, 100.0 * ens_delta_iwu / ens_mean_iwu[0:1], np.nan)
    ens_sign = np.sign(ens_delta_iwu)[:, :, None, :, :]
    gcm_sign = np.sign(gcm_delta_iwu)
    sign_agree = np.sum((gcm_sign == ens_sign) & np.isfinite(gcm_delta_iwu), axis=2).astype(np.int16)
    sign_agree[:, :, ~irr_mask] = 0

    xr.Dataset(
        {
            "ens_mean_iwu_gl": (("period", "ssp", "lat", "lon"), ens_mean_iwu.astype(np.float32)),
            "ens_mean_iwr_mm": (("period", "ssp", "lat", "lon"), ens_mean_iwr.astype(np.float32)),
            "ens_delta_iwu_gl": (("period", "ssp", "lat", "lon"), ens_delta_iwu.astype(np.float32)),
            "ens_delta_iwu_pct": (("period", "ssp", "lat", "lon"), ens_delta_pct.astype(np.float32)),
            "gcm_sign_agreement": (("period", "ssp", "lat", "lon"), sign_agree),
            "irrigated_area_24yr_km2": (("lat", "lon"), w_mdb.astype(np.float32)),
        },
        coords={"period": period_names, "ssp": cfg.ACTIVE_SSPS, "lat": CMIP_LATS, "lon": CMIP_LONS},
        attrs={
            "description": "Harmonised 8-GCM daily OTTER v1.0.1 seasonal IWU period maps and inter-GCM sign agreement",
            "primary_etof_model": sel_info["primary_model"],
            "water_balance": f"OTTER v1.0.1 (SLGA soils, MAD={cfg.OTTER_MAD_FRAC})",
            "irrigated_area_window": "WY2001-WY2024 (24 seasons)",
            "crs": "EPSG:4326",
        },
    ).to_netcdf(
        out_dir / "projected_spatial_period_maps.nc",
        encoding={v: {"zlib": True, "complevel": 4} for v in ("ens_mean_iwu_gl", "ens_mean_iwr_mm", "ens_delta_iwu_gl", "ens_delta_iwu_pct", "gcm_sign_agreement", "irrigated_area_24yr_km2")},
    )

    cog_dir = proc_dir / "cogs"
    for si, ssp_lbl in enumerate(cfg.ACTIVE_SSPS):
        ssp_code = cfg.SSP_LABEL_TO_CODE[ssp_lbl]
        _write_cog_tif(
            cog_dir / f"mdb_iwu_period_summary_{ssp_code}.tif",
            [
                ens_mean_iwu[0, si],
                ens_mean_iwu[1, si],
                ens_mean_iwu[2, si],
                ens_delta_iwu[1, si],
                ens_delta_iwu[2, si],
                sign_agree[1, si].astype(np.float32),
                sign_agree[2, si].astype(np.float32),
            ],
            [
                "Early_2025_2050_IWU_GL",
                "Middle_2051_2075_IWU_GL",
                "Late_2076_2100_IWU_GL",
                "Middle_minus_Early_IWU_GL",
                "Late_minus_Early_IWU_GL",
                "Middle_GCM_Sign_Agreement_of_8",
                "Late_GCM_Sign_Agreement_of_8",
            ],
        )

    print(f"[PROJ] Completed daily OTTER Phase 4 projections, ANOVA, phenology & COGs in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    run_projections()
