# `src/gee/`: Google Earth Engine Pipeline and Explorer App

**Live Explorer App:** [https://mdb-iwu.projects.earthengine.app/view/explorer](https://mdb-iwu.projects.earthengine.app/view/explorer)  
**Google Cloud Project:** `mdb-iwu`  
**GCS Staging Bucket:** `gs://mdb-iwu-staging/`  
**Public Earth Engine Asset Root:** `projects/mdb-iwu/assets`  
**Explorer App Script:** `src/gee/mdb_iwu_explorer.js`

The interactive Explorer App is published live at [https://mdb-iwu.projects.earthengine.app/view/explorer](https://mdb-iwu.projects.earthengine.app/view/explorer). Because every asset under `projects/mdb-iwu/assets` has `all_users_can_read: true`, viewers do **not** need an Earth Engine account to explore the dataset. To inspect or republish from source, paste [`mdb_iwu_explorer.js`](mdb_iwu_explorer.js) into the [Earth Engine Code Editor](https://code.earthengine.google.com/), click **Run**, then click **Apps -> Publish**.

---

## 1. Scripts in `src/gee/`

| Script | Role | Target / Output |
| :--- | :--- | :--- |
| `fetch_cmip6_gee.py` | Computes and downloads 12-month daily MDB ASCE-PM `et0_pm` (via `openet-refet-gee` + `MERIT/DEM/v1_0_3`) and `pr_mm` from GEE Main Catalog `NASA/GDDP-CMIP6` (Gorelick et al., 2017) across 2000-2100 (`historical`, `ssp245`, `ssp585`). | `data/raw/nex_gddp_daily_asce_pm/` |
| `fetch_cmip6_s3_worker.py` | Multi-process AWS Open Data S3 subsetter (`s3://nex-gddp-cmip6`, v2.0) computing 12-month daily MDB ASCE-PM `et0_pm` (via `refet.Daily` + MERIT DEM) and `pr_mm` for `ssp126` and `ssp370` (2023-2100) in identical schema to `fetch_cmip6_gee.py`. | `data/raw/nex_gddp_daily_asce_pm/` |
| `fetch_cmrset_gee.py` | Server-side 30 m GEE extraction of 12-month `TERN/AET/CMRSET_LANDSAT_V2_2` (Guerschman et al., 2022; Gorelick et al., 2017) over annual-masked CSIRO irrigated pixels across 296 months (2000-2024). | `data/processed/cmrset_eta_0p05deg_monthly_all12_2000_2024.nc` |
| `export_gee_assets.py` | Builds Cloud-Optimized GeoTIFFs (internal tiling, DEFLATE compression, overviews, exact NaN / 0 nodata) and vector/summary FeatureCollection tables covering the complete 2001-2100 dataset, cross-checked against `results/`. | `data/processed/gee_staging/` + `gee_asset_manifest.json` |
| `upload_gee_assets.py` | Uploads staged COGs and tables to `gs://mdb-iwu-staging/`, ingests into `projects/mdb-iwu/assets/` via `ee.data.startIngestion` and `ee.data.startTableIngestion` with exact named bands and per-band pyramiding policies (`MEAN` / `MODE`), waits for completion, and sets `all_users_can_read: true`. | GCS bucket + 14 public GEE assets (126 images, 4 tables) |
| `mdb_iwu_explorer.js` | Interactive Google Earth Engine App visualizing all six dataset modes (including 1 km GLOBGM_CMIP6 shallow water table depth), Linked Split-Map Swipe comparisons, Basin/KG-zone summary dashboards, and per-pixel multi-SSP / historical / monthly `ET0F` / WTD diagnostics. | [Live GEE Explorer App](https://mdb-iwu.projects.earthengine.app/view/explorer) |

---

## 2. Public Earth Engine Asset Inventory

All image assets are ingested directly with `ee.data.startIngestion` using explicit `bands` manifests, so **exact descriptive band names survive natively** (no `b1, b2, ...` renaming required) alongside per-band `MEAN` (continuous) and `MODE` (categorical) pyramiding policies.

| Asset ID (`projects/mdb-iwu/assets/...`) | Type | Count | Resolution | Key Bands / Properties |
| :--- | :--- | ---: | :--- | :--- |
| `historical_seasonal_0p05deg` | ImageCollection | 24 | 0.05 deg (~5 km) | `iwu_gl`, `iwr_mm`, `ref_iwu_gl`, `ref_iwr_mm`, `bias_iwu_gl`, `eta_mm`, `et0_mm`, `rain_mm`, `peff_mm`, `etof`, `irrigated_area_km2` (`season`: 2001-2024) |
| `historical_monthly_clim_0p05deg` | ImageCollection | 8 | 0.05 deg (~5 km) | `etof_mean`, `etof_iqr`, `eta_mm`, `et0_mm`, `rain_mm`, `peff_mm`, `iwr_mm`, `iwu_gl` (`month_label`: Sep-Apr) |
| `projected_period_summary_0p25deg` | ImageCollection | 12 | 0.25 deg (~25 km) | `iwu_gl`, `iwu_sd_gl`, `iwu_min_gl`, `iwu_max_gl`, `iwr_mm`, `delta_iwu_gl`, `delta_iwu_pct`, `delta_iwr_mm`, `sign_agree`, `et0_harm_mm`, `rain_harm_mm`, `eta_harm_mm`, `iwu_fp_early_gl`, `iwu_fp_late_gl`, `iwu_area_minus10_gl`, `iwu_area_plus10_gl` (`period_code` x `ssp_code`) |
| `projected_seasonal_0p25deg` | ImageCollection | 76 | 0.25 deg (~25 km) | 20 bands: `{ssp126,ssp245,ssp370,ssp585}_{iwu_gl,iwu_sd_gl,iwr_mm,et0_mm,rain_mm}` (`season`: 2025-2100) |
| `static_historical_context_0p05deg` | Image | 1 | 0.05 deg (~5 km) | `mean_irrigated_area_km2`, `hist_mean_iwu_gl`, `hist_mean_ref_iwu_gl`, `hist_mean_bias_gl`, `hist_mean_iwr_mm`, `hist_mean_eta_mm`, `hist_mean_et0_mm`, `hist_mean_rain_mm`, `hist_mean_etof`, `hist_iwu_sen_slope_gl_yr`, `hist_iwu_mk_p` |
| `anova_uncertainty_0p25deg` | Image | 1 | 0.25 deg (~25 km) | `{early,middle,late}_{gcm_pct,ssp_pct,resid_pct,dom_src}` (`1=GCM`, `2=SSP`, `3=Residual`) |
| `koppen_geiger_1km` | Image | 1 | 1 km (`0.01 deg`) | `kg_1991_2020`, `kg_2041_2070_{ssp}`, `kg_2071_2099_{ssp}`, `shift_2071_2099_{ssp}` (Beck et al., 2023, CC BY 4.0) |
| `modal_phenology_mdb_500m` | Image | 1 | ~500 m (`0.005 deg`) | `modal_2001_2024`, `modal_2001_2008`, `modal_2009_2016`, `modal_2017_2024` (CSIRO classes 1-5) |
| `modal_phenology_griffith_30m` | Image | 1 | 30 m | Native 30 m Griffith-Leeton `modal_2001_2024`, `modal_2001_2008`, `modal_2009_2016`, `modal_2017_2024` |
| `globgm_shallow_wtd_1km` | Image | 1 | ~1 km (`30 arcsec`) | `wtd_hist_m`, `wtd_ssp{126,370,585}_m`, `delta_wtd_ssp{126,370,585}_m`, `subsidy_zone_irr` (`1..4` vs. crop `rz`), `crop_rz_m` (GLOBGM_CMIP6 v1.1, van Jaarsveld et al., 2026, CC BY 4.0) |
| `mdb_boundary` | FeatureCollection | 1 | Vector | Murray-Darling Basin boundary polygon (MDBA, CC BY 4.0) |
| `griffith_leeton_bbox` | FeatureCollection | 1 | Vector | Griffith-Leeton Murrumbidgee case-study bounding box (`893.2 km2` IA) |
| `basin_summary_seasonal` | FeatureCollection | 404 | Table | Single-source-of-truth 2001-2024 historical & 2025-2100 8-GCM mean/SD series for MDB and all 4 KG zones |
| `basin_summary_periods_anova` | FeatureCollection | 15 | Table | Unbiased two-way ANOVA, raw eta-squared, and annual three-component shares for MDB and KG zones |

---

## 3. Explorer App Features & Scientific Safeguards

1. **Six dataset exploration modes:** Projected Future IWU (0.25 deg), Historical Observations & Validation (5 km), Spatial ANOVA Uncertainty Decomposition (0.25 deg), Crop Phenology Shifts (500 m MDB and 30 m Griffith-Leeton), Koppen-Geiger Climate Aridification (1 km), and Shallow Groundwater Water Table Depth & Subsidy Zones (1 km GLOBGM_CMIP6, 1960-2100).
2. **Low GCM sign-agreement mask (`<6/8 GCMs`):** Enabled by default on projected change layers (matching manuscript Figure 9 stippling), with an explicit toggle and per-pixel `X/8` agreement readout.
3. **Zero-centered diverging palettes:** `divergingFor(stops, lo, hi)` slices diverging color ramps symmetrically about zero so neutral white always represents 0% or 0 GL (or 0 m WTD) change even under custom or auto-fitted (`2nd-98th` percentile) display bounds.
4. **Linked Split-Map Swipe Comparison:** Drag a curtain directly across SSP1-2.6 vs. SSP5-8.5 (2076-2100), Griffith-Leeton 30 m Early (2001-2008) vs. Late (2017-2024) crop phenology, Present vs. Late SSP5-8.5 1 km Koppen-Geiger zones, Modeled OTTER vs. CSIRO Reference IWU, or 1 km Historical WTD vs. SSP5-8.5 WTD Change.
5. **Basin/KG Dashboard & Per-Pixel Inspector:** Instant exact basin and climate-zone summary charts plus click-anywhere pixel inspection (Koppen-Geiger shift, 1 km GLOBGM WTD & shallow subsidy class, multi-SSP 2025-2100 trajectories, `+/-1 SD` inter-GCM spread, 2001-2024 historical validation, and Sep-Apr `ET0F` climatology).
6. **Non-collapsible caveats:** Permanently surfaces the irrigation water use definition (synonymous with irrigation consumptive use, Ott et al., 2024), fixed 24-season footprint stress-test framing (`8,630.5 km2`), continuous daily OTTER v1.0.1 validation against CSIRO Collection 73785 (`NSE = 0.74`, bias `+246 GL` [`+7.6%`], depth `RMSD = 42.0 mm`), and 8-GCM ensemble scope (`CESM2` excluded).

---

## 4. Reproducing Upload & Verifying Assets Locally

```bash
# 1. Export full-dataset COGs and tables to data/processed/gee_staging/
python -m src.gee.export_gee_assets

# 2. Upload to gs://mdb-iwu-staging/ and ingest into GEE with public ACLs
python -m src.gee.upload_gee_assets

# 3. Verify asset counts, band names, and public ACLs
python - <<'PY'
import ee
ee.Initialize(project='mdb-iwu')
root = 'projects/mdb-iwu/assets'
for col, exp in [
    ('historical_seasonal_0p05deg', 24),
    ('historical_monthly_clim_0p05deg', 8),
    ('projected_period_summary_0p25deg', 12),
    ('projected_seasonal_0p25deg', 76),
]:
    c = ee.ImageCollection(f'{root}/{col}')
    n = c.size().getInfo()
    bands = c.first().bandNames().getInfo()
    acl = ee.data.getAssetAcl(f'{root}/{col}').get('all_users_can_read')
    print(f'{col}: n={n} (expected {exp}), bands={len(bands)}, public={acl}')
    assert n == exp and acl is True
PY
```

---

## 5. Attribution & Licensing

- **Derived Earth Engine assets & tables:** Creative Commons Attribution 4.0 International (**CC BY 4.0**).
- **Scripts (`src/gee/*.py`, `src/gee/mdb_iwu_explorer.js`):** **Apache License 2.0**.
- **Earth Engine & Upstream Citations:** Gorelick et al. (2017; GEE Main Catalog `TERN/AET/CMRSET_LANDSAT_V2_2`, `CSIRO/SLGA`, and `NASA/GDDP-CMIP6`), FAO & IIASA (2023; `10.4060/cc3823en`) and Roy, Majumdar, & Swetnam (2026; GEE Community Catalog `projects/sat-io/open-datasets/FAO/HWSD_V2_SMU`), Morton (2025, 2026; `openet-refet-gee` and `refet`), Doherty et al. (2026; OTTER v1.0.1, `10.2139/ssrn.6986440`), Grundy et al. (2015), Guerschman et al. (2022), Jeffrey et al. (2001), Pena-Arancibia et al. (2026), Thrasher et al. (2021, 2022), Beck et al. (2023), and van Jaarsveld et al. (2026; GLOBGM_CMIP6 v1.1, `10.5194/esd-17-1201-2026`, CC BY 4.0).
