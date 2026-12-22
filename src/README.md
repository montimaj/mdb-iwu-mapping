# `src/` Pipeline Module Guide

All computational modules are modular, cross-platform, and orchestrated in deterministic sequence by `src/run_all.py`. Run commands from the repository root (`python3 -m src.<module>`).

## Module Inventory

| Module | Role | Primary Outputs |
| :--- | :--- | :--- |
| `config.py` | Single source of truth for paths, 8 active GCMs (`CESM2` excluded), 4 SSPs, 12-month water-balance and September-April irrigation-season calendars, OTTER parameters, Koppen-Geiger class mapping, Griffith-Leeton bounds, and GEE project configuration. | Shared constants |
| `climate_math.py` | Verified unit conversions, rain-conserving GCM calendar remapping (`360_day` / `noleap` -> Gregorian), daily ASCE-EWRI (2005, 2025) short-crop Penman-Monteith `ET0` via `refet`, 5 monthly `Peff` benchmark methods (importing `pyCropWat` v1.3.0), validation metrics, Mann-Kendall + Theil-Sen + Friedman tests, two-way ANOVA (raw `eta2`, `df`, `F`, `p`, unbiased variance components, Bosshard 4-GCM subsampling, annual 3-component internal variability), and multiplicative phenological scaling `Fp`. | Pure mathematical functions (unit-tested in `tests/test_pipeline.py`) |
| `otter_wb.py` | Continuous daily two-layer root-zone soil-water balance implementing OTTER v1.0.1 (Doherty et al., 2026; Apache 2.0) with Numba JIT acceleration, CSIRO SLGA 6-depth available water storage integration, USDA-NRCS Hydrologic Soil Group classification, CSIRO phenology-to-rooting-depth/CN mapping, and monthly soil carry-forward diagnostics. | Pure water-balance kernels |
| `plot_style.py` | Shared Nature/USGS publication figure styling: Arial-only Type 42 vector PDF export, custom Arial mathtext, CVD-safe palettes, geodesic uptick scalebar (`pyproj.Geod`), north arrow, `<6/8` GCM sign-agreement stippling, automated `check_layout()` collision checks, and `assert_arial_only_pdf()` font auditor. | Shared plotting utilities |
| `fetch_inputs.py` | Downloads CSIRO Collection 73785 30 m rasters (24 seasons, 2001-2024), SILO 5 km `monthly_rain`, Beck et al. (2023) 1 km Koppen-Geiger maps, CSIRO SLGA 6-depth soil properties via GEE Main Catalog (`CSIRO/SLGA`; Grundy et al., 2015), and FAO HWSD v2 AWC via GEE Community Catalog (`projects/sat-io/open-datasets/FAO/HWSD_V2_SMU`; Roy et al., 2026). | `data/raw/*` + SHA256 manifests |
| `fetch_silo_fast.py` | Fast exact HDF5 byte-range HTTP reader fetching 12-month daily MDB `daily_rain` and `et_short_crop` (and September-April `max_temp`, `min_temp`) from Queensland Government SILO AWS S3 (`2000-2024`). | `data/raw/silo_daily/`, `data/raw/silo_mdb/` |
| `gee/fetch_cmip6_gee.py` | Fetches 12-month daily MDB ASCE-PM `et0_pm` (via `openet-refet-gee` + MERIT DEM) and `pr_mm` (`2000-2100`, 0.25 deg) from GEE `NASA/GDDP-CMIP6` (`historical`, `ssp245`, `ssp585`). | `data/raw/nex_gddp_daily_asce_pm/` |
| `gee/fetch_cmrset_gee.py` | Server-side 30 m GEE extraction of 12-month `TERN/AET/CMRSET_LANDSAT_V2_2` (Gorelick et al., 2017) over annual-masked CSIRO irrigated pixels (`2000-2024`, 296 months). | `data/processed/cmrset_eta_0p05deg_monthly_all12_2000_2024.nc` |
| `gee/export_gee_assets.py` | Packages the full 2001-2100 OTTER dataset into Cloud-Optimized GeoTIFFs and vector/summary tables for Earth Engine (`irrigation-status-474718`). | `data/processed/gee_staging/` |
| `gee/upload_gee_assets.py` | Uploads COGs and tables to `gs://mdb-iwu-mapping-474718/` and ingests into public GEE assets under `projects/irrigation-status-474718/assets/mdb_iwu/`. | GCS + 13 public GEE assets |
| `gee/mdb_iwu_explorer.js` | Interactive Google Earth Engine Explorer App (5 dataset modes, Linked Split-Map Swipe, Basin/KG Dashboard, per-pixel charts). | Earth Engine Code Editor App |
| `spatial_harmonise.py` | Exact area-conservative aggregation of 30 m CSIRO Collection 73785 irrigated areas, reference IWU, and phenology onto 0.05 deg and 0.25 deg grids, OTTER soil/crop parameter compilation (`aws_max`, `aws_u`, `cn`), and 2071-2099 Koppen-Geiger aridification transitions. | `data/processed/irrigated_area_*.nc`, `otter_soil_crop_params_*.nc`, `csiro_*_2001_2024.csv`, `kg_aridification_transitions.csv`, modal phenology GeoTIFFs |
| `historical_validation.py` | Derives 12-month historical `ET0F` (2001-2016 calibration and 2001-2024 baseline; basin + KG zones), runs Mann-Kendall and Friedman tests, runs continuous 2000-2024 daily OTTER v1.0.1 validation at 0.05 and 0.25 deg with MAD sensitivity, and benchmarks against NWI monthly carry-forward and 5 `pyCropWat` methods. | `results/historical_*.csv`, `results/validation_*.csv`, `results/model_selection_summary.json`, `data/processed/historical_otter_0p05deg_2001_2024.nc` |
| `silo_harmonise.py` | Fits 12-month ensemble-pooled cell-mean anchored + KG-zone multiplicative Quantile Delta Mapping (QDM; Cannon et al., 2015) from daily NEX-GDDP-CMIP6 ASCE-PM `ET0` and rain to SILO over 2001-2014 and checks continuity over 2015-2024. | `data/processed/silo_qdm_harmonisation_params.nc`, `results/silo_vs_cmip6_overlap_diagnostics.csv` |
| `run_projections.py` | Runs continuous 2023-2100 daily OTTER v1.0.1 projections (20-month spin-up, zero annual reset) across 8 GCMs x 4 SSPs x 76 seasons (2025-2100), parallel ablations (CROPWAT, lumped `ET0F`, unharmonised), multi-method ANOVA (basin + KG), multiplicative `Fp` sensitivity (MDB + Griffith-Leeton), and spatial NetCDF + COG GeoTIFFs. | `results/projected_*.csv`, `results/uncertainty_anova_summary.csv`, `results/phenology_*.csv`, `results/projected_spatial_period_maps.nc`, `data/processed/projected_seasonal_cubes_0p25deg_2025_2100.nc`, `data/processed/cogs/*.tif` |
| `assemble_zenodo.py` | Packages derived tables, NetCDFs, COGs, publication figures, and clean source code into `zenodo_release/` with `MANIFEST.md` and `SHA256SUMS.txt`. | `zenodo_release/`, `MANIFEST.md` |
| `run_all.py` | Single-entry-point end-to-end pipeline orchestrator (`--with-fetch`, `--with-figures`). | Runs full workflow |

## Verification

```bash
pytest -v tests/test_pipeline.py
```
