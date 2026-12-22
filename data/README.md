# `data/` Directory Guide

This directory separates **committed small vector assets** from **gitignored large upstream inputs and derived processing caches**.

## Subdirectories

| Folder | Tracked in Git? | Contents and Producer |
| :--- | :--- | :--- |
| `MDB_shapefile/` | Yes | Authoritative Murray-Darling Basin boundary shapefile (MDBA, 2017/2019; `EPSG:4283`, CC BY 4.0). |
| `raw/` | No (`.gitignore`) | Downloaded upstream datasets: CSIRO Collection 73785 30 m summer rasters (`csiro_73785/`), 12-month daily SILO 5 km MDB NetCDFs (`silo_daily/`, `silo_mdb/`), 12-month daily NEX-GDDP-CMIP6 ASCE-PM `ET0` and precipitation NetCDFs (`nex_gddp_daily_asce_pm/`), CSIRO SLGA 6-depth soil rasters (`slga_soils/`), Beck et al. (2023) 1 km Koppen-Geiger rasters (`koppen_geiger/`), and FAO HWSD v2 AWC via GEE Community Catalog (`soil_awc/`). Populated reproducibly by `src/fetch_inputs.py`, `src/fetch_silo_fast.py`, `src/gee/fetch_cmip6_gee.py`, `src/gee/fetch_cmip6_s3_worker.py`, and `src/gee/fetch_cmrset_gee.py`. |
| `processed/` | No (`.gitignore`) | Intermediate NetCDFs, GeoTIFFs, 0.25-deg MERIT DEM elevation (`mdb_merit_elev_0p25deg.nc`), harmonisation parameters (`silo_qdm_harmonisation_params.nc`), area-conservative irrigated-area cubes (`irrigated_area_0p05deg_annual.nc`, `irrigated_area_0p25deg_annual.nc`), OTTER soil-crop parameters (`otter_soil_crop_params_{0p05,0p25}deg.nc`), 12-month 30 m CMRSET extractions, historical and projected OTTER cubes, GEE staging assets (`gee_staging/`), and Cloud-Optimized GeoTIFFs (`cogs/`). Populated by `src/spatial_harmonise.py`, `src/historical_validation.py`, `src/silo_harmonise.py`, `src/run_projections.py`, and `src/gee/export_gee_assets.py`. |

## Reproducibility Note

No raw third-party datasets (CSIRO, SILO, SLGA, NASA NEX-GDDP-CMIP6, CMRSET, or FAO HWSD v2) are redistributed in GitHub or Zenodo. Every upstream input is fetched reproducibly from public cloud catalogs and open portals using the scripts in [`src/`](../src/README.md).
