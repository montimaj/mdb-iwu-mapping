# Changelog

All notable changes to `mdb-iwu-mapping` are documented in this file.

## [1.0.0] - 2026-12-22

### Added
- Complete cross-platform, single-entry-point Python pipeline (`src/run_all.py`) replacing legacy notebook and script fragments, with 100% reproducible cloud/portal fetching and zero reliance on local third-party archives.
- Continuous daily two-layer root-zone soil-water balance implementing OTTER v1.0.1 (Doherty et al., 2026; Apache 2.0) in `src/otter_wb.py` parameterized by 6-depth CSIRO Soil and Landscape Grid of Australia (`CSIRO/SLGA`) soil hydraulics and CSIRO Collection 73785 crop phenology (`src/spatial_harmonise.py`), automatically capturing winter moisture recharge, surface runoff, deep percolation, and in-season soil-moisture carry-forward.
- Full physical ASCE-EWRI (2005, 2025) Standardized Short-Crop Penman-Monteith `ET0` computed across 2000-2100 from all five NEX-GDDP-CMIP6 meteorological forcings (`tasmax`, `tasmin`, `rsds`, `huss`, `sfcWind`) and MERIT DEM elevation using `openet-refet-gee` v0.7.1 and `refet` v0.5.0, harmonised via 12-month ensemble-pooled SILO Quantile Delta Mapping (QDM; Cannon et al., 2015) over 2001-2014 with 2015-2024 continuity verification (`src/silo_harmonise.py`).
- Direct WGS-84 geodesic area-conservative aggregation of all 24 summer seasons (WY2001-WY2024; `8,630.47 km2` MDB; `893.20 km2` Griffith-Leeton) from 30 m CSIRO Collection 73785 onto 0.05 deg and 0.25 deg grids (`src/spatial_harmonise.py`).
- Server-side 30 m annual-masked 12-month CMRSET Landsat v2.2 extraction over GEE (`src/gee/fetch_cmrset_gee.py`), daily cloud CMIP6 extraction (`src/gee/fetch_cmip6_gee.py`), fast HDF5 byte-range 12-month SILO AWS S3 downloader (`src/fetch_silo_fast.py`), and interactive Google Earth Engine Explorer App (`src/gee/mdb_iwu_explorer.js`).
- Koppen-Geiger (Beck et al., 2023) 1 km climate-zone stratification (`BSh`, `BSk`, `Cfa`, `Cfb`), empirical promotion of KG-stratified `ET0F`, 7-method water-balance and effective-precipitation validation benchmark (OTTER daily 2-layer with MAD sensitivity, monthly CROPWAT + NWI carry-forward, and 5 `pyCropWat` v1.3.0 methods including FAO HWSD v2 AWC via GEE Community Catalog), and 0.05 vs. 0.25 deg scale consistency check (`src/historical_validation.py`).
- Multi-method ANOVA uncertainty suite (raw `eta2`, `df`/`F`/`p`, df-adjusted unbiased variance, Bosshard 4-GCM subsampling, annual 3-component internal variability) across MDB and all KG zones, strict multiplicative phenological sensitivity `Fp` for MDB and Griffith-Leeton, and Cloud-Optimized GeoTIFFs (`src/run_projections.py`).
- Complete publication figure suite (`Fig1`-`Fig12`, `FigS1`-`FigS8`, and data-driven Elsevier 2.5:1 `Graphical_Abstract`) exported as Arial-only Type 42 vector PDFs + 600 DPI PNGs with automated `check_layout()`, font audits, and auto-generated `figures/CAPTIONS.md`.
- Automated 18-test `pytest` unit and integration suite (`tests/test_pipeline.py`) and FAIR Zenodo v1.0.0 metadata (`CITATION.cff`, `.zenodo.json`, `METHODS.md`, `DATA_README.md`, `MANIFEST.md`).
