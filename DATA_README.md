# Historical and CMIP6-Projected Irrigation Water Use for the Murray-Darling Basin, Australia (2001-2100)

**Zenodo Version DOI (v1.0.0):** `https://doi.org/10.5281/zenodo.25514394`  
**Source Code Repository:** `https://github.com/montimaj/mdb-iwu-mapping`  
**Companion Manuscript:** Muturi, J. W., Majumdar, S., Onyinkwa, A. O., Ndehedehe, C. E., & Kennard, M. J. (2027). *Quantifying climate uncertainty and cropping-shift sensitivity in long-term irrigation water use to support water management in semi-arid basins*. Submitted to *Journal of Environmental Management*.

---

## 1. Overview of Archived Deliverables

This deposit archives the single-source-of-truth derived historical (2001-2024) and SILO-harmonised CMIP6-projected (2025-2100) irrigation water use (IWU) datasets computed with the continuous daily two-layer root-zone soil-water balance model, **Open Tool for Tracking Effective Precipitation (OTTER v1.0.1; Doherty et al., 2026)**, and CSIRO SLGA soils, together with Koppen-Geiger climate-zone breakdowns, multi-method ANOVA uncertainty decompositions, multiplicative cropping-shift sensitivity tables, Cloud-Optimized GeoTIFFs (COGs), publication figures, and complete reproducible Python and Earth Engine source code for Australia's Murray-Darling Basin (MDB).

### Key Definitions and Data Caveats

- **IWU definition:** IWU is synonymous with irrigation consumptive use (Ott et al., 2024; `sum ET_aw x IA x 10^-3` in gigalitres [GL], `1 GL = 10^6 m3`) from continuous daily two-layer OTTER v1.0.1 water balance tracking, excluding conveyance, seepage, and on-farm application losses.
- **Irrigation-season convention:** Daily soil moisture runs continuously across all 12 calendar months with zero annual resets; seasonal irrigation water use is summed over September through April (8 months), indexed by ending calendar year (`2001` = Sep 2000-Apr 2001 through `2100` = Sep 2099-Apr 2100).
- **Fixed irrigated footprint stress-test:** 2025-2100 projections hold irrigated extent fixed at the 24-season (2001-2024) mean (`8,630.47 km2` MDB; `893.20 km2` Griffith-Leeton) to isolate climate-driven demand pressure; `+/-10%` sensitivity bounds are bundled alongside, while historical drought fallowing reached `-54.7%` in 2020.
- **Validation benchmark:** Over 2017-2024 against CSIRO Collection 73785, continuous daily OTTER v1.0.1 (untuned default `MAD = 0.50`, CSIRO SLGA soils) achieves volume `NSE = 0.741` (`R2 = 0.958`, bias `+246 GL` [`+7.6%`]) and depth `NSE = 0.678` (`R2 = 0.969`, `RMSD = 42.0 mm`), improving sharply over memoryless monthly FAO CROPWAT (`NSE = 0.058`, bias `+659 GL` [`+20.4%`], depth `RMSD = 74.5 mm`) with `+0.07%` agreement between 0.05 and 0.25 deg grids.
- **8-GCM ensemble:** `ACCESS-CM2`, `ACCESS-ESM1-5`, `CMCC-ESM2`, `CNRM-ESM2-1`, `EC-Earth3`, `MPI-ESM1-2-HR`, `NorESM2-MM`, `UKESM1-0-LL` (`CESM2` excluded because daily `tasmax`/`tasmin` are absent from NASA NEX-GDDP-CMIP6).

---

## 2. Dual-License Structure and Upstream Data License Audit

This Zenodo deposit applies a clean **dual-license carve-out**:
- **Derived scientific datasets, tables, NetCDFs, COGs, and figures:** Creative Commons Attribution 4.0 International (**CC BY 4.0**).
- **Bundled Python pipeline, tests, and plotting scripts (`mdb-iwu-mapping-1.0.0.zip`):** **Apache License 2.0** (see `LICENSE` and `NOTICE`, including attribution for the OTTER v1.0.1 water-balance kernel in `src/otter_wb.py`).

### Upstream Attribution and Non-Redistribution Policy

No raw third-party datasets are redistributed in this archive. Users can reproduce every raw input deterministically from public cloud catalogs and open portals using the scripts in `src/` and `figures/fetch_data.py`.

| Upstream Dataset / Software | Authoritative Provider and Reference | License / Terms | Redistributed Here? |
| :--- | :--- | :--- | :--- |
| **CMRSET Landsat v2.2 ETa** | CSIRO / TERN via GEE `TERN/AET/CMRSET_LANDSAT_V2_2` (Guerschman et al., 2022; Gorelick et al., 2017, `10.1016/j.rse.2017.06.031`) | CC BY 4.0 | No (fetched via `src/gee/fetch_cmrset_gee.py`) |
| **SILO 5 km Daily Climate Grids** | Queensland Government Long Paddock AWS S3 (Jeffrey et al., 2001) | CC BY 4.0 | No (fetched via `src/fetch_silo_fast.py`) |
| **CSIRO Collection 73785 (30 m IA & IWU)** | CSIRO Data Access Portal (`10.25919/te6k-s377`; Pena-Arancibia et al., 2026) | CC BY 4.0 | No (fetched via `src/fetch_inputs.py`; derived summaries only) |
| **CSIRO SLGA 6-Depth Soils** | CSIRO / TERN via GEE `CSIRO/SLGA` (Grundy et al., 2015, `10.1071/SR15191`; Gorelick et al., 2017) | CC BY 4.0 | No (fetched via `src/fetch_inputs.py`) |
| **NASA NEX-GDDP-CMIP6** | GEE `NASA/GDDP-CMIP6` (`historical`, `ssp245`, `ssp585`; Gorelick et al., 2017) & AWS Open Data `s3://nex-gddp-cmip6` (`ssp126`, `ssp370` v2.0; Thrasher et al., 2021, 2022; `10.7917/OFSG3345`) | CC BY-SA 4.0 / CMIP6 | No (fetched via `src/gee/fetch_cmip6_gee.py` & `fetch_cmip6_s3_worker.py`) |
| **FAO HWSD v2 Soil AWC** | FAO & IIASA (2023; `10.4060/cc3823en`) via GEE Community Catalog `projects/sat-io/open-datasets/FAO/HWSD_V2_SMU` (Roy et al., 2026, `10.1029/2026EF009796`) | Open data / CC BY-NC-SA 3.0 IGO | No (fetched via `src/fetch_inputs.py`) |
| **1 km Koppen-Geiger Maps** | Beck et al. (2023; `10.1038/s41597-023-02549-6`) | CC BY 4.0 | No (fetched via `src/fetch_inputs.py`) |
| **GLOBGM_CMIP6 v1.1 Water Table Depth (~1 km)** | van Jaarsveld et al. (2026; `10.5194/esd-17-1201-2026`; Utrecht Univ. Yoda `10.24416/UU01-SLRFI7`) | CC BY 4.0 | No raw global NetCDFs (derived MDB 1 km COG & summary CSV only; CC BY 4.0) |
| **OTTER v1.0.1** | Doherty et al. (2026; `10.2139/ssrn.6986440`; `https://github.com/watrs-csumb/otter`) | Apache-2.0 | Kernel integrated with attribution in `src/otter_wb.py` |
| **MERIT DEM v1.0.3 (90 m)** | Yamazaki et al. (2017; `10.1002/2017GL072874`) via GEE `MERIT/DEM/v1_0_3` | CC BY-NC 4.0 / ODbL | **Excluded** (elevation sampled via GEE for ASCE-PM atmospheric pressure) |
| **refet v0.5.0 / openet-refet-gee v0.7.1** | Morton (2025, 2026; OpenET / WSWUP) implementing ASCE-EWRI (2005, 2025; `10.1061/9780784408056`, `10.1061/JIDEDH.IRENG-10491`) | Apache-2.0 | Pinned dependencies |
| **MDB Boundary Shapefile** | Murray-Darling Basin Authority (2017/2019; `EPSG:4283`) | CC BY 4.0 | Included in repo (`data/MDB_shapefile/`) |
| **HydroSHEDS / HydroRIVERS v1.0** | Lehner & Grill (2013; `10.1002/hyp.9740`) | Academic / non-commercial | **Excluded** (never redistributed under CC-BY-4.0; fetched locally by `figures/fetch_data.py`) |
| **ABS ASGS Ed. 3 State Boundaries** | Australian Bureau of Statistics (2021) | CC BY 4.0 | No (fetched locally by `figures/fetch_data.py`) |
| **pyCropWat v1.3.0** | Majumdar et al. (2026a; `10.5281/zenodo.18201619`) | MIT License | Pinned dependency |

---

## 3. Public Google Earth Engine Assets and Interactive Explorer App

The complete multi-resolution OTTER dataset (2001-2100) is mirrored as **130 public Google Earth Engine assets** (126 images and 4 vector/summary tables across 14 top-level entries, all configured with `all_users_can_read: true`) under Cloud Project `mdb-iwu`:

- **Asset root:** `projects/mdb-iwu/assets`
- **ImageCollections:**
  - `historical_seasonal_0p05deg` (24 seasonal images, 2001-2024, 0.05 deg, 11 bands: `iwu_gl`, `iwr_mm`, `ref_iwu_gl`, `ref_iwr_mm`, `bias_iwu_gl`, `eta_mm`, `et0_mm`, `rain_mm`, `peff_mm`, `etof`, `irrigated_area_km2`)
  - `historical_monthly_clim_0p05deg` (8 Sep-Apr climatology images, 0.05 deg, 8 bands)
  - `projected_period_summary_0p25deg` (12 period x SSP images, 0.25 deg, 16 bands including `iwu_gl`, `iwu_sd_gl`, `delta_iwu_gl`, `delta_iwu_pct`, `sign_agree`, phenology `Fp`, and `+/-10%` area bounds)
  - `projected_seasonal_0p25deg` (76 seasonal ensemble images, 2025-2100, 0.25 deg, 20 bands across all 4 SSPs)
- **Static rasters:** `static_historical_context_0p05deg` (0.05 deg), `anova_uncertainty_0p25deg` (0.25 deg), `koppen_geiger_1km` (1 km), `modal_phenology_mdb_500m` (~500 m), `modal_phenology_griffith_30m` (30 m), `globgm_shallow_wtd_1km` (~1 km, 9 bands: historical & CMIP6 SSP1-2.6/3-7.0/5-8.5 water table depth, WTD change, irrigated subsidy class, and crop rooting depth)
- **Vector and summary FeatureCollections:** `mdb_boundary`, `griffith_leeton_bbox`, `basin_summary_seasonal` (404 rows), `basin_summary_periods_anova` (15 rows)
- **Interactive Explorer App:** Live at [https://mdb-iwu.projects.earthengine.app/view/explorer](https://mdb-iwu.projects.earthengine.app/view/explorer) (no Earth Engine account required; source `src/gee/mdb_iwu_explorer.js` included in `mdb-iwu-mapping-1.0.0.zip` and documented in `src/gee/README.md`), providing six exploration modes, Linked Split-Map Swipe comparisons, Basin/KG dashboards, and click-anywhere pixel diagnostics & charts.

---

## 4. Contents and Verification

See `MANIFEST.md` and `DATA_DICTIONARY.md` for exact file counts, schemas, sizes, and `SHA256SUMS.txt` cryptographic checksums. Verify bundle integrity locally with:

```bash
shasum -a 256 -c SHA256SUMS.txt
```
