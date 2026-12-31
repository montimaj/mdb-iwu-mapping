# Quantifying Climate Uncertainty and Cropping-Shift Sensitivity in Long-Term Irrigation Water Use to Support Water Management in Semi-Arid Basins

[![Target journal: JEM](https://img.shields.io/badge/target%20journal-Journal%20of%20Environmental%20Management-E9711C)](METHODS.md)
[![Zenodo](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.25514394-1682D4)](https://doi.org/10.5281/zenodo.25514394)
[![GEE Explorer App](https://img.shields.io/badge/GEE%20App-MDB--IWU%20Explorer-0F6E6E)](https://mdb-iwu.projects.earthengine.app/view/explorer)
[![Code license: Apache-2.0](https://img.shields.io/badge/code-Apache--2.0-6F42C1)](LICENSE)
[![Data license: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-6F42C1)](https://creativecommons.org/licenses/by/4.0/)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-3776AB?logo=python&logoColor=white)](environment.yml)

> **Read before interpreting any output.**
> - **Irrigation consumptive use, not gross diversions.** Projected irrigation water use (IWU; synonymous with irrigation consumptive use, Ott et al., 2024) estimates crop evapotranspiration met by applied irrigation (`sum ET_aw x IA x 10^-3` in GL) from continuous daily two-layer root-zone soil-water balance modelling using the Open Tool for Tracking Effective Precipitation (OTTER v1.0.1; Doherty et al., 2026), excluding conveyance losses, seepage, on-farm application inefficiencies, and shallow groundwater capillary uptake.
> - **Fixed-footprint no-adaptation stress-test.** Baseline 2025-2100 projections hold irrigated extent fixed at the 24-season (2001-2024) mean (`8,630.47 km2` MDB; `893.20 km2` Griffith-Leeton), quantifying climate-driven demand pressure alongside `+/-10%` sensitivity bounds and historical cropping-shift experiments (realised drought fallowing reached `-54.7%` in 2020).
> - **Ending-year irrigation seasons.** Daily soil moisture runs continuously across all 12 months (`Jan-Dec`) with zero annual resets; September-April irrigation-season totals are indexed by ending calendar year (`2001` = Sep 2000-Apr 2001; `2025` = Sep 2024-Apr 2025; `2100` = Sep 2099-Apr 2100).
> - **Eight-GCM ensemble (not nine).** `CESM2` lacks daily `tasmax` and `tasmin` in NASA NEX-GDDP-CMIP6 and is explicitly excluded rather than silently substituted.

## Graphical Abstract

![Graphical abstract of Murray-Darling Basin irrigation water use projections, uncertainty attribution, and cropping-shift sensitivity](figures/output/Graphical_Abstract.png)

*Data-driven Elsevier 2.5:1 Graphical Abstract rendered programmatically from verified pipeline outputs (`results/`). Left: headline verified projections and uncertainty metrics. Right: 1 km Koppen-Geiger gradient, observed CSIRO and SILO-harmonised OTTER 2001-2100 IWU trajectories, Late SSP5-8.5 spatial IWU change with `<6/8` GCM sign-agreement stippling, and df-adjusted unbiased ANOVA uncertainty attribution.*

## Executive Summary

This repository implements a 100% cloud-reproducible, multi-source harmonised **evapotranspiration-fraction (`ET0F`) and continuous daily two-layer root-zone soil-water balance (OTTER v1.0.1)** framework to project irrigation water use (IWU) across Australia's **Murray-Darling Basin (MDB)** (~1.06 million km2) over **2025-2100** across **8 NASA NEX-GDDP-CMIP6 GCMs** (`ACCESS-CM2`, `ACCESS-ESM1-5`, `CMCC-ESM2`, `CNRM-ESM2-1`, `EC-Earth3`, `MPI-ESM1-2-HR`, `NorESM2-MM`, `UKESM1-0-LL`) and **4 SSPs** (`SSP1-2.6`, `SSP2-4.5`, `SSP3-7.0`, `SSP5-8.5`). Every upstream input is fetched directly from open cloud portals (Google Earth Engine, Queensland Government SILO AWS S3, CSIRO Data Access Portal, and NASA NEX-GDDP-CMIP6 AWS Open Data) with zero reliance on local third-party archives.

### Headline Verified Findings (Single-Source-of-Truth from `results/`)

1. **Continuous daily OTTER v1.0.1 validation and SILO quantile harmonisation (`2001-2024`):**
   - Integrating **OTTER v1.0.1** (Doherty et al., 2026) with 6-depth **CSIRO SLGA** soil hydraulics (`CSIRO/SLGA`, untuned default `MAD = 0.50`) over 12-month daily SILO climate resolves winter soil-moisture recharge, runoff (`52.5 mm/yr`), deep percolation (`12.7 mm/yr`, peaking at `96.5 mm` during the 2023 floods over 2001-2024), and in-season carry-forward automatically.
   - Out-of-sample `2017-2024` validation (`n = 64` months) confirms high monthly `ETa` skill (`R2 = 0.934`, `RMSD = 8.8 mm month-1`, `MAE = 7.3 mm month-1`, `Bias = -2.1 mm month-1 [-2.3%]`, `NSE = 0.927`), with **Koppen-Geiger (KG)-stratified `ET0F`** outperforming lumped `ET0F` across both basin IWU (`NSE = 0.741` vs. `0.713`) and regional `ETa` (`Cfa` `NSE: 0.851 -> 0.900`; `Cfb` `NSE: 0.114 -> 0.707`).
   - Against CSIRO Collection 73785 (`3,225.1 GL` validation mean), continuous daily OTTER elevates seasonal IWU volume `NSE` from **`0.058`** (memoryless monthly FAO CROPWAT) to **`0.741`** (`R2 = 0.958`), cuts bias nearly threefold from **`+659 GL (+20.4%)`** down to **`+246 GL (+7.6%)`**, and halves depth `RMSD` from **`74.5 mm`** (`NSE = -0.015`) to **`42.0 mm`** (`NSE = 0.678`, `R2 = 0.969`), outperforming all six alternative water-balance and effective-rainfall formulations while agreeing within **`+0.07%`** between 0.05 deg and 0.25 deg grids.
   - Twelve-month ensemble-pooled empirical quantile mapping with multiplicative tail-ratio preservation (following Cannon et al., 2015) harmonises daily physical **ASCE Standardized Short-Crop Penman-Monteith `ET0`** (computed from all 5 CMIP6 forcings `tasmax`, `tasmin`, `rsds`, `huss`, `sfcWind` + `MERIT/DEM/v1_0_3` ~90 m elevation via `openet-refet-gee` v0.7.1 [Morton, 2025] and `refet` v0.5.0 [Morton, 2026]; ASCE-EWRI, 2005, 2025) to 5 km SILO Penman-Monteith (`+3.14% -> -0.05%` in `2001-2014` fit; `+2.21% -> -0.85%` in `2015-2024` continuity check), removing wind-speed and climate-zone biases (`+6.3%` to `+9.8%` in southern `BSk`/`Cfb`; Volk et al., 2026).
2. **Harmonised 2025-2100 OTTER IWU demand and Koppen-Geiger aridification:**
   - Under a fixed 24-season footprint (`8,630.47 km2`), continuous daily OTTER ensemble-mean IWU rises from **`3,456-3,501 GL`** in `2025-2050` to **`3,673 GL` (`+5.0%`, `+176 GL`, SSP1-2.6)**, **`3,792 GL` (`+9.7%`, `+336 GL`, SSP2-4.5)**, **`3,930 GL` (`+12.3%`, `+429 GL`, SSP3-7.0)**, and **`4,208 GL` (`+20.9%`, `+726 GL`, SSP5-8.5)** by `2076-2100`, with inter-model CV widening up to `12.9%` under SSP5-8.5.
   - Compared with the parallel monthly FAO CROPWAT comparison (`3,952 -> 4,560 GL`, `+15.4%` under SSP5-8.5), OTTER removes ~`470 GL` of baseline upward bias while capturing sharper relative late-century demand amplification (`+20.9%` vs. `+15.4%`) driven by progressive drying of winter root-zone soil moisture storage.
   - Late-century SSP5-8.5 demand rises steepest in temperate `Cfb` (`+30.6%`), followed by `Cfa` (`+25.8%`), `BSh` (`+22.6%`), and `BSk` (`+16.5%`). Concurrently, **`32.3%` (SSP1-2.6) to `59.9%` (SSP5-8.5)** of MDB irrigated land shifts to a warmer or drier KG class by `2071-2099` (Beck et al., 2023).
3. **Unbiased uncertainty attribution and north-south climate gradient:**
   - Degrees-of-freedom-adjusted unbiased ANOVA (Bosshard et al., 2013) shows **`89.0%` of Early (`2025-2050`) variance** is internal decadal variability (`p_GCM = 0.22`, `p_SSP = 0.98`; `95.2%` annually).
   - By Late (`2076-2100`), basin-wide unbiased variance shifts to **`46.6%` GCM vs. `22.2%` SSP** (`31.2%` residual; Bosshard-4: `49.2%` GCM vs. `28.4%` SSP), masking a sharp north-south gradient: northern summer-rainfall **`BSh` remains GCM-dominated (`61.3%` GCM vs. `11.2%` SSP)**, whereas southern winter-rainfall **`BSk` shifts to near-equal co-dominance (`34.5%` GCM vs. `32.5%` SSP; Bosshard-4 `38.6%` SSP vs. `34.9%` GCM)** and **`Cfb` flips to SSP dominance (`48.4%` SSP vs. `31.8%` GCM)**.
4. **Basin vs. local cropping-shift influence:**
   - Strict multiplicative phenological scaling (`Fp`) shows nearly sevenfold stronger influence in **Griffith-Leeton (`+8.51%` Early to `-8.40%` Late; `71-84 GL`, `16.9%` spread)** driven by the rice-to-cotton transition than across the **full MDB (`+1.54%` Early to `-0.91%` Late; `84-103 GL`, `2.45%` spread)**.

![Study area, hydrography, Koppen-Geiger climate zones, and multi-resolution grid support](figures/output/Fig1_study_area.png)

*Figure 1. Murray-Darling Basin hydrography, 24-season CSIRO irrigated footprint (`8,630.5 km2`), 1 km Beck et al. (2023) Koppen-Geiger climate zones, and Griffith-Leeton multi-resolution grid support (`30 m | 5 km | 0.25 deg`).*

![End-to-end reproducible methodological workflow](figures/output/Fig2_workflow.png)

*Figure 2. Pure-vector four-stage methodological workflow linking upstream inputs, 12-month SILO quantile harmonisation, continuous daily OTTER v1.0.1 validation and 2025-2100 projections, uncertainty attribution, and FAIR open archiving.*

## Quickstart and Reproducibility

### 1. Create Environment

```bash
conda env create -f environment.yml
conda activate mdb-iwu-mapping
```

### 2. Run Unit and Mass-Balance Verification Suite

```bash
pytest -v tests/test_pipeline.py
```

### 3. Reproduce Pipeline and Publication Figures

```bash
# Run Phases 1-4 (assumes raw inputs present in data/raw/)
python3 -m src.run_all

# Full reproduction from public cloud portals (requires authenticated Earth Engine CLI)
python3 -m src.run_all --with-fetch --with-figures

# Assemble gitignored Zenodo v1.0.0 release bundle & SHA256SUMS.txt
python3 -m src.assemble_zenodo
```

## Public Google Earth Engine Assets and Explorer App

**Live Interactive Explorer App:** [https://mdb-iwu.projects.earthengine.app/view/explorer](https://mdb-iwu.projects.earthengine.app/view/explorer) (no Earth Engine account required).

The full 2001-2100 multi-resolution OTTER dataset is published as **130 public Earth Engine assets** (`all_users_can_read: true`) under Cloud Project `mdb-iwu` (`projects/mdb-iwu/assets/`), covering `historical_seasonal_0p05deg` (24 images), `historical_monthly_clim_0p05deg` (8 images), `projected_period_summary_0p25deg` (12 images), `projected_seasonal_0p25deg` (76 images), six static rasters (`static_historical_context_0p05deg`, `anova_uncertainty_0p25deg`, `koppen_geiger_1km`, `modal_phenology_mdb_500m`, `modal_phenology_griffith_30m`, `globgm_shallow_wtd_1km`), and four FeatureCollections (`mdb_boundary`, `griffith_leeton_bbox`, `basin_summary_seasonal`, `basin_summary_periods_anova`). See [`src/gee/README.md`](src/gee/README.md) for the full band schema and Explorer App source (`src/gee/mdb_iwu_explorer.js`).

## Project Structure

```text
mdb-iwu-mapping/
├── README.md                          # Project overview, verified headline results, quickstart
├── METHODS.md                         # Complete method of record (equations, OTTER, quantile mapping, ANOVA)
├── DATA_README.md                     # Standalone Zenodo v1.0.0 README & upstream licence audit
├── MANIFEST.md                        # Zenodo deposit bundle inventory & governing licences
├── CHANGELOG.md                       # Release changelog (v1.0.0)
├── CITATION.cff                       # Machine-readable citation metadata
├── .zenodo.json                       # Zenodo deposit metadata (dual-licence carve-out)
├── environment.yml                    # Pinned Conda environment specification
├── pyproject.toml                     # Python packaging & pytest configuration
├── LICENSE                            # Apache License 2.0 (source code)
├── NOTICE                             # Upstream attributions (OTTER v1.0.1, OpenET/refet, pyCropWat)
├── data/
│   ├── README.md                      # Data directory & non-redistribution guide
│   ├── MDB_shapefile/                 # Authoritative MDBA basin boundary (EPSG:4283, CC BY 4.0)
│   └── raw/, processed/               # Upstream downloads, NetCDFs, COGs (gitignored)
├── src/
│   ├── README.md                      # Module inventory & execution guide
│   ├── config.py                      # Single source of truth for paths, 8 GCMs, 4 SSPs, OTTER, KG zones
│   ├── climate_math.py                # Unit conversions, calendar remapping, ASCE-PM ET0, 5 Peff, ANOVA, Fp
│   ├── otter_wb.py                    # Continuous daily two-layer OTTER v1.0.1 kernel & SLGA soil utilities
│   ├── plot_style.py                  # Arial Type 42 PDF style, geodesic scalebars, automated layout checks
│   ├── fetch_inputs.py                # CSIRO 73785, CSIRO SLGA, SILO, Beck KG, FAO HWSD v2 (GEE Comm. Cat.)
│   ├── fetch_silo_fast.py             # Fast HDF5 byte-range HTTP reader for 12-month SILO S3 daily grids
│   ├── gee/                           # Google Earth Engine scripts & Explorer App (mdb-iwu)
│   │   ├── README.md                  # Asset inventory, band schema, public ACLs, & App publishing guide
│   │   ├── fetch_cmip6_gee.py         # GEE NASA/GDDP-CMIP6 daily ASCE-PM ET0 fetcher (openet-refet-gee + MERIT DEM)
│   │   ├── fetch_cmip6_s3_worker.py   # Multi-process AWS Open Data S3 ASCE-PM worker (refet, ssp126, ssp370 v2.0)
│   │   ├── fetch_cmrset_gee.py        # Server-side 30 m annual-masked 12-month CMRSET v2.2 extraction on GEE
│   │   ├── export_gee_assets.py       # Full-dataset 2001-2100 OTTER COG & FeatureCollection packager
│   │   ├── upload_gee_assets.py       # GCS uploader + GEE asset ingester & public ACL configurator
│   │   └── mdb_iwu_explorer.js        # Interactive GEE Explorer App (6 modes, Swipe Compare, charts)
│   ├── spatial_harmonise.py           # Exact WGS-84 geodesic aggregation, SLGA OTTER params, & KG shifts
│   ├── historical_validation.py       # 12-mo ET0F, MK/Friedman tests, OTTER + 6-method validation, MAD check
│   ├── silo_harmonise.py              # 12-month ensemble-pooled SILO quantile harmonisation for ASCE-PM ET0 and rainfall
│   ├── run_projections.py             # Continuous 2023-2100 daily OTTER projections, ANOVA, Fp, cubes & COGs
│   ├── run_all.py                     # Single-entry-point end-to-end orchestrator
│   └── assemble_zenodo.py             # Zenodo v1.0.0 release bundler & SHA-256 manifest builder
├── figures/
│   ├── README.md                      # Figure script inventory & basemap attribution policy
│   ├── fetch_data.py                  # Fetches HydroSHEDS, HydroRIVERS, and ABS state borders (gitignored)
│   ├── make_fig1_study_area.py        # Fig. 1: 3-panel Study Area, KG zones, and resolution gap
│   ├── make_fig2_workflow.py          # Fig. 2: Pure-vector 4-stage methodological workflow
│   ├── make_fig4_phenology.py         # Fig. 4: MDB & 30 m Griffith-Leeton modal phenology maps
│   ├── make_water_balance_maps.py     # Fig. 6 (3-panel ETa/Peff/IWU) & Fig. S5 (6-method Peff maps)
│   ├── make_main_charts.py            # Figs. 3, 5, 7, 8, 10, 11, 12
│   ├── make_fig9_spatial_iwu.py       # Fig. 9: 4x3 spatial IWU & change maps with <6/8 GCM stippling
│   ├── make_si_figures.py             # Figs. S1-S4, S6-S8 (OTTER, QDM, ANOVA, validation, KG, 8 GCMs, spatial ANOVA)
│   ├── make_fig_s9_globgm_wtd.py      # Fig. S9: 1 km GLOBGM historical & CMIP6 WTD + shallow groundwater subsidy zones
│   ├── make_graphical_abstract.py     # Data-driven Elsevier 2.5:1 Graphical Abstract + 500x200 preview
│   └── output/                        # Arial-only Type 42 PDFs + 600 DPI PNGs
├── results/
│   ├── README.md                      # Single-source-of-truth results inventory
│   └── *.csv, *.json, *.md            # Verified tables and TABLES_SUMMARY.md (*.nc hosted on Zenodo)
├── tests/
│   ├── README.md                      # Verification suite guide
│   └── test_pipeline.py               # 18 unit, ASCE-PM, OTTER mass-balance, ANOVA, em-dash, and Arial PDF tests
└── paper/                             # Local revised manuscript, SI, Highlights, Cover Letter (gitignored)
```

## Citation

### The Paper

Muturi, J. W., Majumdar, S., Onyinkwa, A. O., Ndehedehe, C. E., & Kennard, M. J. (2027). *Quantifying climate uncertainty and cropping-shift sensitivity in long-term irrigation water use to support water management in semi-arid basins*. Submitted to *Journal of Environmental Management*.

### The Data and Code

Muturi, J. W., Majumdar, S., Onyinkwa, A. O., Ndehedehe, C. E., & Kennard, M. J. (2027). *Historical and CMIP6-projected irrigation water use for the Murray-Darling Basin, Australia (2001-2100): Monthly and seasonal gridded datasets, uncertainty decompositions, and code* (Version 1.0.0) [Dataset]. Zenodo. https://doi.org/10.5281/zenodo.25514394

## Data Sources and Licences

See [`DATA_README.md`](DATA_README.md) and [`MANIFEST.md`](MANIFEST.md) for the complete upstream licence audit, dual-licence carve-out (`CC-BY-4.0` for derived outputs; `Apache-2.0` for bundled code, see `LICENSE` and `NOTICE`), and explicit non-redistribution exclusions (HydroSHEDS/HydroRIVERS and raw NASA/CSIRO/SILO/SLGA/CMRSET inputs).

## Acknowledgements

- **Funding:** Jackline W. Muturi was supported by a Faculty for the Future Fellowship from the Schlumberger Foundation. Christopher E. Ndehedehe is supported by the Australian Research Council (`DE230101327`). Sayantan Majumdar acknowledges support from NASA (Grant No. `80NSSC26K0983`) and the U.S. Army Corps of Engineers (Grant No. `W912HZ25C0016`), which supported the development of the [`pyCropWat`](https://doi.org/10.5281/zenodo.18201619) Python package used in this research.
- **Open-source tools & platforms:** We thank the OpenET Consortium and the OTTER development team for making `OTTER v1.0.1`, `openet-refet-gee`, and `refet` openly available, as well as Google Earth Engine, the [Google Earth Engine Community Catalog](https://gee-community-catalog.org/) (Roy et al., 2026), and AWS Open Data for cloud compute and hosting.
- **Open-access data providers:** We gratefully acknowledge CSIRO, TERN, Queensland Government SILO, NASA NEX-GDDP-CMIP6, FAO and IIASA, Beck et al. (2023), Utrecht University GLOBGM_CMIP6 (van Jaarsveld et al., 2026), HydroSHEDS/HydroRIVERS, the Australian Bureau of Statistics (ABS), and the Murray-Darling Basin Authority (MDBA).

## Licence

- **Source code:** [Apache License 2.0](LICENSE) (see [NOTICE](NOTICE))
- **Derived harmonised datasets and figures (Zenodo release):** [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

---

<p align="center">
  <img src="src/gee/institute_logos_wide.png" alt="Participating institutions: Griffith University, Desert Research Institute (DRI), and International Water Management Institute (IWMI)" width="780">
</p>
