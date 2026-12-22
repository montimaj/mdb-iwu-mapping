# `results/` Output Guide

This directory stores all verified, single-source-of-truth tabular and gridded analytical outputs produced by `src/historical_validation.py`, `src/silo_harmonise.py`, and `src/run_projections.py`. Every publication figure (`figures/`) and summary table (`results/TABLES_SUMMARY.md`) reads directly from these files with zero hand-transcribed numbers.

## Key Output Files

| File | Producer | Description |
| :--- | :--- | :--- |
| `historical_seasonal_table_s1.csv` | `src/historical_validation.py` | 24-season (2001-2024) historical MDB irrigated area, `ETa`, `ET0`, rainfall, `ET0F`, CSIRO reference IWU, and OTTER modeled IWU / `Peff` / runoff / deep percolation (Table S1). |
| `historical_monthly_etof_stats.csv` | `src/historical_validation.py` | Monthly `ET0F` summary statistics (2001-2016 calibration and 2001-2024 baseline) across MDB and Koppen-Geiger climate zones (Table 3). |
| `historical_etof_stationarity.csv` | `src/historical_validation.py` | Seasonal and month-specific Mann-Kendall / Theil-Sen trend and Friedman seasonality test diagnostics (2001-2024). |
| `validation_eta_2017_2024.csv` | `src/historical_validation.py` | Out-of-sample (2017-2024) monthly `ETa` validation metrics across MDB and Koppen-Geiger zones. |
| `validation_iwu_peff_methods_2017_2024.csv` | `src/historical_validation.py` | Out-of-sample (2017-2024) seasonal IWU volume and depth validation across OTTER (0.05 and 0.25 deg), monthly CROPWAT + NWI carry-forward, 5 `pyCropWat` methods, and the lumped Jensen diagnostic (Table 4). |
| `validation_otter_mad_sensitivity_2017_2024.csv` | `src/historical_validation.py` | OTTER MAD irrigation-trigger sensitivity (`0.30`, `0.50`, `0.70`, `1.00`) over 2017-2024. |
| `validation_iwu_annual_table_s2.csv` | `src/historical_validation.py` | Year-by-year 2017-2024 validation breakdown comparing CSIRO reference, OTTER, and monthly FAO CROPWAT (Table S2). |
| `model_selection_summary.json` | `src/historical_validation.py` | Machine-readable record of primary water-balance and `ET0F` model selection metrics. |
| `historical_peff_methods_24yr_means.csv` | `figures/make_water_balance_maps.py` | 24-season (2001-2024) irrigated-area-weighted `Peff` means and differences vs. OTTER across all six gridded 0.05-deg methods (Fig. 6 / Fig. S6). |
| `silo_vs_cmip6_overlap_diagnostics.csv` | `src/silo_harmonise.py` | Historical 2001-2014 fit and 2015-2024 continuity diagnostics comparing raw and SILO QDM-harmonised ASCE-PM `ET0` and rainfall across MDB and KG zones. |
| `projected_seasonal_mdb_2025_2100.csv` | `src/run_projections.py` | Complete 2025-2100 annual seasonal OTTER IWU projections (`8 GCMs x 4 SSPs x 76 seasons`) for MDB and Griffith-Leeton plus parallel ablations. |
| `projected_period_summary_table5_s3.csv` | `src/run_projections.py` | Period-mean IWU, absolute/relative changes, inter-model and interannual spread, and `+/-10%` irrigated-area bounds (Table 5 / S3). |
| `projected_period_by_kg_summary.csv` | `src/run_projections.py` | Period-mean IWU and depth changes stratified by Koppen-Geiger climate zone. |
| `uncertainty_anova_summary.csv` | `src/run_projections.py` | Two-way and three-component ANOVA uncertainty attribution (raw `eta2`, unbiased variance, Bosshard 4-GCM, annual internal) across MDB and KG zones (Table 6). |
| `phenology_sensitivity_mdb_table6.csv` / `phenology_sensitivity_griffith_table_s4.csv` | `src/run_projections.py` | Multiplicative crop-composition sensitivity (`Fp`) for full MDB (Table 7) and Griffith-Leeton (Table S4). |
| `projected_spatial_period_maps.nc` | `src/run_projections.py` | 0.25-deg spatial NetCDF of Early/Middle/Late ensemble mean IWU, deltas, and inter-GCM sign-agreement counts. |
| `TABLES_SUMMARY.md` | `figures/generate_captions.py` | Auto-generated single-source-of-truth Markdown compilation of all manuscript tables. |
