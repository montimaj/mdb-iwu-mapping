# `figures/` Publication Cartography and Chart Guide

All publication figures are generated programmatically from single-source-of-truth pipeline outputs in `results/` and `data/processed/`. Every figure is exported as an **Arial-only Type 42 vector PDF** and a **600 DPI PNG** (300 DPI, 3300 x 1320 px for the Elsevier 2.5:1 Graphical Abstract), validated by `assert_arial_only_pdf()` font audits (plus `check_layout()` collision checks on schematic and multi-panel chart layouts).

## Scripts and Outputs

| Script | Generated Outputs (`figures/output/`) | Description |
| :--- | :--- | :--- |
| `fetch_data.py` | `figures/data/` (gitignored) | Fetches public cartographic basemaps: HydroSHEDS 15" Australia DEM, HydroRIVERS v1.0 Australia, and ABS ASGS Ed. 3 state boundaries. |
| `make_fig1_study_area.py` | `Fig1_study_area.{pdf,png}` | 3-panel Study Area, HydroSHEDS hillshade + HydroRIVERS, Australia locator, and 1 km Koppen-Geiger + 30 m / 5 km / 0.25 deg resolution-gap inset. |
| `make_fig2_workflow.py` | `Fig2_workflow.{pdf,png}` | Pure-vector 4-stage methodological workflow diagram covering upstream inputs, ASCE-PM `ET0` and 12-month SILO quantile harmonisation + OTTER validation, continuous daily OTTER projections, and diagnostics/open archive provenance. |
| `make_fig4_phenology.py` | `Fig4_phenology_maps.{pdf,png}` | MDB modal irrigated phenological classes (2001-2024) + 30 m Griffith-Leeton Early/Middle/Late rice-to-cotton maps. |
| `make_water_balance_maps.py` | `Fig6_historical_water_balance_maps`, `FigS5_peff_method_maps` (`.pdf`/`.png`) | 3-panel 0.05 deg historical primary datasets (`ETa`, OTTER `Peff`, and `IWU`) and 2 x 3 spatial comparison of all 6 gridded `Peff` methods. |
| `make_main_charts.py` | `Fig3_climate_timeseries`, `Fig5_historical_etof`, `Fig7_validation`, `Fig8_projected_iwu`, `Fig10_period_distributions`, `Fig11_gcm_heatmap_anova`, `Fig12_phenology_sensitivity` (`.pdf`/`.png`) | All 7 main-text quantitative analytical figures. |
| `make_fig9_spatial_iwu.py` | `Fig9_spatial_projected_iwu.{pdf,png}` | 4 x 3 spatial ensemble-mean IWU and Middle/Late change maps with symmetric zero-centered diverging palette and `<6/8` GCM sign-agreement stippling. |
| `make_si_figures.py` | `FigS1_otter_mechanics` through `FigS4_validation_peff_mk`, `FigS6_kg_aridification` through `FigS8_spatial_anova_gradient` (`.pdf`/`.png`) | Seven Supplementary Information diagnostic figures (paired with `FigS5_peff_method_maps`). |
| `make_fig_s9_globgm_wtd.py` | `FigS9_globgm_shallow_wtd.{pdf,png}` | 6-panel 1 km GLOBGM_CMIP6 historical WTD, crop-rooting shallow groundwater subsidy zones, cumulative distributions, and SSP1-2.6 / SSP3-7.0 / SSP5-8.5 WTD changes (`van Jaarsveld et al., 2026`). |
| `make_graphical_abstract.py` | `Graphical_Abstract.{pdf,png}` + gitignored `Graphical_Abstract_preview_500x200.png` | Data-driven Elsevier 2.5:1 Graphical Abstract (3300 x 1320 px) with 500 x 200 px ScienceDirect legibility check. |

## Third-Party Basemap License Notice

`figures/data/` is gitignored and excluded from Zenodo deposits because HydroSHEDS / HydroRIVERS carry academic/non-commercial license terms. Run `python3 -m figures.fetch_data` to reproduce all cartographic basemaps locally.
