# Zenodo v1.0.0 Release Manifest (`10.5281/zenodo.25514394`)

- **Data & figure bundle (`zenodo_release/`):** 14 top-level files (48.05 MB, uploaded alongside the GitHub `v1.0.0` source-code archive for 15 total Zenodo files; well below Zenodo's 100-file / 50 GB limits).
- **Zero duplication:** Markdown documentation (`README.md`, `DATA_README.md`, `METHODS.md`, `MANIFEST.md`), `CITATION.cff`, `LICENSE`, `NOTICE`, and reproducible source code are supplied once via the GitHub `v1.0.0` release archive rather than duplicated loose in `zenodo_release/`.
- **Third-party exclusion audit:** Verified zero raw NASA NetCDFs, raw CSIRO/SILO/CMRSET rasters, HydroSHEDS/HydroRIVERS basemaps, or `paper/` drafts bundled.

| Top-Level File | Inner Files | Size | License | Contents |
| :--- | ---: | ---: | :--- | :--- |
| `Graphical_Abstract.png` | 1 | 518.5 KB | CC-BY-4.0 | Data-driven 2.5:1 Graphical Abstract preview image (300 DPI PNG) |
| `historical_seasonal_table_s1.csv` | 1 | 5.9 KB | CC-BY-4.0 | Historical seasonal ETa, ET0, rainfall, ET0F, and CSIRO ref. IWU (2001-2024) |
| `projected_seasonal_mdb_2025_2100.csv` | 1 | 927.9 KB | CC-BY-4.0 | Annual harmonised MDB & Griffith-Leeton IWU projections (8 GCMs x 4 SSPs x 76 seasons) |
| `projected_period_summary_table5_s3.csv` | 1 | 3.8 KB | CC-BY-4.0 | Period-mean IWU, changes, inter-model & interannual spread, and +/-10% area bounds |
| `projected_period_by_kg_summary.csv` | 1 | 6.3 KB | CC-BY-4.0 | Projected seasonal IWU & depth stratified by Koppen-Geiger climate zone |
| `uncertainty_anova_summary.csv` | 1 | 8.0 KB | CC-BY-4.0 | Multi-method ANOVA variance decomposition (raw eta2, unbiased, Bosshard-4, annual internal) |
| `phenology_sensitivity_mdb_table6.csv` | 1 | 4.6 KB | CC-BY-4.0 | MDB multiplicative crop-composition sensitivity (Table 7) |
| `phenology_sensitivity_griffith_table_s4.csv` | 1 | 4.7 KB | CC-BY-4.0 | Griffith-Leeton multiplicative crop-composition sensitivity (Table S4) |
| `projected_spatial_period_maps.nc` | 1 | 151.4 KB | CC-BY-4.0 | 0.25-deg spatial ensemble-mean IWU, period deltas, and inter-GCM sign-agreement NetCDF |
| `cogs_seasonal.zip` | 4 | 73.3 KB | CC-BY-4.0 | Cloud-Optimized GeoTIFFs (0.25 deg) of Early/Middle/Late IWU, changes, and GCM sign agreement per SSP |
| `figures.zip` | 43 | 43.35 MB | CC-BY-4.0 | All 21 publication figures (Arial Type 42 vector PDFs + 600 DPI PNGs; 300 DPI GA) and CAPTIONS.md |
| `evidence_tables.zip` | 24 | 3.03 MB | CC-BY-4.0 | Validation tables, Jensen decomposition, SILO QDM diagnostics & params, KG transitions, and TABLES_SUMMARY.md |
| `DATA_DICTIONARY.md` | 1 | 4.1 KB | CC-BY-4.0 | Variable definitions, units, CRS, and NoData conventions |
| `SHA256SUMS.txt` | 1 | auto | CC-BY-4.0 | SHA-256 cryptographic checksums for all data/figure deposit files |
| GitHub `v1.0.0` source archive | repo | GitHub | Apache-2.0 | Complete Python pipeline, GEE scripts, figure scripts, 18 pytest checks, docs, `LICENSE`, `NOTICE`, and MDBA shapefile |
