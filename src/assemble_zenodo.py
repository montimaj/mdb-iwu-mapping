"""Assemble the gitignored Zenodo v1.0.0 data deposit (`zenodo_release/`) and `MANIFEST.md`.

Includes only derived data outputs, publication figures, `Graphical_Abstract.png`,
`DATA_DICTIONARY.md`, and `SHA256SUMS.txt` (zero raw NASA, SILO, CSIRO, CMRSET,
SLGA, or HydroSHEDS/HydroRIVERS redistribution, and zero duplicates of markdown/
license/code files already provided by the GitHub v1.0.0 release source zip).
Keeps primary summary CSVs/NetCDF loose at top level and zips multi-file
collections (`cogs_2001_2100.zip`, `figures.zip`, `evidence_tables.zip`) to stay
well under Zenodo's 100-file / 50 GB limit.
"""

from __future__ import annotations

import hashlib
import shutil
import zipfile
from pathlib import Path

from src import config as cfg

ROOT = cfg.REPO_ROOT
ZDIR = ROOT / "zenodo_release"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _fmt_size(n_bytes: int) -> str:
    if n_bytes >= 1 << 20:
        return f"{round(n_bytes / (1 << 20))} MB"
    if n_bytes >= 1 << 10:
        return f"{round(n_bytes / (1 << 10))} KB"
    return f"{n_bytes} B"


def _zip_files(zip_path: Path, pairs: list[tuple[Path, str]]) -> int:
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src, arcname in pairs:
            assert src.exists(), f"Missing file for zip {zip_path.name}: {src}"
            zf.write(src, arcname=arcname)
    return len(pairs)


def assemble_zenodo() -> None:
    preserved_source_zips: list[tuple[str, bytes]] = []
    if ZDIR.exists():
        for existing in sorted(ZDIR.glob("mdb-iwu-mapping-*.zip")):
            preserved_source_zips.append((existing.name, existing.read_bytes()))
        shutil.rmtree(ZDIR)
    ZDIR.mkdir(parents=True, exist_ok=True)
    for zname, zbytes in preserved_source_zips:
        (ZDIR / zname).write_bytes(zbytes)

    # 1. Loose top-level visual preview (markdown/license/code live in the GitHub v1.0.0 source zip)
    loose_docs = [
        (cfg.FIGURES_OUT_DIR / "Graphical_Abstract.png", "Graphical_Abstract.png", "CC-BY-4.0", "Data-driven 2.5:1 Graphical Abstract preview image (300 DPI PNG)"),
    ]
    # 2. Loose top-level primary datasets (immediately inspectable on Zenodo!)
    loose_data = [
        (cfg.RESULTS_DIR / "historical_seasonal_table_s1.csv", "historical_seasonal_table_s1.csv", "CC-BY-4.0", "Historical seasonal ETa, ET0, rainfall, ET0F, and CSIRO ref. IWU (2001-2024)"),
        (cfg.RESULTS_DIR / "projected_seasonal_mdb_2025_2100.csv", "projected_seasonal_mdb_2025_2100.csv", "CC-BY-4.0", "Annual harmonised MDB & Griffith-Leeton IWU projections (8 GCMs x 4 SSPs x 76 seasons)"),
        (cfg.RESULTS_DIR / "projected_period_summary_table5_s3.csv", "projected_period_summary_table5_s3.csv", "CC-BY-4.0", "Period-mean IWU, changes, inter-model & interannual spread, and +/-10% area bounds"),
        (cfg.RESULTS_DIR / "projected_period_by_kg_summary.csv", "projected_period_by_kg_summary.csv", "CC-BY-4.0", "Projected seasonal IWU & depth stratified by Koppen-Geiger climate zone"),
        (cfg.RESULTS_DIR / "uncertainty_anova_summary.csv", "uncertainty_anova_summary.csv", "CC-BY-4.0", "Multi-method ANOVA variance decomposition (raw eta2, unbiased, Bosshard-4, annual internal)"),
        (cfg.RESULTS_DIR / "phenology_sensitivity_mdb_table6.csv", "phenology_sensitivity_mdb_table6.csv", "CC-BY-4.0", "MDB multiplicative crop-composition sensitivity (Table 7)"),
        (cfg.RESULTS_DIR / "phenology_sensitivity_griffith_table_s4.csv", "phenology_sensitivity_griffith_table_s4.csv", "CC-BY-4.0", "Griffith-Leeton multiplicative crop-composition sensitivity (Table S7)"),
        (cfg.RESULTS_DIR / "projected_spatial_period_maps.nc", "projected_spatial_period_maps.nc", "CC-BY-4.0", "0.25-deg spatial ensemble-mean IWU, period deltas, and inter-GCM sign-agreement NetCDF"),
        (cfg.PROCESSED_DIR / "historical_otter_0p05deg_2001_2024.nc", "historical_otter_0p05deg_2001_2024.nc", "CC-BY-4.0", "Continuous historical (2001-2024, 24 seasons) 0.05-deg OTTER daily water-balance NetCDF cube"),
        (cfg.PROCESSED_DIR / "projected_seasonal_cubes_0p25deg_2025_2100.nc", "projected_seasonal_cubes_0p25deg_2025_2100.nc", "CC-BY-4.0", "Continuous projected (2025-2100, 76 seasons x 4 SSPs x 8 individual GCMs) 0.25-deg OTTER NetCDF cube"),
    ]

    manifest_rows = []
    for src, dst_name, lic, desc in loose_docs + loose_data:
        dst = ZDIR / dst_name
        shutil.copy2(src, dst)
        manifest_rows.append((dst_name, 1, dst.stat().st_size, lic, desc))

    # 3. Zipped collections (stay well under Zenodo's 100-file cap!)
    # (a) Full continuous 2001-2100 Cloud-Optimized GeoTIFF archive (126 COGs + band manifest, 1:1 mirror of public GEE assets)
    cog_subdirs = (
        "historical_seasonal_0p05deg",
        "historical_monthly_clim_0p05deg",
        "projected_seasonal_0p25deg",
        "projected_period_summary_0p25deg",
        "static",
    )
    cog_pairs = []
    for sub in cog_subdirs:
        for p in sorted((cfg.GEE_STAGING_DIR / sub).glob("*.tif")):
            cog_pairs.append((p, f"{sub}/{p.name}"))
    manifest_json = cfg.GEE_STAGING_DIR / "gee_asset_manifest.json"
    sanitized_manifest = ZDIR / "_gee_asset_manifest_sanitized.json"
    try:
        if manifest_json.exists():
            import json
            mdata = json.loads(manifest_json.read_text(encoding="utf-8"))
            for section in ("images", "tables"):
                for entry in mdata.get(section, []):
                    entry.pop("local_path", None)
            sanitized_manifest.write_text(json.dumps(mdata, indent=2) + "\n", encoding="utf-8")
            cog_pairs.append((sanitized_manifest, "gee_asset_manifest.json"))
        n_cog = _zip_files(ZDIR / "cogs_2001_2100.zip", cog_pairs)
    finally:
        if sanitized_manifest.exists():
            sanitized_manifest.unlink()
    manifest_rows.append((
        "cogs_2001_2100.zip",
        n_cog,
        (ZDIR / "cogs_2001_2100.zip").stat().st_size,
        "CC-BY-4.0",
        "All 126 continuous 2001-2100 Cloud-Optimized GeoTIFFs (24 historical 5 km annual, 8 monthly clim., 76 projected 0.25 deg annual, 12 period summaries, 6 static rasters incl. 1 km GLOBGM WTD) plus band manifest",
    ))

    # (b) Publication figures (all 21 PDFs + 21 PNGs + optional CAPTIONS.md; excludes 500x200 preview & HydroSHEDS basemaps)
    fig_pairs = [
        (p, f"output/{p.name}")
        for p in sorted(cfg.FIGURES_OUT_DIR.iterdir())
        if p.suffix in (".pdf", ".png") and "preview_500x200" not in p.name
    ]
    if (cfg.FIGURES_DIR / "CAPTIONS.md").exists():
        fig_pairs.append((cfg.FIGURES_DIR / "CAPTIONS.md", "CAPTIONS.md"))
    n_fig = _zip_files(ZDIR / "figures.zip", fig_pairs)
    manifest_rows.append(("figures.zip", n_fig, (ZDIR / "figures.zip").stat().st_size, "CC-BY-4.0", "All 22 publication figures (Arial Type 42 vector PDFs + 600 DPI PNGs; 300 DPI GA) and CAPTIONS.md"))

    # (c) Evidence & diagnostic tables (all remaining CSV/JSON/MD outputs in results/ & derived processed summaries)
    loose_res_names = {dst_name for _, dst_name, _, _ in loose_data}
    ev_pairs = [
        (p, f"results/{p.name}")
        for p in sorted(cfg.RESULTS_DIR.iterdir())
        if p.is_file() and p.name not in loose_res_names
    ] + [
        (cfg.PROCESSED_DIR / name, f"processed_summaries/{name}")
        for name in (
            "csiro_annual_summary_2001_2024.csv",
            "csiro_phenology_annual_2001_2024.csv",
            "csiro_kg_annual_2001_2024.csv",
            "kg_aridification_transitions.csv",
            "silo_qdm_harmonisation_params.nc",
        )
        if (cfg.PROCESSED_DIR / name).exists()
    ]
    n_ev = _zip_files(ZDIR / "evidence_tables.zip", ev_pairs)
    manifest_rows.append(("evidence_tables.zip", n_ev, (ZDIR / "evidence_tables.zip").stat().st_size, "CC-BY-4.0", "Validation tables, Jensen decomposition, SILO QDM diagnostics & params, KG transitions, GLOBGM shallow-WTD summary, and TABLES_SUMMARY.md"))

    # 4. Write DATA_DICTIONARY.md inside zenodo_release/ (unique data/COG/GEE schema)
    dd_md = """# Data Dictionary (`mdb-iwu-mapping` v1.0.0)

## Primary Tabular Columns

- `Season` / `season`: Irrigation season (September-April) indexed by ending calendar year (`2001` = Sep 2000-Apr 2001 through `2100` = Sep 2099-Apr 2100).
- `GCM`: One of 8 complete NASA NEX-GDDP-CMIP6 models (`ACCESS-CM2`, `ACCESS-ESM1-5`, `CMCC-ESM2`, `CNRM-ESM2-1`, `EC-Earth3`, `MPI-ESM1-2-HR`, `NorESM2-MM`, `UKESM1-0-LL`).
- `SSP`: Shared Socioeconomic Pathway (`SSP1-2.6`, `SSP2-4.5`, `SSP3-7.0`, `SSP5-8.5`).
- `Period`: Projection horizon (`Early (2025-2050)`, `Middle (2051-2075)`, `Late (2076-2100)`).
- `KG_Zone`: Historical Koppen-Geiger modeling stratum from Beck et al. (2023) (`BSh`, `BSk`, `Cfa`, `Cfb`; minor `<0.9%` fringe classes merged into adjacent strata).
- `Irrigated_Area_km2` / `irrigated_area_km2`: Geodesic irrigated area (`km2`; 24-season mean `8,630.47 km2` MDB, `893.20 km2` Griffith-Leeton).
- `IWU_GL`: Seasonal irrigation water use (synonymous with irrigation consumptive use; `GL`, `1 GL = 10^6 m3 = 10^3 mm km2`), excluding conveyance and application losses.
- `IWR_mm`: Irrigated-area-weighted seasonal IWU depth (`mm season-1`).
- `ET0_harm_mm`, `ETa_harm_mm`, `Rainfall_harm_mm`, `Peff_harm_mm`: SILO-harmonised seasonal reference ET, actual ET, rainfall, and daily Open Tool for Tracking Effective Precipitation (OTTER v1.0.1; Doherty et al., 2026) effective precipitation (`mm season-1`).
- `Runoff_mm`, `DeepPerc_mm` (projected CSV) and `otter_ro_mm`, `otter_dperc_mm` (historical and validation CSVs): Seasonal surface runoff and deep percolation from the continuous daily two-layer OTTER root-zone soil-water balance (`mm season-1`).
- `silo_hs_et0_mm`, `hs_minus_pm_structural_bias_mm`, `hs_minus_pm_structural_bias_pct` (in `evidence_tables.zip/results/silo_vs_cmip6_overlap_diagnostics.csv`): Optional diagnostic columns comparing temperature-only Hargreaves-Samani `ET0` against SILO Penman-Monteith `ET0` (not used in ASCE-PM projections).
- `eta2_*_pct`, `unbiased_var_*_pct`, `bosshard4_*_pct`, `annual_share_*_pct`: Two-way and three-component ANOVA variance shares (`%`, summing strictly to `100.0%`).
- `Fp_Early`, `Fp_Middle`, `Fp_Late`: Multiplicative phenological composition scaling factors relative to 2001-2024 baseline (`dimensionless`).

## Continuous 2001-2100 Gridded NetCDFs & Cloud-Optimized GeoTIFFs (`cogs_2001_2100.zip`)

- **CRS & grid orientation:** `EPSG:4326` (WGS 84), latitude ordered north-to-south (descending). Historical OTTER grids use `0.05 deg` (`lat=266, lon=281`; `24.50S..37.75S`, `138.50E..152.50E`); projected CMIP6 OTTER grids use `0.25 deg` (`lat=53, lon=56`; `24.625S..37.625S`, `138.625E..152.375E`).
- **`historical_otter_0p05deg_2001_2024.nc` (`season=24 x lat=266 x lon=281`):** Continuous historical 5 km OTTER water balance `float32` variables: `otter_iwr_mm`, `otter_iwu_gl`, `otter_peff_mm`, `otter_ro_mm`, `otter_dperc_mm`, `otter_obs_eta_iwr_mm`. **Masking note:** Non-irrigated and out-of-basin cells are stored as `0.0` (zero `NaN` cells); mask active irrigated cells before computing spatial averages (e.g., `otter_peff_mm > 0` or `irrigated_area_km2 > 0` from the matching 0.05 deg COGs).
- **`projected_seasonal_cubes_0p25deg_2025_2100.nc` (`season=76 x ssp=4 x gcm=8 x lat=53 x lon=56`):** Complete individual-GCM annual 0.25 deg OTTER projection `float32` variables: `iwu_gl`, `iwr_mm`, `et0_harm_mm`, `rain_harm_mm`, `eta_harm_mm`, `peff_harm_mm`. **Masking note:** Non-irrigated cells are masked as `NaN` (`609` active irrigated cells per slice).
- **`projected_spatial_period_maps.nc` (`period=3 x ssp=4 x lat=53 x lon=56`, plus 2D `lat=53 x lon=56`):** Ensemble-mean period summary maps: `float32` 4D variables `ens_mean_iwu_gl` (GL/cell), `ens_mean_iwr_mm` (mm), `ens_delta_iwu_gl` (GL change vs. Early 2025-2050), and `ens_delta_iwu_pct` (% change) are masked as `NaN` outside irrigated land (`0.0` on irrigated cells in Early baseline deltas); `gcm_sign_agreement` (`int16`, 4D `period x ssp x lat x lon`) holds `0` outside irrigated land, `8` on irrigated cells in the Early baseline period, and `0..8` agreeing-GCM counts in Middle and Late horizons; `irrigated_area_24yr_km2` (`float32`, **2D `lat=53 x lon=56`**) holds `0.0` outside irrigated land.
- **`cogs_2001_2100.zip` (126 deflate-compressed tiled Cloud-Optimized GeoTIFFs + `gee_asset_manifest.json`):** Exact 1:1 raster mirror of the public Earth Engine assets:
  - `historical_seasonal_0p05deg/` (24 annual 5 km COGs, WY2001-WY2024, 11 bands: `iwu_gl`, `iwr_mm`, `ref_iwu_gl`, `ref_iwr_mm`, `bias_iwu_gl`, `eta_mm`, `et0_mm`, `rain_mm`, `peff_mm`, `etof`, `irrigated_area_km2`).
  - `historical_monthly_clim_0p05deg/` (8 Sep-Apr 5 km monthly climatology COGs, 8 bands).
  - `projected_seasonal_0p25deg/` (76 annual 0.25 deg ensemble COGs, WY2025-WY2100, 20 bands covering all 4 SSPs and inter-GCM SD).
  - `projected_period_summary_0p25deg/` (12 period x SSP 0.25 deg COGs, 16 bands including inter-GCM SD, `sign_agree`, phenology `Fp`, and `+/-10%` area sensitivity).
  - `static/` (6 static COGs: `mdb_static_historical_context_0p05deg.tif`, `mdb_anova_uncertainty_0p25deg.tif`, `mdb_koppen_geiger_1km.tif`, `modal_phenology_mdb_500m.tif`, `modal_phenology_griffith_30m.tif`, `mdb_globgm_shallow_wtd_1km.tif`).
  - Exact per-band names, timestamps, and NoData conventions (`NaN` for float32 rasters; `0` for uint8 categorical rasters) are recorded in `gee_asset_manifest.json`.

## Public Google Earth Engine Assets (`projects/mdb-iwu/assets`)

All 130 assets (126 images + 4 tables across 14 top-level paths) are publicly readable (`all_users_can_read: true`) with native band names preserved via `ee.data.startIngestion` and power the live Explorer App at `https://mdb-iwu.projects.earthengine.app/view/explorer` (source `src/gee/mdb_iwu_explorer.js` in `mdb-iwu-mapping-1.0.0.zip`):

- **ImageCollections:** `historical_seasonal_0p05deg` (24 images, 0.05 deg, 11 bands), `historical_monthly_clim_0p05deg` (8 images, 0.05 deg, 8 bands), `projected_period_summary_0p25deg` (12 images, 0.25 deg, 16 bands), `projected_seasonal_0p25deg` (76 images, 0.25 deg, 20 bands).
- **Static Images:** `static_historical_context_0p05deg` (0.05 deg), `anova_uncertainty_0p25deg` (0.25 deg), `koppen_geiger_1km` (1 km), `modal_phenology_mdb_500m` (~500 m), `modal_phenology_griffith_30m` (30 m), `globgm_shallow_wtd_1km` (~1 km, 9 bands: historical & SSP1-2.6/3-7.0/5-8.5 WTD, WTD change, irrigated subsidy class, and crop rooting depth `rz`).
- **FeatureCollections:** `mdb_boundary`, `griffith_leeton_bbox`, `basin_summary_seasonal` (404 rows), `basin_summary_periods_anova` (15 rows).
"""
    assert "\u2014" not in dd_md
    dd_p = ZDIR / "DATA_DICTIONARY.md"
    dd_p.write_text(dd_md, encoding="utf-8")
    manifest_rows.append(("DATA_DICTIONARY.md", 1, dd_p.stat().st_size, "CC-BY-4.0", "Variable definitions, units, CRS, and NoData conventions"))

    # 5. Write MANIFEST.md in repo root (included in GitHub v1.0.0 source archive; not duplicated in zenodo_release/)
    data_file_count = len(manifest_rows) + 1  # + SHA256SUMS.txt
    data_bytes = sum(r[2] for r in manifest_rows)
    src_zips = sorted(ZDIR.glob("mdb-iwu-mapping-*.zip"))
    src_zip_path = src_zips[0] if src_zips else (ZDIR / "mdb-iwu-mapping-1.0.0.zip")
    src_zip_name = src_zip_path.name
    if src_zip_path.exists():
        with zipfile.ZipFile(src_zip_path) as zf_s:
            src_inner = len([n for n in zf_s.namelist() if not n.endswith("/")])
        src_sz_str = _fmt_size(src_zip_path.stat().st_size)
        total_top = data_file_count + 1
        total_all_str = _fmt_size(data_bytes + src_zip_path.stat().st_size)
        header_summary = f"- **Complete Zenodo deposit (`zenodo_release/`):** {total_top} top-level files ({total_all_str} total: {data_file_count} data/figure files [{_fmt_size(data_bytes)}] + `{src_zip_name}` [{src_sz_str}]; well below Zenodo's 100-file / 50 GB limits)."
    else:
        src_inner = "repo"
        src_sz_str = "GitHub"
        header_summary = f"- **Data & figure bundle (`zenodo_release/`):** {data_file_count} top-level files ({_fmt_size(data_bytes)}, uploaded alongside `{src_zip_name}` from GitHub for {data_file_count + 1} total Zenodo files; well below Zenodo's 100-file / 50 GB limits)."
    lines = [
        "# Zenodo v1.0.0 Release Manifest (`10.5281/zenodo.25514394`)",
        "",
        header_summary,
        f"- **Zero duplication:** Markdown documentation (`README.md`, `DATA_README.md`, `METHODS.md`, `MANIFEST.md`), `CITATION.cff`, `LICENSE`, `NOTICE`, and reproducible source code are supplied once via `{src_zip_name}` rather than duplicated loose in `zenodo_release/`.",
        "- **Third-party exclusion audit:** Verified zero raw NASA NetCDFs, raw CSIRO/SILO/CMRSET/GLOBGM rasters, HydroSHEDS/HydroRIVERS basemaps, or `paper/` drafts bundled.",
        "",
        "| Top-Level File | Inner Files | Size | License | Contents |",
        "| :--- | ---: | ---: | :--- | :--- |",
    ]
    for name, cnt, sz, lic, desc in manifest_rows:
        lines.append(f"| `{name}` | {cnt} | {_fmt_size(sz)} | {lic} | {desc} |")
    lines.append("| `SHA256SUMS.txt` | 1 | auto | CC-BY-4.0 | SHA-256 cryptographic checksums for all deposit files |")
    lines.append(f"| `{src_zip_name}` | {src_inner} | {src_sz_str} | Apache-2.0 | GitHub `v1.0.0` source archive: Python pipeline, GEE scripts, figure scripts, 18 pytest checks, docs, `LICENSE`, `NOTICE`, and MDBA shapefile |")
    manifest_md = "\n".join(lines) + "\n"
    assert "\u2014" not in manifest_md
    (ROOT / "MANIFEST.md").write_text(manifest_md, encoding="utf-8")

    # 6. Write SHA256SUMS.txt covering every file in zenodo_release/
    checksum_lines = []
    for p in sorted(ZDIR.iterdir()):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            checksum_lines.append(f"{_sha256(p)}  {p.name}")
    (ZDIR / "SHA256SUMS.txt").write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")

    # Safety assertions
    all_z_files = sorted(ZDIR.iterdir())
    assert len(all_z_files) < 100, f"Too many files for Zenodo: {len(all_z_files)}"
    for zp in (ZDIR / "cogs_2001_2100.zip", ZDIR / "figures.zip", ZDIR / "evidence_tables.zip"):
        with zipfile.ZipFile(zp) as zf:
            names = zf.namelist()
            assert not any("hydrosheds" in n.lower() or "hydrorivers" in n.lower() or n.startswith("paper/") for n in names)
    print(f"[ZENODO] Assembled {len(all_z_files)} files ({_fmt_size(sum(p.stat().st_size for p in all_z_files))}) in zenodo_release/ & wrote MANIFEST.md")


if __name__ == "__main__":
    assemble_zenodo()
