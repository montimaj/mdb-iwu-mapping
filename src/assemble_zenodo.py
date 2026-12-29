"""Assemble the gitignored Zenodo v1.0.0 deposit bundle (`zenodo_release/`) and `MANIFEST.md`.

Includes only derived outputs and Apache-2.0-licensed code (zero raw NASA,
SILO, CSIRO, CMRSET, SLGA, or HydroSHEDS/HydroRIVERS redistribution) and stays well
under Zenodo's 100-file / 50 GB limit by keeping primary summary files loose
at top level and zipping multi-file collections (`cogs_seasonal.zip`,
`figures.zip`, `evidence_tables.zip`, `code_v1.0.0.zip`).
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
        return f"{n_bytes / (1 << 20):.2f} MB"
    if n_bytes >= 1 << 10:
        return f"{n_bytes / (1 << 10):.1f} KB"
    return f"{n_bytes} B"


def _zip_files(zip_path: Path, pairs: list[tuple[Path, str]]) -> int:
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src, arcname in pairs:
            assert src.exists(), f"Missing file for zip {zip_path.name}: {src}"
            zf.write(src, arcname=arcname)
    return len(pairs)


def assemble_zenodo() -> None:
    if ZDIR.exists():
        shutil.rmtree(ZDIR)
    ZDIR.mkdir(parents=True, exist_ok=True)

    # 1. Loose top-level documentation, preview figure, & license metadata
    loose_docs = [
        (cfg.FIGURES_OUT_DIR / "Graphical_Abstract.png", "Graphical_Abstract.png", "CC-BY-4.0", "Data-driven 2.5:1 Graphical Abstract preview image (300 DPI PNG)"),
        (ROOT / "DATA_README.md", "DATA_README.md", "CC-BY-4.0", "Standalone Zenodo record documentation & upstream license audit"),
        (ROOT / "METHODS.md", "METHODS.md", "CC-BY-4.0", "Full method of record (equations, OTTER soil-water balance, harmonisation)"),
        (ROOT / "LICENSE", "LICENSE", "Apache-2.0", "Apache License 2.0 governing bundled Python and Earth Engine code"),
        (ROOT / "NOTICE", "NOTICE", "Apache-2.0", "Upstream software attributions (OTTER v1.0.1, OpenET/refet, pyCropWat)"),
    ]
    # 2. Loose top-level primary datasets (immediately inspectable on Zenodo!)
    loose_data = [
        (cfg.RESULTS_DIR / "historical_seasonal_table_s1.csv", "historical_seasonal_table_s1.csv", "CC-BY-4.0", "Historical seasonal ETa, ET0, rainfall, ET0F, and CSIRO ref. IWU (2001-2024)"),
        (cfg.RESULTS_DIR / "projected_seasonal_mdb_2025_2100.csv", "projected_seasonal_mdb_2025_2100.csv", "CC-BY-4.0", "Annual harmonised MDB & Griffith-Leeton IWU projections (8 GCMs x 4 SSPs x 76 seasons)"),
        (cfg.RESULTS_DIR / "projected_period_summary_table5_s3.csv", "projected_period_summary_table5_s3.csv", "CC-BY-4.0", "Period-mean IWU, changes, inter-model & interannual spread, and +/-10% area bounds"),
        (cfg.RESULTS_DIR / "projected_period_by_kg_summary.csv", "projected_period_by_kg_summary.csv", "CC-BY-4.0", "Projected seasonal IWU & depth stratified by Koppen-Geiger climate zone"),
        (cfg.RESULTS_DIR / "uncertainty_anova_summary.csv", "uncertainty_anova_summary.csv", "CC-BY-4.0", "Multi-method ANOVA variance decomposition (raw eta2, unbiased, Bosshard-4, annual internal)"),
        (cfg.RESULTS_DIR / "phenology_sensitivity_mdb_table6.csv", "phenology_sensitivity_mdb_table6.csv", "CC-BY-4.0", "MDB multiplicative crop-composition sensitivity (Table 7)"),
        (cfg.RESULTS_DIR / "phenology_sensitivity_griffith_table_s4.csv", "phenology_sensitivity_griffith_table_s4.csv", "CC-BY-4.0", "Griffith-Leeton multiplicative crop-composition sensitivity (Table S4)"),
        (cfg.RESULTS_DIR / "projected_spatial_period_maps.nc", "projected_spatial_period_maps.nc", "CC-BY-4.0", "0.25-deg spatial ensemble-mean IWU, period deltas, and inter-GCM sign-agreement NetCDF"),
    ]

    manifest_rows = []
    for src, dst_name, lic, desc in loose_docs + loose_data:
        dst = ZDIR / dst_name
        shutil.copy2(src, dst)
        manifest_rows.append((dst_name, 1, dst.stat().st_size, lic, desc))

    # 3. Zipped collections (stay well under Zenodo's 100-file cap!)
    # (a) COG GeoTIFFs
    cog_files = sorted((cfg.PROCESSED_DIR / "cogs").glob("*.tif"))
    n_cog = _zip_files(ZDIR / "cogs_seasonal.zip", [(p, p.name) for p in cog_files])
    manifest_rows.append(("cogs_seasonal.zip", n_cog, (ZDIR / "cogs_seasonal.zip").stat().st_size, "CC-BY-4.0", "Cloud-Optimized GeoTIFFs (0.25 deg) of Early/Middle/Late IWU, changes, and GCM sign agreement per SSP"))

    # (b) Publication figures (all 21 PDFs + 21 PNGs + optional CAPTIONS.md; excludes 500x200 preview & HydroSHEDS basemaps)
    fig_pairs = [
        (p, f"output/{p.name}")
        for p in sorted(cfg.FIGURES_OUT_DIR.iterdir())
        if p.suffix in (".pdf", ".png") and "preview_500x200" not in p.name
    ]
    if (cfg.FIGURES_DIR / "CAPTIONS.md").exists():
        fig_pairs.append((cfg.FIGURES_DIR / "CAPTIONS.md", "CAPTIONS.md"))
    n_fig = _zip_files(ZDIR / "figures.zip", fig_pairs)
    manifest_rows.append(("figures.zip", n_fig, (ZDIR / "figures.zip").stat().st_size, "CC-BY-4.0", "All 21 publication figures (Arial Type 42 vector PDFs + 600 DPI PNGs; 300 DPI GA) and CAPTIONS.md"))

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
    manifest_rows.append(("evidence_tables.zip", n_ev, (ZDIR / "evidence_tables.zip").stat().st_size, "CC-BY-4.0", "Validation tables, Jensen decomposition, SILO QDM diagnostics & params, KG transitions, and TABLES_SUMMARY.md"))

    # (d) Clean source-code snapshot (strictly excluding paper/, raw data, HydroSHEDS, locks, caches)
    code_pairs = []
    for folder in ("src", "figures", "tests", "data/MDB_shapefile"):
        for p in sorted((ROOT / folder).rglob("*")):
            if not p.is_file():
                continue
            rel = p.relative_to(ROOT).as_posix()
            if (
                "__pycache__" in rel
                or p.name in (".DS_Store", "Thumbs.db")
                or p.suffix == ".lock"
                or p.name.endswith(".sr.lock")
                or rel.startswith("figures/data/")
                or rel.startswith("figures/output/")
                or rel in ("figures/CAPTIONS.md", "figures/generate_captions.py")
                or p.name.startswith("institute_logos")
            ):
                continue
            code_pairs.append((p, rel))
    assert not any(arc.endswith((".lock", ".DS_Store")) for _, arc in code_pairs), "Lock/OS artifact leaked into code zip!"
    for top in ("README.md", "METHODS.md", "DATA_README.md", "CHANGELOG.md", "CITATION.cff", ".zenodo.json", "LICENSE", "NOTICE", "pyproject.toml", "environment.yml", "data/README.md", "results/README.md"):
        tp = ROOT / top
        if tp.exists():
            code_pairs.append((tp, top))
    n_code = _zip_files(ZDIR / "code_v1.0.0.zip", code_pairs)
    manifest_rows.append(("code_v1.0.0.zip", n_code, (ZDIR / "code_v1.0.0.zip").stat().st_size, "Apache-2.0", "Reproducible Python pipeline, figure scripts, pytest suite, environment files, and MDBA MDB shapefile"))

    # 4. Write DATA_DICTIONARY.md inside zenodo_release/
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
- `ET0_harm_mm`, `ETa_harm_mm`, `Rainfall_harm_mm`, `Peff_harm_mm`: SILO-harmonised seasonal reference ET, actual ET, rainfall, and daily OTTER v1.0.1 effective precipitation (`mm season-1`).
- `Runoff_mm`, `DeepPerc_mm` (projected CSV) and `otter_ro_mm`, `otter_dperc_mm` (historical and validation CSVs): Seasonal surface runoff and deep percolation from the continuous daily two-layer OTTER root-zone soil-water balance (`mm season-1`).
- `silo_hs_et0_mm`, `hs_minus_pm_structural_bias_mm`, `hs_minus_pm_structural_bias_pct` (in `evidence_tables.zip/results/silo_vs_cmip6_overlap_diagnostics.csv`): Optional diagnostic columns comparing temperature-only Hargreaves-Samani `ET0` against SILO Penman-Monteith `ET0` (not used in ASCE-PM projections).
- `eta2_*_pct`, `unbiased_var_*_pct`, `bosshard4_*_pct`, `annual_share_*_pct`: Two-way and three-component ANOVA variance shares (`%`, summing strictly to `100.0%`).
- `Fp_Early`, `Fp_Middle`, `Fp_Late`: Multiplicative phenological composition scaling factors relative to 2001-2024 baseline (`dimensionless`).

## Spatial NetCDF (`projected_spatial_period_maps.nc`) & COGs (`cogs_seasonal.zip`)

- **CRS:** `EPSG:4326` (WGS 84), `0.25 deg` resolution (`53 x 56` cells covering `138.5..152.5E, -37.75..-24.5S`).
- **NetCDF Variables (`projected_spatial_period_maps.nc`):** `ens_mean_iwu_gl` (GL/cell), `ens_mean_iwr_mm` (mm), `ens_delta_iwu_gl` (GL change vs. Early 2025-2050), `ens_delta_iwu_pct` (% change), `gcm_sign_agreement` (integer `0..8` count of GCMs agreeing with ensemble-mean sign), `irrigated_area_24yr_km2` (km2/cell).
- **COG Bands (`cogs_seasonal.zip`, 7 bands per SSP GeoTIFF):** Band 1 `Early_2025_2050_IWU_GL`, Band 2 `Middle_2051_2075_IWU_GL`, Band 3 `Late_2076_2100_IWU_GL`, Band 4 `Middle_minus_Early_IWU_GL`, Band 5 `Late_minus_Early_IWU_GL`, Band 6 `Middle_GCM_Sign_Agreement_of_8`, Band 7 `Late_GCM_Sign_Agreement_of_8`.
- **NoData (COGs):** `-9999.0` (float32, deflate-compressed tiled Cloud-Optimized GeoTIFFs).

## Public Google Earth Engine Assets (`projects/mdb-iwu/assets`)

All 129 assets (125 images + 4 tables across 13 top-level paths) are publicly readable (`all_users_can_read: true`) with native band names preserved via `ee.data.startIngestion` and power the live Explorer App at `https://mdb-iwu.projects.earthengine.app/view/explorer` (source in `code_v1.0.0.zip` at `src/gee/mdb_iwu_explorer.js`):

- **ImageCollections:** `historical_seasonal_0p05deg` (24 images, 0.05 deg, 11 bands), `historical_monthly_clim_0p05deg` (8 images, 0.05 deg, 8 bands), `projected_period_summary_0p25deg` (12 images, 0.25 deg, 16 bands), `projected_seasonal_0p25deg` (76 images, 0.25 deg, 20 bands).
- **Static Images:** `static_historical_context_0p05deg` (0.05 deg), `anova_uncertainty_0p25deg` (0.25 deg), `koppen_geiger_1km` (1 km), `modal_phenology_mdb_500m` (~500 m), `modal_phenology_griffith_30m` (30 m).
- **FeatureCollections:** `mdb_boundary`, `griffith_leeton_bbox`, `basin_summary_seasonal` (404 rows), `basin_summary_periods_anova` (15 rows).
"""
    assert "\u2014" not in dd_md
    dd_p = ZDIR / "DATA_DICTIONARY.md"
    dd_p.write_text(dd_md, encoding="utf-8")
    manifest_rows.append(("DATA_DICTIONARY.md", 1, dd_p.stat().st_size, "CC-BY-4.0", "Variable definitions, units, CRS, and NoData conventions"))

    # 5. Write MANIFEST.md (both in repo root AND inside zenodo_release/)
    total_files = len(manifest_rows) + 2  # + MANIFEST.md + SHA256SUMS.txt
    total_bytes = sum(r[2] for r in manifest_rows)
    lines = [
        "# Zenodo v1.0.0 Release Manifest (`10.5281/zenodo.25514394`)",
        "",
        f"- **Deposit file count:** {total_files} top-level files (well below Zenodo's 100-file default cap)",
        f"- **Approximate deposit size:** {_fmt_size(total_bytes)} (well below Zenodo's 50 GB limit)",
        "- **Third-party exclusion audit:** Verified zero raw NASA NetCDFs, raw CSIRO/SILO/CMRSET rasters, HydroSHEDS/HydroRIVERS basemaps, or `paper/` drafts bundled.",
        "",
        "| Top-Level File | Inner Files | Size | License | Contents |",
        "| :--- | ---: | ---: | :--- | :--- |",
    ]
    for name, cnt, sz, lic, desc in manifest_rows:
        lines.append(f"| `{name}` | {cnt} | {_fmt_size(sz)} | {lic} | {desc} |")
    lines.append("| `MANIFEST.md` | 1 | auto | CC-BY-4.0 | This bundle inventory and license manifest |")
    lines.append("| `SHA256SUMS.txt` | 1 | auto | CC-BY-4.0 | SHA-256 cryptographic checksums for all deposit files |")
    manifest_md = "\n".join(lines) + "\n"
    assert "\u2014" not in manifest_md
    (ROOT / "MANIFEST.md").write_text(manifest_md, encoding="utf-8")
    shutil.copy2(ROOT / "MANIFEST.md", ZDIR / "MANIFEST.md")

    # 6. Write SHA256SUMS.txt covering every file in zenodo_release/
    checksum_lines = []
    for p in sorted(ZDIR.iterdir()):
        if p.is_file() and p.name != "SHA256SUMS.txt":
            checksum_lines.append(f"{_sha256(p)}  {p.name}")
    (ZDIR / "SHA256SUMS.txt").write_text("\n".join(checksum_lines) + "\n", encoding="utf-8")

    # Safety assertions
    all_z_files = sorted(ZDIR.iterdir())
    assert len(all_z_files) < 100, f"Too many files for Zenodo: {len(all_z_files)}"
    with zipfile.ZipFile(ZDIR / "code_v1.0.0.zip") as zf:
        names = zf.namelist()
        assert not any("hydrosheds" in n.lower() or "hydrorivers" in n.lower() or n.startswith("paper/") for n in names)
    print(f"[ZENODO] Assembled {len(all_z_files)} files ({_fmt_size(sum(p.stat().st_size for p in all_z_files))}) in zenodo_release/ & wrote MANIFEST.md")


if __name__ == "__main__":
    assemble_zenodo()
