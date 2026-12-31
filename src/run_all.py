"""Single-entry-point end-to-end pipeline runner for `mdb-iwu-mapping`.

Executes all computational phases in deterministic order and optionally
regenerates all publication figures:

    python3 -m src.run_all                # Run Phases 1-4 (assumes raw inputs present)
    python3 -m src.run_all --with-fetch   # Download missing inputs, then run Phases 1-4
    python3 -m src.run_all --with-figures # Run Phases 1-4 + render all publication figures
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time

from src import config as cfg


def _run_module(mod: str, extra_args: list[str] | None = None) -> None:
    cmd = [sys.executable, "-m", mod] + (extra_args or [])
    print(f"\n[RUN-ALL] >>> {' '.join(cmd)}", flush=True)
    t0 = time.time()
    subprocess.run(cmd, check=True)
    print(f"[RUN-ALL] <<< {mod} finished in {time.time() - t0:.1f}s", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description="End-to-end MDB IWU reproducible pipeline runner.")
    parser.add_argument("--with-fetch", action="store_true", help="Fetch missing upstream inputs before running.")
    parser.add_argument("--with-figures", action="store_true", help="Also generate all publication figures.")
    args = parser.parse_args()

    t_start = time.time()
    if args.with_fetch:
        _run_module("src.fetch_inputs", ["--only", "kg", "awc", "slga", "csiro", "merit"])
        _run_module("src.spatial_harmonise")
        _run_module("src.fetch_silo_fast", ["--vars", "daily_rain", "et_short_crop", "max_temp", "min_temp", "--workers", "16"])
        _run_module("src.gee.fetch_cmrset_gee", ["--all-months", "--season-workers", "4", "--gee-workers", "4"])
        _run_module("src.gee.fetch_cmip6_gee", ["--workers", "20"])
        _run_module("src.gee.fetch_cmip6_s3_worker", ["--ssps", "ssp126", "ssp370"])
    else:
        _run_module("src.spatial_harmonise")

    _run_module("src.historical_validation")
    _run_module("src.silo_harmonise")
    _run_module("src.run_projections")

    if args.with_figures:
        _run_module("figures.fetch_data")
        _run_module("figures.make_fig1_study_area")
        _run_module("figures.make_fig2_workflow")
        _run_module("figures.make_fig4_phenology")
        _run_module("figures.make_water_balance_maps")
        _run_module("figures.make_main_charts")
        _run_module("figures.make_fig9_spatial_iwu")
        _run_module("figures.make_si_figures")
        if (cfg.PROCESSED_DIR / "mdb_globgm_wtd_1km.nc").exists() or list((cfg.RAW_DIR / "globgm_wtd").glob("*.nc")):
            _run_module("figures.make_fig_s9_globgm_wtd")
        _run_module("figures.make_graphical_abstract")
        if (cfg.FIGURES_DIR / "generate_captions.py").exists():
            _run_module("figures.generate_captions")

    print(f"\n[RUN-ALL] Pipeline completed cleanly in {time.time() - t_start:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
