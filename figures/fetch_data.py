"""Fetch third-party cartographic basemaps into gitignored `figures/data/`.

Third-party basemaps (HydroSHEDS, HydroRIVERS, ABS/Geoscience Australia
boundaries) are used strictly for cartographic context in publication maps and
are NEVER redistributed inside the CC-BY-4.0 Zenodo deposit.

Sources fetched:
  1. HydroSHEDS 15 arc-second void-filled DEM (Australia: `hyd_au_dem_15s.zip`)
  2. HydroRIVERS v1.0 (Australia: `HydroRIVERS_v10_au_shp.zip`)
  3. Australian states & territories (ABS ASGS Edition 3, GDA2020, simplified
     or Natural Earth 10m admin-1 states/provinces filtered to Australia)
"""

from __future__ import annotations

import urllib.request
import zipfile
from pathlib import Path

from src import config as cfg

UA = {
    "User-Agent": (
        "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
        "AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"
    )
}

SOURCES = [
    dict(
        name="HydroSHEDS 15\" DEM (Australia)",
        url="https://data.hydrosheds.org/file/hydrosheds-v1-dem/hyd_au_dem_15s.zip",
        dest="hyd_au_dem_15s.zip",
        unzip="dem",
    ),
    dict(
        name="HydroRIVERS v1.0 (Australia)",
        url="https://data.hydrosheds.org/file/HydroRIVERS/HydroRIVERS_v10_au_shp.zip",
        dest="HydroRIVERS_v10_au_shp.zip",
        unzip="hydrorivers",
    ),
    dict(
        name="ABS ASGS Ed.3 Australian States & Territories (2021, GDA2020)",
        url="https://www.abs.gov.au/statistics/standards/australian-statistical-geography-standard-asgs-edition-3/jul2021-jun2026/access-and-downloads/digital-boundary-files/STE_2021_AUST_SHP_GDA2020.zip",
        dest="STE_2021_AUST_SHP_GDA2020.zip",
        unzip="abs_states",
    ),
]


def fetch_one(src: dict, data_dir: Path) -> None:
    out = data_dir / src["dest"]
    if out.exists() and out.stat().st_size > 10_000:
        print(f"  {src['name']}: already present ({out.stat().st_size / 1e6:.1f} MB)", flush=True)
    else:
        print(f"  {src['name']}: downloading...", flush=True)
        tmp = out.with_suffix(out.suffix + ".part")
        req = urllib.request.Request(src["url"], headers=UA)
        with urllib.request.urlopen(req, timeout=300) as r, tmp.open("wb") as fh:
            while True:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                fh.write(chunk)
        tmp.replace(out)
        print(f"    saved {out.stat().st_size / 1e6:.1f} MB", flush=True)

    if src.get("unzip"):
        target = data_dir / src["unzip"]
        if not target.is_dir() or not any(target.iterdir()):
            target.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(out) as zf:
                zf.extractall(target)
            print(f"    extracted -> {src['unzip']}/", flush=True)


def main() -> int:
    data_dir = cfg.FIGURES_DATA_DIR
    data_dir.mkdir(parents=True, exist_ok=True)
    print(f"Fetching cartographic basemaps into {data_dir}\n", flush=True)
    for src in SOURCES:
        fetch_one(src, data_dir)
    print("\nBasemap fetch complete.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
