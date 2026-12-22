"""Single-source-of-truth configuration for the MDB IWU pipeline.

Defines paths, study-area boundaries, climate-ensemble metadata, seasonal
windows, Earth Engine catalog IDs, and Zenodo provenance constants.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Dict, List, Tuple

# ---------------------------------------------------------------------------
# Repository paths (relative to repo root; never hardcode user paths)
# ---------------------------------------------------------------------------
REPO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPO_ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
INTERIM_DIR = DATA_DIR / "interim"
PROCESSED_DIR = DATA_DIR / "processed"
RESULTS_DIR = REPO_ROOT / "results"
FIGURES_DIR = REPO_ROOT / "figures"
FIGURES_DATA_DIR = FIGURES_DIR / "data"
FIGURES_OUT_DIR = FIGURES_DIR / "output"

MDB_BOUNDARY_SHP = DATA_DIR / "MDB_shapefile" / "mdb_boundary.shp"
SILO_DAILY_DIR = RAW_DIR / "silo_mdb_daily"
SLGA_SOILS_DIR = RAW_DIR / "slga_soils"
CMIP6_DAILY_GEE_DIR = RAW_DIR / "nex_gddp_daily_gee"
CMIP6_DAILY_ASCE_DIR = RAW_DIR / "nex_gddp_daily_asce_pm"
MERIT_ELEV_025_NC = PROCESSED_DIR / "mdb_merit_elev_0p25deg.nc"
GEE_MERIT_DEM_ASSET = "MERIT/DEM/v1_0_3"

# Bounding boxes (west, south, east, north) in EPSG:4326
# Snapped slightly outside MDB_BOUNDARY_SHP (138.57..152.49E, -37.68..-24.59S)
MDB_BOUNDS_4326: Tuple[float, float, float, float] = (138.5, -37.75, 152.5, -24.5)
# Griffith-Leeton sub-region in the Murrumbidgee catchment (manuscript Fig. 2)
GRIFFITH_LEETON_BOUNDS_4326: Tuple[float, float, float, float] = (145.3, -35.1, 146.7, -34.1)

# Equal-area CRS for Australian area computations (GDA2020 / Australian Albers)
AUS_ALBERS_EPSG = 9473

# ---------------------------------------------------------------------------
# Temporal windows (ending-year irrigation-season convention: Sep y-1 to Apr y)
# ---------------------------------------------------------------------------
IRRIGATION_MONTHS: List[int] = [9, 10, 11, 12, 1, 2, 3, 4]
OFFSEASON_MONTHS: List[int] = [5, 6, 7, 8]
ALL_MONTHS: List[int] = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]

# OTTER v1.0.1 daily two-layer root-zone soil-water balance defaults
# (Doherty et al., 2026; WATRS Lab, CSU Monterey Bay, Apache-2.0)
OTTER_MAD_FRAC = 0.50
OTTER_INIT_DRU_FRAC = 0.50
OTTER_INIT_DRL_FRAC = 0.50
OTTER_MAD_SENSITIVITY = (0.30, 0.50, 0.70, 1.00)
HIST_SEASON_START = 2001       # Sep 2000 - Apr 2001
HIST_SEASON_END = 2024         # Sep 2023 - Apr 2024
CAL_SEASON_START = 2001        # Calibration window for out-of-sample validation
CAL_SEASON_END = 2016
VAL_SEASON_START = 2017        # Validation window (n = 8 seasons)
VAL_SEASON_END = 2024

# NEX-GDDP-CMIP6 historical experiment ends Dec 2014; overlap seasons 2001-2014
# use historical experiment, and 2015-2024 can be evaluated with SSP2-4.5 continuity.
CMIP6_HIST_EXP_END_YEAR = 2014

PROJ_SEASON_START = 2025       # Sep 2024 - Apr 2025
PROJ_SEASON_END = 2100         # Sep 2099 - Apr 2100

FUTURE_PERIODS: Dict[str, Tuple[int, int]] = {
    "Early (2025-2050)": (2025, 2050),
    "Middle (2051-2075)": (2051, 2075),
    "Late (2076-2100)": (2076, 2100),
}

PHENOLOGY_PERIODS: Dict[str, Tuple[int, int]] = {
    "Early (2001-2008)": (2001, 2008),
    "Middle (2009-2016)": (2009, 2016),
    "Late (2017-2024)": (2017, 2024),
}

# ---------------------------------------------------------------------------
# Climate ensemble metadata (8 complete GCMs; CESM2 explicitly excluded)
# ---------------------------------------------------------------------------
ACTIVE_GCMS: List[str] = [
    "ACCESS-CM2",
    "ACCESS-ESM1-5",
    "CMCC-ESM2",
    "CNRM-ESM2-1",
    "EC-Earth3",
    "MPI-ESM1-2-HR",
    "NorESM2-MM",
    "UKESM1-0-LL",
]

EXCLUDED_GCMS: Dict[str, str] = {
    "CESM2": "Daily tasmax and tasmin are unavailable in NASA NEX-GDDP-CMIP6 across all SSPs and years.",
}

GCM_METADATA: List[Dict[str, str]] = [
    {
        "gcm": "ACCESS-CM2",
        "institution": "CSIRO-ARCCSS (Australia)",
        "native_resolution": "1.875 deg x 1.25 deg (~180 km)",
        "variant": "r1i1p1f1",
        "calendar": "proleptic_gregorian",
        "status": "Included",
    },
    {
        "gcm": "ACCESS-ESM1-5",
        "institution": "CSIRO (Australia)",
        "native_resolution": "1.875 deg x 1.25 deg (~180 km)",
        "variant": "r1i1p1f1",
        "calendar": "proleptic_gregorian",
        "status": "Included",
    },
    {
        "gcm": "CMCC-ESM2",
        "institution": "CMCC (Italy)",
        "native_resolution": "1.25 deg x 0.94 deg (~100 km)",
        "variant": "r1i1p1f1",
        "calendar": "noleap",
        "status": "Included",
    },
    {
        "gcm": "CNRM-ESM2-1",
        "institution": "CNRM-CERFACS (France)",
        "native_resolution": "1.4 deg x 1.4 deg (~150 km)",
        "variant": "r1i1p1f2",
        "calendar": "gregorian",
        "status": "Included",
    },
    {
        "gcm": "EC-Earth3",
        "institution": "EC-Earth Consortium (Europe)",
        "native_resolution": "0.70 deg x 0.70 deg (~80 km)",
        "variant": "r1i1p1f1",
        "calendar": "proleptic_gregorian",
        "status": "Included",
    },
    {
        "gcm": "MPI-ESM1-2-HR",
        "institution": "MPI-M (Germany)",
        "native_resolution": "0.94 deg x 0.94 deg (~100 km)",
        "variant": "r1i1p1f1",
        "calendar": "proleptic_gregorian",
        "status": "Included",
    },
    {
        "gcm": "NorESM2-MM",
        "institution": "NCC (Norway)",
        "native_resolution": "1.25 deg x 0.94 deg (~100 km)",
        "variant": "r1i1p1f1",
        "calendar": "noleap",
        "status": "Included",
    },
    {
        "gcm": "UKESM1-0-LL",
        "institution": "MOHC (United Kingdom)",
        "native_resolution": "1.875 deg x 1.25 deg (~180 km)",
        "variant": "r1i1p1f2",
        "calendar": "360_day",
        "status": "Included",
    },
    {
        "gcm": "CESM2",
        "institution": "NCAR (USA)",
        "native_resolution": "1.25 deg x 0.94 deg (~100 km)",
        "variant": "r4i1p1f1",
        "calendar": "noleap",
        "status": "Excluded (no tasmax/tasmin in NEX-GDDP-CMIP6)",
    },
]

SSP_CODE_TO_LABEL: Dict[str, str] = {
    "ssp126": "SSP1-2.6",
    "ssp245": "SSP2-4.5",
    "ssp370": "SSP3-7.0",
    "ssp585": "SSP5-8.5",
}
SSP_LABEL_TO_CODE: Dict[str, str] = {v: k for k, v in SSP_CODE_TO_LABEL.items()}
ACTIVE_SSPS: List[str] = list(SSP_CODE_TO_LABEL.values())

AREA_SCENARIOS: Dict[str, float] = {
    "Minus 10 percent": 0.9,
    "Historical mean": 1.0,
    "Plus 10 percent": 1.1,
}

# ---------------------------------------------------------------------------
# CSIRO Collection 73785 phenological classes
# ---------------------------------------------------------------------------
CSIRO_IRRIGATED_CLASSES: Dict[int, str] = {
    1: "Cotton-like summer crops",
    2: "Rice-like crops",
    3: "Orchards or annual pastures",
    4: "Irrigated pastures",
    5: "Seasonal irrigated crops",
}
CSIRO_NON_IRRIGATED_CLASSES = (0, 6, 7)

# ---------------------------------------------------------------------------
# Koppen-Geiger classes (Beck et al., 2023 integer encoding)
# ---------------------------------------------------------------------------
KG_CODE_TO_LABEL: Dict[int, str] = {
    1: "Af", 2: "Am", 3: "Aw",
    4: "BWh", 5: "BWk", 6: "BSh", 7: "BSk",
    8: "Csa", 9: "Csb", 10: "Csc",
    11: "Cwa", 12: "Cwb", 13: "Cwc",
    14: "Cfa", 15: "Cfb", 16: "Cfc",
    17: "Dsa", 18: "Dsb", 19: "Dsc", 20: "Dsd",
    21: "Dwa", 22: "Dwb", 23: "Dwc", 24: "Dwd",
    25: "Dfa", 26: "Dfb", 27: "Dfc", 28: "Dfd",
    29: "ET", 30: "EF",
}
# Primary MDB irrigated KG modeling strata (each stratum has >= 33 cells
# at 0.25 deg and >= 395 cells at 0.05 deg; minor <1% pockets BWh [3 cells, 0.24%],
# BWk [1 cell, 0.06%], and Csb [7 cells, 0.60%] are merged into climatically adjacent
# strata for modeling while ALL raw KG classes are retained in descriptive & aridification tables).
KG_MAJOR_ZONES: List[str] = ["BSh", "BSk", "Cfa", "Cfb"]
KG_MINOR_MERGE_MAP: Dict[str, str] = {
    "BWh": "BSh",
    "BWk": "BSk",
    "Csa": "BSk",
    "Csb": "Cfb",
    "Cwa": "Cfa",
    "Cwb": "Cfb",
    "Aw": "BSh",
}

# ---------------------------------------------------------------------------
# Upstream data portals, Earth Engine catalog IDs, and Zenodo DOI
# ---------------------------------------------------------------------------
EE_PROJECT_ENV = "EE_PROJECT"
EE_PROJECT_FALLBACK = "irrigation-status-474718"
EE_HIGH_VOLUME_URL = "https://earthengine-highvolume.googleapis.com"
GEE_ASSET_ROOT = f"projects/{EE_PROJECT_FALLBACK}/assets/mdb_iwu"
GCS_STAGING_BUCKET = "mdb-iwu-mapping-474718"
GEE_STAGING_DIR = PROCESSED_DIR / "gee_staging"

# GEE main catalog assets (cite Gorelick et al., 2017)
GEE_CMRSET_ASSET = "TERN/AET/CMRSET_LANDSAT_V2_2"
GEE_NEX_GDDP_ASSET = "NASA/GDDP-CMIP6"
GEE_SLGA_ASSET_ROOT = "CSIRO/SLGA"

# GEE Community Catalog assets (cite Roy, Majumdar, & Swetnam, 2026, Earth's Future)
GEE_COMM_FAO_AWC_ASSET = "projects/sat-io/open-datasets/FAO/HWSD_V2_SMU"

# Direct public portals
CSIRO_DAP_COLLECTION_ID = 73785
CSIRO_DAP_URL = f"https://data.csiro.au/dap/ws/v2/collections/{CSIRO_DAP_COLLECTION_ID}"
CSIRO_DOI = "10.25919/te6k-s377"
SILO_S3_BASE = "https://s3-ap-southeast-2.amazonaws.com/silo-open-data/Official/annual"
NASA_NEX_S3_BASE = "https://nex-gddp-cmip6.s3.us-west-2.amazonaws.com"
NASA_NEX_NCSS_BASE = "https://ds.nccs.nasa.gov/thredds/ncss/grid/AMES/NEX/GDDP-CMIP6"
BECK_KG_FIGSHARE_URL = "https://ndownloader.figshare.com/files/61012822"
BECK_KG_DOI = "10.1038/s41597-023-02549-6"

# Reserved Zenodo v1.0.0 DOI
ZENODO_VERSION_DOI = "10.5281/zenodo.25514394"
ZENODO_TITLE = (
    "Historical and CMIP6-projected irrigation water use for the Murray-Darling "
    "Basin, Australia (2001-2100): Monthly and seasonal gridded datasets, "
    "uncertainty decompositions, and code"
)


def resolve_ee_project() -> str:
    """Resolve Google Earth Engine cloud project ID."""
    env_proj = os.environ.get(EE_PROJECT_ENV) or os.environ.get("EARTH_ENGINE_PROJECT")
    if env_proj:
        return env_proj
    cred = Path.home() / ".config" / "earthengine" / "credentials"
    if cred.exists():
        try:
            proj = json.loads(cred.read_text(encoding="utf-8")).get("project")
            if proj:
                return proj
        except (ValueError, OSError):
            pass
    return EE_PROJECT_FALLBACK


def ee_initialize(project: str | None = None) -> str:
    """Initialize Earth Engine on the high-volume endpoint and return project ID."""
    import ee

    proj = project or resolve_ee_project()
    ee.Initialize(project=proj, opt_url=EE_HIGH_VOLUME_URL)
    return proj


def season_months(ending_year: int) -> List[Tuple[int, int]]:
    """Return ordered (calendar_year, month) tuples for a Sep-Apr irrigation season."""
    return [
        (ending_year - 1, 9),
        (ending_year - 1, 10),
        (ending_year - 1, 11),
        (ending_year - 1, 12),
        (ending_year, 1),
        (ending_year, 2),
        (ending_year, 3),
        (ending_year, 4),
    ]


def ensure_dirs() -> None:
    """Create standard local working directories if missing."""
    for d in (RAW_DIR, INTERIM_DIR, PROCESSED_DIR, RESULTS_DIR, FIGURES_DATA_DIR, FIGURES_OUT_DIR):
        d.mkdir(parents=True, exist_ok=True)
