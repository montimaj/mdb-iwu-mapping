/**
 * MDB-IWU Explorer: Historical (2001-2024) and SILO-Harmonised CMIP6-Projected
 * (2025-2100) Irrigation Water Use Atlas for Australia's Murray-Darling Basin.
 *
 * Live App:      https://mdb-iwu.projects.earthengine.app/view/explorer
 * Cloud Project: mdb-iwu
 * Asset Root:    projects/mdb-iwu/assets
 *
 * Paste into the Earth Engine Code Editor (https://code.earthengine.google.com/)
 * and click Apps -> Publish. Viewers do NOT need an Earth Engine account once
 * published and all assets carry public read ACLs (`all_users_can_read: true`).
 *
 * DESIGN PRINCIPLES AND SCIENTIFIC SAFEGUARDS
 * -------------------------------------------
 *  1. Zero-centered diverging ramps: Earth Engine stretches palettes linearly
 *     across [min, max]. `divergingFor(lo, hi)` slices the full diverging ramp
 *     around zero so neutral white ALWAYS corresponds to 0% or 0 GL change,
 *     even when a user fits or edits asymmetric display limits.
 *  2. Low GCM sign-agreement safeguard: On projected change maps, cells where
 *     fewer than 6 of 8 GCMs agree on the sign of change are masked by default
 *     (matching manuscript Figure 9 stippling), with an explicit toggle to
 *     inspect unmasked cells alongside the per-pixel X/8 agreement readout.
 *  3. Distinct hue families: Projected magnitudes (YlGnBu), signed changes
 *     (RdBu reversed: blue decrease, red increase), inter-GCM uncertainty SD
 *     (Purples), ANOVA shares (Teal / Amber / Slate), Crop Phenology (Okabe-Ito
 *     categorical), and Koppen-Geiger climate zones (Beck et al., 2023 palette)
 *     never share misleading palettes.
 *  4. Full multi-scale dataset coverage:
 *       - Mode 1: Projected IWU, change, uncertainty, drivers, and sensitivity (0.25 deg, 2025-2100)
 *       - Mode 2: Historical observations, validation bias, monthly ET0F, and trend (0.05 deg, 2001-2024)
 *       - Mode 3: Spatial two-way unbiased ANOVA uncertainty decomposition (0.25 deg)
 *       - Mode 4: CSIRO modal crop phenology shifts (500 m MDB and 30 m Griffith-Leeton)
 *       - Mode 5: Koppen-Geiger climate zones and 2071-2099 aridification (1 km)
 *       - Mode 6: Shallow groundwater water table depth & subsidy zones (1 km GLOBGM_CMIP6, 1960-2100)
 *  5. Linked Split-Map Swipe Comparison: One-click wipe comparison for SSP1-2.6
 *     vs. SSP5-8.5, Early vs. Late 30 m Griffith-Leeton crop phenology, Present
 *     vs. 2071-2099 Koppen-Geiger climate zones, Modeled vs. CSIRO IWU, and
 *     1 km Historical WTD vs. SSP5-8.5 WTD change.
 *  6. Single-source-of-truth Basin/Zone Dashboard + Per-Pixel Inspector: Click
 *     any pixel for Koppen-Geiger shift, 1 km GLOBGM shallow water table depth
 *     & subsidy class, 2025-2100 multi-SSP trajectories, +/-1 SD inter-GCM
 *     uncertainty envelope, 2001-2024 historical validation series, and Sep-Apr
 *     monthly ET0F seasonal profile.
 */

// ------------------------------------------------------------------ assets
var ASSET_ROOT = 'projects/mdb-iwu/assets';

var HIST_SEAS_COL   = ee.ImageCollection(ASSET_ROOT + '/historical_seasonal_0p05deg');
var HIST_CLIM_COL   = ee.ImageCollection(ASSET_ROOT + '/historical_monthly_clim_0p05deg');
var PROJ_PERIOD_COL = ee.ImageCollection(ASSET_ROOT + '/projected_period_summary_0p25deg');
var PROJ_SEAS_COL   = ee.ImageCollection(ASSET_ROOT + '/projected_seasonal_0p25deg');

var STATIC_HIST_IMG = ee.Image(ASSET_ROOT + '/static_historical_context_0p05deg');
var ANOVA_IMG       = ee.Image(ASSET_ROOT + '/anova_uncertainty_0p25deg');
var KG_IMG          = ee.Image(ASSET_ROOT + '/koppen_geiger_1km');
var PHENO_MDB_IMG   = ee.Image(ASSET_ROOT + '/modal_phenology_mdb_500m');
var PHENO_GL_IMG    = ee.Image(ASSET_ROOT + '/modal_phenology_griffith_30m');
var WTD_IMG         = ee.Image(ASSET_ROOT + '/globgm_shallow_wtd_1km');

var MDB_FC          = ee.FeatureCollection(ASSET_ROOT + '/mdb_boundary');
var GL_BBOX_FC      = ee.FeatureCollection(ASSET_ROOT + '/griffith_leeton_bbox');
var BASIN_SEAS_FC   = ee.FeatureCollection(ASSET_ROOT + '/basin_summary_seasonal');
var BASIN_ANOVA_FC  = ee.FeatureCollection(ASSET_ROOT + '/basin_summary_periods_anova');

// ------------------------------------------------------------------ theme
var INK     = '#1a202c';
var MUTED   = '#5f6b7a';
var ACCENT  = '#0f6e6e';
var BORDER  = '#d9e2ec';
var PANELBG = '#f8fafc';

// CVD-safe palettes aligned with manuscript figures
var PAL_MAG_BLUE  = ['#f7fbff', '#deebf7', '#c6dbef', '#9ecae1', '#6baed6', '#3182bd', '#08519c'];
var PAL_MAG_YLGNB = ['#ffffd9', '#edf8b1', '#c7e9b4', '#7fcdbb', '#41b6c4', '#1d91c0', '#225ea8', '#0c2c84'];
var PAL_WARM      = ['#fff7ec', '#fee8c8', '#fdd49e', '#fdbb84', '#fc8d59', '#ef6548', '#d7301f', '#990000'];
var PAL_RAIN      = ['#f7fcf5', '#e5f5e0', '#c7e9c0', '#a1d99b', '#74c476', '#31a354', '#006d2c'];
var PAL_ETOF      = ['#f7fcf0', '#e0f3db', '#ccebc5', '#a8ddb5', '#7bccc4', '#4eb3d3', '#2b8cbe', '#08589e'];
var PAL_SIGMA     = ['#fcfbfd', '#efedf5', '#dadaeb', '#bcbddc', '#9e9ac8', '#807dba', '#6a51a3', '#4a1486'];
// Diverging: blue = decrease, white = 0, red = increase (higher water demand)
var PAL_DIV_DEMAND = ['#2166ac', '#67a9cf', '#d1e5f0', '#f7f7f7', '#fddbc7', '#ef8a62', '#b2182b'];
// Sign agreement (0..8 GCMs): muted grey (<6) -> teal/navy (6..8 robust)
var PAL_AGREE     = ['#e2e8f0', '#cbd5e1', '#94a3b8', '#64748b', '#93c5fd', '#60a5fa', '#2b8cbe', '#0868ac', '#084081'];

// Categorical palettes
// ANOVA dominant source: 1=GCM (sky-blue), 2=SSP (vermilion), 3=Residual (slate-grey)
var PAL_ANOVA_DOM = ['#0072b2', '#d55e00', '#64748b'];
// CSIRO Phenology classes 1..5
var PAL_PHENO     = ['#d55e00', '#0072b2', '#009e73', '#e69f00', '#cc79a7'];
var PHENO_LABELS  = [
  '1: Cotton-like summer crops',
  '2: Rice-like crops',
  '3: Orchards or annual pastures',
  '4: Irrigated pastures',
  '5: Seasonal irrigated crops'
];
// Koppen-Geiger Beck et al. (2023) colors for MDB-relevant codes remapped 1..10 (including alpine Dfb/Dfc)
var KG_RAW_CODES  = [4, 5, 6, 7, 8, 9, 14, 15, 26, 27];
var KG_REMAP_IDS  = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10];
var PAL_KG_REMAP  = ['#d73027', '#fc8d59', '#f4a582', '#fee090', '#e6f598', '#abdda4', '#66c2a5', '#3288bd', '#5e4fa2', '#313695'];
var KG_LEGEND_ITEMS = [
  {color: '#d73027', label: 'BWh: Hot desert'},
  {color: '#fc8d59', label: 'BWk: Cold desert'},
  {color: '#f4a582', label: 'BSh: Hot semi-arid (northern MDB)'},
  {color: '#fee090', label: 'BSk: Cold semi-arid (southern MDB)'},
  {color: '#e6f598', label: 'Csa: Hot-summer Mediterranean'},
  {color: '#abdda4', label: 'Csb: Warm-summer Mediterranean'},
  {color: '#66c2a5', label: 'Cfa: Humid subtropical (eastern MDB)'},
  {color: '#3288bd', label: 'Cfb: Temperate oceanic (SE highlands)'},
  {color: '#5e4fa2', label: 'Dfb/Dfc: Alpine subarctic (Snowy Mountains)'}
];
var KG_CODE_NAMES = {
  3: 'Aw (Tropical savanna)', 4: 'BWh (Hot desert)', 5: 'BWk (Cold desert)',
  6: 'BSh (Hot semi-arid)', 7: 'BSk (Cold semi-arid)', 8: 'Csa (Hot-summer Med.)',
  9: 'Csb (Warm-summer Med.)', 11: 'Cwa', 12: 'Cwb', 14: 'Cfa (Humid subtropical)',
  15: 'Cfb (Temperate oceanic)', 26: 'Dfb (Warm-summer continental)',
  27: 'Dfc (Subarctic alpine)'
};
var PAL_KG_SHIFT = ['#cbd5e1', '#d73027', '#2b8cbe'];

// GLOBGM_CMIP6 1 km shallow water table depth (WTD) palettes (matching Fig. S9)
var PAL_WTD_DEPTH   = ['#08519c', '#2b8cbe', '#4eb3d3', '#7bccc4', '#ccebc5', '#fee391', '#fec44f', '#fe9929', '#d95f0e', '#993404'];
var PAL_WTD_DELTA   = ['#2166ac', '#67a9cf', '#d1e5f0', '#f7f7f7', '#fddbc7', '#ef8a62', '#b2182b'];
var PAL_WTD_SUBSIDY = ['#08519c', '#2ca25f', '#fe9929', '#cbd5e1'];
var WTD_SUBSIDY_ITEMS = [
  {color: '#08519c', label: '1: Direct root access (WTD <= crop rz)'},
  {color: '#2ca25f', label: '2: High capillary rise (rz < WTD <= rz + 2 m)'},
  {color: '#fe9929', label: '3: Moderate capillary zone (rz + 2 m < WTD <= 5 m)'},
  {color: '#cbd5e1', label: '4: Deep / uncoupled (WTD > 5 m)'}
];
var WTD_SUBSIDY_NAMES = {
  1: 'Direct root access (WTD <= rz)',
  2: 'High capillary rise (rz < WTD <= rz + 2 m)',
  3: 'Moderate capillary zone (rz + 2 m < WTD <= 5 m)',
  4: 'Deep / uncoupled (WTD > 5 m)'
};

// ------------------------------------------------------------------ color helpers
function niceUp(v) {
  if (!(v > 0)) return 1;
  var p = Math.pow(10, Math.floor(Math.log(v) / Math.LN10));
  var n = v / p;
  return (n <= 1 ? 1 : n <= 2 ? 2 : n <= 5 ? 5 : 10) * p;
}
function tidy(v) {
  return Math.abs(v) < 1e-9 ? 0 : parseFloat(v.toPrecision(12));
}
function hexToRgb(h) {
  return [parseInt(h.substring(1, 3), 16),
          parseInt(h.substring(3, 5), 16),
          parseInt(h.substring(5, 7), 16)];
}
function rgbToHex(c) {
  var s = '';
  for (var i = 0; i < 3; i++) {
    var v = Math.max(0, Math.min(255, Math.round(c[i]))).toString(16);
    s += v.length < 2 ? '0' + v : v;
  }
  return '#' + s;
}
function rampAt(stops, t) {
  t = Math.max(0, Math.min(1, t));
  var x = t * (stops.length - 1);
  var i = Math.min(Math.floor(x), stops.length - 2);
  var f = x - i;
  var a = hexToRgb(stops[i]), b = hexToRgb(stops[i + 1]);
  return rgbToHex([a[0] + (b[0] - a[0]) * f,
                   a[1] + (b[1] - a[1]) * f,
                   a[2] + (b[2] - a[2]) * f]);
}
function divergingFor(stops, lo, hi) {
  var m = Math.max(Math.abs(lo), Math.abs(hi));
  if (!(m > 0)) return stops;
  var t0 = (lo + m) / (2 * m), t1 = (hi + m) / (2 * m);
  var out = [], N = 25;
  for (var i = 0; i < N; i++) {
    out.push(rampAt(stops, t0 + (t1 - t0) * i / (N - 1)));
  }
  return out;
}

// ------------------------------------------------------------------ metric configs
var SSP_LIST = [
  {label: 'SSP1-2.6 (Low emissions)',         code: 'ssp126', shortLbl: 'SSP1-2.6'},
  {label: 'SSP2-4.5 (Intermediate)',          code: 'ssp245', shortLbl: 'SSP2-4.5'},
  {label: 'SSP3-7.0 (Regional rivalry)',      code: 'ssp370', shortLbl: 'SSP3-7.0'},
  {label: 'SSP5-8.5 (Very high emissions)',   code: 'ssp585', shortLbl: 'SSP5-8.5'}
];
var SSP_LABEL_TO_CODE = {};
var SSP_CODE_TO_SHORT = {};
SSP_LIST.forEach(function (s) {
  SSP_LABEL_TO_CODE[s.label] = s.code;
  SSP_CODE_TO_SHORT[s.code] = s.shortLbl;
});

var PERIOD_LIST = [
  {label: 'Early (2025-2050)',          code: 'early'},
  {label: 'Middle (2051-2075)',         code: 'middle'},
  {label: 'Late (2076-2100)',           code: 'late'},
  {label: 'Custom year range (2025-2100)...', code: 'custom'}
];
var PERIOD_LABEL_TO_CODE = {};
PERIOD_LIST.forEach(function (p) { PERIOD_LABEL_TO_CODE[p.label] = p.code; });

var PROJ_METRICS = {
  'Projected IWU Change vs. Early (%)': {
    band: 'delta_iwu_pct', unit: '%', min: -25, max: 25,
    palette: PAL_DIV_DEMAND, diverging: true, isDelta: true,
    customSupported: false
  },
  'Projected IWU Change vs. Early (GL/cell)': {
    band: 'delta_iwu_gl', unit: 'GL/cell', min: -5, max: 5,
    palette: PAL_DIV_DEMAND, diverging: true, isDelta: true,
    customSupported: false
  },
  'Ensemble Mean Seasonal IWU (GL/cell)': {
    band: 'iwu_gl', seasSuffix: 'iwu_gl', unit: 'GL/cell', min: 0, max: 35,
    palette: PAL_MAG_YLGNB, diverging: false, isDelta: false,
    customSupported: true
  },
  'Ensemble Mean Net IWR Depth (mm)': {
    band: 'iwr_mm', seasSuffix: 'iwr_mm', unit: 'mm', min: 200, max: 750,
    palette: PAL_WARM, diverging: false, isDelta: false,
    customSupported: true
  },
  'Inter-GCM Uncertainty SD (GL/cell)': {
    band: 'iwu_sd_gl', seasSuffix: 'iwu_sd_gl', unit: 'GL/cell', min: 0, max: 6,
    palette: PAL_SIGMA, diverging: false, isDelta: false,
    customSupported: true
  },
  'GCM Sign Agreement (of 8 GCMs)': {
    band: 'sign_agree', unit: 'GCMs', min: 0, max: 8,
    palette: PAL_AGREE, diverging: false, isDelta: false,
    customSupported: false
  },
  'Harmonised Seasonal ET0 (mm)': {
    band: 'et0_harm_mm', seasSuffix: 'et0_mm', unit: 'mm', min: 850, max: 1650,
    palette: PAL_WARM, diverging: false, isDelta: false,
    customSupported: true
  },
  'Harmonised Seasonal Rainfall (mm)': {
    band: 'rain_harm_mm', seasSuffix: 'rain_mm', unit: 'mm', min: 150, max: 650,
    palette: PAL_RAIN, diverging: false, isDelta: false,
    customSupported: true
  },
  'Phenology Shift: Early minus Late Crop Mix (GL)': {
    band: 'pheno_spread_gl', unit: 'GL/cell', min: 0, max: 2,
    palette: PAL_SIGMA, diverging: false, isDelta: false,
    customSupported: false
  },
  'Area Sensitivity: Plus 10% Footprint IWU (GL)': {
    band: 'iwu_area_plus10_gl', unit: 'GL/cell', min: 0, max: 40,
    palette: PAL_MAG_YLGNB, diverging: false, isDelta: false,
    customSupported: false
  }
};

var HIST_PRESETS = {
  'Full Record (2001-2024)':       [2001, 2024],
  'Millennium Drought (2007-2010)': [2007, 2010],
  'La Nina Wet Peak (2011-2012)':  [2011, 2012],
  'Calibration (2001-2016)':       [2001, 2016],
  'Validation (2017-2024)':        [2017, 2024],
  'Black Summer Drought (2019-2020)': [2019, 2020],
  'Custom years (2001-2024)...':   null
};

var HIST_METRICS = {
  'Modeled OTTER IWU (GL/cell)': {
    band: 'iwu_gl', unit: 'GL/cell', min: 0, max: 3.5, palette: PAL_MAG_YLGNB, diverging: false
  },
  'Net IWR Depth (mm)': {
    band: 'iwr_mm', unit: 'mm', min: 150, max: 750, palette: PAL_WARM, diverging: false
  },
  'CSIRO Reference IWU (GL/cell)': {
    band: 'ref_iwu_gl', unit: 'GL/cell', min: 0, max: 3.5, palette: PAL_MAG_YLGNB, diverging: false
  },
  'Model minus Reference Bias (GL/cell)': {
    band: 'bias_iwu_gl', unit: 'GL/cell', min: -1.5, max: 1.5, palette: PAL_DIV_DEMAND, diverging: true
  },
  'CMRSET Landsat ETa (mm)': {
    band: 'eta_mm', unit: 'mm', min: 450, max: 1050, palette: PAL_ETOF, diverging: false
  },
  'SILO Penman-Monteith ET0 (mm)': {
    band: 'et0_mm', unit: 'mm', min: 850, max: 1600, palette: PAL_WARM, diverging: false
  },
  'SILO Seasonal Rainfall (mm)': {
    band: 'rain_mm', unit: 'mm', min: 150, max: 700, palette: PAL_RAIN, diverging: false
  },
  'Seasonal Crop Coefficient ET0F': {
    band: 'etof', unit: 'ratio', min: 0.35, max: 0.85, palette: PAL_ETOF, diverging: false
  },
  'Active Irrigated Area (km2/cell)': {
    band: 'irrigated_area_km2', unit: 'km2', min: 0, max: 8, palette: PAL_MAG_BLUE, diverging: false
  },
  '24-yr Historical IWU Trend (Theil-Sen, GL/yr)': {
    band: 'hist_iwu_sen_slope_gl_yr', unit: 'GL/yr', min: -0.05, max: 0.05,
    palette: PAL_DIV_DEMAND, diverging: true, isStatic: true
  },
  'Monthly Climatology ET0F (Sep-Apr selector)': {
    band: 'etof_mean', unit: 'ratio', min: 0.35, max: 0.85, palette: PAL_ETOF, diverging: false, isClim: true
  }
};

var MONTH_ITEMS = [
  'All Season Mean (Sep-Apr)', 'Sep', 'Oct', 'Nov', 'Dec', 'Jan', 'Feb', 'Mar', 'Apr'
];

var ANOVA_METRICS = {
  'Dominant Uncertainty Source (GCM / SSP / Residual)': {
    suffix: 'dom_src', categorical: true
  },
  'GCM Model Variance Share (%)': {
    suffix: 'gcm_pct', unit: '%', min: 0, max: 80, palette: PAL_MAG_BLUE, diverging: false
  },
  'SSP Scenario Variance Share (%)': {
    suffix: 'ssp_pct', unit: '%', min: 0, max: 80, palette: PAL_WARM, diverging: false
  },
  'Residual / Interaction Share (%)': {
    suffix: 'resid_pct', unit: '%', min: 0, max: 100, palette: PAL_SIGMA, diverging: false
  }
};

var PHENO_LAYERS = {
  'MDB-wide 500 m: Full Record (2001-2024)':         {img: PHENO_MDB_IMG, band: 'modal_2001_2024'},
  'MDB-wide 500 m: Early Period (2001-2008)':        {img: PHENO_MDB_IMG, band: 'modal_2001_2008'},
  'MDB-wide 500 m: Middle Period (2009-2016)':       {img: PHENO_MDB_IMG, band: 'modal_2009_2016'},
  'MDB-wide 500 m: Late Period (2017-2024)':         {img: PHENO_MDB_IMG, band: 'modal_2017_2024'},
  'Griffith-Leeton 30 m: Full Record (2001-2024)':   {img: PHENO_GL_IMG,  band: 'modal_2001_2024'},
  'Griffith-Leeton 30 m: Early Period (2001-2008)':  {img: PHENO_GL_IMG,  band: 'modal_2001_2008'},
  'Griffith-Leeton 30 m: Middle Period (2009-2016)': {img: PHENO_GL_IMG,  band: 'modal_2009_2016'},
  'Griffith-Leeton 30 m: Late Period (2017-2024)':   {img: PHENO_GL_IMG,  band: 'modal_2017_2024'}
};

var KG_LAYERS = {
  'Present Climate Zones (1991-2020)':              {band: 'kg_1991_2020', isShift: false},
  'Mid-Century 2041-2070 (SSP1-2.6)':               {band: 'kg_2041_2070_ssp126', isShift: false},
  'Mid-Century 2041-2070 (SSP2-4.5)':               {band: 'kg_2041_2070_ssp245', isShift: false},
  'Mid-Century 2041-2070 (SSP3-7.0)':               {band: 'kg_2041_2070_ssp370', isShift: false},
  'Mid-Century 2041-2070 (SSP5-8.5)':               {band: 'kg_2041_2070_ssp585', isShift: false},
  'Late-Century 2071-2099 (SSP1-2.6)':              {band: 'kg_2071_2099_ssp126', isShift: false},
  'Late-Century 2071-2099 (SSP2-4.5)':              {band: 'kg_2071_2099_ssp245', isShift: false},
  'Late-Century 2071-2099 (SSP3-7.0)':              {band: 'kg_2071_2099_ssp370', isShift: false},
  'Late-Century 2071-2099 (SSP5-8.5)':              {band: 'kg_2071_2099_ssp585', isShift: false},
  'Aridification Shift by 2071-2099 (SSP1-2.6)':    {band: 'shift_2071_2099_ssp126', isShift: true},
  'Aridification Shift by 2071-2099 (SSP2-4.5)':    {band: 'shift_2071_2099_ssp245', isShift: true},
  'Aridification Shift by 2071-2099 (SSP3-7.0)':    {band: 'shift_2071_2099_ssp370', isShift: true},
  'Aridification Shift by 2071-2099 (SSP5-8.5)':    {band: 'shift_2071_2099_ssp585', isShift: true}
};

var WTD_LAYERS = {
  'Irrigated Shallow Groundwater Subsidy Zones (vs. crop rz)': {
    band: 'subsidy_zone_irr', categorical: true
  },
  'Historical Water Table Depth (1960-2014, m)': {
    band: 'wtd_hist_m', unit: 'm below surface', min: 0, max: 25,
    palette: PAL_WTD_DEPTH, diverging: false
  },
  'Projected WTD Change: SSP1-2.6 (2015-2100 vs. Hist, m)': {
    band: 'delta_wtd_ssp126_m', unit: 'm (+ = deepening)', min: -2.0, max: 2.0,
    palette: PAL_WTD_DELTA, diverging: true
  },
  'Projected WTD Change: SSP3-7.0 (2015-2100 vs. Hist, m)': {
    band: 'delta_wtd_ssp370_m', unit: 'm (+ = deepening)', min: -2.0, max: 2.0,
    palette: PAL_WTD_DELTA, diverging: true
  },
  'Projected WTD Change: SSP5-8.5 (2015-2100 vs. Hist, m)': {
    band: 'delta_wtd_ssp585_m', unit: 'm (+ = deepening)', min: -2.0, max: 2.0,
    palette: PAL_WTD_DELTA, diverging: true
  },
  'Projected Mean WTD: SSP1-2.6 (2015-2100, m)': {
    band: 'wtd_ssp126_m', unit: 'm below surface', min: 0, max: 25,
    palette: PAL_WTD_DEPTH, diverging: false
  },
  'Projected Mean WTD: SSP3-7.0 (2015-2100, m)': {
    band: 'wtd_ssp370_m', unit: 'm below surface', min: 0, max: 25,
    palette: PAL_WTD_DEPTH, diverging: false
  },
  'Projected Mean WTD: SSP5-8.5 (2015-2100, m)': {
    band: 'wtd_ssp585_m', unit: 'm below surface', min: 0, max: 25,
    palette: PAL_WTD_DEPTH, diverging: false
  },
  'Irrigated Crop Rooting Depth (CSIRO rz, m)': {
    band: 'crop_rz_m', unit: 'm', min: 0.75, max: 1.70,
    palette: PAL_RAIN, diverging: false
  }
};

var SWIPE_PRESETS = {
  'Projected Change (2076-2100): SSP1-2.6 vs. SSP5-8.5': 'ssp_change',
  'Griffith-Leeton 30 m Phenology: Early (2001-2008) vs. Late (2017-2024)': 'gl_pheno',
  'Koppen-Geiger 1 km: Present (1991-2020) vs. Late SSP5-8.5 (2071-2099)': 'kg_shift',
  'Historical 5 km IWU (2001-2024): Modeled OTTER vs. CSIRO Reference': 'hist_val',
  'Shallow Groundwater 1 km (GLOBGM): Historical WTD vs. SSP5-8.5 Change': 'wtd_change'
};

// ------------------------------------------------------------------ state
var state = {
  mode: 'Projected Future IWU (2025-2100, 0.25 deg)',
  // Mode 1: Projected
  projMetric: 'Projected IWU Change vs. Early (%)',
  projSsp: 'ssp585',
  projPeriod: 'late',
  projCustomYears: [2076, 2100],
  maskLowAgree: true,
  // Mode 2: Historical
  histMetric: 'Modeled OTTER IWU (GL/cell)',
  histPreset: 'Full Record (2001-2024)',
  histYears: [2001, 2024],
  histMonth: 'All Season Mean (Sep-Apr)',
  // Mode 3: ANOVA
  anovaPeriod: 'late',
  anovaMetric: 'Dominant Uncertainty Source (GCM / SSP / Residual)',
  // Mode 4: Phenology
  phenoLayer: 'MDB-wide 500 m: Full Record (2001-2024)',
  // Mode 5: Koppen-Geiger
  kgLayer: 'Late-Century 2071-2099 (SSP5-8.5)',
  // Mode 6: Shallow Groundwater WTD
  wtdLayer: 'Irrigated Shallow Groundwater Subsidy Zones (vs. crop rz)',
  // Display & Compare
  opacity: 0.88,
  showBoundary: true,
  showGlBox: true,
  basemap: 'TERRAIN',
  customScale: null,  // {min, max} override when user edits or clicks Fit to data
  autofitPending: false,
  compareMode: false,
  swipePreset: 'Projected Change (2076-2100): SSP1-2.6 vs. SSP5-8.5',
  clickedPt: null
};

// ------------------------------------------------------------------ vector outlines
var mdbOutline = ee.Image().byte().paint({featureCollection: MDB_FC, color: 1, width: 2});
var glOutline  = ee.Image().byte().paint({featureCollection: GL_BBOX_FC, color: 1, width: 2});

// ------------------------------------------------------------------ maps & split swipe
var mainMap = ui.Map();
mainMap.setOptions(state.basemap);
mainMap.setControlVisibility({layerList: false, drawingToolsControl: false});
mainMap.style().set('cursor', 'crosshair');
mainMap.setCenter(145.6, -31.8, 6);

var leftCompareMap = ui.Map();
var rightCompareMap = ui.Map();
leftCompareMap.setOptions('HYBRID');
rightCompareMap.setOptions('HYBRID');
leftCompareMap.setControlVisibility({layerList: false, drawingToolsControl: false, mapTypeControl: false});
rightCompareMap.setControlVisibility({layerList: false, drawingToolsControl: false, mapTypeControl: false});
var linker = ui.Map.Linker([leftCompareMap, rightCompareMap]);

var swipeLeftBadge = ui.Label('', {
  position: 'top-left', padding: '5px 10px', fontWeight: 'bold', fontSize: '12px',
  color: '#ffffff', backgroundColor: 'rgba(15, 110, 110, 0.88)'
});
var swipeRightBadge = ui.Label('', {
  position: 'top-right', padding: '5px 10px', fontWeight: 'bold', fontSize: '12px',
  color: '#ffffff', backgroundColor: 'rgba(178, 24, 43, 0.88)'
});
leftCompareMap.add(swipeLeftBadge);
rightCompareMap.add(swipeRightBadge);

var swipeSplit = ui.SplitPanel({
  firstPanel: leftCompareMap,
  secondPanel: rightCompareMap,
  wipe: true,
  style: {stretch: 'both'}
});

var viewportHolder = ui.Panel({
  widgets: [mainMap],
  style: {stretch: 'both', padding: '0', margin: '0'}
});

// ------------------------------------------------------------------ UI builders
function heading(text, size) {
  return ui.Label(text, {
    fontWeight: 'bold', fontSize: size || '13px', color: INK,
    margin: '10px 0 3px 0'
  });
}
function sublabel(text) {
  return ui.Label(text, {fontSize: '11px', color: MUTED, margin: '4px 0 1px 0'});
}
function note(text) {
  return ui.Label(text, {fontSize: '11px', color: MUTED, margin: '2px 0 6px 0'});
}
function divider() {
  return ui.Panel(null, null, {
    height: '1px', backgroundColor: BORDER, margin: '8px 0 6px 0', stretch: 'horizontal'
  });
}

var sidebar = ui.Panel({
  style: {width: '385px', padding: '10px 12px', backgroundColor: '#ffffff'}
});

// Header banner
var banner = ui.Panel({
  widgets: [
    ui.Label('MDB Irrigation Water Use Explorer', {
      fontWeight: 'bold', fontSize: '17px', color: '#ffffff',
      backgroundColor: ACCENT, margin: '0'
    }),
    ui.Label('Murray-Darling Basin (2001-2100)  |  SILO-Harmonised CMIP6 and CSIRO Atlas', {
      fontSize: '11px', color: '#e6fffa',
      backgroundColor: ACCENT, margin: '2px 0 0 0'
    })
  ],
  style: {backgroundColor: ACCENT, padding: '10px 12px', margin: '0 0 8px 0'}
});
sidebar.add(banner);

// Quick navigation and Split-Map Swipe bar
var btnFullMdb = ui.Button({
  label: 'Full MDB',
  style: {margin: '0 4px 0 0', fontSize: '11px'},
  onClick: function () {
    mainMap.setCenter(145.6, -31.8, 6);
    leftCompareMap.setCenter(145.6, -31.8, 6);
  }
});
var btnZoomGL = ui.Button({
  label: 'Griffith-Leeton (30 m)',
  style: {margin: '0 4px 0 0', fontSize: '11px'},
  onClick: function () {
    mainMap.setCenter(146.02, -34.55, 10);
    leftCompareMap.setCenter(146.02, -34.55, 10);
  }
});
var btnCompare = ui.Button({
  label: 'Split-Map Swipe',
  style: {margin: '0', fontSize: '11px'},
  onClick: function () {
    state.compareMode = !state.compareMode;
    btnCompare.setLabel(state.compareMode ? 'Exit Swipe Mode' : 'Split-Map Swipe');
    swipeControlsPanel.style().set('shown', state.compareMode);
    viewportHolder.clear();
    if (state.compareMode) {
      viewportHolder.add(swipeSplit);
      renderSwipe();
    } else {
      viewportHolder.add(mainMap);
      refreshMap();
    }
  }
});
sidebar.add(ui.Panel([btnFullMdb, btnZoomGL, btnCompare], ui.Panel.Layout.flow('horizontal')));

// Split-map preset selector (visible only when in Swipe mode)
var swipeSelect = ui.Select({
  items: Object.keys(SWIPE_PRESETS),
  value: state.swipePreset,
  style: {width: '345px', margin: '4px 0 2px 0'},
  onChange: function (v) {
    state.swipePreset = v;
    renderSwipe();
  }
});
var swipeHint = ui.Label('Drag the central curtain left and right to compare layers directly.', {
  fontSize: '11px', color: MUTED, backgroundColor: '#f0fdfa', margin: '2px 0 6px 0'
});
var swipeHeading = ui.Label('Split-Map Comparison Preset', {
  fontSize: '11px', color: MUTED, backgroundColor: '#f0fdfa', margin: '4px 0 1px 0'
});
var swipeControlsPanel = ui.Panel({
  widgets: [swipeHeading, swipeSelect, swipeHint],
  style: {shown: false, backgroundColor: '#f0fdfa', padding: '6px 8px', margin: '6px 0 2px 0', border: '1px solid #99f6e4'}
});
sidebar.add(swipeControlsPanel);

// ------------------------------------------------------------------ Mode Selector
var MODES = [
  'Projected Future IWU (2025-2100, 0.25 deg)',
  'Historical Observations and Validation (2001-2024, 5 km)',
  'Uncertainty Decomposition ANOVA (2025-2100, 0.25 deg)',
  'Crop Phenology Shifts (500 m MDB and 30 m Griffith-Leeton)',
  'Koppen-Geiger Climate Aridification (1 km, 1991-2099)',
  'Shallow Groundwater WTD (1 km GLOBGM, 1960-2100)'
];

sidebar.add(heading('1. Exploration Dataset Mode', '13px'));
var modeSelect = ui.Select({
  items: MODES,
  value: state.mode,
  style: {width: '355px'}
});
sidebar.add(modeSelect);

// ------------------------------------------------------------------ Mode 1 controls
var projPanel = ui.Panel({style: {margin: '4px 0'}});
var projMetricSel = ui.Select({
  items: Object.keys(PROJ_METRICS),
  value: state.projMetric,
  style: {width: '355px'}
});
var projSspSel = ui.Select({
  items: SSP_LIST.map(function (s) { return s.label; }),
  value: 'SSP5-8.5 (Very high emissions)',
  style: {width: '355px'}
});
var projPeriodSel = ui.Select({
  items: PERIOD_LIST.map(function (p) { return p.label; }),
  value: 'Late (2076-2100)',
  style: {width: '355px'}
});
var projY0Slider = ui.Slider({min: 2025, max: 2100, value: 2076, step: 1, style: {width: '165px'}});
var projY1Slider = ui.Slider({min: 2025, max: 2100, value: 2100, step: 1, style: {width: '165px'}});
var projCustomYrPanel = ui.Panel({
  widgets: [
    sublabel('Custom future seasons (ending year, 2025-2100)'),
    ui.Panel([projY0Slider, projY1Slider], ui.Panel.Layout.flow('horizontal'))
  ],
  style: {shown: false}
});
var lowAgreeCheck = ui.Checkbox(
  'Mask low GCM sign agreement (<6 of 8 GCMs, matching Fig. 9)',
  true,
  null, false, {fontSize: '11px', margin: '4px 0'}
);
var projCustomNote = ui.Label(
  'Custom year windows require Ensemble Mean or Depth metrics; fixed 25-yr horizon shown for change/agreement diagnostics.',
  {fontSize: '10px', color: '#9a3412', margin: '2px 0 4px 0', shown: false}
);
projPanel.add(sublabel('Variable / Diagnostic'));
projPanel.add(projMetricSel);
projPanel.add(sublabel('Emissions Pathway (SSP)'));
projPanel.add(projSspSel);
projPanel.add(sublabel('Time Period'));
projPanel.add(projPeriodSel);
projPanel.add(projCustomYrPanel);
projPanel.add(projCustomNote);
projPanel.add(lowAgreeCheck);
sidebar.add(projPanel);

// ------------------------------------------------------------------ Mode 2 controls
var histPanel = ui.Panel({style: {shown: false, margin: '4px 0'}});
var histMetricSel = ui.Select({
  items: Object.keys(HIST_METRICS),
  value: state.histMetric,
  style: {width: '355px'}
});
var histPresetSel = ui.Select({
  items: Object.keys(HIST_PRESETS),
  value: state.histPreset,
  style: {width: '355px'}
});
var histY0Slider = ui.Slider({min: 2001, max: 2024, value: 2001, step: 1, style: {width: '165px'}});
var histY1Slider = ui.Slider({min: 2001, max: 2024, value: 2024, step: 1, style: {width: '165px'}});
var histCustomYrPanel = ui.Panel({
  widgets: [
    sublabel('Custom historical seasons (ending year, 2001-2024)'),
    ui.Panel([histY0Slider, histY1Slider], ui.Panel.Layout.flow('horizontal'))
  ],
  style: {shown: false}
});
var histMonthSel = ui.Select({
  items: MONTH_ITEMS,
  value: state.histMonth,
  style: {width: '355px'}
});
var histMonthPanel = ui.Panel({
  widgets: [sublabel('Irrigation-Season Month (24-yr Climatology)'), histMonthSel],
  style: {shown: false}
});
var histWindowLabel = sublabel('Historical Window');
histPanel.add(sublabel('Historical Variable (5 km SILO / 30 m CMRSET / CSIRO)'));
histPanel.add(histMetricSel);
histPanel.add(histWindowLabel);
histPanel.add(histPresetSel);
histPanel.add(histCustomYrPanel);
histPanel.add(histMonthPanel);
sidebar.add(histPanel);

// ------------------------------------------------------------------ Mode 3 controls
var anovaPanel = ui.Panel({style: {shown: false, margin: '4px 0'}});
var anovaMetricSel = ui.Select({
  items: Object.keys(ANOVA_METRICS),
  value: state.anovaMetric,
  style: {width: '355px'}
});
var anovaPeriodSel = ui.Select({
  items: ['Early (2025-2050)', 'Middle (2051-2075)', 'Late (2076-2100)'],
  value: 'Late (2076-2100)',
  style: {width: '355px'}
});
anovaPanel.add(sublabel('Uncertainty Component'));
anovaPanel.add(anovaMetricSel);
anovaPanel.add(sublabel('Projection Horizon'));
anovaPanel.add(anovaPeriodSel);
anovaPanel.add(note('Unbiased two-way ANOVA across 8 GCMs and 4 SSPs reveals the late-century North-to-South flip from GCM-dominated northern BSh to SSP-dominated southern BSk and Cfb.'));
sidebar.add(anovaPanel);

// ------------------------------------------------------------------ Mode 4 controls
var phenoPanel = ui.Panel({style: {shown: false, margin: '4px 0'}});
var phenoLayerSel = ui.Select({
  items: Object.keys(PHENO_LAYERS),
  value: state.phenoLayer,
  style: {width: '355px'}
});
phenoPanel.add(sublabel('Modal Irrigated Crop Phenology Layer (CSIRO Collection 73785)'));
phenoPanel.add(phenoLayerSel);
phenoPanel.add(note('Select a Griffith-Leeton 30 m layer or click "Griffith-Leeton (30 m)" above to inspect field-scale crop transitions from rice-like toward cotton-like and orchard systems.'));
sidebar.add(phenoPanel);

// ------------------------------------------------------------------ Mode 5 controls
var kgPanel = ui.Panel({style: {shown: false, margin: '4px 0'}});
var kgLayerSel = ui.Select({
  items: Object.keys(KG_LAYERS),
  value: state.kgLayer,
  style: {width: '355px'}
});
kgPanel.add(sublabel('1 km Koppen-Geiger Climate Classification (Beck et al., 2023)'));
kgPanel.add(kgLayerSel);
kgPanel.add(note('By 2071-2099, 32.3% (SSP1-2.6) to 59.9% (SSP5-8.5) of MDB irrigated lands transition to a warmer or drier Koppen-Geiger climate class.'));
sidebar.add(kgPanel);

// ------------------------------------------------------------------ Mode 6 controls
var wtdPanel = ui.Panel({style: {shown: false, margin: '4px 0'}});
var wtdLayerSel = ui.Select({
  items: Object.keys(WTD_LAYERS),
  value: state.wtdLayer,
  style: {width: '355px'}
});
wtdPanel.add(sublabel('1 km Uppermost Water Table Depth (GLOBGM_CMIP6 v1.1)'));
wtdPanel.add(wtdLayerSel);
wtdPanel.add(note('Diagnostic Fig. S9 context (van Jaarsveld et al., 2026): 59.3% of MDB irrigated land has historical WTD <= rz + 2 m (median 2.95 m), while 63.5-70.2% experiences projected water-table deepening (SSP1-2.6 to SSP5-8.5). Positive delta = deepening.'));
sidebar.add(wtdPanel);

// ------------------------------------------------------------------ Display & Scale Controls
sidebar.add(divider());
sidebar.add(heading('2. Display and Colour Scale', '13px'));

var opacitySlider = ui.Slider({
  min: 0, max: 100, value: Math.round(state.opacity * 100), step: 5,
  style: {width: '150px'}
});
opacitySlider.onChange(function (pct) {
  state.opacity = pct / 100;
  if (mainMap.layers().length() > 0) mainMap.layers().get(0).setOpacity(state.opacity);
});
var basemapSel = ui.Select({
  items: ['TERRAIN', 'HYBRID', 'SATELLITE', 'ROADMAP'],
  value: state.basemap,
  style: {width: '110px'},
  onChange: function (v) {
    state.basemap = v;
    mainMap.setOptions(v);
  }
});
sidebar.add(ui.Panel([
  ui.Label('Opacity %', {fontSize: '11px', color: MUTED, margin: '6px 4px 0 0'}),
  opacitySlider,
  ui.Label('Base', {fontSize: '11px', color: MUTED, margin: '6px 4px 0 8px'}),
  basemapSel
], ui.Panel.Layout.flow('horizontal')));

var minBox = ui.Textbox({value: '', style: {width: '68px', margin: '2px 4px 0 0'}});
var maxBox = ui.Textbox({value: '', style: {width: '68px', margin: '2px 6px 0 0'}});
var btnFit = ui.Button({
  label: 'Fit 2-98%',
  style: {margin: '2px 4px 0 0', fontSize: '11px'},
  onClick: function () {
    state.autofitPending = true;
    refreshMap();
  }
});
var btnPubScale = ui.Button({
  label: 'Publication scale',
  style: {margin: '2px 0 0 0', fontSize: '11px'},
  onClick: function () {
    state.customScale = null;
    state.autofitPending = false;
    refreshMap();
  }
});
function commitScaleBoxes() {
  var a = parseFloat(minBox.getValue()), b = parseFloat(maxBox.getValue());
  if (isNaN(a) || isNaN(b) || b <= a) return;
  state.customScale = {min: a, max: b};
  state.autofitPending = false;
  refreshMap();
}
minBox.onChange(commitScaleBoxes);
maxBox.onChange(commitScaleBoxes);

var scaleControlPanel = ui.Panel([
  ui.Panel([
    ui.Label('Min / Max', {fontSize: '11px', color: MUTED, margin: '6px 4px 0 0'}),
    minBox, maxBox
  ], ui.Panel.Layout.flow('horizontal')),
  ui.Panel([btnFit, btnPubScale], ui.Panel.Layout.flow('horizontal'))
]);
sidebar.add(scaleControlPanel);

var bndCheck = ui.Checkbox('MDB boundary outline', true, function (v) {
  state.showBoundary = v;
  drawOverlays();
}, false, {fontSize: '11px', margin: '4px 10px 0 0'});
var glCheck = ui.Checkbox('Griffith-Leeton box', true, function (v) {
  state.showGlBox = v;
  drawOverlays();
}, false, {fontSize: '11px', margin: '4px 0 0 0'});
sidebar.add(ui.Panel([bndCheck, glCheck], ui.Panel.Layout.flow('horizontal')));

// ------------------------------------------------------------------ Basin & KG Dashboard
sidebar.add(divider());
sidebar.add(heading('3. Basin and Climate-Zone Summary', '13px'));
var regionDashSel = ui.Select({
  items: ['MDB (Full Basin)', 'KG: BSh (Hot semi-arid)', 'KG: BSk (Cold semi-arid)',
          'KG: Cfa (Humid subtropical)', 'KG: Cfb (Temperate oceanic)'],
  value: 'MDB (Full Basin)',
  style: {width: '235px', margin: '0 6px 0 0'}
});
var btnShowDash = ui.Button({
  label: 'Show Charts',
  style: {margin: '0', fontSize: '11px'}
});
sidebar.add(ui.Panel([regionDashSel, btnShowDash], ui.Panel.Layout.flow('horizontal')));
var dashPanel = ui.Panel({style: {shown: false, margin: '4px 0'}});
sidebar.add(dashPanel);

var REGION_KEY_MAP = {
  'MDB (Full Basin)': 'MDB',
  'KG: BSh (Hot semi-arid)': 'KG_BSh',
  'KG: BSk (Cold semi-arid)': 'KG_BSk',
  'KG: Cfa (Humid subtropical)': 'KG_Cfa',
  'KG: Cfb (Temperate oceanic)': 'KG_Cfb'
};

function renderBasinDashboard() {
  dashPanel.clear();
  dashPanel.style().set('shown', true);
  var rLabel = regionDashSel.getValue();
  var rKey = REGION_KEY_MAP[rLabel];

  var projSub = BASIN_SEAS_FC
    .filter(ee.Filter.eq('region', rKey))
    .filter(ee.Filter.eq('record', 'projected'))
    .sort('season');

  var projChart = ui.Chart.feature.byFeature(
      projSub, 'season', ['ssp126_mean_gl', 'ssp245_mean_gl', 'ssp370_mean_gl', 'ssp585_mean_gl'])
    .setChartType('LineChart')
    .setSeriesNames(['SSP1-2.6', 'SSP2-4.5', 'SSP3-7.0', 'SSP5-8.5'])
    .setOptions({
      title: rLabel + ': 8-GCM Mean Seasonal IWU (2025-2100)',
      titleTextStyle: {fontSize: 11, bold: true, color: INK},
      hAxis: {title: 'Irrigation season (ending year)', format: '####', textStyle: {fontSize: 9}},
      vAxis: {title: 'Seasonal IWU (GL)', textStyle: {fontSize: 9}},
      colors: ['#0072b2', '#009e73', '#e69f00', '#d55e00'],
      lineWidth: 1.8,
      legend: {position: 'top', textStyle: {fontSize: 9}},
      chartArea: {width: '80%', height: '62%'}, height: 215
    });
  dashPanel.add(projChart);

  if (rKey === 'MDB') {
    var histSub = BASIN_SEAS_FC
      .filter(ee.Filter.eq('region', 'MDB'))
      .filter(ee.Filter.eq('record', 'historical'))
      .sort('season');
    var histChart = ui.Chart.feature.byFeature(
        histSub, 'season', ['hist_mod_iwu_gl', 'hist_ref_iwu_gl'])
      .setChartType('LineChart')
      .setSeriesNames(['Modeled OTTER', 'CSIRO Reference'])
      .setOptions({
        title: 'MDB Historical Seasonal IWU (2001-2024)',
        titleTextStyle: {fontSize: 11, bold: true, color: INK},
        hAxis: {title: 'Irrigation season', format: '####', textStyle: {fontSize: 9}},
        vAxis: {title: 'Seasonal IWU (GL)', textStyle: {fontSize: 9}},
        colors: ['#0072b2', '#1a1a1a'],
        lineWidth: 2,
        legend: {position: 'top', textStyle: {fontSize: 9}},
        chartArea: {width: '80%', height: '62%'}, height: 195
      });
    dashPanel.add(histChart);
  }

  var anovaSub = BASIN_ANOVA_FC.filter(ee.Filter.eq('region_key', rKey)).map(function (f) {
    var p = ee.String(f.get('Period'));
    var ord = ee.Algorithms.If(p.index('Early').gte(0), 1,
              ee.Algorithms.If(p.index('Middle').gte(0), 2, 3));
    return f.set('period_order', ord);
  }).sort('period_order');
  var anovaChart = ui.Chart.feature.byFeature(
      anovaSub, 'Period', ['unbiased_var_gcm_pct', 'unbiased_var_ssp_pct', 'unbiased_var_int_pct'])
    .setChartType('ColumnChart')
    .setSeriesNames(['GCM', 'SSP', 'Residual'])
    .setOptions({
      title: rLabel + ': Unbiased ANOVA Variance Share (%)',
      titleTextStyle: {fontSize: 11, bold: true, color: INK},
      isStacked: true,
      vAxis: {title: 'Share (%)', minValue: 0, maxValue: 100, textStyle: {fontSize: 9}},
      hAxis: {textStyle: {fontSize: 9}},
      colors: ['#0072b2', '#d55e00', '#94a3b8'],
      legend: {position: 'top', textStyle: {fontSize: 9}},
      chartArea: {width: '78%', height: '58%'}, height: 185
    });
  dashPanel.add(anovaChart);
}
btnShowDash.onClick(renderBasinDashboard);
regionDashSel.onChange(function () {
  if (dashPanel.style().get('shown')) renderBasinDashboard();
});

// ------------------------------------------------------------------ Per-Pixel Inspector
sidebar.add(divider());
sidebar.add(heading('4. Per-Pixel Time Series Inspector', '13px'));
sidebar.add(note('Click any cell on the map to inspect its Koppen-Geiger shift, 1 km GLOBGM shallow water table depth & subsidy class, 2025-2100 multi-SSP trajectories, inter-GCM spread, 2001-2024 validation record, and monthly ET0F cycle.'));
var inspectorPanel = ui.Panel();
sidebar.add(inspectorPanel);

// ------------------------------------------------------------------ Scientific Scope (Non-collapsible)
sidebar.add(divider());
sidebar.add(heading('Scientific Scope and Key Caveats', '12px'));
sidebar.add(ui.Label(
  '1. IWU definition: IWU is synonymous with irrigation consumptive use (Ott et al., 2024), computed from daily OTTER applied-water ET_aw x irrigated area (GL) and excluding conveyance, seepage, and on-farm application losses.',
  {fontSize: '10.5px', color: INK, margin: '2px 0 3px 0'}
));
sidebar.add(ui.Label(
  '2. Fixed-footprint stress test: 2025-2100 projections hold irrigated extent fixed at the 24-season (WY2001-WY2024) CSIRO mean (8,630.5 km2 MDB; 893.2 km2 Griffith-Leeton) to isolate climate demand; +/-10% area bounds are bundled alongside, whereas historical drought fallowing reached -54.7% in 2020.',
  {fontSize: '10.5px', color: INK, margin: '0 0 3px 0'}
));
sidebar.add(ui.Label(
  '3. Continuous daily OTTER & ASCE-PM ET0: Projected ET0 uses full ASCE-EWRI (2005, 2025) Penman-Monteith (Tmax, Tmin, solar radiation, specific humidity, 10 m wind speed, MERIT DEM) harmonised via 12-month SILO QDM; effective precipitation and IWU use OTTER v1.0.1 (Doherty et al., 2026) with 6-depth CSIRO SLGA soils (2017-2024 validation vs. CSIRO Collection 73785: NSE = 0.74, R2 = 0.96, Bias = +246 GL [+7.6%], depth RMSD = 42.0 mm).',
  {fontSize: '10.5px', color: INK, margin: '0 0 3px 0'}
));
sidebar.add(ui.Label(
  '4. Ensemble and harmonisation: 8 NASA NEX-GDDP-CMIP6 GCMs (CESM2 excluded due to missing tasmax/tasmin) harmonised to 5 km SILO via ensemble-pooled Quantile Delta Mapping over 2001-2014 and paired with Koppen-Geiger-stratified ET0F.',
  {fontSize: '10.5px', color: INK, margin: '0 0 6px 0'}
));

// Provenance & Citation
sidebar.add(heading('Data, Code, and Attribution', '12px'));
sidebar.add(ui.Label('Zenodo Data Archive (v1.0.0, CC BY 4.0)', {fontSize: '11px', margin: '1px 0'}, 'https://doi.org/10.5281/zenodo.25514394'));
sidebar.add(ui.Label('GitHub Repository (Apache-2.0 License)', {fontSize: '11px', margin: '1px 0'}, 'https://github.com/montimaj/mdb-iwu-mapping'));
sidebar.add(note('Upstream sources: TERN/CSIRO CMRSET v2.2, CSIRO SLGA (Grundy et al., 2015), MERIT DEM v1.0.3 (Yamazaki et al., 2017), and NASA NEX-GDDP-CMIP6 via Google Earth Engine (Gorelick et al., 2017) and AWS Open Data S3; FAO HWSD v2 via GEE Community Catalog (FAO & IIASA, 2023; Roy et al., 2026); SILO (Queensland Gov.); CSIRO Collection 73785; Beck et al. (2023) Koppen-Geiger; GLOBGM_CMIP6 v1.1 WTD (van Jaarsveld et al., 2026); MDBA boundary.'));

// ------------------------------------------------------------------ Dynamic Map Legend
var legendPanel = ui.Panel({
  style: {
    position: 'bottom-right', padding: '8px 10px', width: '245px',
    backgroundColor: 'rgba(255, 255, 255, 0.92)', border: '1px solid #cbd5e1'
  }
});
mainMap.add(legendPanel);

var rangeTicket = 0;

function updateContinuousLegend(titleText, unitText, vis, activeImg, scaleMeters) {
  legendPanel.clear();
  legendPanel.add(ui.Label(titleText, {
    fontWeight: 'bold', fontSize: '11.5px', color: INK,
    backgroundColor: 'rgba(0, 0, 0, 0)', margin: '0 0 4px 0'
  }));
  var bar = ui.Thumbnail({
    image: ee.Image.pixelLonLat().select('longitude'),
    params: {bbox: [0, 0, 1, 0.1], dimensions: '210x12', format: 'png',
             min: 0, max: 1, palette: vis.palette},
    style: {stretch: 'horizontal', margin: '0 0 2px 0'}
  });
  legendPanel.add(bar);
  var loTxt = '' + tidy(vis.min);
  var hiTxt = (vis.min < 0 && vis.max > 0 ? '+' : '') + tidy(vis.max);
  var ticks = ui.Panel([
    ui.Label(loTxt, {fontSize: '10px', color: INK, backgroundColor: 'rgba(0, 0, 0, 0)', margin: '0'}),
    ui.Label(unitText, {fontSize: '10px', color: MUTED, backgroundColor: 'rgba(0, 0, 0, 0)', margin: '0', textAlign: 'center', stretch: 'horizontal'}),
    ui.Label(hiTxt, {fontSize: '10px', color: INK, backgroundColor: 'rgba(0, 0, 0, 0)', margin: '0'})
  ], ui.Panel.Layout.flow('horizontal'), {stretch: 'horizontal', backgroundColor: 'rgba(0, 0, 0, 0)'});
  legendPanel.add(ticks);

  var rangeLbl = ui.Label('Measuring data range...', {
    fontSize: '9.5px', color: MUTED, backgroundColor: 'rgba(0, 0, 0, 0)', margin: '3px 0 0 0'
  });
  legendPanel.add(rangeLbl);

  var mine = ++rangeTicket;
  activeImg.rename('v').reduceRegion({
    reducer: ee.Reducer.percentile([2, 98]).combine({reducer2: ee.Reducer.minMax(), sharedInputs: true}),
    geometry: MDB_FC.geometry().bounds(),
    scale: scaleMeters, maxPixels: 1e7, bestEffort: true
  }).evaluate(function (r) {
    if (mine !== rangeTicket) return;
    if (!r || r.v_min === null || r.v_min === undefined) {
      rangeLbl.setValue('No valid pixels in current selection');
      return;
    }
    var lo = r.v_min, hi = r.v_max;
    if (state.autofitPending) {
      state.autofitPending = false;
      var p2 = (r.v_p2 !== null && r.v_p2 !== undefined) ? r.v_p2 : lo;
      var p98 = (r.v_p98 !== null && r.v_p98 !== undefined) ? r.v_p98 : hi;
      var step = niceUp((p98 - p2) / 16) || 1;
      var fMin = tidy(Math.floor(p2 / step) * step);
      var fMax = tidy(Math.ceil(p98 / step) * step);
      if (fMax <= fMin) fMax = fMin + step;
      state.customScale = {min: fMin, max: fMax};
      refreshMap();
      return;
    }
    var clipped = lo < vis.min || hi > vis.max;
    var fLo = Math.abs(lo) < 10 ? lo.toFixed(2) : lo.toFixed(1);
    var fHi = Math.abs(hi) < 10 ? hi.toFixed(2) : hi.toFixed(1);
    rangeLbl.setValue('Data: ' + fLo + ' to ' + fHi + (clipped ? ' (clipped at ends)' : ''));
  });
}

function updateCategoricalLegend(titleText, items, footnoteText) {
  legendPanel.clear();
  legendPanel.add(ui.Label(titleText, {
    fontWeight: 'bold', fontSize: '11.5px', color: INK,
    backgroundColor: 'rgba(0, 0, 0, 0)', margin: '0 0 4px 0'
  }));
  items.forEach(function (it) {
    var swatch = ui.Label('', {
      backgroundColor: it.color, padding: '6px', margin: '2px 6px 2px 0', border: '1px solid #94a3b8'
    });
    var txt = ui.Label(it.label, {
      fontSize: '10.5px', color: INK, backgroundColor: 'rgba(0, 0, 0, 0)', margin: '1px 0'
    });
    legendPanel.add(ui.Panel([swatch, txt], ui.Panel.Layout.flow('horizontal'), {
      backgroundColor: 'rgba(0, 0, 0, 0)'
    }));
  });
  if (footnoteText) {
    legendPanel.add(ui.Label(footnoteText, {
      fontSize: '9.5px', color: MUTED, backgroundColor: 'rgba(0, 0, 0, 0)', margin: '4px 0 0 0'
    }));
  }
}

// ------------------------------------------------------------------ Layer Builder
function buildActiveLayer() {
  var img, vis, title, unit, scaleM, isCat = false, catItems = null, catNote = null;

  if (state.mode === MODES[0]) {
    // Mode 1: Projected Future IWU (0.25 deg)
    var cfgM = PROJ_METRICS[state.projMetric];
    scaleM = 27830;
    var sspShort = SSP_CODE_TO_SHORT[state.projSsp];

    if (state.projPeriod === 'custom' && cfgM.customSupported) {
      var y0 = Math.min(state.projCustomYears[0], state.projCustomYears[1]);
      var y1 = Math.max(state.projCustomYears[0], state.projCustomYears[1]);
      var bName = state.projSsp + '_' + cfgM.seasSuffix;
      img = PROJ_SEAS_COL
        .filter(ee.Filter.gte('season', y0))
        .filter(ee.Filter.lte('season', y1))
        .select(bName).mean();
      title = sspShort + ' (' + y0 + '-' + y1 + '): ' + state.projMetric;
    } else {
      var pCode = (state.projPeriod === 'custom') ? 'late' : state.projPeriod;
      var pImg = ee.Image(
        PROJ_PERIOD_COL
          .filter(ee.Filter.eq('period_code', pCode))
          .filter(ee.Filter.eq('ssp_code', state.projSsp))
          .first()
      );
      if (cfgM.band === 'pheno_spread_gl') {
        img = pImg.select('iwu_fp_early_gl').subtract(pImg.select('iwu_fp_late_gl'));
      } else {
        img = pImg.select(cfgM.band);
      }
      if (cfgM.isDelta && state.maskLowAgree && pCode !== 'early') {
        img = img.updateMask(pImg.select('sign_agree').gte(6));
      }
      var pTitle = pCode === 'early' ? '2025-2050' : (pCode === 'middle' ? '2051-2075' : '2076-2100');
      title = sspShort + ' (' + pTitle + '): ' + state.projMetric;
    }

    var lo = state.customScale ? state.customScale.min : cfgM.min;
    var hi = state.customScale ? state.customScale.max : cfgM.max;
    vis = {
      min: lo, max: hi,
      palette: cfgM.diverging ? divergingFor(cfgM.palette, lo, hi) : cfgM.palette
    };
    unit = cfgM.unit;
    if (cfgM.isDelta && state.maskLowAgree && state.projPeriod !== 'early') {
      unit = unit + ' (robust >=6/8)';
    }

  } else if (state.mode === MODES[1]) {
    // Mode 2: Historical Observations & Validation (5 km)
    var hCfg = HIST_METRICS[state.histMetric];
    scaleM = 5566;
    if (hCfg.isStatic) {
      img = STATIC_HIST_IMG.select(hCfg.band);
      title = state.histMetric;
    } else if (hCfg.isClim) {
      if (state.histMonth === 'All Season Mean (Sep-Apr)') {
        img = HIST_CLIM_COL.select('etof_mean').mean();
        title = '24-yr Mean ET0F (Sep-Apr)';
      } else {
        img = ee.Image(HIST_CLIM_COL.filter(ee.Filter.eq('month_label', state.histMonth)).first()).select('etof_mean');
        title = '24-yr Monthly ET0F: ' + state.histMonth;
      }
    } else {
      var hy0 = Math.min(state.histYears[0], state.histYears[1]);
      var hy1 = Math.max(state.histYears[0], state.histYears[1]);
      img = HIST_SEAS_COL
        .filter(ee.Filter.gte('season', hy0))
        .filter(ee.Filter.lte('season', hy1))
        .select(hCfg.band).mean();
      title = state.histMetric + ' (' + hy0 + '-' + hy1 + ')';
    }
    var hLo = state.customScale ? state.customScale.min : hCfg.min;
    var hHi = state.customScale ? state.customScale.max : hCfg.max;
    vis = {
      min: hLo, max: hHi,
      palette: hCfg.diverging ? divergingFor(hCfg.palette, hLo, hHi) : hCfg.palette
    };
    unit = hCfg.unit;

  } else if (state.mode === MODES[2]) {
    // Mode 3: Spatial ANOVA Uncertainty (0.25 deg)
    var aCfg = ANOVA_METRICS[state.anovaMetric];
    var aBand = state.anovaPeriod + '_' + aCfg.suffix;
    scaleM = 27830;
    img = ANOVA_IMG.select(aBand);
    var apLbl = state.anovaPeriod === 'early' ? '2025-2050' : (state.anovaPeriod === 'middle' ? '2051-2075' : '2076-2100');
    title = 'ANOVA (' + apLbl + '): ' + state.anovaMetric;
    if (aCfg.categorical) {
      isCat = true;
      vis = {min: 1, max: 3, palette: PAL_ANOVA_DOM};
      catItems = [
        {color: PAL_ANOVA_DOM[0], label: 'GCM climate model dominant'},
        {color: PAL_ANOVA_DOM[1], label: 'SSP emissions scenario dominant'},
        {color: PAL_ANOVA_DOM[2], label: 'Residual / internal variability dominant'}
      ];
      catNote = 'Unbiased two-way ANOVA (8 GCMs x 4 SSPs).';
    } else {
      var aLo = state.customScale ? state.customScale.min : aCfg.min;
      var aHi = state.customScale ? state.customScale.max : aCfg.max;
      vis = {min: aLo, max: aHi, palette: aCfg.palette};
      unit = aCfg.unit;
    }

  } else if (state.mode === MODES[3]) {
    // Mode 4: Crop Phenology Shifts (500 m MDB & 30 m Griffith-Leeton)
    var phCfg = PHENO_LAYERS[state.phenoLayer];
    img = phCfg.img.select(phCfg.band).selfMask();
    vis = {min: 1, max: 5, palette: PAL_PHENO};
    title = state.phenoLayer;
    isCat = true;
    catItems = PHENO_LABELS.map(function (lbl, i) { return {color: PAL_PHENO[i], label: lbl}; });
    catNote = 'CSIRO Collection 73785 modal irrigated crop classes.';
    scaleM = 500;

  } else if (state.mode === MODES[4]) {
    // Mode 5: Koppen-Geiger 1 km Climate Aridification
    var kCfg = KG_LAYERS[state.kgLayer];
    title = state.kgLayer;
    isCat = true;
    scaleM = 1000;
    if (kCfg.isShift) {
      img = KG_IMG.select(kCfg.band).selfMask();
      vis = {min: 1, max: 3, palette: PAL_KG_SHIFT};
      catItems = [
        {color: PAL_KG_SHIFT[0], label: 'Unchanged climate zone'},
        {color: PAL_KG_SHIFT[1], label: 'Shifted to warmer or drier zone'},
        {color: PAL_KG_SHIFT[2], label: 'Other climate zone transition'}
      ];
      catNote = 'Compared against 1991-2020 baseline (Beck et al., 2023).';
    } else {
      img = KG_IMG.select(kCfg.band).remap(KG_RAW_CODES, KG_REMAP_IDS).selfMask();
      vis = {min: 1, max: 10, palette: PAL_KG_REMAP};
      catItems = KG_LEGEND_ITEMS;
      catNote = 'Beck et al. (2023) 1 km classification (CC BY 4.0).';
    }

  } else {
    // Mode 6: Shallow Groundwater WTD (1 km GLOBGM_CMIP6)
    var wCfg = WTD_LAYERS[state.wtdLayer];
    title = state.wtdLayer;
    scaleM = 1000;
    img = WTD_IMG.select(wCfg.band);
    if (wCfg.categorical) {
      isCat = true;
      vis = {min: 1, max: 4, palette: PAL_WTD_SUBSIDY};
      catItems = WTD_SUBSIDY_ITEMS;
      catNote = 'Historical 1960-2014 GLOBGM WTD vs. CSIRO crop rooting depth rz (0.75-1.70 m).';
    } else {
      var wLo = state.customScale ? state.customScale.min : wCfg.min;
      var wHi = state.customScale ? state.customScale.max : wCfg.max;
      vis = {
        min: wLo, max: wHi,
        palette: wCfg.diverging ? divergingFor(wCfg.palette, wLo, wHi) : wCfg.palette
      };
      unit = wCfg.unit;
    }
  }

  return {
    img: img, vis: vis, title: title, unit: unit, scaleM: scaleM,
    isCat: isCat, catItems: catItems, catNote: catNote
  };
}

function drawOverlays() {
  mainMap.layers().set(1, ui.Map.Layer(mdbOutline, {palette: ['#111827']}, 'MDB boundary', state.showBoundary));
  mainMap.layers().set(2, ui.Map.Layer(glOutline, {palette: ['#d97706']}, 'Griffith-Leeton box', state.showGlBox));
  if (state.clickedPt) {
    var pin = ee.FeatureCollection([ee.Feature(state.clickedPt)]).style({
      color: '#facc15', fillColor: '#0f172a', pointSize: 6, width: 2
    });
    mainMap.layers().set(3, ui.Map.Layer(pin, {}, 'Selected pixel', true));
  } else if (mainMap.layers().length() > 3) {
    mainMap.layers().set(3, ui.Map.Layer(ee.Image().mask(0), {}, 'Selected pixel', false));
  }
}

function refreshMap() {
  var spec = buildActiveLayer();
  mainMap.layers().set(0, ui.Map.Layer(spec.img, spec.vis, spec.title, true, state.opacity));
  drawOverlays();

  scaleControlPanel.style().set('shown', !spec.isCat);
  if (spec.isCat) {
    updateCategoricalLegend(spec.title, spec.catItems, spec.catNote);
  } else {
    minBox.setValue('' + tidy(spec.vis.min), false);
    maxBox.setValue('' + tidy(spec.vis.max), false);
    updateContinuousLegend(spec.title, spec.unit, spec.vis, spec.img, spec.scaleM);
  }
}

// ------------------------------------------------------------------ Split-Map Swipe Renderer
function renderSwipe() {
  var key = SWIPE_PRESETS[state.swipePreset];
  leftCompareMap.layers().reset();
  rightCompareMap.layers().reset();

  if (key === 'ssp_change') {
    var imL = ee.Image(PROJ_PERIOD_COL.filter(ee.Filter.eq('period_code', 'late')).filter(ee.Filter.eq('ssp_code', 'ssp126')).first());
    var imR = ee.Image(PROJ_PERIOD_COL.filter(ee.Filter.eq('period_code', 'late')).filter(ee.Filter.eq('ssp_code', 'ssp585')).first());
    var visD = {min: -25, max: 25, palette: divergingFor(PAL_DIV_DEMAND, -25, 25)};
    leftCompareMap.addLayer(imL.select('delta_iwu_pct').updateMask(imL.select('sign_agree').gte(6)), visD, 'SSP1-2.6 Delta %', true, 0.88);
    rightCompareMap.addLayer(imR.select('delta_iwu_pct').updateMask(imR.select('sign_agree').gte(6)), visD, 'SSP5-8.5 Delta %', true, 0.88);
    swipeLeftBadge.setValue('LEFT: Late 2076-2100 SSP1-2.6 (% Change, >=6/8 GCMs)');
    swipeRightBadge.setValue('RIGHT: Late 2076-2100 SSP5-8.5 (% Change, >=6/8 GCMs)');
    leftCompareMap.setCenter(145.6, -31.8, 6);
  } else if (key === 'gl_pheno') {
    var visP = {min: 1, max: 5, palette: PAL_PHENO};
    leftCompareMap.addLayer(PHENO_GL_IMG.select('modal_2001_2008').selfMask(), visP, 'Early 2001-2008', true, 0.92);
    rightCompareMap.addLayer(PHENO_GL_IMG.select('modal_2017_2024').selfMask(), visP, 'Late 2017-2024', true, 0.92);
    swipeLeftBadge.setValue('LEFT: Griffith-Leeton 30 m Early (2001-2008)');
    swipeRightBadge.setValue('RIGHT: Griffith-Leeton 30 m Late (2017-2024)');
    leftCompareMap.setCenter(146.02, -34.55, 11);
  } else if (key === 'kg_shift') {
    var visK = {min: 1, max: 10, palette: PAL_KG_REMAP};
    leftCompareMap.addLayer(KG_IMG.select('kg_1991_2020').remap(KG_RAW_CODES, KG_REMAP_IDS).selfMask(), visK, '1991-2020', true, 0.85);
    rightCompareMap.addLayer(KG_IMG.select('kg_2071_2099_ssp585').remap(KG_RAW_CODES, KG_REMAP_IDS).selfMask(), visK, '2071-2099 SSP5-8.5', true, 0.85);
    swipeLeftBadge.setValue('LEFT: Koppen-Geiger Present (1991-2020)');
    swipeRightBadge.setValue('RIGHT: Koppen-Geiger Late SSP5-8.5 (2071-2099)');
    leftCompareMap.setCenter(145.6, -31.8, 6);
  } else if (key === 'hist_val') {
    var visH = {min: 0, max: 3.5, palette: PAL_MAG_YLGNB};
    leftCompareMap.addLayer(STATIC_HIST_IMG.select('hist_mean_iwu_gl'), visH, 'Modeled OTTER', true, 0.88);
    rightCompareMap.addLayer(STATIC_HIST_IMG.select('hist_mean_ref_iwu_gl'), visH, 'CSIRO Reference', true, 0.88);
    swipeLeftBadge.setValue('LEFT: 2001-2024 Modeled OTTER IWU (GL/cell)');
    swipeRightBadge.setValue('RIGHT: 2001-2024 CSIRO Reference IWU (GL/cell)');
    leftCompareMap.setCenter(145.6, -31.8, 6);
  } else {
    var visW = {min: 0, max: 25, palette: PAL_WTD_DEPTH};
    var visWd = {min: -2.0, max: 2.0, palette: divergingFor(PAL_WTD_DELTA, -2.0, 2.0)};
    leftCompareMap.addLayer(WTD_IMG.select('wtd_hist_m'), visW, 'Historical WTD (1960-2014)', true, 0.88);
    rightCompareMap.addLayer(WTD_IMG.select('delta_wtd_ssp585_m'), visWd, 'SSP5-8.5 WTD Change (m)', true, 0.88);
    swipeLeftBadge.setValue('LEFT: 1 km Historical WTD (1960-2014, 0-25 m)');
    swipeRightBadge.setValue('RIGHT: SSP5-8.5 WTD Change (+ = deepening, -2 to +2 m)');
    leftCompareMap.setCenter(145.6, -31.8, 6);
  }
  leftCompareMap.addLayer(mdbOutline, {palette: ['#111827']}, 'MDB boundary', true);
  rightCompareMap.addLayer(mdbOutline, {palette: ['#111827']}, 'MDB boundary', true);
}

// ------------------------------------------------------------------ Event Wiring
function syncModePanels() {
  projPanel.style().set('shown', state.mode === MODES[0]);
  histPanel.style().set('shown', state.mode === MODES[1]);
  anovaPanel.style().set('shown', state.mode === MODES[2]);
  phenoPanel.style().set('shown', state.mode === MODES[3]);
  kgPanel.style().set('shown', state.mode === MODES[4]);
  wtdPanel.style().set('shown', state.mode === MODES[5]);
}

modeSelect.onChange(function (v) {
  state.mode = v;
  state.customScale = null;
  state.autofitPending = false;
  syncModePanels();
  refreshMap();
});

projMetricSel.onChange(function (v) {
  state.projMetric = v;
  state.customScale = null;
  var cfgM = PROJ_METRICS[v];
  lowAgreeCheck.style().set('shown', !!cfgM.isDelta);
  if (state.projPeriod === 'custom' && !cfgM.customSupported) {
    state.projPeriod = 'late';
    projPeriodSel.setValue('Late (2076-2100)', false);
    projCustomYrPanel.style().set('shown', false);
    projCustomNote.style().set('shown', true);
  } else {
    projCustomYrPanel.style().set('shown', state.projPeriod === 'custom' && !!cfgM.customSupported);
    projCustomNote.style().set('shown', false);
  }
  refreshMap();
});
projSspSel.onChange(function (v) {
  state.projSsp = SSP_LABEL_TO_CODE[v];
  refreshMap();
});
projPeriodSel.onChange(function (v) {
  state.projPeriod = PERIOD_LABEL_TO_CODE[v];
  var cfgM = PROJ_METRICS[state.projMetric];
  var showCustom = state.projPeriod === 'custom' && !!cfgM.customSupported;
  projCustomYrPanel.style().set('shown', showCustom);
  projCustomNote.style().set('shown', state.projPeriod === 'custom' && !cfgM.customSupported);
  refreshMap();
});
projY0Slider.onChange(function () {
  state.projCustomYears = [projY0Slider.getValue(), projY1Slider.getValue()];
  refreshMap();
});
projY1Slider.onChange(function () {
  state.projCustomYears = [projY0Slider.getValue(), projY1Slider.getValue()];
  refreshMap();
});
lowAgreeCheck.onChange(function (v) {
  state.maskLowAgree = v;
  refreshMap();
});

histMetricSel.onChange(function (v) {
  state.histMetric = v;
  state.customScale = null;
  var hCfg = HIST_METRICS[v];
  histMonthPanel.style().set('shown', !!hCfg.isClim);
  histWindowLabel.style().set('shown', !hCfg.isClim && !hCfg.isStatic);
  histPresetSel.style().set('shown', !hCfg.isClim && !hCfg.isStatic);
  histCustomYrPanel.style().set('shown', !hCfg.isClim && !hCfg.isStatic && state.histPreset === 'Custom years (2001-2024)...');
  refreshMap();
});
histPresetSel.onChange(function (v) {
  state.histPreset = v;
  var rng = HIST_PRESETS[v];
  if (rng) {
    state.histYears = rng;
    histCustomYrPanel.style().set('shown', false);
  } else {
    histCustomYrPanel.style().set('shown', true);
    state.histYears = [histY0Slider.getValue(), histY1Slider.getValue()];
  }
  refreshMap();
});
histY0Slider.onChange(function () {
  state.histYears = [histY0Slider.getValue(), histY1Slider.getValue()];
  refreshMap();
});
histY1Slider.onChange(function () {
  state.histYears = [histY0Slider.getValue(), histY1Slider.getValue()];
  refreshMap();
});
histMonthSel.onChange(function (v) {
  state.histMonth = v;
  refreshMap();
});

anovaMetricSel.onChange(function (v) {
  state.anovaMetric = v;
  state.customScale = null;
  refreshMap();
});
anovaPeriodSel.onChange(function (v) {
  state.anovaPeriod = v.indexOf('Early') === 0 ? 'early' : (v.indexOf('Middle') === 0 ? 'middle' : 'late');
  refreshMap();
});

phenoLayerSel.onChange(function (v) {
  state.phenoLayer = v;
  if (v.indexOf('Griffith-Leeton') === 0) {
    mainMap.setCenter(146.02, -34.55, 10);
  }
  refreshMap();
});

kgLayerSel.onChange(function (v) {
  state.kgLayer = v;
  refreshMap();
});

wtdLayerSel.onChange(function (v) {
  state.wtdLayer = v;
  state.customScale = null;
  refreshMap();
});

// ------------------------------------------------------------------ Click Inspector
mainMap.onClick(function (coords) {
  var pt = ee.Geometry.Point([coords.lon, coords.lat]);
  state.clickedPt = pt;
  drawOverlays();

  var where = coords.lon.toFixed(3) + ' E, ' + Math.abs(coords.lat).toFixed(3) + ' S';
  inspectorPanel.clear();
  inspectorPanel.add(ui.Label('Querying pixel at ' + where + '...', {fontSize: '11px', color: ACCENT}));

  // Sample summary diagnostics at this location in one bundled server call
  var late585 = ee.Image(
    PROJ_PERIOD_COL.filter(ee.Filter.eq('period_code', 'late')).filter(ee.Filter.eq('ssp_code', 'ssp585')).first()
  );
  var late126 = ee.Image(
    PROJ_PERIOD_COL.filter(ee.Filter.eq('period_code', 'late')).filter(ee.Filter.eq('ssp_code', 'ssp126')).first()
  );
  var probeProj = late585.select(['iwu_gl', 'delta_iwu_pct', 'delta_iwu_gl', 'sign_agree'])
    .addBands(late126.select(['delta_iwu_pct']).rename(['ssp126_delta_pct']))
    .reduceRegion({reducer: ee.Reducer.first(), geometry: pt, scale: 27830, maxPixels: 64});

  var probeHist = STATIC_HIST_IMG.select(['mean_irrigated_area_km2', 'hist_mean_iwu_gl', 'hist_mean_ref_iwu_gl', 'hist_mean_etof'])
    .reduceRegion({reducer: ee.Reducer.first(), geometry: pt, scale: 5566, maxPixels: 64});

  var probeKg = KG_IMG.select(['kg_1991_2020', 'kg_2071_2099_ssp585'])
    .reduceRegion({reducer: ee.Reducer.first(), geometry: pt, scale: 1000, maxPixels: 64});

  var probeWtd = WTD_IMG.select(['wtd_hist_m', 'delta_wtd_ssp585_m', 'subsidy_zone_irr', 'crop_rz_m'])
    .reduceRegion({reducer: ee.Reducer.first(), geometry: pt, scale: 1000, maxPixels: 64});

  ee.Dictionary({proj: probeProj, hist: probeHist, kg: probeKg, wtd: probeWtd}).evaluate(function (res) {
    inspectorPanel.clear();
    var hasProj = res && res.proj && res.proj.iwu_gl !== null && res.proj.iwu_gl !== undefined;
    var hasHist = res && res.hist && res.hist.mean_irrigated_area_km2 !== null && res.hist.mean_irrigated_area_km2 !== undefined;
    var hasWtd = res && res.wtd && res.wtd.wtd_hist_m !== null && res.wtd.wtd_hist_m !== undefined;
    if (!hasProj && !hasHist && !hasWtd) {
      inspectorPanel.add(ui.Label(
        'No data at ' + where + '. Click inside the Murray-Darling Basin boundary.',
        {fontSize: '11px', color: '#b2182b'}
      ));
      return;
    }

    function fmtNum(val, dec, signed) {
      if (val === null || val === undefined || isNaN(val)) return 'n/a';
      return (signed && val >= 0 ? '+' : '') + Number(val).toFixed(dec);
    }

    var kgNow = (res.kg && res.kg.kg_1991_2020 !== null && res.kg.kg_1991_2020 !== undefined)
      ? (KG_CODE_NAMES[res.kg.kg_1991_2020] || ('Code ' + res.kg.kg_1991_2020)) : 'Outside mask';
    var kgFut = (res.kg && res.kg.kg_2071_2099_ssp585 !== null && res.kg.kg_2071_2099_ssp585 !== undefined)
      ? (KG_CODE_NAMES[res.kg.kg_2071_2099_ssp585] || ('Code ' + res.kg.kg_2071_2099_ssp585)) : 'Outside mask';
    var cardLines = [
      'Location: ' + where,
      'Climate Zone: ' + kgNow + ' -> ' + kgFut + ' (2071-2099 SSP5-8.5)'
    ];
    if (hasHist) {
      cardLines.push(
        '5 km Cell: IA = ' + fmtNum(res.hist.mean_irrigated_area_km2, 2, false) + ' km2 | ' +
        'Hist IWU = ' + fmtNum(res.hist.hist_mean_iwu_gl, 2, false) + ' GL (CSIRO: ' + fmtNum(res.hist.hist_mean_ref_iwu_gl, 2, false) + ' GL) | ' +
        'ET0F = ' + fmtNum(res.hist.hist_mean_etof, 2, false)
      );
    }
    if (hasProj) {
      var d585 = res.proj.delta_iwu_pct;
      var d126 = res.proj.ssp126_delta_pct;
      var agree = Math.round(res.proj.sign_agree || 0);
      cardLines.push(
        '0.25 deg Cell (2076-2100): SSP1-2.6 ' + fmtNum(d126, 1, true) + '% | ' +
        'SSP5-8.5 ' + fmtNum(d585, 1, true) + '% (' +
        fmtNum(res.proj.delta_iwu_gl, 2, true) + ' GL, ' + agree + '/8 GCMs)'
      );
    }
    if (hasWtd) {
      var wLine = '1 km GLOBGM WTD: Hist = ' + fmtNum(res.wtd.wtd_hist_m, 2, false) + ' m | ' +
        'SSP5-8.5 Delta = ' + fmtNum(res.wtd.delta_wtd_ssp585_m, 2, true) + ' m';
      if (res.wtd.subsidy_zone_irr !== null && res.wtd.subsidy_zone_irr !== undefined) {
        var szId = Math.round(res.wtd.subsidy_zone_irr);
        wLine += ' | ' + (WTD_SUBSIDY_NAMES[szId] || ('Class ' + szId)) +
          ' (rz = ' + fmtNum(res.wtd.crop_rz_m, 2, false) + ' m)';
      }
      cardLines.push(wLine);
    }

    var card = ui.Panel({
      widgets: cardLines.map(function (ln, idx) {
        return ui.Label(ln, {
          fontSize: idx === 0 ? '11.5px' : '10.5px',
          fontWeight: idx === 0 ? 'bold' : 'normal',
          color: INK, backgroundColor: PANELBG, margin: '1px 0'
        });
      }),
      style: {backgroundColor: PANELBG, padding: '6px 8px', border: '1px solid ' + BORDER, margin: '2px 0 6px 0'}
    });
    inspectorPanel.add(card);
    if (!hasProj && !hasHist) {
      inspectorPanel.add(note('Non-irrigated cell: showing 1 km Koppen-Geiger and GLOBGM WTD diagnostics only.'));
    }

    // Chart 1: 2025-2100 Multi-SSP Projected Trajectory at 0.25 deg cell
    if (hasProj) {
      var selSsp = state.projSsp;
      var selMeanBand = selSsp + '_iwu_gl';
      var selSdBand = selSsp + '_iwu_sd_gl';
      var fcProj = PROJ_SEAS_COL.sort('season').map(function (im) {
        var v = im.select([
          'ssp126_iwu_gl', 'ssp245_iwu_gl', 'ssp370_iwu_gl', 'ssp585_iwu_gl',
          selSdBand
        ]).reduceRegion({reducer: ee.Reducer.first(), geometry: pt, scale: 27830, maxPixels: 64});
        var mu = ee.Number(ee.Algorithms.If(v.get(selMeanBand), v.get(selMeanBand), 0));
        var sd = ee.Number(ee.Algorithms.If(v.get(selSdBand), v.get(selSdBand), 0));
        return ee.Feature(null, {
          season: im.get('season'),
          ssp126: v.get('ssp126_iwu_gl'),
          ssp245: v.get('ssp245_iwu_gl'),
          ssp370: v.get('ssp370_iwu_gl'),
          ssp585: v.get('ssp585_iwu_gl'),
          sel_lo: mu.subtract(sd),
          sel_mu: mu,
          sel_hi: mu.add(sd)
        });
      }).filter(ee.Filter.notNull(['ssp585']));

      var chSsp = ui.Chart.feature.byFeature(fcProj, 'season', ['ssp126', 'ssp245', 'ssp370', 'ssp585'])
        .setChartType('LineChart')
        .setSeriesNames(['SSP1-2.6', 'SSP2-4.5', 'SSP3-7.0', 'SSP5-8.5'])
        .setOptions({
          title: '0.25 deg Cell: Projected IWU (2025-2100, 8-GCM Mean)',
          titleTextStyle: {fontSize: 11, bold: true, color: INK},
          hAxis: {title: 'Season', format: '####', textStyle: {fontSize: 9}},
          vAxis: {title: 'IWU (GL/cell)', textStyle: {fontSize: 9}},
          colors: ['#0072b2', '#009e73', '#e69f00', '#d55e00'],
          lineWidth: 1.6,
          legend: {position: 'top', textStyle: {fontSize: 9}},
          chartArea: {width: '80%', height: '60%'}, height: 205
        });
      inspectorPanel.add(chSsp);

      var chSpread = ui.Chart.feature.byFeature(fcProj, 'season', ['sel_lo', 'sel_mu', 'sel_hi'])
        .setChartType('LineChart')
        .setSeriesNames(['Mean - 1 SD', SSP_CODE_TO_SHORT[state.projSsp] + ' Mean', 'Mean + 1 SD'])
        .setOptions({
          title: SSP_CODE_TO_SHORT[state.projSsp] + ' Inter-GCM Spread (+/-1 SD, n = 8)',
          titleTextStyle: {fontSize: 11, bold: true, color: INK},
          hAxis: {title: 'Season', format: '####', textStyle: {fontSize: 9}},
          vAxis: {title: 'IWU (GL/cell)', textStyle: {fontSize: 9}},
          series: {
            0: {color: '#9e9ac8', lineWidth: 1, lineDashStyle: [3, 3]},
            1: {color: '#4a1486', lineWidth: 2},
            2: {color: '#9e9ac8', lineWidth: 1, lineDashStyle: [3, 3]}
          },
          legend: {position: 'top', textStyle: {fontSize: 9}},
          chartArea: {width: '80%', height: '60%'}, height: 185
        });
      inspectorPanel.add(chSpread);
    }

    // Chart 2 & 3: Historical 5 km validation series + Sep-Apr monthly ET0F cycle
    if (hasHist) {
      var fcHist = HIST_SEAS_COL.sort('season').map(function (im) {
        var v = im.select(['iwu_gl', 'ref_iwu_gl', 'irrigated_area_km2'])
          .reduceRegion({reducer: ee.Reducer.first(), geometry: pt, scale: 5566, maxPixels: 64});
        return ee.Feature(null, {
          season: im.get('season'),
          mod_iwu: v.get('iwu_gl'),
          ref_iwu: v.get('ref_iwu_gl')
        });
      }).filter(ee.Filter.notNull(['mod_iwu']));

      var chHist = ui.Chart.feature.byFeature(fcHist, 'season', ['mod_iwu', 'ref_iwu'])
        .setChartType('LineChart')
        .setSeriesNames(['Modeled OTTER', 'CSIRO Reference'])
        .setOptions({
          title: '5 km Cell: Historical IWU (2001-2024)',
          titleTextStyle: {fontSize: 11, bold: true, color: INK},
          hAxis: {title: 'Season', format: '####', textStyle: {fontSize: 9}},
          vAxis: {title: 'IWU (GL/cell)', textStyle: {fontSize: 9}},
          colors: ['#0072b2', '#1a1a1a'],
          lineWidth: 2,
          legend: {position: 'top', textStyle: {fontSize: 9}},
          chartArea: {width: '80%', height: '60%'}, height: 185
        });
      inspectorPanel.add(chHist);

      var fcClim = HIST_CLIM_COL.sort('season_order').map(function (im) {
        var v = im.select(['etof_mean', 'eta_mm', 'rain_mm'])
          .reduceRegion({reducer: ee.Reducer.first(), geometry: pt, scale: 5566, maxPixels: 64});
        return ee.Feature(null, {
          mo: im.get('month_label'),
          ord: im.get('season_order'),
          etof: v.get('etof_mean')
        });
      }).filter(ee.Filter.notNull(['etof'])).sort('ord');

      var chClim = ui.Chart.feature.byFeature(fcClim, 'mo', ['etof'])
        .setChartType('ColumnChart')
        .setSeriesNames(['24-yr Mean ET0F'])
        .setOptions({
          title: '5 km Cell: Monthly Crop Coefficient ET0F (Sep-Apr)',
          titleTextStyle: {fontSize: 11, bold: true, color: INK},
          hAxis: {title: 'Month', textStyle: {fontSize: 9}},
          vAxis: {title: 'ET0F (ETa / ET0)', viewWindow: {min: 0, max: 1.0}, textStyle: {fontSize: 9}},
          colors: ['#0f6e6e'],
          legend: {position: 'none'},
          chartArea: {width: '80%', height: '60%'}, height: 165
        });
      inspectorPanel.add(chClim);
    }
  });
});

// ------------------------------------------------------------------ Mount App
ui.root.clear();
ui.root.add(ui.SplitPanel({firstPanel: sidebar, secondPanel: viewportHolder}));

// Initialize layer slots in order: 0 primary field, 1 MDB boundary, 2 GL box
refreshMap();
