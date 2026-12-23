"""OTTER daily two-layer root-zone soil-water balance and Australian SLGA soil utilities.

Vendors the core daily water-balance kernel (`etof_interp`, `do_wb_interp`) from
OTTER v1.0.1 (WATRS Lab, California State University Monterey Bay;
https://github.com/watrs-csumb/otter, commit 39c3ded528, 2026-12-18;
Doherty et al., 2026, https://doi.org/10.2139/ssrn.6986440), licensed under the
Apache License 2.0 (http://www.apache.org/licenses/LICENSE-2.0). Numba JIT is
used when installed, with a pure-Python fallback otherwise.

Also provides:
  - Cumulative root-zone Available Water Storage (AWS, mm) integration over the
    six Soil and Landscape Grid of Australia (SLGA; CSIRO, CC BY 4.0; Grundy et
    al., 2015) standard depth horizons (0-5, 5-15, 15-30, 30-60, 60-100, and
    100-200 cm).
  - USDA-NRCS Hydrologic Soil Group (A=1, B=2, C=3, D=4) derivation from SLGA
    clay and sand fractions and SCS Curve Number lookup using OTTER's official
    `cn_table.csv` and `cdl_rz_cn.csv` crop rooting-depth and CN categories.
  - Vectorized multi-cell runner for continuous 12-month historical (2000-2024)
    and CMIP6-projected (2023-2100) daily simulations without annual resets.
  - Monthly soil-moisture carry-forward diagnostic (NWI T1 bucket rule) for
    head-to-head benchmarking against OTTER and pyCropWat methods.
"""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np

try:
    from numba import njit
except ImportError:  # pragma: no cover - plain Python fallback
    def njit(f=None, **_):
        return f if f is not None else (lambda g: g)


# ---------------------------------------------------------------------------
# OTTER Official SCS Curve Number Table (src/otter/static/cn_table.csv)
# Columns: Hydrologic Soil Group [A, B, C, D]
# ---------------------------------------------------------------------------
OTTER_CN_TABLE: Dict[int, Tuple[float, float, float, float]] = {
    1: (75.66666667, 84.66666667, 89.66666667, 92.33333333),  # Fallow
    2: (68.25, 78.50, 85.50, 88.75),                          # Row crops (cotton)
    3: (63.00, 74.50, 82.50, 86.25),                          # Small grains / seasonal crops
    4: (62.00, 74.50, 83.00, 87.00),                          # Close-seeded / rice
    5: (52.00, 69.66666667, 79.66666667, 84.33333333),        # Pasture / grazing
    6: (30.00, 58.00, 71.00, 78.00),                          # Meadow / hay
    8: (44.00, 65.33333333, 76.66666667, 82.33333333),        # Orchards / tree crops
}

# Mapping CSIRO Collection 73785 5 irrigated phenological classes to OTTER's
# official cdl_rz_cn.csv rooting depths (m) and CN categories.
CSIRO_CLASS_OTTER_PARAMS: Dict[int, Tuple[float, int]] = {
    1: (1.70, 2),  # Cotton-like summer crops -> CDL #2 Cotton (rz=1.70 m, CN cat 2)
    2: (0.75, 4),  # Rice-like crops -> CDL #3 Rice (rz=0.75 m, CN cat 4)
    3: (1.50, 8),  # Orchards / annual pastures -> CDL #66-75 Orchards (rz=1.50 m, CN cat 8)
    4: (1.50, 5),  # Irrigated pastures -> CDL #176 Grass/Pasture (rz=1.50 m, CN cat 5)
    5: (1.50, 3),  # Seasonal irrigated crops -> CDL #21-25 Small grains (rz=1.50 m, CN cat 3)
}

# SLGA 6 standard GlobalSoilMap horizon intervals (top_cm, bottom_cm)
SLGA_DEPTH_INTERVALS_CM: Tuple[Tuple[float, float], ...] = (
    (0.0, 5.0),
    (5.0, 15.0),
    (15.0, 30.0),
    (30.0, 60.0),
    (60.0, 100.0),
    (100.0, 200.0),
)

OTTER_MAX_PROFILE_DEPTH_CM: float = 200.0  # SLGA full modeled profile depth (2.0 m)


# ---------------------------------------------------------------------------
# Vendored OTTER v1.0.1 Core Daily Water-Balance Kernel (Apache-2.0)
# Source: https://github.com/watrs-csumb/otter/blob/39c3ded528/src/otter/water_balance.py
# ---------------------------------------------------------------------------
@njit
def etof_interp(et_ts, eto_ts, nodata=-9999.0, dtype="float32", max_etof=2.0, min_eto=0.01):
    """Interpolate sparse ET observations daily via EToF = ET / ETo."""
    etof_ts = np.zeros_like(eto_ts, dtype=np.float32)

    first_et_ind = np.argmax(et_ts != nodata)
    first_et_val = et_ts[first_et_ind]
    eto_work = eto_ts.copy()
    eto_work[eto_work < min_eto] = min_eto

    first_etof = first_et_val / eto_work[first_et_ind]
    etof_ts[: first_et_ind + 1] = min(first_etof, max_etof)

    start_ind = first_et_ind
    for i in range(first_et_ind + 1, et_ts.size):
        if et_ts[i] != nodata:
            start_etof = min(et_ts[start_ind] / eto_work[start_ind], max_etof)
            end_etof = min(et_ts[i] / eto_work[i], max_etof)
            etof_ts[start_ind : i + 1] = np.linspace(start_etof, end_etof, i + 1 - start_ind)
            start_ind = i
        else:
            if i == et_ts.size - 1:
                etof_ts[start_ind:] = min(et_ts[start_ind] / eto_work[start_ind], max_etof)
            else:
                continue

    return etof_ts * eto_work


@njit
def do_wb_interp(
    aws_max: float,
    aws_u_ts: np.ndarray,
    cn_ts: np.ndarray,
    pr_ts: np.ndarray,
    et_ts: np.ndarray,
    eto_ts: np.ndarray,
    nodata: float = -9999.0,
    init_dru_frac: float = 0.5,
    init_drl_frac: float = 0.5,
    mad_frac: float = 0.5,
    crop_switch_rule: str = "boundary_transfer",
    interp_et: bool = False,
):
    """Run OTTER v1.0.1 daily two-layer root-zone water balance for one cell/field.

    Parameters
    ----------
    aws_max : float
        Total soil profile available water storage (mm) down to max profile depth.
    aws_u_ts : np.ndarray
        Daily upper (crop root-zone) available water storage (mm), <= aws_max.
    cn_ts : np.ndarray
        Daily SCS curve number (dimensionless, 30..98).
    pr_ts : np.ndarray
        Daily precipitation (mm day-1).
    et_ts : np.ndarray
        Daily actual evapotranspiration (mm day-1), or sparse values with `nodata`
        when `interp_et=True`.
    eto_ts : np.ndarray
        Daily reference evapotranspiration (mm day-1), used only when `interp_et=True`.
    init_dru_frac, init_drl_frac : float
        Initial depletion fractions for upper and lower reservoirs (0=full, 1=empty).
    mad_frac : float
        Management-allowed depletion fraction of upper root zone (default 0.5).
    crop_switch_rule : str
        'boundary_transfer' (OTTER v1.0.1 PR #4) or 'uniform' (original Eqns 10-11).
    interp_et : bool
        If True, call `etof_interp` to fill `nodata` days in `et_ts`. When daily
        `et_ts` is already populated for every day, setting `interp_et=False`
        preserves exact daily `et_ts` without clipping at `max_etof`.
    """
    if init_dru_frac > mad_frac:
        raise Exception("init_dru_frac is larger than mad_frac (starting more depleted than allowed)")
    if crop_switch_rule != "uniform" and crop_switch_rule != "boundary_transfer":
        raise Exception("crop_switch_rule must be 'uniform' or 'boundary_transfer'")

    num_steps = et_ts.size
    last_dru = aws_u_ts[0] * init_dru_frac
    max_drl = max(aws_max - aws_u_ts[0], 0.0)
    last_drl = max_drl * init_drl_frac
    last_aws_u = aws_u_ts[0]

    dru_ts = np.zeros(num_steps, dtype=np.float32)
    drl_ts = np.zeros(num_steps, dtype=np.float32)
    perc_ts = np.zeros(num_steps, dtype=np.float32)
    dperc_ts = np.zeros(num_steps, dtype=np.float32)
    ro_ts = np.zeros(num_steps, dtype=np.float32)
    etaw_ts = np.zeros(num_steps, dtype=np.float32)
    peff_ts = np.zeros(num_steps, dtype=np.float32)

    if interp_et:
        if np.sum(et_ts != nodata) == 0:
            return dru_ts, drl_ts, perc_ts, dperc_ts, ro_ts, etaw_ts, peff_ts, et_ts
        et_work = etof_interp(et_ts, eto_ts, nodata=nodata)
    else:
        et_work = et_ts.astype(np.float32)

    for i in range(num_steps):
        pr = float(pr_ts[i])
        et = float(et_work[i])
        if not (pr >= 0.0):
            pr = 0.0
        if not (et >= 0.0):
            et = 0.0

        aws_u_i = float(aws_u_ts[i])
        if aws_u_i > aws_max:
            aws_u_i = aws_max

        if aws_u_i != last_aws_u:
            if crop_switch_rule == "uniform":
                total_dep = last_dru + last_drl
                last_dru = total_dep * aws_u_i / aws_max
                last_drl = total_dep * (aws_max - aws_u_i) / aws_max
            else:
                last_aws_l = aws_max - last_aws_u
                new_aws_l = aws_max - aws_u_i
                last_w_u = last_aws_u - last_dru
                last_w_l = last_aws_l - last_drl
                d_aws_u = aws_u_i - last_aws_u
                if d_aws_u > 0.0:
                    if last_aws_l <= 0.0:
                        new_w_u = last_w_u
                    else:
                        new_w_u = last_w_u + d_aws_u * last_w_l / last_aws_l
                else:
                    if last_aws_u <= 0.0:
                        new_w_u = last_w_u
                    else:
                        new_w_u = last_w_u + d_aws_u * last_w_u / last_aws_u
                new_w_l = (last_w_u + last_w_l) - new_w_u
                last_dru = min(max(aws_u_i - new_w_u, 0.0), aws_u_i)
                last_drl = min(max(new_aws_l - new_w_l, 0.0), new_aws_l)
            last_aws_u = aws_u_i
            # Cap depletion cleanly at MAD after crop switch so gridded multi-crop shifts never abort
            if last_dru > mad_frac * aws_u_i:
                last_dru = mad_frac * aws_u_i

        cn_i = float(cn_ts[i])
        S = (25400.0 - 254.0 * cn_i) / cn_i
        if pr > 0.2 * S:
            ro = (pr - 0.2 * S) ** 2 / (pr + 0.8 * S)
        else:
            ro = 0.0

        perc = max(pr - et - ro - last_dru, 0.0)
        dru = min(max(last_dru - pr + et + ro, 0.0), mad_frac * aws_u_i)

        dperc = max(perc - last_drl, 0.0)
        drl = min(max(last_drl - perc, 0.0), aws_max - aws_u_i)

        pr_eff = pr - dperc - ro
        dr_change = dru - last_dru
        etaw = et + perc - dperc - pr_eff - dr_change
        if etaw < 0.0 and etaw > -1e-4:
            etaw = 0.0

        last_dru = dru
        last_drl = drl

        dru_ts[i] = dru
        drl_ts[i] = drl
        perc_ts[i] = perc
        dperc_ts[i] = dperc
        ro_ts[i] = ro
        etaw_ts[i] = etaw
        peff_ts[i] = pr_eff

    return dru_ts, drl_ts, perc_ts, dperc_ts, ro_ts, etaw_ts, peff_ts, et_work


# ---------------------------------------------------------------------------
# Fast Multi-Cell Vectorized Daily OTTER Runner (Static Soil/Crop per Cell)
# ---------------------------------------------------------------------------
@njit
def run_otter_cells_daily(
    pr_2d: np.ndarray,       # (n_days, n_cells) float32
    et_2d: np.ndarray,       # (n_days, n_cells) float32
    aws_max_1d: np.ndarray,  # (n_cells,) float32
    aws_u_1d: np.ndarray,    # (n_cells,) float32
    cn_1d: np.ndarray,       # (n_cells,) float32
    init_dru_frac: float = 0.5,
    init_drl_frac: float = 0.5,
    mad_frac: float = 0.5,
):
    """Run continuous daily OTTER across all irrigated cells simultaneously.

    Mathematically identical to calling `do_wb_interp` on every cell with static
    `aws_u` and `cn`, returning daily `(peff_2d, etaw_2d, ro_2d, dperc_2d, dru_2d)`.
    """
    n_days, n_cells = pr_2d.shape
    peff_out = np.zeros((n_days, n_cells), dtype=np.float32)
    etaw_out = np.zeros((n_days, n_cells), dtype=np.float32)
    ro_out = np.zeros((n_days, n_cells), dtype=np.float32)
    dperc_out = np.zeros((n_days, n_cells), dtype=np.float32)
    dru_out = np.zeros((n_days, n_cells), dtype=np.float32)

    for c in range(n_cells):
        aws_max = float(aws_max_1d[c])
        aws_u = float(aws_u_1d[c])
        if aws_u > aws_max:
            aws_u = aws_max
        max_drl = max(aws_max - aws_u, 0.0)
        mad_cap = mad_frac * aws_u
        cn = float(cn_1d[c])
        S = (25400.0 - 254.0 * cn) / cn
        ia_thresh = 0.2 * S

        last_dru = aws_u * init_dru_frac
        last_drl = max_drl * init_drl_frac

        for t in range(n_days):
            pr = float(pr_2d[t, c])
            et = float(et_2d[t, c])
            if not (pr >= 0.0):
                pr = 0.0
            if not (et >= 0.0):
                et = 0.0

            if pr > ia_thresh:
                ro = (pr - ia_thresh) ** 2 / (pr + 0.8 * S)
            else:
                ro = 0.0

            perc = pr - et - ro - last_dru
            if perc < 0.0:
                perc = 0.0

            dru = last_dru - pr + et + ro
            if dru < 0.0:
                dru = 0.0
            elif dru > mad_cap:
                dru = mad_cap

            dperc = perc - last_drl
            if dperc < 0.0:
                dperc = 0.0

            drl = last_drl - perc
            if drl < 0.0:
                drl = 0.0
            elif drl > max_drl:
                drl = max_drl

            pr_eff = pr - dperc - ro
            etaw = et + perc - dperc - pr_eff - (dru - last_dru)
            if etaw < 0.0 and etaw > -1e-4:
                etaw = 0.0

            last_dru = dru
            last_drl = drl

            peff_out[t, c] = pr_eff
            etaw_out[t, c] = etaw
            ro_out[t, c] = ro
            dperc_out[t, c] = dperc
            dru_out[t, c] = dru

    return peff_out, etaw_out, ro_out, dperc_out, dru_out


# ---------------------------------------------------------------------------
# CSIRO SLGA Soil Profile Integration & USDA-NRCS Hydrologic Soil Groups
# ---------------------------------------------------------------------------
def slga_aws_at_depth(awc_pct_6layers: np.ndarray, rz_cm: np.ndarray | float) -> np.ndarray:
    """Integrate cumulative Available Water Storage (mm) from 0 to `rz_cm` over SLGA 6 horizons.

    Parameters
    ----------
    awc_pct_6layers : np.ndarray
        Shape `(6, ...)` volumetric AWC in percent (0-100%, as stored in `CSIRO/SLGA/AWC`)
        across horizons 0-5, 5-15, 15-30, 30-60, 60-100, and 100-200 cm.
    rz_cm : float or np.ndarray
        Target rooting depth in cm (e.g., 75 to 200 cm). Broadcastable to `awc_pct_6layers[0]`.

    Returns
    -------
    np.ndarray
        Cumulative AWS in mm (since `1% volumetric * 1 cm = 0.1 mm`).
    """
    awc = np.asarray(awc_pct_6layers, dtype=np.float64)
    assert awc.shape[0] == 6, f"Expected 6 SLGA depth horizons, got {awc.shape[0]}"
    rz = np.broadcast_to(np.asarray(rz_cm, dtype=np.float64), awc.shape[1:])
    aws_mm = np.zeros(awc.shape[1:], dtype=np.float64)
    for k, (z0, z1) in enumerate(SLGA_DEPTH_INTERVALS_CM):
        thick_cm = np.clip(rz - z0, 0.0, z1 - z0)
        # 1% volumetric water over 1 cm depth = 0.01 * 10 mm = 0.1 mm
        aws_mm += awc[k] * thick_cm * 0.1
    # Linear extrapolation beyond 200 cm using bottom 100-200 cm layer if requested
    extra_cm = np.maximum(rz - 200.0, 0.0)
    aws_mm += awc[5] * extra_cm * 0.1
    return aws_mm


def slga_texture_to_hsg(clay_pct: np.ndarray, sand_pct: np.ndarray) -> np.ndarray:
    """Map SLGA 0-100 cm clay (%) and sand (%) to USDA-NRCS Hydrologic Soil Group (1=A..4=D).

    Follows USDA-NRCS NEH-630 Ch. 7 / HYSOGs250m texture-to-HSG classification:
      - Group A (1): Sand & Loamy Sand (sand >= 70% and clay < 15%)
      - Group B (2): Sandy Loam, Loam, Silt Loam, Silt (clay < 20%, or clay < 27% with sand < 52%)
      - Group C (3): Sandy Clay Loam, Clay Loam, Silty Clay Loam (20% <= clay < 40%)
      - Group D (4): Clay, Sandy Clay, Silty Clay (clay >= 40%)
    """
    cly = np.asarray(clay_pct, dtype=np.float64)
    snd = np.asarray(sand_pct, dtype=np.float64)
    hsg = np.full(cly.shape, 3, dtype=np.int32)  # default C
    valid = np.isfinite(cly) & np.isfinite(snd)
    # Assign from coarsest to finest so higher clay overrides
    is_a = valid & (snd >= 70.0) & (cly < 15.0)
    is_b = valid & (~is_a) & ((cly < 20.0) | ((cly < 27.0) & (snd < 52.0)))
    is_c = valid & (~is_a) & (~is_b) & (cly < 40.0)
    is_d = valid & (cly >= 40.0)
    hsg[is_a] = 1
    hsg[is_b] = 2
    hsg[is_c] = 3
    hsg[is_d] = 4
    hsg[~valid] = 3  # conservative MDB clay-loam fallback where masked
    return hsg


def cell_crop_otter_params(
    class_shares: np.ndarray,  # (5, ...) fractions summing to 1 for classes 1..5
    hsg_code: np.ndarray,      # (...) int in {1, 2, 3, 4}
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute irrigated-area-weighted cell rooting depth (cm) and SCS Curve Number."""
    w = np.asarray(class_shares, dtype=np.float64)
    assert w.shape[0] == 5, "Expected 5 CSIRO irrigated phenological classes"
    w_sum = np.sum(w, axis=0)
    # Where a cell has zero shares (fallback), use equal-weighted MDB-typical row/grain mix (1.5 m, cat 3)
    w_norm = np.where(w_sum > 0, w / np.where(w_sum > 0, w_sum, 1.0), 0.2)

    hsg = np.clip(np.asarray(hsg_code, dtype=np.int32), 1, 4)
    rz_cm = np.zeros(hsg.shape, dtype=np.float64)
    cn = np.zeros(hsg.shape, dtype=np.float64)
    for idx, cid in enumerate((1, 2, 3, 4, 5)):
        rz_m, cn_cat = CSIRO_CLASS_OTTER_PARAMS[cid]
        cn_row = np.array(OTTER_CN_TABLE[cn_cat], dtype=np.float64)
        cn_cls = cn_row[hsg - 1]
        rz_cm += w_norm[idx] * (rz_m * 100.0)
        cn += w_norm[idx] * cn_cls
    return rz_cm, cn


# ---------------------------------------------------------------------------
# Monthly NWI Soil-Moisture Carry-Forward (Benchmark Diagnostic)
# ---------------------------------------------------------------------------
def monthly_soil_carryforward(
    x_monthly: np.ndarray,    # (n_months, ...) ETa - Peff (mm month-1)
    cap_mm: np.ndarray,       # (...) root-zone PAW storage cap (mm)
    reset_mask: np.ndarray | None = None,  # (n_months,) bool optional annual reset
) -> np.ndarray:
    """Apply NWI T1 monthly soil-moisture carry-forward bucket rule.

    Parameters
    ----------
    x_monthly : np.ndarray
        Monthly water deficit (`ETa - Peff`, mm); negative values indicate wet-month surplus.
    cap_mm : np.ndarray
        Maximum root-zone soil water storage capacity (mm).
    reset_mask : np.ndarray or None
        Optional boolean vector `(n_months,)` resetting storage to 0 at True indices.
        If None, runs continuously across all months without resetting.
    """
    x = np.asarray(x_monthly, dtype=np.float64)
    cap = np.broadcast_to(np.asarray(cap_mm, dtype=np.float64), x.shape[1:])
    out = np.zeros_like(x, dtype=np.float64)
    prev = np.zeros(x.shape[1:], dtype=np.float64)
    for t in range(x.shape[0]):
        if reset_mask is not None and bool(reset_mask[t]):
            prev = np.zeros_like(prev)
        xt = np.where(np.isfinite(x[t]), x[t], 0.0)
        raw = prev + xt
        store = np.minimum(0.0, np.maximum(raw, -cap))
        out[t] = np.maximum(raw, 0.0)
        prev = store
    return out
