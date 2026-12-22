# `tests/` Automated Verification Suite

The unit and integration test suite in `tests/test_pipeline.py` verifies all core physical conservation laws, unit conversions, water-balance kernels, statistical decompositions, and pipeline output integrity.

## Test Coverage (18 Tests)

- **Physical & unit identities:** `depth_area_to_gl` volumetric scaling (`1 GL = 10^3 mm km2`), rain-conserving `360_day` / `noleap` -> Gregorian calendar remapping, ASCE-EWRI (2005) Penman-Monteith daily `ET0` physics (`refet`), extraterrestrial radiation `Ra`, and all 5 `pyCropWat` effective-precipitation methods.
- **OTTER v1.0.1 & SLGA soil kernels:** Continuous daily two-layer water-balance mass conservation (`P + ETaw = ETa + RO + DPerc + dStorage`), SLGA 6-depth available water storage integration, USDA-NRCS Hydrologic Soil Group classification, and monthly soil carry-forward bucket bounds.
- **Statistical & sensitivity invariants:** Non-negative `max(0, ETa - Peff)` bounds, ANOVA variance-share conservation (`GCM + SSP + Interaction = 100%` across raw, unbiased, Bosshard-4, and annual internal methods), Mann-Kendall / Friedman tests, and multiplicative `Fp` phenology scaling.
- **End-to-end integrity assertions:** Verifies exact numerical consistency across generated `results/` tables, `0.05` vs. `0.25 deg` irrigated-area conservation (`<0.05%`), and zero em dashes in auto-generated captions and summary tables.

## Running Tests

```bash
pytest -v tests/test_pipeline.py
```
