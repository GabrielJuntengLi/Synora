# Synora 1.4.0

## Changes from 1.3.0

- `GetSpatialMetrics()` now defaults to `FEATURE_SET = "core"`. Panel
  membership is defined by feature family across cell groups. Enrichment
  and gradient odds ratios are included for every named group by default.
- Extended adds measurements including the boundary-to-nest ratio, signed
  and absolute mean distance, alternative diversity indices, score-distance
  correlation and gradient slopes. The feature dictionary now includes
  `BiologicalInterpretation` for either panel.
- Both panels pool boundary cells and omit skewness, excess kurtosis and
  rarefied richness by default. Set the corresponding `SKIP_BOUNDARY_STRATA`,
  `SKIP_SKEWNESS`, `SKIP_KURTOSIS` or `SKIP_RAREFIED_RICHNESS` argument to
  `FALSE` to request each family. Supplying `RAREFACTION_N` enables
  rarefaction unless explicitly skipped. Capacity and planning helpers
  also pool boundary cells by default.
- `FlattenSpatialMetrics()` omits Noise, MissingAnnotation and pairs
  involving those regions for both panels. Set `DROP_NOISE = FALSE` and
  `DROP_MISSING_ANNOTATION = FALSE` to include them. Structured estimates
  and sample denominators are unchanged by these export options.
- Study thresholds are disabled by default. Move `MIN_RELIABLE_N` and
  `QC_THRESHOLDS` to `ApplySpatialQC()`. Its long output records flags in
  `Caveat` and preserves values. Noise and missing fraction limits are opt-in.
- Boundary detection and distance calculation are unchanged from 1.3.0.
  For examples and migration guidance see the [README](README.md).

# Synora 1.3.0

## Measurements and export

- `GetSpatialMetrics()` returns a structured `SynoraSpatialMetrics` object.
  Replace earlier wide-table calls with `FlattenSpatialMetrics(x, WIDE = TRUE)`.
  The default long export includes formulas, confidence limits where
  available, caveats and a `SynoraFeatureDictionary` attribute.
- The single panel includes regional composition, group allocation,
  enrichment, diversity, divergence, signed distance, depth-weighted
  penetration, gradient models and boundary score summaries.
- Inner and outer summaries use the stratified boundary column when available.
  Skewness and excess kurtosis are included. Rarefaction runs by default
  for eligible diversity estimates. Use `SKIP_RAREFIED_RICHNESS = TRUE`
  to omit it.
- `MIN_RELIABLE_N` defaults to 20 at derivation. The flat export retains
  Noise and MissingAnnotation by default. Noise and missing annotation
  fraction caveats each use a 0.05 threshold.
- Use `INPUT_COLUMN` in `GetBoundary()` and `COMPARTMENT_COLUMN` in
  `GetDist2Boundary()` in place of the deprecated `ANNO_COLUMN` aliases.
  `GetSpatialMetrics()` still uses `ANNO_COLUMN` for the fixed compartments.
- Distance entropy uses the resolved bin grid. The old per-bin fraction
  and composition tables are no longer returned.

## Cohorts

- `CHUNK = TRUE` supports file manifests, planning and resumable processing
  for all three stages. `GetSpatialMetricsFiles()` supports explicit paths.
- `RarefactionCapacity()`, `CohortRarefactionPlan()` and `RarefactionPlan()`
  support consistent rarefaction depths across jobs. `DistanceBinBreaks()`
  provides a shared distance grid. `SynoraFormats()` reports format availability.
