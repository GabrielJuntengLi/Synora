# Synora 1.4.0 (experimental)

- **Stable 1.3.0** | [lzxlab/Synora](https://github.com/lzxlab/Synora)
- **Experimental 1.4.0** | [GabrielJuntengLi/Synora](https://github.com/GabrielJuntengLi/Synora) (this repository)

Synora measures how cells are distributed around a tissue boundary. It combines
local mixing with the orientation of neighboring cells to locate the interface.
Signed distances then let you ask where a cell group concentrates and how its
prevalence changes with depth.

![Synora boundary detection and spatial analysis](Synora_Figure.png)

## Choosing a version

Use stable 1.3.0 for the single-panel workflow. Choose experimental 1.4.0
to evaluate Core and Extended panels with separate post-derivation QC.
Both versions use the same boundary detection and signed distances.

| Behavior | 1.3.0 (stable) | 1.4.0 (experimental) |
| --- | --- | --- |
| Feature selection | One broad panel | Core by default, Extended adds families |
| Inner and outer boundary summaries | Included when available | Pooled by default in both panels |
| Rarefied richness | On for eligible diversity estimates | Off unless requested or a depth is supplied |
| Skewness and excess kurtosis | Included | Independent opt-ins in either panel |
| Mean and mean absolute distance, boundary-to-nest ratio | Included | Extended |
| Boundary score versus distance correlation | On by default | Off in Core, on in Extended |
| Noise and MissingAnnotation in flat output | Retained by default | Omitted by default, including pairs involving either region |
| Support checks | `MIN_RELIABLE_N = 20` at derivation, noise and missing fraction limits of 0.05 at export | No default study thresholds. Use `ApplySpatialQC()` after derivation |
| Feature dictionary | Includes formulas and suggested transformations | Adds biological interpretations |

## Installation

Use R 4.0 or later. From the repository root, run `remotes::install_local(".")`
to install the checked-out source. To install from GitHub, use the repository
for this edition.

```r
remotes::install_github("GabrielJuntengLi/Synora")
```

Both releases install as `Synora`. Use separate R libraries to keep both
installed, restart R when switching, and check `packageVersion("Synora")`.
For reproducibility, pin the commit with `ref` in `install_github()`.

## From cells to a feature table

Each row represents one cell with an ID, coordinates and a numeric input
label. The simulated example uses the binary `CT` label for boundary detection
and as two illustrative groups. For real data, `CELL_TYPE_COLUMN` can refer to
an independent cell annotation. Omit it for sample-level summaries alone.

```r
library(Synora)
data("DummyData", package = "Synora")

boundary <- GetBoundary(
  INPUT = DummyData[[3]], CELL_ID_COLUMN = "Cell_ID",
  X_POSITION = "X", Y_POSITION = "Y", INPUT_COLUMN = "CT",
  RADIUS = 20, NEST_SPECIFICITY = 0.25, BOUNDARY_SPECIFICITY = 0.05
)
distance <- GetDist2Boundary(boundary)
groups <- c("0", "1")
metrics <- GetSpatialMetrics(
  distance, CELL_TYPE_COLUMN = "CT", CELL_TYPES_OF_INTEREST = groups,
  SAMPLE_ID = "demo"
)
metrics$Overview

long <- FlattenSpatialMetrics(metrics, INCLUDE_QC = TRUE)
wide <- FlattenSpatialMetrics(metrics, WIDE = TRUE)
dictionary <- attr(long, "SynoraFeatureDictionary")
head(dictionary[c("Feature", "Formula", "BiologicalInterpretation")])
```

`GetBoundary()` assigns Nest, Boundary, Outside and Noise. With the default
direction, distance is positive toward Nest, zero at the boundary and negative
outside. Keep the coordinate scale consistent across samples. An odds ratio
above one indicates increasing odds of group membership per 10 distance
units of positive Nest depth by default.

The long table holds estimates, confidence limits where available, `Detail`
and `Caveat`. The wide table has one row per sample. Alongside each estimate,
it stores a `__caveat` column and, where available, `__ci_low`, `__ci_high`
and `__detail` columns. Select `wide[dictionary$Feature]` for just the
measurements. Keep the structured object for auditing.

| Question | Where to look in `metrics` |
| --- | --- |
| How common is a group in the sample? | `$CellTypeAbundance` |
| What fraction of a region belongs to the group? | `$Compartments`, which also reports enrichment relative to sample abundance |
| Where do the cells of this group reside? | `$CellTypeLocalization` |
| How does composition vary across regions? | `$Diversity` and `$CompositionalDivergence` |
| Is there enough positive Nest depth to interpret penetration? | `$SpatialOpportunity` before `$DeepNest` and `$InfiltrationGradient` |

An unavailable gradient can reflect absent Nest depth or a single group in the
model. Check `Gradient_Status` before interpreting an estimate. A missing
value does not establish biological exclusion.

## Choosing features in 1.4.0

Core membership depends on the feature family and applies to every named
group by default. A study can select individual measurements after examining
support, availability and redundancy.

| Domain | Core | Extended additions |
| --- | --- | --- |
| Regional size and depth | Compartment fractions, absolute distance P95, Nest median and P90, Outside P90 | Boundary-to-nest ratio and maxima |
| Composition and localization | Abundance, composition, enrichment, allocation and Cramer's V | Eligible input-label means and chi-square tests |
| Diversity and divergence | Shannon, Simpson, observed richness, Berger-Parker dominance, pairwise and region-to-global Jensen-Shannon divergence | Hill and Renyi indices, evenness, richness estimators and average divergence |
| Distance | Group median and IQR, sample P10 and P90 | Signed and absolute means, CV, nestward fraction, MAD, entropy and decay fits |
| Penetration | Group depth median and P90, depth-weighted composition and gradient odds ratio | Mean depth weight, weighted abundance, overall penetration score and gradient slope |

Core retains boundary score means in `$AuxiliaryScores` for inspection.
Extended includes those means in the export. Both panels keep diagnostic
compartments in the structured tables. Restoring them at export leaves the
original denominators unchanged.

```r
extended <- GetSpatialMetrics(
  distance, CELL_TYPE_COLUMN = "CT", CELL_TYPES_OF_INTEREST = groups,
  FEATURE_SET = "extended", SAMPLE_ID = "demo"
)
with_diagnostics <- FlattenSpatialMetrics(
  extended, DROP_NOISE = FALSE, DROP_MISSING_ANNOTATION = FALSE
)
```

### Migrating a 1.3 analysis

Extended alone does not reproduce a 1.3 export. Each of the following switches
works independently in both panels. Set it to `FALSE` to request the measure.

| Argument | Measurement |
| --- | --- |
| `SKIP_BOUNDARY_STRATA` | Inner and outer boundary summaries when stratified annotations exist |
| `SKIP_SKEWNESS` | Signed distance and boundary score skewness |
| `SKIP_KURTOSIS` | Signed distance excess kurtosis |
| `SKIP_RAREFIED_RICHNESS` | Rarefied richness at automatic depth or a supplied `RAREFACTION_N` |

Providing `RAREFACTION_N` also enables rarefaction unless explicitly skipped.
Strata affect automatic depth and mean pairwise divergence. Match the
`SKIP_BOUNDARY_STRATA` setting in `RarefactionCapacity()` and `RarefactionPlan()`.

Move any non-NULL `MIN_RELIABLE_N` or `QC_THRESHOLDS` argument out of
`GetSpatialMetrics()`. This example illustrates a study rule for median
distance and the smaller class in the gradient model. Choose thresholds for
your study. The flags preserve the values and leave the input object unchanged.

```r
flagged <- ApplySpatialQC(
  metrics, QC_THRESHOLDS = list(distance_median = 20, gradient = 10),
  INCLUDE_QC = TRUE
)
head(flagged[c("Feature", "Value", "Caveat")])
```

Objects without panel metadata retain the old diagnostic-region export
defaults. Re-exporting cannot reconstruct missing measurements or refit a
model. Use the original release and settings for exact reproduction.

## Cohort workflows

For an in-memory cohort, supply a named list of distance tables or use
`SAMPLE_COLUMN` to split a single table. Keep group definitions consistent
using `CELL_TYPES_OF_INTEREST`. A named list can combine related annotations.
Overlapping groups restrict the interpretation of compositional statistics.

For file-based runs, `GetBoundary()`, `GetDist2Boundary()` and
`GetSpatialMetrics()` share the `ChunkSlides()` interface. The example
below creates a one-sample manifest and previews the assignment.

```r
input_path <- tempfile(fileext = ".rds")
saveRDS(distance, input_path)
manifest <- data.frame(SampleID = "demo", DistanceFile = input_path)
plan <- GetSpatialMetrics(
  manifest, CHUNK = TRUE, N_JOBS = 1, PLAN = TRUE,
  OUT_DIR = tempdir(), CELL_TYPE_COLUMN = "CT", CELL_TYPES_OF_INTEREST = groups
)
```

Use `PLAN = FALSE` to process the manifest, `CHUNK_ID` to select a job or
`GetSpatialMetricsFiles()` for explicit output paths. Use separate output
directories when changing release or settings because completed files are
skipped on resume. `SynoraFormats()` lists available storage formats.

For comparable rarefaction across separate jobs, plan the depth across
the cohort with `RarefactionPlan()` and join `RAREFACTION_N` by sample ID.
Use `DistanceBinBreaks()` for shared distance bins when computing entropy.

## Documentation and support

See `?Synora`, `?GetSpatialMetrics` and `?FlattenSpatialMetrics` for arguments
and definitions. [Release notes](NEWS.md) cover changes between versions.
Report problems to the [issue tracker](https://github.com/GabrielJuntengLi/Synora/issues)
with your package version and a reproducible example.

Licensed under GPL-3.

## Citation

> Li J-T, et al. *Synora: vector-based boundary detection for spatial omics.*
> bioRxiv (2026). [doi:10.64898/2026.02.26.708395](https://doi.org/10.64898/2026.02.26.708395)
