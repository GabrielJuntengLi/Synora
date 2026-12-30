# Package-level documentation and shared declarations -----------------------

#' Synora: Boundary-Anchored Analysis of Spatial Tissue Organization
#'
#' [GetBoundary()] locates a tissue interface from cell coordinates and an
#' input label. [GetDist2Boundary()] measures signed distance to that interface.
#' [GetSpatialMetrics()] summarizes the resulting compartments and distances
#' by sample and, optionally, by named cell group.
#'
#' @details
#' Version 1.4.0 uses Core by default. Select Extended with
#' `FEATURE_SET = "extended"`. Both panels pool boundary cells and skip
#' rarefaction, skewness and excess kurtosis unless explicitly requested.
#' [FlattenSpatialMetrics()] omits diagnostic regions by default.
#' Use [ApplySpatialQC()] after derivation to flag limited support.
#'
#' [FlattenSpatialMetrics()] returns a long table or a wide matrix of
#' features in a tibble. Both carry a `SynoraFeatureDictionary` attribute.
#' Use [GetSpatialMetricsFiles()] to process a manifest of saved samples.
#'
#'
#' @keywords internal
#' @importFrom magrittr %>%
#' @importFrom rlang :=
#' @importFrom stats median
#' @importFrom utils data head tail
"_PACKAGE"

# Column names, tidy-eval pronouns and small numeric placeholders that are only
# ever referenced inside dplyr/tidyr/purrr data masks or `$` expressions. None
# of them is a real object in the package namespace; declaring them keeps
# `R CMD check` from reporting them as undefined globals.
utils::globalVariables(c(
  # tidy-eval pronouns and internal helper columns
  ".", ".data", ".GroupKey", ".Key", ".Metric", ".RowID", ".UsesCellType",
  # annotation / compartment vocabulary
  "Anno", "anno_from", "anno_to", "SynoraAnnotation", "Compartment",
  "BoundaryScore", "Dist", "Mean_Anno", "Mixedness", "Nb_Anno", "Nb_Count",
  "NeighborhoodRadius", "Orientedness", "Nest",
  # metric-table schema
  "BiologicalDomain", "CI_High", "CI_Low", "CI_Type", "CI_Value", "Caveat",
  "Detail", "Estimand", "Feature", "FeatureGroup", "Formula", "Group",
  "High", "ID", "InformationSources", "IsCountDependent", "Low", "Metric",
  "Mean", "Parent_Metric", "PipelineLineage", "RawRange", "SD", "SampleID",
  "SourceTable", "SpatialInformationTier", "SpatialInformationTierCode",
  "UsesCellType", "UsesCellTypeAnnotation", "Value",
  # cell-level coordinate / identity columns
  "Cell_ID", "X", "Y", "X_u", "X_u_Sum", "X_u_SumBg", "Y_u", "Y_u_Sum",
  "Y_u_SumBg", "cx", "cy", "kx", "ky", "ind1", "ind2", "xi", "yi",
  "x0", "x1", "x2", "y0", "y1", "y2",
  # cohort / rarefaction plumbing
  "capacity_p10", "e_hi", "e_lo", "from", "nodes", "to",
  "n_group_id", "n_group_size"
))
