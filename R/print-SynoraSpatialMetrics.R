#' @title Print SynoraSpatialMetrics
#' @description Compact console summary of a \code{SynoraSpatialMetrics}
#'   object: sample count, per-table row counts, and an Overview preview,
#'   in a readable one-screen form.
#' @param x A \code{SynoraSpatialMetrics} object returned by
#'   \code{GetSpatialMetrics()}.
#' @param ... Additional arguments passed to \code{print()}.
#' @export
print.SynoraSpatialMetrics <- function(x, ...) {
  overview <- x$Overview
  n_samples <- if (is.data.frame(overview)) nrow(overview) else NA_integer_
  table_names <- c(
    "Overview", "Compartments", "CellTypeAbundance", "DeepNest",
    "DistanceByGroup", "Diversity",
    "CompositionalDivergence", "DistanceShape",
    "AuxiliaryScores", "CompositionalAssociation",
    "DistanceCorrelations",
    "SpatialOpportunity", "CellTypeLocalization", "InfiltrationGradient"
  )
  table_rows <- vapply(table_names, function(table_name) {
    table_data <- x[[table_name]]
    if (is.data.frame(table_data)) nrow(table_data) else 0L
  }, integer(1))

  cat("<SynoraSpatialMetrics>\n")
  if (!is.na(n_samples)) {
    cat("Samples: ", n_samples, "\n", sep = "")
  }
  cat("Tables: ", paste(
    paste0(table_names, " (", table_rows, " rows)"), collapse = "; "
  ), "\n", sep = "")

  if (is.data.frame(overview) && nrow(overview) > 0) {
    preview_columns <- intersect(c(
      "SampleID", "N_Cells", "Nest_Fraction", "Boundary_Fraction",
      "Outside_Fraction", "Noise_Fraction", "Mean_Pairwise_JSD",
      "Has_Deep_Nest"
    ), names(overview))
    cat("\nOverview preview:\n")
    print(utils::head(overview[, preview_columns, drop = FALSE], 6), ...)
  }

  cat(
    "\nDetailed tables: $Overview, $Compartments, $CellTypeAbundance,\n",
    "$DeepNest, $DistanceByGroup,\n",
    "$Diversity, $CompositionalDivergence, $DistanceShape,\n",
    "$AuxiliaryScores,\n",
    "$CompositionalAssociation, and\n",
    "$DistanceCorrelations, $SpatialOpportunity, $CellTypeLocalization, and\n",
    "$InfiltrationGradient. Use FlattenSpatialMetrics() for cohort-ready\n",
    "features.\n",
    sep = ""
  )
  invisible(x)
}
