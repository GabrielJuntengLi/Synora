#' Apply study-specific support checks after spatial measurement
#'
#' @description Annotate a long feature table with study-specific caveats.
#'   Derive the measurements once and compare different support rules without
#'   changing the estimates. Inspect flags in `Caveat` for long output
#'   or in columns ending in `__caveat` for wide output.
#' @param INPUT A saved or newly derived \code{SynoraSpatialMetrics} object.
#' @param QC_THRESHOLDS Named list of count floors. Each rule accepts one
#'   non-negative integer or a named vector of group minima with an optional
#'   \code{.default}. Unspecified groups and rules have no floor.
#'   \code{distance_median} and \code{distance_iqr} use finite group distances,
#'   \code{depth} uses positive group nest depths, \code{nest}, \code{boundary}
#'   and \code{outside} use whole-sample group counts for allocation, and
#'   \code{gradient} uses the smaller positive-depth model class.
#' @param MIN_RELIABLE_N Optional common count floor for sample, compartment,
#'   group, gradient model and paired correlation denominators.
#' @param NOISE_FRACTION_THRESHOLD Optional upper bound on the noise fraction
#'   for denominator-dependent estimates, between zero and one.
#' @param MISSING_ANNOTATION_THRESHOLD Optional upper bound on the missing
#'   annotation fraction for denominator-dependent estimates, between zero and one.
#' @param MIN_CLASSIFIED_FRACTION Optional lower bound on classification
#'   coverage for diversity estimates, between zero and one.
#' @param ... Additional arguments for \code{\link{FlattenSpatialMetrics}}.
#' @return A flat export with study flags in \code{Caveat}. No thresholds are
#'   supplied by default. Equality passes. The input and estimates are preserved.
#'   Select eligible measurements separately. Historical fit statuses cannot
#'   be recalculated from summaries alone.
#' @examples
#' data("DummyData")
#' b <- GetBoundary(DummyData[[3]], CELL_ID_COLUMN = "Cell_ID",
#'                  X_POSITION = "X", Y_POSITION = "Y", INPUT_COLUMN = "CT",
#'                  RADIUS = 20, NEST_SPECIFICITY = 0.25, BOUNDARY_SPECIFICITY = 0.05)
#' m <- GetSpatialMetrics(GetDist2Boundary(b), CELL_TYPE_COLUMN = "CT")
#' # Illustrative thresholds for a sensitivity analysis.
#' flagged <- ApplySpatialQC(m, QC_THRESHOLDS = list(distance_median = 20, gradient = 10))
#' head(flagged[c("Feature", "Value", "Caveat")])
#' @export
ApplySpatialQC <- function(INPUT, QC_THRESHOLDS = NULL, MIN_RELIABLE_N = NULL,
                           NOISE_FRACTION_THRESHOLD = NULL,
                           MISSING_ANNOTATION_THRESHOLD = NULL,
                           MIN_CLASSIFIED_FRACTION = NULL, ...) {
  if (!inherits(INPUT, "SynoraSpatialMetrics")) {
    stop("INPUT must be a SynoraSpatialMetrics object.")
  }
  if (!is.null(MIN_CLASSIFIED_FRACTION) &&
      (!is.numeric(MIN_CLASSIFIED_FRACTION) || length(MIN_CLASSIFIED_FRACTION) != 1L ||
       !is.finite(MIN_CLASSIFIED_FRACTION) || MIN_CLASSIFIED_FRACTION < 0 ||
       MIN_CLASSIFIED_FRACTION > 1)) {
    stop("MIN_CLASSIFIED_FRACTION must be NULL or a number in [0, 1].")
  }
  rules <- c("distance_median", "distance_iqr", "depth", "nest", "boundary",
             "outside", "gradient")
  valid_count <- function(x) {
    is.numeric(x) && length(x) > 0 && is.null(dim(x)) &&
      all(is.finite(x) & x >= 0 & x <= .Machine$integer.max & x == floor(x))
  }
  if (!is.null(QC_THRESHOLDS) && (!is.list(QC_THRESHOLDS) ||
      (length(QC_THRESHOLDS) && (is.null(names(QC_THRESHOLDS)) ||
       anyDuplicated(names(QC_THRESHOLDS)) || !all(names(QC_THRESHOLDS) %in% rules))))) {
    stop("QC_THRESHOLDS must be a named list of known rules.")
  }
  for (key in names(QC_THRESHOLDS)) {
    x <- QC_THRESHOLDS[[key]]
    if (!valid_count(x) || (is.null(names(x)) && length(x) != 1L) ||
        anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x))) {
      stop("Invalid QC_THRESHOLDS count or group name for ", key)
    }
  }
  if (!is.null(MIN_RELIABLE_N) &&
      (!valid_count(MIN_RELIABLE_N) || length(MIN_RELIABLE_N) != 1L)) {
    stop("MIN_RELIABLE_N must be a non-negative integer.")
  }
  minimum <- function(rule, groups) {
    x <- QC_THRESHOLDS[[rule]]
    if (is.null(x)) return(rep(0, length(groups)))
    if (is.null(names(x))) return(rep(x, length(groups)))
    limit <- x[groups]
    limit[is.na(limit)] <- if (".default" %in% names(x)) x[[".default"]] else 0
    unname(limit)
  }
  denominators <- c(Overview = "N_Cells", SpatialOpportunity = "N_Cells_Total",
                    Compartments = "N_Denominator", CellTypeAbundance = "N_Denominator",
                    DeepNest = "N_Group_Total", CellTypeLocalization = "N_Group_Total",
                    InfiltrationGradient = "N_Cells_Model", DistanceCorrelations = "N_Cells")
  for (tab in intersect(names(denominators), names(INPUT))) {
    d <- INPUT[[tab]]
    if (!is.null(MIN_RELIABLE_N) && is.data.frame(d) && nrow(d)) {
      d$Low_N_Flag <- d[[denominators[[tab]]]] < MIN_RELIABLE_N
      INPUT[[tab]] <- d
    }
  }
  for (tab in c("DistanceByGroup", "DeepNest", "CellTypeLocalization", "InfiltrationGradient")) {
    d <- INPUT[[tab]]
    if (!is.data.frame(d) || !nrow(d)) next
    if (tab == "DistanceByGroup") {
      d$N_Min_Median <- ifelse(d$Group == "All", 0, minimum("distance_median", d$Group))
      d$N_Min_IQR <- ifelse(d$Group == "All", 0, minimum("distance_iqr", d$Group))
    } else if (tab == "DeepNest") {
      d$N_Min_Depth <- ifelse(d$Group == "All", 0, minimum("depth", d$Group))
    } else if (tab == "CellTypeLocalization") {
      d$N_Min_Localization <- 0
      for (region in c("Nest", "Boundary", "Outside")) {
        ix <- d$Compartment == region
        d$N_Min_Localization[ix] <- minimum(tolower(region), d$Group[ix])
      }
    } else {
      d$N_Min_Gradient <- minimum("gradient", d$Group)
      d$N_Minority <- pmin(d$N_Group_Cells_Model, d$N_Cells_Model - d$N_Group_Cells_Model)
    }
    INPUT[[tab]] <- d
  }
  attr(INPUT, "SpatialSupportRules") <- list(count = MIN_RELIABLE_N, metrics = QC_THRESHOLDS,
                                              classified = MIN_CLASSIFIED_FRACTION)
  FlattenSpatialMetrics(INPUT, NOISE_FRACTION_THRESHOLD = NOISE_FRACTION_THRESHOLD,
                        MISSING_ANNOTATION_THRESHOLD = MISSING_ANNOTATION_THRESHOLD, ...)
}
