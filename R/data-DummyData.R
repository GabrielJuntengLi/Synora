#' Dummy dataset
#'
#' A Perlin-noise benchmark dataset shipped with the package.
#'
#' @format A named list of 5 data frames, one per Perlin-noise frequency.
#' Each data frame contains:
#' \describe{
#'   \item{Cell_ID}{Integer cell identifier.}
#'   \item{X}{X coordinate.}
#'   \item{Y}{Y coordinate.}
#'   \item{CT}{Binary annotation used in Synora examples.}
#'   \item{Distance2TrueContour}{Unsigned distance to the ground-truth contour
#'   used in synthetic benchmarking.}
#' }
#' @source Generated for Synora benchmarking examples and tests.
"DummyData"
