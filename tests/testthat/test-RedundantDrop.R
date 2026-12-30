# The redundant-feature announcement is de-duplicated per process through
# .flattenSpatialMetricsWarningCache: the full feature list is printed the
# first time a drop pattern is seen, a one-line reminder the second time, and
# nothing afterwards. A different pattern starts over.

# Run `expr` with a private, restored copy of the announcement cache so these
# tests never leak state into (or inherit it from) other files.
with_isolated_announcement_cache <- function(expr) {
  cache <- Synora:::.flattenSpatialMetricsWarningCache
  before <- ls(cache, all.names = TRUE)
  saved <- if (length(before)) mget(before, envir = cache) else list()
  on.exit({
    rm(list = ls(cache, all.names = TRUE), envir = cache)
    if (length(saved)) list2env(saved, envir = cache)
  }, add = TRUE)
  rm(list = before, envir = cache)
  force(expr)
}

test_that("redundant-drop announcement is verbose once, short on repeats", {
  with_isolated_announcement_cache({
    feats <- c(
      "Compartments.Boundary.A.Global_Fraction",
      "Compartments.Outside.A.Global_Fraction"
    )
    expect_message(
      Synora:::.announceDroppedFeatures(feats),
      "biologically redundant feature\\(s\\):"
    )
    expect_message(
      Synora:::.announceDroppedFeatures(feats),
      "identical to the set listed above"
    )
    expect_silent(Synora:::.announceDroppedFeatures(feats))

    # A different drop pattern is announced in full again, and the same
    # pattern in a different order still counts as the same pattern.
    other <- c(
      "Compartments.Boundary.B.Global_Fraction",
      "Compartments.Nest.B.Global_Fraction"
    )
    expect_message(
      Synora:::.announceDroppedFeatures(other),
      "biologically redundant feature\\(s\\):"
    )
    expect_message(
      Synora:::.announceDroppedFeatures(rev(other)),
      "identical to the set listed above"
    )
  })
})

test_that("announcing an empty drop set is silent", {
  with_isolated_announcement_cache({
    expect_silent(Synora:::.announceDroppedFeatures(character(0)))
  })
})

test_that("the first announcement lists every dropped feature and its count", {
  with_isolated_announcement_cache({
    feats <- c("A.B.C.Global_Fraction", "A.D.C.Global_Fraction")
    expect_message(
      Synora:::.announceDroppedFeatures(feats),
      "Dropped 2 biologically redundant feature\\(s\\): A\\.B\\.C\\.Global_Fraction"
    )
  })
})
