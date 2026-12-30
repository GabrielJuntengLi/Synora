metric_fixture <- function() {
  data.frame(
    SynoraAnnotation = rep(c("Nest", "Boundary", "Outside"), each = 12),
    SynoraBoundaryAnnotation = rep(c(NA, "Boundary_Inner", "Boundary_Outer", NA),
                                   c(12, 4, 8, 12)),
    Distance2Boundary = c(1:12, rep(0, 12), -(1:12)^2),
    CellType = rep(c("A", "B"), 18),
    BoundaryScore = seq_len(36)^2 / 1296
  )
}

metric_call <- function(input, ...) {
  GetSpatialMetrics(input, CELL_TYPE_COLUMN = "CellType",
                    CELL_TYPES_OF_INTEREST = c("A", "B"),
                    DISTANCE_BIN_WIDTH = 10, ...)
}

test_that("count floors apply only to supported metrics and retain native estimates", {
  d <- metric_fixture()
  m <- metric_call(d)
  original <- FlattenSpatialMetrics(m)
  f <- ApplySpatialQC(m,
                   QC_THRESHOLDS = list(distance_median = 18, distance_iqr = 19,
                                        gradient = c(A = 6, B = 7), depth = 7,
                                        nest = 18, outside = 19))
  expect_identical(original, FlattenSpatialMetrics(m))
  expect_identical(original$Feature, f$Feature)
  expect_equal(f$Value, original$Value)
  flags <- f$Feature[grepl("LOW_METRIC_SUPPORT", f$Caveat)]
  expect_setequal(flags, c(paste0("DistanceByGroup.", c("A","B"), ".Distance_IQR"),
    paste0("DeepNest.", rep(c("A","B"), each = 2), ".Nest_Depth_", c("Median","P90")),
    "InfiltrationGradient.B.Gradient_Odds_Ratio",
    paste0("CellTypeLocalization.Outside.", c("A","B"), ".Allocation_Fraction")))
  expect_false(any(grepl("LOW_METRIC_SUPPORT", original$Caveat)))
  for (rule in list(list(oops=1), list(depth=NA), list(depth=-1), list(nest=c(2,3)),
                    list(gradient=c(A=3,A=5)), list(depth=1.5))) {
    expect_error(ApplySpatialQC(m, QC_THRESHOLDS=rule), "QC_THRESHOLDS")
  }
  expect_error(metric_call(d, QC_THRESHOLDS=list(depth=20)), "ApplySpatialQC")
  expect_error(metric_call(d, MIN_RELIABLE_N=20), "ApplySpatialQC")
})

test_that("small samples retain mathematical opportunity without automatic QC", {
  d <- metric_fixture()[c(1:8,13:15,25:28),]
  d$SynoraAnnotation[14:15] <- "Noise"
  d$Distance2Boundary[14:15] <- NA_real_
  m <- metric_call(d)
  expect_equal(m$SpatialOpportunity$Opportunity_Status, "Valid")
  expect_true(all(m$InfiltrationGradient$N_Cells_Model == 8))
  expect_true(all(is.finite(m$InfiltrationGradient$Gradient_Odds_Ratio)))
  expect_false(any(grepl("^(Low_N_Flag|N_Min_)", unlist(lapply(m,names)))))
  raw <- FlattenSpatialMetrics(m)
  expect_false(any(grepl("LOW_|HIGH_|INSUFFICIENT_GROUP_CELLS", raw$Caveat)))
  checked <- ApplySpatialQC(m, MIN_RELIABLE_N=20, NOISE_FRACTION_THRESHOLD=.05)
  expect_equal(raw$Value, checked$Value)
  expect_true(any(grepl("LOW_DENOMINATOR",checked$Caveat)))
  expect_true(any(grepl("HIGH_NOISE_FRACTION",checked$Caveat)))
  expect_equal(raw$Caveat, ApplySpatialQC(m)$Caveat)
})

test_that("saved batch QC uses the correct sample and only the requested rules", {
  d <- metric_fixture()
  partial <- d
  partial$SynoraAnnotation[25:28] <- NA_character_
  partial$CellType[1:4] <- "other"
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved))
  saveRDS(metric_call(list(complete = d, partial = partial)), saved)
  m <- readRDS(saved)
  raw <- FlattenSpatialMetrics(m)
  flags <- "HIGH_MISSING_ANNOTATION|PARTIALLY_CLASSIFIED"
  expect_false(any(grepl(flags,raw$Caveat)))
  checked <- ApplySpatialQC(m, MISSING_ANNOTATION_THRESHOLD = .05,
                            MIN_CLASSIFIED_FRACTION = .9)
  expect_equal(checked$Value,raw$Value)
  expect_equal(checked$Feature,raw$Feature)
  expect_setequal(checked$SampleID[grepl("HIGH_MISSING_ANNOTATION",checked$Caveat)],"partial")
  expect_setequal(checked$SampleID[grepl("PARTIALLY_CLASSIFIED",checked$Caveat)],"partial")
  expect_identical(m,readRDS(saved))
})

test_that("renaming a panel preserves core coverage and raw estimates", {
  d <- metric_fixture()
  groups <- c("Inflammatory","Neoplastic","Connective","Epithelial","Dead")
  d$CellType <- rep_len(groups, nrow(d))
  get <- function(...) GetSpatialMetrics(d, CELL_TYPE_COLUMN="CellType",
    CELL_TYPES_OF_INTEREST=groups, DISTANCE_BIN_WIDTH=10, ...)$InfiltrationGradient
  g <- get()
  expect_setequal(g$Group, groups)
  expect_equal(g$N_Cells_Model, rep(12,5))
  expect_false("N_Min_Gradient" %in% names(g))
  expect_setequal(suppressWarnings(get(FEATURE_SET="extended"))$Group, groups)
  expect_setequal(get(GRADIENT_GROUPS=groups[1:2])$Group, groups[1:2])
  expect_null(get(SKIP_INFILTRATION_GRADIENT=TRUE))
  derive <- function(labels) {
    d$CellType <- rep_len(labels, nrow(d))
    m <- GetSpatialMetrics(d, CELL_TYPE_COLUMN="CellType", CELL_TYPES_OF_INTEREST=labels)
    expect_false("N_Min_Localization" %in% names(m$CellTypeLocalization))
    FlattenSpatialMetrics(m)
  }
  a <- derive(groups)
  b <- derive(LETTERS[1:5])
  expect_equal(nrow(a), 110L)
  expect_equal(sum(endsWith(a$Feature,".Enrichment")),15L)
  keys <- a$Feature
  for (i in seq_along(groups)) keys <- gsub(paste0(".",groups[i],"."),paste0(".",LETTERS[i],"."),keys,fixed=TRUE)
  expect_setequal(keys, b$Feature)
  expect_equal(a$Value, b$Value[match(keys,b$Feature)])
  expect_equal(a$Caveat, b$Caveat[match(keys,b$Feature)])
})

test_that("enrichment distinguishes local absence from an undefined baseline", {
  d <- metric_fixture()
  d$CellType <- ifelse(d$SynoraAnnotation == "Nest","A","B")
  flat <- FlattenSpatialMetrics(GetSpatialMetrics(d, CELL_TYPE_COLUMN="CellType",
      CELL_TYPES_OF_INTEREST=c("A","B","C")))
  key <- paste0("Compartments.Nest.",c("A","B","C"),".Enrichment")
  expect_true(all(key %in% flat$Feature))
  expect_equal(flat$Value[match(key,flat$Feature)],c(3,0,NA_real_))
  empty <- FlattenSpatialMetrics(GetSpatialMetrics(d))
  expect_false(any(endsWith(empty$Feature, ".Enrichment")))
  expect_false(any(endsWith(empty$Feature, ".Gradient_Odds_Ratio")))
})

test_that("default results omit optional metrics throughout the output", {
  d <- metric_fixture()
  m <- metric_call(d)
  expect_false(any(c("Rarefaction_N", "Rarefied_Richness") %in% names(m$Diversity)))
  expect_false(any(c("Distance_Skewness", "Distance_Kurtosis") %in% names(m$DistanceShape)))
  expect_false("BoundaryScore_Skewness" %in% names(m$AuxiliaryScores))
  expect_identical(attr(m, "SynoraParameters")$RarefactionPolicy, "Disabled")
  for (tab in list(m$Compartments, m$CellTypeLocalization, m$Diversity,
                   m$AuxiliaryScores, m$CompositionalDivergence)) {
    for (key in grep("^Compartment", names(tab), value = TRUE)) {
      expect_false(any(grepl("Boundary_", tab[[key]])))
    }
  }
  expect_equal(m$Diversity$N_Cells[m$Diversity$Compartment == "Boundary"], 12)
  expect_false("Mean_Pairwise_JSD" %in% names(m$Overview))
  flat <- FlattenSpatialMetrics(m, INCLUDE_QC = TRUE)
  excluded <- "Raref|Skewness|Kurtosis|Boundary_Inner|Boundary_Outer"
  expect_false(any(grepl(excluded, flat$Feature)))
  expect_false(any(grepl(excluded, flat$Detail)))
  expect_false(any(grepl(excluded, names(FlattenSpatialMetrics(m, WIDE = TRUE)))))
  d$SynoraBoundaryAnnotation <- NULL
  expect_equal(metric_call(d), m)
})

test_that("core is a compact subset of extended in tables and flat exports", {
  d <- metric_fixture()
  m <- metric_call(d)
  e <- metric_call(d, FEATURE_SET = "extended")
  expect_identical(attr(m, "SynoraParameters")$FeatureSet, "core")
  expect_error(metric_call(d, FEATURE_SET = "unknown"), "arg")
  expect_null(m$DistanceCorrelations)
  expect_true(is.data.frame(e$DistanceCorrelations))
  expect_false(any(c("Rarefied_Richness", "Rarefaction_N") %in% names(e$Diversity)))
  expect_false(any(grepl("Skewness|Kurtosis", names(e$DistanceShape))))
  expect_false(any(grepl("Boundary_", e$Compartments$Compartment)))
  expect_equal(e$Overview$Mean_Pairwise_JSD,
               mean(e$CompositionalDivergence$JSD, na.rm = TRUE))
  expect_equal(m$InfiltrationGradient$Gradient_Odds_Ratio,
               exp(e$InfiltrationGradient$Gradient_Slope))
  extras <- list(
    Overview = "Boundary_to_Nest_Ratio",
    Diversity = c("Hill_Shannon", "Hill_Simpson", "Shannon_Normalized", "Renyi_Entropy_0",
                  "Chao1_Richness", "Fisher_Alpha"),
    DistanceShape = c("Distance_Entropy", "Infiltration_Decay_Rate", "Distance_MAD"),
    DistanceByGroup = c("Distance_Mean", "Distance_MeanAbs", "Distance_CV", "Nestward_Fraction"),
    SpatialOpportunity = c("Nest_Depth_Max", "Outside_Distance_Max"),
    DeepNest = c("Depth_Weighted_Abundance", "Overall_Penetration_Score", "Mean_Depth_Weight"),
    CompositionalAssociation = c("Chi_Square_Statistic", "Chi_Square_PValue"),
    InfiltrationGradient = c("Gradient_Slope", "Gradient_SE", "Gradient_PValue")
  )
  for (tab in names(extras)) {
    expect_false(any(extras[[tab]] %in% names(m[[tab]])))
    expect_true(all(extras[[tab]] %in% names(e[[tab]])))
  }
  flat <- FlattenSpatialMetrics(m)
  full <- FlattenSpatialMetrics(e)
  expect_true(all(flat$Feature %in% full$Feature))
  expect_equal(flat$Value, full$Value[match(flat$Feature, full$Feature)])
  expect_false(any(grepl("Noise|MissingAnnotation|BoundaryScore|DeepNest.All", flat$Feature)))
  expect_true(all(c("Diversity.Nest.Berger_Parker_Dominance", "Diversity.Nest.Divergence_to_Global",
                    "Diversity.Nest.Shannon", "Diversity.Nest.Simpson", "Diversity.Nest.Richness",
                    "CellTypeLocalization.Nest.B.Allocation_Fraction", "Compartments.Nest.A.Fraction",
                    "DeepNest.A.Nest_Depth_P90", "CompositionalAssociation.Cramers_V",
                    "InfiltrationGradient.B.Gradient_Odds_Ratio") %in% flat$Feature))
  audit <- FlattenSpatialMetrics(m, DROP_NOISE = FALSE, DROP_MISSING_ANNOTATION = FALSE)
  expect_true(all(c("Compartments.Noise.All.Fraction", "Compartments.MissingAnnotation.All.Fraction")
                  %in% audit$Feature))
  batch <- metric_call(list(S = d, T = d))
  wide <- FlattenSpatialMetrics(batch, WIDE = TRUE)
  expect_setequal(grep("__", names(wide), value = TRUE, invert = TRUE), c("SampleID", flat$Feature))
  expect_setequal(attr(wide, "SynoraFeatureDictionary")$Feature, flat$Feature)
  dict <- attr(full, "SynoraFeatureDictionary")
  expect_false(anyNA(dict$BiologicalInterpretation))
  expect_identical(dict$DenominatorMeaning[dict$Feature == "Compartments.Nest.All.Fraction"],
                   "N_Cells_Total")
  expect_identical(dict$DenominatorMeaning[dict$Feature == "Compartments.Nest.A.Fraction"],
                   "N_Cells_Compartment")
  expect_identical(dict$Formula, full$Formula[match(dict$Feature, full$Feature)])
  expect_null(batch$DistanceCorrelations)
  expect_true("Renyi_Entropy_0_5" %in% names(metric_call(d, RENYI_ALPHAS = 0.5)$Diversity))
  expect_false(any(grepl("Renyi", names(metric_call(d, RENYI_ALPHAS = 1)$Diversity))))
  expect_true(is.data.frame(metric_call(d, SKIP_DISTANCE_CORRELATIONS = FALSE)$DistanceCorrelations))
})

test_that("diagnostic compartments are independent opt-ins for both panels", {
  d <- metric_fixture()
  d <- d[rep(seq_len(nrow(d)), each = 3), ]
  d$SynoraAnnotation[1:24] <- rep(c("Noise", NA), each = 12)
  for (panel in c("core", "extended")) {
    m <- metric_call(d, FEATURE_SET = panel)
    batch <- metric_call(list(S = d, T = d), FEATURE_SET = panel)
    flat <- FlattenSpatialMetrics(m)
    audit <- FlattenSpatialMetrics(m, DROP_NOISE = FALSE, DROP_MISSING_ANNOTATION = FALSE)
    noise <- grepl("[.]Noise[.]", audit$Feature)
    missing <- grepl("[.]MissingAnnotation[.]", audit$Feature)
    expect_true(any(noise & missing))
    expect_setequal(flat$Feature, audit$Feature[!noise & !missing])
    expect_equal(flat$Value, audit$Value[match(flat$Feature, audit$Feature)])
    expect_setequal(FlattenSpatialMetrics(m, DROP_NOISE = FALSE)$Feature, audit$Feature[!missing])
    expect_setequal(FlattenSpatialMetrics(m, DROP_MISSING_ANNOTATION = FALSE)$Feature,
                    audit$Feature[!noise])
    wide <- FlattenSpatialMetrics(batch, WIDE = TRUE)
    expect_setequal(attr(wide, "SynoraFeatureDictionary")$Feature, flat$Feature)
    expect_false(any(grepl("[.](Noise|MissingAnnotation)[.]", names(wide))))
  }
  attr(m, "SynoraParameters") <- NULL
  expect_setequal(FlattenSpatialMetrics(m)$Feature, audit$Feature)
})

test_that("sparse tables retain V without Monte Carlo draws in core", {
  d <- metric_fixture()[c(1:3, 13:16), ]
  set.seed(123)
  before <- .Random.seed
  m <- metric_call(d)
  expect_identical(.Random.seed, before)
  expect_warning(e <- metric_call(d, FEATURE_SET = "extended"), "simulated")
  expect_equal(m$CompositionalAssociation$Cramers_V, e$CompositionalAssociation$Cramers_V)
  expect_true(is.finite(m$CompositionalAssociation$Cramers_V))
})

test_that("diversity uses the whole region including unclassified cells", {
  d <- metric_fixture()
  d$CellType[1:4] <- "Other"
  m <- metric_call(d)
  nest <- m$Diversity[m$Diversity$Compartment == "Nest", ]
  expect_equal(nest$Classified_Fraction, 2 / 3)
  expect_equal(nest$Richness, 3)
  expect_equal(nest$Shannon, log(3))
  expect_equal(nest$Simpson, 2 / 3)
  expect_equal(nest$Berger_Parker_Dominance, 1 / 3)
  p <- rep(1 / 3, 3)
  q <- c(16, 16, 4) / 36
  mid <- (p + q) / 2
  expect_equal(nest$Divergence_to_Global, sum(p * log(p / mid) + q * log(q / mid)) / 2)
  expect_true(is.na(m$Diversity$Divergence_to_Global[m$Diversity$Compartment == "Noise"]))
})

test_that("skewness and kurtosis are independent switches", {
  d <- metric_fixture()
  s <- metric_call(d, SKIP_SKEWNESS = FALSE)
  k <- metric_call(d, SKIP_KURTOSIS = FALSE)
  expect_equal(s$DistanceShape$Distance_Skewness, moments::skewness(d$Distance2Boundary))
  expect_true(any(is.finite(s$AuxiliaryScores$BoundaryScore_Skewness)))
  expect_false("Distance_Kurtosis" %in% names(s$DistanceShape))
  expect_equal(k$DistanceShape$Distance_Kurtosis, moments::kurtosis(d$Distance2Boundary) - 3)
  expect_false("Distance_Skewness" %in% names(k$DistanceShape))
  expect_false("BoundaryScore_Skewness" %in% names(k$AuxiliaryScores))
  for (key in c("SKIP_SKEWNESS", "SKIP_KURTOSIS", "SKIP_RAREFIED_RICHNESS",
                "SKIP_BOUNDARY_STRATA")) {
    expect_error(do.call(metric_call, c(list(d), setNames(list(NA), key))), key)
  }
})

test_that("auto depths and planning use only the requested compartments", {
  d <- metric_fixture()
  strata <- metric_call(d, SKIP_BOUNDARY_STRATA = FALSE)
  expect_true(all(c("Boundary_Inner", "Boundary_Outer") %in% strata$Diversity$Compartment))
  expect_false("Rarefaction_N" %in% names(strata$Diversity))
  for (skip in c(TRUE, FALSE)) {
    depth <- if (skip) 12L else 4L
    m <- metric_call(d, SKIP_BOUNDARY_STRATA = skip, SKIP_RAREFIED_RICHNESS = FALSE)
    expect_true(all(m$Diversity$Rarefaction_N == depth))
    expect_equal(RarefactionCapacity(m, SKIP_BOUNDARY_STRATA = skip), depth)
    plan <- RarefactionPlan(list(S = d), cohort = "cohort", PROGRESS = FALSE,
                            CELL_TYPE_COLUMN = "CellType", SKIP_BOUNDARY_STRATA = skip)
    expect_equal(plan$RAREFACTION_N, depth)
    batch <- metric_call(list(S = d, T = d), SKIP_BOUNDARY_STRATA = skip,
                         SKIP_RAREFIED_RICHNESS = FALSE)
    expect_true(all(batch$Diversity$Rarefaction_N == depth))
    expect_equal(batch$Diversity$Rarefied_Richness,
                 rep(m$Diversity$Rarefied_Richness, 2))
  }
  explicit <- metric_call(d, RAREFACTION_N = 1L)
  expect_equal(explicit$Diversity$Rarefied_Richness[1], 1)
  off <- metric_call(d, RAREFACTION_N = 1L, SKIP_RAREFIED_RICHNESS = TRUE)
  expect_false("Rarefaction_N" %in% names(off$Diversity))
})

test_that("chunked and in-memory runs honor the same options", {
  d <- metric_fixture()
  folder <- tempfile()
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE))
  files <- data.frame(DistanceFile = file.path(folder, "d.rds"),
                      MetricsFile = file.path(folder, "m.rds"),
                      FlatFile = file.path(folder, "f.rds"))
  saveRDS(d, files$DistanceFile)
  run <- function(input, ...) {
    status <- GetSpatialMetricsFiles(input, FLAT_FILE = "FlatFile", OVERWRITE = TRUE,
      CELL_TYPE_COLUMN = "CellType", CELL_TYPES_OF_INTEREST = c("A", "B"),
      DISTANCE_BIN_WIDTH = 10, ...)
    expect_equal(status$Status, "ok")
    readRDS(files$FlatFile)$Feature
  }
  core <- run(files)
  expect_false(any(grepl("Boundary_Inner|Rarefied|Skewness|Kurtosis|Hill_|Distance_CV", core)))
  expect_equal(sum(endsWith(core,".Enrichment")),6L)
  expect_equal(sum(endsWith(core,".Gradient_Odds_Ratio")),2L)
  keys <- run(files, FEATURE_SET = "extended")
  expect_true("Diversity.Nest.Hill_Shannon" %in% keys)
  expect_identical(attr(readRDS(files$MetricsFile), "SynoraParameters")$FeatureSet, "extended")
  files$RAREFACTION_N <- 3L
  keys <- run(files, SKIP_BOUNDARY_STRATA = FALSE, SKIP_SKEWNESS = FALSE,
              SKIP_KURTOSIS = FALSE)
  expect_true(all(c("Diversity.Boundary_Inner.Rarefied_Richness",
                    "DistanceShape.Distance_Skewness", "DistanceShape.Distance_Kurtosis",
                    "AuxiliaryScores.Boundary_Outer.All.BoundaryScore_Skewness") %in% keys))
  expect_true(all(readRDS(files$MetricsFile)$Diversity$Rarefaction_N == 3L))
  expect_false(any(grepl("Rarefied", run(files, SKIP_RAREFIED_RICHNESS = TRUE))))
})
