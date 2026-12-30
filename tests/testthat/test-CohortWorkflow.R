test_that("RarefactionCapacity matches the min-valid-compartment definition", {
  fake <- structure(list(Diversity = tibble::tibble(
    SampleID = "S",
    Compartment = c("Nest", "Boundary", "Outside", "Noise"),
    N_Cells = c(100L, 40L, 90L, 5L),
    N_Classified = c(80L, 40L, 0L, 5L)
  )), class = c("SynoraSpatialMetrics", "list"))
  expect_equal(RarefactionCapacity(fake), 5)
})

test_that("RarefactionCapacity handles batch objects, lists and NA-only", {
  fake_batch <- structure(list(Diversity = tibble::tibble(
    SampleID = c("A", "A", "B", "B"),
    Compartment = c("Nest", "Outside", "Nest", "Outside"),
    N_Cells = c(100L, 50L, 200L, 20L),
    N_Classified = c(80L, 0L, 150L, 20L)
  )), class = c("SynoraSpatialMetrics", "list"))
  cap <- RarefactionCapacity(fake_batch)
  expect_equal(unname(cap), c(100, 20))
  expect_equal(names(cap), c("A", "B"))

  empty <- structure(list(Diversity = tibble::tibble(
    SampleID = "S", Compartment = "Nest",
    N_Cells = 10L, N_Classified = 0L
  )), class = c("SynoraSpatialMetrics", "list"))
  expect_true(is.na(RarefactionCapacity(empty)))
  expect_true(is.na(RarefactionCapacity(
    structure(list(), class = c("SynoraSpatialMetrics", "list"))
  )))

  single <- structure(list(Diversity = tibble::tibble(
    SampleID = "S", Compartment = "Nest",
    N_Cells = 10L, N_Classified = 9L
  )), class = c("SynoraSpatialMetrics", "list"))
  named <- RarefactionCapacity(list(S1 = single))
  expect_equal(unname(named), 10)
  expect_equal(names(named), "S1")
})

test_that("RarefactionCapacity works on annotated distance data frames", {
  df <- data.frame(
    SynoraAnnotation = c("Nest", "Boundary", "Outside", "Noise", "Nest"),
    SynoraBoundaryAnnotation = c(NA, "Boundary_Inner", NA, NA, NA),
    CellType = c("A", "B", "A", "C", "A"),
    stringsAsFactors = FALSE
  )
  expect_equal(RarefactionCapacity(df, CELL_TYPE_COLUMN = "CellType"), 1)
  expect_true(is.na(RarefactionCapacity(df)))

  dir <- tempfile("synora_cap_frame_")
  dir.create(dir)
  path <- file.path(dir, "slide.rds")
  saveRDS(df, path)
  expect_equal(
    unname(RarefactionCapacity(path, CELL_TYPE_COLUMN = "CellType")),
    1
  )
  named <- RarefactionCapacity(
    list(s1 = df), CELL_TYPE_COLUMN = "CellType"
  )
  expect_equal(unname(named), 1)
  expect_equal(names(named), "s1")
})

test_that("CohortRarefactionPlan takes the cohort P10 and ignores non-finite", {
  plan <- CohortRarefactionPlan(
    capacity = c(120, 80, 250, 90, 60, 300),
    cohort = c("A", "A", "A", "B", "B", "B")
  )
  expect_equal(plan$cohort, c("A", "B"))
  expect_equal(plan$n_slides, c(3L, 3L))
  p10_a <- floor(stats::quantile(c(80, 120, 250), 0.10, names = FALSE))
  p10_b <- floor(stats::quantile(c(60, 90, 300), 0.10, names = FALSE))
  expect_equal(plan$capacity_p10, c(p10_a, p10_b))
  expect_equal(plan$RAREFACTION_N, pmax(1L, as.integer(c(p10_a, p10_b))))

  plan2 <- CohortRarefactionPlan(c(10, NA, Inf, 20), c("A", "A", "A", "A"))
  expect_equal(plan2$n_slides, 2L)
  expect_equal(plan2$RAREFACTION_N,
               as.integer(floor(stats::quantile(c(10, 20), 0.10, names = FALSE))))
  expect_equal(CohortRarefactionPlan(numeric(), character())$n_slides, integer())
})

test_that("DistanceBinBreaks builds a symmetric grid", {
  expect_equal(DistanceBinBreaks(50, 500), seq(-500, 500, by = 50))
  expect_error(DistanceBinBreaks(0, 500))
  expect_error(DistanceBinBreaks(50, -1))
})

test_that("RarefactionPlan returns a per-slide dataframe with cohort N", {
  fake_a <- structure(list(Diversity = tibble::tibble(
    SampleID = "A", Compartment = c("Nest", "Outside"),
    N_Cells = c(100L, 50L), N_Classified = c(80L, 50L)
  )), class = c("SynoraSpatialMetrics", "list"))
  fake_b <- structure(list(Diversity = tibble::tibble(
    SampleID = "B", Compartment = c("Nest", "Outside"),
    N_Cells = c(40L, 30L), N_Classified = c(30L, 25L)
  )), class = c("SynoraSpatialMetrics", "list"))
  plan <- RarefactionPlan(
    list(slide1 = fake_a, slide2 = fake_b), cohort = c("C1", "C1")
  )
  expect_equal(plan$sample_id, c("slide1", "slide2"))
  expect_equal(plan$cohort, c("C1", "C1"))
  expect_equal(plan$capacity, c(50, 30))
  expect_equal(plan$n_slides, c(2L, 2L))
  p10 <- floor(stats::quantile(c(30, 50), 0.10, names = FALSE))
  expect_equal(plan$capacity_p10, c(p10, p10))
  expect_equal(plan$RAREFACTION_N, c(p10, p10))
})

test_that("RarefactionPlan reads metrics files and names slides from files", {
  dir <- tempfile("synora_plan_")
  dir.create(dir)
  fake_a <- structure(list(Diversity = tibble::tibble(
    SampleID = "A", Compartment = c("Nest", "Outside"),
    N_Cells = c(100L, 50L), N_Classified = c(80L, 50L)
  )), class = c("SynoraSpatialMetrics", "list"))
  fake_b <- structure(list(Diversity = tibble::tibble(
    SampleID = "B", Compartment = c("Nest", "Outside"),
    N_Cells = c(40L, 30L), N_Classified = c(30L, 25L)
  )), class = c("SynoraSpatialMetrics", "list"))
  p1 <- file.path(dir, "slide_a.rds")
  p2 <- file.path(dir, "slide_b.rds")
  saveRDS(fake_a, p1)
  saveRDS(fake_b, p2)
  plan <- RarefactionPlan(c(p1, p2), cohort = c("C1", "C2"))
  expect_equal(plan$sample_id, c("slide_a", "slide_b"))
  expect_equal(plan$capacity, c(50, 30))
  expect_equal(plan$RAREFACTION_N, c(50L, 30L))
  plan2 <- RarefactionPlan(
    c(p1, p2), cohort = c("C1", "C2"), sample_id = c("X", "Y")
  )
  expect_equal(plan2$sample_id, c("X", "Y"))
})

test_that("RarefactionPlan builds a cohort plan from distance files", {
  dir <- tempfile("synora_plan_df_")
  dir.create(dir)
  make_slide <- function(anno, ct) {
    data.frame(
      SynoraAnnotation = anno,
      SynoraBoundaryAnnotation = NA_character_,
      CellType = ct,
      stringsAsFactors = FALSE
    )
  }
  d1 <- make_slide(
    c("Nest", "Boundary", "Outside", "Noise"),
    c("A", "B", "A", "C")
  )
  d2 <- make_slide(
    c("Nest", "Nest", "Outside", "Outside"),
    c("A", "B", "C", "C")
  )
  p1 <- file.path(dir, "s1.rds")
  p2 <- file.path(dir, "s2.rds")
  saveRDS(d1, p1)
  saveRDS(d2, p2)
  plan <- RarefactionPlan(
    c(p1, p2), cohort = c("C1", "C1"),
    READ_FUN = readRDS, CELL_TYPE_COLUMN = "CellType"
  )
  expect_equal(plan$sample_id, c("s1", "s2"))
  expect_equal(plan$cohort, c("C1", "C1"))
  expect_equal(plan$capacity, c(1, 2))
  p10 <- floor(stats::quantile(c(1, 2), 0.10, names = FALSE))
  expect_equal(plan$RAREFACTION_N, c(p10, p10))

  plan_quiet <- RarefactionPlan(
    c(p1, p2), cohort = c("C1", "C1"),
    READ_FUN = readRDS, CELL_TYPE_COLUMN = "CellType", PROGRESS = FALSE
  )
  plan_loud <- RarefactionPlan(
    c(p1, p2), cohort = c("C1", "C1"),
    READ_FUN = readRDS, CELL_TYPE_COLUMN = "CellType", PROGRESS = TRUE
  )
  expect_identical(plan_quiet, plan_loud)
  expect_error(
    RarefactionPlan(c(p1, p2), cohort = c("C1", "C1"), PROGRESS = NA),
    "PROGRESS"
  )
})

test_that("RarefactionPlan validates inputs", {
  fake <- structure(list(Diversity = tibble::tibble(
    SampleID = "A", Compartment = "Nest",
    N_Cells = 10L, N_Classified = 9L
  )), class = c("SynoraSpatialMetrics", "list"))
  expect_error(RarefactionPlan(fake, cohort = c("A", "B")), "one value per slide")
  expect_error(
    RarefactionPlan(list(fake), cohort = "A", sample_id = c("x", "y")),
    "sample_id"
  )
  expect_error(RarefactionPlan(42, cohort = "A"), "metrics must be")
})

test_that("GetSpatialMetricsFiles writes, skips, chunks, and reports errors", {
  dir <- tempfile("synora_test_")
  dir.create(dir)
  make_slide <- function(id) {
    set.seed(id)
    data.frame(
      SynoraAnnotation = sample(c("Nest", "Outside"), 300, replace = TRUE),
      Distance2Boundary = rnorm(300),
      CellType = sample(c("A", "B", "C"), 300, replace = TRUE),
      stringsAsFactors = FALSE
    )
  }
  manifest <- data.frame(
    DistanceFile = file.path(dir, paste0("d_", 1:3, ".rds")),
    MetricsFile = file.path(dir, paste0("m_", 1:3, ".rds")),
    FlatFile = file.path(dir, paste0("f_", 1:3, ".rds")),
    stringsAsFactors = FALSE
  )
  for (i in 1:3) saveRDS(make_slide(i), manifest$DistanceFile[i])

  status <- GetSpatialMetricsFiles(
    manifest, FLAT_FILE = "FlatFile", CELL_TYPE_COLUMN = "CellType",
    RAREFACTION_N = 50, DISTANCE_BIN_BREAKS = seq(-10, 10, by = 2),
    FLATTEN_ARGS = list(INCLUDE_QC = TRUE)
  )
  expect_true(all(status$Status == "ok"))
  expect_true(all(file.exists(manifest$MetricsFile)))
  expect_true(all(file.exists(manifest$FlatFile)))
  m1 <- readRDS(manifest$MetricsFile[1])
  expect_true(inherits(m1, "SynoraSpatialMetrics"))
  f1 <- readRDS(manifest$FlatFile[1])
  expect_true(all(c("SampleID", "Feature") %in% names(f1)))

  status2 <- GetSpatialMetricsFiles(
    manifest, FLAT_FILE = "FlatFile", CELL_TYPE_COLUMN = "CellType",
    RAREFACTION_N = 50, DISTANCE_BIN_BREAKS = seq(-10, 10, by = 2)
  )
  expect_true(all(status2$Status == "skipped"))

  status3 <- GetSpatialMetricsFiles(
    manifest, CELL_TYPE_COLUMN = "CellType", RAREFACTION_N = 50,
    DISTANCE_BIN_BREAKS = seq(-10, 10, by = 2),
    CHUNK_ID = 1, N_CHUNKS = 3, OVERWRITE = TRUE
  )
  expect_equal(nrow(status3), 1L)

  bad <- manifest[1, , drop = FALSE]
  bad$DistanceFile[1] <- file.path(dir, "missing.rds")
  bad$MetricsFile[1] <- file.path(dir, "m_missing.rds")
  status4 <- GetSpatialMetricsFiles(bad, CELL_TYPE_COLUMN = "CellType",
                                    RAREFACTION_N = 50)
  expect_equal(status4$Status, "error")
  expect_true(nzchar(status4$Message))

  # Per-row settings: RAREFACTION_N column overrides the ... value.
  manifest_n <- manifest[1:2, , drop = FALSE]
  manifest_n$RAREFACTION_N <- c(80L, 120L)
  manifest_n$MetricsFile <- file.path(dir, c("mn_1.rds", "mn_2.rds"))
  status5 <- GetSpatialMetricsFiles(
    manifest_n, CELL_TYPE_COLUMN = "CellType",
    DISTANCE_BIN_BREAKS = seq(-10, 10, by = 2), RAREFACTION_N = 999
  )
  expect_true(all(status5$Status == "ok"))
  expect_true(all(readRDS(manifest_n$MetricsFile[1])$Diversity$Rarefaction_N == 80L))
  expect_true(all(readRDS(manifest_n$MetricsFile[2])$Diversity$Rarefaction_N == 120L))
})
