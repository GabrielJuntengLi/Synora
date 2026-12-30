test_that("SynoraFormats reports the format registry", {
  fmts <- SynoraFormats()
  expect_equal(fmts$Format, c("rds", "qs", "qs2"))
  expect_equal(fmts$Extension, c(".rds", ".qs", ".qs2"))
  expect_true(fmts$Installed[1])
})

test_that(".synora_format resolves built-in and custom formats", {
  rds <- Synora:::.synora_format("rds")
  expect_equal(rds$ext, ".rds")
  expect_error(Synora:::.synora_format("parquet"), "Unknown FORMAT")
  expect_error(Synora:::.synora_format(1), "FORMAT must be")
  custom <- Synora:::.synora_format(
    list(read = readRDS, write = saveRDS, ext = ".dat")
  )
  expect_equal(custom$ext, ".dat")
  expect_error(
    Synora:::.synora_format(list(read = readRDS)),
    "read .* write .* ext"
  )
  if (requireNamespace("qs", quietly = TRUE)) {
    qs_fmt <- Synora:::.synora_format("qs")
    expect_equal(qs_fmt$ext, ".qs")
  }
})

test_that("missing format packages fail fast with instructions", {
  expect_error(
    Synora:::.synora_ensure_format_pkg("definitely_not_a_package_xyz"),
    "not installed"
  )
})

test_that("ChunkSlides writes, skips, chunks, overrides and reports errors", {
  dir <- tempfile("synora_engine_")
  dir.create(dir)
  slides <- list(a = 1:5, b = 6:10, c = 11:15)
  for (nm in names(slides)) {
    saveRDS(slides[[nm]], file.path(dir, paste0(nm, ".rds")))
  }
  manifest <- data.frame(
    InFile = file.path(dir, paste0(names(slides), ".rds")),
    OutFile = file.path(dir, paste0(names(slides), "_out.rds")),
    Factor = c(2, 3, 4),
    stringsAsFactors = FALSE
  )
  manifest$Breaks <- list(c(1, 2), c(3, 4), c(5, 6))

  st <- ChunkSlides(
    manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
    FUN = function(x, Factor = 1, Breaks = NULL) {
      stopifnot(is.numeric(Breaks), length(Breaks) == 2)
      x * Factor
    },
    SETTINGS_COLUMNS = c("Factor", "Breaks")
  )
  expect_true(all(st$Status == "ok"))
  expect_equal(readRDS(manifest$OutFile[1]), c(2, 4, 6, 8, 10))
  expect_equal(readRDS(manifest$OutFile[3]), c(44, 48, 52, 56, 60))

  st2 <- ChunkSlides(
    manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
    FUN = function(x) x
  )
  expect_true(all(st2$Status == "skipped"))

  st3 <- ChunkSlides(
    manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
    FUN = function(x) x, CHUNK_ID = 2, N_CHUNKS = 2, OVERWRITE = TRUE
  )
  expect_equal(nrow(st3), 1L)
  expect_equal(readRDS(manifest$OutFile[3]), 11:15)

  bad <- manifest[1, , drop = FALSE]
  bad$InFile[1] <- file.path(dir, "missing.rds")
  bad$OutFile[1] <- file.path(dir, "out_missing.rds")
  st4 <- ChunkSlides(
    bad, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
    FUN = function(x) x
  )
  expect_equal(st4$Status, "error")
  expect_true(nzchar(st4$Message))

  expect_error(
    ChunkSlides(manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "MissingCol",
                FUN = function(x) x),
    "OUTPUT_FILE"
  )
})

test_that("chunk assignment is contiguous and balanced", {
  expect_equal(
    Synora:::.assign_chunk_ids(10, 3),
    c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 3L, 3L, 3L)
  )
  expect_equal(Synora:::.assign_chunk_ids(3, 5), 1:3)
  expect_equal(Synora:::.assign_chunk_ids(2, 2), 1:2)
  expect_equal(Synora:::.assign_chunk_ids(1, 1), 1L)
})

test_that("ChunkSlides PLAN returns the job assignment without writing", {
  dir <- tempfile("synora_plan_")
  dir.create(dir)
  for (nm in c("a", "b", "c")) {
    saveRDS(1:3, file.path(dir, paste0(nm, ".rds")))
  }
  manifest <- data.frame(
    InFile = file.path(dir, paste0(c("a", "b", "c"), ".rds")),
    OutFile = file.path(dir, paste0(c("a", "b", "c"), "_out.rds")),
    stringsAsFactors = FALSE
  )
  plan <- ChunkSlides(
    manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
    FUN = function(x) x, N_JOBS = 2, PLAN = TRUE
  )
  expect_equal(plan$Job_ID, c(1L, 1L, 2L))
  expect_false(any(file.exists(manifest$OutFile)))
  expect_error(
    ChunkSlides(manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
                FUN = function(x) x, PLAN = TRUE),
    "N_JOBS"
  )
  expect_error(
    ChunkSlides(manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
                FUN = function(x) x, N_JOBS = 2, CHUNK_ID = 3),
    "exceeds"
  )
})

test_that("ChunkSlides writes multiple outputs from a named list", {
  dir <- tempfile("synora_multi_")
  dir.create(dir)
  saveRDS(1:4, file.path(dir, "in.rds"))
  manifest <- data.frame(
    InFile = file.path(dir, "in.rds"),
    OutA = file.path(dir, "a.rds"),
    OutB = file.path(dir, "b.rds")
  )
  st <- ChunkSlides(
    manifest, INPUT_FILE = "InFile", OUTPUT_FILE = c("OutA", "OutB"),
    FUN = function(x) list(OutA = x + 1, OutB = x * 2)
  )
  expect_equal(st$Status, "ok")
  expect_equal(readRDS(manifest$OutA), 2:5)
  expect_equal(readRDS(manifest$OutB), c(2, 4, 6, 8))
})

test_that("ChunkSlides DISPATCH = jobs runs chunks in parallel and waits", {
  skip_on_os("windows")
  dir <- tempfile("synora_jobs_")
  dir.create(dir)
  for (nm in c("a", "b", "c")) {
    saveRDS(1:5, file.path(dir, paste0(nm, ".rds")))
  }
  manifest <- data.frame(
    InFile = file.path(dir, paste0(c("a", "b", "c"), ".rds")),
    OutFile = file.path(dir, paste0(c("a", "b", "c"), "_out.rds")),
    stringsAsFactors = FALSE
  )
  st <- ChunkSlides(
    manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
    FUN = function(x) x * 2, N_JOBS = 2, DISPATCH = "jobs"
  )
  expect_true(all(st$Status == "ok"))
  expect_equal(nrow(st), 3L)
  expect_equal(readRDS(manifest$OutFile[2]), c(2, 4, 6, 8, 10))

  bad <- manifest[1, , drop = FALSE]
  bad$InFile[1] <- file.path(dir, "missing.rds")
  bad$OutFile[1] <- file.path(dir, "missing_out.rds")
  st2 <- ChunkSlides(
    bad, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
    FUN = function(x) x, N_JOBS = 1, DISPATCH = "jobs"
  )
  expect_equal(st2$Status, "error")

  expect_error(
    ChunkSlides(manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
                FUN = function(x) x, DISPATCH = "jobs"),
    "requires N_JOBS"
  )
  expect_error(
    ChunkSlides(manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
                FUN = function(x) x, N_JOBS = 2, CHUNK_ID = 1,
                DISPATCH = "jobs"),
    "CHUNK_ID"
  )
})

test_that("DISPATCH = jobs respects options(Synora.max_jobs)", {
  skip_on_os("windows")
  dir <- tempfile("synora_maxjobs_")
  dir.create(dir)
  for (nm in c("a", "b", "c")) {
    saveRDS(1:3, file.path(dir, paste0(nm, ".rds")))
  }
  manifest <- data.frame(
    InFile = file.path(dir, paste0(c("a", "b", "c"), ".rds")),
    OutFile = file.path(dir, paste0(c("a", "b", "c"), "_out.rds")),
    stringsAsFactors = FALSE
  )
  old <- options(Synora.max_jobs = 2)
  on.exit(options(old), add = TRUE)
  expect_error(
    ChunkSlides(manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
                FUN = function(x) x, N_JOBS = 3, DISPATCH = "jobs"),
    "Synora.max_jobs"
  )
  st <- ChunkSlides(manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
                    FUN = function(x) x, N_JOBS = 2, DISPATCH = "jobs")
  expect_true(all(st$Status == "ok"))
})

test_that("GetSpatialMetrics CHUNK = TRUE with DISPATCH = jobs writes all outputs", {
  skip_on_os("windows")
  dir <- tempfile("synora_csm_jobs_")
  dir.create(dir)
  out_dir <- file.path(dir, "out")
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
    DistanceFile = file.path(dir, paste0("d_", 1:2, ".rds")),
    SampleID = c("S1", "S2"),
    stringsAsFactors = FALSE
  )
  for (i in 1:2) saveRDS(make_slide(i), manifest$DistanceFile[i])

  st <- GetSpatialMetrics(
    manifest, CHUNK = TRUE, CELL_TYPE_COLUMN = "CellType", RAREFACTION_N = 50,
    DISTANCE_BIN_BREAKS = seq(-10, 10, by = 2),
    OUT_DIR = out_dir, N_JOBS = 2, DISPATCH = "jobs"
  )
  expect_true(all(st$Status == "ok"))
  expect_true(file.exists(file.path(out_dir, "metrics_S1.rds")))
  expect_true(file.exists(file.path(out_dir, "metrics_S2.rds")))
})

test_that("GetSpatialMetrics CHUNK = TRUE writes per-slide files with OUT_DIR naming", {
  dir <- tempfile("synora_csm_")
  dir.create(dir)
  out_dir <- file.path(dir, "out")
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
    DistanceFile = file.path(dir, paste0("d_", 1:2, ".rds")),
    SampleID = c("S1", "S2"),
    stringsAsFactors = FALSE
  )
  for (i in 1:2) saveRDS(make_slide(i), manifest$DistanceFile[i])

  st <- GetSpatialMetrics(
    manifest, CHUNK = TRUE, CELL_TYPE_COLUMN = "CellType", RAREFACTION_N = 50,
    DISTANCE_BIN_BREAKS = seq(-10, 10, by = 2),
    OUT_DIR = out_dir, FLAT = TRUE
  )
  expect_true(all(st$Status == "ok"))
  m1_path <- file.path(out_dir, "metrics_S1.rds")
  f1_path <- file.path(out_dir, "metrics_S1_flat.rds")
  expect_true(file.exists(m1_path))
  expect_true(file.exists(f1_path))
  m1 <- readRDS(m1_path)
  expect_true(inherits(m1, "SynoraSpatialMetrics"))
  expect_true(all(m1$Diversity$SampleID == "S1"))
  f1 <- readRDS(f1_path)
  expect_true(all(c("SampleID", "Feature") %in% names(f1)))
})

test_that("GetSpatialMetrics CHUNK = TRUE supports qs format when installed", {
  skip_if_not_installed("qs")
  dir <- tempfile("synora_csm_qs_")
  dir.create(dir)
  out_dir <- file.path(dir, "out")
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
    DistanceFile = file.path(dir, "d_1.rds"),
    SampleID = "S1",
    stringsAsFactors = FALSE
  )
  saveRDS(make_slide(1), manifest$DistanceFile[1])
  st <- GetSpatialMetrics(
    manifest, CHUNK = TRUE, CELL_TYPE_COLUMN = "CellType", RAREFACTION_N = 50,
    DISTANCE_BIN_BREAKS = seq(-10, 10, by = 2),
    OUT_DIR = out_dir, FORMAT = "qs", INPUT_FORMAT = "rds"
  )
  expect_equal(st$Status, "ok")
  expect_true(file.exists(file.path(out_dir, "metrics_S1.qs")))
  m1 <- qs::qread(file.path(out_dir, "metrics_S1.qs"))
  expect_true(inherits(m1, "SynoraSpatialMetrics"))
})

test_that("GetSpatialMetrics CHUNK = TRUE supports qs2 format when installed", {
  skip_if_not_installed("qs2")
  dir <- tempfile("synora_csm_qs2_")
  dir.create(dir)
  out_dir <- file.path(dir, "out")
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
    DistanceFile = file.path(dir, "d_1.rds"),
    SampleID = "S1",
    stringsAsFactors = FALSE
  )
  saveRDS(make_slide(1), manifest$DistanceFile[1])
  st <- GetSpatialMetrics(
    manifest, CHUNK = TRUE, CELL_TYPE_COLUMN = "CellType", RAREFACTION_N = 50,
    DISTANCE_BIN_BREAKS = seq(-10, 10, by = 2),
    OUT_DIR = out_dir, FORMAT = "qs2", INPUT_FORMAT = "rds"
  )
  expect_equal(st$Status, "ok")
  expect_true(file.exists(file.path(out_dir, "metrics_S1.qs2")))
  m1 <- qs2::qs_read(file.path(out_dir, "metrics_S1.qs2"))
  expect_true(inherits(m1, "SynoraSpatialMetrics"))
})

test_that("GetBoundary and GetDist2Boundary CHUNK = TRUE chain per-slide files", {
  utils::data("DummyData", package = "Synora", envir = environment())
  dir <- tempfile("synora_cgb_")
  dir.create(dir)
  out_boundary <- file.path(dir, "boundary")

  boundary <- GetBoundary(
    INPUT = DummyData[[1]],
    CELL_ID_COLUMN = "Cell_ID", X_POSITION = "X", Y_POSITION = "Y",
    INPUT_COLUMN = "CT", RADIUS = 20, VERBOSE = FALSE
  )
  manifest_b <- data.frame(
    CellFile = file.path(dir, "slide1.rds"),
    SampleID = "S1",
    stringsAsFactors = FALSE
  )
  saveRDS(boundary, manifest_b$CellFile[1])
  st_b <- GetBoundary(
    manifest_b, CHUNK = TRUE, CELL_ID_COLUMN = "Cell_ID", X_POSITION = "X",
    Y_POSITION = "Y", INPUT_COLUMN = "CT", RADIUS = 20,
    OUT_DIR = out_boundary, VERBOSE = FALSE
  )
  expect_equal(st_b$Status, "ok")
  boundary_out <- readRDS(file.path(out_boundary, "boundary_S1.rds"))
  expect_true(all(
    c("SynoraAnnotation", "SynoraBoundaryAnnotation") %in% names(boundary_out)
  ))

  manifest_d <- data.frame(
    CellFile = file.path(out_boundary, "boundary_S1.rds"),
    SampleID = "S1",
    stringsAsFactors = FALSE
  )
  out_dist <- file.path(dir, "dist")
  st_d <- GetDist2Boundary(
    manifest_d, CHUNK = TRUE, OUT_DIR = out_dist
  )
  expect_equal(st_d$Status, "ok")
  dist_out <- readRDS(file.path(out_dist, "dist2boundary_S1.rds"))
  expect_true("Distance2Boundary" %in% names(dist_out))
})
