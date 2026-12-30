# cohort-workflow.R ----
# Cohort-level helpers that make file-based, chunked workflows short and
# reproducible: per-slide rarefaction capacity, the cohort rarefaction plan,
# a fixed distance-bin grid, and a resumable per-slide GetSpatialMetrics
# runner. Parallelism (job::job, future, ...) stays with the caller; these
# functions are the pure plan + execute core.


#' @title Rarefaction capacity of a slide
#' @description Minimum valid diversity-compartment size for a slide, using
#'   the same definition as the cohort rarefaction planning: the smallest
#'   \code{N_Cells} among \code{$Diversity} compartments that have at least
#'   one classified cell. This is the per-slide capacity whose cohort
#'   quantile becomes \code{RAREFACTION_N}. Besides metrics objects, the
#'   capacity can be computed directly from an annotated distance data frame
#'   (or file paths to them), which is what per-slide rarefaction audits need
#'   before the full metrics run.
#'
#' @param metrics A \code{SynoraSpatialMetrics} object returned by
#'   \code{GetSpatialMetrics()}, a named list of such objects, an annotated
#'   distance data frame (e.g. \code{GetDist2Boundary()} output), a named
#'   list of such data frames, or a character vector of file paths to them
#'   (read with \code{READ_FUN}). A bound multi-sample object returns one
#'   value per sample.
#' @param ANNO_COLUMN Column with compartment annotations
#'   (\code{"Nest"}/\code{"Boundary"}/\code{"Outside"}/\code{"Noise"}).
#' @param BOUNDARY_ANNO_COLUMN Column with stratified boundary annotations
#'   (\code{"Boundary_Inner"}/\code{"Boundary_Outer"}).
#' @param SKIP_BOUNDARY_STRATA Exclude inner and outer boundary strata from
#'   capacity calculations by default. Use the same setting as in
#'   \code{GetSpatialMetrics()}. A metrics object only contains the
#'   compartments computed when it was created.
#' @param CELL_TYPE_COLUMN Optional column with cell types; required to
#'   classify cells (defaults to \code{NULL}, which makes the capacity
#'   \code{NA}).
#' @param CELL_TYPES_OF_INTEREST Optional character vector of cell types
#'   considered classified; defaults to all detected types.
#' @param READ_FUN Function used to read path input; called as
#'   \code{READ_FUN(path)}. Default \code{readRDS}; pass
#'   \code{qs::qread} for qs files.
#'
#' @return A single numeric capacity, a named vector for a list input, or
#'   \code{NA} when no valid diversity compartment exists.
#'
#' @examples
#' fake <- structure(list(Diversity = tibble::tibble(
#'   SampleID = "S", Compartment = c("Nest", "Outside"),
#'   N_Cells = c(100L, 50L), N_Classified = c(80L, 0L)
#' )), class = c("SynoraSpatialMetrics", "list"))
#' RarefactionCapacity(fake)
#'
#' @export
RarefactionCapacity <- function(metrics,
                                ANNO_COLUMN = "SynoraAnnotation",
                                BOUNDARY_ANNO_COLUMN = "SynoraBoundaryAnnotation",
                                CELL_TYPE_COLUMN = NULL,
                                CELL_TYPES_OF_INTEREST = NULL,
                                READ_FUN = readRDS,
                                SKIP_BOUNDARY_STRATA = TRUE) {
  if (!is.logical(SKIP_BOUNDARY_STRATA) || length(SKIP_BOUNDARY_STRATA) != 1 ||
      is.na(SKIP_BOUNDARY_STRATA)) stop("SKIP_BOUNDARY_STRATA must be TRUE or FALSE.")
  if (is.character(metrics)) {
    if (!is.function(READ_FUN)) stop("READ_FUN must be a function.")
    return(vapply(metrics, function(path) {
      RarefactionCapacity(
        READ_FUN(path),
        SKIP_BOUNDARY_STRATA = SKIP_BOUNDARY_STRATA,
        ANNO_COLUMN = ANNO_COLUMN,
        BOUNDARY_ANNO_COLUMN = BOUNDARY_ANNO_COLUMN,
        CELL_TYPE_COLUMN = CELL_TYPE_COLUMN,
        CELL_TYPES_OF_INTEREST = CELL_TYPES_OF_INTEREST
      )
    }, numeric(1)))
  }
  if (is.list(metrics) && !is.data.frame(metrics) &&
      !inherits(metrics, "SynoraSpatialMetrics")) {
    if (length(metrics) == 0) return(numeric())
    all_metrics <- all(vapply(metrics, inherits, logical(1), "SynoraSpatialMetrics"))
    all_frames <- all(vapply(metrics, is.data.frame, logical(1)))
    if (all_metrics || all_frames) {
      return(vapply(metrics, function(m) {
        RarefactionCapacity(
          m,
          SKIP_BOUNDARY_STRATA = SKIP_BOUNDARY_STRATA,
          ANNO_COLUMN = ANNO_COLUMN,
          BOUNDARY_ANNO_COLUMN = BOUNDARY_ANNO_COLUMN,
          CELL_TYPE_COLUMN = CELL_TYPE_COLUMN,
          CELL_TYPES_OF_INTEREST = CELL_TYPES_OF_INTEREST
        )
      }, numeric(1)))
    }
    stop("metrics must be a SynoraSpatialMetrics object, a data frame, a ",
         "named list of either, or character file paths to them.")
  }
  if (is.data.frame(metrics)) {
    return(.getDiversityCapacity(
      INPUT = metrics,
      SKIP_BOUNDARY_STRATA = SKIP_BOUNDARY_STRATA,
      ANNO_COLUMN = ANNO_COLUMN,
      BOUNDARY_ANNO_COLUMN = BOUNDARY_ANNO_COLUMN,
      CELL_TYPE_COLUMN = CELL_TYPE_COLUMN,
      CELL_TYPES_OF_INTEREST = CELL_TYPES_OF_INTEREST
    ))
  }
  if (!inherits(metrics, "SynoraSpatialMetrics")) {
    stop("metrics must be a SynoraSpatialMetrics object, a data frame, a ",
         "named list of either, or character file paths to them.")
  }
  diversity <- metrics$Diversity
  if (is.null(diversity) || !is.data.frame(diversity) || nrow(diversity) == 0) {
    return(NA_real_)
  }
  if (SKIP_BOUNDARY_STRATA) {
    strata <- diversity$Compartment %in% c("Boundary_Inner", "Boundary_Outer")
    diversity$N_Classified[strata] <- 0L
  }
  samples <- unique(diversity$SampleID)
  if (length(samples) > 1) {
    return(vapply(samples, function(s) {
      dd <- diversity[diversity$SampleID == s, , drop = FALSE]
      keep <- !is.na(dd$N_Classified) & dd$N_Classified > 0
      if (!any(keep)) NA_real_ else as.numeric(min(dd$N_Cells[keep]))
    }, numeric(1)))
  }
  keep <- !is.na(diversity$N_Classified) & diversity$N_Classified > 0
  if (!any(keep)) NA_real_ else as.numeric(min(diversity$N_Cells[keep]))
}


#' @title Cohort rarefaction plan
#' @description Per-cohort rarefaction depth from per-slide capacities: the
#'   floor of the \code{probs} quantile (default P10) of valid slide
#'   capacities, matching the cohort-level depth used by
#'   \code{GetSpatialMetrics(SKIP_RAREFIED_RICHNESS = FALSE)} in batch mode.
#'   Use this when the cohort is
#'   processed in parallel per-slide jobs and the same
#'   \code{RAREFACTION_N} must be passed to every job.
#'
#' @param capacity Numeric vector of per-slide capacities (see
#'   \code{RarefactionCapacity()}). Non-finite values are ignored.
#' @param cohort Character or factor vector of the same length identifying
#'   each slide's cohort.
#' @param probs Quantile probability in \code{(0, 1]}; default \code{0.10}.
#'
#' @return A tibble with one row per cohort: \code{cohort}, \code{n_slides},
#'   \code{capacity_min}, \code{capacity_p10}, and \code{RAREFACTION_N}.
#'
#' @examples
#' CohortRarefactionPlan(
#'   capacity = c(120, 80, 250, 90, 60, 300),
#'   cohort = c("A", "A", "A", "B", "B", "B")
#' )
#'
#' @export
CohortRarefactionPlan <- function(capacity, cohort, probs = 0.10) {
  if (length(capacity) != length(cohort)) {
    stop("capacity and cohort must have the same length.")
  }
  if (!is.numeric(probs) || length(probs) != 1 || is.na(probs) ||
      probs <= 0 || probs > 1) {
    stop("probs must be a single value in (0, 1].")
  }
  plan <- tibble::tibble(
    cohort = as.character(cohort),
    capacity = as.numeric(capacity)
  )
  plan <- plan[is.finite(plan$capacity), , drop = FALSE]
  if (nrow(plan) == 0) {
    return(tibble::tibble(
      cohort = character(), n_slides = integer(),
      capacity_min = numeric(), capacity_p10 = numeric(),
      RAREFACTION_N = integer()
    ))
  }
  plan %>%
    dplyr::group_by(cohort) %>%
    dplyr::summarise(
      n_slides = dplyr::n(),
      capacity_min = min(capacity),
      capacity_p10 = floor(stats::quantile(capacity, probs = probs, names = FALSE)),
      RAREFACTION_N = pmax(1L, as.integer(capacity_p10)),
      .groups = "drop"
    )
}


#' @title Per-slide rarefaction plan data frame
#' @description One row per slide with its rarefaction capacity and the
#'   cohort \code{RAREFACTION_N} assigned to it, ready to join onto a job
#'   manifest. This is the isolated dataframe step between metrics output
#'   and chunked feature jobs: join the result by slide id and
#'   \code{GetSpatialMetricsFiles()} or \code{ChunkSlides()} will apply the
#'   per-slide \code{RAREFACTION_N} automatically.
#'
#' @param metrics A \code{SynoraSpatialMetrics} object, a named list of such
#'   objects, an annotated distance data frame, a named list of such data
#'   frames, or a character vector of file paths to either (read with
#'   \code{READ_FUN}). When file paths or data frames are supplied,
#'   \code{ANNO_COLUMN}, \code{BOUNDARY_ANNO_COLUMN},
#'   \code{CELL_TYPE_COLUMN} and \code{CELL_TYPES_OF_INTEREST} are forwarded
#'   to \code{RarefactionCapacity()}.
#' @param cohort Character vector of the same length as the number of slides
#'   giving each slide's cohort.
#' @param sample_id Optional slide identifiers, one per slide. Defaults to
#'   the list names (or file names, for path input).
#' @param probs Quantile probability in \code{(0, 1]}; default \code{0.10}.
#' @param READ_FUN Function used to read path input; called as
#'   \code{READ_FUN(path)}. Default \code{readRDS}; pass
#'   \code{qs::qread} for qs files.
#' @param ANNO_COLUMN Compartment column for data frames and file inputs.
#' @param CELL_TYPE_COLUMN Cell-type column passed to [RarefactionCapacity()].
#' @param CELL_TYPES_OF_INTEREST Group definitions passed to [RarefactionCapacity()].
#' @param BOUNDARY_ANNO_COLUMN Column with stratified boundary annotations.
#' @param SKIP_BOUNDARY_STRATA Exclude inner and outer boundary strata by
#'   default. Match the setting in \code{GetSpatialMetrics()}.
#' @param PROGRESS Logical; print a per-slide progress bar while capacities
#'   are computed from files or a list. Default \code{TRUE}.
#'
#' @return A tibble with one row per slide and columns \code{sample_id},
#'   \code{cohort}, \code{capacity}, \code{n_slides}, \code{capacity_min},
#'   \code{capacity_p10}, and \code{RAREFACTION_N}.
#'
#' @examples
#' fake_a <- structure(list(Diversity = tibble::tibble(
#'   SampleID = "A", Compartment = c("Nest", "Outside"),
#'   N_Cells = c(100L, 50L), N_Classified = c(80L, 50L)
#' )), class = c("SynoraSpatialMetrics", "list"))
#' fake_b <- structure(list(Diversity = tibble::tibble(
#'   SampleID = "B", Compartment = c("Nest", "Outside"),
#'   N_Cells = c(40L, 30L), N_Classified = c(30L, 25L)
#' )), class = c("SynoraSpatialMetrics", "list"))
#' RarefactionPlan(
#'   list(slide1 = fake_a, slide2 = fake_b),
#'   cohort = c("C1", "C1")
#' )
#'
#' @export
RarefactionPlan <- function(metrics, cohort, sample_id = NULL,
                            probs = 0.10, READ_FUN = readRDS,
                            ANNO_COLUMN = "SynoraAnnotation",
                            BOUNDARY_ANNO_COLUMN = "SynoraBoundaryAnnotation",
                            CELL_TYPE_COLUMN = NULL,
                            CELL_TYPES_OF_INTEREST = NULL,
                            PROGRESS = TRUE,
                            SKIP_BOUNDARY_STRATA = TRUE) {
  if (!is.logical(PROGRESS) || length(PROGRESS) != 1 || is.na(PROGRESS)) {
    stop("PROGRESS must be TRUE or FALSE.")
  }
  capacity_args <- list(
    SKIP_BOUNDARY_STRATA = SKIP_BOUNDARY_STRATA,
    ANNO_COLUMN = ANNO_COLUMN,
    BOUNDARY_ANNO_COLUMN = BOUNDARY_ANNO_COLUMN,
    CELL_TYPE_COLUMN = CELL_TYPE_COLUMN,
    CELL_TYPES_OF_INTEREST = CELL_TYPES_OF_INTEREST
  )
  progress_label <- if (PROGRESS) "[Synora] Rarefaction plan" else FALSE
  if (inherits(metrics, "SynoraSpatialMetrics")) {
    caps <- RarefactionCapacity(metrics, SKIP_BOUNDARY_STRATA = SKIP_BOUNDARY_STRATA)
    ids <- if (is.null(sample_id)) {
      if (is.null(names(caps))) as.character(seq_along(caps)) else names(caps)
    } else {
      as.character(sample_id)
    }
  } else if (is.character(metrics)) {
    if (!is.function(READ_FUN)) stop("READ_FUN must be a function.")
    caps <- purrr::map_dbl(
      metrics,
      function(path) {
        do.call(RarefactionCapacity, c(list(READ_FUN(path)), capacity_args))
      },
      .progress = progress_label
    )
    ids <- if (is.null(sample_id)) {
      tools::file_path_sans_ext(basename(metrics))
    } else {
      as.character(sample_id)
    }
  } else if (is.list(metrics)) {
    caps <- purrr::map_dbl(
      metrics,
      function(m) {
        do.call(RarefactionCapacity, c(list(m), capacity_args))
      },
      .progress = progress_label
    )
    ids <- if (is.null(sample_id)) names(caps) else as.character(sample_id)
    if (is.null(ids) || anyNA(ids)) ids <- as.character(seq_along(caps))
  } else {
    stop("metrics must be a SynoraSpatialMetrics object, a data frame, a ",
         "list of either, or character file paths to them.")
  }
  if (length(ids) != length(caps)) {
    stop("sample_id must have one value per slide.")
  }
  if (length(cohort) != length(caps)) {
    stop("cohort must have one value per slide.")
  }
  slides <- tibble::tibble(
    sample_id = ids,
    cohort = as.character(cohort),
    capacity = as.numeric(caps)
  )
  plan <- CohortRarefactionPlan(slides$capacity, slides$cohort, probs = probs)
  dplyr::left_join(slides, plan, by = "cohort")
}


#' @title Fixed symmetric distance-bin grid
#' @description A symmetric break vector \code{seq(-upper, upper, by =
#'   width)} for \code{GetSpatialMetrics(DISTANCE_BIN_BREAKS = ...)}.
#'   Passing the same explicit breaks to every per-slide job keeps bin edges
#'   identical across chunks; \code{DISTANCE_BIN_WIDTH} alone does not,
#'   because auto-derived edges depend on each call's maximum distance.
#'
#' @param width Positive bin width in distance units.
#' @param upper Positive upper bound; the grid spans \code{[-upper, upper]}.
#'
#' @return A numeric break vector.
#'
#' @examples
#' DistanceBinBreaks(width = 50, upper = 500)
#'
#' @export
DistanceBinBreaks <- function(width, upper) {
  if (!is.numeric(width) || length(width) != 1 || !is.finite(width) || width <= 0) {
    stop("width must be one positive finite number.")
  }
  if (!is.numeric(upper) || length(upper) != 1 || !is.finite(upper) || upper <= 0) {
    stop("upper must be one positive finite number.")
  }
  seq(-upper, upper, by = width)
}


#' @title Run GetSpatialMetrics over a per-slide file manifest
#' @description Resumable per-slide execution for file-based chunked
#'   workflows: for every manifest row, read the slide's distance table,
#'   run \code{GetSpatialMetrics()} with the supplied shared settings, and
#'   write the metrics (and optionally the flattened table) to per-slide
#'   files. Rows whose outputs already exist are skipped, and writes are
#'   atomic (temp file + rename) so a killed job never leaves a trusted
#'   partial output. Parallelism is left to the caller: split the manifest
#'   with \code{CHUNK_ID}/\code{N_CHUNKS} and dispatch each chunk to a
#'   separate job.
#'
#' @param manifest A data frame with one row per slide and character columns
#'   giving the input and output file paths.
#' @param DISTANCE_FILE Name of the column with the per-slide distance-table
#'   file path (single-sample input for \code{GetSpatialMetrics()}). Default
#'   \code{"DistanceFile"}.
#' @param METRICS_FILE Name of the column with the output path for the
#'   \code{SynoraSpatialMetrics} object. Default \code{"MetricsFile"}.
#' @param FLAT_FILE Optional name of the column with the output path for
#'   \code{FlattenSpatialMetrics()} output. When supplied, both files must
#'   exist for a row to be considered done.
#' @param READ_FUN Function to read an input file; called as
#'   \code{READ_FUN(path)}. Default \code{readRDS}.
#' @param WRITE_FUN Function to write an output object; called as
#'   \code{WRITE_FUN(object, path)}. Default \code{saveRDS}. Pass
#'   \code{qs::qread}/\code{qs::qsave} for qs files.
#' @param FLATTEN_ARGS Named list of extra arguments for
#'   \code{FlattenSpatialMetrics()} (e.g. \code{list(INCLUDE_QC = TRUE)}).
#' @param CHUNK_ID Optional positive integer selecting one chunk (1-based).
#'   Rows are assigned to contiguous chunks.
#' @param N_CHUNKS Optional positive integer; the total number of chunks
#'   (equivalent to \code{N_JOBS}).
#' @param N_JOBS Optional positive integer; the number of parallel jobs the
#'   manifest is split into (contiguous chunks).
#' @param PLAN Logical; when \code{TRUE}, return the plan (manifest plus
#'   \code{Job_ID}) without running anything.
#' @param DISPATCH Execution mode: \code{"sequential"} (default) or
#'   \code{"jobs"} (spawn one background R process per chunk and wait for
#'   all of them; requires \code{N_JOBS}).
#' @param OVERWRITE Logical; recompute rows even when outputs exist. Default
#'   \code{FALSE}.
#' @param ... Additional arguments passed unchanged to
#'   \code{GetSpatialMetrics()} on every slide, e.g. \code{CELL_TYPE_COLUMN},
#'   \code{INPUT_LABEL_COLUMN}, \code{CELL_TYPES_OF_INTEREST},
#'   \code{RAREFACTION_N}, \code{DISTANCE_BIN_BREAKS}.
#'   If the manifest contains columns named \code{RAREFACTION_N} or
#'   \code{DISTANCE_BIN_BREAKS} (for example from
#'   \code{CohortRarefactionPlan()}), the per-row column value overrides the
#'   value supplied through \code{...}.
#'
#' @return A tibble with one row per processed manifest row and columns
#'   \code{Status} (\code{"ok"}, \code{"skipped"}, or \code{"error"}) and
#'   \code{Message}.
#'
#' @examples
#' dir <- tempfile("synora_chunk_")
#' dir.create(dir)
#' make_slide <- function(id) {
#'   data.frame(
#'     SynoraAnnotation = sample(c("Nest", "Outside"), 200, replace = TRUE),
#'     Distance2Boundary = rnorm(200),
#'     CellType = sample(c("A", "B", "C"), 200, replace = TRUE)
#'   )
#' }
#' manifest <- data.frame(
#'   DistanceFile = file.path(dir, paste0("distance_", 1:2, ".rds")),
#'   MetricsFile  = file.path(dir, paste0("metrics_", 1:2, ".rds")),
#'   stringsAsFactors = FALSE
#' )
#' for (i in seq_len(nrow(manifest))) {
#'   saveRDS(make_slide(i), manifest$DistanceFile[i])
#' }
#' GetSpatialMetricsFiles(
#'   manifest, CELL_TYPE_COLUMN = "CellType",
#'   RAREFACTION_N = 50, DISTANCE_BIN_BREAKS = seq(-10, 10, by = 2)
#' )
#'
#' @export
GetSpatialMetricsFiles <- function(manifest,
                                   DISTANCE_FILE = "DistanceFile",
                                   METRICS_FILE = "MetricsFile",
                                   FLAT_FILE = NULL,
                                   READ_FUN = readRDS,
                                   WRITE_FUN = saveRDS,
                                   FLATTEN_ARGS = list(),
                                   CHUNK_ID = NULL,
                                   N_CHUNKS = NULL,
                                   N_JOBS = NULL,
                                   PLAN = FALSE,
                                   DISPATCH = c("sequential", "jobs"),
                                   OVERWRITE = FALSE,
                                   ...) {
  GetSpatialMetrics(
    manifest,
    CHUNK = TRUE,
    INPUT_FILE = DISTANCE_FILE,
    OUTPUT_FILE = METRICS_FILE,
    FORMAT = list(read = READ_FUN, write = WRITE_FUN, ext = ""),
    FLAT_FILE = FLAT_FILE,
    FLAT = !is.null(FLAT_FILE),
    FLATTEN_ARGS = FLATTEN_ARGS,
    CHUNK_ID = CHUNK_ID,
    N_CHUNKS = N_CHUNKS,
    N_JOBS = N_JOBS,
    PLAN = PLAN,
    DISPATCH = DISPATCH,
    OVERWRITE = OVERWRITE,
    ...
  )
}
