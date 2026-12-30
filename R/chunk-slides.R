# chunk-slides.R ----
# File-based chunked execution for every Synora analysis module. The user
# gives a manifest (one row per slide), optionally a directory and a file
# naming convention, and the module function is run per slide with
# resumable, atomic writes. CHUNK_ID/N_CHUNKS split the manifest so the
# same script can be dispatched to many jobs.


#' @title Serialization formats available for chunked runs
#' @description One row per supported file format: extension, backing
#'   package, and whether the package is installed. \code{qs} and \code{qs2}
#'   are checked (and can be installed on request) the first time they are
#'   selected through the \code{FORMAT} argument.
#'
#' @return A tibble with columns \code{Format}, \code{Extension},
#'   \code{Package} and \code{Installed}.
#'
#' @examples
#' SynoraFormats()
#'
#' @export
SynoraFormats <- function() {
  tibble::tibble(
    Format = c("rds", "qs", "qs2"),
    Extension = c(".rds", ".qs", ".qs2"),
    Package = c("base", "qs", "qs2"),
    Installed = c(
      TRUE,
      requireNamespace("qs", quietly = TRUE),
      requireNamespace("qs2", quietly = TRUE)
    )
  )
}


# Resolve a FORMAT spec into read/write functions and an extension.
# Accepts "rds" (default), "qs", "qs2", or a custom list(read=, write=, ext=).
# For qs/qs2 the backing package is checked up front; in an interactive
# session the user is offered to install it, otherwise the call stops with
# installation instructions (safe for non-interactive job queues).
.synora_format <- function(FORMAT) {
  if (is.list(FORMAT)) {
    needed <- c("read", "write", "ext")
    if (!all(needed %in% names(FORMAT)) ||
        !is.function(FORMAT$read) || !is.function(FORMAT$write) ||
        !is.character(FORMAT$ext) || length(FORMAT$ext) != 1) {
      stop("Custom FORMAT lists must provide read (function), write (function) ",
           "and ext (single string).")
    }
    return(FORMAT)
  }
  if (!is.character(FORMAT) || length(FORMAT) != 1 || is.na(FORMAT) ||
      !nzchar(FORMAT)) {
    stop("FORMAT must be 'rds', 'qs', 'qs2', or a custom list(read=, write=, ext=).")
  }
  fmt <- tolower(FORMAT)
  known <- c("rds", "qs", "qs2")
  if (!fmt %in% known) {
    stop("Unknown FORMAT '", FORMAT, "'. Choose one of ",
         paste(known, collapse = ", "),
         ", or pass a custom list(read=, write=, ext=).")
  }
  if (fmt == "rds") {
    return(list(read = readRDS, write = saveRDS, ext = ".rds"))
  }
  if (fmt == "qs") {
    .synora_ensure_format_pkg("qs")
    return(list(
      read = function(path) qs::qread(path),
      write = function(object, path) qs::qsave(object, path),
      ext = ".qs"
    ))
  }
  .synora_ensure_format_pkg("qs2")
  list(
    read = function(path) qs2::qs_read(path),
    write = function(object, path) qs2::qs_save(object, path),
    ext = ".qs2"
  )
}


# Check that the backing package for a format is installed, offering an
# interactive install. Non-interactive calls fail fast with instructions so
# a batch job never silently installs (or hangs waiting for a prompt).
.synora_ensure_format_pkg <- function(pkg) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    return(invisible(TRUE))
  }
  hint <- sprintf("FORMAT requires package '%s', which is not installed.", pkg)
  if (!interactive()) {
    stop(hint, " Run interactively to allow automatic installation, or install ",
         "it first with install.packages('", pkg, "').", call. = FALSE)
  }
  answer <- utils::askYesNo(
    paste0(hint, " Install it from CRAN now?"), default = TRUE
  )
  if (!isTRUE(answer)) {
    stop(hint, " Installation declined. Install it with install.packages('",
         pkg, "') and retry.", call. = FALSE)
  }
  utils::install.packages(pkg)
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Installing '", pkg, "' did not complete. Check the installer output ",
         "and retry.", call. = FALSE)
  }
  message("[Synora] Installed package '", pkg, "' for FORMAT support.")
  invisible(TRUE)
}


# Resolve slide identifiers used for generated file names (and for the
# SAMPLE_ID column in chunked GetSpatialMetrics runs).
.resolve_sample_ids <- function(manifest, SAMPLE_ID_COLUMN) {
  if (!is.null(SAMPLE_ID_COLUMN)) {
    if (!is.character(SAMPLE_ID_COLUMN) || length(SAMPLE_ID_COLUMN) != 1 ||
        is.na(SAMPLE_ID_COLUMN) || !SAMPLE_ID_COLUMN %in% names(manifest)) {
      stop("SAMPLE_ID_COLUMN must be a single manifest column name.")
    }
    ids <- as.character(manifest[[SAMPLE_ID_COLUMN]])
  } else if ("SampleID" %in% names(manifest)) {
    ids <- as.character(manifest[["SampleID"]])
  } else if ("SAMPLE_ID" %in% names(manifest)) {
    ids <- as.character(manifest[["SAMPLE_ID"]])
  } else {
    message("[Synora] No sample-id column found in manifest; using row numbers ",
            "for chunk output naming.")
    return(as.character(seq_len(nrow(manifest))))
  }
  if (anyNA(ids) || any(!nzchar(ids))) {
    stop("Sample ids must be non-missing and non-empty.")
  }
  ids
}


.sanitize_file_base <- function(x) {
  out <- gsub("[^A-Za-z0-9._-]+", "_", x)
  out <- sub("^[._-]+", "", out)
  if (!nzchar(out)) "sample" else out
}


# Decide output file paths: either explicit manifest columns (OUTPUT_FILE)
# or generated from OUT_DIR + NAME_FUN (default: <prefix>_<sample_id>).
# suffixes are appended to the base name for multi-output modules, e.g.
# c("", "flat") for metrics + flattened metrics.
.prepare_chunk_manifest <- function(manifest, OUTPUT_FILE, OUT_DIR, NAME_FUN,
                                    SAMPLE_ID_COLUMN, ext, prefix,
                                    suffixes = "", require_outputs = TRUE) {
  if (!is.data.frame(manifest)) stop("manifest must be a data frame.")
  if (!is.character(suffixes) || length(suffixes) < 1 || anyNA(suffixes)) {
    stop("internal error: suffixes must be a non-empty character vector.")
  }
  ids <- .resolve_sample_ids(manifest, SAMPLE_ID_COLUMN)
  if (is.null(OUTPUT_FILE) && is.null(OUT_DIR)) {
    if (require_outputs) {
      stop("Provide exactly one of OUTPUT_FILE (manifest column name) or OUT_DIR ",
           "(directory for generated file names).")
    }
    return(list(
      manifest = manifest, output_columns = character(), sample_ids = ids
    ))
  }
  if (xor(is.null(OUTPUT_FILE), is.null(OUT_DIR))) {
    # exactly one of the two was provided - ok
  } else {
    stop("Provide exactly one of OUTPUT_FILE (manifest column name) or OUT_DIR ",
         "(directory for generated file names).")
  }
  if (!is.null(OUTPUT_FILE)) {
    if (!is.character(OUTPUT_FILE) || length(OUTPUT_FILE) != length(suffixes) ||
        anyNA(OUTPUT_FILE) || any(!nzchar(OUTPUT_FILE))) {
      stop("OUTPUT_FILE must provide ", length(suffixes),
           " non-empty manifest column name(s).")
    }
    missing <- setdiff(OUTPUT_FILE, names(manifest))
    if (length(missing)) {
      stop("manifest is missing output column(s): ",
           paste(missing, collapse = ", "), ".")
    }
    return(list(
      manifest = manifest, output_columns = OUTPUT_FILE, sample_ids = ids
    ))
  }
  if (!is.character(OUT_DIR) || length(OUT_DIR) != 1 || is.na(OUT_DIR) ||
      !nzchar(OUT_DIR)) {
    stop("OUT_DIR must be a single directory path.")
  }
  if (is.null(NAME_FUN)) {
    NAME_FUN <- function(id) paste0(prefix, "_", id)
  }
  if (!is.function(NAME_FUN)) {
    stop("NAME_FUN must be a function of the sample id returning a base file name.")
  }
  base_names <- vapply(ids, NAME_FUN, character(1))
  if (anyNA(base_names) || any(!nzchar(base_names))) {
    stop("NAME_FUN must return one non-empty base file name per sample id.")
  }
  base_names <- vapply(base_names, .sanitize_file_base, character(1))
  dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(OUT_DIR)) {
    stop("Could not create output directory '", OUT_DIR, "'.")
  }
  all_names <- make.unique(c(names(manifest), rep("SynoraOutputFile", length(suffixes))))
  new_cols <- all_names[(length(names(manifest)) + 1L):length(all_names)]
  for (j in seq_along(suffixes)) {
    label <- if (nzchar(suffixes[[j]])) paste0("_", suffixes[[j]]) else ""
    manifest[[new_cols[[j]]]] <- file.path(
      OUT_DIR, paste0(base_names, label, ext)
    )
  }
  list(manifest = manifest, output_columns = new_cols, sample_ids = ids)
}


.atomic_write <- function(WRITE_FUN, object, path) {
  ext <- tools::file_ext(path)
  tmp <- if (nzchar(ext)) {
    paste0(tools::file_path_sans_ext(path), ".synora_tmp.", ext)
  } else {
    paste0(path, ".synora_tmp")
  }
  on.exit(unlink(tmp), add = TRUE)
  WRITE_FUN(object, tmp)
  if (!file.rename(tmp, path)) {
    stop("Could not move temporary output into place for '", path, "'.")
  }
  invisible(path)
}


# Pull a per-row setting out of a manifest row, unwrapping list columns
# (e.g. DISTANCE_BIN_BREAKS stored as a one-element list column).
.row_setting <- function(row, col) {
  value <- row[[col]]
  if (is.list(value) && length(value) == 1L) value <- value[[1L]]
  value
}


# Contiguous, balanced chunk assignment: slides next to each other in the
# manifest stay in the same chunk; earlier chunks are at most one slide
# larger than later ones.
.assign_chunk_ids <- function(n, n_chunks) {
  if (n_chunks >= n) return(seq_len(n))
  sizes <- rep(floor(n / n_chunks), n_chunks)
  remainder <- n %% n_chunks
  if (remainder > 0) {
    sizes[seq_len(remainder)] <- sizes[seq_len(remainder)] + 1L
  }
  rep(seq_len(n_chunks), sizes)
}


# Print the job plan before anything runs. Full table for small plans,
# head/tail for large ones, so users always see what is about to happen.
.print_chunk_plan <- function(LABEL, n_chunks, job_ids, manifest,
                              CHUNK_ID = NULL) {
  if (is.null(n_chunks)) return(invisible(NULL))
  n <- nrow(manifest)
  message("[Synora] ", LABEL, " plan: ", n, " slide(s) split into ",
          n_chunks, " contiguous job(s).")
  counts <- tabulate(job_ids, nbins = n_chunks)
  first_row <- vapply(seq_len(n_chunks), function(k) {
    idx <- which(job_ids == k)
    if (length(idx)) min(idx) else NA_integer_
  }, integer(1))
  last_row <- vapply(seq_len(n_chunks), function(k) {
    idx <- which(job_ids == k)
    if (length(idx)) max(idx) else NA_integer_
  }, integer(1))
  summary <- tibble::tibble(
    Job_ID = seq_len(n_chunks),
    n_slides = as.integer(counts),
    row_start = first_row,
    row_end = last_row
  )
  if (!is.null(CHUNK_ID)) {
    message(
      "[Synora] Running ", LABEL, " chunk ", CHUNK_ID, "/", n_chunks,
      " (", counts[[CHUNK_ID]], " slides, rows ",
      if (is.na(first_row[[CHUNK_ID]])) "-" else first_row[[CHUNK_ID]],
      "-", if (is.na(last_row[[CHUNK_ID]])) "-" else last_row[[CHUNK_ID]],
      ")."
    )
    return(invisible(summary))
  }
  if (n_chunks <= 20) {
    message(paste(utils::capture.output(print(summary)), collapse = "\n"))
  } else {
    message(paste(utils::capture.output(print(utils::head(summary, 10))),
                  collapse = "\n"))
    message("  ... ", n_chunks - 20, " more job(s); use PLAN = TRUE to ",
            "return the full plan.")
    message(paste(utils::capture.output(print(utils::tail(summary, 5))),
                  collapse = "\n"))
  }
  invisible(summary)
}


# Resolved job-count ceiling from options(Synora.max_jobs = ...); default 20.
.synora_max_jobs <- function() {
  max_jobs <- getOption("Synora.max_jobs", 20L)
  if (!is.numeric(max_jobs) || length(max_jobs) != 1 || is.na(max_jobs) ||
      max_jobs < 1 || max_jobs != as.integer(max_jobs)) {
    stop("options(Synora.max_jobs = ...) must be a positive integer.")
  }
  as.integer(max_jobs)
}


# Safety gates before launching parallel jobs: N_JOBS above the configured
# ceiling always stops the launch (raising the limit is the only way
# through), and interactive sessions confirm the printed plan before launch.
.confirm_job_launch <- function(LABEL, n_chunks) {
  max_jobs <- .synora_max_jobs()
  if (n_chunks > max_jobs) {
    stop(
      "N_JOBS (", n_chunks, ") exceeds options(Synora.max_jobs = ",
      max_jobs, "). Job launch stopped. Set options(Synora.max_jobs = ",
      n_chunks, ") (or higher) and re-run before dispatching this many ",
      "jobs.", call. = FALSE
    )
  }
  if (interactive() && isTRUE(getOption("Synora.confirm_plan", TRUE))) {
    answer <- utils::askYesNo(
      paste0(
        "The ", LABEL, " job plan is ready: ", n_chunks,
        " contiguous chunk(s). Proceed?"
      ),
      default = TRUE
    )
    if (!isTRUE(answer)) {
      stop("Job launch cancelled by user.", call. = FALSE)
    }
  }
  invisible(TRUE)
}


# DISPATCH = "jobs": one background R process per chunk. Uses job::job in
# interactive RStudio sessions (spawns independent workers, safe there),
# falling back to parallel::mclapply on Unix elsewhere. Each worker keeps
# itself single-threaded (options(Synora.job_threads), default 1) because the
# chunks are already parallel and data.table would otherwise open one thread
# per core inside every worker. Synchronous: the call returns after every chunk
# finished, with per-row statuses bound in manifest order.
.dispatch_job_chunks <- function(manifest, INPUT_FILE, OUTPUT_FILE, FUN,
                                 READ_FUN, WRITE_FUN, n_chunks, OVERWRITE,
                                 SETTINGS_COLUMNS, LABEL, extra_args) {
  if (requireNamespace("job", quietly = TRUE)) {
    if (interactive() && identical(Sys.getenv("RSTUDIO"), "1")) {
      return(.dispatch_job_jobs(
        manifest = manifest,
        INPUT_FILE = INPUT_FILE,
        OUTPUT_FILE = OUTPUT_FILE,
        FUN = FUN,
        READ_FUN = READ_FUN,
        WRITE_FUN = WRITE_FUN,
        n_chunks = n_chunks,
        OVERWRITE = OVERWRITE,
        SETTINGS_COLUMNS = SETTINGS_COLUMNS,
        LABEL = LABEL,
        extra_args = extra_args
      ))
    }
  }
  if (.Platform$OS.type != "unix") {
    warning("DISPATCH = \"jobs\" requires a Unix system; running chunks ",
            "sequentially instead.", call. = FALSE)
    return(do.call(ChunkSlides, c(
      list(
        manifest = manifest,
        INPUT_FILE = INPUT_FILE,
        OUTPUT_FILE = OUTPUT_FILE,
        FUN = FUN,
        READ_FUN = READ_FUN,
        WRITE_FUN = WRITE_FUN,
        N_JOBS = n_chunks,
        OVERWRITE = OVERWRITE,
        SETTINGS_COLUMNS = SETTINGS_COLUMNS,
        LABEL = LABEL,
        DISPATCH = "sequential"
      ),
      extra_args
    )))
  }
  parts <- parallel::mclapply(
    seq_len(n_chunks),
    function(k) {
      call_args <- c(
        list(
          manifest = manifest,
          INPUT_FILE = INPUT_FILE,
          OUTPUT_FILE = OUTPUT_FILE,
          FUN = FUN,
          READ_FUN = READ_FUN,
          WRITE_FUN = WRITE_FUN,
          N_JOBS = n_chunks,
          CHUNK_ID = k,
          OVERWRITE = OVERWRITE,
          SETTINGS_COLUMNS = SETTINGS_COLUMNS,
          LABEL = LABEL,
          DISPATCH = "sequential"
        ),
        extra_args
      )
      do.call(ChunkSlides, call_args)
    },
    mc.cores = n_chunks,
    mc.preschedule = FALSE
  )
  parts <- lapply(parts, function(part) {
    if (inherits(part, "try-error")) {
      tibble::tibble(Status = "error", Message = as.character(part))
    } else {
      part
    }
  })
  dplyr::bind_rows(parts)
}


# job::job-based chunk dispatch. Each chunk runs in its own Rscript process
# (the same tool used by the existing cohort workflows) and writes a small
# status file when done; this session waits for every status file, then
# binds the per-chunk statuses in manifest order.
.dispatch_job_jobs <- function(manifest, INPUT_FILE, OUTPUT_FILE, FUN,
                               READ_FUN, WRITE_FUN, n_chunks, OVERWRITE,
                               SETTINGS_COLUMNS, LABEL, extra_args,
                               timeout_hours = 24) {
  status_dir <- tempfile("synora_jobs_")
  dir.create(status_dir)
  status_files <- file.path(
    status_dir, sprintf("chunk_%04d.rds", seq_len(n_chunks))
  )
  for (k in seq_len(n_chunks)) {
    call_args <- c(
      list(
        manifest = manifest,
        INPUT_FILE = INPUT_FILE,
        OUTPUT_FILE = OUTPUT_FILE,
        FUN = FUN,
        READ_FUN = READ_FUN,
        WRITE_FUN = WRITE_FUN,
        N_JOBS = n_chunks,
        CHUNK_ID = k,
        OVERWRITE = OVERWRITE,
        SETTINGS_COLUMNS = SETTINGS_COLUMNS,
        LABEL = LABEL,
        DISPATCH = "sequential"
      ),
      extra_args
    )
    status_path <- status_files[[k]]
    job::job(
      {
        # Chunks are already parallel: keep this worker single-threaded so
        # n_chunks workers cannot oversubscribe the host.
        job_threads <- suppressWarnings(as.integer(
          getOption("Synora.job_threads", 1L)
        ))
        if (length(job_threads) != 1L || is.na(job_threads) || job_threads < 1L) {
          job_threads <- 1L
        }
        if (requireNamespace("data.table", quietly = TRUE)) {
          data.table::setDTthreads(job_threads)
        }
        Sys.setenv(
          R_DATATABLE_NUM_THREADS = as.character(job_threads),
          OMP_NUM_THREADS         = "1",
          OPENBLAS_NUM_THREADS    = "1",
          MKL_NUM_THREADS         = "1",
          VECLIB_MAXIMUM_THREADS  = "1"
        )
        result <- tryCatch(
          do.call(ChunkSlides, call_args),
          error = function(e) {
            tibble::tibble(Status = "error", Message = conditionMessage(e))
          }
        )
        saveRDS(result, status_path)
        job::export("none")
      },
      import = c("call_args", "status_path"),
      packages = c("dplyr", "tibble", "qs", "magrittr", "Synora"),
      title = paste0("Synora ", LABEL, " chunk ", k, "/", n_chunks)
    )
  }
  deadline <- Sys.time() + timeout_hours * 3600
  last_report <- Sys.time()
  repeat {
    done <- file.exists(status_files)
    if (all(done)) break
    if (Sys.time() > deadline) {
      stop("Timed out after ", timeout_hours, "h waiting for chunk jobs; ",
           "missing: ", paste(basename(status_files[!done]), collapse = ", "),
           ". Re-run the same call to resume.")
    }
    if (difftime(Sys.time(), last_report, units = "secs") >= 30) {
      message(
        "[Synora] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        " waiting for ", LABEL, " jobs: ",
        sum(done), "/", n_chunks, " chunks finished"
      )
      last_report <- Sys.time()
    }
    Sys.sleep(5)
  }
  results <- lapply(status_files, readRDS)
  dplyr::bind_rows(results)
}


#' @title Run a function over a per-slide file manifest
#' @description Generic resumable chunked execution engine behind the
#'   \code{CHUNK = TRUE} mode of \code{GetBoundary()},
#'   \code{GetDist2Boundary()} and \code{GetSpatialMetrics()}. For every
#'   manifest row the input
#'   file is read, \code{FUN} runs on it, and the returned object is written
#'   to the output file(s) with an atomic temp-file-then-rename write. Rows
#'   whose outputs already exist are skipped unless \code{OVERWRITE = TRUE},
#'   so killed jobs can be re-run safely. Parallelism stays with the caller:
#'   pass \code{N_JOBS} to split the manifest into that many contiguous
#'   chunks (rows next to each other stay in the same chunk), inspect the
#'   plan, then dispatch each \code{CHUNK_ID} to a separate job.
#'
#' @details With \code{PLAN = TRUE} no file is read or written: the manifest
#'   is returned with an added \code{Job_ID} column and a per-job summary is
#'   printed, so users see which slides go to which job before anything
#'   runs. During execution, a one-line plan for the selected chunk is
#'   printed first. \code{CHUNK_ID} selects one chunk; when it is omitted
#'   all chunks run sequentially in the current process (useful for small
#'   test runs).
#'
#' @param manifest A data frame with one row per slide, including the input
#'   and output file path columns.
#' @param INPUT_FILE Name of the manifest column with the per-slide input
#'   file path.
#' @param OUTPUT_FILE Character vector of manifest column names with the
#'   output file path(s). When several columns are given, \code{FUN} must
#'   return a named list whose names match them.
#' @param FUN Function called as \code{FUN(data, ...)}; must return the
#'   object to be written (or a named list when \code{OUTPUT_FILE} has
#'   length > 1).
#' @param READ_FUN Function to read an input file, called as
#'   \code{READ_FUN(path)}. Default \code{readRDS}.
#' @param WRITE_FUN Function to write an output object, called as
#'   \code{WRITE_FUN(object, path)}. Default \code{saveRDS}.
#' @param CHUNK_ID Optional positive integer selecting one chunk (1-based).
#'   Rows are assigned to contiguous chunks.
#' @param N_CHUNKS Optional positive integer; the total number of chunks
#'   (equivalent to \code{N_JOBS}; kept for backwards compatibility).
#' @param N_JOBS Optional positive integer; the number of parallel jobs the
#'   manifest is split into. Rows are chunked contiguously, so neighbouring
#'   slides land in the same job.
#' @param PLAN Logical; when \code{TRUE}, return the plan (manifest plus
#'   \code{Job_ID}) without reading or writing anything.
#' @param OVERWRITE Logical; recompute rows even when outputs exist. Default
#'   \code{FALSE}.
#' @param SETTINGS_COLUMNS Optional character vector of manifest columns
#'   whose per-row values override identically named arguments in
#'   \code{...} (e.g. \code{RAREFACTION_N} or \code{DISTANCE_BIN_BREAKS}).
#' @param LABEL Module name used in plan and progress messages.
#' @param DISPATCH Execution mode: \code{"sequential"} (default) runs the
#'   selected chunk, or all chunks in the current process when
#'   \code{CHUNK_ID} is \code{NULL}. \code{"jobs"} spawns one background R
#'   process per chunk: \code{job::job} in interactive RStudio sessions when
#'   installed (independent workers, the tool used by the cohort workflows),
#'   otherwise \code{parallel::mclapply} on Unix; waits for every chunk to
#'   finish before returning; requires \code{N_JOBS} (or \code{N_CHUNKS})
#'   and cannot be combined with \code{CHUNK_ID}.
#'   Two safety gates apply before workers are launched: \code{N_JOBS} above
#'   \code{options(Synora.max_jobs)} (default \code{20}) always stops the
#'   launch (raising the limit with
#'   \code{options(Synora.max_jobs = <N>)} is the only way through), and in
#'   interactive sessions the printed job plan is confirmed before launch
#'   unless \code{options(Synora.confirm_plan = FALSE)}. Progress while
#'   waiting is reported with timestamps every 30 seconds.
#' @param ... Additional arguments passed unchanged to \code{FUN} on every
#'   slide.
#'
#' @return A tibble with one row per processed manifest row and columns
#'   \code{Status} (\code{"ok"}, \code{"skipped"} or \code{"error"}) and
#'   \code{Message}.
#'
#' @examples
#' dir <- tempfile("synora_engine_")
#' dir.create(dir)
#' manifest <- data.frame(
#'   InFile  = file.path(dir, paste0("in_", 1:2, ".rds")),
#'   OutFile = file.path(dir, paste0("out_", 1:2, ".rds"))
#' )
#' for (i in 1:2) saveRDS(1:5 + i, manifest$InFile[i])
#' ChunkSlides(
#'   manifest, INPUT_FILE = "InFile", OUTPUT_FILE = "OutFile",
#'   FUN = function(x, offset = 0) x + offset, offset = 10
#' )
#'
#' @export
ChunkSlides <- function(manifest,
                        INPUT_FILE,
                        OUTPUT_FILE,
                        FUN,
                        READ_FUN = readRDS,
                        WRITE_FUN = saveRDS,
                        CHUNK_ID = NULL,
                        N_CHUNKS = NULL,
                        N_JOBS = NULL,
                        PLAN = FALSE,
                        OVERWRITE = FALSE,
                        SETTINGS_COLUMNS = NULL,
                        LABEL = "ChunkSlides",
                        DISPATCH = c("sequential", "jobs"),
                        ...) {
  if (!is.data.frame(manifest)) stop("manifest must be a data frame.")
  if (!is.character(INPUT_FILE) || length(INPUT_FILE) != 1 ||
      is.na(INPUT_FILE) || !INPUT_FILE %in% names(manifest)) {
    stop("INPUT_FILE must be a single manifest column name; missing from ",
         "manifest: '", INPUT_FILE, "'.")
  }
  if (!is.null(OUTPUT_FILE) && length(OUTPUT_FILE) > 0 &&
      (!is.character(OUTPUT_FILE) || anyNA(OUTPUT_FILE) ||
       any(!OUTPUT_FILE %in% names(manifest)))) {
    stop("OUTPUT_FILE must be manifest column name(s) present in manifest.")
  }
  if (!PLAN && (is.null(OUTPUT_FILE) || length(OUTPUT_FILE) == 0)) {
    stop("OUTPUT_FILE must be provided when PLAN = FALSE.")
  }
  if (!is.function(FUN)) stop("FUN must be a function.")
  if (!is.function(READ_FUN)) stop("READ_FUN must be a function.")
  if (!is.function(WRITE_FUN)) stop("WRITE_FUN must be a function.")
  if (!is.logical(OVERWRITE) || length(OVERWRITE) != 1 || is.na(OVERWRITE)) {
    stop("OVERWRITE must be TRUE or FALSE.")
  }
  if (!is.null(SETTINGS_COLUMNS)) {
    if (!is.character(SETTINGS_COLUMNS) ||
        any(!SETTINGS_COLUMNS %in% names(manifest))) {
      stop("SETTINGS_COLUMNS must be manifest column names present in manifest.")
    }
  }
  if (!is.logical(PLAN) || length(PLAN) != 1 || is.na(PLAN)) {
    stop("PLAN must be TRUE or FALSE.")
  }
  if (!is.character(LABEL) || length(LABEL) != 1 || is.na(LABEL) ||
      !nzchar(LABEL)) {
    stop("LABEL must be a single non-empty string.")
  }
  DISPATCH <- match.arg(DISPATCH)

  extra_args <- list(...)

  if (!is.null(N_JOBS) && !is.null(N_CHUNKS)) {
    stop("Provide only one of N_JOBS and N_CHUNKS.")
  }
  n_chunks <- if (!is.null(N_JOBS)) N_JOBS else N_CHUNKS
  if (!is.null(n_chunks)) {
    if (!is.numeric(n_chunks) || length(n_chunks) != 1 || is.na(n_chunks) ||
        n_chunks < 1 || n_chunks != as.integer(n_chunks)) {
      stop("N_JOBS (or N_CHUNKS) must be a positive integer.")
    }
    n_chunks <- as.integer(n_chunks)
  } else if (!is.null(CHUNK_ID)) {
    stop("CHUNK_ID requires N_JOBS (or N_CHUNKS).")
  }
  if (!is.null(CHUNK_ID)) {
    if (!is.numeric(CHUNK_ID) || length(CHUNK_ID) != 1 || is.na(CHUNK_ID) ||
        CHUNK_ID < 1 || CHUNK_ID != as.integer(CHUNK_ID)) {
      stop("CHUNK_ID must be a positive integer.")
    }
    CHUNK_ID <- as.integer(CHUNK_ID)
    if (CHUNK_ID > n_chunks) {
      stop("CHUNK_ID (", CHUNK_ID, ") exceeds N_JOBS (", n_chunks, ").")
    }
  }
  if (PLAN && is.null(n_chunks)) {
    stop("N_JOBS must be provided when PLAN = TRUE.")
  }
  if (DISPATCH == "jobs" && is.null(n_chunks)) {
    stop("DISPATCH = \"jobs\" requires N_JOBS (or N_CHUNKS).")
  }
  if (DISPATCH == "jobs" && !is.null(CHUNK_ID)) {
    stop("CHUNK_ID cannot be combined with DISPATCH = \"jobs\"; the mode ",
         "dispatches every chunk.")
  }

  job_ids <- if (!is.null(n_chunks) && nrow(manifest) > 0) {
    .assign_chunk_ids(nrow(manifest), n_chunks)
  } else {
    rep(NA_integer_, nrow(manifest))
  }

  if (PLAN) {
    plan <- manifest
    plan$Job_ID <- job_ids
    .print_chunk_plan(LABEL, n_chunks, job_ids, manifest)
    return(plan)
  }

  if (DISPATCH == "jobs") {
    .print_chunk_plan(LABEL, n_chunks, job_ids, manifest)
    .confirm_job_launch(LABEL, n_chunks)
    return(.dispatch_job_chunks(
      manifest = manifest,
      INPUT_FILE = INPUT_FILE,
      OUTPUT_FILE = OUTPUT_FILE,
      FUN = FUN,
      READ_FUN = READ_FUN,
      WRITE_FUN = WRITE_FUN,
      n_chunks = n_chunks,
      OVERWRITE = OVERWRITE,
      SETTINGS_COLUMNS = SETTINGS_COLUMNS,
      LABEL = LABEL,
      extra_args = extra_args
    ))
  }

  if (!is.null(CHUNK_ID)) {
    .print_chunk_plan(LABEL, n_chunks, job_ids, manifest, CHUNK_ID = CHUNK_ID)
    keep <- which(job_ids == CHUNK_ID)
  } else {
    if (!is.null(n_chunks)) {
      .print_chunk_plan(LABEL, n_chunks, job_ids, manifest)
    }
    keep <- seq_len(nrow(manifest))
  }
  manifest <- manifest[keep, , drop = FALSE]

  if (nrow(manifest) == 0) {
    return(tibble::tibble(Status = character(), Message = character()))
  }

  n_rows <- nrow(manifest)
  chunk_tag <- if (!is.null(CHUNK_ID) && !is.null(n_chunks)) {
    paste0("chunk ", CHUNK_ID, "/", n_chunks)
  } else {
    "all slides"
  }
  message("[Synora] ", LABEL, ": ", n_rows, " slide(s) (", chunk_tag, ")")

  process_row <- function(i) {
    row <- manifest[i, , drop = FALSE]
    output_paths <- vapply(
      OUTPUT_FILE, function(col) as.character(row[[col]]), character(1)
    )
    done <- all(file.exists(output_paths))
    if (done && !OVERWRITE) {
      return(tibble::tibble(
        Status = "skipped", Message = "outputs already exist"
      ))
    }
    # Warnings raised while reading an input file (a truncated or missing
    # archive produces "cannot open compressed file ...") are captured instead
    # of escaping to the console: the failure is already reported through this
    # row's Status/Message, so an unhandled warning is pure noise in chunked
    # runs where a few unreadable slides are expected.
    read_warnings <- character()
    tryCatch({
      data <- withCallingHandlers(
        READ_FUN(as.character(row[[INPUT_FILE]])),
        warning = function(w) {
          read_warnings <<- c(read_warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      call_args <- extra_args
      if (!is.null(SETTINGS_COLUMNS)) {
        row_args <- lapply(SETTINGS_COLUMNS, function(col) .row_setting(row, col))
        names(row_args) <- SETTINGS_COLUMNS
        call_args <- utils::modifyList(call_args, row_args)
      }
      result <- do.call(FUN, c(list(data), call_args))
      out_objects <- if (length(OUTPUT_FILE) == 1L) {
        list(result)
      } else {
        if (!is.list(result) || is.null(names(result)) ||
            !all(OUTPUT_FILE %in% names(result))) {
          stop("FUN must return a named list with names matching OUTPUT_FILE: ",
               paste(OUTPUT_FILE, collapse = ", "), ".")
        }
        result[OUTPUT_FILE]
      }
      for (j in seq_along(OUTPUT_FILE)) {
        .atomic_write(WRITE_FUN, out_objects[[j]], output_paths[[j]])
      }
      tibble::tibble(Status = "ok",
                     Message = paste(read_warnings, collapse = "; "))
    }, error = function(e) {
      tibble::tibble(
        Status = "error",
        Message = paste(c(read_warnings, conditionMessage(e)), collapse = "; ")
      )
    })
  }

  results <- purrr::map(
    seq_len(n_rows), process_row,
    .progress = paste0("[Synora] ", LABEL, " (", chunk_tag, ")")
  )
  dplyr::bind_rows(results)
}



# CHUNK = TRUE mode bridge: wires a module function (and its per-slide
# argument list) into the ChunkSlides engine. FLAT/FLATTEN_ARGS are used
# only by GetSpatialMetrics().
.chunkModule <- function(manifest, FUN, chunk_args,
                         INPUT_FILE, OUTPUT_FILE, OUT_DIR, NAME_FUN,
                         FORMAT, INPUT_FORMAT, SAMPLE_ID_COLUMN,
                         CHUNK_ID, N_CHUNKS, N_JOBS, PLAN, OVERWRITE,
                         DISPATCH, LABEL, prefix,
                         SETTINGS_COLUMNS = NULL,
                         FLAT = FALSE, FLAT_FILE = NULL,
                         FLATTEN_ARGS = list()) {
  if (!is.logical(FLAT) || length(FLAT) != 1 || is.na(FLAT)) {
    stop("FLAT must be TRUE or FALSE.")
  }
  if (!is.list(FLATTEN_ARGS)) stop("FLATTEN_ARGS must be a named list.")
  if (!is.null(FLAT_FILE) &&
      (!is.character(FLAT_FILE) || length(FLAT_FILE) != 1 ||
       is.na(FLAT_FILE) || !nzchar(FLAT_FILE))) {
    stop("FLAT_FILE must be a single manifest column name or NULL.")
  }
  if (!FLAT && !is.null(FLAT_FILE)) stop("FLAT_FILE requires FLAT = TRUE.")
  if (FLAT && !is.null(OUTPUT_FILE) && is.null(FLAT_FILE)) {
    stop("FLAT_FILE must name a manifest column when OUTPUT_FILE is used ",
         "with FLAT = TRUE.")
  }
  fmt <- .synora_format(FORMAT)
  read_fmt <- .synora_format(if (is.null(INPUT_FORMAT)) FORMAT else INPUT_FORMAT)
  suffixes <- if (FLAT) c("", "flat") else ""
  explicit_outputs <- if (FLAT && !is.null(FLAT_FILE)) {
    c(OUTPUT_FILE, FLAT_FILE)
  } else {
    OUTPUT_FILE
  }
  io <- .prepare_chunk_manifest(
    manifest, explicit_outputs, OUT_DIR, NAME_FUN, SAMPLE_ID_COLUMN,
    fmt$ext, prefix = prefix, suffixes = suffixes, require_outputs = !PLAN
  )
  m <- io$manifest
  out_cols <- io$output_columns
  run_one <- function(data, ...) {
    row_args <- list(...)
    result <- do.call(
      FUN, c(list(data = data), utils::modifyList(chunk_args, row_args))
    )
    if (FLAT) {
      flat <- do.call(
        FlattenSpatialMetrics, c(list(INPUT = result), FLATTEN_ARGS)
      )
      out <- list(result, flat)
      names(out) <- out_cols
      out
    } else {
      result
    }
  }
  ChunkSlides(
    m, INPUT_FILE = INPUT_FILE, OUTPUT_FILE = out_cols,
    FUN = run_one, READ_FUN = read_fmt$read, WRITE_FUN = fmt$write,
    CHUNK_ID = CHUNK_ID, N_CHUNKS = N_CHUNKS, N_JOBS = N_JOBS,
    PLAN = PLAN, OVERWRITE = OVERWRITE, SETTINGS_COLUMNS = SETTINGS_COLUMNS,
    DISPATCH = DISPATCH, LABEL = LABEL
  )
}
