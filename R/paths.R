#' Resolve the directory layout used by the pipeline
#'
#' `data_dir` must hold `reference/`, and receives `input/` and `processed/`;
#' `out_dir` receives `results/`-style outputs. By default `out_dir` is
#' `data_dir/../results`.
#'
#' @param data_dir Directory containing `reference/` (and `input/`, `processed/`).
#' @param out_dir Directory for result files.
#' @return A list of absolute paths.
#' @examples
#' str(pipeline_paths(tempdir()))
#' @export
pipeline_paths <- function(data_dir, out_dir = file.path(dirname(data_dir), "results")) {
  if (!dir.exists(data_dir)) stop("data_dir does not exist: ", data_dir, call. = FALSE)
  list(
    data      = normalizePath(data_dir),
    reference = file.path(data_dir, "reference"),
    input     = file.path(data_dir, "input"),
    processed = file.path(data_dir, "processed"),
    results   = out_dir,
    prov      = file.path(out_dir, "dbDEMC_provenance")
  )
}

#' Read a CSV, retrying on transient failures
#'
#' Cloud-synced folders (OneDrive) can make a freshly written file fail to read
#' or parse as zero rows while it is being materialised. This retries instead of
#' silently continuing on an empty frame.
#'
#' @param path File path.
#' @param tries,wait Number of attempts and seconds between them.
#' @param min_rows Minimum rows for a read to count as successful.
#' @return A tibble.
#' @examples
#' f <- tempfile(fileext = ".csv")
#' utils::write.csv(data.frame(a = 1:3), f, row.names = FALSE)
#' read_csv_retry(f)
#' @export
read_csv_retry <- function(path, tries = 6, wait = 3, min_rows = 1) {
  for (i in seq_len(tries)) {
    d <- try(suppressWarnings(readr::read_csv(path, show_col_types = FALSE)), silent = TRUE)
    if (!inherits(d, "try-error") && nrow(d) >= min_rows) return(d)
    if (i < tries) {
      message("  retrying read (", i, "/", tries, "): ", basename(path))
      Sys.sleep(wait)
    }
  }
  stop("could not read after ", tries, " attempts: ", path, call. = FALSE)
}

#' Check that the reference files a stage needs are present
#'
#' @param data_dir Data directory.
#' @param stages Character vector of stages to check: any of `"stage1"`,
#'   `"stage3"` (OncoDB tables) and `"restoration"` (COSMIC CGC lists).
#' @param cfg Optional configuration from [load_config()]. When given, only that
#'   tissue's OncoDB table is checked; otherwise the packaged tissues' tables are.
#' @return A data frame of required files with an `exists` column (invisibly
#'   `TRUE` when everything is present).
#' @examples
#' check_data(example_data_dir(), stages = "stage1")
#' check_data(example_data_dir(), cfg = load_config("colorectal"))
#' @export
check_data <- function(data_dir, stages = c("stage1", "stage3", "restoration"), cfg = NULL) {
  p <- pipeline_paths(data_dir)
  req <- list(
    stage1 = file.path(p$reference, "dbDEMC",
                       c("dbDEMC_MiRExpAll.tsv", "dbDEMC_experiments.tsv",
                         "dbDEMC_datasets.tsv")),
    stage3 = file.path(p$input, if (is.null(cfg)) c("OV_expression.csv", "COAD_expression.csv")
                                else cfg$oncodb_table),
    restoration = file.path(p$reference, c("cosmic_cgc_oncogenes.txt",
                                           "cosmic_cgc_tumor_suppressors.txt"))
  )
  files <- unlist(req[stages], use.names = FALSE)
  res <- data.frame(file = files, exists = file.exists(files))
  print(res, row.names = FALSE)
  if (!all(res$exists)) message("\n", sum(!res$exists), " required file(s) missing.")
  invisible(all(res$exists))
}
