#' Create a small example data directory
#'
#' Copies a tiny **synthetic** dbDEMC-shaped reference into a fresh directory
#' laid out the way the pipeline expects (`reference/dbDEMC/*.tsv`), so that
#' Stage 1 can be run in seconds without any real data. It contains seven
#' experiments and five miRNAs chosen to exercise the Stage 1 rules: one miRNA
#' passes; others fail because they are up in tumour, seen in one dataset only,
#' or inconsistent between datasets; and a within-tumour contrast and a
#' cell-line contrast are excluded.
#'
#' @param dir Directory to create. Default: a new temporary directory.
#' @return The path of the data directory (pass it as `data_dir`).
#' @examples
#' d <- example_data_dir()
#' list.files(d, recursive = TRUE)
#' @export
example_data_dir <- function(dir = tempfile("mirna-example-")) {
  src <- system.file("extdata", "example_dbdemc", package = "mirnaTherapeutics",
                     mustWork = TRUE)
  dest <- file.path(dir, "reference", "dbDEMC")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  ok <- file.copy(list.files(src, full.names = TRUE), dest, overwrite = TRUE)
  if (!all(ok)) stop("could not copy example data into ", dest, call. = FALSE)
  dir
}
