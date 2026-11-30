#' Names of the pipeline steps, in run order
#'
#' @return Character vector.
#' @examples
#' pipeline_steps()
#' @export
pipeline_steps <- function() {
  c("stage1", "stage2", "stage3", "stage4", "restoration", "go-kegg", "survival",
    "score", "sensitivity")
}

#' Run the pipeline for one tissue
#'
#' Runs the chosen steps in dependency order. By default every step runs except
#' `survival`, which needs a local GDC cache (`gdc_dir`); without it, `score`
#' uses the survival table named in the tissue config (see
#' [resolve_survival_file()]).
#'
#' @param tissue Packaged tissue name or path to a tissue YAML.
#' @param data_dir Data directory (contains `reference/`).
#' @param out_dir Results directory. Default `<data_dir>/../results`.
#' @param steps Steps to run; any of [pipeline_steps()]. Default: all, minus
#'   `survival` when `gdc_dir` is `NULL`.
#' @param config Optional YAML of parameter overrides.
#' @param survival_file Optional survival CSV for the `score` / `sensitivity` steps.
#' @param gdc_dir GDC cache for the `survival` step.
#' @param kegg Include KEGG (needs network) in the `go-kegg` step.
#' @param live Allow live multiMiR queries in `stage2`.
#' @param verbose Print progress messages.
#' @return The configuration used, invisibly.
#' @examples
#' \dontrun{
#' # needs real reference data (see the README for the layout)
#' run_pipeline("ovarian", data_dir = "data", steps = c("stage1", "stage2"))
#' }
#' @export
run_pipeline <- function(tissue, data_dir, out_dir = NULL, steps = NULL, config = NULL,
                         survival_file = NULL, gdc_dir = NULL, kegg = TRUE, live = TRUE,
                         verbose = TRUE) {
  if (is.null(steps)) {
    steps <- pipeline_steps()
    if (is.null(gdc_dir)) steps <- setdiff(steps, "survival")
  }
  bad <- setdiff(steps, pipeline_steps())
  if (length(bad)) stop("unknown step(s): ", paste(bad, collapse = ", "),
                        ". Valid: ", paste(pipeline_steps(), collapse = ", "), call. = FALSE)
  if ("survival" %in% steps && is.null(gdc_dir))
    stop("the 'survival' step needs `gdc_dir` (see tcga_download())", call. = FALSE)
  steps <- pipeline_steps()[pipeline_steps() %in% steps]   # enforce dependency order
  cfg <- load_config(tissue, config)
  for (s in steps) {
    if (verbose) message("\n---- ", s, " [", cfg$tissue, "] ----")
    switch(s,
      "stage1"      = stage1_build_de_mirnas(cfg, data_dir, out_dir, verbose = verbose),
      "stage2"      = stage2_targets(cfg, data_dir, live = live, verbose = verbose),
      "stage3"      = stage3_expression_filter(cfg, data_dir, verbose = verbose),
      "stage4"      = stage4_hallmarks(cfg, data_dir, out_dir, verbose = verbose),
      "restoration" = tier2_restoration(cfg, data_dir, out_dir, verbose = verbose),
      "go-kegg"     = stage5_go_kegg(cfg, data_dir, out_dir, kegg = kegg, verbose = verbose),
      "survival"    = tier2_survival(cfg, data_dir, gdc_dir, out_dir, verbose = verbose),
      "score"       = compute_unified_score(cfg, data_dir, out_dir,
                                            survival_file = survival_file, verbose = verbose),
      "sensitivity" = stage3_sensitivity(cfg, data_dir, out_dir,
                                         survival_file = survival_file, verbose = verbose))
  }
  invisible(cfg)
}
