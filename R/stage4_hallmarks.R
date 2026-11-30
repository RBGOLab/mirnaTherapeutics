#' Stage 4: hallmark enrichment of each miRNA's expressed targets
#'
#' Over-representation test (clusterProfiler) of each miRNA's Stage 3 targets
#' against the cancer-hallmark gene sets. Because Stage 3 no longer tests
#' direction, this measures how well a miRNA's targets cover the hallmark
#' processes *active in this tumour type*.
#'
#' @param cfg Configuration from [load_config()].
#' @param data_dir Data directory; reads
#'   `processed/miRNA_mRNA_expression_<tissue>.csv`.
#' @param out_dir Results directory. Output goes to `<out_dir>/`.
#' @param hallmark_gmt GMT file. Defaults to the bundled set ([hallmark_gmt_path()]).
#' @param verbose Print progress messages.
#' @return The enrichment table (invisibly); written to
#'   `hallmark_enrichment_<tissue>.csv`.
#' @examples
#' \dontrun{
#' stage4_hallmarks(load_config("ovarian"), data_dir = "data")
#' }
#' @export
stage4_hallmarks <- function(cfg, data_dir, out_dir = NULL, hallmark_gmt = hallmark_gmt_path(),
                             verbose = TRUE) {
  need_pkg("clusterProfiler")
  p   <- if (is.null(out_dir)) pipeline_paths(data_dir) else pipeline_paths(data_dir, out_dir)
  tis <- cfg$tissue
  dir.create(p$results, recursive = TRUE, showWarnings = FALSE)

  ef <- file.path(p$processed, sprintf("miRNA_mRNA_expression_%s.csv", tis))
  if (!file.exists(ef)) stop("Stage 3 output not found: ", ef, " (run stage3 first)", call. = FALSE)
  if (!file.exists(hallmark_gmt)) stop("hallmark GMT not found: ", hallmark_gmt, call. = FALSE)
  combined <- utils::read.csv(ef, stringsAsFactors = FALSE)

  hallmark_set <- clusterProfiler::read.gmt(hallmark_gmt)
  if (verbose) message("Hallmark terms: ", length(unique(hallmark_set$term)),
                       " | running enrichment for ",
                       length(unique(combined$mature_mirna_id)), " miRNAs")
  res <- hallmark_enrichment_all(combined, hallmark_set)

  out <- file.path(p$results, sprintf("hallmark_enrichment_%s.csv", tis))
  utils::write.csv(res, out, row.names = FALSE)
  if (verbose) message("Stage 4: ", nrow(res), " rows across ", length(unique(res$miRNA)), " miRNAs")
  invisible(res)
}
