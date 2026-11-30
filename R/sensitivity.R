#' Stage 3 filter definitions used in the sensitivity analysis
#'
#' The Stage 3 filter went through three forms during the analysis; this returns
#' them as named predicates over the merged target/OncoDB table (columns
#' `Target_Logfold_Change`, `Adjusted_P_value`, `Cancer_expression`,
#' `Normal_expression`).
#'
#' @param min_median Tumour median expression threshold (default 10).
#' @return A named list of functions returning logical vectors.
#' @examples
#' names(stage3_filter_variants())
#' @export
stage3_filter_variants <- function(min_median = 10) {
  list(
    `F1 log2FC > 1` = function(d) d$Target_Logfold_Change > 1,
    `F2 FDR + median + direction` = function(d) d$Adjusted_P_value < 0.05 &
      d$Cancer_expression >= min_median & d$Cancer_expression > d$Normal_expression,
    `F3 median only (current)` = function(d) d$Cancer_expression >= min_median
  )
}

#' Stage 3 filter sensitivity
#'
#' Re-runs Stage 3 + 4 and Tier 1 under each Stage 3 filter variant, holding
#' everything else fixed, so the effect of the filter choice on candidate rank
#' is shown rather than asserted. Tier 2 (restoration) is unaffected by Stage 3
#' and is reused; survival comes from [resolve_survival_file()] unless
#' `survival_file` is given.
#'
#' @param cfg Configuration from [load_config()].
#' @param data_dir Data directory.
#' @param out_dir Results directory; output goes to `<out_dir>/stage3_sensitivity/`.
#' @param hallmark_gmt GMT file (default: bundled).
#' @param survival_file Optional survival CSV.
#' @param verbose Print progress messages.
#' @return A data frame of scores per filter variant (invisibly), also written
#'   to `stage3_filter_sensitivity_<tissue>.csv`.
#' @examples
#' \dontrun{
#' stage3_sensitivity(load_config("ovarian"), data_dir = "data")
#' }
#' @export
stage3_sensitivity <- function(cfg, data_dir, out_dir = NULL, hallmark_gmt = hallmark_gmt_path(),
                               survival_file = NULL, verbose = TRUE) {
  need_pkg("clusterProfiler")
  p   <- if (is.null(out_dir)) pipeline_paths(data_dir) else pipeline_paths(data_dir, out_dir)
  tis <- cfg$tissue
  w   <- cfg$score$weights
  odir <- file.path(p$results, "stage3_sensitivity")
  dir.create(odir, recursive = TRUE, showWarnings = FALSE)

  hallmark_set <- clusterProfiler::read.gmt(hallmark_gmt)
  targets <- read_csv_retry(file.path(p$processed, sprintf("miRNA_targets_validated_%s.csv", tis)))
  raw <- read_csv_retry(file.path(p$input, cfg$oncodb_table))
  names(raw) <- c("Gene", "FDR", "CancerMed", "NormalMed", "log2FC")
  expr <- raw |>
    dplyr::transmute(SYMBOL = .data$Gene,
                     Adjusted_P_value = parse_oncodb_fdr(.data$FDR),
                     Cancer_expression = suppressWarnings(as.numeric(.data$CancerMed)),
                     Normal_expression = suppressWarnings(as.numeric(.data$NormalMed)),
                     Target_Logfold_Change = suppressWarnings(as.numeric(.data$log2FC)))
  merged <- merge(as.data.frame(targets), expr, by.x = "target_symbol", by.y = "SYMBOL")

  rest <- read_csv_retry(file.path(p$results, sprintf("restoration_direction_%s.csv", tis)))
  surv <- read_csv_retry(resolve_survival_file(cfg, p$results, survival_file))

  filters <- stage3_filter_variants(cfg$stage3$min_median)
  all_res <- list()
  for (fn in names(filters)) {
    keep <- filters[[fn]](merged); keep[is.na(keep)] <- FALSE
    comb <- merged[keep, ]
    comb$SYMBOL <- comb$target_symbol
    if (verbose) message(sprintf("%-11s %-30s %6d assoc | %5d genes | %3d miRNAs",
                                 tis, fn, nrow(comb), dplyr::n_distinct(comb$SYMBOL),
                                 dplyr::n_distinct(comb$mature_mirna_id)))
    res <- hallmark_enrichment_all(comb, hallmark_set)
    index <- compute_therapeutic_index(res, preset_name = cfg$hallmark_preset,
                                       significance_cutoff = 0.05, candidate_miRNAs = NULL)
    all_res[[fn]] <- index |>
      dplyr::select("miRNA", "coverage_score", "depth_score", "core_score", "breadth_percentile") |>
      dplyr::left_join(rest |> dplyr::select("miRNA", "restoration_direction_weighted"),
                       by = "miRNA") |>
      dplyr::left_join(surv |> dplyr::select("miRNA", "HR"), by = "miRNA") |>
      add_unified_score(w) |>
      dplyr::select(-"survival_pct_raw", -"survival_imputed") |>
      dplyr::arrange(dplyr::desc(.data$unified_score)) |>
      dplyr::mutate(rank_unified = dplyr::row_number(), n_scored = dplyr::n(),
                    tissue = tis, filter = fn,
                    n_genes = dplyr::n_distinct(comb$SYMBOL), n_assoc = nrow(comb))
  }
  out <- dplyr::bind_rows(all_res)
  readr::write_csv(out, file.path(odir, sprintf("stage3_filter_sensitivity_%s.csv", tis)))
  invisible(out)
}
