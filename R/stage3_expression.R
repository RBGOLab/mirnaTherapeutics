#' Stage 3: expression-context filter on validated targets
#'
#' Keeps a target if its tumour median expression is at least
#' `cfg$stage3$min_median` (default 10). This is the *only* criterion: no
#' significance test, fold change or direction. OncoDB values have a hard floor
#' of 1.0 ("at or below detection"), and 10 sits above the transcriptome median
#' and well above that floor. OncoDB FDRs (including censored values such as
#' `"q<=9.5e-20"`) are parsed with [parse_oncodb_fdr()] and carried through for
#' reference, but not used as a filter.
#'
#' @param cfg Configuration from [load_config()].
#' @param data_dir Data directory. Reads
#'   `processed/miRNA_targets_validated_<tissue>.csv` and the OncoDB table
#'   `input/<cfg$oncodb_table>` (override with `expression_file`).
#' @param expression_file Optional explicit path to the OncoDB expression CSV.
#' @param verbose Print progress messages.
#' @return The filtered miRNA-mRNA table (invisibly); written to
#'   `processed/miRNA_mRNA_expression_<tissue>.csv`.
#' @examples
#' \dontrun{
#' stage3_expression_filter(load_config("ovarian"), data_dir = "data")
#' }
#' @export
stage3_expression_filter <- function(cfg, data_dir, expression_file = NULL, verbose = TRUE) {
  p   <- pipeline_paths(data_dir)
  tis <- cfg$tissue
  say <- function(...) if (verbose) message(...)
  min_med <- cfg$stage3$min_median

  tf <- file.path(p$processed, sprintf("miRNA_targets_validated_%s.csv", tis))
  if (!file.exists(tf)) stop("Stage 2 output not found: ", tf, " (run stage2 first)", call. = FALSE)
  targets <- utils::read.csv(tf, stringsAsFactors = FALSE)
  say("Validated interactions: ", nrow(targets), " across ",
      length(unique(targets$mature_mirna_id)), " miRNAs")

  ef <- expression_file %||% file.path(p$input, cfg$oncodb_table)
  if (!file.exists(ef)) stop("OncoDB expression table not found: ", ef, call. = FALSE)
  raw <- utils::read.csv(ef, stringsAsFactors = FALSE)
  names(raw) <- c("Gene", "FDR", "CancerMed", "NormalMed", "log2FC")
  expr <- raw |>
    dplyr::transmute(
      SYMBOL = .data$Gene,
      Adjusted_P_value = parse_oncodb_fdr(.data$FDR),
      FDR_censored = grepl("<", as.character(.data$FDR)),
      Cancer_expression = suppressWarnings(as.numeric(.data$CancerMed)),
      Normal_expression = suppressWarnings(as.numeric(.data$NormalMed)),
      Target_Logfold_Change = suppressWarnings(as.numeric(.data$log2FC)))
  say("Expression rows: ", nrow(expr), " | censored FDR: ", sum(expr$FDR_censored, na.rm = TRUE),
      " | with tumour median >= ", min_med, ": ",
      sum(expr$Cancer_expression >= min_med, na.rm = TRUE))

  merged   <- merge(targets, expr, by.x = "target_symbol", by.y = "SYMBOL")
  combined <- merged |>
    dplyr::filter(!is.na(.data$Cancer_expression), .data$Cancer_expression >= min_med)
  combined$SYMBOL <- combined$target_symbol

  say("Stage 3: ", nrow(combined), " miRNA-mRNA associations | ",
      length(unique(combined$mature_mirna_id)), " miRNAs | ",
      length(unique(combined$SYMBOL)), " genes")
  out <- file.path(p$processed, sprintf("miRNA_mRNA_expression_%s.csv", tis))
  utils::write.csv(combined, out, row.names = FALSE)
  invisible(combined)
}
