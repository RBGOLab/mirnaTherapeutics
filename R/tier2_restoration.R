#' Tier 2a: weighted restoration direction
#'
#' Classifies each miRNA's validated targets against COSMIC Cancer Gene Census
#' (CGC) oncogene / tumour-suppressor lists, weights each target by
#' (a) miRTarBase support confidence and (b) how dysregulated it is in the
#' matched tumour (OncoDB), and summarises
#' `(onco_w - tsg_w) / (onco_w + tsg_w)` per miRNA.
#'
#' Sign convention: `+1` = targets skew toward **oncogenes** (favourable for
#' restoration); `-1` = toward **tumour suppressors** (unfavourable). Targets
#' with no usable OncoDB evidence get a small fallback weight; censored OncoDB
#' q-values are handled by [parse_oncodb_fdr()].
#'
#' The CGC lists are COSMIC data and are not bundled: place
#' `cosmic_cgc_oncogenes.txt` and `cosmic_cgc_tumor_suppressors.txt`
#' (comma-separated gene symbols) in `<data_dir>/reference/`.
#'
#' @param cfg Configuration from [load_config()].
#' @param data_dir Data directory.
#' @param out_dir Results directory; outputs go to `<out_dir>/`.
#' @param expression_file Optional explicit OncoDB CSV path.
#' @param verbose Print progress messages.
#' @return The restoration table (invisibly). Writes
#'   `restoration_direction_<tissue>.csv` and
#'   `weighted_target_evidence_<tissue>.csv`.
#' @examples
#' \dontrun{
#' # needs the COSMIC CGC lists in data/reference/
#' tier2_restoration(load_config("ovarian"), data_dir = "data")
#' }
#' @export
tier2_restoration <- function(cfg, data_dir, out_dir = NULL, expression_file = NULL,
                              verbose = TRUE) {
  p   <- if (is.null(out_dir)) pipeline_paths(data_dir) else pipeline_paths(data_dir, out_dir)
  tis <- cfg$tissue
  dir.create(p$results, recursive = TRUE, showWarnings = FALSE)
  t2 <- cfg$tier2
  cw <- t2$confidence_weights

  read_gene_list <- function(f) {
    if (!file.exists(f)) stop("CGC gene list not found: ", f,
                              " (COSMIC data; see ?tier2_restoration)", call. = FALSE)
    trimws(unlist(strsplit(readLines(f, warn = FALSE), ",\\s*")))
  }
  cgc_tsg  <- read_gene_list(file.path(p$reference, "cosmic_cgc_tumor_suppressors.txt"))
  cgc_onco <- read_gene_list(file.path(p$reference, "cosmic_cgc_oncogenes.txt"))
  if (verbose) message("COSMIC CGC: ", length(cgc_tsg), " TSGs, ", length(cgc_onco), " oncogenes")

  confidence_weight <- function(s) {
    dplyr::case_when(s == "Functional MTI" ~ cw$high,
                     s == "Functional MTI (Weak)" ~ cw$medium,
                     TRUE ~ cw$low)
  }

  all_mirnas <- utils::read.csv(file.path(p$processed, sprintf("DE_miRNAs_filtered_%s.csv", tis)),
                                stringsAsFactors = FALSE)$miRNA

  targets <- utils::read.csv(file.path(p$processed, sprintf("miRNA_targets_validated_%s.csv", tis)),
                             stringsAsFactors = FALSE) |>
    dplyr::filter(.data$mature_mirna_id %in% all_mirnas,
                  !.data$support_type %in% c("Non-Functional MTI", "Non-Functional MTI (Weak)")) |>
    dplyr::mutate(conf_w = confidence_weight(.data$support_type)) |>
    dplyr::group_by(miRNA = .data$mature_mirna_id, SYMBOL = .data$target_symbol) |>
    dplyr::summarise(conf_weight = max(.data$conf_w), n_records = dplyr::n(), .groups = "drop")

  ef  <- expression_file %||% file.path(p$input, cfg$oncodb_table)
  if (!file.exists(ef)) stop("OncoDB expression table not found: ", ef, call. = FALSE)
  raw <- utils::read.csv(ef, stringsAsFactors = FALSE)
  names(raw) <- c("Gene", "FDR", "CancerMed", "NormalMed", "log2FC")
  ex <- raw |>
    dplyr::transmute(SYMBOL = .data$Gene, fdr_p = parse_oncodb_fdr(.data$FDR),
                     log2fc = suppressWarnings(as.numeric(.data$log2FC)))

  wt <- targets |>
    dplyr::left_join(ex, by = "SYMBOL") |>
    dplyr::mutate(
      expr_evidence = ifelse(is.na(.data$fdr_p) | is.na(.data$log2fc), t2$fallback_weight,
                             abs(.data$log2fc) *
                               pmin(-log10(pmax(.data$fdr_p, 1e-300)), t2$neglog10_fdr_cap)),
      final_weight = .data$conf_weight * .data$expr_evidence,
      gene_class = dplyr::case_when(
        .data$SYMBOL %in% cgc_tsg & .data$SYMBOL %in% cgc_onco ~ "Dual-role",
        .data$SYMBOL %in% cgc_tsg  ~ "Tumor suppressor",
        .data$SYMBOL %in% cgc_onco ~ "Oncogene",
        TRUE ~ "Unclassified"))

  restoration <- wt |>
    dplyr::group_by(.data$miRNA) |>
    dplyr::summarise(
      n_targets  = dplyr::n(),
      n_oncogene = sum(.data$gene_class == "Oncogene"),
      n_tsg      = sum(.data$gene_class == "Tumor suppressor"),
      onco_weight = sum(.data$final_weight[.data$gene_class == "Oncogene"]),
      tsg_weight  = sum(.data$final_weight[.data$gene_class == "Tumor suppressor"]),
      .groups = "drop") |>
    dplyr::mutate(restoration_direction_weighted = ifelse(
      .data$onco_weight + .data$tsg_weight == 0, 0,
      (.data$onco_weight - .data$tsg_weight) / (.data$onco_weight + .data$tsg_weight))) |>
    dplyr::right_join(data.frame(miRNA = all_mirnas), by = "miRNA") |>
    dplyr::mutate(restoration_direction_weighted =
                    dplyr::coalesce(.data$restoration_direction_weighted, 0))

  utils::write.csv(restoration, file.path(p$results, sprintf("restoration_direction_%s.csv", tis)),
                   row.names = FALSE)
  utils::write.csv(wt, file.path(p$results, sprintf("weighted_target_evidence_%s.csv", tis)),
                   row.names = FALSE)
  if (verbose) message("Restoration scored for ", nrow(restoration), " miRNAs | median direction: ",
                       round(stats::median(restoration$restoration_direction_weighted), 3))
  invisible(restoration)
}
