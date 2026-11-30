#' Stage 1: build the DE-miRNA candidate pool from dbDEMC
#'
#' Amalgamates independent tumour-vs-normal miRNA profiling datasets and gates
#' for consistently down-regulated miRNAs (restoration candidates).
#'
#' Inclusion (experiment level): Homo sapiens; `ExperimentalDesign` equal to the
#' configured design ("cancer vs normal"); no cell line. Records are collapsed to
#' one per (miRNA, SourceDataID) -- the experiment with the largest sample size
#' -- so each independent dataset gives one vote. Across datasets, signed
#' z-scores are combined by Stouffer's method (weights `sqrt(n)`) and
#' BH-adjusted.
#'
#' Gate: `n_datasets >= min_datasets`, `median_lfc < logfc_down`,
#' `combined_z < 0`, `combined_fdr < padj`, and `n_sig_down >= n_sig_up`
#' (direction consensus -- excludes miRNAs that are up in tumour).
#'
#' @param cfg Configuration from [load_config()].
#' @param data_dir Directory holding `reference/dbDEMC/*.tsv`; `input/` and
#'   `processed/` are written beneath it.
#' @param out_dir Directory for provenance output. Default mirrors the project
#'   layout (`data_dir/../results`).
#' @param verbose Print progress messages.
#' @return A list with `amalgamated`, `gated`, `perdataset`, `used`, `excluded`
#'   and the `files` written.
#' @examples
#' d <- example_data_dir()
#' res <- stage1_build_de_mirnas(load_config("ovarian"), d,
#'                               out_dir = file.path(d, "results"), verbose = FALSE)
#' res$gated$miRNA
#' res$excluded[, c("ExperimentID", "exclusion_reason")]
#' @export
stage1_build_de_mirnas <- function(cfg, data_dir, out_dir = NULL, verbose = TRUE) {
  p <- if (is.null(out_dir)) pipeline_paths(data_dir) else pipeline_paths(data_dir, out_dir)
  for (d in c(p$input, p$processed, p$prov)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  s1  <- cfg$stage1
  tis <- cfg$tissue
  say <- function(...) if (verbose) message(...)

  ref <- file.path(p$reference, "dbDEMC")
  mirexp   <- readr::read_tsv(file.path(ref, "dbDEMC_MiRExpAll.tsv"),   show_col_types = FALSE)
  expmeta  <- readr::read_tsv(file.path(ref, "dbDEMC_experiments.tsv"), show_col_types = FALSE)
  datasets <- readr::read_tsv(file.path(ref, "dbDEMC_datasets.tsv"),    show_col_types = FALSE)

  res <- stage1_compute(mirexp, expmeta, datasets, cfg)

  f <- list(
    used       = file.path(p$prov, sprintf("experiments_used_%s.csv", tis)),
    excluded   = file.path(p$prov, sprintf("experiments_excluded_%s.csv", tis)),
    perdataset = file.path(p$input, sprintf("DE_miRNAs_%s_perdataset.csv", tis)),
    amalgamated = file.path(p$input, sprintf("DE_miRNAs_%s.csv", tis)),
    gated      = file.path(p$processed, sprintf("DE_miRNAs_filtered_%s.csv", tis))
  )
  readr::write_csv(res$used,        f$used)
  readr::write_csv(res$excluded,    f$excluded)
  readr::write_csv(res$perdataset,  f$perdataset)
  readr::write_csv(res$amalgamated, f$amalgamated)
  readr::write_csv(res$gated,       f$gated)

  say("Experiments included: ", nrow(res$used), " from ",
      dplyr::n_distinct(res$used$SourceDataID), " independent datasets")
  say("Experiments excluded: ", nrow(res$excluded))
  say("Amalgamated miRNAs: ", nrow(res$amalgamated))
  say("Stage 1 gated candidate pool: ", nrow(res$gated))

  res$files <- unlist(f)
  invisible(res)
}

#' Pure computation behind [stage1_build_de_mirnas()]
#'
#' Separated from file I/O so it can be unit-tested on small fixtures.
#'
#' @param mirexp dbDEMC per-miRNA expression records.
#' @param expmeta dbDEMC experiment metadata.
#' @param datasets dbDEMC dataset metadata.
#' @param cfg Configuration from [load_config()].
#' @return A list with `used`, `excluded`, `perdataset`, `amalgamated`, `gated`.
#' @examples
#' ref <- file.path(example_data_dir(), "reference", "dbDEMC")
#' rd <- function(f) utils::read.delim(file.path(ref, f))
#' res <- stage1_compute(rd("dbDEMC_MiRExpAll.tsv"), rd("dbDEMC_experiments.tsv"),
#'                       rd("dbDEMC_datasets.tsv"), load_config("ovarian"))
#' res$amalgamated[, c("miRNA", "n_datasets", "n_sig_down", "n_sig_up", "median_lfc")]
#' @export
stage1_compute <- function(mirexp, expmeta, datasets, cfg) {
  s1 <- cfg$stage1
  is_null_like <- function(x) is.na(x) | x %in% c("null", "NULL", "")

  cand <- expmeta |>
    dplyr::filter(.data$CancerType %in% cfg$dbdemc_cancer_types,
                  .data$Species == "Homo sapiens") |>
    dplyr::left_join(
      datasets |>
        dplyr::select("SourceDataID", "GEOplatform", "Instrument", "PubmedID") |>
        dplyr::distinct(.data$SourceDataID, .keep_all = TRUE),
      by = "SourceDataID") |>
    dplyr::mutate(
      n_total    = .data$NumberOfCase + .data$NumberOfControl,
      ok_design  = .data$ExperimentalDesign == s1$experimental_design,
      ok_tissue  = is_null_like(.data$Cellline),
      ok_breadth = .data$miRNAcount >= s1$min_mirna_count,
      included   = .data$ok_design & .data$ok_tissue & .data$ok_breadth,
      exclusion_reason = dplyr::case_when(
        !.data$ok_design  ~ paste0("design = '", .data$ExperimentalDesign,
                                   "' (not tumour vs normal tissue)"),
        !.data$ok_tissue  ~ paste0("cell-line contrast (", .data$Cellline, ")"),
        !.data$ok_breadth ~ paste0("assays only ", .data$miRNAcount, " miRNAs (< ",
                                   s1$min_mirna_count, ")"),
        TRUE ~ NA_character_))

  used <- cand |>
    dplyr::filter(.data$included) |>
    dplyr::select("ExperimentID", "SourceDataID", "CancerType", "CancerSubtype",
                  "ExperimentalDesign", "SampleCase", "SampleControl",
                  "NumberOfCase", "NumberOfControl", "n_total", "miRNAcount",
                  "numberUp", "numberDown", "QuantificationSoftware",
                  "GEOplatform", "Instrument", "PubmedID") |>
    dplyr::arrange(.data$SourceDataID, .data$ExperimentID)

  excluded <- cand |>
    dplyr::filter(!.data$included) |>
    dplyr::select("ExperimentID", "SourceDataID", "CancerType", "ExperimentalDesign",
                  "Cellline", "NumberOfCase", "NumberOfControl", "miRNAcount",
                  "GEOplatform", "Instrument", "PubmedID", "exclusion_reason") |>
    dplyr::arrange(.data$exclusion_reason, .data$SourceDataID)

  if (!nrow(used)) {
    warning("no dbDEMC experiments met the inclusion criteria for cancer type(s): ",
            paste(shQuote(cfg$dbdemc_cancer_types), collapse = ", "),
            " (check `dbdemc_cancer_types` spelling against dbDEMC_experiments.tsv)",
            call. = FALSE)
  }

  rec <- mirexp |>
    dplyr::filter(.data$ExperimentID %in% used$ExperimentID,
                  .data$Species == "Homo sapiens", grepl("^hsa-", .data$miRBaseID),
                  !is.na(.data$logFC), !is.na(.data$Pvalue)) |>
    dplyr::left_join(used |> dplyr::select("ExperimentID", "NumberOfCase",
                                           "NumberOfControl", "n_total"),
                     by = "ExperimentID") |>
    dplyr::transmute(miRNA = .data$miRBaseID, .data$ExperimentID, .data$SourceDataID,
                     .data$n_total,
                     logFC   = as.numeric(.data$logFC),
                     pvalue  = as.numeric(.data$Pvalue),
                     padj    = as.numeric(.data$adjPvalue),
                     AveExpr = as.numeric(.data$AveExpr))

  # one record per (miRNA, independent dataset): the largest experiment
  perdataset <- rec |>
    dplyr::group_by(.data$miRNA, .data$SourceDataID) |>
    dplyr::arrange(dplyr::desc(.data$n_total), .data$pvalue, .by_group = TRUE) |>
    dplyr::slice(1) |>
    dplyr::ungroup()

  amalgamated <- perdataset |>
    dplyr::mutate(
      p_safe = pmin(pmax(.data$pvalue, .Machine$double.xmin), 1 - 1e-16),
      z = sign(.data$logFC) * stats::qnorm(.data$p_safe / 2, lower.tail = FALSE),
      w = sqrt(.data$n_total)) |>
    dplyr::group_by(.data$miRNA) |>
    dplyr::summarise(
      n_datasets  = dplyr::n(),
      datasets    = paste(sort(unique(.data$SourceDataID)), collapse = ";"),
      experiments = paste(sort(unique(.data$ExperimentID)), collapse = ";"),
      n_sig_down  = sum(.data$logFC < s1$logfc_down & .data$padj < s1$sig_padj, na.rm = TRUE),
      n_sig_up    = sum(.data$logFC > s1$logfc_up   & .data$padj < s1$sig_padj, na.rm = TRUE),
      median_lfc  = stats::median(.data$logFC),
      min_lfc     = suppressWarnings(min(.data$logFC)),
      max_lfc     = suppressWarnings(max(.data$logFC)),
      baseMean    = stats::median(.data$AveExpr, na.rm = TRUE),
      combined_z  = sum(.data$w * .data$z) / sqrt(sum(.data$w^2)),
      .groups = "drop") |>
    dplyr::mutate(combined_p   = 2 * stats::pnorm(-abs(.data$combined_z)),
                  combined_fdr = stats::p.adjust(.data$combined_p, method = "BH")) |>
    dplyr::arrange(.data$combined_z)

  gated <- amalgamated |>
    dplyr::filter(.data$n_datasets >= s1$min_datasets,
                  .data$median_lfc < s1$logfc_down,
                  .data$combined_z < 0, .data$combined_fdr < s1$padj,
                  .data$n_sig_down >= .data$n_sig_up)

  list(used = used, excluded = excluded, perdataset = perdataset,
       amalgamated = amalgamated, gated = gated)
}
