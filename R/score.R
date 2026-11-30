check_preset <- function(preset_name) {
  if (!preset_name %in% names(CANCER_HALLMARK_PRESETS)) {
    stop("Unknown preset: ", preset_name, ". Available: ",
         paste(names(CANCER_HALLMARK_PRESETS), collapse = ", "), call. = FALSE)
  }
  CANCER_HALLMARK_PRESETS[[preset_name]]
}

# Coverage and depth per miRNA (internal; see compute_therapeutic_index()).
coverage_depth <- function(enrichment_results, preset_name, significance_cutoff,
                           candidate_miRNAs) {
  weights  <- check_preset(preset_name)
  priority <- names(weights)[weights > 0]
  has_nlp  <- "neglog10p" %in% names(enrichment_results)

  scoring_input <- enrichment_results |>
    dplyr::mutate(
      hallmark = as.character(.data$Description),
      p_adj = as.numeric(.data$p.adjust),
      evidence = if (has_nlp) as.numeric(.data$neglog10p) else -log10(.data$p_adj))

  if (!is.null(candidate_miRNAs)) {
    scoring_input <- scoring_input |> dplyr::filter(.data$miRNA %in% candidate_miRNAs)
  }
  miRNA_pool <- if (!is.null(candidate_miRNAs)) candidate_miRNAs else unique(scoring_input$miRNA)

  per_mirna <- lapply(miRNA_pool, function(mir) {
    df   <- scoring_input[scoring_input$miRNA == mir, ]
    p_df <- df[df$hallmark %in% priority, ]
    w_p  <- weights[p_df$hallmark]

    coverage_score <- if (length(priority) == 0 || sum(weights[priority]) == 0) {
      0
    } else {
      sum(w_p[p_df$p_adj < significance_cutoff], na.rm = TRUE) / sum(weights[priority])
    }

    sig_p_df  <- p_df[p_df$p_adj < significance_cutoff, ]
    depth_raw <- if (nrow(sig_p_df) == 0) {
      0
    } else {
      stats::weighted.mean(sig_p_df$evidence, w = weights[sig_p_df$hallmark])
    }
    data.frame(miRNA = mir, coverage_score = coverage_score, depth_raw = depth_raw)
  })

  result <- do.call(rbind, per_mirna)
  rng <- range(result$depth_raw, na.rm = TRUE)
  result$depth_score <- if (diff(rng) == 0) {
    ifelse(result$depth_raw > 0, 1, 0)
  } else {
    (result$depth_raw - rng[1]) / diff(rng)
  }
  result$preset <- preset_name
  result
}

#' Breadth score: modest enrichment across many hallmarks
#'
#' A complementary path to the narrow coverage/depth test. Fisher's combined
#' statistic `-2 * sum(log(p))` is computed per miRNA over the preset's priority
#' hallmarks (raw p-values), then ranked against the *empirical* distribution of
#' that statistic across all miRNAs tested. This avoids Fisher's independence
#' assumption, which fails because hallmark gene sets overlap; the percentile is
#' relative to this dataset's background.
#'
#' @param enrichment_results Enrichment table (needs `Description`, `pvalue`, `miRNA`).
#' @param preset_name Entry of [CANCER_HALLMARK_PRESETS].
#' @param candidate_miRNAs Optional miRNAs to restrict the *returned* rows to;
#'   percentiles are always computed against the full background.
#' @param broad_percentile_cutoff Percentile above which a miRNA is `broadly_active`.
#' @return Data frame ordered by `breadth_percentile`.
#' @examples
#' compute_breadth_score(example_enrichment, "Ovarian")
#' @export
compute_breadth_score <- function(enrichment_results, preset_name = "Ovarian",
                                  candidate_miRNAs = NULL, broad_percentile_cutoff = 0.95) {
  weights  <- check_preset(preset_name)
  priority <- names(weights)[weights > 0]

  scoring_input <- enrichment_results |>
    dplyr::mutate(hallmark = as.character(.data$Description),
                  pvalue = as.numeric(.data$pvalue)) |>
    dplyr::filter(.data$hallmark %in% priority, !is.na(.data$pvalue))

  fisher_stats <- scoring_input |>
    dplyr::mutate(p_clamped = pmax(.data$pvalue, 1e-300)) |>
    dplyr::group_by(.data$miRNA) |>
    dplyr::summarise(n_hallmarks_tested = dplyr::n(),
                     fisher_stat = -2 * sum(log(.data$p_clamped)), .groups = "drop")

  ecdf_fn <- stats::ecdf(fisher_stats$fisher_stat)
  fisher_stats <- fisher_stats |>
    dplyr::mutate(breadth_percentile = ecdf_fn(.data$fisher_stat),
                  broadly_active = .data$breadth_percentile >= broad_percentile_cutoff,
                  preset = preset_name)

  if (!is.null(candidate_miRNAs)) {
    fisher_stats <- fisher_stats |> dplyr::filter(.data$miRNA %in% candidate_miRNAs)
  }
  fisher_stats[order(-fisher_stats$breadth_percentile), ]
}

#' Tier 1 therapeutic index: narrow core score plus a broad flag
#'
#' Two complementary views of how well a miRNA's targets cover the cancer
#' hallmarks, reported side by side rather than multiplied together:
#'
#' * **core score** = coverage x depth. *Coverage* is the weighted fraction of
#'   the preset's hallmarks that the targets significantly enrich; *depth* is the
#'   weighted mean `-log10(p.adjust)` of those, min-max scaled across miRNAs.
#' * **breadth** ([compute_breadth_score()]): modest enrichment spread across
#'   many hallmarks, which the narrow test scores as zero.
#'
#' `flagged_by` says which path(s) surfaced each miRNA.
#'
#' @param enrichment_results Output of [stage4_hallmarks()] (needs `Description`,
#'   `p.adjust`, `pvalue`, `miRNA`; uses `neglog10p` if present).
#' @param preset_name Entry of [CANCER_HALLMARK_PRESETS].
#' @param significance_cutoff Adjusted p-value cutoff for "significant".
#' @param candidate_miRNAs Optional miRNAs to restrict to.
#' @param broad_percentile_cutoff Percentile above which a miRNA is `broadly_active`.
#' @return Data frame ordered by `core_score` then `breadth_percentile`.
#' @examples
#' compute_therapeutic_index(example_enrichment, "Ovarian")
#' @export
compute_therapeutic_index <- function(enrichment_results, preset_name = "Ovarian",
                                      significance_cutoff = 0.05, candidate_miRNAs = NULL,
                                      broad_percentile_cutoff = 0.95) {
  cd <- coverage_depth(enrichment_results, preset_name, significance_cutoff, candidate_miRNAs)
  breadth <- compute_breadth_score(enrichment_results, preset_name, candidate_miRNAs,
                                   broad_percentile_cutoff) |>
    dplyr::select("miRNA", "n_hallmarks_tested", "fisher_stat", "breadth_percentile",
                  "broadly_active")

  result <- cd |>
    dplyr::left_join(breadth, by = "miRNA") |>
    dplyr::mutate(
      core_score = .data$coverage_score * .data$depth_score,
      flagged_by = dplyr::case_when(
        .data$core_score > 0 & .data$broadly_active ~ "both (narrow + broad)",
        .data$core_score > 0 ~ "narrow (concentrated)",
        .data$broadly_active ~ "broad only (missed by coverage/depth)",
        TRUE ~ "neither"))
  result[order(-result$core_score, -result$breadth_percentile), ]
}

#' Percentile rank scaled to the unit interval
#'
#' Average-ties rank rescaled so the minimum is 0 and the maximum 1 (that is,
#' between 0 and 1); `NA`s are kept as `NA`.
#'
#' @param x Numeric vector.
#' @return Numeric vector.
#' @examples
#' pct_rank(c(10, 20, 30))
#' @export
pct_rank <- function(x) {
  r <- rank(x, ties.method = "average", na.last = "keep")
  (r - 1) / (sum(!is.na(x)) - 1)
}

#' Add the unified score to a table of Tier 1 and Tier 2 evidence
#'
#' The single definition of the unified score, shared by [compute_unified_score()]
#' and [stage3_sensitivity()]:
#' `w_core * pct(core) + w_breadth * breadth_percentile + w_restoration *
#' pct(restoration) + w_survival * pct(-HR)`. Missing survival is imputed at the
#' neutral 0.5 percentile and flagged. Percentiles are taken within `df`.
#'
#' @param df Data frame with `core_score`, `breadth_percentile`,
#'   `restoration_direction_weighted` and `HR`.
#' @param weights Named list with `core`, `breadth`, `restoration`, `survival`
#'   (see `cfg$score$weights`).
#' @return `df` with `core_score_pct`, `restoration_pct`, `survival_pct_raw`,
#'   `survival_imputed`, `survival_pct` and `unified_score` added.
#' @examples
#' d <- data.frame(core_score = c(0.1, 0.5, 0.9), breadth_percentile = c(0.2, 0.9, 0.5),
#'                 restoration_direction_weighted = c(0.3, -0.2, 0.8), HR = c(0.8, NA, 1.4))
#' add_unified_score(d, list(core = 0.5, breadth = 0.3, restoration = 0.1, survival = 0.1))
#' @export
add_unified_score <- function(df, weights) {
  w <- weights
  df |>
    dplyr::mutate(
      core_score_pct   = pct_rank(.data$core_score),
      restoration_pct  = pct_rank(.data$restoration_direction_weighted),
      survival_pct_raw = pct_rank(-.data$HR),
      survival_imputed = is.na(.data$HR),
      survival_pct     = dplyr::coalesce(.data$survival_pct_raw, 0.5),
      unified_score = w$core * .data$core_score_pct + w$breadth * .data$breadth_percentile +
        w$restoration * .data$restoration_pct + w$survival * .data$survival_pct)
}

#' Locate the survival table for a tissue
#'
#' Resolution order: explicit `survival_file`; a table bundled with the package
#' (`cfg$survival_bundled`); then `<out_dir>/<cfg$survival_file>`.
#'
#' The bundled colorectal table (`survival_colorectal_tcga.csv`) is a
#' precomputed TCGA-COAD/READ Cox result (n = 572, 1,387 miRNAs). Ovarian
#' survival is read from the output of [tier2_survival()].
#'
#' @param cfg Configuration from [load_config()].
#' @param results_dir Directory holding the pipeline results.
#' @param survival_file Optional explicit path.
#' @return File path.
#' @examples
#' resolve_survival_file(load_config("colorectal"), tempdir())
#' @export
resolve_survival_file <- function(cfg, results_dir, survival_file = NULL) {
  if (!is.null(survival_file)) return(survival_file)
  if (!is.null(cfg$survival_bundled)) {
    return(system.file("extdata", cfg$survival_bundled, package = "mirnaTherapeutics",
                       mustWork = TRUE))
  }
  if (!is.null(cfg$survival_file)) return(file.path(results_dir, cfg$survival_file))
  stop("no survival table configured for tissue '", cfg$tissue,
       "'; pass `survival_file`", call. = FALSE)
}

#' Tier 1 + unified score
#'
#' Computes the Tier 1 index ([compute_therapeutic_index()]) from the hallmark
#' enrichment, then the unified score ([add_unified_score()]) with weights from
#' `cfg$score$weights` (default 0.5 / 0.3 / 0.1 / 0.1). Percentiles are taken
#' against the gated Stage 1 pool itself, so every miRNA scored is already
#' consistently down-regulated in tumour.
#'
#' @param cfg Configuration from [load_config()].
#' @param data_dir Data directory.
#' @param out_dir Results directory; reads and writes `<out_dir>/`.
#' @param survival_file Optional survival CSV (see [resolve_survival_file()]).
#' @param verbose Print progress messages.
#' @return The unified score table (invisibly). Writes
#'   `therapeutic_index_<tissue>.csv` and
#'   `unified_score_<tissue>.csv`.
#' @examples
#' \dontrun{
#' compute_unified_score(load_config("colorectal"), data_dir = "data")
#' }
#' @export
compute_unified_score <- function(cfg, data_dir, out_dir = NULL, survival_file = NULL,
                                  verbose = TRUE) {
  p   <- if (is.null(out_dir)) pipeline_paths(data_dir) else pipeline_paths(data_dir, out_dir)
  tis <- cfg$tissue
  dir.create(p$results, recursive = TRUE, showWarnings = FALSE)
  rd <- function(f) utils::read.csv(f, stringsAsFactors = FALSE)
  need <- function(f, hint) {
    if (!file.exists(f)) stop("not found: ", f, " (", hint, ")", call. = FALSE)
  }

  ef <- file.path(p$results, sprintf("hallmark_enrichment_%s.csv", tis))
  need(ef, "run stage4 first")
  rf <- file.path(p$results, sprintf("restoration_direction_%s.csv", tis))
  need(rf, "run restoration first")
  pf <- file.path(p$processed, sprintf("DE_miRNAs_filtered_%s.csv", tis))
  need(pf, "run stage1 first")
  sf <- resolve_survival_file(cfg, p$results, survival_file)
  need(sf, "survival table")

  enrichment <- rd(ef)
  if (verbose) {
    message("Enrichment: ", nrow(enrichment), " rows, ",
            length(unique(enrichment$miRNA)), " miRNAs | preset: ", cfg$hallmark_preset)
  }

  index <- compute_therapeutic_index(enrichment, preset_name = cfg$hallmark_preset,
                                     significance_cutoff = 0.05, candidate_miRNAs = NULL)
  utils::write.csv(index, file.path(p$results, sprintf("therapeutic_index_%s.csv", tis)),
                   row.names = FALSE)

  restoration <- rd(rf)
  survival    <- rd(sf)

  combined <- index |>
    dplyr::select("miRNA", "coverage_score", "depth_score", "core_score",
                  "n_hallmarks_tested", "breadth_percentile", "flagged_by") |>
    dplyr::left_join(restoration |>
                       dplyr::select("miRNA", "restoration_direction_weighted",
                                     "n_targets", "n_oncogene", "n_tsg"), by = "miRNA") |>
    dplyr::left_join(survival |>
                       dplyr::select("miRNA", "HR", "HR_lower", "HR_upper",
                                     survival_p = "p_value", n_survival = "n"), by = "miRNA") |>
    add_unified_score(cfg$score$weights) |>
    dplyr::arrange(dplyr::desc(.data$unified_score)) |>
    dplyr::mutate(rank_unified = dplyr::row_number(),
                  rank_core_only = rank(-.data$core_score, ties.method = "min"),
                  n_background = dplyr::n()) |>
    dplyr::select("miRNA", "unified_score", "rank_unified", "n_background", "rank_core_only",
                  "coverage_score", "depth_score", "core_score", "core_score_pct",
                  "n_hallmarks_tested", "breadth_percentile",
                  "restoration_direction_weighted", "restoration_pct", "n_targets",
                  "n_oncogene", "n_tsg", "HR", "HR_lower", "HR_upper", "survival_p",
                  "n_survival", "survival_pct", "survival_imputed", "flagged_by")

  stage1 <- rd(pf) |>
    dplyr::select("miRNA", "n_datasets", "n_sig_down", "n_sig_up", "median_lfc",
                  "combined_z", "combined_fdr", "datasets")
  combined <- combined |> dplyr::left_join(stage1, by = "miRNA")

  utils::write.csv(combined, file.path(p$results, sprintf("unified_score_%s.csv", tis)),
                   row.names = FALSE)
  if (verbose) {
    message("Tier 1 scored: ", nrow(index), " miRNAs | unified score written (",
            nrow(combined), ")")
    cand <- combined[combined$miRNA %in% unlist(cfg$candidates),
                     c("rank_unified", "miRNA", "unified_score")]
    if (nrow(cand)) {
      message("Candidates:")
      print(cand, row.names = FALSE, digits = 3)
    }
  }
  invisible(combined)
}
