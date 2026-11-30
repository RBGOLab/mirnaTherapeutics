#' Download TCGA miRNA-seq and clinical data from the GDC
#'
#' For each project in `cfg$tcga_projects`, downloads open-access miRNA
#' Expression Quantification files and the clinical table into `gdc_dir`, in the
#' layout [tier2_survival()] reads:
#' `<gdc_dir>/GDCdata/<project>/Transcriptome_Profiling/...`,
#' `<gdc_dir>/<project>_mirna_manifest.csv`, `<gdc_dir>/<project>_clinical.csv`.
#'
#' Keep `gdc_dir` **outside** cloud-synced folders: on-demand sync corrupts large
#' many-file trees. Needs network access and the TCGAbiolinks package.
#'
#' @param cfg Configuration from [load_config()].
#' @param gdc_dir Cache directory.
#' @param verbose Print progress messages.
#' @return The manifest data frame (all projects), invisibly.
#' @examples
#' \dontrun{
#' tcga_download(load_config("ovarian"), gdc_dir = "~/GDCdata_OV")  # network; ~30 MB
#' }
#' @export
tcga_download <- function(cfg, gdc_dir, verbose = TRUE) {
  need_pkg("TCGAbiolinks")
  dir.create(gdc_dir, recursive = TRUE, showWarnings = FALSE)
  out <- lapply(unlist(cfg$tcga_projects), function(proj) {
    if (verbose) message("== querying GDC for ", proj, " miRNA-Seq ==")
    q <- TCGAbiolinks::GDCquery(project = proj, data.category = "Transcriptome Profiling",
                                data.type = "miRNA Expression Quantification",
                                experimental.strategy = "miRNA-Seq")
    res <- TCGAbiolinks::getResults(q)
    if (verbose) message("files returned: ", nrow(res))
    TCGAbiolinks::GDCdownload(q, directory = file.path(gdc_dir, "GDCdata"), files.per.chunk = 50)
    utils::write.csv(res, file.path(gdc_dir, sprintf("%s_mirna_manifest.csv", proj)),
                     row.names = FALSE)
    clin <- TCGAbiolinks::GDCquery_clinic(proj, "clinical")
    utils::write.csv(clin, file.path(gdc_dir, sprintf("%s_clinical.csv", proj)), row.names = FALSE)
    res
  })
  invisible(dplyr::bind_rows(out))
}

#' Map a mature miRNA ID to a regular expression over precursor IDs
#'
#' GDC quantification files are precursor-level (`hsa-mir-21`), whereas the
#' pipeline works with mature IDs (`hsa-miR-21-5p`). Numbered paralogues
#' (`hsa-mir-29b-1`, `-2`) are matched; `hsa-mir-548d` is special-cased.
#'
#' @param mature_id Mature miRNA ID.
#' @return A regular expression string.
#' @examples
#' grepl(mature_to_precursor_pattern("hsa-miR-29b-3p"),
#'       c("hsa-mir-29b-1", "hsa-mir-29b-2", "hsa-mir-29a"))
#' @export
mature_to_precursor_pattern <- function(mature_id) {
  base <- tolower(sub("-(5p|3p)$", "", mature_id))
  overrides <- list("hsa-mir-548d" = "^hsa-mir-548d[12]$")
  if (!is.null(overrides[[base]])) return(overrides[[base]])
  paste0("^", base, "(-[0-9]+)?$")
}

#' Cox hazard ratio for one miRNA (median split)
#'
#' Tumours are split at the median CPM into High / Low; `HR` is High vs Low.
#' Restoration candidates are down-regulated in tumour, so `HR < 1` is the
#' hypothesis-consistent result. Returns `NA`s when fewer than 20 usable
#' patients, no CPM variation, or the model fails.
#'
#' @param cpm_df Data frame with `case_id` and `cpm` (one row per patient).
#' @param clinical Data frame with `case_id`, `vital_status` (1 = dead) and
#'   `survival_days`.
#' @param mir miRNA label for the output row.
#' @return One-row data frame: `miRNA, n, HR, HR_lower, HR_upper, p_value`.
#' @examples
#' set.seed(1)
#' n <- 200
#' cpm <- stats::runif(n)
#' time <- stats::rexp(n, rate = ifelse(cpm >= stats::median(cpm), 0.5, 2)) * 100
#' clin <- data.frame(case_id = paste0("c", seq_len(n)), vital_status = 1, survival_days = time)
#' cox_median_split(data.frame(case_id = clin$case_id, cpm = cpm), clin, "hsa-miR-example")
#' @export
cox_median_split <- function(cpm_df, clinical, mir) {
  need_pkg("survival")
  na_row <- data.frame(miRNA = mir, n = nrow(cpm_df), HR = NA_real_,
                       HR_lower = NA_real_, HR_upper = NA_real_, p_value = NA_real_)
  if (nrow(cpm_df) < 20) return(na_row)
  m <- dplyr::inner_join(cpm_df, clinical, by = "case_id")
  if (nrow(m) < 20 || length(unique(m$cpm)) < 2) return(na_row)
  m$group <- factor(ifelse(m$cpm >= stats::median(m$cpm), "High", "Low"), levels = c("Low", "High"))
  cox <- tryCatch(survival::coxph(survival::Surv(survival_days, vital_status) ~ group, data = m),
                  error = function(e) NULL)
  if (is.null(cox)) return(na_row)
  s <- summary(cox)
  data.frame(miRNA = mir, n = nrow(m),
             HR = round(s$coefficients["groupHigh", "exp(coef)"], 3),
             HR_lower = round(s$conf.int["groupHigh", "lower .95"], 3),
             HR_upper = round(s$conf.int["groupHigh", "upper .95"], 3),
             p_value = round(s$coefficients["groupHigh", "Pr(>|z|)"], 4))
}

#' Tier 2b: survival validation against TCGA clinical outcomes
#'
#' Primary-tumour samples only; each mature miRNA is the sum of its precursor
#' IDs' reads-per-million; median split; Cox proportional hazards; HR with 95%
#' CI. Runs the same method for any tissue, using `cfg$tcga_projects`. Also
#' runs a small tumour-vs-normal directional check for `cfg$candidates` when the
#' cohort has at least 3 solid-tissue normals (a sanity check only, not a DE
#' result the scoring depends on).
#'
#' Note the unified score does not automatically use this output: the colorectal
#' config points at a bundled precomputed table. Pass the file
#' written here to [compute_unified_score()] via `survival_file` to use it.
#'
#' @param cfg Configuration from [load_config()].
#' @param data_dir Data directory; reads the Stage 1 pool and writes
#'   `processed/<tissue>_tcga_mirna_expr_long.rds` and
#'   `processed/<tissue>_tcga_clinical_survival.csv`.
#' @param gdc_dir GDC cache (see [tcga_download()]).
#' @param out_dir Results directory; outputs go to `<out_dir>/`.
#' @param extra_mirnas Additional miRNAs to score beyond the Stage 1 pool.
#' @param verbose Print progress messages.
#' @return The survival table (invisibly), written to
#'   `survival_validation_<tissue>.csv`; the tumour-vs-normal check
#'   (if any) goes to `candidate_tumour_vs_normal_<tissue>.csv`.
#' @examples
#' \dontrun{
#' tier2_survival(load_config("ovarian"), data_dir = "data", gdc_dir = "~/GDCdata_OV")
#' }
#' @export
tier2_survival <- function(cfg, data_dir, gdc_dir, out_dir = NULL, extra_mirnas = NULL,
                           verbose = TRUE) {
  need_pkg("survival")
  p   <- if (is.null(out_dir)) pipeline_paths(data_dir) else pipeline_paths(data_dir, out_dir)
  tis <- cfg$tissue
  say <- function(...) if (verbose) message(...)
  dir.create(p$results, recursive = TRUE, showWarnings = FALSE)
  projects <- unlist(cfg$tcga_projects)

  gated <- utils::read.csv(file.path(p$processed, sprintf("DE_miRNAs_filtered_%s.csv", tis)),
                           stringsAsFactors = FALSE)
  all_mirnas <- union(gated$miRNA, extra_mirnas)
  say("Survival validation (", tis, ") for ", length(all_mirnas), " miRNAs")

  rd <- function(f) {
    if (!file.exists(f)) stop("GDC file not found: ", f, " (see tcga_download())", call. = FALSE)
    utils::read.csv(f, stringsAsFactors = FALSE)
  }
  manifest <- dplyr::bind_rows(lapply(projects, function(pr)
    rd(file.path(gdc_dir, paste0(pr, "_mirna_manifest.csv"))) |>
      dplyr::transmute(project = pr, .data$file_id, .data$file_name,
                       case_id = .data$cases.submitter_id, .data$sample_type)))
  say("miRNA files: ", nrow(manifest))

  clinical <- dplyr::bind_rows(lapply(projects, function(pr)
    rd(file.path(gdc_dir, paste0(pr, "_clinical.csv"))) |>
      dplyr::transmute(case_id = .data$submitter_id, vital_status_raw = .data$vital_status,
                       .data$days_to_death, .data$days_to_last_follow_up))) |>
    dplyr::filter(.data$vital_status_raw %in% c("Alive", "Dead")) |>
    dplyr::transmute(.data$case_id,
                     vital_status = ifelse(.data$vital_status_raw == "Dead", 1, 0),
                     survival_days = dplyr::coalesce(.data$days_to_death,
                                                     .data$days_to_last_follow_up)) |>
    dplyr::filter(!is.na(.data$survival_days), .data$survival_days > 0) |>
    dplyr::distinct(.data$case_id, .keep_all = TRUE)
  say("Clinical records usable: ", nrow(clinical))
  utils::write.csv(clinical, file.path(p$processed, sprintf("%s_tcga_clinical_survival.csv", tis)),
                   row.names = FALSE)

  file_path <- function(i) file.path(gdc_dir, "GDCdata", manifest$project[[i]],
                                     "Transcriptome_Profiling", "miRNA_Expression_Quantification",
                                     manifest$file_id[[i]], manifest$file_name[[i]])

  # resolve mature -> precursor IDs once against the platform vocabulary
  patterns <- stats::setNames(vapply(all_mirnas, mature_to_precursor_pattern, character(1)),
                              all_mirnas)
  vocab <- utils::read.delim(file_path(1), stringsAsFactors = FALSE)$miRNA_ID
  precursor_map <- dplyr::bind_rows(lapply(all_mirnas, function(m) {
    ids <- vocab[grepl(patterns[[m]], vocab)]
    if (!length(ids)) return(NULL)
    data.frame(miRNA = m, miRNA_ID = ids, stringsAsFactors = FALSE)
  }))
  keep_ids <- unique(precursor_map$miRNA_ID)
  say("Resolved ", length(unique(precursor_map$miRNA)), " of ", length(all_mirnas),
      " miRNAs to ", length(keep_ids), " precursor IDs")

  say("Reading ", nrow(manifest), " quantification files...")
  expr_long <- dplyr::bind_rows(lapply(seq_len(nrow(manifest)), function(i) {
    fp <- file_path(i)
    if (!file.exists(fp)) return(NULL)
    q <- utils::read.delim(fp, stringsAsFactors = FALSE)
    hit <- q[q$miRNA_ID %in% keep_ids,
             c("miRNA_ID", "read_count", "reads_per_million_miRNA_mapped")]
    if (!nrow(hit)) return(NULL)
    hit$case_id <- manifest$case_id[[i]]
    hit$sample_type <- manifest$sample_type[[i]]
    hit
  })) |>
    dplyr::inner_join(precursor_map, by = "miRNA_ID", relationship = "many-to-many")
  say("Expression records: ", nrow(expr_long))
  saveRDS(expr_long, file.path(p$processed, sprintf("%s_tcga_mirna_expr_long.rds", tis)))

  tumour <- expr_long |> dplyr::filter(.data$sample_type == "Primary Tumor")
  say("Fitting Cox models...")
  surv <- dplyr::bind_rows(lapply(all_mirnas, function(mir) {
    df <- tumour |>
      dplyr::filter(.data$miRNA == mir) |>
      dplyr::group_by(.data$case_id) |>
      dplyr::summarise(cpm = sum(.data$reads_per_million_miRNA_mapped), .groups = "drop")
    cox_median_split(df, clinical, mir)
  }))
  utils::write.csv(surv, file.path(p$results, sprintf("survival_validation_%s.csv", tis)),
                   row.names = FALSE)
  say("Survival: ", sum(!is.na(surv$HR)), " of ", nrow(surv), " miRNAs scored")

  # directional tumour-vs-normal sanity check for the named candidates
  tn <- dplyr::bind_rows(lapply(unlist(cfg$candidates), function(mir) {
    d <- expr_long |>
      dplyr::filter(.data$miRNA == mir,
                    .data$sample_type %in% c("Primary Tumor", "Solid Tissue Normal")) |>
      dplyr::group_by(.data$case_id, .data$sample_type) |>
      dplyr::summarise(cpm = sum(.data$reads_per_million_miRNA_mapped), .groups = "drop")
    t_v <- d$cpm[d$sample_type == "Primary Tumor"]
    n_v <- d$cpm[d$sample_type == "Solid Tissue Normal"]
    if (length(n_v) < 3 || length(t_v) < 3) return(NULL)
    w <- stats::wilcox.test(t_v, n_v)
    data.frame(miRNA = mir, n_tumour = length(t_v), n_normal = length(n_v),
               median_tumour_cpm = round(stats::median(t_v), 1),
               median_normal_cpm = round(stats::median(n_v), 1),
               log2FC_tumour_vs_normal = round(log2((stats::median(t_v) + 1) /
                                                      (stats::median(n_v) + 1)), 3),
               wilcox_p = signif(w$p.value, 3))
  }))
  if (nrow(tn)) {
    utils::write.csv(tn, file.path(p$results, sprintf("candidate_tumour_vs_normal_%s.csv", tis)),
                     row.names = FALSE)
  }
  invisible(surv)
}
