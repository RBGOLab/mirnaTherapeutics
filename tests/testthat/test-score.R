test_that("parse_oncodb_fdr handles censored q-values", {
  expect_equal(parse_oncodb_fdr(c("q<=9.5e-20", "2.30E-20", "q<0.001", " 0.05 ")),
               c(9.5e-20, 2.3e-20, 0.001, 0.05))
  expect_true(is.na(parse_oncodb_fdr("not a number")))
  expect_equal(parse_oncodb_fdr(1e-5), 1e-5)
})

test_that("pct_rank spans 0 to 1 and keeps NA", {
  expect_equal(pct_rank(c(10, 20, 30)), c(0, 0.5, 1))
  expect_equal(pct_rank(c(1, 1, 3)), c(0.25, 0.25, 1))
  expect_equal(pct_rank(c(5, NA, 1)), c(1, NA, 0))
})

# Enrichment fixture over the Ovarian preset's ten hallmarks.
make_enrichment <- function() {
  hm <- names(CANCER_HALLMARK_PRESETS$Ovarian)
  mk <- function(mir, padj, pval, ratio = "10/100") {
    data.frame(miRNA = mir, Description = hm, p.adjust = padj, pvalue = pval,
               GeneRatio = ratio, neglog10p = -log10(padj), stringsAsFactors = FALSE)
  }
  rbind(
    mk("strong", 1e-6, 1e-7, "30/100"),                     # narrow, strong
    mk("flat", 0.5, 0.05),                                  # nothing significant
    mk("broad", c(rep(0.2, 9), 0.2), c(rep(1e-3, 10)))      # modest everywhere
  )
}

test_that("breadth score ranks against the empirical background", {
  b <- compute_breadth_score(make_enrichment(), "Ovarian")
  expect_equal(nrow(b), 3)
  expect_true(all(b$breadth_percentile > 0 & b$breadth_percentile <= 1))
  top <- b$miRNA[which.max(b$fisher_stat)]
  expect_equal(top, "strong")
  expect_equal(b$breadth_percentile[b$miRNA == top], 1)
})

test_that("the index flags narrow vs broad evidence and orders by core score", {
  ix <- compute_therapeutic_index(make_enrichment(), "Ovarian", broad_percentile_cutoff = 0.6)
  expect_equal(ix$miRNA[1], "strong")
  expect_gt(ix$core_score[ix$miRNA == "strong"], 0)
  expect_equal(ix$core_score[ix$miRNA == "flat"], 0)
  expect_equal(ix$flagged_by[ix$miRNA == "flat"], "neither")
  expect_match(ix$flagged_by[ix$miRNA == "strong"], "narrow|both")
  expect_equal(ix$flagged_by[ix$miRNA == "broad"], "broad only (missed by coverage/depth)")
})

test_that("coverage is the weighted share of significant hallmarks", {
  ix <- compute_therapeutic_index(make_enrichment(), "Ovarian")
  expect_equal(ix$coverage_score[ix$miRNA == "strong"], 1)   # all ten significant
  expect_equal(ix$coverage_score[ix$miRNA == "flat"], 0)
})

test_that("an unknown preset errors with the available choices", {
  expect_error(compute_therapeutic_index(make_enrichment(), "Nope"), "Unknown preset.*Ovarian")
})

test_that("unified score uses configured weights and imputes missing survival", {
  d <- withr::local_tempdir()
  res <- file.path(d, "results"); dir.create(res, recursive = TRUE)
  dir.create(file.path(d, "data", "processed"), recursive = TRUE)
  enr <- make_enrichment()
  enr$miRNA <- sub("^", "hsa-", enr$miRNA)
  utils::write.csv(enr, file.path(res, "hallmark_enrichment_ovarian.csv"), row.names = FALSE)
  mirs <- unique(enr$miRNA)
  utils::write.csv(data.frame(miRNA = mirs, restoration_direction_weighted = c(0.9, 0.1, -0.5),
                              n_targets = 10, n_oncogene = 3, n_tsg = 1),
                   file.path(res, "restoration_direction_ovarian.csv"), row.names = FALSE)
  utils::write.csv(data.frame(miRNA = mirs, n_datasets = 2, n_sig_down = 2, n_sig_up = 0,
                              median_lfc = -2, combined_z = -5, combined_fdr = 1e-6, datasets = "a;b"),
                   file.path(d, "data", "processed", "DE_miRNAs_filtered_ovarian.csv"),
                   row.names = FALSE)
  # survival for two of three miRNAs; the third must be imputed at 0.5
  sv <- file.path(d, "surv.csv")
  utils::write.csv(data.frame(miRNA = mirs[1:2], n = 100, HR = c(0.5, 1.5), HR_lower = 0.3,
                              HR_upper = 2, p_value = 0.1), sv, row.names = FALSE)
  out <- compute_unified_score(test_cfg(), file.path(d, "data"), survival_file = sv, verbose = FALSE)
  expect_equal(nrow(out), 3)
  expect_equal(out$rank_unified, 1:3)
  expect_true(all(diff(out$unified_score) <= 0))
  miss <- out[out$miRNA == mirs[3], ]
  expect_true(miss$survival_imputed)
  expect_equal(miss$survival_pct, 0.5)
  # weights applied exactly
  w <- unlist(test_cfg()$score$weights)
  expect_equal(out$unified_score,
               unname(w["core"] * out$core_score_pct + w["breadth"] * out$breadth_percentile +
                        w["restoration"] * out$restoration_pct + w["survival"] * out$survival_pct))
})

test_that("survival source resolution follows the documented order", {
  cfgc <- test_cfg("colorectal")
  expect_match(resolve_survival_file(cfgc, "/x"), "survival_colorectal_tcga.csv$")
  expect_true(file.exists(resolve_survival_file(cfgc, "/x")))
  expect_equal(resolve_survival_file(cfgc, "/x", "/explicit.csv"), "/explicit.csv")
  expect_equal(resolve_survival_file(test_cfg("ovarian"), "/res"),
               "/res/survival_validation_ovarian.csv")
})

test_that("the bundled colorectal survival table is intact", {
  s <- utils::read.csv(resolve_survival_file(test_cfg("colorectal"), "/x"))
  expect_named(s, c("miRNA", "n", "HR", "HR_lower", "HR_upper", "p_value"))
  expect_equal(nrow(s), 1387)
})

test_that("the index no longer carries the unused specificity columns", {
  ix <- compute_therapeutic_index(make_enrichment(), "Ovarian")
  expect_false(any(grepl("specificity", names(ix))))
  expect_true(all(c("coverage_score", "depth_score", "core_score", "breadth_percentile",
                    "flagged_by") %in% names(ix)))
})

test_that("add_unified_score applies the weights once, for every caller", {
  d <- data.frame(core_score = c(0.1, 0.5, 0.9), breadth_percentile = c(0.2, 0.9, 0.5),
                  restoration_direction_weighted = c(0.3, -0.2, 0.8), HR = c(0.8, NA, 1.4))
  w <- list(core = 0.5, breadth = 0.3, restoration = 0.1, survival = 0.1)
  out <- add_unified_score(d, w)
  expect_equal(out$survival_imputed, c(FALSE, TRUE, FALSE))
  expect_equal(out$survival_pct[2], 0.5)
  expect_equal(out$unified_score,
               0.5 * out$core_score_pct + 0.3 * d$breadth_percentile +
                 0.1 * out$restoration_pct + 0.1 * out$survival_pct)
  # putting all the weight on one component reproduces that component
  expect_equal(add_unified_score(d, list(core = 1, breadth = 0, restoration = 0, survival = 0))$unified_score,
               pct_rank(d$core_score))
})

test_that("the bundled example data works with the documented examples", {
  ix <- compute_therapeutic_index(example_enrichment, "Ovarian")
  expect_equal(ix$miRNA[1], "hsa-miR-strong")
  expect_equal(ix$flagged_by[ix$miRNA == "hsa-miR-flat"], "neither")
  expect_equal(nrow(compute_breadth_score(example_enrichment, "Ovarian")), 4)
})
