test_that("only the consistently down-regulated miRNA passes the gate", {
  f <- make_stage1_fixture()
  res <- stage1_compute(f$mirexp, f$expmeta, f$datasets, test_cfg())
  expect_equal(res$gated$miRNA, "hsa-miR-down")
})

test_that("a miRNA up in tumour is not rescued by within-tumour or cell-line contrasts", {
  f <- make_stage1_fixture()
  res <- stage1_compute(f$mirexp, f$expmeta, f$datasets, test_cfg())
  expect_false("hsa-miR-up" %in% res$gated$miRNA)
  # E5 (high grade vs low grade) and E6 (cell line) never reach the evidence
  expect_false(any(c("E5", "E6") %in% res$used$ExperimentID))
  expect_true(all(c("E5", "E6") %in% res$excluded$ExperimentID))
  up <- res$amalgamated[res$amalgamated$miRNA == "hsa-miR-up", ]
  expect_equal(up$n_datasets, 4)
  expect_equal(up$n_sig_up, 4)
  expect_equal(up$n_sig_down, 0)
  expect_gt(up$median_lfc, 0)
})

test_that("exclusion reasons name the design and the cell line", {
  f <- make_stage1_fixture()
  res <- stage1_compute(f$mirexp, f$expmeta, f$datasets, test_cfg())
  r <- stats::setNames(res$excluded$exclusion_reason, res$excluded$ExperimentID)
  expect_match(r[["E5"]], "high grade vs low grade")
  expect_match(r[["E6"]], "cell-line")
  expect_match(r[["E6"]], "SKOV3")
})

test_that("non-independent experiments collapse to one record per dataset", {
  f <- make_stage1_fixture()
  res <- stage1_compute(f$mirexp, f$expmeta, f$datasets, test_cfg())
  pd <- res$perdataset[res$perdataset$miRNA == "hsa-miR-down", ]
  expect_equal(nrow(pd), 4)                     # D1..D4, not 5 experiments
  expect_equal(pd$ExperimentID[pd$SourceDataID == "D1"], "E1")  # larger n wins
  expect_equal(pd$logFC[pd$SourceDataID == "D1"], -2.5)
})

test_that("miRNAs seen in a single dataset fail min_datasets", {
  f <- make_stage1_fixture()
  res <- stage1_compute(f$mirexp, f$expmeta, f$datasets, test_cfg())
  s <- res$amalgamated[res$amalgamated$miRNA == "hsa-miR-single", ]
  expect_equal(s$n_datasets, 1)
  expect_false("hsa-miR-single" %in% res$gated$miRNA)
})

test_that("a conflicting-direction miRNA is excluded", {
  f <- make_stage1_fixture()
  res <- stage1_compute(f$mirexp, f$expmeta, f$datasets, test_cfg())
  expect_false("hsa-miR-mixed" %in% res$gated$miRNA)
})

test_that("raising min_datasets removes the qualifying miRNA", {
  f <- make_stage1_fixture()
  cfg <- test_cfg()
  cfg$stage1$min_datasets <- 5
  res <- stage1_compute(f$mirexp, f$expmeta, f$datasets, cfg)
  expect_equal(nrow(res$gated), 0)
})

test_that("tissue cancer-type strings drive experiment selection", {
  f <- make_stage1_fixture()
  cfg <- test_cfg()
  cfg$dbdemc_cancer_types <- "colon cancer"
  expect_warning(res <- stage1_compute(f$mirexp, f$expmeta, f$datasets, cfg),
                 "no dbDEMC experiments.*colon cancer")
  expect_equal(nrow(res$used), 0)
  expect_equal(nrow(res$gated), 0)
})

test_that("stage1_build_de_mirnas writes the expected files", {
  f <- make_stage1_fixture()
  d <- withr::local_tempdir()
  dir.create(file.path(d, "reference", "dbDEMC"), recursive = TRUE)
  tsv <- function(x, n) utils::write.table(x, file.path(d, "reference", "dbDEMC", n),
                                           sep = "\t", row.names = FALSE, quote = FALSE)
  tsv(f$mirexp, "dbDEMC_MiRExpAll.tsv")
  tsv(f$expmeta, "dbDEMC_experiments.tsv")
  tsv(f$datasets, "dbDEMC_datasets.tsv")
  out <- stage1_build_de_mirnas(test_cfg(), d, out_dir = file.path(d, "res"), verbose = FALSE)
  expect_true(all(file.exists(out$files)))
  gated <- utils::read.csv(file.path(d, "processed", "DE_miRNAs_filtered_ovarian.csv"))
  expect_equal(gated$miRNA, "hsa-miR-down")
})
