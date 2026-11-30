test_that("a new tissue defined only by YAML runs Stage 1 end to end (Phase B)", {
  # Re-label the fixture as a different cancer to prove nothing is hardwired to
  # ovarian or colorectal.
  f <- make_stage1_fixture()
  f$expmeta$CancerType <- "pancreatic cancer"

  d <- withr::local_tempdir()
  dir.create(file.path(d, "reference", "dbDEMC"), recursive = TRUE)
  tsv <- function(x, n) {
    utils::write.table(x, file.path(d, "reference", "dbDEMC", n),
                       sep = "\t", row.names = FALSE, quote = FALSE)
  }
  tsv(f$mirexp, "dbDEMC_MiRExpAll.tsv")
  tsv(f$expmeta, "dbDEMC_experiments.tsv")
  tsv(f$datasets, "dbDEMC_datasets.tsv")

  y <- withr::local_tempfile(fileext = ".yml")
  writeLines(c("tissue: pancreatic",
               "dbdemc_cancer_types: [\"pancreatic cancer\"]",
               "oncodb_table: PAAD_expression.csv",
               "hallmark_preset: Pan-Cancer",
               "tcga_projects: [\"TCGA-PAAD\"]",
               "candidates: [\"hsa-miR-down\"]"), y)

  status <- suppressMessages(cli_main(c("stage1", "--tissue", y, "--data-dir", d,
                                        "--out-dir", file.path(d, "res"), "--quiet")))
  expect_equal(status, 0L)
  gated <- utils::read.csv(file.path(d, "processed", "DE_miRNAs_filtered_pancreatic.csv"))
  expect_equal(gated$miRNA, "hsa-miR-down")
  expect_true(file.exists(file.path(d, "res", "dbDEMC_provenance",
                                    "experiments_used_pancreatic.csv")))
})

test_that("a misspelt cancer type warns instead of silently producing an empty pool", {
  f <- make_stage1_fixture()
  cfg <- test_cfg()
  cfg$dbdemc_cancer_types <- "ovarian carcinoma"
  expect_warning(stage1_compute(f$mirexp, f$expmeta, f$datasets, cfg),
                 "no dbDEMC experiments.*ovarian carcinoma")
})
