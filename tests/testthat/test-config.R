test_that("packaged tissues load and validate", {
  expect_setequal(available_tissues(), c("ovarian", "colorectal"))
  for (t in available_tissues()) {
    cfg <- load_config(t)
    expect_equal(cfg$tissue, t)
    expect_true(cfg$hallmark_preset %in% names(CANCER_HALLMARK_PRESETS))
  }
})

test_that("default parameters are loaded", {
  cfg <- load_config("ovarian")
  expect_equal(cfg$stage1$min_datasets, 2)
  expect_equal(cfg$stage1$logfc_down, -1)
  expect_equal(cfg$stage3$min_median, 10)
  expect_equal(unlist(cfg$score$weights, use.names = FALSE), c(0.5, 0.3, 0.1, 0.1))
  expect_equal(unlist(load_config("colorectal")$dbdemc_cancer_types),
               c("colon cancer", "colorectal cancer"))
  expect_equal(unlist(load_config("colorectal")$candidates),
               c("hsa-miR-145-5p", "hsa-miR-139-5p", "hsa-miR-375"))
})

test_that("an unknown tissue gives a helpful error", {
  expect_error(load_config("pancreatic"), "unknown tissue.*ovarian")
})

test_that("a user config overrides nested values without dropping siblings", {
  f <- withr::local_tempfile(fileext = ".yml")
  writeLines("stage1:\n  min_datasets: 3\n", f)
  cfg <- load_config("ovarian", f)
  expect_equal(cfg$stage1$min_datasets, 3)
  expect_equal(cfg$stage1$logfc_down, -1)
})

test_that("invalid configs are rejected", {
  f <- withr::local_tempfile(fileext = ".yml")
  writeLines("score:\n  weights: {core: 0.5, breadth: 0.5, restoration: 0.5, survival: 0.5}\n", f)
  expect_error(load_config("ovarian", f), "sum to 1")
  writeLines("stage1:\n  logfc_down: 1\n", f)
  expect_error(load_config("ovarian", f), "negative")
  expect_error(load_config("ovarian", "/no/such/file.yml"), "not found")
})

test_that("a custom tissue YAML path works (Phase B)", {
  f <- withr::local_tempfile(fileext = ".yml")
  writeLines(c("tissue: pancreatic", "dbdemc_cancer_types: [\"pancreatic cancer\"]",
               "oncodb_table: PAAD_expression.csv", "hallmark_preset: Pan-Cancer",
               "tcga_projects: [\"TCGA-PAAD\"]", "candidates: [\"hsa-miR-34a-5p\"]"), f)
  cfg <- load_config(f)
  expect_equal(cfg$tissue, "pancreatic")
  expect_equal(cfg$stage1$min_datasets, 2)   # inherited default
})

test_that("preset hallmark names match the bundled GMT terms", {
  gmt <- readLines(hallmark_gmt_path())
  terms <- sub("\t.*", "", gmt)
  for (p in names(CANCER_HALLMARK_PRESETS)) {
    expect_setequal(names(CANCER_HALLMARK_PRESETS[[p]]), terms)
  }
})
