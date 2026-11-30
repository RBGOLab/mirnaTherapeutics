test_that("mature IDs map to precursor patterns", {
  expect_true(grepl(mature_to_precursor_pattern("hsa-miR-29b-3p"), "hsa-mir-29b"))
  expect_true(grepl(mature_to_precursor_pattern("hsa-miR-29b-3p"), "hsa-mir-29b-2"))
  expect_false(grepl(mature_to_precursor_pattern("hsa-miR-29b-3p"), "hsa-mir-29a"))
  expect_false(grepl(mature_to_precursor_pattern("hsa-miR-21-5p"), "hsa-mir-211"))
  expect_true(grepl(mature_to_precursor_pattern("hsa-miR-548d-5p"), "hsa-mir-548d2"))
})

test_that("cox_median_split returns NA rows when data are insufficient", {
  clin <- data.frame(case_id = paste0("c", 1:10), vital_status = 1, survival_days = 100)
  r <- cox_median_split(data.frame(case_id = clin$case_id, cpm = 1:10), clin, "m")
  expect_true(is.na(r$HR))
  expect_equal(r$n, 10)
})

test_that("cox_median_split recovers a protective effect (HR < 1 for High)", {
  set.seed(1)
  n <- 200
  cpm <- stats::runif(n)
  high <- cpm >= stats::median(cpm)
  time <- stats::rexp(n, rate = ifelse(high, 0.5, 2)) * 100
  clin <- data.frame(case_id = paste0("c", 1:n), vital_status = 1, survival_days = time)
  r <- cox_median_split(data.frame(case_id = clin$case_id, cpm = cpm), clin, "m")
  expect_lt(r$HR, 1)
  expect_lt(r$p_value, 0.05)
  expect_lt(r$HR_lower, r$HR)
  expect_gt(r$HR_upper, r$HR)
  expect_equal(r$n, n)
})

test_that("stage 3 filter variants behave as documented", {
  d <- data.frame(Target_Logfold_Change = c(2, 0.5, 2, NA),
                  Adjusted_P_value = c(0.01, 0.01, 0.5, 0.01),
                  Cancer_expression = c(20, 20, 20, 5),
                  Normal_expression = c(5, 30, 5, 1))
  f <- stage3_filter_variants(10)
  expect_equal(f[["F1 log2FC > 1"]](d), c(TRUE, FALSE, TRUE, NA))
  expect_equal(f[["F2 FDR + median + direction"]](d), c(TRUE, FALSE, FALSE, FALSE))
  expect_equal(f[["F3 median only (current)"]](d), c(TRUE, TRUE, TRUE, FALSE))
})

test_that("the CLI reports usage errors with distinct exit codes", {
  expect_equal(suppressMessages(cli_main("--version")), 0L)
  expect_equal(suppressMessages(cli_main(character())), 0L)
  capture.output(expect_equal(suppressMessages(cli_main("bogus")), 2L))
  expect_equal(suppressMessages(cli_main(c("stage1", "--tissue", "ovarian"))), 2L)   # no --data-dir
  expect_equal(suppressMessages(cli_main(c("stage1", "--data-dir", "/no/such/dir"))), 1L)
  expect_equal(suppressMessages(cli_main(c("survival", "--data-dir", tempdir()))), 1L)  # no --gdc-dir
  expect_equal(suppressMessages(cli_main(c("run", "--data-dir", tempdir(), "--steps", "stage9"))), 1L)
})

test_that("check-data lists missing files and fails", {
  d <- withr::local_tempdir()
  out <- capture.output(res <- suppressMessages(cli_main(c("check-data", "--data-dir", d))))
  expect_equal(res, 1L)
  expect_true(any(grepl("dbDEMC_MiRExpAll", out)))
  expect_true(any(grepl("FALSE", out)))
})

test_that("run refuses the survival step without a GDC cache", {
  expect_error(run_pipeline("ovarian", tempdir(), steps = "survival"), "gdc_dir")
})

test_that("pipeline steps are ordered by dependency", {
  s <- pipeline_steps()
  expect_lt(match("stage1", s), match("stage2", s))
  expect_lt(match("stage4", s), match("score", s))
  expect_lt(match("survival", s), match("score", s))
  expect_lt(match("score", s), match("sensitivity", s))
})
