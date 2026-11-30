test_that("example_data_dir() builds a layout Stage 1 can run on", {
  d <- example_data_dir()
  expect_true(all(file.exists(file.path(d, "reference", "dbDEMC",
    c("dbDEMC_MiRExpAll.tsv", "dbDEMC_experiments.tsv", "dbDEMC_datasets.tsv")))))
  utils::capture.output(ok <- check_data(d, stages = "stage1"))
  expect_true(ok)
  res <- stage1_build_de_mirnas(test_cfg(), d, out_dir = file.path(d, "res"), verbose = FALSE)
  expect_equal(res$gated$miRNA, "hsa-miR-down")
})

test_that("example_data_dir() honours an explicit directory", {
  d <- file.path(withr::local_tempdir(), "mine")
  expect_equal(example_data_dir(d), d)
  expect_true(dir.exists(file.path(d, "reference", "dbDEMC")))
})

test_that("install_cli() links the script, refuses to clobber, and can overwrite", {
  d <- file.path(withr::local_tempdir(), "bin")
  p <- suppressMessages(install_cli(d))
  expect_true(file.exists(p))
  expect_equal(basename(p), "mirna-pipeline")
  expect_true(file.access(p, 1) == 0)                 # executable
  expect_error(suppressMessages(install_cli(d)), "already exists")
  expect_no_error(suppressMessages(install_cli(d, overwrite = TRUE)))
  expect_message(install_cli(d, overwrite = TRUE), "not on your PATH")
})

test_that("the installed script runs", {
  skip_on_cran()
  script <- system.file("bin", "mirna-pipeline", package = "mirnaTherapeutics")
  skip_if(!nzchar(script))
  # Run it with this R's Rscript: `R CMD check --as-cran` blocks a bare `Rscript`
  # on the PATH, which the script's `#!/usr/bin/env Rscript` line would find.
  rscript <- file.path(R.home("bin"), "Rscript")
  out <- suppressWarnings(system2(rscript, c(shQuote(script), "--version"),
                                  stdout = TRUE, stderr = TRUE))
  expect_match(out[1], "^[0-9]+\\.[0-9]+\\.[0-9]+")
})

test_that("retired functions are no longer exported", {
  ns <- getNamespaceExports("mirnaTherapeutics")
  expect_true(all(c("compute_therapeutic_index", "add_unified_score", "install_cli",
                    "example_data_dir") %in% ns))
  expect_false(any(grepl("compute_therapeutic_index_v|theme_pub|save_fig|parse_gene_ratio", ns)))
})

test_that("install_cli() treats a dangling symlink as an existing install", {
  d <- file.path(withr::local_tempdir(), "bin")
  dir.create(d)
  dest <- file.path(d, "mirna-pipeline")
  skip_if(!isTRUE(suppressWarnings(file.symlink("/no/such/target", dest))), "no symlinks")
  expect_false(file.exists(dest))                     # dangling: file.exists() is FALSE
  expect_error(suppressMessages(install_cli(d)), "already exists")
  p <- suppressMessages(install_cli(d, overwrite = TRUE))
  expect_true(file.exists(p))                         # replaced by a working link
})
