make_stage2_dir <- function(mirnas, env = parent.frame()) {
  d <- withr::local_tempdir(.local_envir = env)
  dir.create(file.path(d, "processed"), recursive = TRUE)
  utils::write.csv(data.frame(miRNA = mirnas),
                   file.path(d, "processed", "DE_miRNAs_filtered_ovarian.csv"),
                   row.names = FALSE)
  d
}

cache_rows <- function(mir, genes, db = "mirtarbase") {
  data.frame(database = db, mature_mirna_id = mir, target_symbol = genes,
             support_type = "Functional MTI", stringsAsFactors = FALSE)
}

test_that("with no caches and live = FALSE it warns once and writes an empty table", {
  d <- make_stage2_dir(c("hsa-miR-1", "hsa-miR-2"))
  expect_warning(
    res <- stage2_targets(test_cfg(), d, live = FALSE, verbose = FALSE),
    "2 miRNA\\(s\\) not in any cache")
  expect_equal(nrow(res), 0)
  expect_true(file.exists(file.path(d, "processed", "miRNA_targets_validated_ovarian.csv")))
})

test_that("cached targets are reused, filtered to the pool and to the kept sources", {
  d <- make_stage2_dir(c("hsa-miR-1", "hsa-miR-2"))
  cache <- rbind(
    cache_rows("hsa-miR-1", c("A", "B")),
    cache_rows("hsa-miR-1", "A", db = "mirecords"),    # same pair, other source: kept
    cache_rows("hsa-miR-1", "C", db = "tarbase"),      # source not kept: dropped
    cache_rows("hsa-miR-1", "B"),                      # exact duplicate: collapsed
    cache_rows("hsa-miR-99", "Z"))                     # not in the pool: dropped
  cf <- file.path(d, "cache.csv")
  utils::write.csv(cache, cf, row.names = FALSE)
  expect_warning(
    res <- stage2_targets(test_cfg(), d, cache_files = cf, live = FALSE, verbose = FALSE),
    "hsa-miR-2")                                       # the uncached pool member is reported
  expect_equal(nrow(res), 3)
  expect_setequal(paste(res$target_symbol, res$database),
                  c("A mirtarbase", "B mirtarbase", "A mirecords"))
  expect_false(any(res$mature_mirna_id == "hsa-miR-99"))
})

test_that("a missing Stage 1 output gives an actionable error", {
  d <- withr::local_tempdir()
  expect_error(stage2_targets(test_cfg(), d, live = FALSE), "run stage1 first")
})

test_that("a source with no hits does not wipe out the other sources", {
  hits  <- cache_rows("hsa-miR-1", c("A", "B"))
  empty <- data.frame()                                # what multiMiR returns for no hits
  expect_equal(nrow(combine_sources(list(empty, hits))), 2)
  expect_equal(nrow(combine_sources(list(hits, empty, NULL))), 2)
  expect_null(combine_sources(list(empty, NULL)))
  both <- combine_sources(list(hits, cache_rows("hsa-miR-1", "A", db = "mirecords")))
  expect_equal(nrow(both), 3)
})
