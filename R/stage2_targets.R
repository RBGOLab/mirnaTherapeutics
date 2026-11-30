#' Stage 2: validated miRNA-target interactions
#'
#' Retrieves experimentally validated targets (by default miRecords and
#' miRTarBase) for the Stage 1 pool via multiMiR. Sources are harmonised across
#' all miRNAs so a miRNA's evidence base does not depend on which cache it came
#' from (TarBase is excluded for that reason).
#'
#' Previously downloaded results are reused, and only the missing miRNAs are
#' queried live, in chunks, each cached as an `.rds` named by a hash of its
#' contents (so a re-run never repeats a finished chunk).
#'
#' @param cfg Configuration from [load_config()].
#' @param data_dir Data directory; reads `processed/DE_miRNAs_filtered_<tissue>.csv`.
#' @param cache_files Optional character vector of CSVs of earlier multiMiR
#'   output to reuse (columns as returned by multiMiR). If `NULL`, the project's
#'   `processed/miRNA_targets_validated.csv` and `..._CRC.csv` are used when
#'   present.
#' @param cache_dir Directory for live-query chunk caches. Default
#'   `processed/target_cache`.
#' @param live If `FALSE`, never query multiMiR; miRNAs absent from the caches
#'   are reported and skipped.
#' @param verbose Print progress messages.
#' @return The targets data frame for this tissue (invisibly); written to
#'   `processed/miRNA_targets_validated_<tissue>.csv`.
#' @examples
#' \dontrun{
#' stage2_targets(load_config("ovarian"), data_dir = "data")  # queries multiMiR for uncached miRNAs
#' }
#' @export
stage2_targets <- function(cfg, data_dir, cache_files = NULL, cache_dir = NULL,
                           live = TRUE, verbose = TRUE) {
  p   <- pipeline_paths(data_dir)
  tis <- cfg$tissue
  say <- function(...) if (verbose) message(...)
  keep  <- unlist(cfg$stage2$keep_sources)
  chunk <- cfg$stage2$chunk
  cache_dir <- cache_dir %||% file.path(p$processed, "target_cache")

  pool_file <- file.path(p$processed, sprintf("DE_miRNAs_filtered_%s.csv", tis))
  if (!file.exists(pool_file))
    stop("Stage 1 output not found: ", pool_file, " (run stage1 first)", call. = FALSE)
  pool <- utils::read.csv(pool_file, stringsAsFactors = FALSE)$miRNA
  say("Pool (", tis, "): ", length(pool), " miRNAs")

  as_chr_df <- function(d) {
    if (is.null(d) || nrow(d) == 0) return(NULL)
    d[] <- lapply(d, as.character); d
  }

  if (is.null(cache_files)) {
    cache_files <- file.path(p$processed, c("miRNA_targets_validated.csv",
                                            "miRNA_targets_validated_CRC.csv"))
    cache_files <- cache_files[file.exists(cache_files)]
  }
  # an empty bind_rows() is a 0 x 0 tibble with no columns; give it the one we need
  empty_targets <- data.frame(mature_mirna_id = character(), database = character(),
                              target_symbol = character(), stringsAsFactors = FALSE)
  bind_targets <- function(lst) {
    lst <- Filter(Negate(is.null), lst)
    if (!length(lst)) empty_targets else dplyr::bind_rows(lst)
  }
  cached <- bind_targets(lapply(cache_files, function(f)
    as_chr_df(utils::read.csv(f, stringsAsFactors = FALSE, colClasses = "character"))))

  chunk_files <- list.files(cache_dir, full.names = TRUE, pattern = "\\.rds$")
  chunk_data  <- bind_targets(lapply(chunk_files, function(f) as_chr_df(readRDS(f))))

  have <- unique(c(cached$mature_mirna_id, chunk_data$mature_mirna_id))
  todo <- setdiff(pool, have)
  say("Reusable from cache: ", length(intersect(pool, have)), " | to query live: ", length(todo))

  if (length(todo) && live) {
    need_pkg("multiMiR")
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    fetch_safe <- function(mirs, tbl) {
      tryCatch(multiMiR::get_multimir(mirna = mirs, table = tbl)@data,
               error = function(e) { message("  ! ", tbl, " failed: ", conditionMessage(e)); NULL })
    }
    chunks <- split(todo, ceiling(seq_along(todo) / chunk))
    for (i in seq_along(chunks)) {
      out_file <- file.path(cache_dir, sprintf("chunk_%s.rds", rlang::hash(sort(chunks[[i]]))))
      if (file.exists(out_file)) { say("chunk ", i, "/", length(chunks), " cached"); next }
      say("chunk ", i, "/", length(chunks), " (", length(chunks[[i]]), " miRNAs)")
      res <- combine_sources(lapply(keep, function(t) fetch_safe(chunks[[i]], t)))
      if (is.null(res)) say("  ! no validated targets returned for chunk ", i)
      saveRDS(res, out_file)
    }
    chunk_files <- list.files(cache_dir, full.names = TRUE, pattern = "\\.rds$")
    chunk_data  <- bind_targets(lapply(chunk_files, function(f) as_chr_df(readRDS(f))))
  } else if (length(todo)) {
    warning(length(todo), " miRNA(s) not in any cache and live=FALSE: ",
            paste(utils::head(todo, 5), collapse = ", "), if (length(todo) > 5) ", ...",
            call. = FALSE)
  }

  sub <- dplyr::bind_rows(cached, chunk_data) |>
    dplyr::filter(.data$mature_mirna_id %in% pool, .data$database %in% keep) |>
    dplyr::distinct(.data$mature_mirna_id, .data$target_symbol, .data$database,
                    .keep_all = TRUE)

  out <- file.path(p$processed, sprintf("miRNA_targets_validated_%s.csv", tis))
  utils::write.csv(sub, out, row.names = FALSE)
  say(sprintf("%-11s %6d interactions | %3d of %3d miRNAs have targets -> %s",
              tis, nrow(sub), length(unique(sub$mature_mirna_id)), length(pool), out))
  invisible(sub)
}

# Union of the per-source multiMiR tables for one chunk. A source with no hits
# comes back as a 0 x 0 data frame; merging with it would return zero rows and
# silently drop the other sources' results, so empty tables are dropped first.
combine_sources <- function(tabs) {
  tabs <- Filter(function(d) !is.null(d) && nrow(d) > 0, tabs)
  if (length(tabs) == 0) return(NULL)
  Reduce(function(a, b) merge(a, b, all = TRUE), tabs)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
