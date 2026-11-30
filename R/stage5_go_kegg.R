#' Stages 5-6: GO:BP and KEGG enrichment for the named candidates
#'
#' Mechanistic annotation behind each candidate's hallmark signal, run on the
#' same Stage 3 target sets used for hallmark scoring. GO:BP uses
#' `org.Hs.eg.db` (offline); KEGG queries the live KEGG web service, so it needs
#' network access and can be switched off with `kegg = FALSE`.
#'
#' @param cfg Configuration from [load_config()].
#' @param data_dir Data directory; reads
#'   `processed/miRNA_mRNA_expression_<tissue>.csv`.
#' @param out_dir Results directory; outputs go to `<out_dir>/go_kegg/`.
#' @param candidates miRNAs to annotate. Default `cfg$candidates`.
#' @param kegg Run KEGG enrichment (network).
#' @param go Run GO:BP enrichment.
#' @param verbose Print progress messages.
#' @return A list with `go` and `kegg` data frames (either may be `NULL`),
#'   invisibly. Writes `GO_BP_<tissue>.csv` and `KEGG_<tissue>.csv`.
#' @examples
#' \dontrun{
#' stage5_go_kegg(load_config("colorectal"), data_dir = "data", kegg = FALSE)
#' }
#' @export
stage5_go_kegg <- function(cfg, data_dir, out_dir = NULL, candidates = NULL,
                           kegg = TRUE, go = TRUE, verbose = TRUE) {
  need_pkg("clusterProfiler"); need_pkg("org.Hs.eg.db")
  p   <- if (is.null(out_dir)) pipeline_paths(data_dir) else pipeline_paths(data_dir, out_dir)
  tis <- cfg$tissue
  say <- function(...) if (verbose) message(...)
  candidates <- candidates %||% unlist(cfg$candidates)
  odir <- file.path(p$results, "go_kegg")
  dir.create(odir, recursive = TRUE, showWarnings = FALSE)

  ef <- file.path(p$processed, sprintf("miRNA_mRNA_expression_%s.csv", tis))
  if (!file.exists(ef)) stop("Stage 3 output not found: ", ef, " (run stage3 first)", call. = FALSE)
  data <- utils::read.csv(ef, stringsAsFactors = FALSE)
  org  <- getExportedValue("org.Hs.eg.db", "org.Hs.eg.db")

  kegg_all <- list(); go_all <- list()
  for (mir in candidates) {
    syms <- unique(data$SYMBOL[data$mature_mirna_id == mir])
    say("=== ", mir, " : ", length(syms), " ", tis, "-context target genes ===")
    if (length(syms) < 3) { say("  too few genes, skipping"); next }

    conv <- suppressWarnings(clusterProfiler::bitr(syms, fromType = "SYMBOL",
                                                   toType = "ENTREZID", OrgDb = org))
    say("  mapped to Entrez: ", nrow(conv))

    if (kegg) {
      kk <- tryCatch(clusterProfiler::enrichKEGG(gene = conv$ENTREZID, organism = "hsa",
                                                 pvalueCutoff = 1, qvalueCutoff = 1),
                     error = function(e) { message("  KEGG failed: ", conditionMessage(e)); NULL })
      if (!is.null(kk) && nrow(kk@result) > 0) {
        df <- kk@result; df$miRNA <- mir
        df$geneSymbols <- vapply(strsplit(df$geneID, "/"), function(ids)
          paste(conv$SYMBOL[match(ids, conv$ENTREZID)], collapse = "/"), character(1))
        kegg_all[[mir]] <- df
        say("  KEGG pathways p.adjust<0.05: ", sum(df$p.adjust < 0.05))
      }
    }
    if (go) {
      gg <- tryCatch(clusterProfiler::enrichGO(gene = conv$ENTREZID, OrgDb = org, ont = "BP",
                                               pvalueCutoff = 1, qvalueCutoff = 1, readable = TRUE),
                     error = function(e) { message("  GO failed: ", conditionMessage(e)); NULL })
      if (!is.null(gg) && nrow(gg@result) > 0) {
        df <- gg@result; df$miRNA <- mir
        go_all[[mir]] <- df
        say("  GO:BP terms p.adjust<0.05: ", sum(df$p.adjust < 0.05))
      }
    }
  }

  out <- list(go = NULL, kegg = NULL)
  if (length(kegg_all)) {
    out$kegg <- dplyr::bind_rows(kegg_all)
    utils::write.csv(out$kegg, file.path(odir, sprintf("KEGG_%s.csv", tis)), row.names = FALSE)
  }
  if (length(go_all)) {
    out$go <- dplyr::bind_rows(go_all)
    utils::write.csv(out$go, file.path(odir, sprintf("GO_BP_%s.csv", tis)), row.names = FALSE)
  }
  invisible(out)
}
