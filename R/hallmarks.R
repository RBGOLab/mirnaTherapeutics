#' Cancer-hallmark weight presets
#'
#' Per-hallmark weights used by the therapeutic index. Names match the terms in
#' the bundled hallmark GMT (see [hallmark_gmt_path()]).
#'
#' @format A named list of named numeric vectors: `Pan-Cancer`, `Ovarian`,
#'   `Colorectal`, `HGSOC`.
#' @examples
#' names(CANCER_HALLMARK_PRESETS)
#' CANCER_HALLMARK_PRESETS$Ovarian
#' @export
CANCER_HALLMARK_PRESETS <- list(
  `Pan-Cancer` = c(
    "GENOME INSTABILITY" = 1.0,
    "SUSTAINING PROLIFERATIVE SIGNALING" = 0.9,
    "EVADING GROWTH SUPPRESSORS" = 0.9,
    "RESISTING CELL DEATH" = 0.8,
    "REPLICATIVE IMMORTALITY" = 0.7,
    "TISSUE INVASION AND METASTASIS" = 0.7,
    "SUSTAINED ANGIOGENESIS" = 0.7,
    "TUMOR-PROMOTING INFLAMMATION" = 0.7,
    "EVADING IMMUNE DESTRUCTION" = 0.6,
    "REPROGRAMMING ENERGY METABOLISM" = 0.6
  ),
  Ovarian = c(
    "GENOME INSTABILITY" = 1.0,
    "SUSTAINED ANGIOGENESIS" = 0.9,
    "EVADING GROWTH SUPPRESSORS" = 0.9,
    "RESISTING CELL DEATH" = 0.8,
    "TISSUE INVASION AND METASTASIS" = 0.7,
    "TUMOR-PROMOTING INFLAMMATION" = 0.7,
    "SUSTAINING PROLIFERATIVE SIGNALING" = 0.6,
    "REPLICATIVE IMMORTALITY" = 0.5,
    "EVADING IMMUNE DESTRUCTION" = 0.5,
    "REPROGRAMMING ENERGY METABOLISM" = 0.4
  ),
  Colorectal = c(
    "GENOME INSTABILITY" = 0.9,
    "SUSTAINED ANGIOGENESIS" = 0.7,
    "EVADING GROWTH SUPPRESSORS" = 0.9,
    "RESISTING CELL DEATH" = 0.6,
    "TISSUE INVASION AND METASTASIS" = 0.8,
    "TUMOR-PROMOTING INFLAMMATION" = 0.8,
    "SUSTAINING PROLIFERATIVE SIGNALING" = 1.0,
    "REPLICATIVE IMMORTALITY" = 0.5,
    "EVADING IMMUNE DESTRUCTION" = 0.6,
    "REPROGRAMMING ENERGY METABOLISM" = 0.5
  ),
  HGSOC = c(
    "GENOME INSTABILITY" = 1.0,
    "SUSTAINED ANGIOGENESIS" = 0.9,
    "EVADING GROWTH SUPPRESSORS" = 0.9,
    "RESISTING CELL DEATH" = 0.8,
    "TISSUE INVASION AND METASTASIS" = 0.7,
    "TUMOR-PROMOTING INFLAMMATION" = 0.7,
    "SUSTAINING PROLIFERATIVE SIGNALING" = 0.5,
    "REPLICATIVE IMMORTALITY" = 0.5,
    "EVADING IMMUNE DESTRUCTION" = 0.4,
    "REPROGRAMMING ENERGY METABOLISM" = 0.4
  )
)

#' Path to the bundled cancer-hallmark gene sets
#'
#' A GMT with the ten Hanahan cancer-hallmark terms, from the consensus
#' cancer-hallmark gene set of Menyhart et al. (2025). Pass your own file to
#' [stage4_hallmarks()] via `hallmark_gmt` to override it.
#'
#' @references Menyhart O, Kothalawala WJ, Győrffy B. A gene set enrichment
#'   analysis for cancer hallmarks. *J Pharm Anal*. 2025;15(5):101065.
#'   \doi{10.1016/j.jpha.2024.101065}
#'
#' @return File path.
#' @examples
#' head(readLines(hallmark_gmt_path(), n = 2) |> substr(1, 60))
#' @export
hallmark_gmt_path <- function() {
  system.file("extdata", "cancer_hallmarks.gmt", package = "mirnaTherapeutics",
              mustWork = TRUE)
}

#' Hallmark over-representation analysis for every miRNA
#'
#' For each miRNA, runs a clusterProfiler over-representation test of its
#' (de-duplicated) target genes against the hallmark gene sets, reporting all
#' terms (no p/q cutoff). Infinite `-log10(p.adjust)` values are replaced by the
#' largest finite value plus one.
#'
#' @param data Data frame with `mature_mirna_id` and `SYMBOL` columns.
#' @param hallmark_set Gene sets as returned by `clusterProfiler::read.gmt()`.
#' @return A data frame of enrichment results, one row per miRNA x hallmark.
#' @export
hallmark_enrichment_all <- function(data, hallmark_set) {
  need_pkg("clusterProfiler")
  results_list <- list()
  for (mir in unique(data$mature_mirna_id)) {
    tmp <- data[data$mature_mirna_id == mir, ]
    tmp <- tmp[!duplicated(tmp[, "SYMBOL"]), ]

    test <- clusterProfiler::enricher(
      gene = tmp$SYMBOL, TERM2GENE = hallmark_set,
      pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH",
      maxGSSize = 100000)
    if (is.null(test) || nrow(test@result) == 0) next

    df <- test@result
    df$miRNA <- mir
    df$neglog10p <- -log10(df$p.adjust)
    finite_vals <- df$neglog10p[is.finite(df$neglog10p)]
    if (length(finite_vals) == 0) {
      df$neglog10p[] <- 0
    } else {
      df$neglog10p[is.infinite(df$neglog10p)] <- max(finite_vals, na.rm = TRUE) + 1
    }
    results_list[[mir]] <- df
  }
  if (length(results_list) == 0) stop("No hallmark enrichment results were generated", call. = FALSE)
  out <- do.call(rbind, results_list)
  out$Description <- as.character(out$Description)
  out
}

need_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("package '", pkg, "' is required for this step; install it with ",
         "BiocManager::install('", pkg, "')", call. = FALSE)
}
