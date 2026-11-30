#' Run the `mirna-pipeline` command-line interface
#'
#' Called by the installed `mirna-pipeline` script. Exposed so the CLI can be
#' tested from R with an explicit `args` vector.
#'
#' @param args Character vector of command-line arguments.
#' @return Exit status (invisibly): 0 on success, 1 on error, 2 on bad usage.
#' @examples
#' cli_main("--version")
#' @export
cli_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  commands <- c("run", "stage1", "stage2", "stage3", "stage4", "restoration",
                "go-kegg", "survival", "score", "sensitivity", "download-tcga",
                "check-data")
  usage <- function() {
    cat(
      "Usage: mirna-pipeline <command> [options]\n\n",
      "Commands:\n",
      "  run            Run several steps in order (see --steps)\n",
      "  stage1         Build the DE-miRNA candidate pool from dbDEMC\n",
      "  stage2         Validated miRNA-target interactions (multiMiR, cached)\n",
      "  stage3         Keep targets expressed in the tumour (OncoDB median filter)\n",
      "  stage4         Hallmark enrichment of each miRNA's targets\n",
      "  restoration    Oncogene vs tumour-suppressor direction (needs COSMIC CGC lists)\n",
      "  go-kegg        GO:BP + KEGG enrichment for the tissue's candidate miRNAs\n",
      "  survival       TCGA Cox survival (needs --gdc-dir)\n",
      "  score          Tier 1 index + unified score (needs a survival table)\n",
      "  sensitivity    Stage 3 filter sensitivity of the unified rank\n",
      "  download-tcga  Download TCGA miRNA-seq + clinical into --gdc-dir (network)\n",
      "  check-data     Verify required reference files are present\n\n",
      "Common options: --tissue, --data-dir, --out-dir, --config\n",
      "Run `mirna-pipeline <command> --help` for all options.\n",
      "Also: --version, --help\n", sep = "")
  }

  if (!length(args) || args[1] %in% c("-h", "--help", "help")) {
    usage()
    return(invisible(0L))
  }
  if (args[1] %in% c("-v", "--version")) {
    cat(as.character(utils::packageVersion("mirnaTherapeutics")), "\n")
    return(invisible(0L))
  }
  cmd  <- args[1]
  rest <- args[-1]
  if (!cmd %in% commands) {
    message("unknown command '", cmd, "'\n")
    usage()
    return(invisible(2L))
  }

  opts <- list(
    optparse::make_option("--tissue", type = "character", default = "ovarian",
                          help = "Tissue config name or YAML path [default %default]"),
    optparse::make_option("--data-dir", type = "character", default = NULL,
                          help = "Data directory (contains reference/) [required]"),
    optparse::make_option("--out-dir", type = "character", default = NULL,
                          help = "Results directory [default: <data-dir>/../results]"),
    optparse::make_option("--config", type = "character", default = NULL,
                          help = "YAML file overriding parameters"),
    optparse::make_option("--hallmark-gmt", type = "character", default = NULL,
                          help = "Hallmark GMT for stage4 [default: bundled set]"),
    optparse::make_option("--survival-file", type = "character", default = NULL,
                          help = "score/sensitivity: survival CSV [default: tissue config]"),
    optparse::make_option("--gdc-dir", type = "character", default = NULL,
                          help = "survival/download-tcga: GDC cache (keep outside OneDrive)"),
    optparse::make_option("--steps", type = "character", default = NULL,
                          help = "run: comma-separated steps [default: all but survival]"),
    optparse::make_option("--no-kegg", action = "store_true", default = FALSE,
                          help = "go-kegg/run: skip KEGG (needs network)"),
    optparse::make_option("--no-live", action = "store_true", default = FALSE,
                          help = "stage2: never query multiMiR, use caches only"),
    optparse::make_option("--quiet", action = "store_true", default = FALSE,
                          help = "Suppress progress messages")
  )
  parser <- optparse::OptionParser(
    usage = paste0("mirna-pipeline ", cmd, " [options]"), option_list = opts)
  parsed <- optparse::parse_args(parser, args = rest)

  if (is.null(parsed$`data-dir`) && cmd != "download-tcga") {
    message("error: --data-dir is required\n")
    return(invisible(2L))
  }

  dd <- parsed$`data-dir`
  od <- parsed$`out-dir`
  gd <- parsed$`gdc-dir`
  sf <- parsed$`survival-file`
  vb <- !parsed$quiet

  status <- tryCatch({
    if (cmd == "check-data") {
      return(invisible(if (isTRUE(check_data(dd))) 0L else 1L))
    }
    if (cmd == "run") {
      steps <- if (is.null(parsed$steps)) NULL else trimws(strsplit(parsed$steps, ",")[[1]])
      run_pipeline(parsed$tissue, dd, od, steps = steps, config = parsed$config,
                   survival_file = sf, gdc_dir = gd, kegg = !parsed$`no-kegg`,
                   live = !parsed$`no-live`, verbose = vb)
    } else {
      cfg <- load_config(parsed$tissue, parsed$config)
      if (cmd %in% c("survival", "download-tcga") && is.null(gd))
        stop("--gdc-dir is required for '", cmd, "'", call. = FALSE)
      switch(cmd,
        "stage1"        = stage1_build_de_mirnas(cfg, dd, od, verbose = vb),
        "stage2"        = stage2_targets(cfg, dd, live = !parsed$`no-live`, verbose = vb),
        "stage3"        = stage3_expression_filter(cfg, dd, verbose = vb),
        "stage4"        = stage4_hallmarks(cfg, dd, od,
                                           hallmark_gmt = parsed$`hallmark-gmt` %||%
                                             hallmark_gmt_path(), verbose = vb),
        "restoration"   = tier2_restoration(cfg, dd, od, verbose = vb),
        "go-kegg"       = stage5_go_kegg(cfg, dd, od, kegg = !parsed$`no-kegg`, verbose = vb),
        "survival"      = tier2_survival(cfg, dd, gd, od, verbose = vb),
        "score"         = compute_unified_score(cfg, dd, od, survival_file = sf, verbose = vb),
        "sensitivity"   = stage3_sensitivity(cfg, dd, od,
                                             hallmark_gmt = parsed$`hallmark-gmt` %||%
                                               hallmark_gmt_path(),
                                             survival_file = sf, verbose = vb),
        "download-tcga" = tcga_download(cfg, gd, verbose = vb))
    }
    0L
  }, error = function(e) {
    message("error: ", conditionMessage(e))
    1L
  })
  invisible(status)
}
