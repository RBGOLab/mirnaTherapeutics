#' Load pipeline configuration
#'
#' Merges the packaged defaults, the tissue file and an optional user file
#' (later sources override earlier ones, recursively).
#'
#' @param tissue Name of a packaged tissue config (`"ovarian"`, `"colorectal"`)
#'   or a path to a tissue YAML file.
#' @param config Optional path to a YAML file of parameter overrides.
#' @return A named list with the merged parameters, validated.
#' @examples
#' cfg <- load_config("ovarian")
#' cfg$stage1$min_datasets
#' cfg$hallmark_preset
#' @export
load_config <- function(tissue, config = NULL) {
  defaults <- yaml::read_yaml(system.file("config", "default_params.yml",
                                          package = "mirnaTherapeutics",
                                          mustWork = TRUE))
  tissue_file <- if (file.exists(tissue)) tissue else
    system.file("config", paste0(tissue, ".yml"), package = "mirnaTherapeutics")
  if (!nzchar(tissue_file) || !file.exists(tissue_file)) {
    stop("unknown tissue '", tissue, "'. Packaged tissues: ",
         paste(available_tissues(), collapse = ", "),
         "; or pass a path to a tissue YAML file.", call. = FALSE)
  }
  cfg <- merge_lists(defaults, yaml::read_yaml(tissue_file))
  if (!is.null(config)) {
    if (!file.exists(config)) stop("config file not found: ", config, call. = FALSE)
    cfg <- merge_lists(cfg, yaml::read_yaml(config))
  }
  validate_config(cfg)
}

#' Tissues shipped with the package
#' @return Character vector of tissue names.
#' @examples
#' available_tissues()
#' @export
available_tissues <- function() {
  f <- list.files(system.file("config", package = "mirnaTherapeutics"),
                  pattern = "\\.yml$")
  setdiff(sub("\\.yml$", "", f), "default_params")
}

merge_lists <- function(base, over) {
  for (nm in names(over)) {
    if (is.list(base[[nm]]) && is.list(over[[nm]]) && !is.null(names(over[[nm]]))) {
      base[[nm]] <- merge_lists(base[[nm]], over[[nm]])
    } else {
      base[[nm]] <- over[[nm]]
    }
  }
  base
}

validate_config <- function(cfg) {
  need <- c("tissue", "dbdemc_cancer_types", "stage1", "stage3", "score")
  miss <- setdiff(need, names(cfg))
  if (length(miss)) stop("config is missing: ", paste(miss, collapse = ", "), call. = FALSE)
  if (!is.character(cfg$dbdemc_cancer_types) || !length(cfg$dbdemc_cancer_types))
    stop("`dbdemc_cancer_types` must be a non-empty character vector", call. = FALSE)
  if (cfg$stage1$min_datasets < 1) stop("stage1$min_datasets must be >= 1", call. = FALSE)
  if (cfg$stage1$logfc_down >= 0) stop("stage1$logfc_down must be negative", call. = FALSE)
  w <- unlist(cfg$score$weights)
  if (abs(sum(w) - 1) > 1e-8)
    stop("score weights must sum to 1 (got ", sum(w), ")", call. = FALSE)
  cfg
}
