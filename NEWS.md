# mirnaTherapeutics 0.1.0

First release: the miRNA therapeutic selection pipeline as an R package with a
`mirna-pipeline` command-line tool.

* Released under the MIT licence.

## Pipeline

* Stages 1-4, restoration direction, GO/KEGG, TCGA survival, the unified score and
  the Stage 3 sensitivity analysis, each a documented function; `run_pipeline()`
  and `mirna-pipeline run` chain them.
* Tissues are configured by YAML (`inst/config/`); a custom tissue can be passed
  by path. A misspelt cancer type gives a warning rather than an empty pool.

## Library

* `compute_therapeutic_index()` computes the Tier 1 index, and
  `add_unified_score()` is the single definition of the unified score (used by
  `compute_unified_score()` and `stage3_sensitivity()`).
* `example_data_dir()` and `example_enrichment` provide synthetic data for
  examples and the vignette; `install_cli()` puts the command on your `PATH`.
* Getting-started vignette, runnable examples on every exported function,
  `citation()`, unit tests, and a GitHub Actions `R CMD check` workflow.
