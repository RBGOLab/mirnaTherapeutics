# mirnaTherapeutics

An R package and command-line tool for selecting miRNA-replacement therapeutic
candidates for a cancer type. Configurations for ovarian and colorectal cancer
are included, and other cancers can be added with a short YAML file.

## The pipeline

| Step | Command | What it does |
|------|---------|--------------|
| 1 | `stage1` | Amalgamate independent tumour-vs-normal dbDEMC datasets (Stouffer z, BH) and gate for **consistently down-regulated** miRNAs, with a direction-consensus check |
| 2 | `stage2` | Experimentally validated targets (miRecords + miRTarBase) via multiMiR, reusing caches |
| 3 | `stage3` | Keep targets expressed in the tumour (tumour median >= 10) |
| 4 | `stage4` | Hallmark over-representation of each miRNA's targets |
| T2a | `restoration` | Oncogene-vs-tumour-suppressor skew of targets (COSMIC CGC), weighted by evidence |
| 5-6 | `go-kegg` | GO:BP and KEGG annotation of the candidate miRNAs |
| T2b | `survival` | TCGA Cox survival (median split) |
| - | `score` | Tier 1 index (coverage x depth, plus a breadth flag) and the unified score |
| - | `sensitivity` | How the unified rank responds to the Stage 3 filter choice |

Unified score = 0.5 x percentile(core) + 0.3 x breadth percentile +
0.1 x percentile(restoration direction) + 0.1 x percentile(-HR); missing
survival is imputed at the neutral 0.5 and flagged.

## Installation

Requires R >= 4.2.0.

### 1. Install the Bioconductor packages

Stages 2, 5-6 and the TCGA survival step use Bioconductor packages. They are
optional for the core package, but you need them to run the full pipeline.
`install_github()` cannot fetch them from CRAN, so install them first:

```r
install.packages("BiocManager")
BiocManager::install(c("clusterProfiler", "org.Hs.eg.db", "AnnotationDbi",
                       "multiMiR", "TCGAbiolinks"))
```

### 2. Install the package from GitHub

```r
install.packages("remotes")
remotes::install_github("RBGOLab/mirnaTherapeutics",
                        dependencies = TRUE,
                        build_vignettes = TRUE)
```

This also installs the CRAN dependencies (`dplyr`, `readr`, `rlang`, `yaml`,
`optparse`, `survival`). `build_vignettes = TRUE` is needed for the
getting-started vignette to be available. Leave it out for a faster install.

If you prefer `pak`, run `pak::pak("RBGOLab/mirnaTherapeutics")`. It
resolves the Bioconductor dependencies for you, so you can skip step 1.

**From a local copy instead.** Clone the repository and install from the folder:

```sh
git clone https://github.com/RBGOLab/mirnaTherapeutics.git
R CMD build mirnaTherapeutics                       # builds the vignette too
R CMD INSTALL mirnaTherapeutics_0.1.0.tar.gz
```

### 3. Set up the command-line tool

Put the command-line tool on your `PATH` once, from R:

```r
mirnaTherapeutics::install_cli()          # links it into ~/.local/bin
```

Then check it works, and read the getting-started vignette (it runs offline on a
tiny bundled dataset):

```sh
mirna-pipeline --version
```
```r
vignette("getting-started", package = "mirnaTherapeutics")
```

## Data layout

Reference data is **not** bundled. The tutorial
[`analysis.Rmd`](analysis.Rmd) explains how to get each file, and downloads the
ones that can be downloaded automatically. Point `--data-dir` at a folder like:

```
data/
  reference/
    dbDEMC/            dbDEMC_MiRExpAll.tsv, dbDEMC_experiments.tsv, dbDEMC_datasets.tsv
    cosmic_cgc_oncogenes.txt, cosmic_cgc_tumor_suppressors.txt   # COSMIC data, comma-separated
  input/
    OV_expression.csv, COAD_expression.csv                       # tumour-vs-normal expression tables
  processed/               # written by the pipeline (optional multiMiR caches go here)
```

Results go to `<data-dir>/../results/` unless `--out-dir` is given. Check a
data folder with:

```sh
mirna-pipeline check-data --data-dir data
```

Bundled with the package: the cancer-hallmark gene sets
(`inst/extdata/cancer_hallmarks.gmt`), taken from the consensus hallmark gene
set of Menyhart et al. (2025)\*, and a precomputed colorectal survival table
(`survival_colorectal_tcga.csv`).

The expression tables (`input/<TISSUE>_expression.csv`) can be any tumour-vs-normal
differential gene expression list in the five-column format described in the
tutorial (section 2.2). We used tables downloaded from
[OncoDB](https://oncodb.org/).

\* Menyhart O, Kothalawala WJ, Győrffy B. A gene set enrichment analysis for cancer hallmarks. *J Pharm Anal*. 2025;15(5):101065. [doi:10.1016/j.jpha.2024.101065](https://doi.org/10.1016/j.jpha.2024.101065)

## Tutorial

[`analysis.Rmd`](analysis.Rmd) is a step-by-step tutorial that runs the full
analysis for colorectal cancer: getting the reference data, every pipeline
step, and the final ranking. Open it in RStudio and knit it, or run:

```r
rmarkdown::render("analysis.Rmd")
```

## Use

```sh
# everything except TCGA survival
mirna-pipeline run --tissue ovarian    --data-dir data
mirna-pipeline run --tissue colorectal --data-dir data

# offline: reuse caches, skip KEGG (which queries the KEGG web service)
mirna-pipeline run --tissue ovarian --data-dir data --no-live --no-kegg

# individual steps
mirna-pipeline stage1 --tissue colorectal --data-dir data
mirna-pipeline score  --tissue ovarian --data-dir data --survival-file my_survival.csv
```

From R:

```r
library(mirnaTherapeutics)
cfg <- load_config("ovarian")
run_pipeline("ovarian", data_dir = "data", steps = c("stage1", "stage2"))
```

### Survival

Ovarian uses the survival table computed by `mirna-pipeline survival`
(`results/survival_validation_ovarian.csv`). **Colorectal uses
a precomputed table bundled with the package** (TCGA-COAD/READ, n = 572, 1,387
miRNAs). To use freshly computed colorectal survival instead, run `survival` and
pass the output to `score` with `--survival-file`.

```sh
mirna-pipeline download-tcga --tissue ovarian --gdc-dir ~/GDCdata_OV      # network, ~30 MB
mirna-pipeline survival      --tissue ovarian --data-dir data --gdc-dir ~/GDCdata_OV
```

Keep the GDC cache **outside** OneDrive or other on-demand sync folders.

## Adding another cancer

Copy `inst/config/ovarian.yml` and edit it, then pass its path as `--tissue`:

```yaml
tissue: pancreatic
dbdemc_cancer_types: ["pancreatic cancer"]   # CancerType strings in dbDEMC
oncodb_table: PAAD_expression.csv            # in <data-dir>/input/
tcga_projects: ["TCGA-PAAD"]
hallmark_preset: Pan-Cancer                  # Pan-Cancer, Ovarian, Colorectal or HGSOC
candidates: ["hsa-miR-34a-5p"]               # miRNAs to annotate in go-kegg
survival_file: survival_validation_pancreatic.csv
```

Any parameter in `inst/config/default_params.yml` can be overridden in this file
or with `--config`.

## Try it without any data

```r
library(mirnaTherapeutics)
d <- example_data_dir()                       # tiny synthetic dbDEMC tables
res <- stage1_build_de_mirnas(load_config("ovarian"), d, verbose = FALSE)
res$gated$miRNA
compute_therapeutic_index(example_enrichment, "Ovarian")
```

## Citing

`citation("mirnaTherapeutics")`

## Tests

```r
testthat::test_local()
```

Unit tests use small synthetic fixtures and need no reference data.

## Licence

`mirnaTherapeutics` is released under the MIT licence (see [LICENSE.md](LICENSE.md)).

The bundled hallmark gene sets come from Menyhart et al. (2025) and remain
subject to that publication's terms. Data downloaded by the pipeline (dbDEMC,
OncoDB, multiMiR, COSMIC, TCGA) is covered by the terms of its original source.
