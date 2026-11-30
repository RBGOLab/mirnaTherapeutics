# Builds inst/extdata/example_dbdemc/: a tiny synthetic dbDEMC-shaped reference
# (three tab-separated tables) for examples, the vignette and tests.
#
# Datasets D1-D4 are valid tumour-vs-normal studies; E1b is a smaller second
# experiment from D1 (not independent); E5 is a within-tumour contrast and E6 a
# cell-line contrast, both of which Stage 1 must exclude.
exps <- data.frame(
  ExperimentID = c("E1", "E1b", "E2", "E3", "E4", "E5", "E6"),
  SourceDataID = c("D1", "D1", "D2", "D3", "D4", "D5", "D6"),
  CancerType = "ovarian cancer", CancerSubtype = "null",
  ExperimentalDesign = c(rep("cancer vs normal", 5), "high grade vs low grade",
                         "cancer vs normal"),
  SampleCase = "tumour", SampleControl = "normal",
  NumberOfCase = c(20, 5, 20, 20, 20, 20, 20),
  NumberOfControl = c(20, 5, 20, 20, 20, 20, 20),
  miRNAcount = 500, numberUp = 10, numberDown = 10,
  QuantificationSoftware = "limma", Species = "Homo sapiens",
  Cellline = c(rep("null", 6), "SKOV3"), stringsAsFactors = FALSE)
datasets <- data.frame(SourceDataID = paste0("D", 1:6), GEOplatform = "GPL1",
                       Instrument = "array", PubmedID = 1:6, stringsAsFactors = FALSE)
rec <- function(mir, exp, lfc, p) {
  data.frame(ExperimentID = exp, Species = "Homo sapiens", miRBaseID = mir,
             logFC = lfc, Pvalue = p, adjPvalue = pmin(1, p * 10), AveExpr = 5,
             stringsAsFactors = FALSE)
}
main <- c("E1", "E2", "E3", "E4")
mirexp <- rbind(
  rec("hsa-miR-down", main, -2.5, 1e-4),        # consistently down -> passes
  rec("hsa-miR-down", "E1b", -0.1, 0.9),         # non-independent, loses to E1
  rec("hsa-miR-up", main, 3, 1e-4),              # up in tumour -> must fail ...
  rec("hsa-miR-up", c("E5", "E6"), -2, 1e-6),    # ... despite looking down here
  rec("hsa-miR-single", "E1", -3, 1e-5),         # one dataset only -> fails
  rec("hsa-miR-mixed", c("E1", "E2"), -2, 1e-4), # conflicting direction -> fails
  rec("hsa-miR-mixed", c("E3", "E4"), 2, 1e-4))
mirexp$SourceDataID <- exps$SourceDataID[match(mirexp$ExperimentID, exps$ExperimentID)]

out <- file.path("inst", "extdata", "example_dbdemc")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
tsv <- function(x, f) utils::write.table(x, file.path(out, f), sep = "\t",
                                         row.names = FALSE, quote = FALSE)
tsv(mirexp, "dbDEMC_MiRExpAll.tsv")
tsv(exps, "dbDEMC_experiments.tsv")
tsv(datasets, "dbDEMC_datasets.tsv")
