# Small synthetic dbDEMC-like tables for Stage 1 tests.
#
# Datasets D1-D4 are valid ovarian tumour-vs-normal studies. E1b is a second,
# smaller experiment from D1 (not independent). E5 is a within-tumour contrast
# (high grade vs low grade) and E6 a cell-line contrast; both must be excluded.

make_stage1_fixture <- function() {
  exps <- data.frame(
    ExperimentID = c("E1", "E1b", "E2", "E3", "E4", "E5", "E6"),
    SourceDataID = c("D1", "D1", "D2", "D3", "D4", "D5", "D6"),
    CancerType = "ovarian cancer",
    CancerSubtype = "null",
    ExperimentalDesign = c(rep("cancer vs normal", 5), "high grade vs low grade",
                           "cancer vs normal"),
    SampleCase = "tumour", SampleControl = "normal",
    NumberOfCase = c(20, 5, 20, 20, 20, 20, 20),
    NumberOfControl = c(20, 5, 20, 20, 20, 20, 20),
    miRNAcount = 500, numberUp = 10, numberDown = 10,
    QuantificationSoftware = "limma", Species = "Homo sapiens",
    Cellline = c(rep("null", 6), "SKOV3"),
    stringsAsFactors = FALSE)

  datasets <- data.frame(
    SourceDataID = paste0("D", 1:6), GEOplatform = "GPL1", Instrument = "array",
    PubmedID = 1:6, stringsAsFactors = FALSE)

  rec <- function(mir, exp, lfc, p) {
    data.frame(ExperimentID = exp, Species = "Homo sapiens", miRBaseID = mir,
               logFC = lfc, Pvalue = p, adjPvalue = pmin(1, p * 10), AveExpr = 5,
               stringsAsFactors = FALSE)
  }
  main <- c("E1", "E2", "E3", "E4")
  mirexp <- rbind(
    # consistently DOWN in all four independent datasets -> passes the gate
    rec("hsa-miR-down", main, -2.5, 1e-4),
    # the non-independent small experiment from D1 must lose to the larger E1
    rec("hsa-miR-down", "E1b", -0.1, 0.9),
    # consistently UP in tumour, but DOWN in the within-tumour contrast E5 and
    # the cell-line contrast E6: the flaw that once put miR-205-5p at rank 1
    rec("hsa-miR-up", main, 3, 1e-4),
    rec("hsa-miR-up", c("E5", "E6"), -2, 1e-6),
    # assayed in a single dataset only -> fails min_datasets
    rec("hsa-miR-single", "E1", -3, 1e-5),
    # down in two datasets, up in two -> median ~ 0 -> fails
    rec("hsa-miR-mixed", c("E1", "E2"), -2, 1e-4),
    rec("hsa-miR-mixed", c("E3", "E4"), 2, 1e-4)
  )
  # the real MiRExpAll table carries the dataset of each experiment
  mirexp$SourceDataID <- exps$SourceDataID[match(mirexp$ExperimentID, exps$ExperimentID)]
  list(mirexp = mirexp, expmeta = exps, datasets = datasets)
}

test_cfg <- function(tissue = "ovarian") load_config(tissue)
