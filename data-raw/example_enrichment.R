# Builds data/example_enrichment.rda: a tiny hallmark-enrichment table in the
# shape returned by stage4_hallmarks(), for examples and tests. Synthetic.
hm <- c("GENOME INSTABILITY", "SUSTAINED ANGIOGENESIS", "EVADING GROWTH SUPPRESSORS",
        "RESISTING CELL DEATH", "TISSUE INVASION AND METASTASIS",
        "TUMOR-PROMOTING INFLAMMATION", "SUSTAINING PROLIFERATIVE SIGNALING",
        "REPLICATIVE IMMORTALITY", "EVADING IMMUNE DESTRUCTION",
        "REPROGRAMMING ENERGY METABOLISM")
mk <- function(mir, padj, pval, ratio = "10/100") {
  data.frame(ID = hm, Description = hm, GeneRatio = ratio, BgRatio = "300/3500",
             pvalue = pval, p.adjust = padj, qvalue = padj, geneID = NA_character_,
             Count = 10L, miRNA = mir, neglog10p = -log10(padj),
             stringsAsFactors = FALSE)
}
set.seed(1)
example_enrichment <- rbind(
  mk("hsa-miR-strong",   1e-6, 1e-7, "30/100"),                 # narrow, strong
  mk("hsa-miR-moderate", c(1e-3, 1e-3, 1e-2, 0.2, 0.3, 0.5, 0.6, 0.7, 0.8, 0.9),
                         c(1e-4, 1e-4, 1e-3, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)),
  mk("hsa-miR-broad",    rep(0.2, 10), rep(1e-3, 10)),          # modest everywhere
  mk("hsa-miR-flat",     rep(0.5, 10), rep(0.05, 10))           # nothing significant
)
usethis_free_save <- function(obj, name) {
  assign(name, obj)
  save(list = name, file = file.path("data", paste0(name, ".rda")), compress = "bzip2", version = 2)
}
usethis_free_save(example_enrichment, "example_enrichment")
