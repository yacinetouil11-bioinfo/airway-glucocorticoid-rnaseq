# Hallmark gene set enrichment in each study

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
})
source("R/config.R")

hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
gene_sets <- split(
  as.character(hallmark$ncbi_gene),
  sub("^HALLMARK_", "", hallmark$gs_name)
)

discovery <- readRDS("results/discovery.rds")$res
discovery <- discovery[!is.na(discovery$entrez), ]
cohorts <- readRDS("results/replication.rds")$cohorts

ranks <- c(
  list(GSE52778 = setNames(discovery$stat, discovery$entrez)),
  lapply(cohorts, function(x) setNames(x$stat, x$gene))
)

run_gsea <- function(name) {
  set.seed(CFG$seed)
  stats <- ranks[[name]]
  stats <- sort(stats[is.finite(stats)], decreasing = TRUE)
  gsea <- fgsea(gene_sets, stats, minSize = 15, maxSize = 500, nproc = 1)
  data.frame(
    cohort = name,
    pathway = gsea$pathway,
    nes = gsea$NES,
    padj = gsea$padj,
    size = gsea$size
  )
}

gsea <- do.call(rbind, lapply(names(ranks), run_gsea))
write.csv(gsea, "results/hallmark_gsea.csv", row.names = FALSE)
