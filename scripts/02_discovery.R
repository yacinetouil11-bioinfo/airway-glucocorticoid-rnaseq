# Dexamethasone response in GSE52778

suppressPackageStartupMessages({
  library(DESeq2)
  library(org.Hs.eg.db)
})
source("R/config.R")
source("R/functions.R")
set.seed(CFG$seed)
dir.create("results", showWarnings = FALSE)

cohort <- readRDS("data/GSE52778.rds")
meta <- cohort$meta
meta$donor <- factor(meta$donor)
meta$treatment <- factor(meta$treatment, levels = c("control", "steroid"))
counts <- filter_low_counts(cohort$counts, CFG$min_count, CFG$min_samples)

fit <- fit_deseq(
  counts, meta, ~ donor + treatment,
  contrast = c("treatment", "steroid", "control"),
  fdr = CFG$fdr, lfc_threshold = CFG$lfc_threshold
)
res <- fit$table
res$lfc_shrunk <- lfcShrink(
  fit$dds,
  coef = "treatment_steroid_vs_control", type = "apeglm", quiet = TRUE
)$log2FoldChange

# Gene symbols, and Entrez IDs to match the GEO count tables
res$symbol <- unname(mapIds(org.Hs.eg.db, res$gene, "SYMBOL", "ENSEMBL"))
ids <- AnnotationDbi::select(org.Hs.eg.db, res$gene, "ENTREZID", "ENSEMBL")
ids <- one_to_one(ids$ENSEMBL, ids$ENTREZID)
res$entrez <- ids$to[match(res$gene, ids$from)]

res$signature <- !is.na(res$padj_thr) & res$padj_thr < CFG$fdr

pca <- plotPCA(vst(fit$dds, blind = TRUE), intgroup = c("donor", "treatment"), returnData = TRUE)

saveRDS(list(res = res, counts = counts, meta = meta, pca = pca), "results/discovery.rds")
write.csv(res[order(res$pvalue), ], "results/discovery_genes.csv", row.names = FALSE)

message("Genes tested: ", nrow(res))
message("FDR < ", CFG$fdr, ": ", n_sig(res$padj))
message("Signature: ", sum(res$signature))
