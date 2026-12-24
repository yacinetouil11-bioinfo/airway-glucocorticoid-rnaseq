# Does the discovery result depend on the method, one donor or the pairing?

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(parallel)
})
source("R/config.R")
source("R/functions.R")
set.seed(CFG$seed)

discovery <- readRDS("results/discovery.rds")
counts <- discovery$counts
meta <- discovery$meta
res <- discovery$res

# edgeR and limma-voom, same design as DESeq2
design <- model.matrix(~ donor + treatment, meta)
dge <- normLibSizes(DGEList(counts))

edger <- glmQLFit(estimateDisp(dge, design), design)
edger <- glmQLFTest(edger, coef = "treatmentsteroid")$table

voom_fit <- eBayes(lmFit(voom(dge, design), design))
voom_fit <- topTable(voom_fit, coef = "treatmentsteroid", number = Inf, sort.by = "none")

methods <- data.frame(
  gene = res$gene,
  lfc_deseq2 = res$lfc,
  lfc_edger = edger$logFC,
  lfc_voom = voom_fit$logFC,
  sig_deseq2 = !is.na(res$padj) & res$padj < CFG$fdr,
  sig_edger = p.adjust(edger$PValue, "BH") < CFG$fdr,
  sig_voom = voom_fit$adj.P.Val < CFG$fdr
)

# DESeq2 again on changed versions of the data
paired <- ~ donor + treatment
runs <- list()

swaps <- within_donor_swaps(meta$donor, meta$treatment == "steroid")
for (i in seq_along(swaps)) {
  swapped <- meta
  swapped$treatment <- factor(
    ifelse(swaps[[i]], "steroid", "control"),
    levels = c("control", "steroid")
  )
  runs[[length(runs) + 1]] <- list(
    type = "label swap", name = paste("swap", i), meta = swapped, design = paired
  )
}
for (donor in levels(meta$donor)) {
  runs[[length(runs) + 1]] <- list(
    type = "donor left out", name = donor,
    meta = droplevels(meta[meta$donor != donor, ]), design = paired
  )
}
runs[[length(runs) + 1]] <- list(
  type = "pairing ignored", name = "unpaired", meta = meta, design = ~treatment
)

cl <- makeCluster(CFG$workers)
clusterExport(cl, c("counts", "CFG", "check_alignment", "fit_deseq"))
invisible(clusterCall(cl, .libPaths, .libPaths()))
fits <- parLapplyLB(cl, runs, function(run) {
  fit_deseq(
    counts[, run$meta$sample], run$meta, run$design,
    contrast = c("treatment", "steroid", "control"),
    fdr = CFG$fdr, lfc_threshold = CFG$lfc_threshold
  )$table
})
stopCluster(cl)

signature <- res[res$signature, ]
summarise_run <- function(run, fit) {
  fit_sig <- fit[match(signature$gene, fit$gene), ]
  data.frame(
    type = run$type,
    name = run$name,
    n_fdr = n_sig(fit$padj),
    n_signature = n_sig(fit$padj_thr),
    recovered = mean(!is.na(fit_sig$padj) & fit_sig$padj < CFG$fdr),
    same_direction = mean(sign(fit_sig$lfc) == sign(signature$lfc))
  )
}
refits <- do.call(rbind, Map(summarise_run, runs, fits))

saveRDS(list(methods = methods, refits = refits), "results/robustness.rds")
write.csv(refits, "results/robustness_refits.csv", row.names = FALSE)
print(refits, digits = 3)
