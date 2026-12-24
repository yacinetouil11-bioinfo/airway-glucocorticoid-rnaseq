# Test the discovery signature in GSE130715 and GSE94335

suppressPackageStartupMessages(library(DESeq2))
source("R/config.R")
source("R/functions.R")
set.seed(CFG$seed)

discovery <- readRDS("results/discovery.rds")$res
discovery <- discovery[!is.na(discovery$entrez), ]
discovery$ensembl <- discovery$gene
discovery$gene <- discovery$entrez

signature <- discovery$gene[discovery$signature]
background <- discovery$gene[which(discovery$pvalue > 0.5)]

fit_cohort <- function(name, design) {
  cohort <- readRDS(file.path("data", paste0(name, ".rds")))
  meta <- cohort$meta
  meta[-1] <- lapply(meta[-1], factor)
  fit_deseq(
    filter_low_counts(cohort$counts, CFG$min_count, CFG$min_samples), meta, design,
    contrast = c("treatment", "steroid", "control"),
    fdr = CFG$fdr, lfc_threshold = CFG$lfc_threshold
  )$table
}

cohorts <- list(
  GSE130715 = fit_cohort("GSE130715", ~ donor + treatment),
  GSE94335 = fit_cohort("GSE94335", ~ disease + treatment)
)

replicated <- lapply(cohorts, replicate_signature,
  discovery = discovery, signature = signature, fdr = CFG$fdr
)
replicated_bg <- lapply(cohorts, replicate_signature,
  discovery = discovery, signature = background, fdr = CFG$fdr
)

summary_table <- do.call(rbind, lapply(names(cohorts), function(name) {
  sig <- replicated[[name]]
  bg <- replicated_bg[[name]]
  data.frame(
    cohort = name,
    signature_genes = length(signature),
    testable = nrow(sig),
    same_direction = mean(sig$same_direction),
    replicated_n = sum(sig$replicated),
    replicated = mean(sig$replicated),
    pearson_r = cor(sig$lfc_discovery, sig$lfc_cohort),
    background_n = nrow(bg),
    background_same_direction = mean(bg$same_direction),
    background_replicated = mean(bg$replicated)
  )
}))

# Genes confirmed in both studies
core_genes <- Reduce(intersect, lapply(replicated, function(x) x$gene[x$replicated]))
core <- discovery[
  match(core_genes, discovery$gene),
  c("symbol", "ensembl", "entrez", "lfc", "lfc_shrunk", "padj_thr")
]
for (name in names(cohorts)) {
  fit <- replicated[[name]]
  core[[paste0("lfc_", name)]] <- fit$lfc_cohort[match(core_genes, fit$gene)]
}
core <- core[order(-abs(core$lfc_shrunk)), ]

saveRDS(
  list(cohorts = cohorts, replicated = replicated, summary = summary_table, core = core),
  "results/replication.rds"
)
write.csv(summary_table, "results/replication_summary.csv", row.names = FALSE)
write.csv(core, "results/core_signature.csv", row.names = FALSE)

print(summary_table, digits = 3)
message("Confirmed in both studies: ", nrow(core))
