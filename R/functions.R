filter_low_counts <- function(counts, min_count = 10, min_samples = 4) {
  stopifnot(is.matrix(counts), min_samples <= ncol(counts))
  keep <- rowSums(counts >= min_count) >= min_samples
  counts[keep, , drop = FALSE]
}

check_alignment <- function(counts, meta) {
  if (!identical(colnames(counts), as.character(meta$sample))) {
    stop("Count columns and metadata rows are not in the same order", call. = FALSE)
  }
  invisible(TRUE)
}

# All ways to swap treatment labels within donors, so the paired design is kept.
# Leaves out the real labels, their mirror image, and mirror-image duplicates.
within_donor_swaps <- function(donor, treated) {
  stopifnot(is.logical(treated), all(table(donor, treated) == 1))
  donor <- as.character(donor)
  ids <- sort(unique(donor))
  grid <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), length(ids))))
  colnames(grid) <- ids
  grid <- grid[!grid[, 1] & rowSums(grid) > 0, , drop = FALSE]
  lapply(seq_len(nrow(grid)), function(i) xor(treated, grid[i, donor]))
}

# Keeps identifiers that map one-to-one
one_to_one <- function(from, to) {
  map <- unique(data.frame(from = as.character(from), to = as.character(to)))
  map <- map[complete.cases(map), ]
  ambiguous <- map$from %in% map$from[duplicated(map$from)] |
    map$to %in% map$to[duplicated(map$to)]
  map[!ambiguous, ]
}

# P-values are adjusted over the signature genes only, since only those are tested
replicate_signature <- function(discovery, cohort, signature, fdr = 0.05) {
  m <- merge(
    discovery[discovery$gene %in% signature, c("gene", "lfc")],
    cohort[, c("gene", "lfc", "pvalue")],
    by = "gene", suffixes = c("_discovery", "_cohort")
  )
  m <- m[!is.na(m$lfc_cohort) & !is.na(m$pvalue), ]
  m$padj <- p.adjust(m$pvalue, "BH")
  m$same_direction <- sign(m$lfc_discovery) == sign(m$lfc_cohort)
  m$replicated <- m$same_direction & m$padj < fdr
  m
}

# padj tests log2FC = 0, padj_thr tests |log2FC| <= lfc_threshold
fit_deseq <- function(counts, meta, design, contrast, fdr = 0.05, lfc_threshold = 1) {
  check_alignment(counts, meta)
  dds <- DESeq2::DESeqDataSetFromMatrix(counts, meta, design)
  dds <- DESeq2::DESeq(dds, quiet = TRUE)
  res <- DESeq2::results(dds, contrast = contrast, alpha = fdr)
  res_thr <- DESeq2::results(
    dds,
    contrast = contrast, alpha = fdr,
    lfcThreshold = lfc_threshold, altHypothesis = "greaterAbs"
  )
  table <- data.frame(
    gene = rownames(res),
    base_mean = res$baseMean,
    lfc = res$log2FoldChange,
    se = res$lfcSE,
    stat = res$stat,
    pvalue = res$pvalue,
    padj = res$padj,
    padj_thr = res_thr$padj
  )
  list(table = table, dds = dds)
}

n_sig <- function(p, fdr = 0.05) sum(p < fdr, na.rm = TRUE)
