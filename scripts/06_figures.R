suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})
source("R/config.R")
source("R/functions.R")
source("R/theme.R")
set.seed(CFG$seed)
dir.create("figures", showWarnings = FALSE)

discovery <- readRDS("results/discovery.rds")
robustness <- readRDS("results/robustness.rds")
replication <- readRDS("results/replication.rds")
gsea <- read.csv("results/hallmark_gsea.csv")
res <- discovery$res

labelled <- c("FKBP5", "TSC22D3", "PER1", "KLF15", "ZBTB16", "DUSP1", "CRISPLD2", "VCAM1")

label_genes <- function(data) {
  geom_text_repel(
    data = data[data$symbol %in% labelled, ], aes(label = symbol),
    colour = COL$ink, size = 2.9, fontface = "italic", seed = 1,
    min.segment.length = 0, segment.size = 0.25, box.padding = 0.5, max.overlaps = Inf
  )
}

# Figure 1: PCA and volcano plot -----------------------------------------------

pca <- discovery$pca
pct <- round(100 * attr(pca, "percentVar"))

pca_plot <- ggplot(pca, aes(PC1, PC2)) +
  geom_line(aes(group = donor), colour = COL$muted, linewidth = 0.5) +
  geom_point(aes(fill = treatment), shape = 21, size = 4, colour = "white", stroke = 0.8) +
  geom_text_repel(
    data = pca[pca$treatment == "control", ], aes(label = donor),
    size = 2.9, colour = COL$ink2, seed = 1, box.padding = 0.6
  ) +
  scale_fill_manual(values = c(control = COL$control, steroid = COL$steroid), name = NULL) +
  labs(
    title = "PCA of discovery samples",
    subtitle = "Lines join samples from the same donor",
    x = paste0("PC1 (", pct[1], "%)"),
    y = paste0("PC2 (", pct[2], "%)")
  ) +
  theme_report()

volcano <- res[!is.na(res$padj), ]
volcano$logp <- pmin(-log10(volcano$padj), 100)
volcano$group <- "Other"
volcano$group[volcano$signature & volcano$lfc > 0] <- "Signature, up"
volcano$group[volcano$signature & volcano$lfc < 0] <- "Signature, down"
volcano <- volcano[order(volcano$signature), ]

volcano_plot <- ggplot(volcano, aes(lfc, logp)) +
  geom_point(aes(colour = group), size = 1, alpha = 0.75) +
  label_genes(volcano) +
  scale_colour_manual(
    values = c("Signature, up" = COL$up, "Signature, down" = COL$down, Other = COL$muted),
    breaks = c("Signature, up", "Signature, down", "Other"), name = NULL
  ) +
  guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  labs(
    title = "Dexamethasone vs control",
    subtitle = paste(sum(res$signature), "genes with |log2FC| > 1 at FDR 5%"),
    x = "log2 fold change",
    y = "-log10 adjusted p (capped at 100)"
  ) +
  theme_report()

fig1 <- pca_plot + volcano_plot + plot_layout(widths = c(1, 1.25))
save_fig(fig1, "01_discovery", width = 11, height = 5)

# Figure 2: robustness ---------------------------------------------------------

refits <- rbind(
  data.frame(type = "full data", n_fdr = n_sig(res$padj)),
  robustness$refits[, c("type", "n_fdr")]
)
refits$type <- factor(
  refits$type,
  levels = c("label swap", "pairing ignored", "donor left out", "full data"),
  labels = c("Treatment labels swapped", "Pairing ignored", "One donor left out", "Full data")
)

refit_plot <- ggplot(refits, aes(n_fdr, type, colour = type == "Treatment labels swapped")) +
  geom_point(size = 3.2, alpha = 0.85, position = position_jitter(0, 0.12, seed = 4)) +
  scale_colour_manual(values = c(COL$focus, COL$steroid), guide = "none") +
  scale_x_continuous(labels = scales::comma, limits = c(0, NA)) +
  labs(
    title = "Responding genes in each re-analysis",
    subtitle = "One point per DESeq2 run",
    x = "Genes at FDR 5%", y = NULL
  ) +
  theme_report()

methods <- robustness$methods
method_plot <- ggplot(methods, aes(lfc_deseq2, lfc_voom)) +
  geom_abline(colour = COL$ink2, linewidth = 0.3, linetype = 2) +
  geom_point(size = 0.6, alpha = 0.3, colour = COL$focus) +
  labs(
    title = "DESeq2 and limma-voom",
    subtitle = sprintf("r = %.3f", cor(methods$lfc_deseq2, methods$lfc_voom)),
    x = "log2 fold change, DESeq2", y = "log2 fold change, limma-voom"
  ) +
  theme_report()

fig2 <- refit_plot + method_plot + plot_layout(widths = c(1.25, 1))
save_fig(fig2, "02_robustness", width = 11, height = 4.6)

# Figure 3: replication --------------------------------------------------------

panels <- c(
  GSE130715 = "GSE130715: other laboratory, 6 donors",
  GSE94335 = "GSE94335: 17 donors, asthma and non-asthma"
)

points <- do.call(rbind, lapply(names(panels), function(name) {
  cbind(cohort = panels[[name]], replication$replicated[[name]])
}))
points$symbol <- res$symbol[match(points$gene, res$entrez)]
points$status <- ifelse(points$replicated, "Confirmed", "Not confirmed")

stats <- replication$summary
stats$cohort <- panels[stats$cohort]
stats$label <- sprintf(
  "  %d of %d confirmed (%.0f%%)\n  r = %.2f",
  stats$replicated_n, stats$testable, 100 * stats$replicated, stats$pearson_r
)

fig3 <- ggplot(points, aes(lfc_discovery, lfc_cohort)) +
  geom_hline(yintercept = 0, colour = COL$muted) +
  geom_vline(xintercept = 0, colour = COL$muted) +
  geom_abline(linetype = 2, colour = COL$ink2, linewidth = 0.3) +
  geom_point(aes(fill = status), shape = 21, colour = "white", size = 2.6, stroke = 0.4) +
  label_genes(points) +
  geom_text(
    data = stats, aes(x = -Inf, y = Inf, label = label),
    hjust = 0, vjust = 1.3, size = 3.5, colour = COL$ink, lineheight = 1
  ) +
  facet_wrap(~cohort) +
  scale_fill_manual(values = c(Confirmed = COL$focus, "Not confirmed" = COL$muted), name = NULL) +
  labs(
    title = "Signature genes in the confirmation studies",
    subtitle = "Confirmed: same direction and FDR below 5%",
    x = "log2 fold change, discovery (dexamethasone)",
    y = "log2 fold change, confirmation (budesonide)"
  ) +
  theme_report()
save_fig(fig3, "03_replication", width = 11, height = 5.4)

# Figure 4: core genes and pathways --------------------------------------------

core <- replication$core
core <- head(core[!is.na(core$symbol), ], 25)
heat <- data.frame(
  symbol = factor(core$symbol, levels = core$symbol[order(core$lfc)]),
  study = rep(c("GSE52778\n(discovery)", "GSE130715", "GSE94335"), each = nrow(core)),
  lfc = c(core$lfc, core$lfc_GSE130715, core$lfc_GSE94335)
)
heat$study <- factor(heat$study, levels = unique(heat$study))

heat_plot <- ggplot(heat, aes(study, symbol)) +
  geom_tile(aes(fill = lfc), colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.1f", lfc), colour = abs(lfc) > 3.2), size = 2.8) +
  scale_colour_manual(values = c(COL$ink, "white"), guide = "none") +
  scale_fill_gradient2(
    low = COL$down, mid = COL$mid, high = COL$up,
    limits = c(-5, 5), oob = scales::squish, name = "log2FC"
  ) +
  scale_x_discrete(position = "top") +
  labs(title = "Top 25 confirmed genes", x = NULL, y = NULL) +
  theme_report() +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_text(face = "italic"),
    legend.position = "right"
  )

# Pathways significant in the same direction in all three studies
consistent <- vapply(split(gsea, gsea$pathway), function(x) {
  nrow(x) == 3 && all(x$padj < CFG$fdr) && length(unique(sign(x$nes))) == 1
}, logical(1))
pathways <- gsea[gsea$pathway %in% names(which(consistent)), ]
pathways$label <- tools::toTitleCase(tolower(gsub("_", " ", pathways$pathway)))
pathways$label <- sub("Mtorc1", "mTORC1", pathways$label)
pathways$cohort <- factor(pathways$cohort, levels = c("GSE52778", "GSE130715", "GSE94335"))

pathway_plot <- ggplot(pathways, aes(nes, reorder(label, nes), shape = cohort)) +
  geom_vline(xintercept = 0, colour = COL$ink2, linewidth = 0.3) +
  geom_point(size = 3, colour = COL$focus, position = position_dodge(width = 0.55)) +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  labs(
    title = "Hallmark pathways shared by all three studies",
    subtitle = "FDR 5% and same direction in each",
    x = "Normalised enrichment score", y = NULL
  ) +
  theme_report()

fig4 <- heat_plot + pathway_plot + plot_layout(widths = c(1, 1.1))
save_fig(fig4, "04_core_biology", width = 12, height = 6.6)
