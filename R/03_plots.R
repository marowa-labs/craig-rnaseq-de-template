#!/usr/bin/env Rscript
# 03_plots.R
# Publication figures for the dexamethasone contrast:
#   volcano plot with known glucocorticoid targets labelled
#   MA plot comparing MLE and ashr-shrunken log2 fold changes
#   clustered heatmap of the top differentially expressed genes
#   dispersion-fit diagnostic
#
# Run from the repository root:
#   Rscript R/03_plots.R

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
})

source(file.path("R", "utils.R"))
config <- load_config()
ensure_output_dirs(config)
setwd(config$root)

required_objects <- c("dds.rds", "results_all.rds", "vsd_blind.rds")
missing_objects <- required_objects[!file.exists(path_in(config, config$objects_dir, required_objects))]
if (length(missing_objects) > 0) {
  stop("Missing objects: ", paste(missing_objects, collapse = ", "), ". Run 01_qc.R and 02_deseq2.R first.", call. = FALSE)
}

message_step("Loading DESeq2 objects")
dds <- readRDS(path_in(config, config$objects_dir, "dds.rds"))
results_all <- readRDS(path_in(config, config$objects_dir, "results_all.rds"))

# Heatmap values use a design-aware VST so treatment structure is not treated
# as unexplained variance. QC PCA remains the blind transformation from 01.
vsd <- vst(dds, blind = FALSE)
saveRDS(vsd, path_in(config, config$objects_dir, "vsd_blind_false.rds"))

plot_df <- results_all[!is.na(results_all$pvalue), , drop = FALSE]
plot_df$neg_log10_pvalue <- -log10(pmax(plot_df$pvalue, .Machine$double.xmin))
plot_df$label <- ifelse(!is.na(plot_df$symbol) & nzchar(plot_df$symbol), plot_df$symbol, plot_df$gene_id)
plot_df$status <- "Not significant"
plot_df$status[plot_df$significant_padj & plot_df$log2FoldChange > 0] <- "Up in dexamethasone"
plot_df$status[plot_df$significant_padj & plot_df$log2FoldChange < 0] <- "Down in dexamethasone"
plot_df$status <- factor(
  plot_df$status,
  levels = c("Up in dexamethasone", "Down in dexamethasone", "Not significant")
)

# Label the known glucocorticoid targets plus the strongest additional hits.
known_labels <- plot_df[plot_df$symbol %in% config$known_targets, , drop = FALSE]
ranked <- plot_df[plot_df$significant_padj, , drop = FALSE]
ranked <- ranked[order(ranked$padj, -abs(ranked$log2FoldChange)), , drop = FALSE]
top_labels <- utils::head(ranked, 12)
label_df <- unique(rbind(
  known_labels[, c("gene_id", "log2FoldChange", "neg_log10_pvalue", "label")],
  top_labels[, c("gene_id", "log2FoldChange", "neg_log10_pvalue", "label")]
))

message_step("Volcano plot")
volcano <- ggplot(plot_df, aes(x = log2FoldChange, y = neg_log10_pvalue, colour = status)) +
  geom_point(alpha = 0.65, size = 1.15, stroke = 0) +
  geom_vline(xintercept = c(-config$lfc_cutoff, config$lfc_cutoff), linetype = "dashed", colour = "#9AA5B1", linewidth = 0.3) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "#9AA5B1", linewidth = 0.3) +
  ggrepel::geom_text_repel(
    data = label_df,
    aes(label = label),
    size = 3.0,
    colour = "#1F2933",
    max.overlaps = 40,
    min.segment.length = 0,
    box.padding = 0.35,
    seed = 52778,
    show.legend = FALSE
  ) +
  scale_colour_manual(
    values = c(
      "Up in dexamethasone" = "#C44536",
      "Down in dexamethasone" = "#3D5A80",
      "Not significant" = "#D9E2EC"
    ),
    name = NULL
  ) +
  labs(
    title = "Dexamethasone versus untreated",
    subtitle = "ashr-shrunken log2 fold changes; labels include CRISPLD2 and other glucocorticoid targets",
    x = "Shrunken log2 fold change",
    y = expression(-log[10]~italic(p)),
    caption = "Dashed lines: |log2FC| = 1 and p = 0.05. Significance calls in the tables use padj < 0.05."
  ) +
  theme_publication() +
  theme(legend.position = "bottom")
save_ggplot(volcano, "volcano_dex", config, width = 8.0, height = 6.2)

message_step("MA plot")
ma_df <- rbind(
  data.frame(
    gene_id = results_all$gene_id,
    baseMean = results_all$baseMean,
    log2FoldChange = results_all$log2FoldChange_MLE,
    significant = results_all$significant_padj,
    estimator = "MLE (unshrunken)",
    stringsAsFactors = FALSE
  ),
  data.frame(
    gene_id = results_all$gene_id,
    baseMean = results_all$baseMean,
    log2FoldChange = results_all$log2FoldChange,
    significant = results_all$significant_padj,
    estimator = "ashr (shrunken)",
    stringsAsFactors = FALSE
  )
)
ma_df <- ma_df[is.finite(ma_df$baseMean) & ma_df$baseMean > 0 & is.finite(ma_df$log2FoldChange), , drop = FALSE]
ma_df$estimator <- factor(ma_df$estimator, levels = c("MLE (unshrunken)", "ashr (shrunken)"))

ma_plot <- ggplot(ma_df, aes(x = baseMean, y = log2FoldChange, colour = significant)) +
  geom_point(alpha = 0.45, size = 0.8, stroke = 0) +
  geom_hline(yintercept = 0, colour = "#1F2933", linewidth = 0.3) +
  scale_x_log10() +
  scale_colour_manual(
    values = c("TRUE" = "#C44536", "FALSE" = "#BCCCDC"),
    labels = c("TRUE" = "padj < 0.05", "FALSE" = "padj >= 0.05"),
    name = NULL
  ) +
  facet_wrap(~estimator, nrow = 1) +
  coord_cartesian(ylim = c(-6, 6)) +
  labs(
    title = "MA plot: unshrunken and shrunken fold changes",
    subtitle = "Shrinkage pulls low-count, high-variance estimates toward zero",
    x = "Mean of normalized counts",
    y = "log2 fold change",
    caption = "Y-axis is limited to [-6, 6] so the bulk of the distribution remains readable."
  ) +
  theme_publication() +
  theme(legend.position = "bottom")
save_ggplot(ma_plot, "ma_plot_shrinkage", config, width = 8.6, height = 5.2)

message_step("Heatmap of top differentially expressed genes")
sig <- results_all[results_all$significant_padj, , drop = FALSE]
sig <- sig[order(sig$padj, -abs(sig$log2FoldChange)), , drop = FALSE]
top_n <- min(config$heatmap_top_n, nrow(sig))
top_genes <- sig[seq_len(top_n), , drop = FALSE]
mat <- assay(vsd)[top_genes$gene_id, , drop = FALSE]
mat_z <- t(scale(t(mat)))
row_labels <- ifelse(!is.na(top_genes$symbol) & nzchar(top_genes$symbol), top_genes$symbol, top_genes$gene_id)
# Keep labels unique if two Ensembl IDs share a symbol.
if (anyDuplicated(row_labels)) {
  row_labels <- paste0(row_labels, " (", top_genes$gene_id, ")")
}
rownames(mat_z) <- row_labels

coldata <- as.data.frame(colData(dds))
annotation_col <- data.frame(
  dex = coldata[[config$condition_col]],
  cell = coldata[[config$block_col]],
  row.names = rownames(coldata)
)
annotation_colours <- list(
  dex = condition_colours,
  cell = c(N61311 = "#8DA0CB", N052611 = "#66C2A5", N080611 = "#FC8D62", N061011 = "#E78AC3")
)

de_heatmap <- pheatmap(
  mat_z,
  annotation_col = annotation_col,
  annotation_colors = annotation_colours,
  color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(255),
  breaks = seq(-2.5, 2.5, length.out = 256),
  border_color = NA,
  fontsize_row = 7,
  fontsize_col = 8,
  treeheight_row = 18,
  treeheight_col = 18,
  main = paste0("Top ", top_n, " DE genes (z-scored VST)"),
  silent = TRUE
)
save_pheatmap(de_heatmap, "heatmap_top_de_genes", config, width = 8.2, height = 9.0)

write_csv(
  data.frame(rank = seq_len(top_n), top_genes[, c("gene_id", "symbol", "log2FoldChange", "padj")], stringsAsFactors = FALSE),
  config,
  "heatmap_top_genes.csv"
)

message_step("Dispersion plot")
save_base_plot(
  function() {
    DESeq2::plotDispEsts(
      dds,
      main = "DESeq2 dispersion estimates",
      xlab = "Mean of normalized counts",
      ylab = "Dispersion"
    )
  },
  "dispersion_estimates",
  config,
  width = 6.8,
  height = 5.4
)

message_step("Figures written to ", config$figures_dir)
