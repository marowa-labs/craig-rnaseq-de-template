#!/usr/bin/env Rscript
# 01_qc.R
# Load counts and the samplesheet, validate the paired design, and write
# quality-control figures: library sizes, variance-stabilised PCA, and a
# sample-to-sample distance heatmap.
#
# Example data: Bioconductor airway (GEO GSE52778). Counts are gene-level
# summaries already distributed with the package, so this template does not
# download FASTQ files.
#
# Run from the repository root:
#   Rscript R/01_qc.R

suppressPackageStartupMessages({
  library(DESeq2)
  library(SummarizedExperiment)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
})

source(file.path("R", "utils.R"))
config <- load_config()
ensure_output_dirs(config)
setwd(config$root)

message_step("Loading samplesheet and count matrix")
samplesheet <- read_samplesheet(config)
design_table <- validate_design_table(samplesheet, config)
counts <- load_count_matrix(config, samplesheet)

if (!identical(colnames(counts), as.character(samplesheet[[config$sample_id_col]]))) {
  stop("Count-matrix columns are not in the same order as the samplesheet.", call. = FALSE)
}
if (any(counts < 0) || anyNA(counts)) {
  stop("Count matrix contains negative values or missing counts.", call. = FALSE)
}

# Keep the samplesheet as colData. Factor levels put the untreated baseline first
# so the DESeq2 coefficient is treated versus untreated.
coldata <- samplesheet
rownames(coldata) <- coldata[[config$sample_id_col]]
coldata[[config$condition_col]] <- factor(
  coldata[[config$condition_col]],
  levels = c(config$condition_denominator, config$condition_numerator)
)
coldata[[config$block_col]] <- factor(coldata[[config$block_col]])

message_step("Library sizes")
lib_sizes <- data.frame(
  sample_id = colnames(counts),
  cell = as.character(coldata[[config$block_col]]),
  dex = as.character(coldata[[config$condition_col]]),
  library_size = as.numeric(colSums(counts)),
  genes_detected = as.integer(colSums(counts > 0)),
  stringsAsFactors = FALSE
)
lib_sizes$library_size_millions <- lib_sizes$library_size / 1e6
write_csv(lib_sizes, config, "library_sizes.csv")

lib_plot <- ggplot(lib_sizes, aes(x = reorder(sample_id, library_size), y = library_size_millions, fill = dex)) +
  geom_col(width = 0.75, colour = "white") +
  coord_flip() +
  scale_fill_manual(values = condition_colours, name = "Dexamethasone") +
  labs(
    title = "Library sizes",
    subtitle = "Total assigned gene counts per sample",
    x = NULL,
    y = "Library size (millions of counts)",
    caption = config$dataset_label
  ) +
  theme_publication()
save_ggplot(lib_plot, "library_sizes", config, width = 7.4, height = 4.8)

message_step("Building DESeqDataSet and applying the variance-stabilising transformation")
dds <- DESeqDataSetFromMatrix(
  countData = round(counts),
  colData = coldata,
  design = as.formula(config$design_formula)
)

# blind = TRUE: the transformation is estimated without using the design,
# which is the appropriate setting for unsupervised QC plots.
vsd <- vst(dds, blind = TRUE)

pca_data <- plotPCA(vsd, intgroup = c(config$condition_col, config$block_col), returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"), 1)
pca_data$sample_id <- rownames(pca_data)
pca_data$dex <- factor(pca_data[[config$condition_col]], levels = c("untrt", "trt"))
pca_data$cell <- factor(pca_data[[config$block_col]])

pca_plot <- ggplot(pca_data, aes(x = PC1, y = PC2, colour = dex, shape = cell)) +
  geom_point(size = 3.6, stroke = 0.9) +
  scale_colour_manual(values = condition_colours, name = "Dexamethasone") +
  scale_shape_manual(values = donor_shapes, name = "Donor") +
  labs(
    title = "PCA of variance-stabilised counts",
    subtitle = "Colour marks dexamethasone treatment; shape marks donor",
    x = paste0("PC1 (", percent_var[1], "% variance)"),
    y = paste0("PC2 (", percent_var[2], "% variance)"),
    caption = "Variance-stabilising transformation with blind = TRUE."
  ) +
  theme_publication()
save_ggplot(pca_plot, "pca_vst", config, width = 7.4, height = 5.4)

write_csv(
  data.frame(
    sample_id = pca_data$sample_id,
    cell = as.character(pca_data$cell),
    dex = as.character(pca_data$dex),
    PC1 = pca_data$PC1,
    PC2 = pca_data$PC2,
    PC1_percent_variance = percent_var[1],
    PC2_percent_variance = percent_var[2],
    stringsAsFactors = FALSE
  ),
  config,
  "pca_coordinates.csv"
)

message_step("Sample-to-sample distances")
sample_dists <- dist(t(assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dists)
annotation <- data.frame(
  dex = coldata[[config$condition_col]],
  cell = coldata[[config$block_col]],
  row.names = rownames(coldata)
)
annotation_colours <- list(
  dex = condition_colours,
  cell = c(N61311 = "#8DA0CB", N052611 = "#66C2A5", N080611 = "#FC8D62", N061011 = "#E78AC3")
)

distance_heatmap <- pheatmap(
  sample_dist_matrix,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  annotation_col = annotation,
  annotation_colors = annotation_colours,
  color = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
  border_color = NA,
  fontsize = 9,
  main = "Sample-to-sample distances (VST)",
  silent = TRUE
)
save_pheatmap(distance_heatmap, "sample_distance_heatmap", config, width = 7.6, height = 6.6)

write.csv(
  sample_dist_matrix,
  path_in(config, config$tables_dir, "sample_distances.csv"),
  quote = FALSE
)

qc_summary <- data.frame(
  n_samples = ncol(counts),
  n_genes_raw = nrow(counts),
  n_donors = nlevels(coldata[[config$block_col]]),
  design = config$design_formula,
  min_library_size = min(lib_sizes$library_size),
  max_library_size = max(lib_sizes$library_size),
  median_library_size = stats::median(lib_sizes$library_size),
  pc1_percent_variance = percent_var[1],
  pc2_percent_variance = percent_var[2],
  stringsAsFactors = FALSE
)
write_csv(qc_summary, config, "qc_summary.csv")

saveRDS(dds, path_in(config, config$objects_dir, "dds_unfiltered.rds"))
saveRDS(vsd, path_in(config, config$objects_dir, "vsd_blind.rds"))
saveRDS(coldata, path_in(config, config$objects_dir, "coldata.rds"))

message_step("QC complete")
message_step(
  "Samples: ", ncol(counts),
  "; genes: ", nrow(counts),
  "; median library size: ", format(stats::median(lib_sizes$library_size), big.mark = ",")
)
print(design_table)
