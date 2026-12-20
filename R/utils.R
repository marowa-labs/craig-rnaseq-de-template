# Shared helpers for paths, validation, plotting, and table export.
# Scripts are intended to be run from the repository root.

find_project_root <- function() {
  start <- normalizePath(getwd(), mustWork = TRUE)
  current <- start
  for (i in seq_len(6)) {
    if (file.exists(file.path(current, "data", "samplesheet.csv")) &&
        dir.exists(file.path(current, "R"))) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) break
    current <- parent
  }
  stop(
    "Could not find the repository root. Run scripts from the directory that contains data/samplesheet.csv.",
    call. = FALSE
  )
}

load_config <- function() {
  root <- find_project_root()
  cfg_path <- file.path(root, "R", "config.R")
  source(cfg_path, local = TRUE)
  config$root <- root
  config
}

ensure_output_dirs <- function(config) {
  dirs <- c(config$results_dir, config$figures_dir, config$tables_dir, config$objects_dir)
  for (d in dirs) {
    dir.create(file.path(config$root, d), recursive = TRUE, showWarnings = FALSE)
  }
  invisible(config)
}

path_in <- function(config, ...) {
  file.path(config$root, ...)
}

message_step <- function(...) {
  message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
}

# Publication theme used for every ggplot in the pipeline.
theme_publication <- function(base_size = 12) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, colour = "#1F2933"),
      plot.subtitle = ggplot2::element_text(colour = "#52606D", size = base_size - 1),
      plot.caption = ggplot2::element_text(colour = "#7B8794", size = base_size - 2, hjust = 0),
      axis.title = ggplot2::element_text(colour = "#1F2933"),
      axis.text = ggplot2::element_text(colour = "#3E4C59"),
      legend.title = ggplot2::element_text(face = "bold", size = base_size - 1),
      legend.position = "right",
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold"),
      plot.margin = ggplot2::margin(8, 12, 8, 8)
    )
}

condition_colours <- c(untrt = "#3D5A80", trt = "#C44536")
donor_shapes <- c(N61311 = 16, N052611 = 17, N080611 = 15, N061011 = 18)

save_ggplot <- function(plot, stub, config, width = 7.2, height = 5.2) {
  png_path <- path_in(config, config$figures_dir, paste0(stub, ".png"))
  svg_path <- path_in(config, config$figures_dir, paste0(stub, ".svg"))
  ggplot2::ggsave(png_path, plot = plot, width = width, height = height, dpi = 300, bg = "white")
  ggplot2::ggsave(svg_path, plot = plot, width = width, height = height, bg = "white")
  invisible(c(png = png_path, svg = svg_path))
}

save_base_plot <- function(plot_fun, stub, config, width = 7.2, height = 5.2, res = 300) {
  png_path <- path_in(config, config$figures_dir, paste0(stub, ".png"))
  svg_path <- path_in(config, config$figures_dir, paste0(stub, ".svg"))
  grDevices::png(png_path, width = width, height = height, units = "in", res = res, bg = "white")
  tryCatch(plot_fun(), finally = grDevices::dev.off())
  grDevices::svg(svg_path, width = width, height = height, bg = "white")
  tryCatch(plot_fun(), finally = grDevices::dev.off())
  invisible(c(png = png_path, svg = svg_path))
}

save_pheatmap <- function(heatmap_obj, stub, config, width = 8.4, height = 8.6) {
  save_base_plot(
    function() {
      grid::grid.newpage()
      grid::grid.draw(heatmap_obj$gtable)
    },
    stub,
    config,
    width = width,
    height = height
  )
}

write_csv <- function(df, config, filename) {
  out <- path_in(config, config$tables_dir, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "")
  invisible(out)
}

read_samplesheet <- function(config) {
  sheet_path <- path_in(config, config$samplesheet_file)
  if (!file.exists(sheet_path)) {
    stop("Samplesheet not found: ", sheet_path, call. = FALSE)
  }
  sheet <- utils::read.csv(sheet_path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c(config$sample_id_col, config$block_col, config$condition_col)
  missing_cols <- setdiff(required, names(sheet))
  if (length(missing_cols) > 0) {
    stop("Samplesheet is missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  if (anyDuplicated(sheet[[config$sample_id_col]])) {
    stop("Samplesheet contains duplicated sample identifiers in column ", config$sample_id_col, call. = FALSE)
  }
  sheet
}

# Load the example airway counts, or a client CSV when config$counts_source == "csv".
load_count_matrix <- function(config, samplesheet) {
  sample_ids <- as.character(samplesheet[[config$sample_id_col]])

  if (identical(config$counts_source, "airway")) {
    if (!requireNamespace("airway", quietly = TRUE)) {
      stop("The airway package is required for the example dataset.", call. = FALSE)
    }
    utils::data("airway", package = "airway", envir = environment())
    se <- get("airway", envir = environment())
    counts <- SummarizedExperiment::assay(se)
    coldata <- as.data.frame(SummarizedExperiment::colData(se))
    coldata$Run <- as.character(coldata$Run)
    if (!all(sample_ids %in% coldata$Run)) {
      stop("Samplesheet Run IDs are not a subset of the airway sample names.", call. = FALSE)
    }
    counts <- counts[, sample_ids, drop = FALSE]
    attr(counts, "airway_coldata") <- coldata[match(sample_ids, coldata$Run), , drop = FALSE]
    return(counts)
  }

  if (identical(config$counts_source, "csv")) {
    counts_path <- path_in(config, config$counts_file)
    if (!file.exists(counts_path)) {
      stop("Count matrix not found: ", counts_path, call. = FALSE)
    }
    raw <- utils::read.csv(counts_path, stringsAsFactors = FALSE, check.names = FALSE)
    if (ncol(raw) < 3) {
      stop("Count matrix must have a gene_id column and at least two sample columns.", call. = FALSE)
    }
    gene_ids <- as.character(raw[[1]])
    if (anyDuplicated(gene_ids)) {
      stop("Count matrix contains duplicated gene identifiers.", call. = FALSE)
    }
    mat <- as.matrix(raw[, -1, drop = FALSE])
    storage.mode(mat) <- "numeric"
    rownames(mat) <- gene_ids
    missing_samples <- setdiff(sample_ids, colnames(mat))
    if (length(missing_samples) > 0) {
      stop("Count matrix is missing samples: ", paste(missing_samples, collapse = ", "), call. = FALSE)
    }
    mat <- mat[, sample_ids, drop = FALSE]
    if (anyNA(mat) || any(mat < 0) || any(abs(mat - round(mat)) > 1e-6)) {
      stop("Count matrix must contain non-negative integer counts.", call. = FALSE)
    }
    storage.mode(mat) <- "integer"
    return(mat)
  }

  stop("config$counts_source must be 'airway' or 'csv'.", call. = FALSE)
}

validate_design_table <- function(samplesheet, config) {
  condition <- as.character(samplesheet[[config$condition_col]])
  block <- as.character(samplesheet[[config$block_col]])
  expected <- c(config$condition_denominator, config$condition_numerator)
  if (!all(expected %in% condition)) {
    stop(
      "Condition column must contain both '",
      config$condition_denominator, "' and '", config$condition_numerator, "'.",
      call. = FALSE
    )
  }
  # Paired design: every donor should contribute both treatment levels.
  tab <- table(block, condition)
  if (!all(expected %in% colnames(tab)) || any(tab[, expected] < 1)) {
    stop("Paired design check failed: each donor must have both treatment levels.", call. = FALSE)
  }
  invisible(tab)
}

annotate_genes <- function(gene_ids) {
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("AnnotationDbi and org.Hs.eg.db are required for gene annotation.", call. = FALSE)
  }
  keys <- unique(as.character(gene_ids))
  symbol <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = keys,
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  entrez <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = keys,
    column = "ENTREZID",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  gene_name <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = keys,
    column = "GENENAME",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  data.frame(
    gene_id = keys,
    symbol = unname(symbol[keys]),
    entrez_id = unname(entrez[keys]),
    gene_name = unname(gene_name[keys]),
    stringsAsFactors = FALSE
  )
}

format_pvalue <- function(x) {
  ifelse(is.na(x), NA_character_, formatC(x, format = "e", digits = 2))
}

# Dotplot of the most significant enrichment terms.
# GeneRatio and BgRatio are stored by clusterProfiler as "hit/total" strings.
enrichment_dotplot <- function(tbl, title, subtitle, n = 15L) {
  if (nrow(tbl) == 0) {
    stop("Cannot draw an enrichment dotplot from an empty table.", call. = FALSE)
  }
  tbl <- tbl[order(tbl$p.adjust, tbl$pvalue), , drop = FALSE]
  tbl <- utils::head(tbl, n)
  parse_ratio <- function(x) {
    parts <- strsplit(as.character(x), "/", fixed = TRUE)
    vapply(parts, function(p) as.numeric(p[1]) / as.numeric(p[2]), numeric(1))
  }
  tbl$gene_ratio <- parse_ratio(tbl$GeneRatio)
  tbl$Description <- factor(tbl$Description, levels = rev(unique(tbl$Description)))
  ggplot2::ggplot(tbl, ggplot2::aes(x = gene_ratio, y = Description, size = Count, colour = p.adjust)) +
    ggplot2::geom_point() +
    ggplot2::scale_colour_gradient(
      low = "#C44536",
      high = "#3D5A80",
      trans = "log10",
      name = "Adjusted p"
    ) +
    ggplot2::scale_size_continuous(name = "Gene count", range = c(3, 9)) +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = "Gene ratio",
      y = NULL,
      caption = "Top 15 terms by adjusted p-value."
    ) +
    theme_publication(base_size = 11) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 9))
}
