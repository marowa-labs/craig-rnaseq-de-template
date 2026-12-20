# Analysis configuration for the airway dexamethasone example.
# Client projects: edit these values, point `counts_file` at a gene-by-sample
# count matrix, and keep sample identifiers aligned with `samplesheet_file`.

config <- list(
  project_name = "craig-rnaseq-de-template",
  dataset_label = "airway (GSE52778; Himes et al., PLoS One 2014)",

  # Default example loads counts from the Bioconductor airway package.
  # Set counts_file to a CSV path (first column = gene_id) to analyse a client matrix.
  counts_source = "airway",
  counts_file = "data/counts.csv",
  samplesheet_file = "data/samplesheet.csv",
  sample_id_col = "Run",

  # Paired donor design. `cell` is the donor blocking factor.
  design_formula = "~ cell + dex",
  condition_col = "dex",
  condition_numerator = "trt",
  condition_denominator = "untrt",
  block_col = "cell",
  contrast_name = "dex_trt_vs_untrt",

  # Prefilter: keep genes with at least `min_count` reads in at least
  # `min_samples` libraries. Four matches the smaller treatment group.
  min_count = 10L,
  min_samples = 4L,

  padj_cutoff = 0.05,
  lfc_cutoff = 1,
  heatmap_top_n = 40L,

  # ashr shrinks the MLE and its standard error, so it does not refit counts.
  # That keeps it valid if DESeq2 later stores outlier-replaced counts
  # (GitHub issue #136). apeglm is recorded in the audit note as the
  # alternative estimator and is only applied with replaced counts when needed.
  shrink_type = "ashr",

  # Classic glucocorticoid-responsive genes used as a biological sanity check.
  # CRISPLD2 is the focal gene in Himes et al. 2014.
  known_targets = c("CRISPLD2", "DUSP1", "FKBP5", "PER1", "TSC22D3", "KLF15"),

  results_dir = "results",
  figures_dir = "results/figures",
  tables_dir = "results/tables",
  objects_dir = "results/objects"
)
