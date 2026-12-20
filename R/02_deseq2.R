#!/usr/bin/env Rscript
# 02_deseq2.R
# Fit a paired DESeq2 model, shrink log2 fold changes with ashr, annotate
# genes, and audit outlier replacement / DESeq2 issue #136.
#
# Why ~ cell + dex:
#   Each of the four donors contributed an untreated and a dexamethasone-treated
#   library. Donor identity shifts baseline expression. Including `cell` as a
#   blocking factor estimates the dexamethasone effect within donor, which is
#   the comparison the experiment was designed to support. A treatment-only
#   model (~ dex) would treat the eight libraries as independent and leave
#   donor variation in the residual.
#
# Shrinkage:
#   Wald p-values and adjusted p-values come from the MLE fit.
#   Reported fold changes used for ranking and plots are ashr-shrunken LFCs.
#   ashr uses the MLE and its standard error, so it does not refit the counts
#   and is unaffected by DESeq2 issue #136.
#
# Run from the repository root:
#   Rscript R/02_deseq2.R

suppressPackageStartupMessages({
  library(DESeq2)
  library(ashr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

source(file.path("R", "utils.R"))
config <- load_config()
ensure_output_dirs(config)
setwd(config$root)

dds_path <- path_in(config, config$objects_dir, "dds_unfiltered.rds")
if (!file.exists(dds_path)) {
  stop("Missing ", dds_path, ". Run R/01_qc.R first.", call. = FALSE)
}

message_step("Loading QC object and prefiltering low-count genes")
dds <- readRDS(dds_path)
n_genes_raw <- nrow(dds)

keep <- rowSums(counts(dds) >= config$min_count) >= config$min_samples
dds <- dds[keep, ]
message_step("Retained ", nrow(dds), " of ", n_genes_raw, " genes after prefiltering")

message_step("Fitting DESeq2 with design ", config$design_formula)
dds <- DESeq(dds, quiet = FALSE)

if (!config$contrast_name %in% resultsNames(dds)) {
  stop(
    "Expected coefficient ", config$contrast_name,
    " not found. Available: ", paste(resultsNames(dds), collapse = ", "),
    call. = FALSE
  )
}

message_step("Extracting MLE results for ", config$contrast_name)
res_mle <- results(
  dds,
  name = config$contrast_name,
  alpha = config$padj_cutoff,
  independentFiltering = TRUE
)

message_step("Shrinking log2 fold changes with ashr")
# type = "ashr" does not take a contrast refit of the count matrix.
res_shr <- lfcShrink(
  dds,
  coef = config$contrast_name,
  res = res_mle,
  type = config$shrink_type,
  quiet = TRUE
)

# ---------------------------------------------------------------------------
# DESeq2 issue #136 audit
# When a group has at least minReplicatesForReplace (default 7) samples,
# DESeq() may replace outlier counts, refit those genes, and store the
# replacement matrix in assays(dds)[["replaceCounts"]]. Original counts stay
# in counts(dds). lfcShrink(type = "apeglm") and type = "normal" historically
# refit the original counts while p-values came from the replaced fit.
# ashr is not affected. DESeq2 >= 1.54.1 adds useReplaced = TRUE for apeglm
# and normal. This airway example has 4 samples per treatment, so replacement
# is not attempted.
# ---------------------------------------------------------------------------
replace_present <- "replaceCounts" %in% assayNames(dds)
n_replaced_genes <- 0L
if (replace_present) {
  replaced_flag <- mcols(dds)$replace
  if (!is.null(replaced_flag)) {
    n_replaced_genes <- sum(replaced_flag %in% TRUE, na.rm = TRUE)
  }
}
replicates_per_condition <- as.integer(min(table(dds[[config$condition_col]])))
deseq2_version <- as.character(utils::packageVersion("DESeq2"))
use_replaced_available <- "useReplaced" %in% names(formals(lfcShrink))

issue_136_status <- if (!replace_present) {
  if (replicates_per_condition < 7L) {
    "unaffected: fewer than 7 replicates per group, so DESeq2 did not create replaceCounts"
  } else {
    "replaceCounts absent: outlier replacement did not store a replacement assay"
  }
} else if (identical(config$shrink_type, "ashr")) {
  "replaceCounts present; ashr remains valid because it shrinks the refit MLE and standard error"
} else {
  "replaceCounts present; apeglm/normal require useReplaced = TRUE or an equivalent replaced-count fit"
}

# For cohorts with n >= 7, record the apeglm fit that this template would use.
# The airway run does not need it, but the branch is executed only when a
# replacement assay exists so client projects inherit the safe path.
apeglm_note <- "apeglm not required for the primary airway results"
if (replace_present && requireNamespace("apeglm", quietly = TRUE)) {
  shrink_args <- list(
    dds = dds,
    coef = config$contrast_name,
    type = "apeglm",
    quiet = TRUE
  )
  if (use_replaced_available) {
    shrink_args$useReplaced <- TRUE
    apeglm_note <- "replaceCounts present; apeglm audit fit used useReplaced = TRUE"
  } else {
    dds_replaced <- dds
    counts(dds_replaced) <- assay(dds, "replaceCounts")
    shrink_args$dds <- dds_replaced
    apeglm_note <- "replaceCounts present; DESeq2 lacks useReplaced, so apeglm was fit on replaceCounts"
  }
  res_apeglm <- do.call(lfcShrink, shrink_args)
  saveRDS(res_apeglm, path_in(config, config$objects_dir, "res_apeglm.rds"))
}

audit <- data.frame(
  deseq2_version = deseq2_version,
  shrink_estimator = config$shrink_type,
  contrast = config$contrast_name,
  design = config$design_formula,
  replicates_per_condition_min = replicates_per_condition,
  min_replicates_for_replace_default = 7L,
  replaceCounts_present = replace_present,
  n_genes_outlier_replaced = n_replaced_genes,
  useReplaced_argument_available = use_replaced_available,
  issue_136_status = issue_136_status,
  apeglm_handling = apeglm_note,
  stringsAsFactors = FALSE
)
write_csv(audit, config, "shrinkage_audit.csv")
message_step("Issue #136 audit: ", issue_136_status)

message_step("Annotating Ensembl gene IDs")
annotation <- annotate_genes(rownames(dds))

assemble_results <- function(res_shrunk, res_unshrunk, annotation) {
  shr <- as.data.frame(res_shrunk)
  mle <- as.data.frame(res_unshrunk)
  out <- data.frame(
    gene_id = rownames(shr),
    baseMean = shr$baseMean,
    log2FoldChange_MLE = mle[rownames(shr), "log2FoldChange"],
    lfcSE_MLE = mle[rownames(shr), "lfcSE"],
    log2FoldChange = shr$log2FoldChange,
    lfcSE = shr$lfcSE,
    stat = mle[rownames(shr), "stat"],
    pvalue = shr$pvalue,
    padj = shr$padj,
    stringsAsFactors = FALSE
  )
  out <- merge(out, annotation, by = "gene_id", all.x = TRUE, sort = FALSE)
  out <- out[order(out$padj, out$pvalue, na.last = TRUE), ]
  rownames(out) <- NULL
  out
}

results_all <- assemble_results(res_shr, res_mle, annotation)
results_all$significant_padj <- !is.na(results_all$padj) & results_all$padj < config$padj_cutoff
results_all$significant_strict <- results_all$significant_padj &
  abs(results_all$log2FoldChange) >= config$lfc_cutoff

# Significant tables use the shrunken LFC for the fold-change threshold,
# which is the estimate plotted in the report. MLE LFCs remain in the table.
sig_padj <- results_all[results_all$significant_padj, , drop = FALSE]
sig_strict <- results_all[results_all$significant_strict, , drop = FALSE]

write_csv(results_all, config, "deseq2_results_all.csv")
write_csv(sig_padj, config, "deseq2_results_padj05.csv")
write_csv(sig_strict, config, "deseq2_results_padj05_lfc1.csv")
write_csv(utils::head(sig_padj, 20), config, "deseq2_top20.csv")

# Known-biology sanity check. Match on gene symbol; if a symbol maps to more
# than one tested Ensembl ID, keep the row with the smallest adjusted p-value.
known <- lapply(config$known_targets, function(symbol) {
  hits <- results_all[!is.na(results_all$symbol) & results_all$symbol == symbol, , drop = FALSE]
  if (nrow(hits) == 0) {
    return(data.frame(
      symbol = symbol,
      gene_id = NA_character_,
      log2FoldChange = NA_real_,
      log2FoldChange_MLE = NA_real_,
      padj = NA_real_,
      expected_direction = "up",
      observed_direction = NA_character_,
      recovered = FALSE,
      stringsAsFactors = FALSE
    ))
  }
  hits <- hits[order(hits$padj, hits$pvalue, na.last = TRUE), , drop = FALSE]
  hit <- hits[1, , drop = FALSE]
  direction <- ifelse(is.na(hit$log2FoldChange), NA_character_,
                      ifelse(hit$log2FoldChange > 0, "up", "down"))
  data.frame(
    symbol = symbol,
    gene_id = hit$gene_id,
    log2FoldChange = hit$log2FoldChange,
    log2FoldChange_MLE = hit$log2FoldChange_MLE,
    padj = hit$padj,
    expected_direction = "up",
    observed_direction = direction,
    recovered = isTRUE(direction == "up") && !is.na(hit$padj) && hit$padj < config$padj_cutoff,
    stringsAsFactors = FALSE
  )
})
known_tbl <- do.call(rbind, known)
write_csv(known_tbl, config, "known_glucocorticoid_targets.csv")

crisp <- known_tbl[known_tbl$symbol == "CRISPLD2", , drop = FALSE]
if (nrow(crisp) != 1 || !isTRUE(crisp$recovered)) {
  stop("Sanity check failed: CRISPLD2 was not recovered as significantly up-regulated.", call. = FALSE)
}

n_tested <- sum(!is.na(results_all$padj))
headline <- data.frame(
  n_genes_raw = n_genes_raw,
  n_genes_after_prefilter = nrow(dds),
  n_genes_tested = n_tested,
  n_sig_padj_0_05 = nrow(sig_padj),
  n_sig_padj_0_05_up = sum(sig_padj$log2FoldChange > 0),
  n_sig_padj_0_05_down = sum(sig_padj$log2FoldChange < 0),
  n_sig_strict = nrow(sig_strict),
  n_sig_strict_up = sum(sig_strict$log2FoldChange > 0),
  n_sig_strict_down = sum(sig_strict$log2FoldChange < 0),
  crispld2_gene_id = crisp$gene_id,
  crispld2_log2FoldChange = crisp$log2FoldChange,
  crispld2_log2FoldChange_MLE = crisp$log2FoldChange_MLE,
  crispld2_padj = crisp$padj,
  shrink_estimator = config$shrink_type,
  replaceCounts_present = replace_present,
  stringsAsFactors = FALSE
)
write_csv(headline, config, "headline_numbers.csv")

saveRDS(dds, path_in(config, config$objects_dir, "dds.rds"))
saveRDS(res_mle, path_in(config, config$objects_dir, "res_mle.rds"))
saveRDS(res_shr, path_in(config, config$objects_dir, "res_shrunk.rds"))
saveRDS(results_all, path_in(config, config$objects_dir, "results_all.rds"))

message_step(
  "DE complete. Tested genes: ", n_tested,
  "; padj < ", config$padj_cutoff, ": ", nrow(sig_padj),
  "; strict: ", nrow(sig_strict)
)
message_step(
  "CRISPLD2 log2FC (ashr) = ", signif(crisp$log2FoldChange, 4),
  "; padj = ", format(crisp$padj, digits = 3, scientific = TRUE)
)
