#!/usr/bin/env Rscript
# 04_enrichment.R
# Over-representation analysis for dexamethasone-responsive genes.
#   GO Biological Process: local annotation from org.Hs.eg.db
#   KEGG: online query; if the KEGG service is unavailable, the script records
#   the failure and still finishes the GO analysis.
#
# Universe: genes tested by DESeq2 (non-missing adjusted p-value) that map to
# an Entrez ID. Query set: padj < 0.05.
#
# Over-representation asks whether a term is enriched among the selected genes
# relative to that universe. It is not a GSEA / rank-based test, and the
# result depends on the universe and the significance cutoff.
#
# Run from the repository root:
#   Rscript R/04_enrichment.R

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(ggplot2)
})

source(file.path("R", "utils.R"))
config <- load_config()
ensure_output_dirs(config)
setwd(config$root)

results_path <- path_in(config, config$tables_dir, "deseq2_results_all.csv")
if (!file.exists(results_path)) {
  stop("Missing ", results_path, ". Run R/02_deseq2.R first.", call. = FALSE)
}

message_step("Preparing Entrez identifiers for enrichment")
results_all <- utils::read.csv(results_path, stringsAsFactors = FALSE)
tested <- results_all[!is.na(results_all$padj) & !is.na(results_all$entrez_id) & nzchar(results_all$entrez_id), , drop = FALSE]
# One Entrez ID can map from more than one Ensembl ID. Keep the row with the
# strongest evidence so the universe and query set stay unique.
tested <- tested[order(tested$padj, tested$pvalue), , drop = FALSE]
tested <- tested[!duplicated(tested$entrez_id), , drop = FALSE]

universe <- unique(as.character(tested$entrez_id))
query <- unique(as.character(tested$entrez_id[tested$significant_padj %in% TRUE]))

if (length(query) < 5) {
  stop("Fewer than 5 significant genes mapped to Entrez IDs; enrichment is not interpretable.", call. = FALSE)
}

message_step("GO Biological Process over-representation")
ego <- enrichGO(
  gene = query,
  universe = universe,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

go_tbl <- as.data.frame(ego)
if (nrow(go_tbl) == 0) {
  message_step("No GO BP terms passed the enrichment cutoffs")
} else {
  go_tbl <- go_tbl[order(go_tbl$p.adjust, go_tbl$pvalue), , drop = FALSE]
}
write_csv(go_tbl, config, "enrichment_go_bp.csv")

if (nrow(go_tbl) > 0) {
  go_plot <- enrichment_dotplot(
    go_tbl,
    title = "GO Biological Process enrichment",
    subtitle = "Over-representation among genes with padj < 0.05"
  )
  save_ggplot(go_plot, "enrichment_go_bp_dotplot", config, width = 8.6, height = 6.8)
}

message_step("KEGG over-representation")
kegg_status <- "not_run"
kegg_tbl <- data.frame()
kegg_note <- ""

kegg_result <- tryCatch(
  {
    # KEGG lookups require network access to rest.kegg.jp.
    kk <- enrichKEGG(
      gene = query,
      universe = universe,
      organism = "hsa",
      keyType = "ncbi-geneid",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2
    )
    if (!is.null(kk) && nrow(as.data.frame(kk)) > 0) {
      kk <- setReadable(kk, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    }
    kk
  },
  error = function(e) e
)

if (inherits(kegg_result, "error")) {
  kegg_status <- "failed"
  kegg_note <- paste(
    "KEGG over-representation did not complete.",
    "The query to the KEGG service failed or timed out in this environment.",
    "GO Biological Process results were computed locally from org.Hs.eg.db and are unaffected.",
    "Error:", conditionMessage(kegg_result)
  )
  message_step(kegg_note)
} else {
  kegg_tbl <- as.data.frame(kegg_result)
  if (nrow(kegg_tbl) == 0) {
    kegg_status <- "completed_no_terms"
    kegg_note <- "KEGG query completed, but no pathway passed the enrichment cutoffs."
  } else {
    kegg_status <- "completed"
    kegg_note <- "KEGG query completed against the online KEGG service."
    kegg_tbl <- kegg_tbl[order(kegg_tbl$p.adjust, kegg_tbl$pvalue), , drop = FALSE]
    kegg_plot <- enrichment_dotplot(
      kegg_tbl,
      title = "KEGG pathway enrichment",
      subtitle = "Over-representation among genes with padj < 0.05"
    )
    save_ggplot(kegg_plot, "enrichment_kegg_dotplot", config, width = 8.6, height = 6.6)
  }
}

write_csv(kegg_tbl, config, "enrichment_kegg.csv")
writeLines(
  c(
    paste0("status: ", kegg_status),
    paste0("note: ", kegg_note),
    paste0("timestamp_utc: ", format(as.POSIXlt(Sys.time(), tz = "UTC"), "%Y-%m-%dT%H:%M:%SZ"))
  ),
  path_in(config, config$tables_dir, "kegg_status.txt")
)

enrichment_summary <- data.frame(
  universe_entrez = length(universe),
  query_entrez = length(query),
  go_bp_terms = nrow(go_tbl),
  kegg_status = kegg_status,
  kegg_terms = nrow(kegg_tbl),
  top_go_terms = if (nrow(go_tbl) > 0) paste(utils::head(go_tbl$Description, 5), collapse = " | ") else "",
  stringsAsFactors = FALSE
)
write_csv(enrichment_summary, config, "enrichment_summary.csv")

saveRDS(ego, path_in(config, config$objects_dir, "enrich_go_bp.rds"))
message_step("Enrichment complete. GO BP terms: ", nrow(go_tbl), "; KEGG status: ", kegg_status)
