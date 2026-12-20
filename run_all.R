#!/usr/bin/env Rscript
# Run the analysis pipeline and render the Quarto report.
# Usage, from the repository root:
#   Rscript run_all.R

root <- normalizePath(getwd(), mustWork = TRUE)
if (!file.exists(file.path(root, "data", "samplesheet.csv"))) {
  stop("Run run_all.R from the repository root.", call. = FALSE)
}

scripts <- c("R/01_qc.R", "R/02_deseq2.R", "R/03_plots.R", "R/04_enrichment.R")
for (script in scripts) {
  message("\n========== ", script, " ==========")
  source(file.path(root, script), echo = FALSE, local = FALSE)
}

# Record the package environment that produced the results.
source(file.path(root, "R", "write_session_info.R"), echo = FALSE, local = FALSE)

quarto <- Sys.which("quarto")
if (!nzchar(quarto)) {
  stop("Quarto was not found on PATH. Install Quarto, then render report/report.qmd.", call. = FALSE)
}

message("\n========== render report ==========")
status <- system2(
  quarto,
  args = c("render", file.path(root, "report", "report.qmd")),
  stdout = "",
  stderr = ""
)
if (!identical(status, 0L)) {
  stop("Quarto render failed with status ", status, call. = FALSE)
}

rendered <- file.path(root, "report", "report.html")
if (!file.exists(rendered)) {
  stop("Expected rendered report at ", rendered, call. = FALSE)
}
dir.create(file.path(root, "docs"), showWarnings = FALSE, recursive = TRUE)
file.copy(rendered, file.path(root, "docs", "index.html"), overwrite = TRUE)
message("Report written to docs/index.html")
