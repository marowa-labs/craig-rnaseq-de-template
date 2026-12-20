#!/usr/bin/env Rscript
# Record the R and package versions that produced the airway example.
# Run from the repository root after the analysis scripts:
#   Rscript R/write_session_info.R

source(file.path("R", "utils.R"))
config <- load_config()
ensure_output_dirs(config)
setwd(config$root)

analysis_packages <- c(
  "airway",
  "DESeq2",
  "ashr",
  "apeglm",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "clusterProfiler",
  "SummarizedExperiment",
  "ggplot2",
  "ggrepel",
  "pheatmap",
  "RColorBrewer",
  "svglite",
  "DT",
  "knitr",
  "rmarkdown"
)

for (pkg in analysis_packages) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    suppressPackageStartupMessages(
      library(pkg, character.only = TRUE)
    )
  }
}

quarto_version <- tryCatch(
  {
    quarto <- Sys.which("quarto")
    if (!nzchar(quarto)) {
      "not found on PATH"
    } else {
      paste(system2(quarto, "--version", stdout = TRUE, stderr = TRUE), collapse = " ")
    }
  },
  error = function(e) paste("unavailable:", conditionMessage(e))
)

session_path <- path_in(config, config$tables_dir, "session_info.txt")
sink(session_path)
cat("craig-rnaseq-de-template session info\n")
cat("Generated: ", format(Sys.time(), tz = "UTC", usetz = TRUE), "\n", sep = "")
cat("Quarto: ", quarto_version, "\n\n", sep = "")
print(utils::sessionInfo())
sink()

message_step("Wrote ", session_path)
