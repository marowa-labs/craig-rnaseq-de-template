# craig-rnaseq-de-template

Reproducible bulk RNA-seq differential expression template for paired or blocked designs. The worked example reanalyses the dexamethasone airway experiment from Himes et al., PLoS One 2014 (GEO [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778)) and renders a publication-style HTML report.

[Live Example Report](docs/index.html)

Maintained by Craig Marowa (`@craigmarowa`).

## Quickstart

From the repository root, with R, Quarto, and a C compiler available:

```bash
Rscript -e 'install.packages("renv", repos = "https://cloud.r-project.org")'
Rscript -e 'renv::restore(prompt = FALSE)'
Rscript run_all.R
```

`run_all.R` runs quality control, DESeq2, figures, and enrichment, then writes the self-contained report to `docs/index.html`. The same pipeline is available as `make all`.

GitHub Pages can serve that report from the `docs/` folder.

## What this repository contains

| Path | Role |
|---|---|
| `data/samplesheet.csv` | Sample metadata for the eight airway libraries |
| `R/01_qc.R` | Count and samplesheet checks, library sizes, VST, PCA, sample distances |
| `R/02_deseq2.R` | Paired model `~ cell + dex`, ashr shrinkage, annotation, result tables |
| `R/03_plots.R` | Volcano, MA, top-gene heatmap, and dispersion figures |
| `R/04_enrichment.R` | GO Biological Process and KEGG over-representation |
| `report/report.qmd` | Eight-section analysis report |
| `docs/index.html` | Rendered report for GitHub Pages |
| `renv.lock` | Package versions from the environment that produced the example |
| `Dockerfile` | Container build that restores `renv` and can rerun the pipeline |

The example loads counts from the Bioconductor `airway` package, so no FASTQ download is required. The design is `~ cell + dex`: four donors, each measured untreated and after dexamethasone.

## Use a client count matrix

1. Save the gene-by-sample count matrix as `data/counts.csv`. The first column must be the gene identifier; the remaining columns must be sample identifiers.
2. Replace `data/samplesheet.csv`. Keep one row per sample. Required columns are `Run` (matching the count-matrix columns), `cell` (the blocking factor), and `dex` (the condition). Additional annotation columns are allowed.
3. In `R/config.R`, set `counts_source <- "csv"` and edit the design, contrast, and column names if the client study uses different labels.
4. Rerun `Rscript run_all.R`.

Counts must be non-negative integers. The samplesheet and the count matrix must contain the same samples.

## Shrinkage audit

Fold changes in the example report are ashr-shrunken estimates. `R/02_deseq2.R` records whether DESeq2 stored outlier-replaced counts and whether the installed DESeq2 provides `lfcShrink(useReplaced = TRUE)`. The airway example has four replicates per condition, so replacement is not applied. The companion check [deseq2-lfcshrink-check](https://github.com/marowa-labs/deseq2-lfcshrink-check) is the reference for cohorts with at least seven replicates, where apeglm or normal shrinkage must be fit on replaced counts if those estimators are used.

## Service

This template is the public example behind Craig Marowa's reproducible RNA-seq differential expression service: a locked environment, a paired or blocked DESeq2 model matched to the study design, annotated result tables, publication figures, and a rendered report a lab can rerun.

## Citation

Himes BE, Jiang X, Wagner P, et al. RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells. *PLoS One*. 2014;9(6):e99625.

Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*. 2014;15:550.

## License

MIT. See [LICENSE](LICENSE).
