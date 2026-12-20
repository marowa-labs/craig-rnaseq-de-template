# One-command reproduction of the airway example analysis and report.
# Run from the repository root.

RSCRIPT ?= Rscript
QUARTO ?= quarto

.PHONY: all pipeline report clean

all: pipeline report

pipeline:
	$(RSCRIPT) R/01_qc.R
	$(RSCRIPT) R/02_deseq2.R
	$(RSCRIPT) R/03_plots.R
	$(RSCRIPT) R/04_enrichment.R
	$(RSCRIPT) R/write_session_info.R

report:
	$(QUARTO) render report/report.qmd
	mkdir -p docs
	cp report/report.html docs/index.html

clean:
	rm -rf results/figures results/tables results/objects report/report.html report/report_files .quarto
