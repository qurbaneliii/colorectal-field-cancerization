PYTHON ?= python
RSCRIPT ?= Rscript

# The aggregate targets share intermediate files between prerequisite stages.
.NOTPARALLEL:

.PHONY: help restore-r verify-env audit extract preprocess convert processed-matrix qc differential-expression sensitivity composition stress train compact-panel acquisition matched-collection phase-iv confounding permutation threshold validate enrichment figures tables evaluation-figures submission-package manuscript quality test smoke full-data-test sensitivity-all all

help:
	@echo "make all              Full raw-CEL publication pipeline"
	@echo "make sensitivity-all  Deposited-matrix sensitivity pipeline"
	@echo "make test             Data-independent unit tests"
	@echo "make full-data-test   Unit plus local full-data tests"

restore-r:
	$(RSCRIPT) -e "renv::restore(prompt = FALSE)"

verify-env:
	$(RSCRIPT) R/verify_environment.R
	$(PYTHON) -m pip check

audit:
	$(PYTHON) scripts/run_data_audit.py

extract:
	$(RSCRIPT) R/01_extract_and_audit_cel.R
	$(PYTHON) scripts/extract_gse44076_plates.py

preprocess:
	$(RSCRIPT) R/02_preprocess_gse44076.R
	$(RSCRIPT) R/03_preprocess_gse41258.R

convert:
	$(PYTHON) scripts/convert_r_outputs.py

processed-matrix:
	$(PYTHON) scripts/run_processed_matrix_pipeline.py

qc: preprocess

differential-expression:
	$(RSCRIPT) R/04_differential_expression.R

sensitivity: processed-matrix
	$(PYTHON) scripts/run_raw_vs_processed_sensitivity.py
	$(PYTHON) scripts/run_covariate_sensitivity.py

composition:
	$(RSCRIPT) R/06_tissue_composition_sensitivity.R

stress:
	$(PYTHON) scripts/run_stress_gene_sensitivity.py

train:
	$(PYTHON) scripts/run_modeling.py --provenance raw_cel_rma

compact-panel:
	$(PYTHON) scripts/run_compact_panel_analysis.py --provenance raw_cel_rma

acquisition:
	$(PYTHON) scripts/run_acquisition_proxy_sensitivity.py

# Exploratory and outside "make all": downloads 155 MB from GEO on first use.
matched-collection:
	$(PYTHON) experiments/gse161023/run_analysis.py data/interim/gse161023

phase-iv:
	$(PYTHON) experiments/phase_iv/download.py data/interim/phase_iv
	$(PYTHON) experiments/phase_iv/run_analysis.py data/interim/phase_iv
	$(PYTHON) experiments/phase_iv/posthoc.py data/interim/phase_iv
	$(PYTHON) experiments/phase_iv/baseline_audit.py

confounding:
	$(PYTHON) scripts/run_task_b_confounding_sensitivity.py

permutation:
	$(PYTHON) scripts/run_permutation_tests.py --provenance raw_cel_rma

threshold:
	$(PYTHON) scripts/select_task_c_threshold.py

validate:
	$(PYTHON) scripts/run_external_validation.py --provenance raw_cel_rma

enrichment:
	$(RSCRIPT) R/05_functional_enrichment.R

figures: tables
	$(PYTHON) scripts/build_publication_figures.py
	$(PYTHON) scripts/build_confounding_figures.py

# Reads only committed predictions, so it needs no raw data.
evaluation-figures:
	$(PYTHON) scripts/build_evaluation_metrics.py
	$(PYTHON) scripts/build_evaluation_figures.py

# Word and PDF files for the journal. Needs pandoc, LibreOffice and python-docx.
submission-package:
	python3 scripts/build_submission_package.py

tables:
	$(PYTHON) scripts/build_publication_tables.py

manuscript:
	$(PYTHON) scripts/build_model_cards.py
	$(PYTHON) scripts/build_manuscript_outputs.py

quality:
	$(PYTHON) -m pip check
	$(PYTHON) -m compileall -q src scripts tests
	$(PYTHON) -m ruff check src scripts tests

test:
	$(PYTHON) -m pytest -q -m "not full_data"

full-data-test:
	$(PYTHON) -m pytest -q

smoke:
	$(PYTHON) scripts/run_synthetic_smoke_test.py

sensitivity-all: audit processed-matrix
	$(PYTHON) scripts/run_modeling.py --provenance geo_deposited_series_matrix
	$(PYTHON) scripts/run_compact_panel_analysis.py --provenance geo_deposited_series_matrix
	$(PYTHON) scripts/run_permutation_tests.py --provenance geo_deposited_series_matrix
	$(PYTHON) scripts/select_task_c_threshold.py --provenance geo_deposited_series_matrix
	$(PYTHON) scripts/run_external_validation.py --provenance geo_deposited_series_matrix
	$(PYTHON) scripts/build_manuscript_outputs.py
	$(PYTHON) -m pytest -q

all: $(shell cat config/raw_stages.txt)
