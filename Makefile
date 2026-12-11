PREFIX ?= results/sim10k/sim10k
PHENO ?= data/simulated_10k/sim10k.pheno
PHENO_NAME ?= LDL
OUT_DIR ?= docs/figures

.PHONY: figures test null-test

figures:
	Rscript scripts/utils/generate_figures.R \
		--prefix $(PREFIX) \
		--qc $(PREFIX)_qc \
		--gwas results/sim10k/gwas_$(PHENO_NAME).$(PHENO_NAME).glm.linear \
		--sbayesr results/sim10k/sbayesr_$(PHENO_NAME) \
		--prs results/sim10k/prs_$(PHENO_NAME) \
		--pheno $(PHENO) \
		--pheno-name $(PHENO_NAME) \
		--out-dir $(OUT_DIR)

test:
	bash tests/test_pipeline.sh

null-test:
	bash tests/test_null_controls.sh
