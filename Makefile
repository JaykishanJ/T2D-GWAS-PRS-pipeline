PREFIX ?= results/sim10k/sim10k
PHENO ?= data/simulated_10k/sim10k.pheno
PHENO_NAME ?= LDL
OUT_DIR ?= docs/figures

.PHONY: figures demo test null-test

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

demo:
	bash scripts/run_pipeline.sh \
		--simulate --binary --pop-structure --pca --target \
		--sim-ind 400 --sim-target-ind 300 --sim-snp 2000 --sim-chr 2 --sim-blocks 5 \
		--model logistic --prevalence 0.10 --burnin 500 --chain 2000 --skip-greml \
		--out /tmp/t2d_demo/demo
	Rscript scripts/utils/generate_figures.R \
		--prefix /tmp/t2d_demo/demo \
		--pheno /tmp/t2d_demo/demo_sim_target.pheno \
		--pheno-name pheno \
		--covar /tmp/t2d_demo/demo_sim_target.covar \
		--out-dir /tmp/t2d_demo/figures

test:
	bash tests/test_pipeline.sh

null-test:
	bash tests/test_null_controls.sh
