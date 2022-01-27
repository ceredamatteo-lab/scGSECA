# ------------- #
# Configuration #
# --------------#
SHELL:=/bin/bash

.PHONY: all_discretization
.SECONDARY:
.INTERMEDIATE:

# Datasets 
DATASETS_ID=brain embryo2 embryo1

# Paths and parameters 
SGSECA_DIR=/hpcnfs/data/cgb_epi/scGSECA
DATADIR=/scratchnet/cgb_epi/Data
#SUGGESTION_DIR=/scratchnet/cgb_epi/preprocessing_0122
SUGGESTION_DIR=/scratchnet/cgb_epi/preprocessing_0127
OUTDIR=/scratchnet/cgb_epi/discretizations
NCPU=8
NBOOT=10
WORKDIR=/hpcnfs/data/cgb_epi/scGSECA

# Workflow
all: all_discretization 

# ------------- #
# Normalization # 
# ------------- #
# TO DO

# ---------- #
# Processing #
# ---------- #
ALL_DISCRETIZATION=$(addprefix $(OUTDIR)/, $(addsuffix /discretized_mat_7EC.rds,$(DATASETS_ID)))

all_discretization: $(ALL_DISCRETIZATION)
	@echo done

# Run preprocessing ---
$(SUGGESTION_DIR)/%/ParameterSuggestions_boot$(NBOOT).rds: $(DATADIR)/%_TPM_proteincoding.rds
	mkdir -p $(SUGGESTION_DIR)
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate /hpcnfs/data/cgb_epi/conda_envs/scGSECA_0.1; \
	cd $(WORKDIR);\
	./Scripts/R/run_preprocessing.R $< $(SUGGESTION_DIR) $(NCPU) $(NBOOT)

# Run discretization ---
$(OUTDIR)/%/discretized_mat_7EC.rds: $(DATADIR)/%_TPM_proteincoding.rds $(SUGGESTION_DIR)/%/ParameterSuggestions_boot$(NBOOT).rds
	mkdir -p `dirname $@`
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate /hpcnfs/data/cgb_epi/conda_envs/scGSECA_0.1; \
	cd $(WORKDIR);\
	./Scripts/R/run_discretization.R $< $(word 2, $^) \
	$(OUTDIR) $(NCPU)

# Run gene set enrichment class analysis ---
# TO DO
