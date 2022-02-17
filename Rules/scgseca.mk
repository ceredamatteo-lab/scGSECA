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
SUGGESTION_DIR_BASE=/scratchnet/cgb_epi/preprocessing_0127
OUTDIR_BASE=/scratchnet/cgb_epi/discretizations
NCPU=8
NBOOT=10

# Transcriptome analysis
TRANSCRIPTOME_TYPE?=PROTEIN_CODING
# WHOLE | PROTEIN_CODING
ifeq ($(TRANSCRIPTOME_TYPE),WHOLE)
	INPUT_SUFFIX?=TPM.rds
	SUGGESTION_DIR?=$(SUGGESTION_DIR_BASE)/whole_transcriptome
	OUTDIR?=$(OUTDIR_BASE)/whole_transcriptome
else
	INPUT_SUFFIX?=TPM_proteincoding.rds
	SUGGESTION_DIR?=$(SUGGESTION_DIR_BASE)/protein_coding
	OUTDIR?=$(OUTDIR_BASE)/protein_coding
# 	SUGGESTION_DIR?=$(SUGGESTION_DIR_BASE)
# 	OUTDIR?=$(OUTDIR_BASE)
endif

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
$(SUGGESTION_DIR)/%/ParameterSuggestions_boot$(NBOOT).rds: $(DATADIR)/%_$(INPUT_SUFFIX)
	mkdir -p $(SUGGESTION_DIR)
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate /hpcnfs/data/cgb_epi/conda_envs/scGSECA_0.1; \
	cd $(SGSECA_DIR);\
	./Scripts/R/run_preprocessing.R $< $(SUGGESTION_DIR) $(NCPU) $(NBOOT)

# Run discretization ---
$(OUTDIR)/%/discretized_mat_7EC.rds: $(DATADIR)/%_$(INPUT_SUFFIX) $(SUGGESTION_DIR)/%/ParameterSuggestions_boot$(NBOOT).rds
	mkdir -p `dirname $@`
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate /hpcnfs/data/cgb_epi/conda_envs/scGSECA_0.1; \
	cd $(SGSECA_DIR);\
	./Scripts/R/run_discretization.R $< $(word 2, $^) \
	$(OUTDIR) $(NCPU)

# Run gene set enrichment class analysis ---
# TO DO


# ------- #
# Results #
# ------- #
$(SUGGESTION_DIR)/densities.pdf: Scripts/analysis/explore-results_assignments.R
	source /hpcnfs/data/epi/ref/miniconda3/etc/profile.d/conda.sh; \
	conda activate rstudio_Rv4.0.3;export LD_LIBRARY_PATH=/hpcnfs/data/epi/ref/miniconda3/envs/rstudio_Rv4.0.3/jre/lib/amd64/server;\
	Rscript --vanilla $< $(SUGGESTION_DIR) $(DATADIR)
