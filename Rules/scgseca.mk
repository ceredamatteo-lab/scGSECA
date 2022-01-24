# ------------- #
# Configuration #
# --------------#
SHELL:=/bin/bash

.PHONY: all_discretization
.SECONDARY:
.INTERMEDIATE:

# Datasets 
DATASETS_ID=E_MTAB_3929 GSE84465 GSE70580 E_GEOD_99795 GSE136447

# Paths
SGSECA_DIR=/hpcnfs/data/cgb_epi/scGSECA
DATADIR=/scratchnet/cgb_epi/Data
SUGGESTION_DIR=/scratchnet/cgb_epi/preprocessing_0122
OUTDIR=/scratchnet/cgb_epi/discretizations
NCPU=8

WORKDIR=/hpcnfs/data/cgb_epi/scGSECA

# Workflow
all: all_discretization 

# ---------- #
# Processing # 
# ---------- #
# Run preprocessing ---

# Run discretization ---
ALL_DISCRETIZATION=$(addprefix $(OUTDIR)/discretized_bi_, $(addsuffix .rds,$(DATASETS_ID)))

$(OUTDIR)/discretized_bi_%.rds: $(DATADIR)/%_TPM_proteincoding.rds
	mkdir -p `dirname $@`
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate /hpcnfs/data/cgb_epi/conda_envs/scGSECA_0.1; \
	cd $(WORKDIR);\
	./Scripts/R/run_discretization.R $< \
	$(SUGGESTION_DIR)/$*/$*_TPM_proteincoding/$*_TPM_proteincoding/ParameterSuggestions_boot10_$*_TPM_proteincoding.rds \
	`dirname $@` $(NCPU)

all_discretization: $(ALL_DISCRETIZATION)
	@echo done


