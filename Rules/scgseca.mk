# ------------- #
# Configuration #
# ------------- #
SHELL:=/bin/bash

.PHONY: all_discretization
.SECONDARY:
.INTERMEDIATE:

CONDA_ENV?=/hpcnfs/data/cgb_epi/conda_envs/scGSECA_0.1

# Datasets 
DATASETS_ID=E-MTAB-5061 E-MTAB-3929 GSE136447

# Paths and parameters 
SGSECA_DIR=/hpcnfs/data/cgb_epi/scGSECA
DATADIR=$(SGSECA_DIR)/Datasets
SUGGESTION_DIR_BASE=/scratchnet/cgb_epi/scGSECA/Results
OUTDIR_BASE=$(SGSECA_DIR)/Results
NCPU=8
NBOOT=10

# Transcriptome analysis
TRANSCRIPTOME_TYPE?=PROTEIN_CODING
# WHOLE | PROTEIN_CODING
ifeq ($(TRANSCRIPTOME_TYPE),WHOLE)
	INPUT?=TPM.rds
	DIR_SUFFIX?=whole_transcriptome
	FILTER_THR=NA
else
	INPUT?=TPM_proteincoding.rds
	DIR_SUFFIX?=protein_coding
	FILTER_THR=NA
endif

# Genome 
GENOME?=hg19
GENE_ENCODING?=GENE_NAME

# Gene set analysis
METADATA_FEATURE?=metadata_features
GENESET?=pl_markers.rds


# Workflow
all: all_discretization 

# ------------- #
# Normalization # 
# ------------- #
ifeq ($(GENOME),hg19)
ANNOTATION_MAP_PROTEIN?=annotation/reference_hg19_GRCh37_proteincoding_lengths.rds
else
ANNOTATION_MAP?=annotation/gencode_hsapiens_32.basic.annotation.full.protein_coding.gene_length.rds
ANNOTATION_MAP_PROTEIN?=annotation/gencode_hsapiens_32.basic.annotation.full.protein_coding.gene_length.rds
endif

$(DATADIR)/%/TPM.rds: $(DATADIR)/%/raw_counts.csv.gz $(ANNOTATION_MAP)
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate $(CONDA_ENV); \
	Scripts/R/run_normalization.R $< $(word 2, $^) $@ $(GENE_ENCODING) 

$(DATADIR)/%/TPM_proteincoding.rds: $(DATADIR)/%/raw_counts.csv.gz $(ANNOTATION_MAP_PROTEIN)
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate $(CONDA_ENV); \
	Scripts/R/run_normalization.R $< $(word 2, $^) $@ $(GENE_ENCODING)

# ---------- #
# Processing #
# ---------- #
ALL_DISCRETIZATION=$(addprefix $(OUTDIR_BASE)/, $(addsuffix /$(DIR_SUFFIX)/discretization/discretized_mat_7EC.rds,$(DATASETS_ID)))

all_discretization: $(ALL_DISCRETIZATION)
	@echo done

# Run preprocessing ---
$(SUGGESTION_DIR_BASE)/%/$(DIR_SUFFIX)/preprocessing/ParameterSuggestions_boot$(NBOOT).rds: $(DATADIR)/%/$(INPUT)
	mkdir -p `dirname $@`
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate $(CONDA_ENV); \
	cd $(SGSECA_DIR);\
	./Scripts/R/run_preprocessing.R $< $(SUGGESTION_DIR_BASE)/$*/$(DIR_SUFFIX) $(NCPU) $(NBOOT) $(FILTER_THR)

# Run discretization ---
$(OUTDIR_BASE)/%/$(DIR_SUFFIX)/discretization/expression_obj_7EC.rds: $(DATADIR)/%/$(INPUT) \
																	  $(SUGGESTION_DIR_BASE)/%/$(DIR_SUFFIX)/preprocessing/ParameterSuggestions_boot$(NBOOT).rds
	mkdir -p `dirname $@`
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate $(CONDA_ENV); \
	cd $(SGSECA_DIR);\
	./Scripts/R/run_discretization.R $< $(word 2, $^) \
	`dirname $@` $(NCPU) $(FILTER_THR)

$(OUTDIR_BASE)/%/$(DIR_SUFFIX)/discretization/discretized_mat_7EC.rds: $(OUTDIR_BASE)/%/$(DIR_SUFFIX)/discretization/expression_obj_7EC.rds
	@echo done

# Run gene set enrichment class analysis ---
ALL_GSECA=$(addprefix $(OUTDIR_BASE)/, $(addsuffix /$(DIR_SUFFIX)/contrast_res_done, $(DATASETS_ID)))

all_gseca: $(ALL_GSECA)
	@echo done

$(OUTDIR_BASE)/%/$(DIR_SUFFIX)/contrast_res_done: $(OUTDIR_BASE)/%/$(DIR_SUFFIX)/discretization/expression_obj_7EC.rds \
												  $(DATADIR)/%/metadata.txt \
												  $(DATADIR)/%/$(GENESET)
	mkdir -p `dirname $@`
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate $(CONDA_ENV); \
	cd $(SGSECA_DIR);\
	./Scripts/R/run_gseca.R $< $(word 2, $^) $(METADATA_FEATURE) \
	$(word 3, $^) `dirname $@` $(NCPU)
	date > $@
