# ------------- #
# Configuration #
# ------------- #
SHELL:=/bin/bash

.PHONY: all_scgseca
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
all: all_scgseca 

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

# --------------------------------------------- #
# Gene set enrichment class analysis (scGSECA)  #
# --------------------------------------------- #
# One CSV and one EC map per contrast, from Scripts/R/run_scgseca.R.
# The old preprocessing / discretization / run_gseca rules are retired (Scripts/legacy).
SC_FEATURE?=$(METADATA_FEATURE)
SC_DONOR?=donor
SC_MODE?=1vsrest
SC_METADATA?=metadata.csv   # one row per cell: a cell column, $(SC_FEATURE) and $(SC_DONOR)
ALL_SCGSECA=$(addprefix $(OUTDIR_BASE)/, $(addsuffix /$(DIR_SUFFIX)/scgseca/done, $(DATASETS_ID)))

all_scgseca: $(ALL_SCGSECA)
	@echo done

$(OUTDIR_BASE)/%/$(DIR_SUFFIX)/scgseca/done: $(DATADIR)/%/$(INPUT) $(DATADIR)/%/$(SC_METADATA) $(DATADIR)/%/$(GENESET)
	mkdir -p `dirname $@`
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate $(CONDA_ENV); \
	cd $(SGSECA_DIR); \
	Rscript Scripts/R/run_scgseca.R --tpm $< --metadata $(word 2, $^) --feature $(SC_FEATURE) \
	  --donor $(SC_DONOR) --sets $(word 3, $^) --mode $(SC_MODE) --out `dirname $@`
	date > $@
