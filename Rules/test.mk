# ------------- #
# Configuration #
# --------------#
SHELL:=/bin/bash

.PHONY: all_preprocess all_gmm all_selection all_discretization all_explore
.SECONDARY:
.INTERMEDIATE:

# Datasets 
DATASETS_ID=E_MTAB_3929 GSE84465 GSE70580 E_GEOD_99795 GSE136447

# Workflow
all: all_preprocess all_gmm all_selection all_discretization 

# ---------- #
# Processing # 
# ---------- #
# Preprocess datasets ---
ALL_PREPROCESS=$(addprefix Results/,$(addsuffix /sce.rds,$(DATASETS_ID)))

Results/%/sce.rds: Datasets/%*
	# conda activate rstudio_Rv4.0.3;export LD_LIBRARY_PATH=$(REFERENCE_ROOT)/miniconda3/envs/rstudio_Rv4.0.3/jre/lib/amd64/server;\# uncomment to run on peralta 
	Rscript --vanilla Scripts/test/test_preprocess.R $*

all_preprocess: $(ALL_PREPROCESS)
	@echo done

# Run gmm ---
ALL_GMM=$(addprefix Results/,$(addsuffix /whole_transcriptome/test_comp_boot10.rds,$(DATASETS_ID)))

Results/%/whole_transcriptome/test_comp_boot10.rds: Results/%/sce.rds
	# conda activate rstudio_Rv4.0.3;export LD_LIBRARY_PATH=$(REFERENCE_ROOT)/miniconda3/envs/rstudio_Rv4.0.3/jre/lib/amd64/server;\# uncomment to run on peralta 
	Rscript --vanilla Scripts/test/test_gmm-2.R $<

all_gmm: $(ALL_GMM)
	@echo done

# Run selection ---
ALL_SELECTION=$(addprefix Results/,$(addsuffix /whole_transcriptome/ParameterSuggestions_boot10.rds,$(DATASETS_ID)))

Results/%/whole_transcriptome/DF_allParameters_boot10.rds: Results/%/whole_transcriptome/test_comp_boot10.rds
	# conda activate rstudio_Rv4.0.3;export LD_LIBRARY_PATH=$(REFERENCE_ROOT)/miniconda3/envs/rstudio_Rv4.0.3/jre/lib/amd64/server;\# uncomment to run on peralta 
	Rscript --vanilla Scripts/test/test_selection-2.R $<

Results/%/whole_transcriptome/ParameterSuggestions_boot10.rds: Results/%/whole_transcriptome/DF_allParameters_boot10.rds
	@echo depends on $<
	@echo done

all_selection: $(ALL_SELECTION)
	@echo done

# Run discretization ---
ALL_DISCRETIZATION=$(addprefix Results/,$(addsuffix /whole_transcriptome/mixture_expr_class_bimodals.rds,$(DATASETS_ID)))

Results/%/whole_transcriptome/mixture_expr_class_bimodals.rds: Results/%/whole_transcriptome/ParameterSuggestions_boot10.rds
	# conda activate rstudio_Rv4.0.3;export LD_LIBRARY_PATH=$(REFERENCE_ROOT)/miniconda3/envs/rstudio_Rv4.0.3/jre/lib/amd64/server;\# uncomment to run on peralta 
	Rscript --vanilla Scripts/test/test_discretize-2.R $*

all_discretization: $(ALL_DISCRETIZATION)
	@echo done

# ------------------- #
# Downstream analysis #
# ------------------- #
# Explore results ---
Results/all_datasets/whole_transcriptome/assignments.pdf: Scripts/test/test_explore-2.R 
		# conda activate rstudio_Rv4.0.3;export LD_LIBRARY_PATH=$(REFERENCE_ROOT)/miniconda3/envs/rstudio_Rv4.0.3/jre/lib/amd64/server;\# uncomment to run on peralta 
	Rscript --vanilla $<

all_explore: Results/all_datasets/whole_transcriptome/assignments.pdf Results/all_datasets/whole_transcriptome/densities.pdf

