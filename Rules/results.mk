# ------------- #
# Configuration #
# ------------- #

# ------- #
# Results #
# ------- #
$(SUGGESTION_DIR_BASE)/densities_protein_coding.pdf: Scripts/analysis/explore-results_assignments.R
	source /hpcnfs/data/epi/ref/miniconda3/etc/profile.d/conda.sh; \
	conda activate rstudio_Rv4.0.3;export LD_LIBRARY_PATH=/hpcnfs/data/epi/ref/miniconda3/envs/rstudio_Rv4.0.3/jre/lib/amd64/server;\
	Rscript --vanilla $< $(SUGGESTION_DIR_BASE) $(DATADIR) protein_coding

$(SUGGESTION_DIR_BASE)/densities_whole_transcriptome.pdf: Scripts/analysis/explore-results_assignments.R
	source /hpcnfs/data/epi/ref/miniconda3/etc/profile.d/conda.sh; \
	conda activate rstudio_Rv4.0.3;export LD_LIBRARY_PATH=/hpcnfs/data/epi/ref/miniconda3/envs/rstudio_Rv4.0.3/jre/lib/amd64/server;\
	Rscript --vanilla $< $(SUGGESTION_DIR_BASE) $(DATADIR) whole_transcriptome

%.AS.heatmap.pdf: %.rds
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate $(CONDA_ENV); \
	cd $(SGSECA_DIR);\
	./Scripts/R/plot_results.R $< AS 10

%.rank.heatmap.pdf: %.rds
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate $(CONDA_ENV); \
	cd $(SGSECA_DIR);\
	./Scripts/R/plot_results.R $< rank 10