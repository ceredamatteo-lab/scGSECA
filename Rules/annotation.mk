annotation/gencode_hsapiens_32.basic.annotation.gene_length.tsv: Scripts/analysis/gtf-to-gene-lengths.r \
								 /hpcnfs/data/epi/ref/bioinfotree/task/gencode/dataset/hsapiens/32/basic.annotation.gtf.gz
	source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh; \
	conda activate /hpcnfs/data/cgb_epi/conda_envs/scGSECA_0.1; \
	Rscript --vanilla $< $(word 2, $^) $@

