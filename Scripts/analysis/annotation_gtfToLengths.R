# ============================================================================
# Build Gene Annotation with Exonic Lengths from GTF (hg19 / GRCh37)
#
# Description:
#   Parses a GENCODE GTF annotation file to extract protein-coding gene
#   metadata and computes exonic gene lengths (sum of non-overlapping exon
#   widths). The resulting reference table is saved as an RDS file.
# ============================================================================

library(GenomicFeatures)
library(rtracklayer)

# --- Configuration ----------------------------------------------------------

gtf_path <- "gencode.v28lift37.basic.annotation.gtf"
output_path <- "reference_hg19_GRCh37_proteincoding_lengths.rds"

# --- Import and filter GTF --------------------------------------------------

gtf_data <- as.data.frame(import(gtf_path))
gtf_data <- subset(gtf_data, gene_type == "protein_coding")
gtf_data <- subset(gtf_data, type == "gene")

reference <- gtf_data

# --- Compute exonic gene lengths --------------------------------------------

txdb <- makeTxDbFromGFF(gtf_path, format = "gtf")
exons_per_gene <- exonsBy(txdb, by = "gene")
exonic_sizes <- as.data.frame(sum(width(reduce(exons_per_gene))))

exonic_sizes$gene_id <- rownames(exonic_sizes)

# --- Merge lengths into reference -------------------------------------------

common_ids <- intersect(exonic_sizes$gene_id, reference$gene_id)

exonic_sizes <- exonic_sizes[exonic_sizes$gene_id %in% common_ids, ]
reference <- reference[reference$gene_id %in% common_ids, ]

exonic_sizes <- exonic_sizes[order(match(exonic_sizes$gene_id, reference$gene_id)), ]

reference$Length <- exonic_sizes$`sum(width(reduce(exons_per_gene)))`
reference$gene_id_ensg <- unlist(lapply(strsplit(reference$gene_id, "\\."), "[[", 1))
reference <- reference[!grepl("_PAR_Y", reference$gene_id), ]

# --- Save output ------------------------------------------------------------

saveRDS(reference, output_path)
