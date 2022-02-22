#
# Calculate gene-level transcript lengths from gtf
#
args <- commandArgs(trailingOnly = T)

usage <- "gtf-to-gene-lengths.r path_gtf <outfile>"

# Parse arguments 
if(length(args) < 1 || length(args) > 2) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

path_gtf <- as.character(args[1])

if(length(args) == 2) {
  outfile <- as.character(args[2])
} else {
  outfile <- gsub("\\.gtf(\\.gz)?",".gene_length.tsv",path_gtf)
}

outfile_full <- gsub("\\.gene_length\\.tsv","\\.full\\.gene_length\\.tsv",outfile)
outfile_rds <- gsub("\\.gene_length\\.tsv","\\.full\\.gene_length\\.rds",outfile)
outfile_rds_protein <- gsub("\\.gene_length\\.tsv","\\.full\\.protein_coding\\.gene_length\\.rds",outfile)

# 0. Resources ----
library(GenomicFeatures)
library(rtracklayer)

# 1. Read GTF ----
annotation <- as.data.frame(rtracklayer::import(path_gtf))
annotation <- subset(annotation, type=='gene')
txdb <- GenomicFeatures::makeTxDbFromGFF(path_gtf, format="gtf")

# 2. Retrieve exons and lengths ----
exons.list.per.gene <- GenomicFeatures::exonsBy(txdb, by="gene")
exonic.gene.sizes   <- as.data.frame(sum(width(reduce(exons.list.per.gene))))
exonic.gene.sizes$gene_id <- rownames(exonic.gene.sizes)

# 3. Map ID to names ----
intersection <- intersect(exonic.gene.sizes$gene_id, annotation$gene_id)

exonic.gene.sizes <-  exonic.gene.sizes[which(exonic.gene.sizes$gene_id%in%intersection),]
annotation <- annotation[which(annotation$gene_id%in%intersection),]

exonic.gene.sizes <- exonic.gene.sizes[order(match(exonic.gene.sizes$gene_id, annotation$gene_id)),]

annotation$length <- exonic.gene.sizes$`sum(width(reduce(exons.list.per.gene)))`
annotation$gene_id_ensg <- unlist(lapply(strsplit(annotation$gene_id, '\\.'), '[[', 1))
annotation <- annotation[!grepl('_PAR_Y', annotation$gene_id),]

message(" -- saving to: ", outfile_rds)
saveRDS(annotation, file = outfile_rds)

message(" -- saving to: ", outfile_rds_protein)
saveRDS(subset(annotation,gene_type=="protein_coding"), file = outfile_rds_protein)
# 4. Save ----
length_df_full <- unique(annotation[,c("gene_id","gene_name","gene_id_ensg","gene_type","length")])

message(" -- saving to: ", outfile_full)
write.table(length_df_full
            , file = outfile_full
            , sep = "\t"
            , quote = F
            , row.names = F
            , col.names = T)

length_df <- unique(annotation[,c("gene_name","length")])
# Brutal solution: remove duplicates arising in strange 
# genes due to gene_id -> gene_name mapping
# Reaches .99 pearson correlation with featureCounts
# Quick and dirty, but 'sticazzi!' for now

if(length(which(duplicated(length_df$gene_name)))!=0) {
  length_df <- length_df[-which(duplicated(length_df$gene_name)),]  
}

message(" -- saving to: ", outfile)
write.table(length_df
            , file = outfile
            , sep = "\t"
            , quote = F
            , row.names = F
            , col.names = T)
