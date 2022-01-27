#costruisco annotazioni da GTF hg19

library(GenomicFeatures)
library(rtracklayer)

gtf = '/hpcnfs/data/reference/GENCODE/v28/GRCh37_mapping/gencode.v28lift37.basic.annotation.gtf'

data = as.data.frame(import(gtf))
data = subset(data, gene_type =='protein_coding')
data = subset(data, type=='gene')

saveRDS(data, 'reference_hg19_GRCh37_proteincoding.rds')

reference = data

library(GenomicFeatures) 
txdb <- makeTxDbFromGFF(gtf,format="gtf")
exons.list.per.gene <- exonsBy(txdb,by="gene")
exonic.gene.sizes <- as.data.frame(sum(width(reduce(exons.list.per.gene))))

#saveRDS(exonic.gene.sizes, '/Volumes/Dexter/REFERENCES/exonic.gene.sizes_hg19.rds')
#exonic.gene.sizes = readRDS('/Volumes/Dexter/REFERENCES/exonic.gene.sizes_hg19.rds')

exonic.gene.sizes$gene_id <- rownames(exonic.gene.sizes)

intersection = intersect(exonic.gene.sizes$gene_id, reference$gene_id)

exonic.gene.sizes = exonic.gene.sizes[which(exonic.gene.sizes$gene_id%in%intersection),]
reference = reference[which(reference$gene_id%in%intersection),]

exonic.gene.sizes= exonic.gene.sizes[order(match(exonic.gene.sizes$gene_id, reference$gene_id)),]

reference$Length <- exonic.gene.sizes$`sum(width(reduce(exons.list.per.gene)))`
reference$gene_id_ensg = unlist(lapply(strsplit(reference$gene_id, '\\.'), '[[', 1))
reference = reference[!grepl('_PAR_Y', reference$gene_id),]

saveRDS(reference, '/Volumes/Dexter/REFERENCES/reference_hg19_GRCh37_proteincoding_lengths.rds' )