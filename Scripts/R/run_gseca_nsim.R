#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)

usage <- "run_gseca.R EXPRESSION METADATA FEATURE GENESET OUTPUT NCPU nsim"

if(length(args)<7) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

# Parse arguments 
EXPRESSION = args[1]
METADATA   = args[2]
FEATURE    = args[3]
GENESET    = args[4]
OUTPUT     = args[5] 


NCPU = args[6]
nsim = args[7]


EMPIRICAL = T
BOOTSTRP  = T

# Src files/functions
source('Scripts/R/scGSECA_general_config.R')

# 1. Read data ====
message(" -- reading: ",EXPRESSION)
expr     <- readRDS(EXPRESSION)
message(" -- reading: ",METADATA)
metadata <- read.delim(METADATA)

message(" -- reading: ",GENESET)
if(grepl("\\.gmt$",GENESET)) {
  geneset  <- read.gmt.file(GENESET)  
} else if(grepl("\\.rds$",GENESET)) {
  geneset  <- readRDS(GENESET)  
}

geneset  <- prepare_pl(geneset, expr$expr_class[[1]])
# 2. Set contrast labels ====
contrast_labels <- list()
contrast_features <- unique(metadata[,FEATURE])

if(length(contrast_features)==2) {
  # don't repeat if n phenotype labels = 2
  contrast_features <- contrast_features[2] ######
}

for(i in contrast_features) {
  L <- metadata[,FEATURE]
  names(L) <- metadata[,"Sample"]
  L[which(L==i)] <- "CASE"
  L[which(L!="CASE")] <- "CNTR"
  contrast_labels[[i]] <- L
}

iphen = c("CASE","CNTR")

# 3. Run GSECA ====
contrast_res <- list()
for(i in names(contrast_labels)) {
  message(" -- processing: ",i)
  expr$mixture_model$type <- contrast_labels[[i]][expr$mixture_model$SampleID]
  gcr   <- new_gene_class_representation(r = expr, pl = geneset, correction='fdr')
  gseca <- GSECA(pl=geneset, gcr, correction='fdr')
  
  gseca$p.emp = NA
  gseca$sr = NA
  
  if(EMPIRICAL){
    message(" [*] Empirical P-Value estimation ... ")
    gseca.emp <- GSECA.Bootstrap.empirical( expr, gseca, pl = geneset, NSIM = nsim, nc = NCPU)
    gseca$p.emp <- gseca.emp$p.emp[match(gseca$gene_set, gseca.emp$gene_set)]
    
  }
  if(BOOTSTRP){
    message("[*] Success Rate for sample size ... ")
    gseca.boot <- GSECA.Bootstrap.sample_size( expr, gseca, pl = geneset, phen = iphen, NSIM = nsim, nc = NCPU)
    if(!is.null(gseca.boot)) gseca$sr <- gseca.boot$success_rate[match(gseca$gene_set,gseca.boot$gene_set)]
  }
  gseca$gene_set <- fix_names(gseca$gene_set)
  
  res <- unique(subset(gseca,sig)[,c("gene_set","AS")])
  res <- res[order(res$AS),]
  contrast_res[[i]] <- list("gcr"=gcr, "gseca"=gseca, "res"=res)
}

# 4. Save results ====
gs_nm <- gsub("\\.(gmt|rds)$|","",basename(GENESET))
gs_nm <- gsub("\\.","_",gs_nm)
if(grepl("\\.rds$",OUTPUT)) {
  outfile <- OUTPUT
} else {
  outfile <- paste0(OUTPUT,"/contrast_res.",gs_nm,".",gsub("\\.","_",FEATURE),"_nsim",nsim,".rds")
}
message(" -- saving results to: ", outfile)
saveRDS(contrast_res, file=outfile)

