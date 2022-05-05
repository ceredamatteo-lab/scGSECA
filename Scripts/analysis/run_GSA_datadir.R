#alternatives methods to scGSECA 
#run thus cript in the dataset specific folder
args <- commandArgs(trailingOnly = TRUE)

usage <- "run_GSA.R NCORES OUTDIR DATADIR"

if(length(args)<3) {
  message("[!] Invalid argument parsing.")
  message(usage)
  quit(save = "no", status = 0, runLast = TRUE)
}

#libraries

library(AUCell)
#library(NMF)
#library(caret)
library(UCell)
#library(reshape2)
#library(ggplot2)
library(dplyr)
library(GSVA)
library(limma)



# Parse arguments 
NCORES   = args[1]
OUTDIR   = args[2]
DATADIR =  args[3]

NCORES=as.numeric(NCORES)

exp.mat = readRDS(paste0(OUTDIR,'/TPM_proteincoding.rds'))
signatures =  readRDS(paste0(DATADIR,'/pl.rds'))
m = exp.mat[,2:ncol(exp.mat)]

metadata = read.delim(paste0(DATADIR,'/metadata.txt'))
metadata$metadata_features = factor(metadata$metadata_features, levels = c('normal', 'FC'))
mod <- model.matrix(~ 1 + metadata$metadata_features)

#wd = getwd()

sim_name = tail(unlist(strsplit(OUTDIR, '/')), n=1)



#AUCell ======================
#BiocManager::install("AUCell")

start_time <- Sys.time()

set.seed(123)
cells_rankings <- AUCell_buildRankings(as.matrix(m), nCores = NCORES, plotStats = F)
cells_AUC <- AUCell_calcAUC(signatures, cells_rankings)
AUC = getAUC(cells_AUC)

saveRDS(AUC, paste0(OUTDIR,'/GSA/AUCell_', sim_name,'.rds'))

fit <- lmFit(AUC, mod)
fit <- eBayes(fit)
tt <- topTable(fit, adjust.method = 'BH', number = Inf)
saveRDS(tt, paste0(OUTDIR, '/GSA/AUCell_ALL_enrichments_lmFit_', sim_name,'.rds'))

tt <- topTable(fit, adjust.method = 'BH', p.value = 0.01, number = Inf)
saveRDS(tt, paste0(OUTDIR, '/GSA/AUCell_enrichments_lmFit_', sim_name,'.rds'))

end_time   <- Sys.time()
time_taken <- end_time - start_time

time_df   <- data.frame("dataset"= sim_name
                        ,"time_taken" = paste0(round(as.numeric(time_taken),4),attr(time_taken, "units")))

write.table(time_df, file = paste0(OUTDIR,'/GSA/time_taken_AUCell.txt')
            , row.names = F
            , col.names = T
            , sep = "\t"
            , quote = F)

w = apply(AUC, 1, function(g){
  fc = mean(g[grepl('FC', colnames(AUC))])/mean(g[grepl('normal', colnames(AUC))])
  p = wilcox.test(x = g[grepl('FC', colnames(AUC))], y = g[grepl('normal', colnames(AUC))], paired=FALSE)
  return(list(fc, p$p.value))})

res = do.call(rbind.data.frame, w)
colnames(res) = c('FC_AUC', 'p.value')
res$p.adj = p.adjust(res$p.value, "BH")

saveRDS(res, paste0(OUTDIR,'/GSA/AUCell_ALL_enrichments_wilcox_', sim_name,'.rds'))

res = subset(res, p.adj <= 0.01)

saveRDS(res, paste0(OUTDIR,'/GSA/AUCell_enrichments_wilcox_', sim_name,'.rds'))




#UCell ======================
#remotes::install_github("carmonalab/UCell", ref="v1.3", force = T)

start_time <- Sys.time()

set.seed(123)
u.scores <- ScoreSignatures_UCell(m, features = signatures, ncores = NCORES)

u.scores = t(u.scores) 

saveRDS(u.scores, paste0(OUTDIR,'/GSA/UCell_', sim_name,'.rds'))


fit <- lmFit(u.scores, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = 'BH', number = Inf)
saveRDS(tt, paste0(OUTDIR, '/GSA/UCell_ALL_enrichments_lmFit_', sim_name,'.rds'))

tt <- topTable(fit, adjust.method = 'BH', p.value = 0.01, number = Inf)
saveRDS(tt, paste0(OUTDIR,'/GSA/UCell_enrichments_lmFit_', sim_name,'.rds'))


end_time   <- Sys.time()
time_taken <- end_time - start_time

time_df      <- data.frame("dataset"= sim_name
                           ,"time_taken" = paste0(round(as.numeric(time_taken),4),attr(time_taken, "units")))

write.table(time_df, file = paste0(OUTDIR,'/GSA/time_taken_UCell.txt')
            , row.names = F
            , col.names = T
            , sep = "\t"
            , quote = F)



w = apply(u.scores, 1, function(g){
  fc = mean(g[grepl('FC', colnames(u.scores))])/mean(g[grepl('normal', colnames(AUC))])
  p = wilcox.test(x = g[grepl('FC', colnames(u.scores))], y = g[grepl('normal', colnames(AUC))], paired=FALSE)
  return(list(fc, p$p.value))})

res = do.call(rbind.data.frame, w)
colnames(res) = c('FC_UCell', 'p.value')
res$p.adj = p.adjust(res$p.value, "BH")

saveRDS(res, paste0(OUTDIR,'/GSA/UCell_ALL_enrichments_wilcox_', sim_name,'.rds'))

res = subset(res, p.adj <= 0.01)

saveRDS(res, paste0(OUTDIR,'/GSA/UCell_enrichments_wilcox_', sim_name,'.rds'))




#GSVA ===================================================

start_time <- Sys.time()

set.seed(123)
gsva.es <- gsva(as.matrix(log2(m+0.0001)), signatures, verbose=FALSE, parallel.sz = NCORES)
saveRDS(gsva.es, paste0(OUTDIR,'/GSA/GSVA_', sim_name,'.rds'))

fit <- lmFit(gsva.es, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = 'BH', number = Inf)
saveRDS(tt, paste0(OUTDIR,'/GSA/GSVA_ALL_enrichments_lmFit_', sim_name,'.rds'))

tt <- topTable(fit, adjust.method = 'BH', p.value = 0.01, number = Inf)
saveRDS(tt, paste0(OUTDIR,'/GSA/GSVA_enrichments_lmFit_', sim_name,'.rds'))


end_time   <- Sys.time()
time_taken <- end_time - start_time

time_df      <- data.frame("dataset"= sim_name
                           ,"time_taken" = paste0(round(as.numeric(time_taken),4),attr(time_taken, "units")))

write.table(time_df, file = paste0(OUTDIR,'/GSA/time_taken_GSVA.txt')
            , row.names = F
            , col.names = T
            , sep = "\t"
            , quote = F)



#ssGSEA =================================================

start_time <- Sys.time()

set.seed(123)
ssgsea.es <- gsva(as.matrix(log2(m+0.0001)), signatures, method = 'ssgsea', verbose=FALSE, parallel.sz=NCORES)
saveRDS(ssgsea.es, paste0(OUTDIR,'/GSA/ssGSEA_', sim_name,'.rds'))

fit <- lmFit(ssgsea.es, mod)
fit <- eBayes(fit)

tt <- topTable(fit, adjust.method = 'BH', number = Inf)
saveRDS(tt, paste0(OUTDIR,'/GSA/ssGSEA_ALL_enrichments_lmFit_', sim_name,'.rds'))

tt <- topTable(fit, adjust.method = 'BH', p.value = 0.01, number = Inf)
saveRDS(tt, paste0(OUTDIR,'/GSA/ssGSEA_enrichments_lmFit_', sim_name,'.rds'))


end_time   <- Sys.time()
time_taken <- end_time - start_time

time_df      <- data.frame("dataset"= sim_name
                           ,"time_taken" = paste0(round(as.numeric(time_taken),4),attr(time_taken, "units")))

write.table(time_df, file = paste0(OUTDIR,'/GSA/time_taken_ssGSEA.txt')
            , row.names = F
            , col.names = T
            , sep = "\t"
            , quote = F)
