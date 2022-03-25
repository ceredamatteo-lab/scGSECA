#scGSECA ============
#collect scGSECAresults from simulations
options(stringsAsFactors=FALSE)
library(ggplot2)
library(reshape2)

f = list.files(path ='/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24',
               pattern ='contrast_res', full.names = T, recursive = T)

scGSECA_simulations = data.frame(simulation = character(),   
                                 N_sig = numeric(),
                                 nFC_nsig = numeric(),
                                 stringsAsFactors = FALSE)

for (i in f){
  print(i)
  
  df = readRDS(i)
  df_name = unlist(strsplit(i, '/'))[9]
  
  res=df$FC$res
  
  #scGSECA_simulations[nrow(scGSECA_simulations)+1,] = c(df_name, nrow(res), length(grep('DEG', res$gene_set)))
  temp = list(simulation = df_name, N_sig = nrow(res), nFC_nsig = length(grep('DEG', res$gene_set)))
  scGSECA_simulations = rbind.data.frame(scGSECA_simulations, temp)
}


scGSECA_simulations$TOT_GS = 100
saveRDS(scGSECA_simulations, '/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/significative_pathways_simulations.rds')


scGSECA_simulations = readRDS('~/Desktop/GSE93593/significative_pathways_simulations.rds')

scGSECA_simulations = cbind(scGSECA_simulations, do.call(rbind, strsplit(scGSECA_simulations$simulation, "_", perl=TRUE)))

colnames(scGSECA_simulations)[5:9] = c('beta', 'gamma', 'p', 'fc', 'n_cells')
scGSECA_simulations$beta = as.numeric(sapply(strsplit(scGSECA_simulations$beta, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
scGSECA_simulations$gamma = as.numeric(sapply(strsplit(scGSECA_simulations$gamma, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
scGSECA_simulations$p = as.numeric(sapply(strsplit(scGSECA_simulations$p, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
scGSECA_simulations$fc = as.numeric(sapply(strsplit(scGSECA_simulations$fc, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
scGSECA_simulations$n_cells = as.numeric(sapply(strsplit(scGSECA_simulations$n_cells, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))

scGSECA_simulations$TP = 100*as.numeric(scGSECA_simulations$beta)                  #true positives
scGSECA_simulations$FP = scGSECA_simulations$N_sig - scGSECA_simulations$nFC_nsig  #false positives
scGSECA_simulations$FN = scGSECA_simulations$TP - scGSECA_simulations$nFC_nsig     #false negatives

scGSECA_simulations$Precision = scGSECA_simulations$TP/(scGSECA_simulations$TP + scGSECA_simulations$FP)
scGSECA_simulations$Recall = scGSECA_simulations$TP/(scGSECA_simulations$TP + scGSECA_simulations$FN)
scGSECA_simulations$F1 = scGSECA_simulations$TP/(scGSECA_simulations$TP + ((scGSECA_simulations$FN +scGSECA_simulations$FP)/2))



scGSECA_simulations$beta_gamma = paste0(scGSECA_simulations$beta, '-', scGSECA_simulations$gamma)
saveRDS(scGSECA_simulations, '~/Desktop/GSE93593/significative_pathways_simulations.rds')

# ggplot(scGSECA_simulations)+
#   geom_line(aes(x = fc, y=F1, group=factor(beta),color=factor(beta)))+
#   geom_point(aes(x = fc, y=F1, group=factor(beta),color=factor(beta)))+
#   facet_wrap(~gamma+p)+theme_minimal()

pdf('~/Desktop/GSE93593/F1_scGSECA_n600.pdf', width = 7, height = 2)
ggplot(scGSECA_simulations)+
  geom_line(aes(x = factor(fc), y=F1, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=F1, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()    


pdf('~/Desktop/GSE93593/Precision_scGSECA_n600.pdf', width = 7, height = 2)
ggplot(scGSECA_simulations)+
  geom_line(aes(x = factor(fc), y=Precision, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=Precision, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()  

pdf('~/Desktop/GSE93593/Recall_scGSECA_n600.pdf', width = 7, height = 2)
ggplot(scGSECA_simulations)+
  geom_line(aes(x = factor(fc), y=Recall, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=Recall, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()  



#ssGSEA ==========
f = list.files(path ='~/Desktop/GSE93593/ssGSEA_results_simulations',
               pattern ='enrichment', full.names = T, recursive = T)

ssGSEA_simulations = data.frame(simulation = character(),   
                                N_sig = numeric(),
                                nFC_nsig = numeric(),
                                stringsAsFactors = FALSE)

for (i in f){
  print(i)
  
  df = readRDS(i)
  df_name = unlist(strsplit(i, '/'))[7]
  df_name=gsub('enrichments_', '', df_name)
  df_name=gsub('.rds', '', df_name)
  
  temp = list(simulation = df_name, N_sig = nrow(df), nFC_nsig = length(grep('DEG', rownames(df))))
  ssGSEA_simulations = rbind.data.frame(ssGSEA_simulations, temp)
}


ssGSEA_simulations$TOT_GS = 100

ssGSEA_simulations = cbind(ssGSEA_simulations, do.call(rbind, strsplit(ssGSEA_simulations$simulation, "_", perl=TRUE)))

colnames(ssGSEA_simulations)[5:9] = c('beta', 'gamma', 'p', 'fc', 'n_cells')
ssGSEA_simulations$beta = as.numeric(sapply(strsplit(ssGSEA_simulations$beta, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
ssGSEA_simulations$gamma = as.numeric(sapply(strsplit(ssGSEA_simulations$gamma, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
ssGSEA_simulations$p = as.numeric(sapply(strsplit(ssGSEA_simulations$p, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
ssGSEA_simulations$fc = as.numeric(sapply(strsplit(ssGSEA_simulations$fc, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
ssGSEA_simulations$n_cells = as.numeric(sapply(strsplit(ssGSEA_simulations$n_cells, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))

ssGSEA_simulations$TP = 100*as.numeric(ssGSEA_simulations$beta)                  #true positives
ssGSEA_simulations$FP = ssGSEA_simulations$N_sig - ssGSEA_simulations$nFC_nsig  #false positives
ssGSEA_simulations$FN = ssGSEA_simulations$TP - ssGSEA_simulations$nFC_nsig     #false negatives

ssGSEA_simulations$Precision = ssGSEA_simulations$TP/(ssGSEA_simulations$TP + ssGSEA_simulations$FP)
ssGSEA_simulations$Recall = ssGSEA_simulations$TP/(ssGSEA_simulations$TP + ssGSEA_simulations$FN)
ssGSEA_simulations$F1 = ssGSEA_simulations$TP/(ssGSEA_simulations$TP + ((ssGSEA_simulations$FN +ssGSEA_simulations$FP)/2))



ssGSEA_simulations$beta_gamma = paste0(ssGSEA_simulations$beta, '-', ssGSEA_simulations$gamma)


saveRDS(ssGSEA_simulations, '~/Desktop/GSE93593/ssGSEA_results_simulations/significative_pathways_simulations_ssGSEA.rds')

pdf('~/Desktop/GSE93593/F1_ssGSEA_n600.pdf', width = 7, height = 2)
ggplot(ssGSEA_simulations)+
  geom_line(aes(x = factor(fc), y=F1, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=F1, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()    


pdf('~/Desktop/GSE93593/Precision_ssGSEA_n600.pdf', width = 7, height = 2)
ggplot(ssGSEA_simulations)+
  geom_line(aes(x = factor(fc), y=Precision, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=Precision, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()  

pdf('~/Desktop/GSE93593/Recall_ssGSEA_n600.pdf', width = 7, height = 2)
ggplot(ssGSEA_simulations)+
  geom_line(aes(x = factor(fc), y=Recall, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=Recall, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()  


#GSVA ==========
f = list.files(path ='~/Desktop/GSE93593/GSVA_results_simulations',
               pattern ='enrichment', full.names = T, recursive = T)

GSVA_simulations = data.frame(simulation = character(),   
                                N_sig = numeric(),
                                nFC_nsig = numeric(),
                                stringsAsFactors = FALSE)

for (i in f){
  print(i)
  
  df = readRDS(i)
  df_name = unlist(strsplit(i, '/'))[7]
  df_name=gsub('enrichments_', '', df_name)
  df_name=gsub('.rds', '', df_name)
  
  temp = list(simulation = df_name, N_sig = nrow(df), nFC_nsig = length(grep('DEG', rownames(df))))
  GSVA_simulations = rbind.data.frame(GSVA_simulations, temp)
}


GSVA_simulations$TOT_GS = 100

GSVA_simulations = cbind(GSVA_simulations, do.call(rbind, strsplit(GSVA_simulations$simulation, "_", perl=TRUE)))

colnames(GSVA_simulations)[5:9] = c('beta', 'gamma', 'p', 'fc', 'n_cells')
GSVA_simulations$beta = as.numeric(sapply(strsplit(GSVA_simulations$beta, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
GSVA_simulations$gamma = as.numeric(sapply(strsplit(GSVA_simulations$gamma, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
GSVA_simulations$p = as.numeric(sapply(strsplit(GSVA_simulations$p, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
GSVA_simulations$fc = as.numeric(sapply(strsplit(GSVA_simulations$fc, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
GSVA_simulations$n_cells = as.numeric(sapply(strsplit(GSVA_simulations$n_cells, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))

GSVA_simulations$TP = 100*as.numeric(GSVA_simulations$beta)                  #true positives
GSVA_simulations$FP = GSVA_simulations$N_sig - GSVA_simulations$nFC_nsig  #false positives
GSVA_simulations$FN = GSVA_simulations$TP - GSVA_simulations$nFC_nsig     #false negatives

GSVA_simulations$Precision = GSVA_simulations$TP/(GSVA_simulations$TP + GSVA_simulations$FP)
GSVA_simulations$Recall = GSVA_simulations$TP/(GSVA_simulations$TP + GSVA_simulations$FN)
GSVA_simulations$F1 = GSVA_simulations$TP/(GSVA_simulations$TP + ((GSVA_simulations$FN +GSVA_simulations$FP)/2))



GSVA_simulations$beta_gamma = paste0(GSVA_simulations$beta, '-', GSVA_simulations$gamma)


saveRDS(GSVA_simulations, '~/Desktop/GSE93593/GSVA_results_simulations/significative_pathways_simulations_GSVA.rds')

pdf('~/Desktop/GSE93593/F1_GSVA_n600.pdf', width = 7, height = 2)
ggplot(GSVA_simulations)+
  geom_line(aes(x = factor(fc), y=F1, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=F1, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()    


pdf('~/Desktop/GSE93593/Precision_GSVA_n600.pdf', width = 7, height = 2)
ggplot(GSVA_simulations)+
  geom_line(aes(x = factor(fc), y=Precision, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=Precision, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()  

pdf('~/Desktop/GSE93593/Recall_GSVA_n600.pdf', width = 7, height = 2)
ggplot(GSVA_simulations)+
  geom_line(aes(x = factor(fc), y=Recall, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=Recall, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()  


#UCell =======

f = list.files(path ='~/Desktop/GSE93593/UCell_results_simulations',
               pattern ='enrichment', full.names = T, recursive = T)

UCell_simulations = data.frame(simulation = character(),   
                                N_sig = numeric(),
                                nFC_nsig = numeric(),
                                stringsAsFactors = FALSE)

for (i in f){
  print(i)
  
  df = readRDS(i)
  df_name = unlist(strsplit(i, '/'))[7]
  df_name=gsub('enrichments_', '', df_name)
  df_name=gsub('.rds', '', df_name)
  
  temp = list(simulation = df_name, N_sig = nrow(df), nFC_nsig = length(grep('DEG', rownames(df))))
  UCell_simulations = rbind.data.frame(UCell_simulations, temp)
}


UCell_simulations$TOT_GS = 100

UCell_simulations = cbind(UCell_simulations, do.call(rbind, strsplit(UCell_simulations$simulation, "_", perl=TRUE)))

colnames(UCell_simulations)[5:9] = c('beta', 'gamma', 'p', 'fc', 'n_cells')
UCell_simulations$beta = as.numeric(sapply(strsplit(UCell_simulations$beta, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
UCell_simulations$gamma = as.numeric(sapply(strsplit(UCell_simulations$gamma, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
UCell_simulations$p = as.numeric(sapply(strsplit(UCell_simulations$p, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
UCell_simulations$fc = as.numeric(sapply(strsplit(UCell_simulations$fc, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))
UCell_simulations$n_cells = as.numeric(sapply(strsplit(UCell_simulations$n_cells, "(?=[A-Za-z])(?<=[0-9])|(?=[0-9])(?<=[A-Za-z])", perl=TRUE),'[[', 2))

UCell_simulations$TP = 100*as.numeric(UCell_simulations$beta)                  #true positives
UCell_simulations$FP = UCell_simulations$N_sig - UCell_simulations$nFC_nsig  #false positives
UCell_simulations$FN = UCell_simulations$TP - UCell_simulations$nFC_nsig     #false negatives

UCell_simulations$Precision = UCell_simulations$TP/(UCell_simulations$TP + UCell_simulations$FP)
UCell_simulations$Recall = UCell_simulations$TP/(UCell_simulations$TP + UCell_simulations$FN)
UCell_simulations$F1 = UCell_simulations$TP/(UCell_simulations$TP + ((UCell_simulations$FN +UCell_simulations$FP)/2))



UCell_simulations$beta_gamma = paste0(UCell_simulations$beta, '-', UCell_simulations$gamma)

saveRDS(UCell_simulations, '~/Desktop/GSE93593/UCell_results_simulations/significative_pathways_simulations_UCell.rds')

pdf('~/Desktop/GSE93593/F1_UCell_n600.pdf', width = 7, height = 2)
ggplot(UCell_simulations)+
  geom_line(aes(x = factor(fc), y=F1, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=F1, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()    


pdf('~/Desktop/GSE93593/Precision_UCell_n600.pdf', width = 7, height = 2)
ggplot(UCell_simulations)+
  geom_line(aes(x = factor(fc), y=Precision, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=Precision, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()  

pdf('~/Desktop/GSE93593/Recall_UCell_n600.pdf', width = 7, height = 2)
ggplot(UCell_simulations)+
  geom_line(aes(x = factor(fc), y=Recall, group=factor(beta_gamma),color=factor(beta_gamma)))+
  geom_point(aes(x = factor(fc), y=Recall, group=factor(beta_gamma),color=factor(beta_gamma)))+ylim(0,1)+
  facet_grid(~p+beta)+theme_bw()+scale_color_manual(values = c('#98c1d9', '#3d5a80', '#ffb703', '#d62828'))+
  labs(color='beta-gamma')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()  













#TypeIerror ======

ucell = readRDS('~/Desktop/GSE93593/UCell_results_simulations/significative_pathways_simulations_UCell.rds')
ucell$method = 'UCell'


ssGSEA = readRDS('~/Desktop/GSE93593/ssGSEA_results_simulations/significative_pathways_simulations_ssGSEA.rds')
ssGSEA$method = 'ssGSEA'

GSVA = readRDS('~/Desktop/GSE93593/GSVA_results_simulations/significative_pathways_simulations_GSVA.rds')
GSVA$method = 'GSVA'


scGSECA = readRDS('~/Desktop/GSE93593/significative_pathways_simulations.rds')
scGSECA$method = 'scGSECA'



total = rbind.data.frame(scGSECA, ucell)
total = rbind.data.frame(total, ssGSEA)
total = rbind.data.frame(total, GSVA)

pdf('~/Desktop/GSE93593/TypeIerror_allMethods_n600.pdf', width = 9, height = 2)
ggplot(total)+
  geom_line(aes(x = factor(fc), y=FP/100, group=method,color=method))+
  geom_point(aes(x = factor(fc), y=FP/100, group=method,color=method))+
  facet_grid(beta~p+gamma)+theme_bw()+scale_color_manual(values = c('#1b998b','#2e294e','#f46036','#c5d86d'))+#d7263d  
  labs(color='Method')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))+ylab('Type I error')
dev.off()  





pdf('~/Desktop/GSE93593/TypeIIerror_allMethods_n600.pdf', width = 9, height = 2)
ggplot(total)+
  geom_line(aes(x = factor(fc), y=FN/100, group=method,color=method))+
  geom_point(aes(x = factor(fc), y=FN/100, group=method,color=method))+
  facet_grid(~p+beta+gamma)+theme_bw()+scale_color_manual(values = c('#1b998b','#2e294e','#f46036','#c5d86d'))+#d7263d  
  labs(color='Method')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))+ylab('Type II error')
dev.off()  




pdf('~/Desktop/GSE93593/F1_allMethods_n600.pdf', width = 9, height = 2)
ggplot(total)+
  geom_line(aes(x = factor(fc), y=F1, group=method,color=method))+
  geom_point(aes(x = factor(fc), y=F1, group=method,color=method))+
  facet_grid(~p+beta+gamma)+theme_bw()+scale_color_manual(values = c('#1b998b','#2e294e','#f46036','#c5d86d'))+#d7263d  
  labs(color='Method')+xlab('FC')+theme(strip.background = element_rect(fill = "#d7e3fc"))
dev.off()


#geom_boxplot(aes(x = factor(fc), y=F1,color=method))+


