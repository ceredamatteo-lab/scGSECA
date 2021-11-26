#Script for Figure 1 

setwd('/Volumes/Dexter/GBM/Results_paper/')

library(plyr)
library(dplyr)
library(stringr)
library(ggplot2)
library(e1071) 
library(reshape2)

#A_expression_profiles ==================================================================


f  <- list.files(path='~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA',
                 recursive=F,
                 pattern="proteincoding",
                 full.names=T)

expressed_genes=data.frame() 
M = data.frame()
total_M = data.frame()

sampling = 30 

for (i in f){
  
  data=readRDS(i)
  df_name = str_match(i, "t_scGSECA/\\s*(.*?)\\s*_TPM_pro")[,2]
  data = data[, ! names(data) == 'ensembl_gene_id' ]
  data[data<1] <- 0 
  #data = data[which(rowSums(data[,2:ncol(data)]>0)>10), ]
  
  eg = apply(data, 2, function(x) sum(x>0))
  expressed_genes = rbind.data.frame(expressed_genes, c(df_name,mean(eg) ,sd(eg)))
  
  set.seed(51294)
  
  m = data[, sample(1:ncol(data), size = sampling, replace = F)]
  #m=data
  m = melt(m)
  m$value = log2(m$value)
  m=subset(m, is.finite(value))
  m$df = df_name
  
  M = rbind(M, m)
  #total_M = rbind(total_M, m)
  
  rm(m)
} 

saveRDS(total_M, 'expr_profiles_all_df_log2TPM.rds')
saveRDS(M, 'expr_profiles_samplingFrom_all_df_log2TPM.rds')


pdf('Figures/Expression_profiles_smart-seq2_datasets.pdf')
ggplot(M, aes(x=(value)))+
  geom_density(aes(group=variable, color=factor(df, levels=c('tonsil', 'gbm', 'development', 'prostate'))), alpha=0.5)+
  scale_color_manual(values = c('#44AA99', '#88CCEE', '#DDCC77', '#CC6677'))+
  geom_density(aes(x=value))+
  theme_minimal()+xlab('log(TPM)')+ylab('Density')+facet_wrap(~factor(df, levels=c('tonsil', 'gbm', 'development', 'prostate')),4)+xlim(-7,16)+
  theme(legend.position = 'none')
dev.off()  



colnames(expressed_genes) = c('df', 'mean', 'sd')
expressed_genes[,2:3] <- apply(expressed_genes[,2:3], 2, function(c) {c = as.numeric(as.character(c))})


pdf('Figures/Expressed_genes_smart-seq2_datasets.pdf')
ggplot(expressed_genes, aes(x=reorder(df, mean), y=mean)) + 
  geom_bar(stat="identity", color="black", position=position_dodge(), fill = 'lightblue3') +
  geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=.2, position=position_dodge(.9))+theme_minimal()+
  theme(axis.text.x = element_text(size=14, angle=90))+xlab('')
dev.off()





#B_model_proportions ====================================================================

g  <- list.files(path='./02_Preprocessing',
                 recursive=F,
                 pattern="ParameterSuggestions",
                 full.names=T)

df = data.frame()
assignments = data.frame()

for (i in g) {
  data=readRDS(i)
  df_name = str_match(i, "Suggestions_boot10_\\s*(.*?)\\s*_TPM_")[,2]
  df = rbind.data.frame(df, c(df_name, prop.table(table(data$mfs_model))))
  
  tmp = data[, c('sampleID', 'mfs_model')]
  tmp$dataset = df_name
  assignments = rbind.data.frame(assignments, tmp)
  
  rm(tmp)
}

saveRDS(assignments, 'assigned_model_all_datasets.rds')  


colnames(df) = c('data', 'unimodals', 'bimodals')
df=melt(df, measure.vars = c('unimodals', 'bimodals'))
df$value = as.numeric(as.character(df$value))
saveRDS(df, 'Proportion_unimod_bimod.rds')




pdf('Figures/Proportion_unimod_bimod.pdf')
ggplot(df, aes(x=factor(data, levels=c('tonsil', 'gbm', 'development', 'prostate')), y=value)) + 
  scale_fill_manual(values = c('olivedrab3', 'darkgreen'))+
  geom_bar(stat = "identity", aes(fill = variable), position = "dodge", width = 0.60)+
  theme_minimal()+
  theme(axis.text.x = element_text(size=14, angle=90))+xlab('')
dev.off()



#test unimodals: are they gaussians? 

total_M= readRDS('expr_profiles_all_df_log2TPM.rds')
assignments = readRDS('assigned_model_all_datasets.rds')  

test_unimodals = total_M %>% dplyr::group_by(variable) %>% dplyr::summarize(FanoFactor = (sd(value)^2)/mean(value), skewness = skewness(value))

assignments = assignments[order(match(assignments$sampleID, test_unimodals$variable)),]

test_unimodals = cbind.data.frame(test_unimodals, assignments[, c('mfs_model', 'dataset')]) 

test_unimodals$dataset = factor(test_unimodals$dataset, levels=c('tonsil', 'gbm', 'development', 'prostate'))

pdf('Figures/skewness_unimodals.pdf', width = 4, height = 3)
ggplot(subset(test_unimodals, mfs_model == 1))+
  geom_boxplot(aes(x=dataset, y=skewness), fill = 'steelblue3', color='steelblue', alpha=0.4)+
  theme_minimal()+geom_hline(yintercept = 0 , color='red')
dev.off()

ggplot(subset(test_unimodals, mfs_model == 1))+
  geom_boxplot(aes(x=dataset, y=FanoFactor), fill = 'palegreen', color='palegreen3', alpha=0.4)+
  theme_minimal()+geom_hline(yintercept = 1 , color='red')
  

  


#compute significance level
t.test(as.numeric(subset(test_unimodals, mfs_model == 1 & dataset == 'gbm')$skewness), mu = 0)
t.test(as.numeric(subset(test_unimodals, mfs_model == 1 & dataset == 'tonsil')$skewness), mu = 0)
t.test(as.numeric(subset(test_unimodals, mfs_model == 1 & dataset == 'development')$skewness), mu = 0)
t.test(as.numeric(subset(test_unimodals, mfs_model == 1 & dataset == 'prostate')$skewness), mu = 0)




# for (i in g) {
#   data=readRDS(i)
#   df_name = str_match(i, "Suggestions_boot10_\\s*(.*?)\\s*_TPM_")[,2]
#   
#   summary = data.frame(mfs_model = c(1,2),
#                        mean1 = c( mean(subset(data, mfs_model == 1)$m1), mean(subset(data, mfs_model == 2)$m1) ),
#                        mean2 = c( NA, mean(subset(data, mfs_model == 2)$m2) ), 
#                        sdmean1 = c( sd(subset(data, mfs_model == 1)$m1), sd(subset(data, mfs_model == 2)$m1) ),
#                        sdmean2 = c( NA, sd(subset(data, mfs_model == 2)$m2) ), 
#                        
#                        sd1 = c( mean(subset(data, mfs_model == 1)$s1), mean(subset(data, mfs_model == 2)$s1) ),
#                        sd2 = c( NA, mean(subset(data, mfs_model == 2)$s2) ), 
#                        sdsd1 = c( sd(subset(data, mfs_model == 1)$s1), sd(subset(data, mfs_model == 2)$s1) ),
#                        sdsd2 = c( NA, sd(subset(data, mfs_model == 2)$s2) ), 
#                        
#                        l1 = c( mean(subset(data, mfs_model == 1)$l1), mean(subset(data, mfs_model == 2)$l1) ),
#                        l2 = c( NA, mean(subset(data, mfs_model == 2)$l2) ),
#                        sdl1 = c( sd(subset(data, mfs_model == 1)$l1), sd(subset(data, mfs_model == 2)$l1) ),
#                        sdl2 = c( NA, sd(subset(data, mfs_model == 2)$l2) ))
#                        
#                        
# ggplot(summary) + 
#     geom_bar(aes(x=factor(mfs_model), y=mean1), stat="identity", color="black", position=position_dodge(), fill = 'lightblue3') +
#     geom_errorbar(aes(x=factor(mfs_model), y=mean1, ymin=mean1-sdmean1, ymax=mean1+sdmean1), width=.2, position=position_dodge(.9))+theme_minimal()+
#     theme(axis.text.x = element_text(size=14, angle=90))+xlab('')+
#     geom_bar(aes(x=factor(mfs_model), y=mean1), stat="identity", color="black", position=position_dodge(), fill = 'lightblue3') +
#     geom_errorbar(aes(x=factor(mfs_model), y=mean1, ymin=mean1-sdmean1, ymax=mean1+sdmean1), width=.2, position=position_dodge(.9))
#   
#   
#   
# }
# 

f  <- list.files(path='~/Desktop/PHD/SC_projects/scGSECA/Data/Normalized_dataset_scGSECA',
                 recursive=F,
                 pattern="proteincoding",
                 full.names=T)


df_expr = data.frame()

for (i in f){
  
  data=readRDS(i)
  df_name = str_match(i, "t_scGSECA/\\s*(.*?)\\s*_TPM_pro")[,2]
  data = data[, ! names(data) == 'ensembl_gene_id' ]
  data = data[which(rowSums(data>0)>10), ]
  
  eg = apply(data, 2, function(x) sum(x>0))
  
  DF = cbind.data.frame(eg, colnames(data))
  DF$df = df_name
  
  df_expr = rbind.data.frame(df_expr, DF)}
    

colnames(df_expr) = c('expressed_genes', 'cell', 'dataset')

ommioddio = merge(df_expr, assignments, by.x = 'cell', by.y = "sampleID" )


pdf('Figures/expressed_genes_strat.pdf', width = 6, height = 4)
ggplot(ommioddio,aes(x = factor(mfs_model) , y = expressed_genes, fill = factor(mfs_model)))+
  geom_boxplot()+
  scale_fill_manual(values = c('olivedrab3', 'darkgreen'))+
  ggsignif::geom_signif(comparisons = list(c(1,2)), map_signif_level = c("***"=0.001, "**"=0.01, "*"=0.05) )+
  theme_bw()+facet_grid(~factor(dataset.y, levels = c('tonsil', 'gbm', 'development', 'prostate')))
dev.off()


