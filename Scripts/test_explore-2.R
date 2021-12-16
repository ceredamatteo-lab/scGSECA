# Test
# Explore results 
# Resurces ----
# packages ---
suppressWarnings(suppressMessages(library(scRNAseqRtools)))
suppressWarnings(suppressMessages(library(SingleCellExperiment)))
# library(scater)
# library(scran)
# library(Matrix)
# library(caret)
# src ---
source('Scripts/01_preprocessing_FMM_component_analysis_internal_boot-2.R')
source("../GSECA/Scripts/config.R")

# paths ---
path_results  <-  "Results/all_datasets/whole_transcriptome"
results_dir_pattern <- "whole_transcriptome"

if(!dir.exists(path_results)) dir.create(path_results, recursive = T)

# parameters ---
assay.var = "logcounts"

# 1. Load data ----
path_selection  <- list.files("Results"
                              , pattern="ParameterSuggestions_boot10.rds$"
                              , full.names = T
                              , recursive = T)
path_selection <- grep(results_dir_pattern, path_selection, value = T)
names(path_selection) <- gsub(paste0("Results\\/(.*)\\/",results_dir_pattern,"\\/.*"),"\\1",path_selection)

selection <- lapply(path_selection,readRDS)

# path_all_parameters  <- list.files("Results"
#                                    , pattern = "DF_allParameters_boot10.rds$"
#                                    , full.names = T
#                                    , recursive = T)
# 
# all_parameters <- readRDS(path_all_parameters)

# 2. Visualize model selection ----
assignments <- lapply(names(selection), function(x) {
  y <- data.frame(dataset=x, prop.table(table(selection[[x]]$mfs_model)))
  colnames(y)[2:3] <- c("model","proportion")
  levels(y$model) <- gsub("^1$","unimodal",levels(y$model))
  levels(y$model) <- gsub("^2$","bimodal",levels(y$model))
  y$proportion <- round(100*y$proportion,2)
  return(y)
})
assignments <- do.call(rbind.data.frame,assignments)

passignments <- ggplot(assignments, aes(x=dataset,y=proportion, fill=model)) + 
  geom_col(position = "dodge",width=0.6) + theme_bw() + my_theme_2 + 
  ylab("Proportion of cells [%]") + 
  scale_fill_manual(values = RColorBrewer::brewer.pal(6,"Greens")[c(3,5)]) +
  theme(legend.key.size = unit(4,'mm'), axis.text.x = element_text(angle=45, hjust = 1,vjust = 1)) + 
  geom_label(aes(label=proportion), show.legend = F, size=2, nudge_y = 2)

outfile <- paste0(path_results,"/assignments.pdf")
message(" -- writing to: ", outfile)
pdf(file = outfile, paper = "a4",width=unit(2.5,'cm'),height = unit(4,'cm'))
print(passignments)
dev.off()

# 3. Visualize distributions ----
path_sce  <- list.files("Results"
                        , pattern="sce.rds$"
                        , full.names = T
                        , recursive = T)
sce <- lapply(path_sce, readRDS)
names(sce) <- gsub("Results\\/(.*)\\/sce.rds","\\1",path_sce)

m <- lapply(names(sce), function(x) 
  {
  m_x <- assay(sce[[x]], assay.var)
  n_cells_x <- ncol(m_x)
  # m_x <- m_x[,sample(1:ncol(m_x),30)]
  m_x <- melt(m_x)
  m_x <- m_x[m_x$value>0,]
  colnames(m_x) <- c("gene_id","sample","value")
  m_x$dataset <- paste0(x, " [ n. of cells = ",n_cells_x," ]")
  return(m_x)
})
m <- do.call(rbind.data.frame,m)
pdensities <- ggplot(m, aes(x=value,group=sample, col=dataset))+
  facet_wrap(~dataset, ncol=1, scales = "free_y") +
  geom_density(alpha=0.3, size=0.1, show.legend = F) +
  theme_bw() + my_theme + xlab('logNormCounts [ > 0 ]')+
  ylab('Density') + scale_color_aaas()

outfile <- paste0(path_results,"/densities.pdf")
message(" -- writing to: ", outfile)
pdf(file = outfile, paper = "a4",width=unit(4,'cm'),height = unit(10,'cm'))
print(pdensities)
dev.off()

# 4. Model outcome - logistic regression ----
# path_sce_obj    <- "Results/GSE136447/sce.rds"
# sce <- readRDS(path_sce_obj)
# model_data <- merge(colData(sce), selection, by.x="Sample", by.y="sampleID")
# model_data           <- as.data.frame(model_data)
# model_data$mfs_model <- factor(model_data$mfs_model)
# model_formula <- "mfs_model ~ assigned_reads + ngenes + perc_mitochondrial + perc_rRNA + perc_protein_coding + perc_lncRNA"
# model_logreg  <- stats::glm(formula = as.formula(model_formula)
#                             , family = "binomial"
#                             , data = model_data)
# print(summary(model_logreg))
# 
# outfile <- paste0(path_results,"/model_logreg.rds")
# saveRDS(model_logreg, file = outfile)
# 
