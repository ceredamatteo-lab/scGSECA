library(scDesign2)


#functions for generating alterations in data

check_DEG = function(pl, n_DE_GS, n_DE_genes, P ){
  
  m = r = t = matrix(NA, n_DE_GS, n_DE_GS)
  for(i in 1:n_DE_GS)
    for(j in 1:n_DE_GS) {
      m[i,j] = length(intersect(   pl[[i]][ 1:n_DE_genes ]
                                   , pl[[j]][ 1:n_DE_genes ]) ) 
      r[i,j] = length(intersect(   pl[[i]][ 1:n_DE_genes ]
                                   , pl[[j]][ (n_DE_genes+1):P ]) )
      t[i,j] = length(intersect(   pl[[i]]
                                   , pl[[j]]) ) 
    }
  
  ut <- upper.tri(m, diag = T)
  m[ut] <- NA;  #rowSums(m, na.rm = T)
  r[ut] <- NA;  #rowSums(r, na.rm = T)
  t[ut] <- NA;  #rowSums(r, na.rm = T)
  
  cat("Any overlap between DE genes in DE gene sets?\n-->", any(m>0, na.rm = T), "\n" )
  cat("Any overlap between DE & CNTR genes in DE gene sets?\n-->", any(r>0, na.rm = T), "\n" )
  cat("Any overlap between CNTR genes?\n-->", any(t>0, na.rm = T), "\n" )
  list(m, r, t)
  
}



generate_DEG_popularity_UD = function(parameter_set,
                                      outdir,
                                      ranking) #parameter set provided by the grid search) 
{ 
  
  
  message("[*] Get max combination")
  
  attributes(parameter_set) <- NULL
  
  N_GS = 500 #number of gene sets fixed
  beta = parameter_set[[1]]
  P = parameter_set[[2]]
  gamma = parameter_set[[3]]
  
  
  totg = ranking$gene     #names(gene_popularity_new) #passo il vettore di popolarità
  
  max_n_DE_genes = floor( (beta * N_GS ) * ( gamma * P) )  # max % DEGS * max % DEG in GS
  
  n_DE_GS      = floor( N_GS * beta )
  n_DE_genes   = floor( P * gamma )
  n_cnrt_genes = P - n_DE_genes
  
  
  set.seed(51294)
  
  DE_UP   = sample(totg, round(n_DE_GS/2)*n_DE_genes )  #select gene UP #round(max_n_DE_genes/2)
  
  CNTR = setdiff(totg, DE_UP)
  
  DE_DOWN   = sample(CNTR, (n_DE_GS - round(n_DE_GS/2))*n_DE_genes )  #select gene DOWN #(max_n_DE_genes - round(max_n_DE_genes/2))
  
  CNTR = setdiff(CNTR, DE_DOWN)
  DE = c(DE_UP, DE_DOWN)
  
  print(intersect(DE, CNTR))
  
  originalDE = DE
  
  save(DE_UP, DE_DOWN, CNTR, file=paste0(outdir,"/genes.Rdata"))
  
  pl = vector("list", N_GS)
  
  
  
  cat("# DE GeneSets =\t", n_DE_GS, "\n# DE UP GeneSets =\t", round(n_DE_GS/2),"\n# DE DOWN GeneSets =\t", (n_DE_GS - round(n_DE_GS/2)),"\n# DE genes =\t", n_DE_genes, "\n# CNTR genes =\t", n_cnrt_genes, "\n")
  
  for(i in 1:round(n_DE_GS/2) ){
    
    pl[[i]] = c(  sample(DE_UP,   n_DE_genes, replace = F )
                  , sample(CNTR, n_cnrt_genes,  replace = F ) )
    
    
    DE_UP = setdiff( DE_UP, pl[[i]][ 1:n_DE_genes] )
  } 
  
  for(i in (round(n_DE_GS/2)+1):n_DE_GS){
    
    pl[[i]] = c(  sample(DE_DOWN,   n_DE_genes, replace = F )
                  , sample(CNTR, n_cnrt_genes,  replace = F ) )
    
    
    DE_DOWN = setdiff( DE_DOWN, pl[[i]][ 1:n_DE_genes ] )
  }  
  
  for(i in (n_DE_GS+1):N_GS ){
    
    pl[[i]] = sample(CNTR, P,  replace = F ) 
    
  }  
  
  names(pl) <- c(paste0("DEGS_U", 1:round(n_DE_GS/2)), paste0("DEGS_D", (round(n_DE_GS/2)+1):n_DE_GS), paste0("GS", (n_DE_GS+1):N_GS))
  
  
  check = check_DEG(pl, n_DE_GS, n_DE_genes, P)
  saveRDS(pl, file = paste0(outdir,"/pl.rds")) }

generateSimulationData_UD = function(NORM_DATA_FILENAME, 
                                     OUTDIR, 
                                     NCELLS, 
                                     b,     
                                     p,    
                                     g,    
                                     fc){
  
  
  for (n in NCELLS){ #iteration over the number of simulated cells 
    
    data <- readRDS(file = NORM_DATA_FILENAME)
    data = data[,1:(n+1)]
    
    gene_popularity = rowSums(data[,2:ncol(data)]>0)
    gene_expression = rowMeans(data[,2:ncol(data)])
    
    
    
    gene_ranking = data.frame(gene = data$`map$gene_id_ensg`, popularity = gene_popularity, expression = gene_expression)
    gene_ranking = gene_ranking[with(gene_ranking, order(-popularity, expression)), ]
    gene_ranking_nonZero = subset(gene_ranking, popularity>=10)
    
    ## STEP 2:Load or create gene sets ==
    message("[*] STEP 2:Load or create gene sets")
    
    simulation_parameters = expand.grid(b, p, g, fc)
    
    for(i in 1:nrow(simulation_parameters)){
      
      alt_data = data
      
      parameter_set = simulation_parameters[i,]
      
      attributes(parameter_set) <- NULL
      
      beta = parameter_set[[1]]
      P = parameter_set[[2]]
      gamma = parameter_set[[3]]
      FC = parameter_set[[4]]
      
      
      
      OUTDIR_simulation <- paste0(OUTDIR, "/beta",beta,"_gamma",gamma,"_p",P,"_fc", FC,'_n',n)
      if(!dir.exists(OUTDIR_simulation)) dir.create(OUTDIR_simulation, recursive=T)
      
      if(!file.exists(paste0(OUTDIR_simulation,"/genes.Rdata"))) {
        generate_DEG_popularity_UD(parameter_set, OUTDIR_simulation, ranking = gene_ranking_nonZero)
        
        
        load(paste0(OUTDIR_simulation,'/genes.Rdata'))
        no_fc_end = round(n/2)+1
        fc_start = round(n/2)+2
        alt_data[(alt_data$`map$gene_id_ensg`%in%DE_UP),fc_start:n+1] = alt_data[(alt_data$`map$gene_id_ensg`%in%DE_UP),fc_start:n+1]*FC
        alt_data[(alt_data$`map$gene_id_ensg`%in%DE_DOWN),2:no_fc_end] = alt_data[(alt_data$`map$gene_id_ensg`%in%DE_DOWN),2:no_fc_end]*FC
        colnames(alt_data) = c('ensembl_gene_id', paste0('normal_',1:round(n/2)), paste0('FC_',(round(n/2)+1):n))
        saveRDS(alt_data, paste0(OUTDIR_simulation,'/TPM_proteincoding.rds'))
        
        metadata = data.frame(Sample = colnames(alt_data)[2:ncol(alt_data)], metadata_features = c(rep('normal', round(n/2)), rep('FC', round(n/2))))
        write.table(metadata,file = paste0(OUTDIR_simulation,'/metadata.txt'), quote = FALSE, row.names = F, sep = '\t')
        rm(alt_data)
        
        
      }
    }
  }
}



## DATA GENERATION #######


#STEP1_genero_counts==================

setwd('/hpcnfs/data/cgb_epi/scGSECA/Datasets/GSE93593')

real.raw = read.csv('GSE93593/raw_counts.csv.gz', header = T, row.names = 1)
real.tpm = readRDS('GSE93593/TPM_proteincoding.rds')

data = real.raw
norm_data = real.tpm

data = data[rownames(norm_data),]
rownames(data) <- norm_data$ensembl_gene_id
data = as.matrix(data)

rownames(norm_data) <- norm_data$ensembl_gene_id
norm_data <- norm_data[, ! names(norm_data) == 'ensembl_gene_id' ]
norm_data = as.matrix(norm_data)

#seleziono solo cellule di un dato tempo D26 ===
data_D26 = data[, grep('D26', colnames(data))]
norm_data_D26 = norm_data[, grep('D26', colnames(norm_data))]

data_D26 = data[rowSums(data_D26)!=0,] #provo a tenere tutti i geni e filtro gli zeri dopo aver preso il subset di cellule D26
norm_data_D26 = norm_data[rowSums(norm_data_D26)!=0,]

data_D26_scdes = data_D26
colnames(data_D26_scdes) <- rep('cellula', ncol(data_D26_scdes))

unique_cell_type <- names(table(colnames(data_D26_scdes)))


RNGkind() #"Mersenne-Twister" "Inversion"        "Rejection"
RNGkind("L'Ecuyer-CMRG")

n_cell_new = 10000

# fit model and simulate data
set.seed(1)
copula_result <- fit_model_scDesign2(as.matrix(data_D26_scdes),
                                     "cellula",
                                     sim_method = 'copula',
                                     ncores = 2)

saveRDS(copula_result, '/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/DATA/scDesign2_copula_result_noAlterations_300_nozeroes.rds')
copula_result = readRDS('/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/DATA/scDesign2_copula_result_noAlterations_300_nozeroes.rds')

sim_count_copula <- simulate_count_scDesign2(copula_result,
                                             n_cell_new,
                                             sim_method = 'copula')


rownames(sim_count_copula) = rownames(data_D26)
saveRDS(sim_count_copula, file = '/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/DATA/scDesign2_counts_result_noAlterations_10k_nozeroes.rds')




#STEP2_normalizzoToTPMs ===============
setwd('/hpcnfs/data/cgb_epi/scGSECA')
source('/hpcnfs/data/cgb_epi/scGSECA/Scripts/R/scPreprocessing_config.R')
simulated_tpm = fromCountsToTPMs(sim_count_copula,'annotation/reference_hg19_GRCh37_proteincoding_lengths.rds', gene_encoding = 'ENSEMBL')


setwd('/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/')
saveRDS(simulated_tpm, './DATA/tpm_scDesign2_noAlterations_10k_nozeroes.rds')


#randomGSs for noALT =================
setwd("/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/SIMULAZIONI_NUOVE")

t300 = readRDS('noAlt300/TPM_proteincoding.rds')

genes = rownames(t300)

set.seed(51294)
for(i in 1:5){
  pl = vector(mode = 'list', length = 500)
  names(pl) = paste0('GS', 1:500)
  pl = lapply(pl, function(x){x = sample(genes, size = 25, replace = T)})
  
  saveRDS(pl, paste0('/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/SIMULAZIONI_NUOVE/random_GSs_', i, '.rds'))
  }

set.seed(51294)
for(i in 6:10){
  pl = vector(mode = 'list', length = 500)
  names(pl) = paste0('GS', 1:500)
  pl = lapply(pl, function(x){x = sample(genes, size = 100, replace = T)})
  
  saveRDS(pl, paste0('/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/SIMULAZIONI_NUOVE/random_GSs_', i, '.rds'))
  }


#STEP3_add_alterations ==========

setwd('/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/SIM_UD_all_positive')
simulated_tpm = '/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/DATA/tpm_scDesign2_noAlterations_10k_nozeroes.rds'

OUTDIR = "/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/SIM_UD_all_positive"

betas = c(0.05, 0.25)
ps = c(25, 100)
gammas = c(0.25, 0.5)
fcs = c(1.5, 2, 2.5, 3)
ns = c(300, 1000, 5000)


generateSimulationData_UD( NORM_DATA_FILENAME = simulated_tpm, 
                           OUTDIR = OUTDIR, 
                           NCELLS = ns, 
                           b = betas,
                           p = ps,
                           g = gammas, 
                           fc = fcs)





#Simulations with additional dropouts events ==========

setwd('/hpcnfs/data/cgb_epi/scGSECA')
source('/hpcnfs/data/cgb_epi/scGSECA/Scripts/R/scPreprocessing_config.R') 

generateSimulationData_UD_drop = function(RAW_DATA, 
                                     PROB,
                                     SEED,
                                     OUTDIR, 
                                     NCELLS, 
                                     b,     
                                     p,    
                                     g,    
                                     fc){
  
  
  for (n in NCELLS){ #iteration over the number of simulated cells 
    
    message("[*] Read counts")
    
    #counts <- readRDS(file = RAW_DATA_FILENAME)
    counts = RAW_DATA[,1:n]
    
    
    for (prob in PROB){
       
      message(paste0("[*] PROB: ", prob))
      
      #10 realizations
      for (seed in SEED){
        
        message(paste0("[*] SEED: ", seed))
        
        set.seed(seed = seed)
        
        message("[*] Add zeroes")
        
        drop = apply(counts, c(1,2) , function(ev) {
          if (ev !=0 ) { ev = rbinom(1, 1, prob = prob)* ev } else ev})
        
        
        data = fromCountsToTPMs(drop,'annotation/reference_hg19_GRCh37_proteincoding_lengths.rds', gene_encoding = 'ENSEMBL')
        gene_popularity = rowSums(data[,2:ncol(data)]>0)
        gene_expression = rowMeans(data[,2:ncol(data)])
        
        gene_ranking = data.frame(gene = data$`map$gene_id_ensg`, popularity = gene_popularity, expression = gene_expression)
        gene_ranking = gene_ranking[with(gene_ranking, order(-popularity, expression)), ]
        gene_ranking_nonZero = subset(gene_ranking, popularity>=10)
        
        ## STEP 2:Load or create gene sets ==
        message("[*] Create gene sets")
        
        simulation_parameters = expand.grid(b, p, g, fc)
        
        for(i in 1:nrow(simulation_parameters)){
          
          alt_data = data
          
          parameter_set = simulation_parameters[i,]
          
          attributes(parameter_set) <- NULL
          
          beta = parameter_set[[1]]
          P = parameter_set[[2]]
          gamma = parameter_set[[3]]
          FC = parameter_set[[4]]
          
          
          
          OUTDIR_simulation <- paste0(OUTDIR, "/beta",beta,"_gamma",gamma,"_p",P,"_fc", FC,'_n',n, "_P",P,"_PROB", prob,'_seed', seed)
          if(!dir.exists(OUTDIR_simulation)) dir.create(OUTDIR_simulation, recursive=T)
          
          if(!file.exists(paste0(OUTDIR_simulation,"/genes.Rdata"))) {
            generate_DEG_popularity_UD(parameter_set, OUTDIR_simulation, ranking = gene_ranking_nonZero)
            
            
            load(paste0(OUTDIR_simulation,'/genes.Rdata'))
            no_fc_end = round(n/2)+1
            fc_start = round(n/2)+2
            alt_data[(alt_data$`map$gene_id_ensg`%in%DE_UP),fc_start:n+1] = alt_data[(alt_data$`map$gene_id_ensg`%in%DE_UP),fc_start:n+1]*FC
            alt_data[(alt_data$`map$gene_id_ensg`%in%DE_DOWN),2:no_fc_end] = alt_data[(alt_data$`map$gene_id_ensg`%in%DE_DOWN),2:no_fc_end]*FC
            colnames(alt_data) = c('ensembl_gene_id', paste0('normal_',1:round(n/2)), paste0('FC_',(round(n/2)+1):n))
            saveRDS(alt_data, paste0(OUTDIR_simulation,'/TPM_proteincoding.rds'))
            
            metadata = data.frame(Sample = colnames(alt_data)[2:ncol(alt_data)], metadata_features = c(rep('normal', round(n/2)), rep('FC', round(n/2))))
            write.table(metadata,file = paste0(OUTDIR_simulation,'/metadata.txt'), quote = FALSE, row.names = F, sep = '\t')
            rm(alt_data)
            
            
          }
        }
      }
    }
}}
    
 
sim_count_copula = readRDS(file = '/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/DATA/scDesign2_counts_result_noAlterations_10k_nozeroes.rds')
   
generateSimulationData_UD_drop(RAW_DATA = sim_count_copula, 
                               PROB = c(0.2, 0.5), #c(0.80, 0.70, 0.95, 0.90),
                               SEED = c(1:10),
                               OUTDIR = '/scratchnet/cgb_epi/scGSECA/Results/GSE93593/simulations_debug/D24/SIM_UD_all_positive/DROPOUTS',
                               NCELLS = 1000, 
                               b = c(0.05, 0.25), 
                               p = 100,
                               g = c(0.25, 0.5),
                               fc = c(1.5, 2, 2.5, 3))   
    



