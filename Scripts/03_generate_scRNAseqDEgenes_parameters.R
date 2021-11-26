# Generate Simulated RNA-seq data 
# Power 
#
# 0. Resources ====


source("/Volumes/Dexter/GSECA_develop/Scripts/Paper/02_simulations/config.simulated_counts.R")
#source("/scratchnet/cgb/SC/Scripts/config.simulated_counts.R") peralta 

set.seed(51294)
# 1. generate GENE SETS ====

## Gene set sizes = 100

generateGS <- function(totg
                       , beta # Proportion of Gene Sets in the data with truly DEG
                       , gamma # Percentage of DEG in gene sets
                       , P  # Gene set sizes
                       , odir
                       , N_GS = 100
) {
  
  # Get max combination
  message("[*] Get max combination")
  
  max_n_DE_genes = floor( (beta * N_GS ) * ( gamma * P) )  # max % DEGS * max % DEG in GS
  
  DE   = sample(totg, max_n_DE_genes, replace = F)
  CNTR = setdiff(totg, DE)
  
  print(intersect(DE, CNTR))
  
  originalDE = DE
  
  save(DE, CNTR, file=paste0(odir,"/genes.beta_",beta,"_gamma_",gamma,"_p_",P,".",format(Sys.time(), "%Y%m%d"),".Rdata"))
  
  pl = vector("list", N_GS)
  
  n_DE_GS      = floor( N_GS * beta )
  n_DE_genes   = floor( P * gamma )
  n_cnrt_genes = P - n_DE_genes
  
  cat("# DE GeneSets =\t", n_DE_GS, "\n# DE genes =\t", n_DE_genes, "\n# CNTR genes =\t", n_cnrt_genes, "\n")
  
  for(i in 1:n_DE_GS ){
    
    pl[[i]] = c(  sample(DE,   n_DE_genes, replace = F )
                  , sample(CNTR, n_cnrt_genes,  replace = F ) )
    
    
    DE = setdiff( DE, pl[[i]][ 1:n_DE_genes ] )
    # print(intersect(pl[[i]][1:n_DE_genes], DE))
  }  
  
  for(i in (n_DE_GS+1):N_GS ){
    
    pl[[i]] = sample(CNTR, P,  replace = F ) 
    
  }  
  
  check = check_this_shit(pl, n_DE_GS, n_DE_genes, P)
  saveRDS(pl, file = paste0(odir,"/pl.sim_",P,".rds"))
}


# 3. generate COUNTS FC ====

generateCounts = function(y
                          , beta # Proportion of Gene Sets in the data with truly DEG
                          , gamma # Percentage of DEG in gene sets
                          , P  # Gene set sizes 
                          , mean_FC # Fold change in gene counts between 2 phenotypes
                          , sd_FC = 0.1
                          #, D = 1# Dispersion in gene counts between 2 phenotypes
                          #, N  # Total number of samples
                          , N_GS = 100
                          , idir = "~/"
                          , proportion = 1
){
  
  
  gene = y[,1]
  y[,1] <- NULL
  
  N = ncol(y)
  
  pl = readRDS(paste0(idir,"/pl.sim_",P,".rds"))
  
  
  n_cases      = floor( N/( 1+proportion ) ) 
  n_controls   = n_cases * proportion
  n_DE_GS      = floor( N_GS * beta )
  n_DE_genes   = floor( P * gamma )
  
  DE_genes = unlist(lapply( pl[1:n_DE_GS], function(x) x[1:n_DE_genes] ))
  
  # Invariant genes
  #id = which(  !rownames(y)%in%DE_genes )
  # m_REST = simulateCounts(  M    = y[ id, ] 
  #                           , disp = y$tagwise.dispersion[ id ] 
  #                           , N   = N)
  
  # DE genes
  
  half_DE_genes       = floor( n_DE_genes / 2 )
  DE_genes_fisrt_half  = unlist(lapply( pl[1:n_DE_GS], function(x) x[1:half_DE_genes] ))
  DE_genes_second_half = setdiff(DE_genes, DE_genes_fisrt_half)
  
  id_first_half  = which(  rownames(y)%in%DE_genes_fisrt_half )
  id_second_half = which(  rownames(y)%in%DE_genes_second_half )
  
  
  y_new = y
  
  
  set.seed(51294)
  fc_mask_first = matrix(rnorm(n = length(id_first_half)*n_cases, mean = mean_FC, sd = sd_FC), length(id_first_half), n_cases) 
  y_new[id_first_half, 1:n_cases] <- y_new[id_first_half, 1:n_cases] * fc_mask_first
  
  set.seed(51294)
  fc_mask_second = matrix(rnorm(n = length(id_second_half)*n_controls, mean = mean_FC, sd = sd_FC), length(id_second_half), n_controls) 
  y_new[id_first_half, (n_cases+1):ncol(y_new)] <- y_new[id_first_half, 1:n_cases] * fc_mask_second

  rownames(y_new) = gene
  
  y_new=cbind.data.frame(gene, y_new) 
  colnames(y_new)[1] = 'ensembl_gene_id'
  
  saveRDS(y_new, file = paste0(idir,"/M_beta_",beta,"_gamma_",gamma,"_p_",P,"_FC_",mean_FC,"_N_",N,".rds"))     
  
  
}


gbm=readRDS('/scratchnet/cgb/SC/Data/simple_counts/scDesign2_tpm_pc_monotype_gbm_4000simulatedCells.rds')

##matrix = readMATRIX
##idir = cartella matrici simulate
##odir = cartella matrici simulate

totg <- rownames(matrix) #da togliere 
generateGS(totg, beta = 0.25, gamma = 0.5, P=25,  odir="/scratchnet/cgb/SC/Data/simple_counts/simulated_gbm") 
generateGS(totg, beta = 0.25, gamma = 0.5, P=100,  odir="/scratchnet/cgb/SC/Data/simple_counts/simulated_gbm") 


for(p in c(25, 100)){
  for(b in c(0.05, 0.25) ){
    for(g in c(0.25, 0.5)){ 
      for(fc in c(1.5, 2, 2.5, 3)){
        for(n in c(300,1000,3000)){
          cat("GS size = ", p,"beta = ", b,"\tgamma = ", g,"\tFC = ", fc,"\tN samples = ", n ,"\n")
          y = matrix[,1:(n+1)]
          generateCounts(y, beta = b, gamma = g, P=p, mean_FC=fc, idir="/scratchnet/cgb/SC/Data/simple_counts/simulated_gbm/" )
        }
      }
    }
  }
}



prostate = readRDS('/scratchnet/cgb/SC/Data/simple_counts/')
for(p in c(25, 100)){
  for(b in c(0.05, 0.25) ){
    for(g in c(0.25, 0.5)){ 
      for(fc in c(1.5, 2, 2.5, 3)){
        for(n in c(300,1000,3000)){
          cat("GS size = ", p,"beta = ", b,"\tgamma = ", g,"\tFC = ", fc,"\tN samples = ", n ,"\n")
          y = prostate[,1:(n+1)]
          generateCounts(y, beta = b, gamma = g, P=p, mean_FC=fc, idir="/scratchnet/cgb/SC/Data/simple_counts/simulated_prostate/" )
        }
      }
    }
  }
}
