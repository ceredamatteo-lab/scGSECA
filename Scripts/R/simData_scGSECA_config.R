# Generate sinthetic data based on a real dataset
# Count data will be generated using SPARSim 

library(SPARSim)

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

generate_DEG = function(ngenes, #number of genes
                        parameter_set,
                        outdir) #parameter set provided by the grid search) 
{ 
  
  
  message("[*] Get max combination")
  
  attributes(parameter_set) <- NULL
  
  N_GS = 1000 #number of gene sets fixed
  beta = parameter_set[[1]]
  P = parameter_set[[2]]
  gamma = parameter_set[[3]]
  fc = parameter_set[[4]]
  
  totg = names(cond_A_param$intensity)
  
  max_n_DE_genes = floor( (beta * N_GS ) * ( gamma * P) )  # max % DEGS * max % DEG in GS
  
  DE   = sample(totg, max_n_DE_genes, replace = F)
  CNTR = setdiff(totg, DE)
  
  print(intersect(DE, CNTR))
  
  originalDE = DE
  
  save(DE, CNTR, file=paste0(outdir,"/genes.Rdata"))
  
  pl = vector("list", N_GS)
  
  n_DE_GS      = floor( N_GS * beta )
  n_DE_genes   = floor( P * gamma )
  n_cnrt_genes = P - n_DE_genes
  
  cat("# DE GeneSets =\t", n_DE_GS, "\n# DE genes =\t", n_DE_genes, "\n# CNTR genes =\t", n_cnrt_genes, "\n")
  
  for(i in 1:n_DE_GS ){
    
    pl[[i]] = c(  sample(DE,   n_DE_genes, replace = F )
                  , sample(CNTR, n_cnrt_genes,  replace = F ) )
    
    
    DE = setdiff( DE, pl[[i]][ 1:n_DE_genes ] )
  }  
  
  for(i in (n_DE_GS+1):N_GS ){
    
    pl[[i]] = sample(CNTR, P,  replace = F ) 
    
  }  
  
  names(pl) <- c(paste0("DEGS", 1:n_DE_GS), paste0("GS", (n_DE_GS+1):N_GS))
  
  
  check = check_DEG(pl, n_DE_GS, n_DE_genes, P)
  saveRDS(pl, file = paste0(outdir,"/pl.rds")) }


#generateDatafromRealDataset generate in the folder 'simulations' a folder for each parameter combination (i.e. "/simulations/beta0.25_gamma0.25_p100_fc4_n300"). Each folder will contain:
#1: a simulated expression matrix (counts), 
#2: a .Rdata file with DE and CNTR genes,
#3: a file with genesets names as DEGS if the geneset is altered and GS if not altered




generateDatafromRealDataset = function(RAW_DATA_FILENAME,
                                       NORM_DATA_FILENAME, 
                                       OUTDIR, 
                                       NCELLS, 
                                       b,     
                                       p,    
                                       g,    
                                       fc){
  
  #Parameters of the simulation 
  
  # NCELLS = c(300,3000, 30000)
  # b      = c(0.5, 0.25)
  # p      = c(25, 100)
  # g      = c(0.25, 0.5)
  # fc     = c(1.5, 2.5, 3.5)
  
  # 1.Estimate parameters ==========
  
  OUTDIR_DATASET <- paste0(OUTDIR,"/simulations")
  if(!dir.exists(OUTDIR_DATASET)) dir.create(OUTDIR_DATASET, recursive=T)
  
  data <- readRDS(file = RAW_DATA_FILENAME)
  rownames(data) <- data$ensembl_gene_id
  data <- data[, ! names(data) == 'ensembl_gene_id' ]
  data= as.matrix(data)
  
  #new version ++++++
  data = read.csv(RAW_DATA_FILENAME, header = T, row.names = 1)
  
  norm_data <- readRDS(file = NORM_DATA_FILENAME)
  
  data = data[rownames(norm_data),]
  rownames(data) <- norm_data$ensembl_gene_id
  data = as.matrix(data)
  
  rownames(norm_data) <- norm_data$ensembl_gene_id
  norm_data <- norm_data[, ! names(norm_data) == 'ensembl_gene_id' ]
  norm_data = as.matrix(norm_data)
  
  #end new version+++
  
  #norm_data = scran_normalization(data)
  norm_data <- readRDS(file = NORM_DATA_FILENAME)
  rownames(norm_data) <- norm_data$ensembl_gene_id
  norm_data <- norm_data[, ! names(norm_data) == 'ensembl_gene_id' ]
  norm_data= as.matrix(norm_data)
  
  for (n in NCELLS){ #iteration over the number of simulated cells 
    
    # Get column index for each experimental condition
    cond_A_column_index <- c(1:ncol(data))
    
    # Create conditions param
    conditions_A <- list(cond_A = cond_A_column_index)
    
    # Create SPARSim simulation parameter through the estimation from an existing count matrix
    SPARSim_sim_param <- SPARSim_estimate_parameter_from_data(raw_data = data, 
                                                              norm_data = norm_data, 
                                                              conditions = conditions_A)
    
    ## STEP 1: Prepare simulation parameters for condition A =========
    message("[*] STEP 1: Prepare simulation parameters for condition A")
    cond_A_param <- SPARSim_create_simulation_parameter(intensity = SPARSim_sim_param[[1]]$intensity, 
                                                        variability = SPARSim_sim_param[[1]]$variability, 
                                                        library_size = sample(SPARSim_sim_param[[1]]$lib_size, size = round(n/2), replace = T), #n/2 cells
                                                        condition_name = "cond_A")
    
    totg = names(cond_A_param$intensity)
    
    ## STEP 2:Load or create gene sets ==========
    message("[*] STEP 2:Load or create gene sets")
    
    simulation_parameters = expand.grid(b, p, g, fc)
    
    for(i in 1:nrow(simulation_parameters)){
      
      parameter_set = simulation_parameters[i,]
      
      attributes(parameter_set) <- NULL
      
      N_GS = 1000 #number of gene sets fixed
      beta = parameter_set[[1]]
      P = parameter_set[[2]]
      gamma = parameter_set[[3]]
      fc = parameter_set[[4]]
      
      
      
      OUTDIR_simulation <- paste0(OUTDIR_DATASET, "/beta",beta,"_gamma",gamma,"_p",P,"_fc", fc,'_n',n)
      if(!dir.exists(OUTDIR_simulation)) dir.create(OUTDIR_simulation, recursive=T)
      
      if(!file.exists(paste0(OUTDIR_simulation,"/genes.Rdata"))) {
        generate_DEG(ngenes, #number of genes
                     parameter_set,
                     outdir = OUTDIR_simulation)}
      
      
      load(paste0(OUTDIR_simulation,"/genes.Rdata"))
      
      ## Prepare fold-change multipliers
      
      fold_change_multiplier <- ifelse(totg%in%DE, yes = fc, no = 1)
      
      
      ## STEP 3: Use SPARSim built-in function to create a simulation parameter with DE genes =========
      message("[*] STEP 3: Use SPARSim built-in function to create a simulation parameter with DE genes")
      
      cond_B_param <- SPARSim_create_DE_genes_parameter(sim_param = cond_A_param,
                                                        fc_multiplier = fold_change_multiplier,
                                                        N_cells = round(n/2), #n/2 cells
                                                        condition_name = "cond_B")
      
      
      
      
      ## STEP 4: Run simulation ========
      message("[*] STEP 4: Run simulation")
      
      # Create the global parameter
      SPARSim_param_with_DE <- list(cond_A = cond_A_param, cond_B = cond_B_param)
      
      # Run SPARSim simulation
      SPARSim_result <- SPARSim_simulation(SPARSim_param_with_DE)
      
      saveRDS(SPARSim_result, paste0(OUTDIR_simulation,"/simulated.data.rds"))
      
      
    }
  }
}


