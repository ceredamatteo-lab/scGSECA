#create collections of genesets 
library(msigdbr)
h = msigdbr(species = "Homo sapiens", category = 'C5', subcategory = 'BP')
library(GO.db)
getAllBPChildren <- function(goids){
  ans <- unique(unlist(mget(goids, GOBPCHILDREN), use.names=FALSE))
  ans <- ans[!is.na(ans)]
}
goterms <- Term(GOTERM)
# level1_ids <- "GO:0022008" # neurogenesis
level1_ids <- "GO:0032502" # developmental process
max_depth <- 7
all = list(goterms[level1_ids])
for(lev in 2:max_depth){
  assign(paste0("level",lev,"_ids"), getAllBPChildren(get(paste0("level",lev-1,"_ids"))))
  
  tmp = get(paste0("level",lev,"_ids"))
  tmp_terms=goterms[tmp] # %%%
  tmp_ids = names(tmp_terms) # %%%
  all[[lev]] = goterms[intersect(tmp_ids, h$gs_exact_source)]
}
all_ids = unique(unlist(lapply(all,names)))
h2 = subset(h,gs_exact_source %in% unique(all_ids))

h = h2

m_t2g <- h %>%  dplyr::select(gs_name, gene_symbol)
m_t2g = split(m_t2g$gene_symbol, m_t2g$gs_name)
# saveRDS(m_t2g, '/Volumes/Dexter/REALDATA_analysis/go_neurogenesis.rds')
saveRDS(m_t2g, '/hpcnfs/data/cgb_epi/scGSECA/gene_sets/go_developmental_process.rds')

# go bp ---
go_bp <- msigdbr(species = "Homo sapiens", category = 'C5', subcategory = 'GO:BP')
go_bp <- lapply(split(go_bp, go_bp$gs_name),"[[","gene_symbol")
saveRDS(go_bp, '/hpcnfs/data/cgb_epi/scGSECA/gene_sets/msigdb_go_bp.rds')

# wikipathways ---
wp <- msigdbr(species = "Homo sapiens", category = 'C2', subcategory = 'CP:WIKIPATHWAYS')
wp <- lapply(split(wp, wp$gs_name),"[[","gene_symbol")
saveRDS(wp, '/hpcnfs/data/cgb_epi/scGSECA/gene_sets/msigdb_wp.rds')

# reactome ---
reactome <- msigdbr(species = "Homo sapiens", category = 'C2', subcategory = 'CP:REACTOME')
reactome <- lapply(split(reactome, reactome$gs_name),"[[","gene_symbol")
saveRDS(reactome, '/hpcnfs/data/cgb_epi/scGSECA/gene_sets/msigdb_reactome.rds')
