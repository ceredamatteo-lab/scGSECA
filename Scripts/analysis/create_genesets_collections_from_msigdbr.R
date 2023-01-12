# create collections of genesets 
library(msigdbr)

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

# kegg ---
kegg <- msigdbr(species = "Homo sapiens", category = 'C2', subcategory = 'CP:KEGG')
kegg <- lapply(split(kegg, kegg$gs_name),"[[","gene_symbol")
saveRDS(kegg, '/hpcnfs/data/cgb_epi/scGSECA/gene_sets/msigdb_kegg.rds')

# hallmark ---
hallmark <- msigdbr(species = "Homo sapiens", category = 'H')
hallmark <- lapply(split(hallmark, hallmark$gs_name),"[[","gene_symbol")
saveRDS(hallmark, '/hpcnfs/data/cgb_epi/scGSECA/gene_sets/msigdb_hallmark.rds')
