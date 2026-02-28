# ============================================================================
# Create Gene Set Collections: Developmental Process + MSigDB Pathways
#
# Description:
#   Builds multiple gene set collections for enrichment analysis:
#   1. GO Developmental Process hierarchy (GO:0032502, traversed to depth 7)
#   2. GO Biological Process (full, from MSigDB)
#   3. WikiPathways (from MSigDB)
#   4. Reactome pathways (from MSigDB)
#   Each collection is saved as a named list (term -> gene symbols) in RDS.
# ============================================================================

library(msigdbr)
library(GO.db)
library(dplyr)

# --- Configuration ----------------------------------------------------------

root_go_id <- "GO:0032502"
max_depth <- 7
output_dir <- "gene_sets"

# --- Helper function --------------------------------------------------------

getAllBPChildren <- function(goids) {
  children <- unique(unlist(mget(goids, GOBPCHILDREN), use.names = FALSE))
  children <- children[!is.na(children)]
  return(children)
}

# --- 1. GO Developmental Process hierarchy ----------------------------------

msigdb_bp <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP")
goterms <- Term(GOTERM)

collected <- list(goterms[root_go_id])

for (lev in 2:max_depth) {
  parent_ids <- if (lev == 2) root_go_id else child_ids
  child_ids <- getAllBPChildren(parent_ids)

  child_terms <- goterms[child_ids]
  child_in_msigdb <- intersect(names(child_terms), msigdb_bp$gs_exact_source)
  collected[[lev]] <- goterms[child_in_msigdb]
}

all_go_ids <- unique(unlist(lapply(collected, names)))
msigdb_filtered <- subset(msigdb_bp, gs_exact_source %in% all_go_ids)

term_to_genes <- msigdb_filtered %>%
  dplyr::select(gs_name, gene_symbol)
term_to_genes <- split(term_to_genes$gene_symbol, term_to_genes$gs_name)

saveRDS(term_to_genes, file.path(output_dir, "go_developmental_process.rds"))

# --- 2. GO Biological Process (full) ---------------------------------------

go_bp <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP")
go_bp <- lapply(split(go_bp, go_bp$gs_name), "[[", "gene_symbol")

saveRDS(go_bp, file.path(output_dir, "msigdb_go_bp.rds"))

# --- 3. WikiPathways --------------------------------------------------------

wp <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:WIKIPATHWAYS")
wp <- lapply(split(wp, wp$gs_name), "[[", "gene_symbol")

saveRDS(wp, file.path(output_dir, "msigdb_wp.rds"))

# --- 4. Reactome ------------------------------------------------------------

reactome <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME")
reactome <- lapply(split(reactome, reactome$gs_name), "[[", "gene_symbol")

saveRDS(reactome, file.path(output_dir, "msigdb_reactome.rds"))
