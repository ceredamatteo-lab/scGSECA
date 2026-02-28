# ============================================================================
# Create Gene Set Collections from MSigDB
#
# Description:
#   Downloads curated gene set collections from MSigDB via the msigdbr
#   package and saves each as a named list (term -> gene symbols) in RDS
#   format. Collections included:
#     - GO Biological Process (C5:GO:BP)
#     - WikiPathways (C2:CP:WIKIPATHWAYS)
#     - Reactome (C2:CP:REACTOME)
#     - KEGG (C2:CP:KEGG)
#     - Hallmark (H)
# ============================================================================

library(msigdbr)

# --- Configuration ----------------------------------------------------------

output_dir <- "gene_sets"

# --- Helper: fetch and format a collection ----------------------------------

fetch_msigdb_collection <- function(category, subcategory = NULL) {
  collection <- msigdbr(species = "Homo sapiens",
                        category = category,
                        subcategory = subcategory)
  lapply(split(collection, collection$gs_name), "[[", "gene_symbol")
}

# --- GO Biological Process --------------------------------------------------

go_bp <- fetch_msigdb_collection("C5", "GO:BP")
saveRDS(go_bp, file.path(output_dir, "msigdb_go_bp.rds"))

# --- WikiPathways -----------------------------------------------------------

wp <- fetch_msigdb_collection("C2", "CP:WIKIPATHWAYS")
saveRDS(wp, file.path(output_dir, "msigdb_wp.rds"))

# --- Reactome ---------------------------------------------------------------

reactome <- fetch_msigdb_collection("C2", "CP:REACTOME")
saveRDS(reactome, file.path(output_dir, "msigdb_reactome.rds"))

# --- KEGG -------------------------------------------------------------------

kegg <- fetch_msigdb_collection("C2", "CP:KEGG")
saveRDS(kegg, file.path(output_dir, "msigdb_kegg.rds"))

# --- Hallmark ---------------------------------------------------------------

hallmark <- fetch_msigdb_collection("H")
saveRDS(hallmark, file.path(output_dir, "msigdb_hallmark.rds"))
