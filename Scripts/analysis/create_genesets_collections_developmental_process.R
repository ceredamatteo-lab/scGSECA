# ============================================================================
# Create Gene Set Collection: GO Developmental Process Hierarchy
#
# Description:
#   Builds a gene set collection by traversing the Gene Ontology Biological
#   Process (BP) hierarchy starting from "developmental process"
#   (GO:0032502). Collects all descendant GO terms up to a specified depth
#   and intersects them with MSigDB annotations to produce a named list of
#   gene sets (term -> gene symbols). Output is saved as an RDS file.
# ============================================================================

library(msigdbr)
library(GO.db)
library(dplyr)

# --- Configuration ----------------------------------------------------------

root_go_id <- "GO:0032502"
max_depth <- 7
output_path <- "gene_sets/go_developmental_process.rds"

# --- Helper function --------------------------------------------------------

getAllBPChildren <- function(goids) {
  children <- unique(unlist(mget(goids, GOBPCHILDREN), use.names = FALSE))
  children <- children[!is.na(children)]
  return(children)
}

# --- Retrieve MSigDB GO:BP terms --------------------------------------------

msigdb_bp <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "BP")
goterms <- Term(GOTERM)

# --- Traverse GO hierarchy --------------------------------------------------

collected <- list(goterms[root_go_id])

for (lev in 2:max_depth) {
  parent_ids <- if (lev == 2) root_go_id else child_ids
  child_ids <- getAllBPChildren(parent_ids)

  child_terms <- goterms[child_ids]
  child_in_msigdb <- intersect(names(child_terms), msigdb_bp$gs_exact_source)
  collected[[lev]] <- goterms[child_in_msigdb]
}

all_go_ids <- unique(unlist(lapply(collected, names)))

# --- Build term-to-gene mapping ---------------------------------------------

msigdb_filtered <- subset(msigdb_bp, gs_exact_source %in% all_go_ids)

term_to_genes <- msigdb_filtered %>%
  dplyr::select(gs_name, gene_symbol)
term_to_genes <- split(term_to_genes$gene_symbol, term_to_genes$gs_name)

# --- Save output ------------------------------------------------------------

saveRDS(term_to_genes, output_path)
