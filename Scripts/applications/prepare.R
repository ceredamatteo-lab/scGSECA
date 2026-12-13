# Prepare the application datasets for run_scgseca.R: one folder per application with
# tpm.rds (genes x cells, gene symbols) and meta.csv (cell, group, donor).
# Every contrast is within donor, as scGSECA requires.
#
#   Rscript Scripts/applications/prepare.R <data_dir> <out_dir>
#
#   gbm_immune     GSE84465 (Darmanis 2017, Smart-seq2): immune cells, tumour core vs periphery, donor = patient
#   gbm_neoplastic GSE84465: neoplastic cells, core vs periphery, donor = patient (patients with both)
#   embryo         GSE136447 (Xiang 2020, Smart-seq2): lineages within each embryo, donor = embryo (>= 5 cells per lineage)
#   interneuron    GSE93593 (Close 2017, Smart-seq2): DCX+ vs DCX- cells within each day of culture, donor = day
#   pancreas       GSE81547 (Enge 2017, Smart-seq2): alpha vs beta cells within each donor
#   islet          GSE86469 (Lawlor 2017, C1/SMARTer): alpha vs beta cells within each donor
#   segerstolpe    E-MTAB-5061 (Segerstolpe 2016, Smart-seq2): alpha vs beta cells within each donor
#   petropoulos    E-MTAB-3929 (Petropoulos 2016, Smart-seq2): lineages within each embryo (>= 5 cells per lineage)
args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else "~/data"
out_dir <- if (length(args) >= 2) args[2] else "Results/applications/input"
source("Scripts/benchmark/datasets.R")
source("Scripts/benchmark/methods.R")       # to_tpm()

lengths_by_symbol <- function() {
  map <- readRDS(LENGTH_TABLE)
  map <- map[!duplicated(map$gene_name) & !is.na(map$length), ]
  setNames(map$length, map$gene_name)
}
counts_to_tpm <- function(counts) {
  len <- lengths_by_symbol()
  g <- intersect(rownames(counts), names(len))
  to_tpm(counts[g, , drop = FALSE], len[g])
}
keep_both <- function(meta, min_cells = 10) {            # donors with >= min_cells in at least two groups
  tab <- table(meta$donor, meta$group)
  ok <- rownames(tab)[rowSums(tab >= min_cells) >= 2]
  meta[meta$donor %in% ok & meta$group %in% colnames(tab)[colSums(tab[ok, , drop = FALSE] >= min_cells) > 0], ]
}
write_app <- function(name, tpm, meta, min_cells = 10) {
  meta <- keep_both(meta[meta$cell %in% colnames(tpm), ], min_cells)
  tpm <- tpm[rowSums(tpm[, meta$cell] > 0) > 0, meta$cell]
  d <- file.path(out_dir, name); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  saveRDS(tpm, file.path(d, "tpm.rds")); utils::write.csv(meta, file.path(d, "meta.csv"), row.names = FALSE)
  message(sprintf("%s: %d genes, %d cells, %d donors; groups: %s", name, nrow(tpm), ncol(tpm),
                  length(unique(meta$donor)), paste(names(table(meta$group)), table(meta$group), collapse = ", ")))
}

# GBM
m <- read_series_matrix(file.path(data_dir, "gse84465", "series_matrix.txt.gz"))
counts <- as.matrix(utils::read.table(gzfile(file.path(data_dir, "gse84465", "GBM_All_data.csv.gz")), header = TRUE, check.names = FALSE))
cell <- paste(m$`plate id`, m$well, sep = ".")
tpm <- counts_to_tpm(counts)
for (type in c("Immune cell", "Neoplastic")) {
  k <- m$`cell type` == type
  write_app(if (type == "Immune cell") "gbm_immune" else "gbm_neoplastic", tpm,
            data.frame(cell = cell[k], group = ifelse(m$tissue[k] == "Tumor", "core", "periphery"), donor = m$`patient id`[k]))
}

# Embryos
x <- utils::read.delim(gzfile(file.path(data_dir, "gse136447", "GSE136447_555sample_gene_count_matrix.txt.gz")), check.names = FALSE)
sym <- sub(".*\\|", "", x[[1]]); x <- as.matrix(x[-1]); x <- rowsum(x, sym)
meta <- do.call(rbind, lapply(list.files(file.path(data_dir, "gse136447"), "series_matrix", full.names = TRUE), function(f) {
  a <- read_series_matrix(f); data.frame(title = sub("^Embryo_", "", a$`!Sample_title`), type = a$`cell type`)
}))
meta$donor <- sub("[BS][0-9]+$", "", meta$title)          # embryo id, e.g. D10A1
write_app("embryo", counts_to_tpm(x), data.frame(cell = meta$title, group = meta$type, donor = meta$donor),
          min_cells = 5)   # lineages per embryo are small

# Interneurons (TPM as deposited)
t93 <- as.matrix(utils::read.csv(gzfile(file.path(data_dir, "gse93593", "GSE93593_tpm.csv.gz")), row.names = 1, check.names = FALSE))
m <- read_series_matrix(file.path(data_dir, "gse93593", "series_matrix.txt.gz"))
write_app("interneuron", t93, data.frame(cell = m$`!Sample_title`, group = m$`cre line`, donor = m$`days in culture`))

# Pancreas (Enge): alpha vs beta
m <- read_series_matrix(file.path(data_dir, "gse81547", "series_matrix.txt.gz"))
k <- m$inferred_cell_type %in% c("alpha", "beta")
files <- list.files(file.path(data_dir, "gse81547", "raw"), "\\.csv\\.gz$", full.names = TRUE)
files <- files[match(m$`!Sample_geo_accession`[k], sub("_.*", "", basename(files)))]
genes <- rownames(utils::read.delim(gzfile(files[1]), header = FALSE, row.names = 1))
counts <- do.call(cbind, lapply(files, function(f) utils::read.delim(gzfile(f), header = FALSE, row.names = 1)[, 1]))
dimnames(counts) <- list(genes, m$`!Sample_geo_accession`[k])
write_app("pancreas", counts_to_tpm(counts),
          data.frame(cell = colnames(counts), group = m$inferred_cell_type[k], donor = sub("_cell[0-9]+$", "", m$`!Sample_title`[k])))

# Islets (Lawlor): alpha vs beta
m <- read_series_matrix(file.path(data_dir, "gse86469", "GSE86469_series_matrix.txt.gz"))
x <- utils::read.csv(gzfile(file.path(data_dir, "gse86469", "GSE86469_GEO.islet.single.cell.processed.data.RSEM.raw.expected.counts.csv.gz")), row.names = 1, check.names = FALSE)
map <- readRDS(LENGTH_TABLE); sym <- map$gene_name[match(rownames(x), map$gene_id_ensg)]
counts <- rowsum(round(as.matrix(x[!is.na(sym), ])), sym[!is.na(sym)])
k <- m$`cell type` %in% c("Alpha", "Beta")
write_app("islet", counts_to_tpm(counts),
          data.frame(cell = m$`!Sample_title`[k], group = tolower(m$`cell type`[k]), donor = m$`islet unos id`[k]))

# Pancreas (Segerstolpe, E-MTAB-5061, Smart-seq2): alpha vs beta within each donor; cells marked "not OK" left out
sd <- utils::read.delim(file.path(data_dir, "emtab5061", "E-MTAB-5061.sdrf.txt"), check.names = FALSE)
sd <- sd[!duplicated(sd$`Source Name`) & sd$`Characteristics [single cell quality]` != "not OK" &
         sd$`Characteristics [inferred cell type]` %in% c("alpha cell", "beta cell"), ]
f <- file.path(data_dir, "emtab5061", "pancreas_refseq_rpkms_counts_3514sc.txt")
hdr <- strsplit(readLines(f, n = 1), "\t")[[1]][-1]
x <- utils::read.delim(f, header = FALSE, skip = 1, check.names = FALSE)
counts <- as.matrix(x[, 2 + length(hdr) + seq_along(hdr)]); colnames(counts) <- hdr
counts <- rowsum(round(counts), x[[1]])
write_app("segerstolpe", counts_to_tpm(counts),
          data.frame(cell = sd$`Source Name`, group = sub(" cell$", "", sd$`Characteristics [inferred cell type]`),
                     donor = sd$`Characteristics [individual]`))

# Embryos (Petropoulos, E-MTAB-3929, Smart-seq2): lineages within each embryo (>= 5 cells per lineage)
sd <- utils::read.delim(file.path(data_dir, "emtab3929", "E-MTAB-3929.sdrf.txt"), check.names = FALSE)
sd <- sd[!duplicated(sd$`Source Name`) & sd$`Characteristics[inferred lineage]` %in% c("epiblast", "primitive endoderm", "trophectoderm"), ]
x <- utils::read.delim(file.path(data_dir, "emtab3929", "counts.txt"), row.names = 1, check.names = FALSE)
write_app("petropoulos", counts_to_tpm(as.matrix(x)),
          data.frame(cell = sd$`Source Name`, group = gsub(" ", "_", sd$`Characteristics[inferred lineage]`),
                     donor = sd$`Characteristics[individual]`), min_cells = 5)
