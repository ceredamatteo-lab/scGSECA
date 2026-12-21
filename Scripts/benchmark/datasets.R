# Benchmark: load the two real full-length (Smart-seq2) datasets from GEO files.
#
#   pancreas  GSE81547 (Enge et al. 2017): alpha cells, donors from sample titles
#   gbm       GSE84465 (Darmanis et al. 2017): most frequent annotated cell type, donors = patient id
#   lawlor    GSE86469 (Lawlor et al. 2017, C1/SMARTer): beta cells, donors = islet UNOS id;
#             RSEM expected counts rounded; Ensembl IDs mapped to gene names (duplicates summed)
#
# data_dir must contain, as downloaded from GEO:
#   gse81547/series_matrix.txt.gz and gse81547/raw/GSM*.csv.gz (from GSE81547_RAW.tar)
#   gse84465/series_matrix.txt.gz and gse84465/GBM_All_data.csv.gz
#   gse86469/GSE86469_series_matrix.txt.gz and
#   gse86469/GSE86469_GEO.islet.single.cell.processed.data.RSEM.raw.expected.counts.csv.gz
# Gene lengths: column `length` (exonic) of the repository's hg19 protein-coding table.
# The parsed matrix is cached as <data_dir>/<name>.rds.

LENGTH_TABLE <- "annotation/reference_hg19_GRCh37_proteincoding_lengths.rds"

read_series_matrix <- function(path) {
  lines <- readLines(gzfile(path))
  lines <- lines[startsWith(lines, "!Sample_")]
  fields <- lapply(strsplit(lines, "\t"), function(x) gsub('^"|"$', "", x))
  out <- list()
  for (f in fields) {
    key <- f[1]; v <- f[-1]
    if (key == "!Sample_characteristics_ch1" && all(grepl(": ", v))) key <- sub(": .*", "", v[1])
    if (is.null(out[[key]])) out[[key]] <- sub("^[^:]*: ", "", v)
    else if (key %in% c("!Sample_title", "!Sample_geo_accession")) out[[key]] <- v
  }
  as.data.frame(out, check.names = FALSE, stringsAsFactors = FALSE)
}

need_columns <- function(meta, cols, what) {
  miss <- setdiff(cols, names(meta))
  if (length(miss))
    stop("load_dataset: ", what, " lacks ", paste(miss, collapse = ", "),
         "; columns present: ", paste(names(meta), collapse = ", "))
}

parse_pancreas <- function(data_dir, all_types = FALSE) {
  meta <- read_series_matrix(file.path(data_dir, "gse81547", "series_matrix.txt.gz"))
  need_columns(meta, c("!Sample_title", "!Sample_geo_accession", "inferred_cell_type"), "GSE81547 metadata")
  keep <- if (all_types) rep(TRUE, nrow(meta)) else meta$inferred_cell_type == "alpha"
  files <- list.files(file.path(data_dir, "gse81547", "raw"), pattern = "\\.csv\\.gz$", full.names = TRUE)
  gsm <- sub("_.*", "", basename(files))
  files <- files[match(meta$`!Sample_geo_accession`[keep], gsm)]
  if (anyNA(files)) stop("load_dataset: missing per-cell files for ", sum(is.na(files)), " cells")
  cols <- lapply(files, function(f) utils::read.delim(gzfile(f), header = FALSE, row.names = 1)[, 1])
  genes <- rownames(utils::read.delim(gzfile(files[1]), header = FALSE, row.names = 1))
  counts <- do.call(cbind, cols); dimnames(counts) <- list(genes, meta$`!Sample_geo_accession`[keep])
  donor <- setNames(sub("_cell[0-9]+$", "", meta$`!Sample_title`[keep]), colnames(counts))
  list(counts = counts, donor = donor, type = setNames(meta$inferred_cell_type[keep], colnames(counts)))
}

parse_gbm <- function(data_dir, all_types = FALSE) {
  meta <- read_series_matrix(file.path(data_dir, "gse84465", "series_matrix.txt.gz"))
  need_columns(meta, c("plate id", "well", "patient id", "cell type"), "GSE84465 metadata")
  counts <- as.matrix(utils::read.table(gzfile(file.path(data_dir, "gse84465", "GBM_All_data.csv.gz")),
                                        header = TRUE, check.names = FALSE))
  cell <- paste(meta$`plate id`, meta$well, sep = ".")
  type <- names(sort(table(meta$`cell type`), decreasing = TRUE))[1]
  if (!all_types) message("load_dataset: gbm uses the most frequent cell type, ", type)
  keep <- (all_types | meta$`cell type` == type) & cell %in% colnames(counts)
  counts <- counts[, cell[keep]]
  list(counts = counts, donor = setNames(meta$`patient id`[keep], cell[keep]),
       type = setNames(meta$`cell type`[keep], cell[keep]))
}

parse_lawlor <- function(data_dir, all_types = FALSE) {
  meta <- read_series_matrix(file.path(data_dir, "gse86469", "GSE86469_series_matrix.txt.gz"))
  need_columns(meta, c("!Sample_title", "cell type", "islet unos id"), "GSE86469 metadata")
  x <- utils::read.csv(gzfile(file.path(data_dir, "gse86469",
         "GSE86469_GEO.islet.single.cell.processed.data.RSEM.raw.expected.counts.csv.gz")),
         row.names = 1, check.names = FALSE)
  keep <- (all_types | meta$`cell type` == "Beta") & meta$`!Sample_title` %in% colnames(x)
  cells <- meta$`!Sample_title`[keep]
  map <- readRDS(LENGTH_TABLE)
  sym <- map$gene_name[match(rownames(x), map$gene_id_ensg)]
  ok <- !is.na(sym)
  counts <- rowsum(round(as.matrix(x[ok, cells, drop = FALSE])), sym[ok])
  list(counts = counts, donor = setNames(meta$`islet unos id`[keep], cells),
       type = setNames(meta$`cell type`[keep], cells))
}

load_dataset <- function(name, data_dir = Sys.getenv("SCGSECA_BENCH_DATA", "~/data"), min_cells = 20) {
  cache <- file.path(data_dir, paste0(name, ".rds"))
  if (file.exists(cache)) {
    d <- readRDS(cache)
  } else {
    d <- switch(name, pancreas = parse_pancreas(data_dir), gbm = parse_gbm(data_dir),
                lawlor = parse_lawlor(data_dir),
                stop("load_dataset: unknown dataset ", name))
    map <- readRDS(LENGTH_TABLE)
    map <- map[!duplicated(map$gene_name) & !is.na(map$length), ]
    genes <- intersect(rownames(d$counts), map$gene_name)
    d$counts <- d$counts[genes, ]
    storage.mode(d$counts) <- "integer"
    d$lengths <- setNames(map$length[match(genes, map$gene_name)], genes)
    saveRDS(d, cache)
  }
  n <- table(d$donor)
  small <- names(n)[n < min_cells]
  if (length(small)) {
    message("load_dataset: donors with fewer than ", min_cells, " cells left out: ", paste(small, collapse = ", "))
    keep <- !d$donor %in% small
    d$counts <- d$counts[, keep]; d$donor <- d$donor[keep]
  }
  message("load_dataset: ", name, ", ", nrow(d$counts), " genes; cells per donor: ",
          paste(sprintf("%s %d", names(table(d$donor)), table(d$donor)), collapse = ", "))
  d
}

# Per-cell study (spec 2026-12-20): every annotated cell type, as TPM.
# Types with fewer than min_type cells are dropped; names stay aligned with the TPM columns.
keep_types <- function(d, min_type = 30, drop = c("unsure", "unknown", "none")) {
  d$type[tolower(d$type) %in% drop] <- NA                      # labels that are not cell types
  n <- table(d$type)
  keep <- d$type[colnames(d$tpm)] %in% names(n)[n >= min_type]
  cells <- colnames(d$tpm)[keep]
  list(tpm = d$tpm[, cells, drop = FALSE], donor = d$donor[cells], type = d$type[cells])
}

load_dataset_typed <- function(name, data_dir = Sys.getenv("SCGSECA_BENCH_DATA", "~/data"), min_type = 30) {
  cache <- file.path(data_dir, paste0(name, "_typed.rds"))
  if (file.exists(cache)) {
    d <- readRDS(cache)
  } else {
    d <- switch(name, pancreas = parse_pancreas(data_dir, TRUE), gbm = parse_gbm(data_dir, TRUE),
                lawlor = parse_lawlor(data_dir, TRUE), stop("load_dataset_typed: unknown dataset ", name))
    map <- readRDS(LENGTH_TABLE)
    map <- map[!duplicated(map$gene_name) & !is.na(map$length), ]
    genes <- intersect(rownames(d$counts), map$gene_name)
    lengths <- setNames(map$length[match(genes, map$gene_name)], genes)
    d <- list(tpm = to_tpm(d$counts[genes, , drop = FALSE], lengths), donor = d$donor, type = d$type)
    saveRDS(d, cache)
  }
  d <- keep_types(d, min_type)
  message("load_dataset_typed: ", name, ", ", nrow(d$tpm), " genes, ", ncol(d$tpm), " cells; types: ",
          paste(sprintf("%s %d", names(table(d$type)), table(d$type)), collapse = ", "))
  d
}
