# =============================================================================
# scGSECA General Configuration
# =============================================================================
#
# Core library for the scGSECA (single-cell Gene Set Enrichment Class Analysis)
# pipeline. This file defines dependencies, utility functions, statistical
# methods, input preparation, gene class representation, enrichment analysis,
# bootstrapping procedures, visualization, and normalization routines.
#
# Usage:
#   source("Scripts/R/scGSECA_general_config.R")
#
# =============================================================================

# --- Global Options ----------------------------------------------------------

options(stringsAsFactors = FALSE)

# --- Dependencies ------------------------------------------------------------

pkgs <- c(
  "ggrepel", "grid", "gridExtra", "statmod", "R.utils",
  "reshape2", "mixtools", "scales", "gtable", "plyr", "dplyr",
  "parallel", "doParallel", "snowfall", "rlecuyer",
  "RColorBrewer", "metap", "ComplexHeatmap", "circlize",
  "MASS", "Matrix", "stringr"
)

not_installed <- which(!pkgs %in% rownames(installed.packages()))

if (length(not_installed) > 0) {
  for (i in not_installed) install.packages(pkgs[i])
}

not_installed <- which(!pkgs %in% rownames(installed.packages()))

if (length(not_installed) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  for (i in not_installed) BiocManager::install(pkgs[i])
}

for (i in pkgs) {
  suppressWarnings(suppressPackageStartupMessages(library(i, character.only = TRUE)))
}

# =============================================================================
# Utility Functions
# =============================================================================

#' Print the scGSECA ASCII logo
print.logo <- function() {
  cat("██████╗ ███████╗███████╗ ██████╗ █████╗\n")
  cat("██╔════╝ ██╔════╝██╔════╝██╔════╝██╔══██╗\n")
  cat("██║  ███╗███████╗█████╗  ██║     ███████║\n")
  cat("██║   ██║╚════██║██╔══╝  ██║     ██╔══██║\n")
  cat("╚██████╔╝███████║███████╗╚██████╗██║  ██║\n")
  cat("╚═════╝ ╚══════╝╚══════╝ ╚═════╝╚═╝  ╚═╝\n")
}

#' Apply a function over a list with a text progress bar
#'
#' @param X A list or vector to iterate over.
#' @param FUN The function to apply to each element.
#' @param ... Additional arguments passed to FUN.
#' @return A list of results from applying FUN to each element.
lapply_pb <- function(X, FUN, ...) {
  env <- environment()
  pb_total <- length(X)
  counter <- 0
  pb <- txtProgressBar(min = 0, max = pb_total, style = 3)

  wrapper <- function(...) {
    cur_val <- get("counter", envir = env)
    assign("counter", cur_val + 1, envir = env)
    setTxtProgressBar(get("pb", envir = env), cur_val + 1)
    FUN(...)
  }
  res <- lapply(X, wrapper, ...)
  close(pb)
  res
}

#' Apply a bivariate function over two lists with a text progress bar
#'
#' @param FUN The function to apply.
#' @param X First list argument.
#' @param Y Second list argument.
#' @param ... Additional arguments passed to FUN.
#' @return A list of results.
mapply_pb <- function(FUN, X, Y, ...) {
  env <- environment()
  pb_total <- length(X)
  counter <- 0
  pb <- txtProgressBar(min = 0, max = pb_total, style = 3)

  wrapper <- function(...) {
    cur_val <- get("counter", envir = env)
    assign("counter", cur_val + 1, envir = env)
    setTxtProgressBar(get("pb", envir = env), cur_val + 1)
    FUN(...)
  }
  res <- mapply(wrapper, X, Y, ...)
  close(pb)
  res
}

#' Annotate list elements with their names as an 'id' column
#'
#' @param x A named list of data frames.
#' @param y A character vector of names (typically names(x)).
#' @return The list with an 'id' column added to each data frame.
ids_from_list_names <- function(x, y) {
  mapply(function(a, b) {
    a$id <- b
    return(a)
  }, x, y, SIMPLIFY = FALSE)
}

#' Clean and capitalize gene set names
#'
#' Strips the "KEGG_" prefix, replaces underscores with spaces, converts to
#' lowercase, and capitalizes the first letter.
#'
#' @param p A character vector of gene set names.
#' @return Cleaned gene set names.
fix_names <- function(p) {
  p <- as.character(p)
  p <- gsub("KEGG_", "", p, fixed = TRUE)
  p <- gsub("_", " ", p, fixed = TRUE)
  p <- tolower(p)
  R.utils::capitalize(p)
}

#' Read a GMT (Gene Matrix Transposed) file
#'
#' Parses a GMT file into a named list of character vectors, where each element
#' is a gene set (vector of gene IDs) and names are the pathway names.
#'
#' @param path_msigdb_file Path to the GMT file.
#' @return A named list of gene sets.
read.gmt.file <- function(path_msigdb_file) {
  con <- file(path_msigdb_file, open = "r")
  pathway_list <- vector(mode = "list", length = 0)

  while (length(one_line <- readLines(con, n = 1, warn = FALSE)) > 0) {
    fields <- unlist(strsplit(one_line, "\t"))
    gs <- list(fields[3:length(fields)])
    names(gs) <- fields[1]
    pathway_list <- c(pathway_list, gs)
  }
  close(con)
  return(pathway_list)
}

#' Create a timestamped output folder
#'
#' @param s A string label for the analysis.
#' @param odir The parent output directory.
#' @return The path to the newly created analysis folder.
create.output.folder <- function(s, odir) {
  if (!dir.exists(odir)) dir.create(odir)

  job <- paste0("Job", length(grep(".Job", list.dirs(path = odir, recursive = FALSE))) + 1)
  timer <- format(Sys.time(), "%Y-%m-%d.%H_%M_%S")

  analysis <- paste(job, timer, s, sep = ".")
  analysis <- paste0(odir, "/", analysis)
  dir.create(analysis)
  return(analysis)
}

#' Return the date formatted as YYMMDD
today <- function() format(Sys.time(), "%y%m%d")

# =============================================================================
# Statistical Functions
# =============================================================================

#' Compute FDR-adjusted p-values using a specified correction method
#'
#' @param cor Correction method (e.g., "fdr", "bonferroni").
#' @return A function that adjusts a vector of p-values.
get_padj <- function(cor) {
  function(x) {
    p.adjust(x, method = cor)
  }
}

#' Compute summary statistics with confidence intervals
#'
#' @param data A data frame.
#' @param measurevar The name of the column containing the variable to summarize.
#' @param groupvars Grouping variables.
#' @param na.rm Whether to remove NAs.
#' @param conf.interval Confidence level (default 0.95).
#' @param .drop Whether to drop unused factor levels.
#' @return A data frame with N, mean, median, sd, se, and ci.
summarySE <- function(data = NULL, measurevar, groupvars = NULL,
                      na.rm = FALSE, conf.interval = 0.95, .drop = TRUE) {
  length2 <- function(x, na.rm = FALSE) {
    if (na.rm) sum(!is.na(x)) else length(x)
  }

  datac <- ddply(
    data, groupvars, .drop = .drop,
    .fun = function(xx, col) {
      c(
        N      = length2(xx[[col]], na.rm = na.rm),
        mean   = mean(xx[[col]], na.rm = na.rm),
        median = median(xx[[col]], na.rm = na.rm),
        sd     = sd(xx[[col]], na.rm = na.rm)
      )
    },
    measurevar
  )
  datac$se <- datac$sd / sqrt(datac$N)
  ci_mult <- qt(conf.interval / 2 + 0.5, datac$N - 1)
  datac$ci <- datac$se * ci_mult
  return(datac)
}

#' Fisher's exact test (Gonzales implementation)
#'
#' Computes a one-sided or two-sided Fisher's exact test for a 2x2 contingency
#' table using the hypergeometric distribution directly. This avoids calling
#' R's built-in fisher.test(), which can be slow for large counts.
#'
#' @param x A 2x2 integer matrix.
#' @param alternative One of "two.sided", "less", or "greater".
#' @param or The null hypothesis odds ratio (default 1).
#' @return A list with elements 'p.value' and 'estimate' (odds ratio).
fisher.gonzales <- function(x, alternative = "two.sided", or = 1) {
  m <- sum(x[, 1L])
  n <- sum(x[, 2L])
  k <- sum(x[1L, ])
  x <- x[1L, 1L]
  lo <- max(0L, k - n)
  hi <- min(k, m)
  support <- lo:hi
  logdc <- dhyper(support, m, n, k, log = TRUE)

  dnhyper <- function(ncp) {
    d <- logdc + log(ncp) * support
    d <- exp(d - max(d))
    d / sum(d)
  }

  mnhyper <- function(ncp) {
    if (ncp == 0) return(lo)
    if (ncp == Inf) return(hi)
    sum(support * dnhyper(ncp))
  }

  pnhyper <- function(q, ncp = 1, upper.tail = FALSE) {
    if (ncp == 1) {
      if (upper.tail) {
        return(phyper(x - 1, m, n, k, lower.tail = FALSE))
      } else {
        return(phyper(x, m, n, k))
      }
    }
    if (ncp == 0) return(as.numeric(if (upper.tail) q <= lo else q >= lo))
    if (ncp == Inf) return(as.numeric(if (upper.tail) q <= hi else q >= hi))
    sum(dnhyper(ncp)[if (upper.tail) support >= q else support <= q])
  }

  pval <- switch(
    alternative,
    less = pnhyper(x, or),
    greater = pnhyper(x, or, upper.tail = TRUE),
    two.sided = {
      rel_err <- 1 + 10^(-7)
      d <- dnhyper(or)
      sum(d[d <= d[x - lo + 1] * rel_err])
    }
  )

  mle <- function(x) {
    if (x == lo) return(0)
    if (x == hi) return(Inf)
    mu <- mnhyper(1)
    if (mu > x) {
      uniroot(function(t) mnhyper(t) - x, c(0, 1))$root
    } else if (mu < x) {
      1 / uniroot(function(t) mnhyper(1 / t) - x, c(.Machine$double.eps, 1))$root
    } else {
      1
    }
  }

  list(
    p.value  = pval,
    estimate = c("odds ratio" = mle(x))
  )
}

#' Fisher's exact test wrapper for a row of contingency counts
#'
#' Extracts CASE/CNTR counts from a named vector and constructs a 2x2 matrix,
#' then applies the fast Fisher's test.
#'
#' @param u A named numeric vector with elements "CASE.N.class", "CASE.N.rest",
#'   "CNTR.N.class", "CNTR.N.rest".
#' @param TAIL The alternative hypothesis direction (default "two.sided").
#' @return A named vector with 'pv' (p-value) and 'or' (odds ratio).
FISHER <- function(u, TAIL = "two.sided") {
  u <- unlist(u)

  a <- as.numeric(u["CASE.N.class"])
  b <- as.numeric(u["CASE.N.rest"])
  c <- as.numeric(u["CNTR.N.class"])
  d <- as.numeric(u["CNTR.N.rest"])

  if ((b == 0 & c == 0) | (a == 0 & d == 0)) {
    return(c(pv = 0, or = Inf))
  }

  m <- matrix(
    as.numeric(u[c("CASE.N.class", "CASE.N.rest", "CNTR.N.class", "CNTR.N.rest")]),
    ncol = 2, byrow = TRUE
  )
  f <- fisher.gonzales(m, alternative = TAIL)

  c(pv = f$p.value, or = f$estimate)
}

# =============================================================================
# Input Preparation
# =============================================================================

#' Prepare expression data for GSECA analysis
#'
#' Reads a gene expression matrix and sample labels, melts the matrix to long
#' format, and annotates genes with biotype information from a Gencode annotation.
#'
#' @param M Gene expression matrix (genes x cells) with gene IDs in the first column.
#' @param L Named character vector of sample labels ("CASE"/"CNTR").
#' @param gene_symbol Column name for gene identifiers (default "ensembl_gene_id").
#' @param annot Optional annotation data frame; if NULL, loads Gencode v26.
#' @return A long-format data frame with columns: geneID, SampleID, value, gene_type, type.
get_expression_dataset <- function(M = NULL, L = NULL,
                                   gene_symbol = "ensembl_gene_id",
                                   annot = NULL) {
  if (is.null(M) | is.null(L)) {
    stop("Please provide both an expression matrix (M) and sample labels (L).")
  }
  if (length(L) != (ncol(M) - 1)) {
    stop("Number of labels does not equal the number of samples in the matrix.")
  }

  colnames(M)[1] <- "geneID"
  names(L) <- colnames(M)[2:ncol(M)]

  expr <- reshape2::melt(M, id.vars = "geneID")
  colnames(expr) <- c("geneID", "SampleID", "value")
  expr$geneID   <- as.character(expr$geneID)
  expr$SampleID <- as.character(expr$SampleID)
  expr$value    <- as.numeric(expr$value)

  if (is.null(annot)) {
    load("annotation/gencode.v26.annotation.Rdata")
    colnames(genes)[c(6, 8)] <- c("ensembl_gene_id", "symbol")
  } else {
    genes <- annot
  }

  expr$gene_type <- as.character(
    genes[match(expr[, "geneID"], genes[, gene_symbol]), "gene_type"]
  )
  expr$type <- L[expr$SampleID]
  return(expr)
}

#' Convert gene set identifiers to match the expression matrix
#'
#' If gene sets use gene symbols and the expression data uses Ensembl IDs,
#' maps symbols to Ensembl using a Gencode annotation.
#'
#' @param pl A named list of gene sets (character vectors of gene IDs).
#' @param expr A data frame from get_expression_dataset or an expr_class element.
#' @param annot Optional annotation data frame.
#' @return The gene set list with matched identifiers.
prepare_pl <- function(pl, expr, annot = NULL) {
  if (length(grep("ENS", expr$geneID[1])) != 0 & length(grep("ENS", pl[[1]])) == 0) {
    if (is.null(annot)) {
      load("annotation/gencode.v26.annotation.Rdata")
    }
    colnames(genes)[c(6, 8)] <- c("ensembl_gene_id", "symbol")
    pl <- lapply(pl, function(x) na.omit(genes$ensembl_gene_id[match(x, genes$symbol)]))
  }
  return(pl)
}

#' Subset expression data to genes present in gene sets
#'
#' @param pl A named list of gene sets.
#' @param expr An expression object (list with 'expr_class' and 'mixture_model').
#' @return A filtered expression object.
prepare_expr <- function(pl, expr) {
  total_genes <- unique(unlist(pl))
  rna <- vector(mode = "list", length = 2)
  rna$expr_class <- lapply(
    expr$expr_class,
    function(x) subset(x, geneID %in% total_genes, select = c("geneID", "expr_class"))
  )
  rna$mixture_model <- unique(expr$mixture_model[, c("SampleID", "type")])
  return(rna)
}

# =============================================================================
# Gene Class Representation (GCR)
# =============================================================================

#' Compute the Gene Class Representation for all genes across expression classes
#'
#' For each gene and expression class, counts CASE vs CNTR occurrences, computes
#' proportions and deltas, and applies Fisher's exact test with multiple testing
#' correction via Fisher's method (sumlog).
#'
#' @param r An expression object (list with 'expr_class' and 'mixture_model').
#' @param pl A named list of gene sets.
#' @param correction P-value correction method (default "fdr").
#' @param cutoff Significance threshold for adjusted p-values (default 0.01).
#' @return A data frame with per-gene, per-expression-class statistics.
new_gene_class_representation <- function(r, pl, correction = "fdr", cutoff = 0.01) {
  total_genes <- unique(unlist(pl))
  cn <- c("geneID", "expr_class")
  samples_id <- unique(r$mixture_model[, c("SampleID", "type")])
  type_id <- as.list(t(samples_id[, 2]))
  names(type_id) <- samples_id$SampleID
  samples <- table(samples_id$type)
  rm(samples_id)

  # Annotate expression classes with phenotype labels
  rna <- mapply(function(a, b) {
    a <- subset(a, geneID %in% total_genes)[, cn]
    a$type <- b
    return(a)
  }, a = r$expr_class, b = type_id, SIMPLIFY = FALSE)

  rna <- do.call(rbind, lapply(rna, function(x) x[, c("geneID", "expr_class", "type")]))

  # Contingency tables for each gene x expression class x phenotype

  t <- with(rna, table(geneID, expr_class, type))
  case <- as.data.frame(t[, , "CASE"])
  case <- case %>%
    group_by(geneID) %>%
    mutate(expressing_samples = sum(Freq[expr_class != "NE"]))
  case <- subset(as.data.frame(case), expr_class != "NE")
  case$N.not_in_class <- case$expressing_samples - case$Freq
  colnames(case)[c(3, 5)] <- c("CASE.N.class", "CASE.N.rest")

  cntr <- as.data.frame(t[, , "CNTR"])
  cntr <- cntr %>%
    group_by(geneID) %>%
    mutate(expressing_samples = sum(Freq[expr_class != "NE"]))
  cntr <- subset(as.data.frame(cntr), expr_class != "NE")
  cntr$N.not_in_class <- cntr$expressing_samples - cntr$Freq
  colnames(cntr)[c(3, 5)] <- c("CNTR.N.class", "CNTR.N.rest")

  # Merge CASE and CNTR counts
  ix <- paste0(case$geneID, ".", case$expr_class)
  iy <- paste0(cntr$geneID, ".", cntr$expr_class)
  cnts <- as.data.frame(cbind(case, cntr[match(ix, iy), c(3, 5)]))
  rm(case, cntr)

  # Compute proportions and direction of change
  cnts$CASE.P <- with(cnts, CASE.N.class / (CASE.N.class + CASE.N.rest))
  cnts$CNTR.P <- with(cnts, CNTR.N.class / (CNTR.N.class + CNTR.N.rest))
  cnts$delta <- with(cnts, CASE.P - CNTR.P)
  cnts$direction <- NA
  cnts$direction[which(cnts$delta < 0)] <- "D"
  cnts$direction[which(cnts$delta > 0)] <- "E"

  invariant <- subset(cnts, is.na(direction))
  cnts <- subset(cnts, !is.na(direction))

  if (nrow(cnts) > 0) {
    # Fisher's exact test for each gene x expression class
    stats <- t(apply(cnts, 1, FISHER))
    min_pv <- min(stats[which(stats[, 1] > 0), 1], na.rm = TRUE)
    if (min_pv > 0.005) min_pv <- 0.005
    stats[which(stats[, 1] == 0), 1] <- min_pv
    cnts$pv <- stats[, 1]
    cnts$or <- stats[, 2]

    if (nrow(invariant) > 0) {
      invariant$pv <- 1
      invariant$or <- 0
      cnts <- rbind(cnts, invariant)
    }
  } else if (nrow(invariant) > 0) {
    invariant$pv <- 1
    invariant$or <- 0
    cnts <- invariant
  }

  # Multiple testing correction and combined p-value (Fisher's method)
  cnts <- dlply(
    cnts, .(geneID), here(plyr::mutate),
    p.adj  = get_padj(correction)(pv),
    sumlog = suppressWarnings(sumlog(pv)$p),
    .progress = "text"
  )

  cnts <- lapply(cnts, function(x) {
    to_ord <- unique(x$sumlog)
    ord <- 1:length(to_ord)
    n_ord <- sort(to_ord, decreasing = FALSE)
    rank <- ord[match(to_ord, n_ord)]
    tmp <- data.frame(to_ord, rank)
    x$rank <- tmp$rank[match(x$sumlog, tmp$to_ord)]
    x <- x[order(x$rank, x$expr_class), ]
    x$sig <- x$p.adj <= cutoff

    x[, c("geneID", "expr_class",
          "CASE.N.class", "CASE.N.rest",
          "CNTR.N.class", "CNTR.N.rest",
          "CASE.P", "CNTR.P", "delta",
          "direction", "or", "pv", "p.adj",
          "sig", "rank", "sumlog")]
  })

  cnts <- unrowname(do.call(rbind, cnts))
  return(cnts)
}

#' Build the discretized expression matrix from expression class assignments
#'
#' @param expr_class An expression class object (list with 'expr_class' element).
#' @return A matrix of expression classes (genes x cells).
get_discretized_matrix <- function(expr_class) {
  nm_idx <- expr_class$expr_class[[1]][, "geneID"]

  discretized_matrix <- lapply(names(expr_class$expr_class), function(x) {
    rownames(expr_class$expr_class[[x]]) <- expr_class$expr_class[[x]][, "geneID"]
    m <- expr_class$expr_class[[x]][nm_idx, "expr_class", drop = FALSE]
    rownames(m) <- nm_idx
    colnames(m) <- x
    return(m)
  })
  discretized_matrix <- do.call(cbind, discretized_matrix)
  return(discretized_matrix)
}

# =============================================================================
# GSECA: Gene Set Enrichment Class Analysis
# =============================================================================

#' Run the GSECA test on a single gene set
#'
#' Aggregates gene-level counts for genes in the gene set, computes proportions
#' and deltas per expression class, and applies Fisher's exact test.
#'
#' @param gene_set A character vector of gene IDs in the gene set.
#' @param geneClass A GCR data frame (output from new_gene_class_representation).
#' @return A data frame of per-class statistics, or NA if no genes match.
GSECArunner <- function(gene_set, geneClass) {
  geneClass <- subset(geneClass, geneID %in% unique(unlist(gene_set)))

  if (length(geneClass[, 1]) != 0) {
    px <- ddply(
      geneClass, .(expr_class), summarise,
      CASE.N.class = sum(CASE.N.class),
      CASE.N.rest  = sum(CASE.N.rest),
      CNTR.N.class = sum(CNTR.N.class),
      CNTR.N.rest  = sum(CNTR.N.rest),
      .drop = FALSE
    )

    px$CASE.P <- with(px, CASE.N.class / (CASE.N.class + CASE.N.rest))
    px$CNTR.P <- with(px, CNTR.N.class / (CNTR.N.class + CNTR.N.rest))
    px$delta <- with(px, CASE.P - CNTR.P)
    px$direction <- NA
    px$direction[which(px$delta < 0)] <- "D"
    px$direction[which(px$delta > 0)] <- "E"

    stats <- t(apply(px, 1, FISHER))
    px$pv <- stats[, 1]
    px$or <- stats[, 2]
    return(px)
  } else {
    return(NA)
  }
}

#' Core GSECA computation across all gene sets
#'
#' Applies GSECArunner in parallel across gene sets, then combines p-values
#' per gene set using Fisher's method (sumlog) to compute the Association Score.
#'
#' @param gcr A GCR data frame.
#' @param pl A named list of gene sets.
#' @param ncores Number of parallel cores (default 3).
#' @param correction P-value correction method (default "fdr").
#' @return A list of per-gene-set result data frames.
GSECA_core <- function(gcr, pl, ncores = 3, correction = "fdr") {
  px <- mclapply(pl, GSECArunner, geneClass = gcr,
                 mc.cores = ncores, mc.silent = TRUE)

  n_na <- length(which(is.na(px)))
  if (n_na != 0) {
    warning(paste0(" -- Excluding ", n_na, " gene sets with no genes in input matrix"))
    px[which(is.na(px))] <- NULL
  }

  px <- mapply(function(x, y) { x$gene_set <- y; return(x) },
               px, names(px), SIMPLIFY = FALSE)
  px <- as.data.frame(do.call("rbind", px))
  px <- unrowname(px)

  message("[*] GSECA scoring ...")

  # Combine p-values across expression classes using Fisher's method
  px <- dlply(
    px, .(gene_set), here(plyr::mutate),
    p.adj = get_padj(correction)(pv),
    AS    = suppressWarnings(sumlog(pv)$p),
    .progress = "text"
  )

  px <- lapply(px, function(x) {
    x[, c("gene_set", "expr_class", "CASE.N.class", "CASE.N.rest",
          "CNTR.N.class", "CNTR.N.rest", "CASE.P", "CNTR.P",
          "delta", "direction", "pv", "or", "p.adj", "AS")]
  })
  return(px)
}

#' Run the full GSECA analysis
#'
#' Wraps GSECA_core, ranks gene sets by Association Score (AS), and marks
#' significantly altered gene sets.
#'
#' @param pl A named list of gene sets.
#' @param gcr A GCR data frame.
#' @param correction P-value correction method (default "fdr").
#' @param cutoff Significance threshold for adjusted p-values (default 0.01).
#' @return A data frame of results for all gene sets and expression classes.
GSECA <- function(pl, gcr, correction = "fdr", cutoff = 0.01) {
  message(" === Gene Set Enrichment Class Analysis === ")
  message("[*] GSECA core ...")

  core <- GSECA_core(gcr, pl, correction = correction)

  # Rank gene sets by AS
  core <- lapply(core, function(x) {
    to_ord <- unique(x$AS)
    ord <- 1:length(to_ord)
    n_ord <- sort(to_ord, decreasing = FALSE)
    rank <- ord[match(to_ord, n_ord)]
    tmp <- data.frame(to_ord, rank)
    x$rank <- tmp$rank[match(x$AS, tmp$to_ord)]
    x <- x[order(x$rank, x$expr_class), ]
    x$sig <- x$p.adj <= cutoff

    x[, c("gene_set", "expr_class", "CASE.N.class", "CASE.N.rest",
          "CNTR.N.class", "CNTR.N.rest", "CASE.P", "CNTR.P",
          "delta", "direction", "pv", "or", "p.adj", "sig", "rank", "AS")]
  })

  core <- unrowname(do.call(rbind, core))
  core <- subset(core, expr_class != "NE")
  return(core)
}

# =============================================================================
# Bootstrapping Procedures
# =============================================================================

#' Execute a single bootstrap iteration of GSECA
#'
#' Used internally by the bootstrapping functions to compute GSECA under
#' permuted or subsampled conditions.
#'
#' @param sample Either a data frame with permuted labels (for empirical p-value)
#'   or a character vector of sample barcodes (for sample size correction).
#' @param rna An expression object.
#' @param pl A named list of gene sets.
#' @param type One of "p.empirical" or "sample.size".
#' @param correction P-value correction method.
#' @param cutoff Significance threshold.
#' @return A data frame with gene_set and AS columns.
execute_GSECA_bootstrap <- function(sample, rna, pl,
                                    type = "sample.size",
                                    correction = "fdr",
                                    cutoff = 0.01) {
  if (type == "p.empirical") {
    rna$mixture_model$type <- sample$type[
      match(as.character(rna$mixture_model$SampleID), sample$barcode)
    ]
  } else if (type == "sample.size") {
    idx <- match(sample, names(rna$expr_class))
    rna$expr_class[-idx] <- NULL
    rna$mixture_model <- subset(rna$mixture_model, SampleID %in% sample)
    gc()
  }
  rm(sample)

  dd <- new_gene_class_representation(rna, pl, correction = correction)
  rm(rna)
  res <- GSECA(pl, dd, correction = correction, cutoff = cutoff)
  rm(dd)
  rx <- unique(res[, c("gene_set", "AS")])
  rm(res)
  return(rx)
}

#' Compute empirical p-values by label permutation
#'
#' Permutes CASE/CNTR labels across samples NSIM times, re-runs GSECA for each
#' permutation, and computes the empirical p-value as the fraction of
#' permutations yielding a more extreme AS.
#'
#' @param rna An expression object.
#' @param obs.gseca The observed GSECA results.
#' @param pl A named list of gene sets.
#' @param NSIM Number of permutations (default 10).
#' @param nc Number of parallel cores (default 2).
#' @param correction P-value correction method.
#' @param cutoff Significance threshold.
#' @return A data frame with gene_set and p.emp columns.
GSECA.Bootstrap.empirical <- function(rna, obs.gseca, pl,
                                      NSIM = 10, nc = 2,
                                      correction = "fdr",
                                      cutoff = 0.01) {
  boot <- unique(rna$mixture_model[, c("SampleID", "type")])
  set.seed(30580)
  samples <- lapply(
    1:NSIM,
    function(x, y, z) data.frame(barcode = z, type = sample(y)),
    y = as.character(boot$type),
    z = as.character(boot$SampleID)
  )
  rm(boot)

  functions_to_cluster <- as.character(lsf.str(envir = .GlobalEnv))
  data_to_cluster <- ls()
  sfInit(parallel = TRUE, cpus = nc, type = "SOCK")
  sfExport(list = c(functions_to_cluster, data_to_cluster))
  sfLibrary(parallel)
  sfLibrary(dplyr)
  sfClusterSetupRNG()
  l <- sfLapply(samples, function(x) {
    tryCatch(
      execute_GSECA_bootstrap(
        sample = x, rna = rna, pl = pl,
        type = "p.empirical", correction = correction, cutoff = cutoff
      ),
      error = function(e) return(NA)
    )
  })
  sfStop()

  message("[*] Compute P.emp ...")
  l <- do.call(rbind.data.frame, lapply(l, function(x) unique(x[, c("gene_set", "AS")])))
  l$obs <- obs.gseca$AS[match(l$gene_set, obs.gseca$gene_set)]
  l <- ddply(l, .(gene_set), summarise,
             p.emp = (1 + sum(AS < obs, na.rm = TRUE)) / (1 + length(na.omit(AS))))
  return(l)
}

#' Compute Success Rate for sample size robustness
#'
#' Bootstraps balanced subsets of cells NSIM times, re-runs GSECA, and computes
#' the Success Rate (SR) as the fraction of bootstrap iterations where AS falls
#' below the significance cutoff.
#'
#' @param rna An expression object.
#' @param obs.gseca The observed GSECA results.
#' @param pl A named list of gene sets.
#' @param phen Phenotype labels (default c("CASE", "CNTR")).
#' @param NSIM Number of bootstrap iterations (default 1000).
#' @param nc Number of parallel cores (default 3).
#' @param correction P-value correction method.
#' @param cutoff Significance threshold (default 0.05).
#' @return A data frame with gene_set, p.emp, and success_rate columns,
#'   or NULL if sample sizes are equal.
GSECA.Bootstrap.sample_size <- function(rna, obs.gseca, pl,
                                        phen = c("CASE", "CNTR"),
                                        NSIM = 1000, nc = 3,
                                        correction = "fdr",
                                        cutoff = 0.05) {
  message("GSECA.Bootstrap Create Phenotype lists ...")

  pheno <- list()
  pheno[[1]] <- as.character(unique(subset(rna$mixture_model, type == phen[1])$SampleID))
  pheno[[2]] <- as.character(unique(subset(rna$mixture_model, type == phen[2])$SampleID))

  if (length(pheno[[1]]) != length(pheno[[2]])) {
    ref_idx <- which.max(c(length(pheno[[1]]), length(pheno[[2]])))
    size_idx <- which.min(c(length(pheno[[1]]), length(pheno[[2]])))
    sample_size <- length(pheno[[size_idx]])

    message("GSECA.Bootstrap Bootstrapping ...")

    set.seed(30580)
    r <- lapply(1:NSIM, function(i) {
      sample_barcode <- vector(mode = "numeric", length = 2 * sample_size)
      sample_barcode[1:sample_size] <- pheno[[size_idx]]
      sample_barcode[(sample_size + 1):length(sample_barcode)] <- sample(
        pheno[[ref_idx]], length(pheno[[size_idx]])
      )
      return(sample_barcode)
    })

    functions_to_cluster <- as.character(lsf.str(envir = .GlobalEnv))
    data_to_cluster <- ls()
    sfInit(parallel = TRUE, cpus = nc, type = "SOCK")
    sfExport(list = c(functions_to_cluster, data_to_cluster))
    sfLibrary(parallel)
    sfLibrary(dplyr)
    sfClusterSetupRNG()
    l <- sfLapply(r, function(x) {
      tryCatch(
        execute_GSECA_bootstrap(
          sample = x, rna = rna, pl = pl,
          type = "sample.size", correction = correction, cutoff = cutoff
        ),
        error = function(e) return(NA)
      )
    })
    sfStop()

    message("[*] Compute Success Rate ...")
    l <- do.call(rbind.data.frame, lapply(l, function(x) unique(x[, c("gene_set", "AS")])))
    l$obs <- obs.gseca$AS[match(l$gene_set, obs.gseca$gene_set)]
    l$sig.threshold <- cutoff
    l <- ddply(
      l, .(gene_set), summarise,
      p.emp        = (1 + sum(AS < obs, na.rm = TRUE)) / (1 + length(na.omit(AS))),
      success_rate = sum(AS < sig.threshold, na.rm = TRUE) / length(na.omit(AS))
    )
  } else {
    message("Same number of samples per phenotype - Skip sample size correction")
    l <- NULL
  }
  return(l)
}

# =============================================================================
# Result Ordering
# =============================================================================

#' Rank gene sets using AS, empirical p-value, and Success Rate
#'
#' @param x A GSECA results data frame.
#' @param P.AS Association Score threshold.
#' @param P.EMP Empirical p-value threshold (NA to ignore).
#' @param S.RATE Success Rate threshold (NA to ignore).
#' @return A ranked data frame with sig and rank columns.
orderGSECA <- function(x, P.AS, P.EMP = NA, S.RATE = NA) {
  y <- unique(x[, c("gene_set", "AS", "sr", "p.emp")])
  y$method <- "GSECA"

  if (!is.na(P.EMP) & !is.na(S.RATE)) {
    y$sig <- y$AS <= P.AS & y$p.emp <= P.EMP & y$sr >= S.RATE
    y <- y[order(1 - y$sig, y$AS, y$p.emp, 1 - y$sr, decreasing = FALSE), ]
  } else if (!is.na(P.EMP) & is.na(S.RATE)) {
    y$sig <- y$AS <= P.AS & y$p.emp <= P.EMP
    y <- y[order(1 - y$sig, y$AS, y$p.emp, decreasing = FALSE), ]
  } else if (is.na(P.EMP) & !is.na(S.RATE)) {
    y$sig <- y$AS <= P.AS & y$sr >= S.RATE
    y <- y[order(1 - y$sig, y$AS, 1 - y$sr, decreasing = FALSE), ]
  } else {
    y$sig <- y$AS <= P.AS
    y <- y[order(1 - y$sig, y$AS, decreasing = FALSE), ]
  }

  y$rank <- 1:nrow(y)
  return(y)
}

# =============================================================================
# Visualization
# =============================================================================

#' Extract the legend from a ggplot object
#'
#' @param a.gplot A ggplot object.
#' @return A grob containing the legend.
g_legend <- function(a.gplot) {
  tmp <- ggplot_gtable(ggplot_build(a.gplot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  tmp$grobs[[leg]]
}

#' Format y-axis tick labels with leading zeros
ytickform <- function(x) sprintf("%05s", x)

#' Annotation function for bimodal density illustration
#'
#' Draws two overlapping Gaussian density curves to visually represent the
#' bimodal expression model in ComplexHeatmap annotations.
anno_bimodal <- AnnotationFunction(
  fun = function(index, k, n) {
    pushViewport(viewport(xscale = c(0, 6), yscale = c(0, 1)))
    set.seed(30580)
    xseq <- seq(0, 6, 0.01)
    densities1 <- dnorm(xseq, 1, 0.7)
    densities2 <- dnorm(xseq, 4, 1.2)

    grid.polygon(
      c(xseq, rev(xseq)),
      c(densities1 * 0.7, rep(0, length(xseq))),
      gp = gpar(fill = "blue", col = "blue", alpha = 0.5),
      default.units = "native"
    )
    grid.polygon(
      c(xseq, rev(xseq)),
      c(densities2 * 2, rep(0, length(xseq))),
      gp = gpar(fill = "red", col = "red", alpha = 0.5),
      default.units = "native"
    )
    popViewport()
  },
  n = 6,
  subsetable = TRUE,
  height = unit(1, "cm")
)

#' Generate the Expression Class Map (ECMap) heatmap
#'
#' Produces a ComplexHeatmap visualization of scGSECA results showing per-class
#' adjusted p-values, deltas, and proportions for selected gene sets. Includes
#' annotations for AS, empirical p-value, and Success Rate when available.
#'
#' @param gseca A GSECA results data frame.
#' @param filename Output PDF file path (NULL for interactive display).
#' @param p_adj Adjusted p-value threshold for filtering.
#' @param AS Association Score threshold.
#' @param pemp Empirical p-value threshold (NULL to ignore).
#' @param SR Success Rate threshold (NULL to ignore).
#' @param toprank Maximum number of gene sets to display (0 for all).
#' @param res_dim Optional list of width and height for the PDF.
#' @return A ComplexHeatmap object.
GSECA.ECmap <- function(gseca, filename = NULL,
                        p_adj = 0.1, AS = 1,
                        pemp = NULL, SR = NULL,
                        toprank = 0, res_dim = NULL) {
  message(
    "[*] Thresholds:",
    "\n - adj p-value = ", p_adj,
    "\n - Association score (AS) = ", AS,
    "\n - Empirical p-value (PE) = ", pemp,
    "\n - Success rate (SR) = ", SR, "\n"
  )

  pemp <- ifelse(sum(is.na(unique(gseca$p.emp))) == 0, pemp, NA)
  SR <- ifelse(sum(is.na(unique(gseca$sr))) == 0, SR, NA)
  sbs <- subset(orderGSECA(subset(gseca, p.adj <= p_adj), AS, pemp, SR), sig)

  if (nrow(sbs) == 0) {
    message("NO altered gene sets")
    return(NULL)
  }

  sel <- unique(sbs$gene_set)
  if (length(sel) == 0 | is.null(sel)) stop("No enriched gene sets")

  if (toprank != 0) {
    toprank <- ifelse(toprank > length(sel), length(sel), toprank)
    sel <- sel[1:toprank]
  }

  toplot <- subset(gseca, gene_set %in% sel)
  toplot$p.adj[which(toplot$p.adj > p_adj)] <- NA
  toplot$gene_set <- fix_names(toplot$gene_set)

  score <- unique(toplot[, c("gene_set", "AS", "p.emp", "sr")])
  gs_order <- score[order(score[, 2], decreasing = FALSE), "gene_set"]

  toplot$gene_set <- factor(toplot$gene_set, levels = gs_order)
  score$gene_set <- factor(score$gene_set, levels = gs_order)

  # Reshape results into matrices for the heatmap
  ec_pval  <- reshape2::dcast(data = toplot, gene_set ~ expr_class, value.var = "p.adj")
  rownames(ec_pval) <- ec_pval[, 1]; ec_pval <- ec_pval[, -1]

  ec_delta <- reshape2::dcast(data = toplot, gene_set ~ expr_class, value.var = "delta")
  rownames(ec_delta) <- ec_delta[, 1]; ec_delta <- ec_delta[, -1]

  ec_prop  <- reshape2::dcast(data = toplot, gene_set ~ expr_class, value.var = "CASE.P")
  rownames(ec_prop) <- ec_prop[, 1]; ec_prop <- ec_prop[, -1]

  ec_pval  <- as.matrix(ec_pval)
  ec_delta <- as.matrix(ec_delta)

  # --- Column annotation: expression class colors ---
  ha <- HeatmapAnnotation(
    classes = anno_simple(
      letters[1:6],
      col = c(
        "a" = "#2F356E", "b" = "#EFE663", "c" = "#EED394",
        "d" = "#D9A75B", "e" = "#C68968", "f" = "#A04143"
      )
    ),
    show_annotation_name = FALSE
  )

  # --- Row annotation: AS, SR, PE barplots ---
  if (!is.na(SR) & length(unique(score[match(rownames(ec_pval), score$gene_set), "sr"])) >= 1) {
    as_mat <- -10 * log10(score[match(rownames(ec_pval), score$gene_set), "AS"])
    n_inf <- sum(is.infinite(as_mat))
    par_max <- if (all(is.infinite(as_mat[is.finite(as_mat)]))) 1 else max(as_mat[is.finite(as_mat)])
    as_mat[is.infinite(as_mat)] <- par_max + 1

    row_ha <- rowAnnotation(
      AS = anno_barplot(
        matrix(as_mat),
        axis = TRUE, border = TRUE,
        axis_param = list(side = "bottom"),
        gp = gpar(
          fill = "black",
          col = c(rep("red", n_inf), rep("black", length(as_mat) - n_inf)),
          lty = c(rep("dashed", n_inf), rep("solid", length(as_mat) - n_inf)),
          bar_width = 0.6
        )
      ),
      SR = anno_barplot(
        matrix(score[match(rownames(ec_pval), score$gene_set), "sr"]),
        axis = TRUE, border = TRUE,
        axis_param = list(side = "bottom"),
        gp = gpar(fill = "black"), bar_width = 0.6
      ),
      PE = anno_barplot(
        matrix(-log10(score[match(rownames(ec_pval), score$gene_set), "p.emp"])),
        axis = TRUE, border = TRUE,
        axis_param = list(side = "bottom"),
        gp = gpar(fill = "black"), bar_width = 0.6
      ),
      gap = unit(c(2, 2, 4), "mm"),
      width = unit(4, "cm"),
      show_annotation_name = TRUE,
      annotation_name_side = "top",
      annotation_name_rot = 0,
      annotation_name_gp = gpar(fontsize = 8)
    )
  } else {
    row_ha <- rowAnnotation(
      AS = anno_barplot(
        matrix(-10 * log10(score[match(rownames(ec_pval), score$gene_set), "AS"])),
        axis = TRUE, border = TRUE,
        axis_param = list(side = "bottom"),
        gp = gpar(fill = "black"), bar_width = 0.6
      ),
      gap = unit(c(2, 4), "mm"),
      width = unit(1.25, "cm"),
      show_annotation_name = TRUE,
      annotation_name_side = "top",
      annotation_name_rot = 0,
      annotation_name_gp = gpar(fontsize = 8)
    )
  }

  # --- Color scale for FDR values ---
  py_col <- c(
    rgb(252, 231, 62, maxColorValue = 255),
    rgb(160, 218, 69, maxColorValue = 255),
    rgb(77, 192, 111, maxColorValue = 255),
    rgb(37, 160, 134, maxColorValue = 255),
    rgb(41, 125, 140, maxColorValue = 255),
    rgb(55, 89, 137, maxColorValue = 255),
    rgb(70, 51, 124, maxColorValue = 255),
    rgb(70, 31, 91, maxColorValue = 255),
    rgb(70, 31, 104, maxColorValue = 255)
  )
  col_fun <- colorRamp2(c(0, 0.00001, 0.0001, 0.05, 0.1), py_col[c(1, 3, 4, 7, 9)])

  ec_col <- rep("grey80", 6)

  # --- Main ECMap heatmap with custom cell rendering ---
  ecm <- Heatmap(
    ec_pval, name = "ECMap",
    col = col_fun,
    rect_gp = gpar(col = "grey80", fill = NA),
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_names = TRUE, show_column_names = TRUE,
    row_names_side = "left",
    show_heatmap_legend = TRUE,
    heatmap_legend_param = list(title = "FDR", at = c(0, 0.01, 0.05, 0.1)),
    row_names_gp = gpar(fontsize = 8),
    column_names_gp = gpar(fontsize = 8),
    top_annotation = ha,
    right_annotation = row_ha,
    cell_fun = function(j, i, x, y, width, height, fill) {
      hback <- ec_prop[i, j]
      myfill <- "white"
      if (!is.na(ec_pval[i, j])) myfill <- col_fun(ec_pval[i, j])

      # Background bar showing CASE proportion
      grid.polygon(
        x = x + unit(outer(c(-0.5, 0.5, 0.5, -0.5), width), "native"),
        y = y + unit(outer(c(-0.5, -0.5, -0.5 + hback, -0.5 + hback), height), "native"),
        gp = gpar(fill = ec_col[j], col = "black", alpha = 0.75, lwd = unit(0.25, "points"))
      )

      # Baseline and border lines
      grid.lines(
        x = x + unit(outer(c(-0.5, 0.5), width), "native"),
        y = y + unit(outer(c(0, 0), height), "native"),
        gp = gpar(col = "grey50", lty = "dashed", lwd = unit(0.25, "points"))
      )
      grid.lines(
        x = x + unit(outer(c(-0.5, 0.5), width), "native"),
        y = y + unit(outer(c(-0.5, -0.5), height), "native"),
        gp = gpar(col = "black")
      )
      grid.lines(
        x = x + unit(outer(c(-0.5, 0.5), width), "native"),
        y = y + unit(outer(c(0.5, 0.5), height), "native"),
        gp = gpar(col = "black")
      )
      if (j == 1) {
        grid.lines(
          x = x + unit(outer(c(-0.5, -0.5), width), "native"),
          y = y + unit(outer(c(-0.5, 0.5), height), "native"),
          gp = gpar(col = "black")
        )
      }
      if (j == length(ec_col)) {
        grid.lines(
          x = x + unit(outer(c(0.5, 0.5), width), "native"),
          y = y + unit(outer(c(-0.5, 0.5), height), "native"),
          gp = gpar(col = "black")
        )
      }

      # Delta triangle glyph
      delta <- ec_delta[i, j] * 10
      b <- as.numeric(width) * sqrt(abs(delta)) * sign(delta)
      h <- as.numeric(height) * sqrt(abs(delta)) * sign(delta)

      if (myfill != "white") {
        grid.polygon(
          x = x + unit(outer(c(-0.5, 0, 0.5), b), "native"),
          y = y + unit(outer(c(0, 0.5, 0), h), "native"),
          id.lengths = rep(3, 1),
          gp = gpar(fill = myfill, col = "black", lwd = unit(0.25, "points"))
        )
      }
    }
  )

  # --- Delta legend heatmap ---
  limits <- range(abs(ec_delta) * 100)
  ml <- matrix(limits, nrow = 1, dimnames = list("Delta (%)", as.character(round(limits))))

  lg_h <- Heatmap(
    ml, name = "Legend",
    rect_gp = gpar(col = NA, fill = NA),
    cell_fun = function(j, i, x, y, width, height, fill) {
      delta <- ml[i, j] / 10
      b <- as.numeric(width) * sqrt(abs(delta)) * sign(delta)
      h <- as.numeric(height) * sqrt(abs(delta)) * sign(delta)
      grid.polygon(
        x = x + unit(outer(c(-0.25, 0, 0.25), b), "native"),
        y = y + unit(outer(c(-0.5, 0, -0.5), h), "native"),
        id.lengths = rep(3, 1),
        gp = gpar(fill = "white", col = "black", lwd = unit(0.25, "points"))
      )
    },
    cluster_rows = FALSE, cluster_columns = FALSE,
    show_row_names = FALSE, show_column_names = FALSE,
    column_names_side = "bottom",
    show_heatmap_legend = FALSE,
    width = unit(1.5, "cm"), height = unit(1.5, "cm"),
    row_names_side = "left",
    row_names_gp = gpar(fontsize = 8),
    bottom_annotation = HeatmapAnnotation(
      which = "column",
      text = anno_text(as.character(round(limits)),
                       gp = gpar(fontsize = 8), rot = 0, just = "center", location = 0.5)
    ),
    top_annotation = HeatmapAnnotation(
      which = "column",
      text = anno_text(c("Delta", "(%)"),
                       gp = gpar(fontsize = 8), rot = 0, just = "center", location = 0.5)
    )
  )

  # --- Save to PDF if filename is provided ---
  if (!is.null(filename)) {
    if (!is.null(res_dim)) {
      pdf(file = filename, paper = "a4", useDingbats = FALSE,
          width = res_dim[[1]], height = res_dim[[2]])
    } else {
      pdf(file = filename, paper = "a4", useDingbats = FALSE)
    }

    grid.newpage()
    l <- grid.layout(
      nrow = 4, heights = c(0.05, 0.8, 0.1, 0.05),
      ncol = 3, widths = c(0.05, 0.9, 0.05)
    )

    margin_t <- viewport(layout.pos.row = 1,   layout.pos.col = 1:3, name = "marginT")
    margin_l <- viewport(layout.pos.row = 1:4, layout.pos.col = 1,   name = "marginL")
    margin_r <- viewport(layout.pos.row = 1:4, layout.pos.col = 3,   name = "marginR")
    margin_b <- viewport(layout.pos.row = 4,   layout.pos.col = 1:3, name = "marginB")
    plot_vp  <- viewport(layout.pos.row = 2,   layout.pos.col = 2,   name = "ECMAP")
    legend_vp <- viewport(layout.pos.row = 3,  layout.pos.col = 2,   name = "delta")
    logo_vp  <- viewport(layout.pos.row = 4,   layout.pos.col = 2,   name = "logo")

    top_vp <- viewport(layout = l)
    splot <- vpTree(top_vp, vpList(margin_t, margin_l, margin_r, margin_b,
                                    plot_vp, legend_vp, logo_vp))
    pushViewport(splot)

    seekViewport("ECMAP")
    ComplexHeatmap::draw(ecm, newpage = FALSE)

    seekViewport("delta")
    ComplexHeatmap::draw(lg_h, newpage = FALSE)

    seekViewport("logo")
    grid.text("GSECA", just = "center", gp = gpar(fontsize = 6, col = "black"))
    upViewport(0)

    dev.off()
  }
  return(ecm)
}

#' Visualize a single gene set across multiple comparisons
#'
#' Extracts the results for a named gene set from a list of scGSECA results
#' (multiple comparisons) and generates an ECMap.
#'
#' @param gs_name The gene set name to visualize.
#' @param scGSECA_result A named list of scGSECA result objects.
#' @return An ECMap heatmap object.
GSECA.EC_pathway <- function(gs_name, scGSECA_result) {
  if (!gs_name %in% scGSECA_result[[1]]$gseca$gene_set) {
    stop(paste0('No "', gs_name, '" found. Tip: Check the pathway name spelling!'))
  }

  extract <- lapply(scGSECA_result, function(x) {
    subset(x$gseca, gene_set == gs_name)
  })
  extract <- do.call(rbind.data.frame, extract)
  extract$gene_set <- unlist(lapply(strsplit(rownames(extract), split = "\\."), "[[", 1))

  if (all(extract$gene_set %in% names(scGSECA_result))) {
    GSECA.ECmap(extract, p_adj = 0.1, AS = 1, pemp = 0.5, SR = 0)
  } else {
    stop("Error with comparison names. Ensure no dots in comparison names (e.g., use A_B not A.B).")
  }
}

# =============================================================================
# Main Executor
# =============================================================================

#' Run the complete scGSECA pipeline
#'
#' Wraps all steps: data preparation, expression modeling (unimodal or bimodal),
#' gene class representation, GSECA testing, optional bootstrapping (empirical
#' p-value and Success Rate), and ECMap visualization.
#'
#' @param M Gene expression matrix (genes x cells), first column = gene IDs.
#' @param L Named character vector of sample labels.
#' @param model Expression model: 1 (unimodal) or 2 (bimodal).
#' @param geneset A named list of gene sets.
#' @param symbol Gene identifier column name (default "ensembl_gene_id").
#' @param sugg.list Preprocessing suggestions (required for bimodal model).
#' @param correction P-value correction method (default "fdr").
#' @param p_adj_th Adjusted p-value threshold (default 0.1).
#' @param analysis Analysis label for output folder naming (NULL to skip saving).
#' @param outdir Output directory (NULL to skip saving).
#' @param N.CORES Number of parallel cores (default 3).
#' @param EMPIRICAL Whether to compute empirical p-values (default FALSE).
#' @param BOOTSTRP Whether to compute Success Rate (default FALSE).
#' @param nsim Number of bootstrap iterations (default 100).
#' @param AS Association Score threshold (default 0.01).
#' @param PEMP Empirical p-value threshold (default 1).
#' @param SR Success Rate threshold (default 0.7).
#' @param toprank Number of top gene sets to show (0 for all).
#' @param iphen Phenotype labels (default c("CASE", "CNTR")).
#' @return A list with elements: gseca, ECmap, analysis.
GSECA_executor <- function(M, L, model, geneset,
                           symbol = "ensembl_gene_id",
                           sugg.list = NULL,
                           correction = "fdr",
                           p_adj_th = 0.1,
                           analysis = NULL,
                           outdir = NULL,
                           N.CORES = 3,
                           EMPIRICAL = FALSE,
                           BOOTSTRP = FALSE,
                           nsim = 100,
                           AS = 0.01,
                           PEMP = 1,
                           SR = 0.7,
                           toprank = 0,
                           iphen = c("CASE", "CNTR")) {
  print.logo()
  if (N.CORES > nsim) N.CORES <- nsim

  message("[*] loading datasets ...")
  expr <- get_expression_dataset(M, L, symbol)
  geneset <- prepare_pl(geneset, expr)

  message("[*] GSECA running ...")

  if (model == 1) {
    source("Scripts/R/scGSECA_unimodal_config.R")
    message("[**] Model expression profiles as unimodals ...")
    expr <- get_mixture_expr_class_gaussian(expr, ne_value = 0.01, ncor = N.CORES)
  } else if (model == 2) {
    source("Scripts/R/scGSECA_bimodal_config.R")
    message("[**] Model expression profiles as bimodals ...")
    expr <- get_mixture_expr_class_bimodals(expr, sugg.list, ne_value = 0.01, ncor = N.CORES)
  } else {
    stop("Invalid model. Model should be 1 (unimodal) or 2 (bimodal).")
  }

  gcr <- new_gene_class_representation(expr, pl = geneset, correction = correction)
  gseca <- GSECA(pl = geneset, gcr, correction = correction)

  gseca$p.emp <- NA
  gseca$sr <- NA

  if (EMPIRICAL) {
    message("[*] Empirical P-Value estimation ...")
    gseca_emp <- GSECA.Bootstrap.empirical(expr, gseca, pl = geneset, NSIM = nsim, nc = N.CORES)
    gseca$p.emp <- gseca_emp$p.emp[match(gseca$gene_set, gseca_emp$gene_set)]
  }
  if (BOOTSTRP) {
    message("[*] Success Rate for sample size ...")
    gseca_boot <- GSECA.Bootstrap.sample_size(expr, gseca, pl = geneset,
                                              phen = iphen, NSIM = nsim, nc = N.CORES)
    if (!is.null(gseca_boot)) {
      gseca$sr <- gseca_boot$success_rate[match(gseca$gene_set, gseca_boot$gene_set)]
    }
  }
  gseca$gene_set <- fix_names(gseca$gene_set)

  if (!is.null(analysis) & !is.null(outdir)) {
    analysis <- create.output.folder(analysis, outdir)
    outfig <- paste0(analysis, "/ECmap.as_", AS, "_padj_", p_adj_th,
                     "_pemp_", PEMP, "_srate_", SR, ".pdf")
    message(paste0("[*] Saving files in folder: ", analysis))

    saveRDS(expr, file = paste0(analysis, "/expr.rds"))
    saveRDS(gseca, file = paste0(analysis, "/gseca.rds"))
    write.csv(gseca, file = paste0(analysis, "/gseca.csv"), row.names = FALSE)
  } else {
    outfig <- NULL
  }

  message("[*] EC Map generation ...")
  ecmap <- tryCatch(
    GSECA.ECmap(gseca, filename = outfig, p_adj = p_adj_th,
                AS = AS, pemp = PEMP, SR = SR, toprank = toprank),
    error = function(e) return(NULL)
  )

  list(gseca = gseca, ECmap = ecmap, analysis = analysis)
}

# =============================================================================
# Normalization
# =============================================================================

#' Convert raw counts to TPM (Transcripts Per Million)
#'
#' Normalizes each cell's gene counts by effective gene length, then scales to
#' one million reads.
#'
#' @param counts A numeric matrix of raw counts (genes x cells).
#' @param effLen A numeric vector of effective gene lengths.
#' @return A TPM-normalized matrix.
countToTpm2 <- function(counts, effLen) {
  apply(counts, 2, function(x, y) {
    rate <- log(x) - log(y)
    denom <- log(sum(exp(rate), na.rm = TRUE))
    exp(rate - denom + log(1e6))
  }, y = effLen)
}

#' Normalize raw count data to TPM using gene length information
#'
#' Matches genes between the count matrix and a gene length map, then applies
#' TPM normalization.
#'
#' @param counts A raw count matrix (genes x cells) with gene IDs as row names.
#' @param path_map Path to an RDS file containing gene length information
#'   (must have columns 'gene_id_ensg', 'gene_name', 'length').
#' @param gene_encoding Encoding type: "ENSEMBL" or "GENE_NAME".
#' @return A data frame with the first column as Ensembl gene ID and
#'   remaining columns as TPM values.
fromCountsToTPMs <- function(counts, path_map, gene_encoding = "ENSEMBL") {
  map <- readRDS(path_map)

  if (gene_encoding == "ENSEMBL") {
    intersection <- intersect(rownames(counts), map$gene_id_ensg)
    counts <- subset(counts, rownames(counts) %in% intersection)
    map <- map[which(map$gene_id_ensg %in% intersection), ]
    map <- map[match(rownames(counts), map$gene_id_ensg), ]
    tpm <- countToTpm2(counts = counts, effLen = map[, "length"])
    tpm <- cbind.data.frame(map$gene_id_ensg, tpm)
  } else if (gene_encoding == "GENE_NAME") {
    intersection <- intersect(rownames(counts), map$gene_name)
    counts <- subset(counts, rownames(counts) %in% intersection)
    map <- map[which(map$gene_name %in% intersection), ]
    map <- map[match(rownames(counts), map$gene_name), ]
    tpm <- countToTpm2(counts = counts, effLen = map[, "length"])
    tpm <- cbind.data.frame(map$gene_id_ensg, tpm)
  } else {
    stop("Invalid gene_encoding. Use 'ENSEMBL' or 'GENE_NAME'.")
  }

  return(tpm)
}
