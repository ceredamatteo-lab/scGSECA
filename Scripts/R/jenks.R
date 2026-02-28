# =============================================================================
# Jenks Natural Breaks Classification for scGSECA Results
# =============================================================================
#
# Applies the Jenks natural breaks optimization to identify a cutoff in the
# cumulative Association Score distribution. This provides an adaptive method
# for selecting the number of relevant Altered Gene Sets (AGS) from scGSECA
# results, based on the ranking and cumulative AS values.
#
# Usage:
#   source("Scripts/R/jenks.R")
#
# =============================================================================

library(BAMMtools)

#' Find the Jenks break point in cumulative AS values
#'
#' Uses 3 classes (2 breaks) on -log10(cumulative AS) and returns the
#' combination index at the first break.
#'
#' @param x A data frame with columns 'cumulative' and 'combination'.
#' @return The combination index at the Jenks break.
find.jenks <- function(x) {
  d <- getJenksBreaks(-log10(x$cumulative), 3, subset = NULL)[2]
  point <- subset(x, -log10(x$cumulative) <= d)[1, "combination"]
  return(point)
}
