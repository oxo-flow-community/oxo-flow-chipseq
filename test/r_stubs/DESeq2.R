DESeqDataSetFromMatrix <- function(countData, colData, design) {
  counts_matrix <- as.matrix(countData)
  storage.mode(counts_matrix) <- "double"
  list(
    countData = counts_matrix,
    colData = as.data.frame(colData),
    sizeFactors = rep(1, ncol(counts_matrix)),
    assays = list()
  )
}

estimateSizeFactors <- function(object) {
  totals <- colSums(object$countData)
  if (all(totals > 0)) {
    factors <- totals / exp(mean(log(totals)))
  } else {
    factors <- rep(1, ncol(object$countData))
  }
  names(factors) <- colnames(object$countData)
  object$sizeFactors <- factors
  object
}

sizeFactors <- function(object) {
  object$sizeFactors
}

counts <- function(object, normalized = FALSE) {
  matrix <- object$countData
  if (isTRUE(normalized)) {
    matrix <- sweep(matrix, 2L, object$sizeFactors, "/")
  }
  matrix
}

varianceStabilizingTransformation <- function(object) {
  matrix <- counts(object, normalized = TRUE)
  row_vars <- apply(matrix, 1L, stats::var)
  if (length(row_vars) == 0L || max(row_vars) < 1) {
    stop("all gene-wise dispersion estimates are within 2 orders of magnitude from the minimum value")
  }
  log2(matrix + 1)
}

rlog <- function(object) {
  log2(counts(object, normalized = TRUE) + 1)
}

assay <- function(object, i, ...) {
  if (missing(i)) {
    if (length(object$assays) == 0L) {
      stop("no assay stored")
    }
    return(object$assays[[1L]])
  }
  key <- as.character(i)
  if (!is.null(object$assays[[key]])) {
    return(object$assays[[key]])
  }
  NULL
}

`assay<-` <- function(object, i, ..., value) {
  key <- as.character(i)
  object$assays[[key]] <- value
  object
}

assays <- function(object) {
  object$assays
}

rowVars <- function(x, ...) {
  apply(x, 1L, stats::var)
}

colData <- function(object) {
  object$colData
}
