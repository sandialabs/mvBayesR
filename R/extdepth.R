# Extremal depth of each row of x (nSamples x nMV) with respect to all rows
# (Narisetty and Nair, 2016). Curves are ordered by their pointwise depths, from
# the lowest depth up; a curve's extremal depth is the proportion of curves that
# are at most as deep. Tied curves have equal depth.
extremalDepth <- function(x) {
  if (anyNA(x)) {
    stop("Extremal depth cannot be computed with missing values.")
  }
  n <- nrow(x)

  # Pointwise depth, up to scaling: -|#below - #above|
  pointwise <- apply(x, 2L, function(v) {
    below <- rank(v, ties.method = "min") - 1
    above <- n - rank(v, ties.method = "max")
    -abs(below - above)
  })
  pointwise <- matrix(pointwise, nrow = n)

  # Comparing depth distributions from the lowest level up is the same as
  # comparing the sorted pointwise depths lexicographically.
  sorted <- matrix(apply(pointwise, 1L, sort), nrow = n, byrow = TRUE)
  ord <- do.call(order, lapply(seq_len(ncol(sorted)), function(j) sorted[, j]))
  sorted <- sorted[ord, , drop = FALSE]

  isNew <- c(TRUE, rowSums(sorted[-1L, , drop = FALSE] !=
                             sorted[-n, , drop = FALSE]) > 0)
  group <- cumsum(isNew)

  depth <- numeric(n)
  depth[ord] <- cumsum(tabulate(group))[group] / n
  depth
}

evaluateExtdepthCoverage <- function(preds, Ytest, alpha = 0.05) {
  # preds: nSamples x nTest x nMV array
  # Ytest: nTest x nMV matrix

  if (!is.array(preds) || length(dim(preds)) != 3L) {
    stop("preds must be a 3D array with dimensions nSamples x nTest x nMV.")
  }
  
  if (!is.matrix(Ytest)) {
    stop("Ytest must be a matrix with dimensions nTest x nMV.")
  }
  
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha < 0 || alpha >= 1) {
    stop("alpha must be a single numeric value in [0, 1).")
  }
  
  nSamples <- dim(preds)[1]
  nTest <- dim(preds)[2]
  nMV <- dim(preds)[3]
  
  stopifnot(nrow(Ytest) == nTest)
  stopifnot(ncol(Ytest) == nMV)
  
  covered <- logical(nTest)
  intervalWidths <- numeric(nTest)
  
  lowerMat <- matrix(NA_real_, nrow = nTest, ncol = nMV)
  upperMat <- matrix(NA_real_, nrow = nTest, ncol = nMV)
  
  useMatrixStats <- requireNamespace("matrixStats", quietly = TRUE)
  
  for (i in seq_len(nTest)) {
    # predsIdx: nSamples x nMV
    predsIdx <- matrix(
      preds[, i, , drop = FALSE],
      nrow = nSamples,
      ncol = nMV
    )
    
    eDepths <- extremalDepth(predsIdx)
    
    keep <- eDepths > alpha
    
    if (!any(keep)) {
      stop(
        paste0(
          "No posterior predictive samples retained in central region ",
          "for test function ", i, ". Consider using a smaller alpha."
        )
      )
    }
    
    retainedPreds <- predsIdx[keep, , drop = FALSE]
    
    if (useMatrixStats) {
      lower <- matrixStats::colMins(retainedPreds)
      upper <- matrixStats::colMaxs(retainedPreds)
    } else {
      lower <- apply(retainedPreds, 2L, min)
      upper <- apply(retainedPreds, 2L, max)
    }
    
    lowerMat[i, ] <- lower
    upperMat[i, ] <- upper
    
    insideBand <- Ytest[i, ] >= lower & Ytest[i, ] <= upper
    
    covered[i] <- all(insideBand)
    intervalWidths[i] <- mean(upper - lower)
  }
  
  list(
    coverageTarget = 1 - alpha,
    simultaneousCoverage = mean(covered),
    intervalWidths = intervalWidths,
    lower = lowerMat,
    upper = upperMat
  )
}
