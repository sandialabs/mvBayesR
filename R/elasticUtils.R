# Internal helpers for the joint amplitude/phase bases (jfpca, jfpcah).
#
# A joint vector stacks the aligned function (or, if srvf, its SRVF and the
# signed square root of its value at index id) and C times a linearized warping
# function: gam_to_h(gam) for jfpcah, or the shooting vector from the Karcher
# mean mu_psi for jfpca.

# Map the amplitude (Fmat) and unweighted phase (W) blocks, one row per
# function, to functions on the original time scale.
.elasticToFunctions = function(Fmat, W, basisType, time, srvf, id = NULL, mu_psi = NULL) {
  M = length(time)
  t01 = (time - time[1]) / (time[M] - time[1])
  out = matrix(0, nrow(Fmat), M)
  for (i in seq_len(nrow(Fmat))) {
    if (srvf) {
      q = Fmat[i, 1:M]
      f0 = Fmat[i, M + 1]
      fPrime = q * abs(q)
      fn = c(0, cumsum(diff(time) * (fPrime[-1] + fPrime[-M]) / 2))
      fn = fn - fn[id] + sign(f0) * f0^2
    } else {
      fn = Fmat[i, ]
    }

    if (basisType == "jfpcah") {
      slope = exp(W[i, ] - max(W[i, ]))
    } else {
      # exponential map at mu_psi, where the shooting vectors were computed
      v = W[i, ]
      vNorm = sqrt(sum((v[-1]^2 + v[-M]^2) / 2) / (M - 1))
      slope = (cos(vNorm) * mu_psi + sin(vNorm) / max(vNorm, .Machine$double.eps) * v)^2
    }
    # keep the warping function strictly increasing, so it can be inverted
    slope = pmax(slope, 1e-8 * max(slope))
    gam = c(0, cumsum((slope[-1] + slope[-M]) / 2))
    gam = gam / gam[M]

    # fn(s) = f(gam(s)), so f is fn interpolated from the points gam(s)
    out[i, ] = approx(gam, fn, xout = t01, rule = 2)$y
  }
  return(out)
}

# Phase weight C minimizing the error, in the original function space, of the
# reconstruction of Y from a truncated basis. (Without truncation the
# reconstruction does not depend on C.)
.chooseElasticC = function(Fmat, W, Y, nBasis, propVarExplained, ...) {
  muF = colMeans(Fmat)
  muW = colMeans(W)
  Fc = sweep(Fmat, 2, muF)
  Wc = sweep(W, 2, muW)
  if (sum(Wc^2) <= .Machine$double.eps * length(W) || sum(Fc^2) == 0) {
    return(1) # no phase or no amplitude variability
  }

  # start from the weight giving amplitude and phase equal total variance
  C0 = sqrt(sum(Fc^2) / sum(Wc^2))
  if (is.null(nBasis)) {
    d2 = svd(cbind(Fc, C0 * Wc), nu = 0, nv = 0)$d^2
    nBasis = which(cumsum(d2) >= propVarExplained * sum(d2))[1]
    if (is.na(nBasis)) {
      nBasis = length(d2)
    }
  }

  idxF = seq_len(ncol(Fmat))
  truncErr = function(logC) {
    s = svd(cbind(Fc, exp(logC) * Wc))
    k = seq_len(min(nBasis, length(s$d)))
    g = s$u[, k, drop = FALSE] %*% (s$d[k] * t(s$v[, k, drop = FALSE]))
    Yhat = .elasticToFunctions(sweep(g[, idxF, drop = FALSE], 2, muF, "+"),
                               sweep(g[, -idxF, drop = FALSE] / exp(logC), 2, muW, "+"),
                               ...)
    return(mean((Yhat - Y)^2))
  }

  # the error can have several local minima: scan, then refine the best
  logC = log(C0) + seq(-log(10), log(10), length.out = 9)
  err = sapply(logC, truncErr)
  j = which.min(err)
  opt = optimize(truncErr, logC[c(max(j - 1, 1), min(j + 1, 9))], tol = 0.02)
  return(exp(if (opt$objective <= err[j]) opt$minimum else logC[j]))
}
