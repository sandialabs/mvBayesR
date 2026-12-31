skip_if_not_installed("fdasrvf")

set.seed(1)
tt <- seq(0, 1, length.out = 60)
X <- matrix(runif(60), 30, 2)
Y <- bumps(X, tt)
warpData <- suppressMessages(fdasrvf::time_warping(t(Y), tt))
cases <- expand.grid(
  basisType = c("jfpca", "jfpcah"), srvf = c(FALSE, TRUE), stringsAsFactors = FALSE
)

toFunctions <- function(joint, basis) {
  .sobolElasticWarp(joint, list(basisInfo = basis), basis$basisType)
}

test_that("elastic bases are orthonormal and consistent with their coefficients", {
  for (i in seq_len(nrow(cases))) {
    b <- basisSetupElastic(Y, warpData, cases$basisType[i], nBasis = 4, srvf = cases$srvf[i])
    expect_equal(dim(b$basis), c(4, 120 + cases$srvf[i]))
    expect_equal(b$basis %*% t(b$basis), diag(4))
    expect_equal(sweep(b$YjointElastic, 2, b$Ycenter) %*% t(b$basis), b$coefs,
                 ignore_attr = TRUE)
    expect_equal(getYtrunc(b) + b$truncError, b$YjointElastic, ignore_attr = TRUE)
  }
})

test_that("elastic bases reach the requested propVarExplained", {
  for (basisType in c("jfpca", "jfpcah")) {
    b <- basisSetupElastic(Y, warpData, basisType, propVarExplained = 0.99)
    expect_gte(b$propVarExplained, 0.99)
  }
})

test_that("joint vectors map back to the original functions", {
  for (i in seq_len(nrow(cases))) {
    b <- basisSetupElastic(Y, warpData, cases$basisType[i], srvf = cases$srvf[i])
    expect_lt(relErr(toFunctions(b$YjointElastic, b), Y), 0.03)
  }
})

test_that("the time grid need not be the unit interval", {
  w <- suppressMessages(fdasrvf::time_warping(t(Y), seq(5, 25, length.out = 60)))
  for (srvf in c(FALSE, TRUE)) {
    b <- basisSetupElastic(Y, w, "jfpcah", srvf = srvf)
    expect_lt(relErr(toFunctions(b$YjointElastic, b), Y), 0.03)
  }
})

test_that("the phase weight is near optimal for the truncated basis", {
  for (basisType in c("jfpca", "jfpcah")) {
    b <- basisSetupElastic(Y, warpData, basisType, nBasis = 4)
    best <- relErr(toFunctions(getYtrunc(b), b), Y)
    for (C in c(0.1, 1, 3, 10, 100, 4000)) {
      g <- b$YjointElastic
      g[, 61:120] <- g[, 61:120] * C / b$basisConstruct$C
      s <- svd(sweep(g, 2, colMeans(g)), nu = 4, nv = 4)
      g <- sweep(s$u %*% (s$d[1:4] * t(s$v)), 2, colMeans(g), "+")
      other <- b
      other$basisConstruct$C <- C
      expect_lte(best, 1.05 * relErr(toFunctions(g, other), Y))
    }
  }
})

test_that("the phase weight does not depend on a vertical shift", {
  C <- basisSetupElastic(Y, warpData, nBasis = 4)$basisConstruct$C
  for (shift in c(-1000, 1000)) {
    w <- warpData
    w$f0 <- w$f0 + shift
    w$fn <- w$fn + shift
    expect_equal(basisSetupElastic(Y + shift, w, nBasis = 4)$basisConstruct$C, C,
                 tolerance = 1e-3)
  }
})

test_that("an unsupported elastic basisType raises an error", {
  expect_error(basisSetupElastic(Y, warpData, "pca"), "un-supported basisType")
})

test_that("mvBayesElastic predicts the original functions", {
  for (basisType in c("jfpca", "jfpcah")) {
    fit <- mvBayesElastic(lmBayes, X, Y, warpData, basisType)
    preds <- predict(fit, X)
    expect_equal(dim(preds), c(5, 30, 120))
    expect_lt(relErr(toFunctions(preds[1, , ], fit$basisInfo), Y), 0.3)
  }
})

test_that("idx fits a subset of the aligned functions", {
  fit <- mvBayesElastic(lmBayes, X[1:20, ], Y[1:20, ], warpData, idx = 1:20)
  expect_equal(nrow(fit$basisInfo$coefs), 20)
})

test_that("elastic Sobol' indices are for the original functions", {
  set.seed(2)
  lo <- apply(X, 2, min)
  U <- sapply(1:2, function(j) runif(4000, lo[j], max(X[, j])))
  ref <- apply(bumps(U, tt), 2, var)
  for (i in seq_len(nrow(cases))) {
    fit <- mvBayesElastic(lmBayes, X, Y, warpData, cases$basisType[i], srvf = cases$srvf[i])
    s <- mvSobol(fit, nMC = 512)
    expect_equal(dim(s$firstOrderSobol), c(1, 2, 60))
    expect_equal(dim(s$totalOrderSobol), c(1, 2, 60))
    expect_gt(cor(s$varTotal, ref), 0.9)
  }
})

test_that("elastic Sobol' indices of BASS models do not use the closed form", {
  model <- function(X, y) {
    BASS::bass(X, y, nmcmc = 1000, nburn = 900, thin = 10, verbose = FALSE)
  }
  set.seed(3)
  fit <- mvBayesElastic(model, X, Y, warpData, nBasis = 3, idxSamplesArg = "mcmc.use")
  s <- mvSobol(fit)
  # one index per time point, not per element of the joint vector
  expect_equal(dim(s$firstOrderSobol)[2:3], c(2, 60))
})

test_that("mvCV cross-validates elastic models", {
  for (i in seq_len(nrow(cases))) {
    out <- mvCV(lmBayes, X, Y, kFolds = 3, warpData = warpData,
                basisType = cases$basisType[i], srvf = cases$srvf[i])
    expect_length(out$rmse, 3)
    expect_true(all(out$rSquared > 0.6))
  }
})
