# meanPredictor() against predict()

# A model with a fast mean, which it refuses for two inputs
fastLm <- function(X, y, ...) {
  out <- lmBayes(X, y, ...)
  class(out) <- c("fastLm", class(out))
  out
}
meanPredictor.fastLm <- function(object, models, idxSamples, ...) {
  if (length(object$beta) == 3) return(NULL)
  structure(list(beta = sapply(models, function(m) m$beta)), class = "fastLmMean")
}
predict.fastLmMean <- function(object, newdata, ...) cbind(1, newdata) %*% object$beta
registerS3method("meanPredictor", "fastLm", meanPredictor.fastLm, asNamespace("mvBayes"))
registerS3method("predict", "fastLm", predict.lmBayes)
registerS3method("predict", "fastLmMean", predict.fastLmMean)

set.seed(1)
tt <- seq(0, 1, length.out = 60)
X <- matrix(runif(90), 30)
Y <- bumps(X, tt)
x <- matrix(runif(15), 5)

test_that("a linear basis gives the mean of predict()", {
  for (model in list(lmBayes, fastLm)) for (j in list(1:2, 1:3)) {
    fit <- mvBayes(model, X[, j], Y, nBasis = 4, scale = TRUE)
    want <- apply(predict(fit, x[, j], idxSamples = c(1, 3, 5)), 2:3, mean)
    m <- meanPredictor(fit, 3)
    expect_equal(predict(m, x[, j]), want, tolerance = 1e-12)
    expect_equal(is.null(m$args), identical(model, fastLm) && length(j) == 3)
    expect_equal(predict(meanPredictor(fit, 3, fast = FALSE), x[, j]), want, tolerance = 1e-12)
    expect_equal(predict(m, x[2, j, drop = FALSE]), want[2, , drop = FALSE], tolerance = 1e-12)
  }
})

test_that("an elastic basis gives functions on the original time scale", {
  skip_if_not_installed("fdasrvf")
  time <- seq(2, 9, length.out = 60)
  capture.output(w <- fdasrvf::time_warping(t(Y), time))
  for (type in c("jfpcah", "jfpca")) for (srvf in c(FALSE, TRUE)) {
    fit <- mvBayesElastic(lmBayes, X, Y, warpData = w, basisType = type, nBasis = 4, srvf = srvf)
    joint <- apply(predict(fit, x), 2:3, mean)
    bc <- fit$basisInfo$basisConstruct
    i <- seq_len(60 + srvf)
    want <- mvBayes:::.elasticToFunctions(joint[, i], joint[, -i] / bc$C, type, time, srvf, bc$id, bc$mu_psi)
    m <- meanPredictor(fit)
    expect_equal(m$compiled, type == "jfpcah" && !srvf)
    expect_equal(predict(m, x), want, tolerance = 1e-10)
  }
})

test_that("the compiled curve is that of the R code", { # also with warps so steep that their slopes are limited
  set.seed(4)
  time <- seq(-1, 3, length.out = 80)
  R <- function(n, m, s = 1) matrix(rnorm(n * m, sd = s), n)
  for (steep in c(1, 8, 40)) {
    b <- list(time = time, f = R(3, 80), fmean = rnorm(80), w = R(3, 80, steep / 3), wmean = rnorm(80))
    M <- R(6, 3)
    m <- mvbMean(structure(list(beta = rbind(0, diag(3))), class = "fastLmMean"), b)
    want <- mvBayes:::.elasticToFunctions(cbind(M, 1) %*% m$Af, cbind(M, 1) %*% m$Aw, "jfpcah", time, FALSE)
    expect_lt(max(abs(predict(m, M) - want)), 1e-6) # almost vertical pieces magnify rounding
  }
})

test_that("models that cannot give a fixed mean of some samples warn", {
  fit <- mvBayes(lmBayes, X, Y, nBasis = 2, idxSamplesArg = "other")
  expect_warning(meanPredictor(fit, 2), "not an argument")
  noisy <- function(X, y) structure(unclass(lmBayes(X, y)), class = "noisyLm")
  registerS3method("predict", "noisyLm", function(object, Xtest, idxSamples = "default", ...) {
    predict.lmBayes(object, Xtest, idxSamples) + rnorm(1)
  })
  expect_warning(meanPredictor(mvBayes(noisy, X, Y, nBasis = 2)), "new samples at each call")
  expect_null(meanPredictor(lm(1:3 ~ 1)))
})
