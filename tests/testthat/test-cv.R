set.seed(4)
X <- matrix(runif(120), 40, 3)
B <- matrix(rnorm(24), 3, 8)
Y <- X %*% B # noise-free and linear, so lmBayes is exact

test_that("mvCV returns one value of each metric per repetition", {
  out <- mvCV(lmBayes, X, Y, nRep = 2, nTrain = 25, nTest = 10, seed = 1, nBasis = 2)
  expect_s3_class(out, "mvBayesCV")
  metrics <- c("rmse", "rSquared", "coverage", "intervalWidth", "intervalScore",
               "crps", "fitTime", "predictTime")
  for (metric in metrics) {
    expect_length(out[[metric]], 2)
    expect_true(all(is.finite(out[[metric]])), label = metric)
  }
})

test_that("mvCV recovers a linear response", {
  out <- mvCV(lmBayes, X, Y, seed = 1, nBasis = 3)
  expect_lt(out$rmse, 1e-8)
  expect_equal(out$rSquared, 1)
})

test_that("mvCV is reproducible with a seed", {
  run <- function() mvCV(lmBayes, X, Y, nRep = 2, seed = 5, nBasis = 2)$rmse
  expect_equal(run(), run())
})

test_that("mvCV supports k folds and empirical truncation errors", {
  out <- mvCV(lmBayes, X, Y, kFolds = 4, nBasis = 2, uqTruncMethod = "empirical")
  expect_length(out$rmse, 4)
})

test_that("mvCV errors follow the scale of the response", {
  run <- function(Y) mvCV(lmBayes, X, Y, seed = 1, nBasis = 2, scale = TRUE)$rmse
  expect_equal(run(1000 * Y), 1000 * run(Y))
})

test_that("mvCV rejects invalid splits", {
  expect_error(mvCV(lmBayes, X, Y, nTrain = 40), "nTrain < nrow")
  expect_error(mvCV(lmBayes, X, Y, nTest = 40), "nTest < nrow")
  expect_error(mvCV(lmBayes, X, Y, nTrain = 35, nTest = 10), "nTrain \\+ nTest")
})

test_that("mvCV supports extremal depth intervals, or says what to install", {
  run <- function() mvCV(lmBayes, X, Y, seed = 1, nBasis = 2, intervalType = "extdepth")
  if (requireNamespace("extdepth", quietly = TRUE)) {
    expect_true(is.finite(run()$coverage))
  } else {
    expect_error(run(), "requires the 'extdepth' package")
  }
})
