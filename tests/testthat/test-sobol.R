set.seed(6)
X <- matrix(runif(100), 50, 2)
B <- rbind(c(1, 2, 0, 1), c(1, 0, 3, -1))
Y <- X %*% B

test_that("mvSobol matches the indices of a linear response", {
  fit <- mvBayes(lmBayes, X, Y, nBasis = 2)
  s <- mvSobol(fit, nMC = 2^12)
  # inputs are sampled uniformly over their observed range
  expected <- B^2 * apply(X, 2, function(x) diff(range(x))^2 / 12)
  expect_s3_class(s, "sobol")
  expect_equal(s$firstOrderSobol[1, , ], expected, tolerance = 0.05)
  # no interactions, so total and first-order indices agree
  expect_equal(s$totalOrderSobol[1, , ], expected, tolerance = 0.05)
  expect_equal(s$varTotal, colSums(expected), tolerance = 0.05)
})

test_that("mvSobol checks its arguments", {
  fit <- mvBayes(lmBayes, X, Y, nBasis = 2)
  expect_error(mvSobol(list()), "must be of class")
  expect_error(mvSobol(fit, nMC = 1), "single number")
  expect_error(mvSobol(fit, nMC = 16, idxSamples = "first"), "idxSamples")
})
