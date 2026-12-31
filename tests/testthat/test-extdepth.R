test_that("extremalDepth orders nested curves from the outside in", {
  # Constant curves: the outermost pair is least deep, the middle one deepest
  x <- matrix(c(-2, -1, 0, 1, 2), nrow = 5, ncol = 4)
  expect_equal(extremalDepth(x), c(2, 4, 5, 4, 2) / 5)
  expect_equal(extremalDepth(x[, 1, drop = FALSE]), c(2, 4, 5, 4, 2) / 5)
})

test_that("extremalDepth compares the full depth distribution", {
  # Rows 1, 2 and 5 are each most extreme at one point, so only the higher depth
  # levels separate them
  x <- cbind(c(5, 3, 1, 2, 4), c(3, 5, 1, 2, 4), c(3, 2, 1, 4, 5))
  d <- extremalDepth(x)
  expect_equal(d, c(4, 3, 1, 5, 2) / 5)
})

test_that("extremalDepth gives duplicates equal depth and ignores row order", {
  set.seed(1)
  x <- matrix(rnorm(50 * 8), 50)
  x[2, ] <- x[1, ]
  d <- extremalDepth(x)
  expect_equal(d[1], d[2])
  perm <- sample(50)
  expect_equal(extremalDepth(x[perm, ]), d[perm])
  expect_equal(extremalDepth(x[rep(1, 5), ]), rep(1, 5))
})

test_that("extremalDepth rejects missing values", {
  expect_error(extremalDepth(matrix(c(1, NA, 2, 3), 2)), "missing values")
})

test_that("evaluateExtdepthCoverage drops the most extreme curves", {
  # 21 constant curves at -10, ..., 10; alpha = 0.1 drops the outermost pair
  preds <- array(rep(-10:10, 2 * 3), c(21, 2, 3))
  Ytest <- rbind(c(0, 0, 0), c(0, 9.5, 0))
  out <- evaluateExtdepthCoverage(preds, Ytest, alpha = 0.1)
  expect_equal(out$lower, matrix(-9, 2, 3))
  expect_equal(out$upper, matrix(9, 2, 3))
  expect_equal(out$simultaneousCoverage, 0.5)
  expect_equal(out$intervalWidths, c(18, 18))
})
