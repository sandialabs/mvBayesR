# Deterministic linear "Bayesian" model: every posterior draw is the
# least-squares fit, so predictions can be checked against known answers.
lmBayes <- function(X, y, nDraws = 5, ...) {
  fit <- lm.fit(cbind(1, as.matrix(X)), y)
  structure(
    list(
      beta = fit$coefficients,
      samples = list(residSD = rep(sqrt(mean(fit$residuals^2)), nDraws))
    ),
    class = "lmBayes"
  )
}

predict.lmBayes <- function(object, Xtest, idxSamples = "default", ...) {
  nDraws <- length(object$samples$residSD)
  if (is.numeric(idxSamples)) {
    nDraws <- length(idxSamples)
  }
  mu <- drop(cbind(1, as.matrix(Xtest)) %*% object$beta)
  matrix(mu, nDraws, length(mu), byrow = TRUE)
}

registerS3method("predict", "lmBayes", predict.lmBayes)

# Bumps whose height and location depend on the inputs
bumps <- function(X, tt) {
  t(sapply(seq_len(nrow(X)), function(i) {
    (1 + X[i, 2]) * exp(-(tt - 0.35 - 0.3 * X[i, 1])^2 / (2 * 0.09^2))
  }))
}

relErr <- function(Yhat, Y) {
  sqrt(mean((Yhat - Y)^2) / mean(sweep(Y, 2, colMeans(Y))^2))
}
