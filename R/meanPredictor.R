#' @title Fast mean prediction, for one input at a time
#'
#' @description For a fitted \code{mvBayes} or \code{mvBayesElastic} model, makes an object whose \code{predict} gives the response at the posterior mean of the basis coefficients. For an elastic basis that is a function on the original time scale, with the alignment undone. The result is a fixed function of the inputs, so it can stand in for a simulator, for example in a calibration.
#' @param object An object of class "mvBayes" or "mvBayesElastic", or a fitted regression model (see details).
#' @param nDraws Number of evenly spaced posterior samples to average over.
#' @param fast If \code{FALSE}, always use the models' ordinary \code{predict}.
#' @param ... Arguments of methods.
#' @details The means of the coefficients come from the models themselves. A regression package can offer a method \code{meanPredictor(object, models, idxSamples, ...)} for the class of its fits. It is called for the first model, \code{models} is the list of all of them, and \code{idxSamples} are the posterior samples to average over, which a model that knows its mean without samples may ignore. It returns an object whose \code{predict(, X)} gives the posterior means at the rows of \code{X}, one column per model, or \code{NULL} if it cannot do that for these models. Models without a method, and those that return \code{NULL}, are asked for those samples with their ordinary \code{predict}, and the samples are averaged.
#'
#' With \code{basisType = "jfpcah"} and \code{srvf = FALSE} the step from the coefficients to the functions is compiled.
#' @return An object of class "mvbMean", see \link{mvbMean}.
#' @seealso \link{mvBayes}, \link{mvBayesElastic}
#' @useDynLib mvBayes, .registration = TRUE
#' @export
#' @examples
#' X = matrix(runif(100), 50)
#' Y = outer(X[, 1], 1:5) + outer(X[, 2]^2, 5:1)
#' fit = mvBayes(BASS::bass, X, Y, nBasis = 2, idxSamplesArg = "mcmc.use", verbose = FALSE)
#' m = meanPredictor(fit)
#' predict(m, X[1:3, ])
meanPredictor = function(object, ...) {
  UseMethod("meanPredictor")
}

#' @export
meanPredictor.default = function(object, ...) {
  return(NULL)
}

#' @rdname meanPredictor
#' @export
meanPredictor.mvBayes = function(object, nDraws = 100, fast = TRUE, ...) {
  info = object$basisInfo
  if (info$basisType == "pns") {
    stop("meanPredictor() works with linear bases, not with 'pns'.")
  }
  models = object$bmList
  n = object$nSamples
  idx = floor(seq(1, n, length.out = min(nDraws, n)) + 0.5)

  mean = args = NULL
  if (fast) {
    mean = meanPredictor(models[[1]], models, idx)
  }
  if (is.null(mean)) {
    mean = models
    args = list()
    name = object$idxSamplesArg
    kind = class(models[[1]])[1]
    if (name %in% names(formals(utils::getS3method("predict", kind)))) {
      args[[name]] = idx
    } else if (length(idx) < n) {
      warning("'", name, "' is not an argument of the bayesModel predict function, so the mean is over all samples. Name it in idxSamplesArg.")
    }
  }

  if (inherits(object, "mvBayesElastic")) {
    bc = info$basisConstruct
    idxF = seq_len(length(bc$time) + bc$srvf)
    basis = list(time = bc$time, f = info$basis[, idxF, drop = FALSE], fmean = info$Ycenter[idxF],
                 w = info$basis[, -idxF, drop = FALSE] / bc$C, wmean = info$Ycenter[-idxF] / bc$C,
                 basisType = info$basisType, srvf = bc$srvf, id = bc$id, mu_psi = bc$mu_psi)
  } else {
    basis = list(basis = info$basis, center = info$Ycenter, scale = info$Yscale)
  }
  out = mvbMean(mean, basis, args)

  if (is.null(args)) {
    return(out)
  }
  x = object$X[1, , drop = FALSE]
  if (!isTRUE(all.equal(.meanCoefs(out, x), .meanCoefs(out, x), tolerance = 1e-10))) {
    warning("predict of '", kind, "' draws new samples at each call, so the prediction is not a fixed function of the inputs.")
  }
  return(out)
}

#' @rdname meanPredictor
#' @export
meanPredictor.mvBayesElastic = function(object, nDraws = 100, fast = TRUE, ...) {
  return(meanPredictor.mvBayes(object, nDraws, fast, ...))
}

#' @title The mean prediction of a fitted mvBayes as an object
#'
#' @description \link{meanPredictor} makes these objects. The constructor is for building one from its parts.
#' @param models An object whose \code{predict(, X)} gives the coefficients, one column per basis component, or a list of fitted models, one per component.
#' @param basis A list. For an elastic basis: \code{time}; \code{f} and \code{fmean}, the basis of the aligned functions (components x time points) and their mean; \code{w} and \code{wmean}, the same for the log-derivatives of the warping functions (for \code{basisType = "jfpcah"}, the default). Any other linear basis: \code{basis} (components x responses), \code{center} and \code{scale}.
#' @param args List of arguments for the models' own \code{predict}, if \code{models} is a list of them.
#' @return An object of class "mvbMean".
#' @export
mvbMean = function(models, basis, args = NULL) {
  out = list(models = models, basis = basis, args = args)
  if (!is.null(basis$time)) {
    out$Af = unname(rbind(basis$f, basis$fmean))
    out$Aw = unname(rbind(basis$w, basis$wmean))
    out$compiled = !isTRUE(basis$srvf) && (is.null(basis$basisType) || basis$basisType == "jfpcah")
  }
  return(structure(out, class = "mvbMean"))
}

#' @rdname mvbMean
#' @param object An object of class "mvbMean".
#' @param Xtest A matrix of inputs, one per row.
#' @param ... Not used.
#' @details \code{predict} returns the responses at the mean coefficients, one row for each row of \code{Xtest}.
#' @export
predict.mvbMean = function(object, Xtest, ...) {
  m = .meanCoefs(object, Xtest)
  b = object$basis
  if (is.null(b$time)) {
    return(t(t(m %*% b$basis) * b$scale + b$center))
  }
  if (object$compiled) {
    return(.Call(C_mvb_curve, m, object$Af, object$Aw, b$time))
  }
  m = cbind(m, 1)
  return(.elasticToFunctions(m %*% object$Af, m %*% object$Aw, b$basisType, b$time, b$srvf, b$id, b$mu_psi))
}

# Mean coefficients at the rows of Xtest, one column per basis component
.meanCoefs = function(object, Xtest) {
  if (is.null(object$args)) {
    return(predict(object$models, Xtest))
  }
  n = nrow(Xtest)
  m = vapply(object$models, function(model) {
    colMeans(matrix(do.call(predict, c(list(model, Xtest), object$args)), ncol = n))
  }, numeric(n))
  return(matrix(m, n))
}
