
# mvBayes (development version)

* New `meanPredictor()`: the response at the posterior mean of the basis
  coefficients, fast enough for one input at a time inside a calibration. For
  elastic bases it returns functions on the original time scale, with a compiled
  step from coefficients to functions, so the package now has C code. Regression
  packages can offer a fast mean of their own through a method for this generic;
  others are used through their `predict`.

# mvBayes 1.3.0

* `mvSobol()` for elastic models now undoes the alignment correctly: it applies
  the inverse warping functions, uses the Karcher mean as base point for `jfpca`,
  centers after the nonlinear map, and no longer uses the closed form for BASS
  models. Previous elastic Sobol' indices were wrong.
* `basisSetupElastic()` chooses the phase weight `C` by the error of the truncated
  reconstruction. The previous choice was arbitrary, and invalid for negative
  responses.
* `basisType = "jfpcah"` now reaches the requested `propVarExplained`.
* Documented `intervalType` in `mvCV()` and declared `matrixStats` as a suggested
  package. `intervalType = "extdepth"` now computes extremal depth internally, so the
  `extdepth` package is no longer needed, and identical posterior samples are allowed.
* Added tests for the elastic bases, `mvCV()` and `mvSobol()`.

# mvBayes 1.2.3
* bugfixes

# mvBayes 1.2.2
* bugfixes for unidimensional parameters and responses

# mvBayes 1.2.1
* Added a `NEWS.md` file to track changes to the package.
