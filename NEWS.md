# extr 1.2.0

## Confidence intervals

* The w-z method now uses 48-point Gauss-Legendre quadrature to invert
  the noncentral t distribution. This improves numerical accuracy for large
  noncentrality parameters, including cases with very small extinction
  probabilities.
* If the extinction probability fails to decrease along the usual diagonal,
  the interval now spans the range over the admissible part of the rectangle
  defined by the marginal confidence limits. This prevents reversed bounds.
  The upper limit is 1 if the rectangle reaches the boundary where w + z = 0.
  Coverage remains approximate.

## Computation and display

* The three probability scales share one set of marginal confidence limits.
* Printing an object returned by `ext_di()` now uses the stored point estimate
  and confidence limits. The `digits` argument still controls display precision.
* When the estimated variance is zero, `ext_di()` now reports the same
  variance error whether `qq_plot` is `TRUE` or `FALSE`.
* The public arguments, result fields and variance estimators are unchanged.

## Documentation

* Updated the references to Hakoyama (2026) in the help and on the package
  website to cite the published article in *Methods in Ecology and Evolution*.

# extr 1.1.1 (2026-06-09)

## Changes in 1.1.1

* Updated the package citation to the published article in *Methods in Ecology and Evolution*.
* Added examples for irregularly spaced observation times and missing observations in `ext_di()`.
* Clarified the distinction between the default ML method and the OEAR method for irregular or mildly incomplete time series.

# extr 1.1.0 (2026-03-14)

## Changes in 1.1.0
- Added `method = "oear"` to `ext_di()`, allowing extinction probability estimates and associated confidence intervals to be computed using an observation-error-and-autocovariance-robust (OEAR) plug-in variance estimate.
- Implemented the OEAR variance estimator using HAC long-run variance estimation with AR(1) pre-whitening and a Bartlett kernel.
- Added OEAR diagnostics (`rho_tilde_pw` and `j`) to the returned object and printed output.
- Updated method-specific output: for `method = "naive"`, output includes `Variance` and `aic`; for `method = "oear"`, output includes `Process variance (OEAR)`, reports `aic` as `NA`, and reports `lower_cl_s` and `upper_cl_s` using a chi-square-based pragmatic plug-in approximation.

# extr 1.0.0 (2025-09-15)

## Up to 0.9.0
- Core extinction-risk estimator `ext_di` for density-independent (drifted Wiener) models.
- Includes MLEs of growth rate and environmental variance from irregular time series.
- Includes point estimate of extinction probability.
- Includes confidence intervals for extinction probability (w-z method) with near-nominal coverage.
- Includes optional QQ-plot diagnostic.

## Changes in 1.0.0
- Numerical stability and range:
  - Adaptive probability representation on G, log G, and log(1-G).
  - Uses complement form when G is near 0 or 1 to maintain numerical accuracy.
  - Log-scale representation extends safe range down to symbolic exp(-DBL_MAX).
  - Probabilities near 0 or 1 are displayed as `10^-*` or `1-10^-*`.
- Printed output:
  - Printed precision is configurable via `options("extr.digits")`.
