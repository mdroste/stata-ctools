# Inference validation

User references define the estimators, covariance conventions, and restrictions.
This page records validation methods. Run the corresponding Stata suites
against the release candidate before relying on earlier numerical comparisons.

## Spatial covariance

On test data the slope covariances matched `ols_spatial_HAC` on two-way
demeaned data within 2e-13 and `acreg` with `pfe1()`/`pfe2()` within 1e-12 (relative). The tests compare conventions, kernels, lags, and weights.

For PPML, both reference covariance commands are linear estimators. Tests use
identities and an independent sandwich computation from fitted means:

- A cutoff below every inter-observation distance, with `notime nopanel`,
  gives the robust covariance without its N/(N-1) correction.
- Collocated clusters separated by more than the cutoff give the one-way
  clustered covariance without its G/(G-1) correction.
- An independent Mata computation checks both conventions, kernels, serial
  lags, and analytic, probability, and frequency weights.

Frequency-weight copies share a location, so the first identity becomes the
cluster-by-row covariance for those weights. The uniform spatial kernel can
produce an indefinite covariance; no eigenvalue correction is applied.

See [the test instructions](../../tests/README.md) and
[OLS tests](../../tests/stata/commands/creghdfe/conley.do),
[IV tests](../../tests/stata/commands/civreghdfe/conley.do), and
[PPML cases](../../tests/stata/lib/cases/cppmlhdfe_conley.do) for current checks.
