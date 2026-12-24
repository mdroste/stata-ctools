# cqreg

Quantile regression.

## Overview

`cqreg` estimates quantile regressions using an interior-point solver written in C. See the [published benchmarks](../benchmarks/readme_profile/results.md) for timing comparisons with `qreg`. `absorb()` is currently unsupported; use explicit factor-variable indicators to estimate fixed effects jointly with the slopes.

`fweight`s, `iweight`s and `pweight`s are accepted as in `qreg` (see [Weights](#weights)). Solver and VCE differences are described in the [compatibility table](../COMPATIBILITY.md).

## Syntax

```text
cqreg depvar [indepvars] [if] [in] [weight] [, options]
cqreg [, level(#) display_options]
```

Without `indepvars` the constant-only model is fitted. Typed without a variable list, or through
`estimates replay`, `cqreg` redisplays the last estimates.

## Options

### Model options

| Option | Description |
|--------|-------------|
| `quantile(#)` | Quantile to estimate: a number between 0 and 1 (default 0.5, the median) or a percentage of at least 1 and below 100, so `quantile(25)` is `quantile(.25)` |

### Variance and standard error options

| Option | Description |
|--------|-------------|
| `vce([vcetype] [, vceopts])` | Variance estimation method: `iid` (default; `robust` with `pweight`s), `robust` (or `r`), or `cluster clustvar` (or `qreg`'s `excluster clustvar`). `vceopts` are `qreg`'s density and bandwidth suboptions, e.g. `vce(robust, kernel(gaussian) bofinger)`, `vce(iid, res)`, `vce(, residual)`. `vce(bootstrap)` is not available; use `bootstrap: cqreg ...` or `bsqreg` |
| `denmethod(method)` | Density estimation: `fitted` (default), `residual` or `residuals` (with `vce(iid)` only), or `kernel[(kernel)]`, with `qreg`'s abbreviations (`fit`, `res`, `ker()`); the same as the `vce()` suboptions, with which it must agree |
| `bwmethod(method)` | Bandwidth selection: `hsheather` (default), `bofinger`, or `chamberlain`, or `qreg`'s `hs`, `bo`, `ch` |

### Optimization options

| Option | Description |
|--------|-------------|
| `tolerance(#)` | Convergence tolerance (default: 1e-12) |
| `maxiter(#)` | Maximum IPM iterations (default: 200) |
| `nopreprocess(#)` | With # > 0, turns off the preprocessing of large samples (see [Algorithm](#algorithm)), so that every fit uses all observations. The default is `nopreprocess(0)`; # may not be negative |
| `iterate(#)` | Set the same positive per-solve limit as `maxiter()`. Conflicting limits give error 198. Iteration counts differ from those of `qreg`'s simplex algorithm |
| `wlsiter(#)`, `trace` | `wlsiter()` must be positive and has no effect on the interior-point start. `trace` displays the final log line and coefficients |

Use `cqreg price mpg, wlsiter(3) trace compat(qreg)` to run Stata's simplex
solver with its weighted least-squares starts and per-iteration output.
Use `qreg` syntax on this route, including `vce(excluster id)` for the
original residual cutoff in the units of the outcome. It posts `e(cmd)`
as `qreg`. Use `predict` and replay with `qreg` or `cqreg, compat(qreg)`.
Calling under `version 12` or earlier also uses that estimator, including
its historical standard errors and analytic weights.

The `bayes:` and `mfp:` prefixes check the command name before the estimator
can read any options. Use `qreg` directly with those prefixes. `by:`,
`statsby:`, `stepwise:`, `nestreg:`, `mi estimate:`, `collect:` and
`rolling:` can run the compiled estimator where Stata supports the prefix.

If the solver reaches its iteration limit before converging, encounters a numerical failure, or produces nonfinite results, `cqreg` exits with an error and, as `qreg` does, leaves no estimation results. Refusals before the fit (invalid options, qualifiers, weights or factor-variable values, too few observations) keep the previous results, as in `qreg`. Solver nonconvergence gives error 498 with `iterate()` and 430 otherwise. The limit applies separately to preprocessing solves, retries and auxiliary fits.

### Reporting options

| Option | Description |
|--------|-------------|
| `level(#)` | Confidence level (default 95); as in `qreg`, alpha = 1 - #/100 also enters the Hall-Sheather and Chamberlain bandwidths. On replay it changes only the displayed intervals |
| display options | `qreg`'s estimation display options, such as `cformat()` |
| `nolog` | Hides the iteration log line, `Iteration N:  Sum of abs. weighted deviations = ...` (the interior-point iteration count and the minimized sum, as `qreg`'s last log line); `log` shows it, and `set iterlog off` hides it as in `qreg` |
| `verbose` | Display a timing breakdown after the results |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |

## Examples

```stata
* Basic median regression (default quantile = 0.5)
sysuse auto, clear
cqreg price mpg weight

* 25th percentile regression
cqreg price mpg weight, quantile(0.25)

* 75th percentile with robust standard errors
cqreg price mpg weight, quantile(0.75) vce(robust)

* 90th percentile with clustered standard errors
cqreg price mpg weight, quantile(0.90) vce(cluster foreign)

* Quantile regression with fixed effects
webuse grunfeld, clear
cqreg invest mvalue kstock i.company

* Two-way fixed effects with clustering
cqreg invest mvalue kstock i.company i.year, vce(cluster company)

* Using Bofinger bandwidth
sysuse auto, clear
cqreg price mpg weight, quantile(0.5) bwmethod(bofinger)

* With verbose timing
cqreg price mpg weight, verbose
```

## Algorithm

Quantile regression minimizes:
```
minimize Σᵢ [ q * uᵢ + (1-q) * vᵢ ]
subject to: yᵢ - xᵢ'β = uᵢ - vᵢ, uᵢ ≥ 0, vᵢ ≥ 0
```

where:
- `q` is the quantile (0 < q < 1)
- `uᵢ` represents positive deviations
- `vᵢ` represents negative deviations

In large samples, the problem is first solved on part of the data (Portnoy and Koenker 1997). With at least 400,000 observations and at most about √N/42 coefficients (15 at 400,000 observations, 24 at 1 million, 76 at 10 million), `cqreg` fits a subsample and then solves the problem on the observations near that fit; the result is accepted only if it solves the full problem, and otherwise the band is rebuilt or the full problem is solved. From 200,000 observations, the two auxiliary fits used for the fitted density are found the same way. In all other cases, and with `nopreprocess(1)`, the full problem is solved; both ways solve the same linear program.

## Standard errors

### IID (Default)
Assumes independent and identically distributed errors:
```
V = sparsity² * q*(1-q) * (X'X)⁻¹
```

### Robust
Uses the Powell sandwich estimator for heteroskedasticity-robust inference. As in `qreg`, the
Hessian is inverted with `invsym()`, so directions without density (a level or the constant whose
observations all have zero fitted density) get zero rows in `e(V)`, and `e(df_r)` is N - `e(rank)`.
When the Hessian is singular this way, which coefficient gets the zero row is arbitrary. The standard errors
depend on that choice and can differ from `qreg`'s; `e(rank)` does not. `cqreg` prints a note in that case,
for robust and cluster-robust standard errors.

### Density methods
The sparsity 1/f(0) (or, for robust standard errors, the per-observation densities) is estimated as in `qreg`:

| Method | Description |
|--------|-------------|
| `fitted` | Default. Quantile regressions at q-h and q+h, evaluated at the mean of X (iid) or at each observation (robust) |
| `residual` | Difference quotient of residual percentiles at q±h after dropping the K observations of the linear programming basis; `vce(iid)` only (error 184 otherwise) |
| `kernel[(kernel)]` | Kernel estimate from the residuals with bandwidth min(sd, IQR/1.34)·(Φ⁻¹(q+h) − Φ⁻¹(q−h)); kernels `epanechnikov` (default), `epan2`, `biweight`, `cosine`, `gaussian`, `parzen`, `rectangle`, `triangle` |

### Weights
As in `qreg`, `fweight`s, `iweight`s and `pweight`s are allowed, and the coefficients minimize
the weighted check loss Σᵢ wᵢ ρ_q(rᵢ). `e(sum_adev)`, `e(sum_rdev)` and `e(q_v)` are
weighted (`e(q_v)` is the first value in sort order whose cumulative weight reaches q times the
total), `e(sum_w)` is the sum of the weights, and `e(wtype)` and `e(wexp)` are stored.

- `fweight`: `e(N)`, `e(df_r)` and the bandwidth use the sum of the weights; X'X is
  Σ wᵢ xᵢxᵢ'. The residual method removes one copy of each basis observation.
- `iweight`: `e(N)` and the bandwidth count observations; X'X is Σ wᵢ² xᵢxᵢ'. The residual
  method drops the basis observations.
- `pweight`: fitted as `iweight`s; imply `vce(robust)`. `vce(iid)` and `denmethod(residual)`
  are not allowed (error 404), as with `qreg`'s `vce(iid)` and `vce(, residual)`.

The robust Hessian weights each fitted density or kernel value by wᵢ, the fitted iid sparsity
uses the weighted mean of X, the kernel method uses the weighted mean, standard deviation and
interquartile range of the residuals, and the cluster scores are weighted by wᵢ. Observations
with zero weight are excluded. `qreg` also accepts negative `iweight`s, for which the weighted
check loss is not convex and has no well-defined minimum; `cqreg` does not allow them (error 402).

### Clustered
Cluster-robust standard errors clustered on the specified variable. With a single cluster the
covariance is undefined; as in `qreg`, `cqreg` then posts a zero `e(V)` with `e(rank)` 0, so
`e(df_r)` is N and no standard errors are displayed. The bandwidth is computed from the
observations in the estimation sample. `qreg`'s `vce(excluster)` without `fweight`s counts all
observations in memory instead, so its standard errors differ from `cqreg`'s when `if`, `in` or
missing values leave some out; they agree after `keep if`.

### Zero sparsity
When the dependent variable has a mass point at the fitted quantile, both auxiliary fits of the
fitted method give the same quantile at the mean of X. `qreg` then reports a zero sparsity and a
zero covariance. `cqreg` does the same: it treats a difference below sqrt(epsilon) (in scaled
units of y) as zero, the cutoff `qreg` uses for the robust densities.

### Non-unique optima
`cqreg` checks whether coefficients can change without increasing the
quantile-regression objective. If it finds such a change, it reports a nonunique
solution and sets `e(nonunique)` to 1. The check does not detect every nonunique
solution, so a value of 0 does not establish uniqueness.

### Bandwidth methods

| Method | Description |
|--------|-------------|
| `hsheather` | Hall–Sheather (1988); default |
| `bofinger` | Bofinger (1975) |
| `chamberlain` | Chamberlain (1994) |

The quantile plus and minus the bandwidth must lie between 0 and 1. At extreme
quantiles they may not, above all in small samples, and `cqreg` then exits with
error 498, as `qreg` does. Try another `bwmethod()` or use `bsqreg`.

## Stored results

`cqreg` stores these main results in `e()`. `help cqreg` lists all.

### Scalars

| Result | Description |
|--------|-------------|
| `e(N)` | Number of observations (the sum of the weights with `fweight`s) |
| `e(q)` | Quantile estimated |
| `e(sum_adev)` | Minimized quantile loss |
| `e(sum_rdev)` | Quantile loss of the constant-only model |
| `e(r2_p)` | Pseudo-R², 1 - `e(sum_adev)`/`e(sum_rdev)` |
| `e(sparsity)` | Estimated sparsity (1/f(0)); missing with a robust or cluster VCE, as in `qreg` |
| `e(f_r)` | Estimated density, 1/`e(sparsity)`; missing when `e(sparsity)` is missing or zero |
| `e(nonunique)` | 1 if the check finds other coefficients with the same minimum, 0 if not, missing if it could not be performed |
| `e(bwidth)` | Bandwidth used for sparsity estimation |
| `e(kbwidth)` | Kernel bandwidth (kernel method) |
| `e(iterations)` | Number of IPM iterations of the main fit (with preprocessing, the total over its solves, each limited by `maxiter()`) |
| `e(convcode)` | 0 for a successfully converged fit |
| `e(df_r)` | Residual degrees of freedom, N - `e(rank)` |
| `e(rank)` | Rank of `e(V)`, assessed in the scaled response units |
| `e(df_m)` | Model degrees of freedom |
| `e(N_clust)` | Number of clusters (if clustered) |

### Macros

| Result | Description |
|--------|-------------|
| `e(cmd)` | `cqreg` |
| `e(depvar)` | Dependent variable name |
| `e(vce)` | Variance estimation method |
| `e(vcetype)` | `Robust` with a robust or cluster VCE |
| `e(denmethod)` | Density estimation method |
| `e(kernel)` | Kernel function (kernel method) |
| `e(bwmethod)` | Bandwidth selection method |
| `e(clustvar)` | Cluster variable (if clustered) |
| `e(predict)` | Program used for `predict` |
| `e(basis)` | Hidden, as in `qreg`: observation numbers of the linear programming basis (empty if the solver identified none) |

`e(tolerance)` (hidden) is the solver's `tolerance()`; `qreg`'s simplex posts its own, 1e-10. As
`qreg` does, `cqreg` sets the legacy globals `$S_E_mdf`, `$S_E_tdf`, `$S_E_rd`, `$S_E_nobs`, `$S_E_q`,
`$S_E_rq`, `$S_E_rsd`, `$S_E_msd`, `$S_E_vl`, `$S_E_frc` and `$S_E_cmd` (`cqreg`); `$S_E_vl` lists
the coefficients' names, where `qreg` uses `_rmcoll`'s compact form for factor variables.

### Matrices

| Result | Description |
|--------|-------------|
| `e(b)` | Coefficient vector |
| `e(V)` | Variance-covariance matrix |

## Technical notes

### Fixed effects
`absorb()` returns an error because least-squares partialling does not preserve
quantile loss. Use explicit indicators when the number of groups permits it: they
enter the solver as dense columns, so a few hundred groups take seconds and
several thousand take many minutes or more.

### Scale of the regressors
`cqreg` rescales the data internally; coefficients and `e(V)` are reported in the original
units, and `e(rank)` is determined on the rescaled data. If the range of the data is too wide for
the results to be represented, `cqreg` exits with error 498; rescale the affected variables and
estimate again. With regressors on a very small scale, `qreg` can omit the regressor or exit with
error 2001; `cqreg` still gives the fit when its results can be represented.

### Multiple optima

Different coefficient vectors can minimize the same quantile loss, especially
with indicator regressors. In that case, compare `e(sum_adev)` as well as
coefficients. `e(nonunique) = 1` flags an alternative optimum found by the
solver; a value of 0 does not establish uniqueness.

### Solver
`cqreg` uses the Frisch–Newton interior-point solver.

## References

- Bofinger, E. 1975. Estimation of a density function using order statistics. *Australian Journal of Statistics* 17: 1-7.
- Chamberlain, G. 1994. Quantile regression, censoring, and the structure of wages. In *Advances in Econometrics, Vol. 1: Sixth World Congress*, ed. C. A. Sims, 171-209. Cambridge: Cambridge University Press.
- Koenker, R. 2005. *Quantile Regression*. Cambridge University Press.
- Chernozhukov, V., I. Fernández-Val, and B. Melly. 2020. Fast algorithms for the quantile regression process. *Empirical Economics* 62: 7-33.
- Portnoy, S., and R. Koenker. 1997. The Gaussian hare and the Laplacian tortoise. *Statistical Science* 12: 279-300.
- Hall, P., and S. J. Sheather. 1988. On the distribution of a studentized quantile. *JRSS-B* 50: 381-391.

## See also

- [ctools Overview](../../README.md)
- [creghdfe](creghdfe.md) - Linear regression with HDFE
- Stata's [qreg](https://www.stata.com/manuals/rqreg.pdf) - Native quantile regression
