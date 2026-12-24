# cprobit

Probit regression, as `probit`.

## Overview

`cprobit` fits a probit model in C and posts and displays what `probit` posts and displays: the
same notes, iteration log, coefficients, covariance matrices and stored results. It posts
`e(cmd)` `probit`, so `predict`, `margins`, `estat`, `lroc`, `lsens`, `suest`, `estimates` and
replay treat the results as `probit`'s; `e(ctools_cmd)` records `cprobit`.

```stata
sysuse auto, clear
cprobit foreign mpg weight i.rep78, vce(cluster rep78)
margins, dydx(mpg)
```

## Syntax

```text
cprobit depvar [indepvars] [if] [in] [weight] [, options]
cprobit [, display_options]
```

`indepvars` may contain factor variables and time-series operators. `fweight`s, `iweight`s
and `pweight`s are accepted as in `probit`. `by`, `bootstrap`, `jackknife`, `mi estimate`,
`nestreg`, `stepwise` and `svy` are allowed.

## Options

| Option | Description |
|--------|-------------|
| `noconstant`, `offset(varname)`, `asis` | As `probit` |
| `vce(vcetype)` | `oim`, `opg`, `robust`, `cluster clustvar`, `bootstrap`, `jackknife`; `robust` and `cluster()` are also options |
| `level(#)`, `nocoef`, `noheader`, `notable`, display options | As `probit` |
| `iterate(#)`, `tolerance(#)`, `ltolerance(#)`, `nrtolerance(#)`, `nonrtolerance`, `nolog`, `nowarning` | As `probit` (`ml`'s settings) |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown |
| `compat(probit)` | Run Stata's `probit` |

These requests run Stata's own `probit`, with a note: `from()`, `technique()`, `difficult`,
`constraints()`, `collinear`, `gtolerance()`, `qtolerance()`, `ml`'s trace and tolerance-display
options, `crittype()`, `score()`, a negative tolerance, and a time-series operator on the outcome.
So do datasets of more than 2,147,483,647 observations, a cluster variable with a single value, a
regressor listed twice, and models where `probit` itself would take another path: a regressor within a
factor of four of `_rmcoll`'s collinearity bound, a negative Hessian `ml` would call not concave, or a
final Hessian too nearly singular for seven digits of the covariance. The results are then
`probit`'s own, without `e(ctools_cmd)`.

As in `probit`, `vce(cluster)` takes one variable; more give error 198.

## Postestimation

Everything that works after `probit` works after `cprobit`, through Stata's own programs:
`predict` (`probit_p`), `estat classification`, `gof`, `auc`, `ic`, `summarize` and `vce`
(`probit_estat`), `margins`, `lroc`, `lsens`, `test`, `lincom`, `nlcom`, `suest` and `estimates`.
Typing `cprobit` or `probit` alone replays the results.

## Differences from probit

- `e(cmdline)` starts with `cprobit`, and `e(ctools_cmd)` is added.
- Where `probit`'s last Newton step changes the log likelihood by less than the rounding of its
  terms, `ml`'s step search can take an extra eighth of a step on a rise of rounding; `cprobit`'s
  search treats changes below 64 machine epsilons of the log likelihood as none. The estimates
  then differ by about 1e-7 of a standard error.
- An observation far on the wrong side (a linear prediction beyond 6 against its outcome)
  enters with its exact log likelihood and derivatives. `probit` bounds them, so with such an
  outlier its estimates differ from the maximum of the likelihood, and it may stop with r(430)
  where `cprobit` converges.
- The `(backed up)` marks of the iteration log can differ where the halving is decided by
  rounding (zero tolerances, at the maximum); the values agree.
- With fewer clusters than parameters the clustered covariance is singular in exact
  arithmetic; its rank, and whether the Wald test is reported, are decided by rounding and can
  differ.
- An `if` or a weight that names stored results (`r()`, `s()`, `e()`, `_b[]`, `_se[]`) uses the
  results as they were when the command was called. `probit` itself loses some of them before it
  reads them: `r()` in an `if` when a weight, `vce()`, `robust`, `cluster()` or `technique()` is
  given (`if x < r(mean)` is then `if x < .`), `s()`, and any result in a weight. With
  `vce(bootstrap)` and `vce(jackknife)` `cprobit` loses `r()` too, as `probit` does.
- The `bayes:` prefix does not accept `cprobit`.

## Algorithm

Before it estimates, the plugin runs `probit`'s checks as `_rmcoll` runs them: the outcome must
vary; unless `asis`, each regressor (each level's indicator for `i.` terms, the base level
included) is screened in order and a regressor whose values among failures and successes meet a
rule drops the observations it predicts and leaves the model, or ends the fit with r(2000) when
it separates the outcomes; collinear regressors are then omitted in order. Terms other than
`i.v`, `ib#.v` and `ibn.v` (interactions, `c.`, time-series operators on factor variables) are
expanded and checked by `_rmcoll` itself, called as `probit` calls it, and the plugin fits the
terms it keeps. Observations whose
outcome is completely determined (a linear prediction beyond 6 on their own side) enter as
exactly predicted, as in `ml`'s evaluator.

The iteration is `ml`'s Newton-Raphson for `probit`: the constant-only start (less the offset's
mean), Newton steps along the inverse of the negative Hessian, a step halved while it lowers the
log likelihood and otherwise continued by an eighth, a quarter, ... of it while the log
likelihood rises, and `ml`'s stopping rule. Each evaluation is one pass over fixed blocks of rows
for the linear predictor, the log likelihood (a compensated sum, as `ml`'s quad-precision sum),
the gradient and the Hessian; with `i.` indicators the Hessian's cross products are taken by
level. Block sums are added in a fixed order, so the results do not depend on the number of threads. The covariance is the inverse of the negative Hessian, of
the outer product of the scores, or the sandwich of the scores (robust and one-way clusters,
with `probit`'s N/(N-1) and G/(G-1)).

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) times two models of a binary
outcome on its 20-variable data at 1M, 10M and 25M observations:

| Case | Stata command |
|---|---|
| `probit` | `probit treat x1 x2 x3 z` |
| `probit_cluster` | the same with `vce(cluster firm)`, 200 observations per cluster |

After each pair, the number of observations and a coefficient and its standard error are checked
against Stata's.

## See also

[clogistic](clogistic.md), [cregress](cregress.md).
