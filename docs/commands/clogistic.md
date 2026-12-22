# clogistic

Logistic regression, as `logit`.

## Overview

`clogistic` fits a logistic model in C and posts and displays what `logit` posts and displays: the
same notes, iteration log, coefficients, covariance matrices and stored results. It posts
`e(cmd)` `logit`, so `predict`, `margins`, `estat`, `lroc`, `lsens`, `suest`, `estimates` and
replay treat the results as `logit`'s; `e(ctools_cmd)` records `clogistic`.

```stata
sysuse auto, clear
clogistic foreign mpg weight i.rep78, vce(cluster rep78)
clogistic, or
```

## Syntax

```stata
clogistic depvar [indepvars] [if] [in] [weight] [, options]
clogistic [, display_options]
```

`indepvars` may contain factor variables and time-series operators. `fweight`s, `iweight`s
and `pweight`s are accepted as in `logit`. `by`, `bootstrap`, `jackknife`, `mi estimate`,
`nestreg`, `stepwise` and `svy` are allowed.

## Options

| Option | Description |
|--------|-------------|
| `noconstant`, `offset(varname)`, `asis` | As `logit` |
| `vce(vcetype)` | `oim`, `opg`, `robust`, `cluster clustvar`, `bootstrap`, `jackknife`; `robust` and `cluster()` are also options |
| `level(#)`, `or`, `nocoef`, `noheader`, `notable`, display options | As `logit` |
| `iterate(#)`, `tolerance(#)`, `ltolerance(#)`, `nrtolerance(#)`, `nonrtolerance`, `nolog`, `nowarning` | As `logit` (`ml`'s settings) |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown |
| `compat(logit)` | Run Stata's `logit` |

These requests run Stata's own `logit`, with a note: `from()`, `technique()`, `difficult`,
`constraints()`, `collinear`, `gtolerance()`, `qtolerance()`, `ml`'s trace and tolerance-display
options, `crittype()`, `score()`, clusters in more than one variable, and a time-series
operator on the outcome. So do models where `logit` itself would take another path: a regressor within a factor
of four of `_rmcoll`'s collinearity bound, a negative Hessian `ml` would call not concave, or a
final Hessian too nearly singular for seven digits of the covariance. Datasets of more than
2,147,483,647 observations also run `logit`.

## Postestimation

Everything that works after `logit` works after `clogistic`, through Stata's own programs:
`predict` (`logit_p`), `estat classification`, `gof`, `auc`, `ic`, `summarize` and `vce`
(`logit_estat`), `margins`, `lroc`, `lsens`, `test`, `lincom`, `nlcom`, `suest` and `estimates`.
Typing `clogistic` or `logit` alone replays the results.

## Differences from logit

- `e(cmdline)` starts with `clogistic`, and `e(ctools_cmd)` is added.
- Where `logit`'s last Newton step changes the log likelihood by less than the rounding of its
  terms, `ml`'s step search can take an extra eighth of a step on a rise of rounding; `clogistic`'s
  search treats changes below 64 machine epsilons of the log likelihood as none. The estimates
  then differ by about 1e-7 of a standard error.
- The `(backed up)` marks of the iteration log can differ where the halving is decided by
  rounding (zero tolerances, at the maximum); the values agree.
- With fewer clusters than parameters the clustered covariance is singular in exact
  arithmetic; its rank, and whether the Wald test is reported, are decided by rounding and can
  differ.
- The `bayes:` prefix does not accept `clogistic`.

## Algorithm

Before it estimates, the plugin runs `logit`'s checks as `_rmcoll` runs them: the outcome must
vary; unless `asis`, each regressor (each level's indicator for `i.` terms, the base level
included) is screened in order and a regressor whose values among failures and successes meet a
rule drops the observations it predicts and leaves the model, or ends the fit with r(2000) when
it separates the outcomes; collinear regressors are then omitted in order. Terms other than
`i.v`, `ib#.v` and `ibn.v` (interactions, `c.`, time-series operators on factor variables) are
expanded and checked by `_rmcoll` itself, called as `logit` calls it, and the plugin fits the
terms it keeps. Observations whose
outcome is completely determined (a linear prediction beyond 18 on their own side) enter as
exactly predicted, as in `ml`'s evaluator.

The iteration is `ml`'s Newton-Raphson for `logit`: the constant-only start (less the offset's
mean), Newton steps along the inverse of the negative Hessian, a step halved while it lowers the
log likelihood and otherwise continued by an eighth, a quarter, ... of it while the log
likelihood rises, and `ml`'s stopping rule. Each evaluation is one pass over fixed blocks of rows
for the linear predictor, the log likelihood (a compensated sum, as `ml`'s quad-precision sum),
the gradient and the Hessian; with `i.` indicators the Hessian's cross products are taken by
level, as in [cregress](cregress.md). Block sums are added in a fixed order, so the results do
not depend on the number of threads. The covariance is the inverse of the negative Hessian, of
the outer product of the scores, or the sandwich of the scores (robust and one-way clusters,
with `logit`'s N/(N-1) and G/(G-1)).

Without factor variables, from 250,000 observations times terms, Stata posts `e(sample)` while
the plugin computes (the checks and the sample marker come first), and `ereturn repost` puts the
results in place.

With factor variables, `e(b)` is posted with `buildfvinfo` on a few thousand rows the plugin
picks (every cell among them) in a frame, and `e(sample)` reposted, as `cqreg` and `cppmlhdfe`
do; when that post would not equal the whole sample's, it is made on the whole sample.

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) times four models of a binary
outcome on its 20-variable data at 1M, 10M and 25M observations:

| Case | Stata command |
|---|---|
| `logit` | `logit treat x1 x2 x3 z` |
| `logit_robust` | the same with `vce(robust)` |
| `logit_cluster` | the same with `vce(cluster firm)`, 200 observations per cluster |
| `logit_fe` | `logit treat x1 x2 x3 z i.category i.group`, 104 indicators |

After each pair, the number of observations and a coefficient and its standard error are checked
against Stata's.

## See also

[cprobit](cprobit.md), [cregress](cregress.md).
