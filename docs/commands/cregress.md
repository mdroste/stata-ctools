# cregress

Linear regression, as `regress`, and with one absorbed variable, as `areg`.

## Overview

`cregress` fits ordinary least squares in C and posts and displays what `regress` posts and
displays: the same coefficients, covariance matrices, stored results, notes and output layout.
`creg` is its short name, as `reg` is for `regress`.

```stata
sysuse auto, clear
creg price mpg weight i.foreign [aw=trunk], vce(cluster rep78)
```

With one variable in `absorb()` the model and results are `areg`'s. More than one absorbed
variable, or `i.` and `#` terms in `absorb()`, run [creghdfe](creghdfe.md), which follows
`reghdfe`; `cregress` notes that it does.

## Syntax

```text
cregress depvar [indepvars] [if] [in] [weight] [, options]
creg     depvar [indepvars] [if] [in] [weight] [, options]
cregress [, level(#) display_options]
```

`indepvars` may contain factor variables and time-series operators; `depvar` may contain
time-series operators. `aweight`s, `fweight`s, `iweight`s and `pweight`s are accepted as in
`regress`.

## Options

| Option | Description |
|--------|-------------|
| `noconstant`, `hascons`, `tsscons` | As `regress` |
| `absorb(varname)` | Absorb one categorical variable, as `areg`; `noabsorbtest` skips the F test of the absorbed indicators. Not allowed with it (error 198): `noconstant`, `hascons`, `tsscons`, `mse1`, `beta`, `depname()`, `eform()`, `plus`, and `hc2` and `hc3` as options |
| `vce(vcetype)` | `ols`, `robust`, `cluster clustvar1 [clustvar2 ...]` (up to eight variables, also with `absorb()`), `hc2`, `hc3`, `bootstrap`, `jackknife`; `robust`, `cluster()`, `hc2` and `hc3` are also options, read as `regress` reads them |
| `level(#)`, `beta`, `eform(string)`, `depname(varname)`, `noheader`, `notable`, `plus`, `mse1` | As `regress` |
| `clustertable`, `dfci`, `dfpvalues` | With several cluster variables, as `regress`; `clustertable` needs Stata 18 or later |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown |
| `compat(regress)` | Run Stata's `regress`, or `areg` with one variable in `absorb()`; not allowed where `absorb()` runs `creghdfe` (error 198) |

These requests run Stata's own `regress` (or `areg`), with a note: `vce(hac ...)`, more than
eight cluster variables, `vce(hc2 clustvar ...)` and `vce(hc3 clustvar ...)` with or without
`dfadjust`, `dfci` and `dfpvalues` without several cluster variables, `vce(hc2)` or
`vce(hc3)` with `absorb()`, a model with no regressors and `noconstant`, and datasets of more
than 2,147,483,647 observations. The results are then that command's (`e(cmd)` is `regress` or
`areg`).

## Postestimation

`predict` computes `xb`, `stdp`, `residuals` and `scores` from the posted results. Its other
statistics (`hat`, `cooksd`, `rstudent`, ...) and the `estat` subcommands of `regress` refit the
model with `regress` on `e(sample)`, call `regress`'s programs and restore the `cregress`
results. After `absorb()`, `predict` is `areg`'s and the diagnostic `estat` subcommands
(`hettest`, `vif`, ...) are not available, as after `areg`. `margins`, `test`, `lincom`,
`nlcom`, `estimates` and `estat ic`, `summarize` and `vce` work as after `regress`.

For diagnostics that refit the model, generate a weight variable before estimation
if weights depend on random draws or stored results. The fit evaluates a weight
expression once. A diagnostic refit that would redraw the weights or read new
stored results exits with error 198.

## Differences from regress

- `suest` does not accept `cregress` results.
- `dfbeta` and the diagnostic plots (`avplot`, `avplots`, `cprplot`, `acprplot`, `lvr2plot`,
  `rvfplot`, `rvpplot`) exit with error 301; fit the model with `regress`, or with
  `compat(regress)`, for them. `predict, dfbeta()` works.
- Collinear regressors are omitted as `regress` omits them: without factor-variable operators the
  one with the smaller variance goes; with them, the later one. With `absorb()` the later one goes,
  as in `areg`.
- When a group of observations is fitted exactly, the robust covariance is singular in exact
  arithmetic; `e(rank)`, `e(df_m)` and whether `e(F)` is reported can then differ from `regress`.
- A multiway clustered covariance that is not positive semidefinite has its negative eigenvalues
  set to zero, as in `regress`, but in higher precision, so the last digits can differ. `e(rank)` of a
  covariance that is singular in exact arithmetic does not count eigenvalues that are only
  rounding.
- With iweights and several cluster variables, `regress`'s `e(ll)`, `e(ll_0)` and `e(r2_a)` can be
  computed with one observation too few; `cregress` uses `e(N)`.
- After `regress` with several cluster variables, `lincom` uses N - k residual degrees of freedom;
  after `cregress` it uses `e(df_r)`, the fewest clusters less one.
- `e(cmdline)` starts with `cregress`, also after `creg`.
- After a model without factor variables that omits a collinear regressor, `margins` warns that it
  cannot check for estimable functions and reports margins that it marks as not estimable after
  `regress`. It also warns after `absorb()` with factor variables and no omitted term, where every
  margin is estimable.
- A model refused for having one observation (r(2001)) leaves no estimation results; `regress`
  keeps the previous ones. With no observations (r(2000)) neither keeps them; with `absorb()`
  `cregress` usually clears them too, where `areg` keeps them.
- With `absorb()` no data signature is stored, so `predict` with `d` or `xbd` does not notice that
  the data changed after the fit, where after `areg` it stops with r(459).

## Algorithm

Means and cross products are compensated sums over fixed blocks of observations, so results do not
depend on the number of threads. When the fit omits a regressor or the design is ill conditioned,
the cross products are formed again without rounding error, so that the omitted regressors are
those of the exact sums; an ill-conditioned design also gets one step of iterative refinement. The
covariances follow `regress`'s small-sample adjustments, and `areg`'s with `absorb()`. See
`help cregress` for the formulas.

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) times six models on its
20-variable data at 1M, 10M and 25M observations:

| Case | Stata command |
|---|---|
| `regress` | `regress y x1 x2 x3` |
| `regress_robust` | the same with `vce(robust)` |
| `regress_cluster` | the same with `vce(cluster firm)`, 200 observations per cluster |
| `regress_fe` | `regress y x1 x2 x3 i.category i.group`, 104 levels |
| `areg` | `areg y x1 x2 x3, absorb(firm)`, 5,000 levels per million observations |
| `areg_cluster` | the same with `vce(cluster firm)` |

`regress` is itself fast on a few regressors, so the plain and robust models gain least; factor
variables gain more, and clustered errors and an absorbed effect most. On small data there is
little to gain: at 10,000 observations both commands take milliseconds. After each pair, the number
of observations and a coefficient and its standard error are checked against Stata's.

## See also

[creghdfe](creghdfe.md) for more than one absorbed effect, [clogistic](clogistic.md),
[cprobit](cprobit.md).
