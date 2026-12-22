# cregress

Linear regression, as `regress`, and with one absorbed variable, as `areg`. Experimental.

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

```stata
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
| `absorb(varname)` | Absorb one categorical variable, as `areg`; `noabsorbtest` skips the F test of the absorbed indicators |
| `vce(vcetype)` | `ols`, `robust`, `cluster clustvar1 [clustvar2 ...]` (up to eight variables, also with `absorb()`), `hc2`, `hc3`, `bootstrap`, `jackknife`; `robust`, `cluster()`, `hc2` and `hc3` are also options, read as `regress` reads them |
| `level(#)`, `beta`, `eform(string)`, `depname(varname)`, `noheader`, `notable`, `plus`, `mse1` | As `regress` |
| `clustertable`, `dfci`, `dfpvalues` | With several cluster variables, as `regress` |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown |
| `compat(regress)` | Run Stata's `regress` |

These requests run Stata's own `regress` (or `areg`), with a note: `vce(hac ...)`, more than
eight cluster variables, `vce(hc2 clustvar ...)` and `vce(hc3 clustvar ...)` with or without
`dfadjust`, `dfci` and `dfpvalues` without several cluster variables, and `vce(hc2)` or
`vce(hc3)` with `absorb()`.
Datasets of more than 2,147,483,647 observations also run `regress`.

## Postestimation

`predict` computes `xb`, `stdp`, `residuals` and `scores` from the posted results. Its other
statistics (`hat`, `cooksd`, `rstudent`, ...) and `estat hettest`, `imtest`, `ovtest`,
`szroeter`, `vif` and `esize` refit the model with `regress` on `e(sample)`, call `regress`'s
programs and restore the `cregress` results. `margins`, `test`, `lincom` and `estimates` work as
after `regress`; `suest` does not accept `cregress` results.

## Differences from regress

- Collinear regressors are omitted as `regress` omits them: without factor-variable operators the
  one with the smaller variance goes; with them, the later one.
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
- After a model that omits a continuous regressor, `margins` notes that it cannot check for
  estimable functions and reports margins that `regress` marks as not estimable; likewise after
  `absorb()` with factor variables and no omitted term (where every margin is estimable).
- A model refused for having one observation (r(2001)) leaves no estimation results; `regress`
  keeps the previous ones.

## Algorithm

The plugin reads each variable once and builds `i.f` indicators from `f`. With a constant,
columns are centered at their weighted means; means and cross products are compensated sums
over fixed blocks of rows, so results do not depend on the number of threads. Each sum is split
over four interleaved chains, which the processor runs two to a vector register. The cross
products are first summed in plain double over runs of 16 rows per chain, each run's total added
without rounding error (an error of at most a few dozen units of rounding of each element's scale,
in practice far less); when the sweep omits a regressor or a variance inflation exceeds 1e6, they
are formed again with every product and addition error-free, so the omitted regressors are those
of the exact sums. The robust, HC2, HC3 and clustered covariances take their meat from the fast
sums. The centered design is written over the loaded data where a variable feeds one column only.
Without `absorb()`, the cross products of `i.f` indicators are formed
from counts and sums by level of `f`, one pass per factor rather than one per pair of columns, and
their leverages (`hc2`, `hc3`) and clustered scores by level too. Ill-conditioned designs get one
step of iterative refinement. Robust, HC2, HC3 and clustered covariances follow `regress`'s
small-sample adjustments, and `areg`'s with `absorb()`.

Clusters in several variables (`src/cregress/cregress_cluster.c`) need the clustered middle matrix
of every combination of them, each times its own `G / (G - 1)`. Combinations with the same groups
cancel exactly and are not computed. When the finest combination has at most one cell for four
rows, its cells' scores are summed in one pass and every other combination adds up cells.
Otherwise the rows alone in their cell (all of them in a panel clustered by unit and period) take
one weighted cross product, as the robust covariance does, and only the rows that share a cell are
grouped. A bit per possible cell finds them, and numbers cells without a sort, while there are at
most eight bits per row; beyond that, hash tables over rows dealt into cache-sized partitions do.
A variable with many clusters is summed over such partitions too. `tests/c/estimators/cregress_cluster.c`
compares every arrangement with the definition. Negative eigenvalues are only looked for when a
Cholesky factorization shows the covariance not to be clearly positive definite, and the small and
negative ones are then computed again in double-double, since a covariance's variances often differ
by many orders of magnitude.

Stata's own passes over the data are kept to the one that posts `e(sample)`. The plugin drops
the rows with missing values as it loads (and, without `if`, `in` or `by:`, writes the sample
marker and applies the weight rules itself), so `marksample` does not read the model's variables
first. The previous results are released before the marker is made, since posting a new
`e(sample)` while the old one is held rewrites the data; this is skipped when `regress` could
still refuse the model with them kept. Factor-variable information, including the matrix
`margins` checks estimability against, is posted in a small frame holding a few thousand rows
the plugin picks (every level among them) and is checked against the fit's omitted columns
before `e(sample)` is reposted.

Without factor variables (and without `hascons`), the `e(sample)` post overlaps the fit when
the fit has at least 250,000 loaded row-columns (observations times columns); below that, the
extra plugin call and the repost cost more than the overlap hides, and the fit runs as before. A
first plugin call reads the data, writes the sample marker and leaves the computation running on
a thread of its own. Stata posts `e(sample)` with placeholders for `e(b)` and `e(V)`, a second
call waits for the fit, and `ereturn repost` puts the results in place. Every read and write of
the data happens in the first call. A failure in the second call, or Break between the two,
leaves no results, as an error does without the overlap. The models with factor variables stay
sequential: their estimability information needs the fit's names before `e(sample)` is posted.
With `verbose` the post has a row of its own, and the time the plugin computed during it is
subtracted ("Overlap with the plugin"), so the plugin and Stata totals still add up to the wall
clock.

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) times six models on its
20-variable data at 1M, 10M and 25M observations:

| Case | Stata command |
|---|---|
| `regress` | `regress y x1 x2 x3` |
| `regress_robust` | the same with `vce(robust)` |
| `regress_cluster` | the same with `vce(cluster firm)`, 200 observations per cluster |
| `regress_fe` | `regress y x1 x2 x3 i.category i.group`, 104 indicators |
| `areg` | `areg y x1 x2 x3, absorb(firm)`, 5,000 levels per million observations |
| `areg_cluster` | the same with `vce(cluster firm)` |

`regress` is itself fast on a few regressors, so the plain and robust models gain least; factor
variables gain more, and clustered errors and an absorbed effect most. On small data there is
little to gain: at 10,000 observations both commands take milliseconds. After each pair, the number
of observations and a coefficient and its standard error are checked against Stata's.

## See also

[creghdfe](creghdfe.md) for more than one absorbed effect, [clogistic](clogistic.md),
[cprobit](cprobit.md).
