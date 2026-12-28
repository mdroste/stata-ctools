# civreghdfe

Instrumental variables regression with high-dimensional fixed effects.

## Overview

`civreghdfe` estimates instrumental variables models in C, with optional absorbed fixed effects. It defaults to two-stage least squares (2SLS) and also supports LIML, Fuller LIML, k-class, two-step GMM, and continuously updated GMM.

## Syntax

```text
civreghdfe depvar [([endogvars] = instruments)] [exogvars] [if] [in] [weight] [, absorb(varlist) options]
civreghdfe [, first ffirst rf sfirst dropfirst droprf dropsfirst level(#) noheader nofooter ///
              eform(string) plus noomitted vsquish noemptycells baselevels allbaselevels nowildtable]
civreghdfe, version
```

Omit the estimator option for 2SLS. Typing `2sls` as an option gives error
198. Omitting the parenthesized instrument specification fits OLS. Without
endogenous variables, as in `(= z)`, the command fits OLS and tests the
excluded instruments `z` (Sargan or Hansen), as `ivreg2` does.

The second syntax replays a compiled fit. Use `first`, `rf` or `sfirst`
to display equations stored by `savefirst`, `saverf` or `savesfirst`,
respectively. `ffirst` displays the summary in `e(first)`. The three
`drop*` options discard the corresponding stored equations. The replay
displays a message in place of results that were not stored. It accepts
only the options shown above. For instance, `coeflegend` works at estimation
and gives error 198 on replay. Replay with `by:` gives error 601, and
replay after an unrelated estimation command gives error 301.

## Options

This page lists the main options and stored results. `help civreghdfe` lists all.

### Main options

| Option | Description |
|--------|-------------|
| `absorb(varlist)` | Categorical fixed effects to absorb (optional). Heterogeneous slopes are specified as in reghdfe (`id#c.x`, `id##c.x`, `id##c.(x z)`, up to ten intercepts and slopes in the compiled fit) and are not allowed with `vce(bootstrap)`, `fevce()` or `wildbootstrap()` |
| `absorb(newvar=absvar ...)`, `absorb(..., savefe)` | Save named effects in `newvar` and unnamed effects in `__hdfe#__` with `savefe`. The names must be new and distinct from all other outputs. Saving effects or mobility groups requires an absorbed intercept. The first effect with an intercept includes the constant. The command recovers the coefficients of partialled controls before computing the effects. See [Prediction](#prediction) for the distinction between a saved effect and `predict, d` |

### Variance and standard error options

| Option | Description |
|--------|-------------|
| `vce(vcetype)` | `unadjusted` or `ols`, `robust` or `r`, `cluster clustvar`, or `cluster clustvar1 clustvar2`. The compiled fit rejects `vce(un)`, `vce(rob)` and `vce(conventional)` |
| `vce(conley #, latitude(var) longitude(var) [conleyopts])` | Conley spatial HAC standard errors with a cutoff of `#` km (a ctools addition; below) |
| `robust`, `cluster(varlist)` | Aliases for `vce(robust)` and `vce(cluster varlist)` |
| `bw(#)` | Kernel bandwidth: AC standard errors, or HAC with `robust` (data must be `tsset`); `bw(auto)` selects it (Newey-West 1994, time series only) |
| `kernel(string)` | Kernel for `bw()`: `bartlett` (default), `parzen`, `qs`, `truncated`, `thann`, `thamm` (Tukey-Hamming), `dan` (Daniell), `ten` (Tent). `help civreghdfe` lists the other accepted names; no other abbreviations work |
| `center` | Centered moments in the robust, cluster and kernel S matrix |
| `dkraay(#)` | Driscoll-Kraay standard errors with bandwidth `#` (tsset panel data) |
| `kiefer` | Kiefer standard errors: within-panel autocorrelation (tsset panel data) |
| `vce(bootstrap [, bootopts])` | Pairs bootstrap standard errors (see below) |
| `fevce(bootstrap [, feopts])` | Bootstrap standard errors of the saved fixed effects (below) |
| `wildbootstrap[(wildopts)]` | Wild restricted efficient (WRE) bootstrap p-values and confidence intervals (below) |
| `nowildtable` | Suppress the wild bootstrap table |

All three bootstraps keep base levels and omitted terms in `e(b)` and
`e(V)`, even with `partial()`. Each rejects explicit `bvclean`, `psd0`
and `psda` with error 198. None supports heterogeneous slopes in `absorb()`,
`b0()`, `smatrix()` or `wmatrix()`.

`vce(bootstrap)` resamples observations, or clusters with `cluster()`, within
`strata()` if given, and posts what `vce(bootstrap)` posts after official
commands (`estat bootstrap` works; z-based inference, no `e(df_r)`, a Wald
chi2 test in the header). Each replicate re-estimates the model with the
chosen estimator after dropping its own singletons, partialling out the
fixed effects and `partial()` again and applying the fit's collinearity rules;
a replicate whose omitted regressors or instruments differ from the full
sample's is missing. The `bootopts` are `creghdfe`'s: `reps()`, `seed()`,
`cluster()`, `strata()`, `draws(stata|fast)` (default `stata`), `mse`, `level()`, `nodots`,
`dots()`; `mse` and `level()` behave as in creghdfe.

`vce(bootstrap)` uses a base VCE for the identification and
overidentification statistics, the first-stage and reduced-form regressions,
and the moment covariance S of `gmm2s` and `cue`: the cluster-robust VCE on the
bootstrap's `cluster()` variable, or else the robust VCE. The fit's covariance
under the base VCE is stored in `e(V_modelbased)`. In `gmm2s` and `cue`
replicates, each drawn copy of a cluster is treated as a separate cluster (as
with `idcluster()`). With `draws(stata)` and the same seed, the results equal
those of bootstrapping `ivreghdfe` on the drawn, expanded data. Weights are
allowed: aweights and pweights weight the resampled observations; without
`cluster()`, fweights are resampled as the observations they represent (with
`draws(stata)`, as `bsample` draws them on the expanded data). `saving()` saves
the replicates as `bootstrap` does. `vce(bootstrap)` is not allowed with
`bw()`, `kernel()`, `dkraay()` or `kiefer`. To resample panels, use `cluster()`.

`fevce(bootstrap)` requires saved effects (`savefe` or `newvar=`). Each
replicate recovers the fixed effects with the original normalization. The
standard error of `__hdfe#__` is saved in `__fese#__`, and that of `newvar` in
`newvar_se`. `sestub()`, `nreps`, `ci` and `dse()` work as in `creghdfe`, also
with `partial()`. With two or more absorbed effects, individual effects
depend on the normalization. `dse()` gives standard errors for their sum,
which is invariant to that normalization.

To bootstrap both coefficients and effects, put the design and any
`saving()` request in `vce()`. For example,
`vce(bootstrap, reps(999) seed(1)) fevce(bootstrap)` uses the same
999 draws for both. If `fevce()` repeats any of `reps()`, `seed()`,
`cluster()`, `strata()` or `draws()`, all five settings must agree,
including defaults. Repeating just `reps(999)` in this example gives
error 198 because the seeds differ. Repeated `level()`, `mse` and
progress display settings must also agree.

Without `vce(bootstrap)`, `fevce()` leaves `e(V)` unchanged. In this case
`gmm2s` and `cue` require a robust or one-way cluster VCE.

`wildbootstrap` adds bootstrap p-values for H0: b = 0 and confidence intervals
by test inversion for the endogenous and exogenous coefficients; the analytic
results are not changed. It is the wild restricted efficient bootstrap of
Davidson and MacKinnon (2010), as `boottest` computes it: the restricted
structural equation is estimated by LIML, the first stage regresses the
endogenous regressors on the instruments and that residual, and each
replication perturbs both residuals by the same weight and re-estimates the
model with the command's estimator (2SLS, LIML, Fuller, k-class) and its robust
or cluster-robust standard error. `nonull` bootstraps from the unrestricted
LIML fit (WUE). The `wildopts` are those of `creghdfe`. With the same `seed()`,
the p-values equal those of `boottest` after `ivreg2` with the absorbed effects
as dummy variables (`boottest` after `ivreghdfe` with `absorb()` gives a
different WRE statistic). `boottest` does not take `fuller()` or `kclass()`.
Effects nested in the bootstrap clusters add little computing time. `partial()`
variables remain regressors in the bootstrap model. `wildbootstrap` requires
at least one endogenous regressor and either `vce(robust)` or one-way
`vce(cluster clustvar)`. It excludes `gmm2s`, `cue`, kernel VCEs and
`vce(bootstrap)`. It can be combined with `fevce(bootstrap)`.

#### Conley standard errors

`vce(conley #, latitude(var) longitude(var) [conleyopts])` allows correlation
between observations up to `#` km apart (coordinates in degrees) and, with
`lagcutoff()`, within a panel unit over time (Conley 1999). `ivreghdfe` and
`ivreg2` have no such option. The word may be abbreviated to `conl`, in any case.
The `conleyopts` are those
of [creghdfe](creghdfe.md#conley-standard-errors): `distcutoff(#)`, `time()`,
`panel()` (or `id()`), `notime`, `nopanel`, `lagcutoff(#)`, `bartlett`,
`acreg`, `lagdistcutoff(#)` and `hac`, with its two conventions: by default
the weights of Hsiang's (2010) `ols_spatial_HAC`, which `reg2hdfespatial`
calls, and with `acreg` those of `acreg` (Colella et al. 2019).
With the `tsset`/`xtset` time variable (no `time()`) the time values are divided by its delta, so that
`lagcutoff()` and `lagdistcutoff()` count periods (weekly dates with `delta(7)`: `lagcutoff(2)` is two weeks;
`e(conley_tdelta)` holds the delta when it is not 1); with `time()` they are in the units of that variable, as
in both references. Longitudes are not wrapped at +/-180: two points on either side of the date line are as
far apart as their longitudes say (as in both references).

The covariance is the robust sandwich of the IV estimator with the Conley meat:
the scores are the projected regressors P_Z X (after the absorbed effects and
`partial()` are partialled out) times the structural residuals, and the bread
is `vce(robust)`'s ((X'P_Z X)^-1 for 2SLS; the k-class matrix for `liml`,
`fuller()` and `kclass()`, or with `coviv` the 2SLS one). No small-sample
factor is applied, also with `small` or `absorb()`; they still give t and F
inference, with `e(df_r)` as for `vce(robust)`. (`acreg`'s `small` multiplies V
by (N-1)/(N-K) G/(G-1), G the inverse of the share of pairs with nonzero weight;
`civreghdfe` does not.) With `acreg`, whose V keeps the lower triangle of an
asymmetric product, the triangle is taken in `e(b)`'s order (endogenous, then
exogenous regressors, then the constant), `acreg`'s own. On test data the 2SLS
covariance matched a pairwise computation of `ols_spatial_HAC`'s weights and
`acreg` 2SLS (with and without `pfe1()`/`pfe2()`; with absorbed effects, the
coefficients other than `acreg`'s constant) within 1e-14, relative.

Only `e(V)` is Conley's: the identification, weak-identification and
overidentification statistics, the endogeneity and C tests, the first-stage F
statistics, `e(S)` and `e(df_r)` are those of `vce(robust)`, and a note under
the table says so. The first-stage and reduced-form regressions (`first`,
`savefirst`, `rf`, `saverf`) are fitted with `vce(conley)` too. Not allowed with
`vce(conley)`: `gmm2s`, `cue`, `b0()`, `smatrix()`, `wmatrix()`, `center`,
`sfirst`, `savesfirst`, `bw()`, `kernel()`, `dkraay()`, `kiefer`, `dofminus()`,
`fevce()` and `wildbootstrap()` (error 198). Observations with missing
coordinates, time or panel are left out; with fweights the copies of an
observation share its location and are correlated with each other (as in
`acreg`).

### Estimation options

| Option | Description |
|--------|-------------|
| `tolerance(#)` | Fixed-effect solver convergence tolerance (default: 1e-8) |
| `maxiter(#)` | Maximum solver iterations, default 16,000. `iterate()` is a synonym. A dot sets the cap to 2,147,483,646. A limit below 1,000 selects reghdfe's alternating projections |
| `liml`, `fuller(#)`, `kclass(#)` | [LIML and k-class estimators](#liml-and-k-class-estimators). A positive `fuller(#)` applies Fuller's correction, also with `liml` |
| `gmm2s`, `cue` | Two-step or continuously updated GMM. If the CUE search has not converged after 100 iterations, the command prints a warning and posts the last estimates without an error; `maxiter()` and `tolerance()` do not apply to it |
| `b0(matrix)` | Evaluate the CUE objective, covariance and residual statistics at supplied coefficients. Implies `noid` |
| `wmatrix(matrix)`, `smatrix(matrix)` | `ivreg2`'s user-supplied weighting matrix W (the `gmmw` model; first step of `gmm2s`) and covariance matrix S |
| `partial(varlist)` | Partial out the listed exogenous regressors. `fwl()` is a synonym. `_cons` partials out the constant without `absorb()` or `noconstant`. `_all` selects all included exogenous regressors. Implies `bvclean` except with `vce(bootstrap)`, `fevce()` or `wildbootstrap` |
| `psd0`, `psda` | Make the moment covariance S positive semidefinite (negative eigenvalues set to 0, or to their absolute values), as in `ivreg2`; not with the bootstraps |
| `tvar()`, `ivar()` | `ivreg2`'s time and panel variables: they must be the `tsset` ones (error 5 otherwise, as in `ivreg2`) |
| `bvclean` | `e(b)` and `e(V)` without base levels and omitted terms (factor levels named as `ivreg2` names them, e.g. `1bn.a`); not with the bootstraps |
| `fvall`, `fvsep`, `useqr` | Choose `compat(ivreg2)` or `compat(ivreghdfe)` for the corresponding expansion and factorization rules. The compiled fit keeps its own expansion and solver and reports this choice |
| `nocollin` | Skip `ivreg2`'s collinearity checks of the variables |
| `keepsingletons` | Keep singleton groups of the absorbed effects |
| `dofadjustments(list)` | Absorbed degrees of freedom, as in `reghdfe`: `all` (default), `none`, `firstpair`, `pairwise`, `clusters`, `continuous`; see [creghdfe](creghdfe.md) |
| `dofminus(#)`, `sdofminus(#)` | Subtract the integer # (default 0) from the residual degrees of freedom, or only in the small-sample covariance multiplier |
| `groupvar(newvar)` | `reghdfe`'s mobility group of the first two absorbed effects on `e(sample)` (with two or more effects) |
| `technique()`, `transform()`, `acceleration()` | With `absorb()`, `technique(map)` runs alternating projections. Choose `symmetric_kaczmarz` (default), `kaczmarz` or `cimmino` with `transform()` and `cg` (default), `sd`, `aitken` or `none` with `acceleration()`. The same settings apply to first-stage and reduced-form refits |
| `preconditioner()` | Applies to `technique(lsmr)` and `technique(lsqr)` through the installed `ivreghdfe`. Specified alone, selects MAP, which has no preconditioner |
| `prune`, `poolsize()`, `nosample`, `nowarn` | Accepted without changing the compiled fit. `nosample` still sets `e(sample)` as in `ivreghdfe` |
| `compat(ivreghdfe)` | Run the installed `ivreghdfe` for the entire fit, including its rank decisions and inference. Use it with `absorb()` for `fastregress` and the reference `poolsize()` |
| `compat(ivreg2)` | Run the installed `ivreg2` for an unabsorbed fit, with its own prediction and replay |
| `orthog()`, `endogtest()`, `redundant()` | Instrument orthogonality (excluded or included instruments), regressor endogeneity, and instrument redundancy tests |
| `residuals(newvar)`, `residuals2` | Save structural residuals in `newvar` or, with `residuals2`, in `_reghdfe_resid` (replacing it if present) |
| `noreturn` | Save requested residuals and leave the previous estimates in `e()`. The command exits before recovering fixed effects, creating `groupvar()` or running bootstrap replications |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |

### Reporting options

| Option | Description |
|--------|-------------|
| `first` | Report the first-stage regressions and `ivreg2`'s first-stage statistics |
| `ffirst` | Report `ivreg2`'s first-stage summary: F, Sanderson-Windmeijer, identification and Anderson-Rubin/Stock-Wright statistics |
| `sfirst` | Report the first-stage and reduced-form regressions as one system; `savesfirst`, `savesfprefix()` store it. Each equation retains base and omitted terms in `e(b)` and `e(V)` unless `bvclean` applies. `e(S)` is on the estimated coordinates |
| `savefirst`, `saverf` | Store the first-stage and reduced-form regressions. `savefprefix()`, `saverfprefix()` and `savesfprefix()` imply `savefirst`, `saverf` and `savesfirst`, respectively |
| `verbose`, `verbose(#)` | Display a timing breakdown after the results (`verbose(#)` with # > 0) |
| `timeit` | Display the timing breakdown |
| `small` (`sm`) | Use small-sample adjustments |
| `noheader` (`nohe`), `nofooter` (`nofo`) | Hide the header or footer without changing the stored results. Requested first-stage and reduced-form displays are separate |
| `noid` | Omit the underidentification and weak identification tests from the footer and suppress the [corresponding stored results](#stored-results). The `ffirst` summary can show missing values and a warning about identification degrees of freedom |

### Weights

The command accepts `aweight`s, `fweight`s and `pweight`s. It accepts
nonnegative `iweight`s only without `absorb()` and with a homoskedastic VCE.
Negative `iweight`s give error 402. Combining `iweight`s with `absorb()`,
`robust`, `cluster()`, `gmm2s` or kernels gives error 101. For `iweight`s,
`e(N)`, residual degrees of freedom and identification diagnostics use the
integer part of the weight sum. Fuller's correction uses the unrounded sum.

## Examples

```stata
* Basic IV regression with one endogenous variable
webuse nlswork, clear
civreghdfe ln_wage (tenure = union) age ttl_exp, absorb(idcode)

* Multiple endogenous variables
civreghdfe ln_wage (tenure hours = union south) age, absorb(idcode year)

* With robust standard errors
civreghdfe ln_wage (tenure = union) age, absorb(idcode) vce(robust)

* With clustered standard errors
civreghdfe ln_wage (tenure = union) age, absorb(idcode year) vce(cluster idcode)

* Kernel-based standard errors (the data must be tsset; nlswork is xtset idcode year)
civreghdfe ln_wage (tenure = union) age, absorb(idcode) bw(2)            // AC
civreghdfe ln_wage (tenure = union) age, absorb(idcode) bw(2) robust     // HAC
civreghdfe ln_wage (tenure = union) age, absorb(idcode) dkraay(2)        // Driscoll-Kraay
civreghdfe ln_wage (tenure = union) age, absorb(idcode) kiefer

* Display first-stage statistics
civreghdfe ln_wage (tenure = union wks_ue) age, absorb(idcode) first

* With weights
civreghdfe ln_wage (tenure = union) age [aw=hours], absorb(idcode)

* Verbose timing output
civreghdfe ln_wage (tenure = union) age, absorb(idcode) verbose
```

The following templates require your own panel data. The Conley examples
use a county panel declared with `xtset county year` and coordinates in degrees.

```stata template
* Conley standard errors within 500 km and up to two years apart
civreghdfe y (x = z1 z2) w, absorb(county year) vce(conley 500, latitude(lat) longitude(lon) lagcutoff(2))
* Use acreg's conventions
civreghdfe y (x = z1 z2) w, absorb(county year) vce(conley 500, lat(lat) lon(lon) lag(2) bartlett acreg)

* Firm panel with three absorbed effects
civreghdfe y (x1 = z1 z2) x2 x3, absorb(firm year industry)
```

## Syntax details

The endogenous variables and their instruments are specified in parentheses:
```
(endogenous_vars = excluded_instruments)
```

- **endogenous_vars**: Variables treated as endogenous (instrumented)
- **excluded_instruments**: Instruments not included in the structural equation
- **exogvars**: Exogenous regressors (included in both stages)

The full instrument set consists of the excluded instruments plus all exogenous regressors.

## Algorithm

The estimation sample and transformations are common to both stages of 2SLS.

### Transform the variables

Absorb the fixed effects from the outcome, regressors and instruments.
Then partial out any controls listed in `partial()`. For weighted fits,
use the estimation weights for both projections and multiply each remaining
row by the square root of its weight.

Let `A` contain the retained included exogenous regressors, including a
constant if one remains. Let `X` contain the endogenous regressors and
`A`, and let `Z` contain the excluded instruments and `A`.

### Two-stage least squares

Regress each endogenous variable on `Z`. In the second stage regress the
outcome on these fitted values and `A`. With `P_Z` the projection onto
the columns of `Z`, the coefficient vector is
```
β = (X'P_Z X)⁻¹ X'P_Z y.
```

Compute the structural residuals using the observed endogenous regressors
after transformation. Use these residuals for the chosen covariance estimator.

### LIML and k-class estimators

Let `Y` contain the outcome and the endogenous regressors. Write `M_A` and
`M_Z` for the residual makers associated with `A` and `Z`. If `A` is empty,
`M_A` is the identity. LIML sets `k = λ`, the smallest root of

```
det(Y' M_A Y − λ Y' M_Z Y) = 0.
```

With exact identification, `λ = 1`. Fuller's estimator applies the same
correction in exactly identified and overidentified models,

```
k = λ − α / (N_eff − L).
```

Here `L = e(rankzz)` counts the retained columns of `Z`. `N_eff` counts
retained observations for unweighted fits, `aweight`s and `pweight`s.
For `fweight`s and `iweight`s it is the sum of the retained weights.
The command rejects `α > N_eff − L` with error 198.

The command ignores `fuller(0)`. A negative parameter alone selects
unmodified LIML. Adding `liml` to a positive `fuller()` changes nothing, as in
`ivreg2`, while adding it to negative `fuller()` gives error 198. A positive `kclass()` supplies k directly.
With `liml kclass(#)` and a positive value, the fit is labeled LIML and
`e(lambda)` is missing. `kclass(1)` gives 2SLS and `kclass(0)` is ignored.
A k above 1 so large that X'(I - kM_Z)X is not positive definite gives error
198; `ivreg2` reports such a fit with zero standard errors.

In this example `partial(weight)` removes the regressor `weight` and the constant
from `Z`. Two instruments remain, so `fuller(1)` subtracts 1/72 from λ.

```stata
sysuse auto, clear
civreghdfe price (mpg = length turn) weight, partial(weight) fuller(1)
display e(K_iv) "  " e(rankzz)
assert reldif(e(kclass), e(lambda) - 1/(e(N) - e(rankzz))) < 1e-12
```

## First-stage statistics

`first` shows each first-stage regression and the summary. `ffirst` shows
the summary alone. For each retained endogenous regressor, the F test asks
whether the retained excluded instruments have jointly zero coefficients
conditional on the included controls. Regress that variable on `A` and on
`Z` using the same sample, weights and transformations. The partial R² is
`pr2 = 1 − RSS_Z / RSS_A`, where each RSS is the residual sum of squares
from the corresponding regression.

With independent homoskedastic errors the usual first-stage F is
`(pr2 / (1 − pr2)) × (df_r / df)`. Robust, clustered, kernel and
probability-weighted fits use a finite-sample-adjusted Wald test with
the applicable first-stage covariance. Conley uses the robust test.
The pairs bootstrap uses the robust test, or the cluster-robust test
when resampling clusters.

Read `df` and `df_r` from `e(first)`. The numerator counts retained
excluded instruments. With clustering, the denominator is G − 1, where G
is the smaller count under two-way clustering or the number of time periods
for Driscoll–Kraay. The structural equation's `e(df_r)` can differ or be absent.

In the following example the F statistic falls from 1.0714 to 0.7922 when
the covariance changes. Partial R² stays at 0.0297. `nofooter` retains
`e(idstat)` and `e(widstat)`. The last fit uses `noid`, so `ereturn list`
shows `e(cd_f)` and `e(F_first1)` but omits `e(idstat)` and `e(widstat)`.

```stata
sysuse auto, clear
civreghdfe price (mpg = length turn) weight, ffirst nofooter
display e(F_first1) "  " e(partial_r2_1)
display e(idstat) "  " e(widstat)
civreghdfe price (mpg = length turn) weight, ffirst vce(robust) nofooter
display e(F_first1) "  " e(partial_r2_1)
civreghdfe price (mpg = length turn) weight, vce(robust) noid
ereturn list
```

## Variance-covariance estimation

| VCE Type | Description |
|----------|-------------|
| `unadjusted` or `ols` | Standard VCE assuming homoskedasticity |
| `robust` or `r` | Heteroskedasticity-robust covariance |
| `cluster clustvar` | Cluster-robust, clustered on `clustvar` |
| `cluster clustvar1 clustvar2` | Two-way cluster-robust (Cameron-Gelbach-Miller; small-sample factor from the smaller dimension) |
| `bw(#)` | AC: autocorrelation-consistent, conditionally homoskedastic |
| `bw(#) robust` | HAC: heteroskedasticity- and autocorrelation-consistent |
| `dkraay(#)` or `cluster(timevar) bw(#)` | Driscoll-Kraay: time-period clusters with a kernel over periods |
| `cluster(panelvar timevar) bw(#)` | Two-way clustering on panel and time with the kernel over time |
| `kiefer` | Truncated kernel over the whole panel (AC; HAC with pweights) |
| `conley #, latitude() longitude()` | Conley spatial HAC: pairs up to `#` km apart (and serial correlation with `lagcutoff()`), no small-sample factor |

The kernel-based estimators follow `ivreg2`:

- The data must be `tsset` (error 111 otherwise); `dkraay` and `kiefer` need both panel and time variables (error 5).
- Kernel lags are differences of the time variable within panels, so gaps and unbalanced panels are handled as by `ivreg2`'s lag operators, and the panel structure does not depend on `absorb()`.
- `kernel()` requires `bw()` (error 102), and fweights are not allowed with a kernel (error 101).
- A kernel with clustering must cluster on the time variable, or on panel and time.
- The bandwidth may not exceed the time span of the sample.
- All of `ivreg2`'s kernels are available. As in `ivreg2`, `e(kernel)` is "Danielle" for the Daniell kernel, and the Quadratic Spectral, Daniell and Tent kernels use every lag up to the time span.
- `bw(auto)` is Newey and West's (1994) selection from the first-step residuals, as in `ivreg2`. It works with the Bartlett, Parzen and Quadratic Spectral kernels (others get bw=1 with a warning) and with time series only (error 198 with panel data), and is not allowed with LIML, k-class or `b0()`. The chosen bandwidth is stored in `e(bw)`, and the choice is described in `e(bwchoice)`.
- `center` centers the moments of the robust, cluster and kernel S as `ivreg2` does. The 2SLS variances change only with aweights or pweights, because otherwise the 2SLS moments are orthogonal to the mean. As in `ivreg2`, the identification statistics are not centered.

The J statistic, the `orthog()` C statistic, the `endogtest()` statistic and
the `gmm2s` and `cue` weighting matrices use the moment covariance S for the
chosen VCE. If S is rank deficient, for example with fewer clusters than
instruments, the J, C and endogeneity statistics are missing and `gmm2s`
and `cue` exit with error 506.

The underidentification test asks whether the excluded instruments have
enough rank to identify all endogenous coefficients conditional on the
controls. Rejecting underidentification does not establish instrument
strength or exogeneity. The usual homoskedastic diagnostics are the Anderson
LM and Cragg–Donald Wald F. The robust and clustered diagnostics use the
Kleibergen–Paap rk LM and Wald F when available. Stock–Yogo critical values
apply to the Cragg–Donald statistic under independent homoskedastic errors.
They are read from the library installed with `ivreg2` or `ivreghdfe`. Without
either, the output has only the maximal IV size values for 2SLS with one
endogenous regressor and one to three excluded instruments, or two endogenous
regressors and three.

With a kernel VCE, the identification and redundancy statistics and the
model re-estimated for `endogtest()` use the Bartlett kernel regardless of
`kernel()`. With `kiefer` they use the independent homoskedastic formulas,
or the heteroskedasticity-robust formulas with probability weights.

## Prediction

After a compiled fit, `predict, xb` uses the observed regressors and the
coefficients in `e(b)`. It omits absorbed effects and partialled controls.
`stdp` gives the standard error of this prediction. If the command partialled
out terms without `absorb()`, only `residuals` is available.

Save the structural residual `r` during estimation with `residuals(r)` or
`residuals2`. Keep this variable, whose name is in `e(resid)`, under the same
name for `xbd`, `d` and `dresiduals` and for `residuals` with absorbed effects.
Saving fixed effects alone is insufficient. `score` is a synonym for `residuals`.
`suest` is refused after `civreghdfe` (error 322), as after `ivreg2`.

| Prediction | Value with absorbed effects |
|---|---|
| `residuals` | Saved residual `r` on `e(sample)` |
| `xbd` | `y − r` on `e(sample)`, including absorbed effects and any partialled controls |
| `d` | `y − xb − r`, normally missing outside `e(sample)`. Includes the fitted contribution of partialled controls as well as the absorbed effects |
| `dresiduals` | `y − xb`. The saved variable must exist, but its values are unused. This prediction can be defined outside `e(sample)` |

```stata
sysuse auto, clear
civreghdfe price (weight = length) mpg, absorb(foreign) residuals(price_resid)
predict double fitted if e(sample), xbd
predict double residual if e(sample), residuals
```

Use named effects or `savefe` to recover the effects separately. For a
heterogeneous slope, multiply the saved slope coefficient by its covariate.
Here the difference between `d` and the saved effect `f` is the fitted
contribution of `weight` in the model that reports its coefficient.

```stata
sysuse auto, clear
civreghdfe price (mpg = length) weight, absorb(foreign)
generate double wt_fit = _b[weight] * weight
civreghdfe price (mpg = length) weight, absorb(f=foreign) partial(weight) residuals(r)
predict double d, d
assert reldif(d - f, wt_fit) < 1e-10 if e(sample)
```

Without `absorb()`, `predict, residuals` computes the residual even outside
`e(sample)` and requires no saved variable. When `e(partial_ct)` is positive,
the command regresses `y − xb` on the partialled terms using the estimation
sample and original weights. It returns the residual from this regression.
Keep the inputs to `e(wexp)` unchanged. Store random draws or results from
earlier commands in a weight variable before fitting, since prediction
rejects expressions that would recompute them. To use `ivreg2_p`'s
unweighted auxiliary projection, specify `predict double ref, residuals compat(ivreg2)`.
This leaves the structural coefficients unchanged.

## Stored results

The results below refer to compiled fits. `noreturn` leaves the previous
estimates in place. `nofooter` changes only the display.

With `noid` or `b0()`, the command omits `e(idstat)`, `e(iddf)`, `e(idp)`,
`e(cdf)`, `e(widstat)`, `e(kp_f)`, `e(rkf)`, `e(cd)`, `e(ccev)` and
`e(cdev)`. The separate `e(cd_f)`, first-stage F statistics and
overidentification results remain available for IV fits.

### Scalars

| Result | Description |
|--------|-------------|
| `e(N)` | Retained observations, the sum of frequency weights or the integer part of the sum of importance weights |
| `e(df_r)` | Structural residual degrees of freedom with `small` or `absorb()`. Omitted with `vce(bootstrap)` |
| `e(chi2)`, `e(p)` | Wald test of the regressors (with `vce(bootstrap)`, in place of `e(F)`) |
| `e(N_reps)`, `e(N_misreps)` | Bootstrap replicates, and those incomplete (with `vce(bootstrap)`) |
| `e(fe_N_reps)`, `e(fe_split_reps)`, `e(fe_norm_warning)`, `e(fe_level)` | As `creghdfe` (with `fevce(bootstrap)`) |
| `e(wb_reps)`, `e(wb_misreps)`, `e(wb_enumerated)`, `e(wb_N_clust)`, `e(wb_level)` | As `creghdfe` (with `wildbootstrap`) |
| `e(df_a)` | Absorbed degrees of freedom, without the effects nested in the clusters |
| `e(K)` | Number of regressors, including any constant |
| `e(K_endog)` | Number of endogenous regressors |
| `e(K_exog)` | Number of exogenous regressors, including any constant (`e(inexog_ct)` leaves it out) |
| `e(K_iv)` | Expanded count of excluded instruments and included exogenous terms, with any constant, before partialling and rank reductions |
| `e(rankzz)` | Retained instrument count used in Fuller's correction |
| `e(lambda)`, `e(kclass)` | LIML root before any correction and the k used for estimation. A supplied positive `kclass()` sets k directly |
| `e(fuller)` | Fuller parameter when the correction applies |
| `e(G)` | Number of absorbed intercepts and slopes |
| `e(N_hdfe)`, `e(N_hdfe_extended)` | Number of absorbed effects, and of their intercepts and slopes (as reghdfe) |
| `e(N_clust)` | Cluster count, the smaller count for two-way clustering and the number of time periods for Driscoll–Kraay |
| `e(N_clust1)`, `e(N_clust2)` | Cluster counts in the first (or only) and the second dimension |
| `e(bw)` | Kernel bandwidth (kernel-based VCE; the time span for `kiefer`) |
| `e(F_first#)` | Excluded-instrument F for endogenous term `#` in the original order, even without `first`. Missing for a dropped term |
| `e(partial_r2_#)` | Partial R² for each retained term in the same numbering when `e(first)` is stored |
| `e(idstat)`, `e(iddf)`, `e(idp)` | Underidentification statistic, degrees of freedom and p-value |
| `e(cd_f)`, `e(cdf)` | Cragg–Donald Wald F. Only `e(cd_f)` remains with `noid` or `b0()` |
| `e(kp_f)`, `e(rkf)` | Kleibergen–Paap rk Wald F when available |
| `e(widstat)` | Weak identification F, `e(kp_f)` when available and `e(cd_f)` otherwise |
| `e(cd)` | Smallest Cragg–Donald eigenvalue |
| `e(j)`, `e(jdf)`, `e(jp)` | Sargan or Hansen J statistic, degrees of freedom and p-value when overidentified. With `b0()`, `e(j)` is the CUE objective at the supplied coefficients |
| `e(arf)`, `e(arfp)`, `e(ardf)`, `e(ardf_r)`, `e(archi2)`, `e(archi2p)` | Anderson-Rubin Wald tests (with `first`, `ffirst`, `sfirst`, `savefirst`, `savesfirst`) |
| `e(sstat)`, `e(sstatp)`, `e(sstatdf)` | Stock-Wright LM S statistic |
| `e(cstat)`, `e(cstat_df)`, `e(cstat_p)` | C statistic, degrees of freedom and p-value (with `orthog()`) |
| `e(endogtest)`, `e(endogtest_df)`, `e(endogtest_p)` | The same for `endogtest()` |
| `e(redund)`, `e(redund_df)`, `e(redund_p)` | The same for `redundant()` |
| `e(center)` | 1 with `center` |
| `e(conley_cutoff)`, `e(conley_lag)` | Conley distance cutoff (km) and lag cutoff (if `vce(conley)`); `e(conley_lagdist)`, `e(conley_hac)` with `acreg` |
| `e(conley_pairs)`, `e(conley_periods)`, `e(conley_units)` | Pairs with nonzero weight (ordered, each observation with itself), periods and panel units (if `vce(conley)`) |
| `e(conley_tdelta)` | The delta the `tsset`/`xtset` times were divided by, if not 1 (if `vce(conley)`) |

### Macros

| Result | Description |
|--------|-------------|
| `e(cmd)` | `civreghdfe` |
| `e(cmdline)` | Command as typed |
| `e(depvar)` | Dependent variable |
| `e(endogvars)` | Endogenous variables |
| `e(exogvars)` | Exogenous variables |
| `e(instruments)` | Excluded instruments |
| `e(absorb)` | Absorbed fixed effects |
| `e(extended_absvars)` | Absorbed intercepts and slopes, as reghdfe names them |
| `e(transform)`, `e(acceleration)` | Canonical settings for explicit MAP requests |
| `e(rank_omitted_x)`, `e(rank_omitted_z)` | Regressors and excluded instruments dropped by the numerical rank checks |
| `e(resid)` | Variable holding the saved residuals (with `residuals()` or `residuals2`); `predict` reads it |
| `e(savefe)` | Variables holding the saved fixed effects |
| `e(vcetype)` | `Robust` with a robust, clustered or Driscoll–Kraay VCE or `pweight`s, `Conley` with `vce(conley)`, `Bootstrap` with `vce(bootstrap)` (`Bstrap *` with its `mse`), otherwise empty. `e(vce)` tells one-way from two-way clusters |
| `e(model)` | `ivreg2`'s estimator: `iv`, `ols` (no endogenous regressors), `liml` (also Fuller's), `kclass`, `gmm2s`, `cue` (also `b0()`), `gmmw` |
| `e(title)`, `e(subtitle)`, `e(hacsubtitleB)`, `e(hacsubtitleV)`, `e(hacsubtitleV2)` | `ivreg2`'s titles (`title()` sets `e(title)`) |
| `e(vce)` | `ivreg2`'s VCE description (`robust`, `cluster`, `two-way cluster`, `hac`/`ac` with kernel and bandwidth, `psd0`/`psda`); `conley` with `vce(conley)` |
| `e(conley_lat)`, `e(conley_lon)`, `e(conley_time)`, `e(conley_panel)`, `e(conley_kernel)`, `e(conley_method)`, `e(title4)` | Conley coordinates, time and panel used, `uniform`/`bartlett`, `hsiang`/`acreg`, and its title (if `vce(conley)`) |
| `e(depvar0)`, `e(instd0)`, `e(inexog0)`, `e(exexog0)`, `e(insts0)` and the `1` lists, `e(partial1)` | `ivreg2`'s lists with base levels and omitted terms (`0`) and without them (`1`); partialled-out terms are not in them |
| `e(clist)`, `e(elist)`, `e(redlist)`, `e(partialsmall)` | `ivreg2`'s tested-variable lists and small-sample flag |
| `e(absvars)`, `e(title2)`, `e(dofmethod)` | `reghdfe`'s footnote results (with `absorb()`) |
| `e(vce)`, `e(prefix)`, `e(rngstate)`, `e(draws)`, `e(cluster_bs)`, `e(strata_bs)` | `bootstrap` and its settings (with `vce(bootstrap)`) |
| `e(fevce)`, `e(fe_se)`, `e(fe_nrep)`, `e(fe_lb)`, `e(fe_ub)`, `e(fe_dse)`, `e(fe_rngstate)`, `e(fe_draws)`, `e(fe_cluster_bs)`, `e(fe_strata_bs)` | As `creghdfe` (with `fevce(bootstrap)`) |
| `e(wb_method)` | `wre`, or `wue` with `nonull` (with `wildbootstrap`) |
| `e(wb_weighttype)`, `e(wb_ptype)`, `e(wb_coefs)`, `e(wb_bootclust)`, `e(wb_fe_path)`, `e(wb_rngstate)` | As `creghdfe` (with `wildbootstrap`) |
| `e(clustvar)` | Cluster variable (if clustered) |
| `e(kernel)` | Kernel of a kernel-based VCE |
| `e(tvar)`, `e(ivar)` | tsset time and panel variables (kernel-based VCE) |
| `e(bwchoice)` | Bandwidth choice of `bw(auto)` |
| `e(firsteqs)`, `e(rfeq)`, `e(sfirsteq)` | Names of the stored first-stage, reduced-form and system equations (default prefix `_ivreg2_`, as `ivreg2`; each stored equation has `e(S)`, `ivreg2`'s subtitles, and `civreghdfe` replays it after `estimates restore`) |

### Matrices

| Result | Description |
|--------|-------------|
| `e(b)` | Coefficient vector |
| `e(V)` | Variance-covariance matrix (the bootstrap's with `vce(bootstrap)`) |
| `e(V_modelbased)` | The base VCE's covariance (with `vce(bootstrap)`) |
| `e(b_bs)`, `e(reps)`, `e(bias)`, `e(se)`, `e(z0)`, `e(ci_normal)`, `e(ci_percentile)`, `e(ci_bc)`, `e(boot_status)` | As `creghdfe` (with `vce(bootstrap)`) |
| `e(fe_bs_table)` | As `creghdfe`, one row per saved effect (with `fevce(bootstrap)`) |
| `e(wb_t)`, `e(wb_p)`, `e(wb_ci)`, `e(wb_cistatus)` | As `creghdfe` (with `wildbootstrap`) |
| `e(first)` | One column per retained endogenous regressor with `first`, `ffirst`, `sfirst`, `savefirst` or `savesfirst`. Rows include `pr2`, `F`, `df`, `df_r`, `pvalue`, Shea partial R², Sanderson–Windmeijer and Angrist–Pischke statistics |
| `e(S)`, `e(W)` | `ivreg2`'s covariance of the orthogonality conditions and weighting matrix (no `e(W)` for LIML and k-class) over the instruments kept, excluded first |
| `e(ccev)`, `e(cdev)` | Squared canonical correlations and Cragg-Donald eigenvalues |
| `e(dof_table)` | `reghdfe`'s absorbed degrees of freedom table (with `absorb()`) |

## Technical notes

### HDFE absorption
- Regressors and instruments absorbed by the fixed effects are omitted: those whose (weighted) sum of squares after absorption is rounding noise, at most 1e-20 times their uncentered sum of squares before it. A regressor with little within variation is kept. An omitted column does not count in K or the degrees of freedom, but absorbed exogenous regressors still count among the instruments in the degrees of freedom of the Cragg-Donald and Kleibergen-Paap Wald F statistics, as in `ivreghdfe`. `ivreghdfe` may keep a column that its projection leaves with noise, giving different coefficients and degrees of freedom
- The command drops collinear or absorbed `partial()` variables with a note. `e(partial)` and `e(partial_ct)` describe the terms partialled out. See [Prediction](#prediction) for the consequences for fitted values and residuals.
- Without `absorb()`, the constant is screened for collinearity first, so a regressor that is constant on the sample, or a full set of dummies, is omitted instead of `_cons`, as in `ivreg2`
- `coviv` gives LIML, Fuller and k-class the 2SLS covariance form (X'P_Z X)^-1 in every covariance estimator, as `ivreg2`

### Diagnostic-test options
- `orthog()`, `endogtest()`, `redundant()` and `partial()` accept factor-variable and time-series varlists, matched against the expanded model terms; repeated names count once and base levels are skipped
- A tested instrument or endogenous regressor that was dropped as collinear is an error (as in `ivreg2`)

### Overidentification
- Sargan or Hansen statistics of overidentified models are stored in `e(sargan)`, `e(sargan_df)`, and `e(sargan_p)`; see `help civreghdfe`.

## Errors

`maxiter()` and `tolerance()` must be positive.

| Error | Cause |
|---|---|
| 430 | The fixed-effect solver reached its iteration limit without converging |
| 459 | A cluster dimension has fewer than two clusters |
| 481 | Fewer excluded instruments than endogenous regressors |
| 506 | `gmm2s` or `cue` with a moment covariance that is not of full rank |
| 2001 | No observations, or without `absorb()` no more observations than instruments (constant included) |

An error, even a rejected option, can clear the previous estimation results.
Store those you need with `estimates store`. They stay with `noreturn` and when
the command line refers to `e()`, `_b[]`, `_se[]` or `_coef[]`.

## Explicit reference behavior

`civreghdfe, version` clears earlier estimates and reports the loaded plugin
version in `e(version)`. For a compiled fit, `e(ivreg2cmd)` is `civreghdfe`.
The reference targets appear separately in `e(ivreg2_version)` (04.1.12)
and `e(ivreghdfe_ivreg2_version)` (the embedded 04.1.11). These are
comparison targets. A delegated fit reports the installed estimator's own
version and command.

With either reference, `fvall` expands endogenous variables, included
exogenous regressors and excluded instruments jointly. `fvsep` expands
these lists separately. `useqr` requests a QR solve. The compiled fit
reports when it retains its own numerical conventions.

Use `compat(ivreg2)` for the unabsorbed reference, including mixed
`cue kclass(1) robust` and `cue fuller(1) robust` calls. Both references
accept these combinations and can label the fit as k-class or LIML.
Use the same reference throughout a replication, including inference and
stored diagnostics. The compiled fit rejects these combinations with 198.
Each cluster dimension on the compiled path needs at least two retained
clusters. A one-cluster fit stops with 459.

Use `compat(ivreghdfe)` to reproduce the reference rank decisions and
degrees of freedom, or for more than ten expanded intercepts and slopes.
The compiled fit keeps its safeguards against projection noise. It marks
absorbed regressors with `o.` except in an all-zero system of plain
regressors, which retains the original names.

```stata template
civreghdfe y (x = z), absorb(h1-h11) compat(ivreghdfe)
civreghdfe y (x = z), absorb(id year) accel(none)
```

The first command uses the installed `ivreghdfe`. The second runs compiled
MAP without acceleration. Explicit solver settings require a compatible
plugin. If error 601 asks you to rebuild the plugin, install the ado files
and plugin together from the same build.

`sw` (Stock-Watson) and, with `absorb()`,
`technique(lsmr)` and `technique(lsqr)` also use `ivreghdfe`. Delegated
fits require the reference estimator and its dependencies. Use reference
estimation options on those calls. Speed, results, inference, predictions
and replay follow the installed version. `e(cmd)` is `ivreghdfe` or `ivreg2` and
`e(ctools_cmd)` records `civreghdfe`.

## See also

- [ctools Overview](../../README.md)
- [creghdfe](creghdfe.md) - OLS regression with HDFE
- ivreghdfe - Original implementation (if installed)
- [ivreg2](https://ideas.repec.org/c/boc/bocode/s425401.html) - Alternative IV estimation
- `help civreghdfe` lists the references for the other methods.
- Conley, T. G. 1999. GMM estimation with cross sectional dependence. *Journal of Econometrics* 92: 1-45.
- Hsiang, S. M. 2010. Temperatures and cyclones strongly associated with economic production in the Caribbean and Central America. *Proceedings of the National Academy of Sciences* 107: 15367-15372.
- Colella, F., R. Lalive, S. O. Sakalli, and M. Thoenig. 2019. Inference with arbitrary clustering. IZA Discussion Paper 12584.
