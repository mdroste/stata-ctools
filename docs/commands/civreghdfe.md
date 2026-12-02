# civreghdfe

Instrumental variables regression with high-dimensional fixed effects.

## Overview

`civreghdfe` estimates instrumental variables models in C, with optional absorbed fixed effects. It defaults to two-stage least squares (2SLS) and also supports LIML, Fuller LIML, k-class, two-step GMM, and continuously updated GMM.

## Syntax

```stata
civreghdfe depvar (endogvars = instruments) [exogvars] [if] [in] [weight] [, absorb(varlist) options]
civreghdfe [, first ffirst rf sfirst dropfirst droprf dropsfirst level(#) noheader nofooter eform(string) plus]
```

Without a variable list (or with `estimates replay`), `civreghdfe` redisplays the last results, with `ivreg2`'s replay options: `first`, `rf` and `sfirst` show the equations stored by `savefirst`, `saverf` and `savesfirst`, `ffirst` the summary of `e(first)`, and `drop*` drops the stored equations. Replay may not be combined with `by:` (error 601), and replay after another estimation command exits with error 301.

## Options

### Main options

| Option | Description |
|--------|-------------|
| `absorb(varlist)` | Categorical fixed effects to absorb (optional). Heterogeneous slopes are specified as in reghdfe (`id#c.x`, `id##c.x`, `id##c.(x z)`; at most ten intercepts and slopes) and are not allowed with `vce(bootstrap)`, `fevce()` or `wildbootstrap()` |
| `absorb(newvar=absvar ...)`, `absorb(..., savefe)` | Save the estimated fixed effects in `newvar` (or in `__hdfe#__` with `savefe`), as in reghdfe. The effects are those of y - Xb - e, normalized as in reghdfe with the constant in the first effect, as ivreghdfe saves them. With `partial()`, the coefficients of the partialled-out variables are recovered (FWL), so the effects are the same as without `partial()` |

### Variance and standard error options

| Option | Description |
|--------|-------------|
| `vce(vcetype)` | Variance estimation: `unadjusted`, `robust`, `cluster clustvar`, or `cluster clustvar1 clustvar2` |
| `vce(conley #, latitude(var) longitude(var) [conleyopts])` | Conley spatial HAC standard errors with a cutoff of `#` km (a ctools addition; below) |
| `robust`, `cluster(varlist)` | Aliases for `vce(robust)` and `vce(cluster varlist)` |
| `bw(#)` | Kernel bandwidth: AC standard errors, or HAC with `robust` (data must be `tsset`); `bw(auto)` selects it (Newey-West 1994, time series only) |
| `kernel(string)` | Kernel for `bw()`: `bartlett` (default), `parzen`, `qs`, `truncated`, `thann`, `thamm` (Tukey-Hamming), `dan` (Daniell), `ten` (Tent) |
| `center` | Centered moments in the robust, cluster and kernel S matrix |
| `dkraay(#)` | Driscoll-Kraay standard errors with bandwidth `#` (tsset panel data) |
| `kiefer` | Kiefer standard errors: within-panel autocorrelation (tsset panel data) |
| `vce(bootstrap [, bootopts])` | Pairs bootstrap standard errors (see below) |
| `fevce(bootstrap [, feopts])` | Bootstrap standard errors of the saved fixed effects (below) |
| `wildbootstrap[(wildopts)]` | Wild restricted efficient (WRE) bootstrap p-values and confidence intervals (below) |
| `nowildtable` | Suppress the wild bootstrap table |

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
`bw()`, `kernel()`, `dkraay()`, `kiefer`, `b0()`, `smatrix()` or `wmatrix()`;
to resample panels, use `cluster()`.

`fevce(bootstrap)` requires saved effects (`savefe` or `newvar=`). Each
replicate recovers the effects of y - Xb - e as the fit saves them; the
standard error of `__hdfe#__` is saved in `__fese#__`, and that of `newvar` in
`newvar_se`. `sestub()`, `nreps`, `ci` and `dse()` work as in `creghdfe`, also
with `partial()`. With `vce(bootstrap)`, both use the same replicates, and
`level()`, `mse` and `dots()` are those of `vce()`. Without `vce(bootstrap)`,
`e(V)` comes from `vce()`, which must be robust or one-way cluster with `gmm2s`
or `cue`. With two or more absorbed effects, a warning notes that individual
effects depend on the normalization; their sum (`dse()`) does not.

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
`vce(robust)` or `vce(cluster)`; it is not allowed with `gmm2s`, `cue`, kernel
VCEs, `b0()`, `smatrix()`, `wmatrix()` or `vce(bootstrap)`, and it can be
combined with `fevce(bootstrap)`.

#### Conley standard errors

`vce(conley #, latitude(var) longitude(var) [conleyopts])` allows correlation
between observations up to `#` km apart (coordinates in degrees) and, with
`lagcutoff()`, within a panel unit over time (Conley 1999). `ivreghdfe` and
`ivreg2` have no such option. The word may be abbreviated to `conl`, in any case;
`vce(con)` and `vce(conv)` keep their old meaning. The `conleyopts` are those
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
| `maxiter(#)` | Maximum solver iterations (default: 16,000; `iterate()` is a synonym). A limit below 1,000 selects reghdfe's iteration |
| `liml`, `fuller(#)`, `kclass(#)` | Alternative IV estimators |
| `gmm2s`, `cue` | Two-step or continuously updated GMM |
| `wmatrix(matrix)`, `smatrix(matrix)` | `ivreg2`'s user-supplied weighting matrix W (the `gmmw` model; first step of `gmm2s`) and covariance matrix S |
| `partial(varlist)` | Partial out the listed exogenous regressors; `fwl()` is a synonym. `_cons` partials out the constant (it may be given alone; not allowed with `absorb()` or `noconstant`), and `_all` all included exogenous regressors. Implies `bvclean`, as in `ivreg2` |
| `psd0`, `psda` | Make the moment covariance S positive semidefinite (negative eigenvalues set to 0, or to their absolute values), as in `ivreg2`; not with the bootstraps |
| `tvar()`, `ivar()` | `ivreg2`'s time and panel variables: they must be the `tsset` ones (error 5 otherwise, as in `ivreg2`) |
| `bvclean` | `e(b)` and `e(V)` without base levels and omitted terms (factor levels named as `ivreg2` names them, e.g. `1bn.a`); not with the bootstraps |
| `fvall`, `fvsep`, `useqr` | Accepted for `ivreg2` compatibility; they do not change civreghdfe's results |
| `groupvar(newvar)` | `reghdfe`'s mobility group of the first two absorbed effects on `e(sample)` (with two or more effects) |
| `technique()`, `transform()`, `acceleration()`, `preconditioner()`, `prune`, `poolsize()`, `nosample`, `nowarn` | `reghdfe`'s options that `ivreghdfe` passes on, checked as `reghdfe` checks them. Any of `technique()`, `transform()`, `acceleration()` or `preconditioner()` selects reghdfe's iteration, whatever its value. The others have no effect; `nosample` still sets `e(sample)`, as in `ivreghdfe` |
| `orthog()`, `endogtest()`, `redundant()` | Instrument orthogonality (excluded or included instruments), regressor endogeneity, and instrument redundancy tests |
| `residuals(newvar)` | Save residuals |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |

### Reporting options

| Option | Description |
|--------|-------------|
| `first` | Report the first-stage regressions and `ivreg2`'s first-stage statistics |
| `ffirst` | Report `ivreg2`'s first-stage summary: F, Sanderson-Windmeijer, identification and Anderson-Rubin/Stock-Wright statistics |
| `sfirst` | Report the first-stage and reduced-form regressions as one system; `savesfirst`, `savesfprefix()` store it |
| `savefirst`, `saverf` | Store the first-stage and reduced-form regressions |
| `verbose`, `verbose(#)` | Display a timing breakdown after the results (`verbose(#)` with # > 0) |
| `timeit` | Display the timing breakdown |
| `small` (`sm`) | Use small-sample adjustments |
| `nohe`, `nofo` | `nohe` and `nofo` abbreviate `noheader` and `nofooter`, as in `ivreg2` |

### Weights
`aweight`s, `fweight`s and `pweight`s are allowed. `iweight`s are allowed as in `ivreg2`: only without `absorb()` (error 101 otherwise, as in `ivreghdfe`), only with the homoskedastic VCE (error 101 with `robust`, `cluster()`, `gmm2s` or kernels), and not negative (error 402). With `iweight`s, `e(N)` and the residual degrees of freedom use the integer part of the sum of weights. The identification statistics use the exact sum; `ivreg2` truncates it there too.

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

* Conley standard errors: 500 km, serial correlation up to 2 years (time and panel from xtset)
civreghdfe y (x = z1 z2) w, absorb(county year) vce(conley 500, latitude(lat) longitude(lon) lagcutoff(2))
* acreg's conventions
civreghdfe y (x = z1 z2) w, absorb(county year) vce(conley 500, lat(lat) lon(lon) lag(2) bartlett acreg)

* Display first-stage statistics
civreghdfe ln_wage (tenure = union wks_ue) age, absorb(idcode) first

* With weights
civreghdfe ln_wage (tenure = union) age [aw=hours], absorb(idcode)

* Multiple fixed effects
civreghdfe y (x1 = z1 z2) x2 x3, absorb(firm year industry)

* Verbose timing output
civreghdfe ln_wage (tenure = union) age, absorb(idcode) verbose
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

`civreghdfe` implements 2SLS estimation in four steps:

### Step 1: HDFE absorption
Absorb the fixed effects from all variables (y, endogenous X, exogenous X, instruments Z), as in `creghdfe`.

### Step 2: First stage
Regress each endogenous variable on all instruments (excluded + exogenous) using demeaned data.

### Step 3: Second stage (2SLS)
Compute the 2SLS estimator on demeaned data:
```
β = (X'Pz X)⁻¹ X'Pz y
```
where Pz = Z(Z'Z)⁻¹Z' is the projection onto the instrument space.

### Step 4: Variance estimation
Residuals are computed with the original (demeaned) endogenous regressors, and the covariance with the selected VCE.

## First-stage statistics

With the `first` option, `civreghdfe` reports:
- First-stage F-statistics for each endogenous variable

With the unadjusted covariance this is the classical F from the partial R-squared of the
excluded instruments. With robust, cluster, kernel (HAC/AC, Driscoll-Kraay, Kiefer) or
probability-weighted fits it is the Wald test of the excluded instruments under that
covariance, scaled as `ivreg2`'s `e(first)["F",]`; with clusters its denominator degrees of
freedom are G-1.

## Variance-covariance estimation

| VCE Type | Description |
|----------|-------------|
| `unadjusted` | Standard VCE assuming homoskedasticity |
| `robust` | Heteroskedasticity-robust (HC1) |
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
- `center` centers the moments of the robust, cluster and kernel S as `ivreg2` does; as in `ivreg2`, the identification statistics are not centered.

The J statistic, the `orthog()` C statistic, the `endogtest()` statistic and the `gmm2s`/`cue` weighting matrix use the moment covariance S of the chosen VCE (robust, one- and two-way cluster, AC/HAC, Driscoll-Kraay, Kiefer). The Kleibergen-Paap rk LM and Wald statistics (`e(idstat)`, `e(widstat)`) are computed as `ranktest` does for any number of endogenous regressors. As in `ivreghdfe`, the identification and redundancy statistics and the model re-estimated for `endogtest()` use the Bartlett kernel whatever `kernel()` is, and are iid with `kiefer`. When S is rank deficient (e.g. fewer clusters than instruments), the J, C and endogeneity statistics are missing, as in `ivreg2`, and `gmm2s`/`cue` exit with error 506 (`ivreg2` also stops: with error 506 for `gmm2s`, and with an optimizer error for `cue`).

## Prediction

`predict, xb` uses the reported coefficients. `predict, xbd` includes
absorbed effects. Save residuals during estimation when you also need `d` or
`dresiduals`. Prediction after `partial()` has additional restrictions; see
`help civreghdfe`.

```stata
sysuse auto, clear
civreghdfe price (weight = length) mpg, absorb(foreign) residuals(price_resid)
predict double fitted if e(sample), xbd
predict double residual if e(sample), residuals
```

## Stored results

`civreghdfe` stores the following in `e()`:

### Scalars

| Result | Description |
|--------|-------------|
| `e(N)` | Number of observations |
| `e(df_r)` | Residual degrees of freedom (not with `vce(bootstrap)`) |
| `e(chi2)`, `e(p)` | Wald test of the regressors (with `vce(bootstrap)`, in place of `e(F)`) |
| `e(N_reps)`, `e(N_misreps)` | Bootstrap replicates, and those incomplete (with `vce(bootstrap)`) |
| `e(fe_N_reps)`, `e(fe_split_reps)`, `e(fe_norm_warning)` | As `creghdfe` (with `fevce(bootstrap)`) |
| `e(wb_reps)`, `e(wb_misreps)`, `e(wb_enumerated)`, `e(wb_N_clust)`, `e(wb_level)` | As `creghdfe` (with `wildbootstrap`) |
| `e(df_a)` | Absorbed degrees of freedom |
| `e(K)` | Number of regressors |
| `e(K_endog)` | Number of endogenous regressors |
| `e(K_exog)` | Number of exogenous regressors |
| `e(K_iv)` | Number of instruments (including exogenous) |
| `e(G)` | Number of absorbed intercepts and slopes |
| `e(N_hdfe)`, `e(N_hdfe_extended)` | Number of absorbed effects, and of their intercepts and slopes (as reghdfe) |
| `e(N_clust)` | Number of clusters (if clustered; time periods for Driscoll-Kraay) |
| `e(bw)` | Kernel bandwidth (kernel-based VCE; the time span for `kiefer`) |
| `e(F_first1)` | First-stage F-stat for 1st endogenous var |
| `e(F_first2)` | First-stage F-stat for 2nd endogenous var |
| `e(arf)`, `e(arfp)`, `e(ardf)`, `e(ardf_r)`, `e(archi2)`, `e(archi2p)` | Anderson-Rubin Wald tests (with `first`, `ffirst`, `sfirst`, `savefirst`, `savesfirst`) |
| `e(sstat)`, `e(sstatp)`, `e(sstatdf)` | Stock-Wright LM S statistic |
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
| `e(savefe)` | Variables holding the saved fixed effects |
| `e(vcetype)` | VCE type (`Bootstrap` with `vce(bootstrap)`, `Conley` with `vce(conley)`) |
| `e(model)` | `ivreg2`'s estimator: `iv`, `ols` (no endogenous regressors), `liml` (also Fuller's), `kclass`, `gmm2s`, `cue` (also `b0()`), `gmmw` |
| `e(title)`, `e(subtitle)`, `e(hacsubtitleB)`, `e(hacsubtitleV)`, `e(hacsubtitleV2)` | `ivreg2`'s titles (`title()` sets `e(title)`) |
| `e(vce)` | `ivreg2`'s VCE description (`robust`, `cluster`, `two-way cluster`, `hac`/`ac` with kernel and bandwidth, `psd0`/`psda`); `conley` with `vce(conley)` |
| `e(conley_lat)`, `e(conley_lon)`, `e(conley_time)`, `e(conley_panel)`, `e(conley_kernel)`, `e(conley_method)`, `e(title4)` | Conley coordinates, time and panel used, `uniform`/`bartlett`, `hsiang`/`acreg`, and its title (if `vce(conley)`) |
| `e(depvar0)`, `e(instd0)`, `e(inexog0)`, `e(exexog0)`, `e(insts0)` and the `1` lists, `e(partial1)` | `ivreg2`'s lists with base levels and omitted terms (`0`) and without them (`1`); partialled-out terms are not in them |
| `e(clist)`, `e(elist)`, `e(redlist)`, `e(partialsmall)` | `ivreg2`'s tested-variable lists and small-sample flag |
| `e(absvars)`, `e(title2)`, `e(dofmethod)` | `reghdfe`'s footnote results (with `absorb()`) |
| `e(vce)`, `e(prefix)`, `e(rngstate)`, `e(draws)`, `e(cluster_bs)`, `e(strata_bs)` | `bootstrap` and its settings (with `vce(bootstrap)`) |
| `e(fevce)`, `e(fe_se)`, `e(fe_nrep)`, `e(fe_dse)` | As `creghdfe` (with `fevce(bootstrap)`) |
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
| `e(first)` | `ivreg2`'s first-stage statistics per endogenous regressor (rmse, Shea and partial R2, F, Sanderson-Windmeijer and Angrist-Pischke statistics) |
| `e(S)`, `e(W)` | `ivreg2`'s covariance of the orthogonality conditions and weighting matrix (no `e(W)` for LIML and k-class) over the instruments kept, excluded first |
| `e(ccev)`, `e(cdev)` | Squared canonical correlations and Cragg-Donald eigenvalues |
| `e(dof_table)` | `reghdfe`'s absorbed degrees of freedom table (with `absorb()`) |

## Technical notes

### HDFE absorption
- Regressors and instruments absorbed by the fixed effects are omitted: those whose (weighted) sum of squares after absorption is rounding noise, at most 1e-20 times their uncentered sum of squares before it. A regressor with little within variation is kept. An omitted column does not count in K or the degrees of freedom, but absorbed exogenous regressors still count among the instruments in the degrees of freedom of the Cragg-Donald and Kleibergen-Paap Wald F statistics, as in `ivreghdfe`. `ivreghdfe` may keep a column that its projection leaves with noise, giving different coefficients and degrees of freedom
- `partial()` variables are partialled out of the demeaned data with the estimation weights; collinear or absorbed `partial()` variables are dropped with a note. `e(partial)` and `e(partial_ct)` record them; without `absorb()`, `predict` returns only residuals (the full model's), as `ivreg2`
- Without `absorb()`, `predict, residuals` computes the residuals also outside `e(sample)`, as `ivreg2`'s `predict`; after `partial()` the partialling regression uses the estimation weights, where `ivreg2_p` ignores them
- Without `absorb()`, the constant is screened for collinearity first, so a regressor that is constant on the sample, or a full set of dummies, is omitted instead of `_cons`, as in `ivreg2`
- `coviv` gives LIML, Fuller and k-class the 2SLS covariance form (X'P_Z X)^-1 in every covariance estimator, as `ivreg2`

### Diagnostic-test options
- `orthog()`, `endogtest()`, `redundant()` and `partial()` accept factor-variable and time-series varlists, matched against the expanded model terms; repeated names count once and base levels are skipped
- A tested instrument or endogenous regressor that was dropped as collinear is an error (as in `ivreg2`)

### Overidentification
- Sargan or Hansen statistics of overidentified models are stored in `e(sargan)`, `e(sargan_df)`, and `e(sargan_p)`; see `help civreghdfe`.

## Errors

`maxiter()` and `tolerance()` must be positive. If the fixed-effect solver reaches its iteration limit without converging, `civreghdfe` exits with error 430.

## See also

- [ctools Overview](../../README.md)
- [creghdfe](creghdfe.md) - OLS regression with HDFE
- ivreghdfe - Original implementation (if installed)
- [ivreg2](https://ideas.repec.org/c/boc/bocode/s425401.html) - Alternative IV estimation
- Conley, T. G. 1999. GMM estimation with cross sectional dependence. *Journal of Econometrics* 92: 1-45.
- Hsiang, S. M. 2010. Temperatures and cyclones strongly associated with economic production in the Caribbean and Central America. *Proceedings of the National Academy of Sciences* 107: 15367-15372.
- Colella, F., R. Lalive, S. O. Sakalli, and M. Thoenig. 2019. Inference with arbitrary clustering. IZA Discussion Paper 12584.

## Explicit reference behavior

`sw` delegates Stock-Watson estimation to the installed `ivreghdfe`,
preserving its complete coefficient, covariance and diagnostic results,
predictions and replay. `e(cmd)` remains `ivreghdfe`; `e(ctools_cmd)` records
`civreghdfe`. Only these specialized calls use reference speed.
