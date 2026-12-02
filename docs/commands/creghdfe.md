# creghdfe

Linear regression with high-dimensional fixed effects.

## Quick start

```stata
sysuse auto, clear
creghdfe price weight mpg, absorb(foreign) residuals(price_resid)
predict double fitted if e(sample), xbd
```

## Overview

`creghdfe` estimates linear regressions with multiple high-dimensional fixed effects, with the syntax of `reghdfe`. See [Compatibility](../COMPATIBILITY.md) for differences from `reghdfe`.

## Syntax

```stata
creghdfe depvar indepvars [if] [in] [weight] [, absorb(varlist) options]
```

## Options

### Model options

| Option | Description |
|--------|-------------|
| `absorb(absvars)` | Categorical fixed effects; without `absorb()`, the model has a constant and no absorbed effects |
| `absorb(id##c.x)`, `absorb(id#c.x)`, `absorb(id##c.(x z))`, `absorb(id##(c.x c.z))` | Heterogeneous slopes, with or without the intercept of `id`; with slopes alone the model has no constant, as in reghdfe |
| `absorb(newvar=absvar)` | Save that effect in `newvar` (its slopes in `newvarSlope1`, ...) |
| `absorb(absvars, savefe)` | Save the other fixed effects in `__hdfe#__` (slopes in `__hdfe#__Slope1`, ...); `generate` is a synonym. As in reghdfe, each run first drops existing `__hdfe*` variables, so reruns and `bootstrap:` work |
| `absorb(newvar=absvar, replace)`, `absorb(absvars, noisily)` | Replace an existing `newvar` target (`newvarSlope#` must be new); show the parsed effects. Other suboptions exit with error 198 |
| `absorb(ib2.var)`, `absorb(ibn.var)` | As `i.var`; `e(absvars)` keeps the term as typed |
| `residuals(newvar)` (`res()`, `resid()`, `resid2()`) | Save residuals in a new variable |
| `residuals` (`res`, `resid`) | Save residuals in `_reghdfe_resid`, replacing it, as in reghdfe |
| `groupvar(newvar)` | Save mobility-group identifiers |
| `group(groupvar)` | One regression row per group (a patent); its variables must be constant within the group |
| `individual(indvar)`, `aggregation(mean\|sum)` | With `group()`: individual (inventor) fixed effects, `indvar` in `absorb()`, entering each group as the mean (default) or sum of its individuals' effects, as in reghdfe |
| `dofadjustments(string)` | Absorbed degrees-of-freedom adjustments; default `all` |
| `tolerance(#)` | Projection tolerance; default `1e-8` |
| `iterate(#)` | Maximum solver iterations; default 16,000. Without `individual()`, a limit below 1,000 selects MAP |
| `transform(str)`, `acceleration(str)` | reghdfe's MAP variants, with its names and abbreviations: `symmetric_kaczmarz` (default), `kaczmarz`, `cimmino`; `cg` (default), `sd`, `aitken`, `none`. Without `individual()`, either option selects MAP, even when it names the default. As in reghdfe, `kaczmarz` with `cg` displays a warning, and `rand_kaczmarz` exits with error 3498 |
| `technique(map\|lsmr\|lsqr)`, `preconditioner()` | Without `individual()`, `technique(map)` or any `preconditioner()` selects MAP, with the same tolerance. With `individual()`, the compiled solver uses LSMR. `technique(lsmr)` without `individual()` and `technique(lsqr)` run the installed `reghdfe` with its full estimation results and replay; `technique(cg)` exits with error 3498 |
| `prune`, `poolsize(#)`, `compact`, `fastregress`, `parallel(#)` | Accepted for compatibility with reghdfe; no effect |
| `abort(0)` | reghdfe's undocumented solver property: keep the projection after `iterate()` iterations without convergence, `e(converged)` = 0. `miniter()`, `min_ok()`, `accel_start()`, `accel_freq()` are accepted with no effect; other `key(value)` options exit with error 198 |
| `version(#)` | Not supported: `version(3)` and `version(5)` (historical reghdfe) exit with error 198, other numbers with error 9, as in reghdfe |
| `nopartialout`, `noregress`, `keepmata`, `varlist_is_touse` | Not allowed (error 198): they hand reghdfe's Mata `HDFE` object to other commands, and creghdfe has none |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `snapshot`, `fast` | Use a recovery snapshot, or skip recovery; mutually exclusive |

### Variance and standard error options

| Option | Description |
|--------|-------------|
| `vce(vcetype)` | Variance-covariance estimator |

Where `vcetype` can be:
- `unadjusted` or `ols` - Standard VCE assuming homoskedasticity
- `robust` - Heteroskedasticity-robust (HC1) standard errors
- `cluster clustvars` - Cluster-robust standard errors; with several variables (up to ten), multi-way clustering as in reghdfe (Cameron-Gelbach-Miller inclusion-exclusion over every intersection, one small-sample factor with the fewest clusters, negative eigenvalues set to zero). If the correction leaves e(V) not positive semidefinite, reghdfe can post a zero e(V), depending on the order of the cluster variables; creghdfe then posts a positive semidefinite e(V) with the same coefficient block, in which only the constant's row and column differ
- `dkraay [#]` - Driscoll-Kraay standard errors over the `tsset`/`xtset` time variable, bandwidth `#` (lags + 1; reghdfe's default when omitted), `e(dkraay_bw)`
- `conley # , latitude(var) longitude(var) [conleyopts]` - Conley spatial HAC standard errors with a cutoff of `#` km (a ctools addition; see below)
- `bootstrap [, bootopts]` - Bootstrap standard errors (a ctools addition; reghdfe has no such option)

`vce(bootstrap)` resamples observations, or clusters with `cluster()`, within
`strata()` if given, and posts what `vce(bootstrap)` posts after official
commands, so `estat bootstrap` works. Inference is z-based (no `e(df_r)`); the
fit's own covariance is `e(V_modelbased)`. Its options are `reps(#)` (default
50), `seed(#)`, `cluster(clustvar)`, `strata(varlist)`, `draws(stata|fast)` (default `stata`),
`mse`, `level(#)`, `nodots`/`dots(#)` and
`saving(filename [, replace double every(#)])`. As with `bootstrap`, `mse`
posts `e(vcetype)` `Bstrap *` and `e(mse)`, and the command's own `level()`
sets the bootstrap's (the two may not differ); the table at estimation shows
that level.

`saving()` writes the replicates' coefficients as `bootstrap` writes them: one
observation per replicate, one variable per term of `e(b)` (`_b_name`, or
`_bs_#`), with `bootstrap`'s labels and characteristics, so `bstat` reads the
file. Failed replicates are missing throughout, omitted terms zero. Values
are floats unless `double` is given; `e(V)` uses the double replicates either
way.

Random numbers come from Stata's generator: `set seed`, `seed()`, `set rng` and
`set rngstream` apply, and `e(rngstate)` records the state. With
`draws(stata)`, the default, the draws are exactly `bsample`'s, so the results
reproduce `bootstrap _b, reps(#) seed(#): reghdfe ...` for the same seed.
`draws(fast)` takes a master seed from Stata's generator and draws in the
plugin: reproducible from the seed and faster for large observation-level
bootstraps, but not `bsample`'s draws. Weights are allowed; without `cluster()`, fweights are resampled as
the observations they stand for. With `draws(stata)` those are `bsample`'s
draws on the fweight-expanded data (in `expand`'s order), so the results are
the prefix's after `expand`. This also holds within `strata()`: later
replicates and the final RNG state match those of the `bootstrap` prefix.
Heterogeneous slopes are
re-estimated in each replicate, as the fit estimates them.

### Fixed-effect standard errors

| Option | Description |
|--------|-------------|
| `fevce(bootstrap [, feopts])` | Bootstrap standard errors of the `savefe` fixed effects |

`fevce(bootstrap)` requires `absorb(..., savefe)`. Each replicate re-estimates
the model and recovers the effects of the levels in its resample; a level's
standard error is the standard deviation of its effect over the replicates that
estimated it, saved in `__fese1__`, `__fese2__`, ... on the estimation sample
(missing where fewer than two replicates did). With `vce(bootstrap)` both share
one set of replicates, resampling options given to both must agree, and
`level()`, `mse` and `dots()` are those of `vce()` (`fevce()` may repeat them). Alone,
`fevce()` leaves `e(V)` as `vce()` computes it. `feopts` are the `vce(bootstrap)`
options (`saving()` goes in `vce(bootstrap)` when both are given) and:

- `sestub(stub)` - name the standard errors `stub1`, `stub2`, ...
- `nreps` - also save each level's count of estimating replicates (`__fenrep#__`, or `stub#_nrep`)
- `ci` - also save percentile bounds at `level()` (`__felb#__` and `__feub#__`, or `stub#_lb` and `stub#_ub`; `e(fe_lb)`, `e(fe_ub)`, `e(fe_level)`). Every replicate's effects are kept (4 bytes each); `creghdfe` exits with error 909 when they do not fit in memory
- `dse(newvar)` - save the standard error of the summed fixed effects d

With heterogeneous slopes, a slope saved in `__hdfe#__Slope1` has its standard
error in `__fese#__Slope1` (and `__fenrep#__Slope1`, `__felb#__Slope1`, ...). A
slope is estimable in a level where the replicate's slope variable varies; the
connected sets and the normalization concern the intercepts.

A level is estimable in a replicate when it was drawn and its full-sample
connected set did not split; replicates whose omitted regressors differ from
the full sample's estimate no fixed effects. `e(fe_bs_table)` summarizes, per
effect, the levels never and always estimable and the minimum and median
replicate counts.

With two or more absorbed effects, individual fixed effects are identified only
up to a normalization within each connected set, so their bootstrap standard
errors depend on it. `creghdfe` displays a warning (also on replay) and sets
`e(fe_norm_warning)` to 1. The summed effect d is identified: `dse()` gives
standard errors that do not depend on the normalization.

### Wild bootstrap

| Option | Description |
|--------|-------------|
| `wildbootstrap[(wildopts)]` | Wild (cluster) bootstrap p-values and confidence intervals of the coefficients |

`wildbootstrap` keeps e(b), e(V) and the analytic table and adds a table of
bootstrap p-values (H0: b = 0) and test-inversion intervals. It needs
`vce(robust)` (one weight per observation) or `vce(cluster clustvar)`. The
null is imposed by default (WCR). The conventions are boottest's: for the
same `seed()` the weights and the p-values are boottest's. Options:
`reps(#)` (999), `seed(#)`, `weighttype(rademacher|mammen|webb|normal|gamma)`,
`nonull` (WCU), `coefs(names)`, `ptype(symmetric|equaltail|lower|upper)`,
`noenumerate`, `fedgp(full|partialled)`, `noci`, `level(#)`,
`bootcluster(varname)` and `nodots`/`dots(#)`.

- With Rademacher weights and 2^C <= reps, all 2^C sign vectors are used
  (e(wb_enumerated) = 1; no random draws).
- Effects nested in the bootstrap clusters cost a few cluster sums per
  replication. An effect that crosses them is partialled out of each
  replicate (the full-model bootstrap, as boottest after reghdfe);
  `fedgp(partialled)` follows Stata's `wildbootstrap areg` instead.
- Intervals are bounded exactly where the p-value crosses the level;
  boottest stops within one replication's step of it.
- Not with `vce(bootstrap)`; with `vce(robust)` and fweights it needs
  `bootcluster()`.

### Reporting options

| Option | Description |
|--------|-------------|
| `verbose` | Display progress information and timing |
| `nowildtable` | Suppress the wild bootstrap table |
| `noheader` (`nohe`), `notable`, `nofootnote` | Suppress the header, the table, the absorbed degrees of freedom |
| `nosample` | Do not save `e(sample)` |
| `timeit` | reghdfe's timer tables with creghdfe's steps; `r(timer)` |
| `nowarn` | Omit the `keepsingletons` warning |

### Conley standard errors

`vce(conley #, latitude(var) longitude(var) [options])` allows correlation between observations up to `#`
km apart (coordinates in degrees) and, with `lagcutoff()`, within a panel unit over time. reghdfe has no
such option. The sandwich uses the partialled-out regressors, so the slope covariances are those of the
regression on demeaned data, as with `reg2hdfespatial` or `acreg`'s `pfe1()`/`pfe2()`. No small-sample
factor is applied (as in both), and `e(df_r)` follows `vce(robust)`.

| Option | Description |
|--------|-------------|
| `latitude(var)`, `longitude(var)` | Coordinates in degrees (required) |
| `distcutoff(#)` | The cutoff, if not given after `conley` |
| `time(var)`, `panel(var)` (or `id()`) | Period (in its own units) and panel unit; default the `tsset`/`xtset` variables, the time in periods of its delta |
| `notime`, `nopanel` | Do not use the `tsset`/`xtset` variables |
| `lagcutoff(#)` | Serial correlation within a unit up to `#` periods apart (default 0) |
| `bartlett` | Bartlett spatial kernel, 1 - d/`#` (default uniform) |
| `acreg` | `acreg`'s conventions instead of `ols_spatial_HAC`'s |
| `lagdistcutoff(#)` | With `acreg`: spatial pairs up to `#` periods apart |
| `hac` | With `acreg`: Bartlett weights in time |

Default (Hsiang's `ols_spatial_HAC` 3, which `reg2hdfespatial` calls): pairs in the same period within the
cutoff get weight 1 (or 1 - d/`#`), with d the distance in a plane around the first observation,
sqrt((111 dlat)^2 + (111 cos(lat1) dlon)^2); pairs of one unit in different periods up to `lagcutoff()` apart get
1 - |dt|/(lag + 1); V is averaged with its transpose. With `acreg` (Colella et al.): a unit sits at its first
observation; pairs of different units within the cutoff and at most `lagdistcutoff()` periods apart get weight 1
(times 1 - |d/`#`| with `bartlett`, times 1 - |dt|/(lagdist + 1) with `hac`); pairs of one unit up to `lagcutoff()`
periods apart get 1 (Bartlett in time with `hac`), or with `lagcutoff(0)` only those of the same period; V takes the
lower triangle of acreg's product. See [inference validation](../development/INFERENCE_VALIDATION.md) for comparisons with the reference implementations. The pairs are found
with a latitude-band grid, so the cost grows with the number of pairs within the cutoff, not with N squared.
With fweights the copies of an observation share its location and are correlated with each other (as in `acreg`).
Observations with missing coordinates, time or panel are left out; `wildbootstrap()` is not available with `vce(conley)`.
With the `tsset`/`xtset` time variable (no `time()`) the time values are divided by its delta, so that
`lagcutoff()` and `lagdistcutoff()` count periods (weekly dates with `delta(7)`: `lagcutoff(2)` is two weeks;
`e(conley_tdelta)` holds the delta when it is not 1); with `time()` they are in the units of that variable, as
in both references. Longitudes are not wrapped at +/-180: two points on either side of the date line are as
far apart as their longitudes say (as in both references).

As in reghdfe, `vce()` reads a word starting with `r` as `robust`; with `un` or `ols`, or the
word `conventional`, as `unadjusted`; with `cl` as `cluster`; with `dk` as `dkraay`; and with `conl` as `conley`. Any other
word exits with error 9. The header, notes, warnings and table of absorbed degrees of freedom are
those of reghdfe, in the same order. As in reghdfe, a dependent variable that names one factor
indicator (`creghdfe 1.foreign x, absorb(id)`) is allowed; `i.foreign` exits with error 9.

### Weights

| Weight Type | Description |
|-------------|-------------|
| `aweight` | Analytic weights |
| `fweight` | Frequency weights |
| `pweight` | Probability weights (forces robust VCE) |

## Examples

```stata
* Basic regression with firm and year fixed effects
creghdfe y x1 x2, absorb(firm year)

* With clustered standard errors
creghdfe y x1 x2, absorb(firm year) vce(cluster firm)

* Two-way clustering; Driscoll-Kraay standard errors
creghdfe y x1 x2, absorb(firm year) vce(cluster firm year)
xtset firm year
creghdfe y x1 x2, absorb(firm) vce(dkraay 3)

* Conley standard errors: 500 km, serial correlation up to 2 years (time and panel from xtset)
creghdfe y x1 x2, absorb(firm year) vce(conley 500, latitude(lat) longitude(lon) lagcutoff(2))
* the same with acreg's conventions and a Bartlett kernel
creghdfe y x1 x2, absorb(firm year) vce(conley 500, lat(lat) lon(lon) lag(2) bartlett acreg)

* Firm intercepts and trends, saved as fe and feSlope1
creghdfe y x1 x2, absorb(fe=firm##c.trend year)

* With robust standard errors
creghdfe y x1 x2, absorb(firm year) vce(robust)

* With cluster bootstrap standard errors, reproducing the bootstrap prefix
creghdfe y x1 x2, absorb(firm year) vce(bootstrap, reps(500) seed(1) cluster(firm) draws(stata))
estat bootstrap, percentile

* Wild cluster bootstrap p-values and intervals (boottest's conventions)
creghdfe y x1 x2, absorb(firm year) vce(cluster state) wildbootstrap(reps(9999) seed(1) weighttype(webb))

* Bootstrap standard errors of saved firm effects, sharing the replicates
creghdfe y x1 x2, absorb(firm, savefe) vce(bootstrap, reps(200) seed(1)) fevce(bootstrap, nreps)

* With analytic weights
creghdfe y x1 x2 [aw=weight], absorb(firm year)

* With frequency weights
creghdfe y x1 x2 [fw=freq], absorb(firm year)

* With probability weights (automatically uses robust VCE)
creghdfe y x1 x2 [pw=sampwt], absorb(firm year)

* Verbose output showing timing breakdown
creghdfe y x1 x2, absorb(firm year) verbose

* Multiple absorbed dimensions
creghdfe y x1 x2, absorb(firm year industry)
```

## Performance

With two to eight absorbed categorical effects and no slopes or `individual()`, `creghdfe` solves for the fixed-effect coefficients directly instead of using reghdfe's iteration; the residuals are those of the same projection, to the same `tolerance()`. Models with `individual()` use LSMR. Without `individual()`, heterogeneous slopes, more than eight effects, or explicit solver options select the method of alternating projections (MAP); `iterate()` below 1,000 also selects MAP.

## Prediction

Save residuals during estimation to predict fitted values including the
absorbed effects. `predict, xb` contains only the covariates' contribution.

```stata
sysuse auto, clear
creghdfe price weight mpg, absorb(foreign) residuals(price_resid)
predict double fitted if e(sample), xbd
predict double residual if e(sample), residuals
```

## Stored results

`creghdfe` stores results in `e()` similar to `reghdfe`:

### Scalars

| Result | Description |
|--------|-------------|
| `e(N)` | Number of observations |
| `e(df_r)` | Residual degrees of freedom |
| `e(df_m)` | Model degrees of freedom |
| `e(df_a)` | Degrees of freedom absorbed by FEs |
| `e(r2)` | R-squared |
| `e(r2_a)` | Adjusted R-squared |
| `e(r2_within)` | Within R-squared |
| `e(rss)` | Residual sum of squares |
| `e(rmse)` | Root mean squared error |
| `e(N_full)` | Observations before singletons were dropped |
| `e(converged)`, `e(ic)` | 1 when the projection converged (0 after `abort(0)` without convergence, with `e(ic)` 0, as with reghdfe's MAP); iterations |
| `e(N_clust)` | Fewest clusters of any cluster variable (if clustered; time periods with `vce(dkraay)`) |
| `e(N_clustervars)`, `e(N_clust#)` | Number of cluster variables, and the clusters of each |
| `e(dkraay_bw)` | Driscoll-Kraay bandwidth (if `vce(dkraay)`) |
| `e(conley_cutoff)`, `e(conley_lag)` | Conley distance cutoff (km) and lag cutoff (if `vce(conley)`); `e(conley_lagdist)`, `e(conley_hac)` with `acreg` |
| `e(conley_pairs)`, `e(conley_periods)`, `e(conley_units)` | Pairs with nonzero weight (ordered, each observation with itself included), periods, panel units (if `vce(conley)`) |
| `e(conley_tdelta)` | The delta the `tsset`/`xtset` times were divided by, if not 1 (if `vce(conley)`) |
| `e(N_hdfe)`, `e(N_hdfe_extended)` | Absorbed effects, and their intercepts and slopes |
| `e(fe_N_reps)`, `e(fe_split_reps)` | Replicates run, and replicates in which a connected set split (if `fevce(bootstrap)`) |
| `e(fe_norm_warning)` | 1 with two or more absorbed effects (if `fevce(bootstrap)`) |
| `e(wb_reps)`, `e(wb_misreps)`, `e(wb_enumerated)`, `e(wb_N_clust)`, `e(wb_level)` | Wild bootstrap replications, infeasible ones, enumeration, clusters, level |

### Macros

| Result | Description |
|--------|-------------|
| `e(cmd)` | `creghdfe` |
| `e(depvar)` | Dependent variable name |
| `e(indepvars)` | Regressors partialled out, as reghdfe lists them (`2bn.rep78`, ...; base levels left out), and `_cons` when reported |
| `e(estat_cmd)`, `e(footnote)` | `_creghdfe_estat` (`estat summarize`, `vce`, `ic` with `e(df_m)` + 1 degrees of freedom, `bootstrap`) and `_creghdfe_footnote` (the absorbed degrees of freedom, for prefix displays) |
| `e(absorb)` | Absorbed fixed effects |
| `e(vce)` | VCE type |
| `e(clustvar)`, `e(clustvar#)` | Cluster variables (if clustered; the time variable with `vce(dkraay)`) |
| `e(absvars)`, `e(extended_absvars)` | Absorbed effects as specified, and their intercepts and slopes (`id`, `id#c.x`) |
| `e(title3)`, `e(title4)` | Robustness titles of the header (clustered, Driscoll-Kraay, Conley) |
| `e(conley_lat)`, `e(conley_lon)`, `e(conley_time)`, `e(conley_panel)` | Variables of `vce(conley)` |
| `e(conley_kernel)`, `e(conley_method)` | `uniform` or `bartlett`; `hsiang` or `acreg` (if `vce(conley)`) |
| `e(fevce)` | `bootstrap` (if `fevce(bootstrap)`) |
| `e(fe_se)`, `e(fe_nrep)`, `e(fe_dse)` | Variables with the FE standard errors, replicate counts, and d's standard errors |
| `e(fe_rngstate)`, `e(fe_draws)` | RNG state before the first draw, and `draws()` |
| `e(wb_method)`, `e(wb_weighttype)`, `e(wb_ptype)`, `e(wb_coefs)`, `e(wb_bootclust)`, `e(wb_fe_path)`, `e(wb_rngstate)` | Wild bootstrap settings |

### Matrices

| Result | Description |
|--------|-------------|
| `e(b)` | Coefficient vector |
| `e(V)` | Variance-covariance matrix |
| `e(dof_table)` | Per absorbed intercept and slope: categories, redundant, coefficients, inexact, nested; rows `1.id`, `1.a#1.b`, `1.id#c.x` and columns `Categories`, `Redundant`, `Num Coefs`, `Inexact?`, `Nested?`, as reghdfe names them |
| `e(wb_t)`, `e(wb_p)`, `e(wb_ci)`, `e(wb_cistatus)` | Analytic t, wild bootstrap p-values, intervals and their status (open lower, open upper, disjoint, empty, failed) |
| `e(fe_bs_table)` | Per effect: levels, never/always estimable, min and median replicate counts (if `fevce(bootstrap)`) |

## Technical notes

- Singleton groups (groups with only one observation) are dropped, repeatedly, until none remain; with frequency weights a group is a singleton only when its total weight is 1, as in reghdfe. Factor variables are expanded on the sample after singleton removal, as in reghdfe, so levels and base levels follow the estimation sample
- The absorbed degrees of freedom account for redundant fixed-effect coefficients according to `dofadjustments()`
- The constant term is absorbed with the fixed effects

## Degrees of freedom

The residual degrees of freedom is computed as:
```
df_r = N - K - e(df_a)
```
for an unclustered model, where K is the number of retained slope coefficients and `e(df_a)` already accounts for redundant fixed effects. Clustered inference uses the cluster degrees of freedom.

Redundant coefficients are counted as `reghdfe` counts them. Effects nested within any cluster variable (the time variable with `vce(dkraay)`) cost no degrees of freedom and are set aside. Each remaining effect after the first then loses the largest number of mobility groups it forms with any earlier remaining effect, and at least one coefficient. `dofadjustments()` takes `reghdfe`'s values: `all` (default), `none`, or any of `firstpair` or `pairwise`, `clusters` and `continuous`. With `continuous`, a heterogeneous slope is redundant in each level where its standardized variable is constant (or zero, without an intercept).

Slopes work with `vce(bootstrap)`, `fevce()` and `wildbootstrap()`.

### Group and individual fixed effects

`group()`, `individual()` and `aggregation()` follow reghdfe: one row per group, one coefficient per individual with none counted as redundant, and groups with an individual found in no other group dropped as singletons. The model is solved with LSMR (reghdfe's `technique(lsmr)`) to a tolerance 100 times tighter than `tolerance()`. With `individual()`, fweights, slopes, saved effects, `vce(bootstrap)`, `fevce()`, `wildbootstrap()` and `groupvar()` are not allowed. With aweights or pweights, the estimates are the weighted least-squares fit, equal to the regression on explicit individual-share variables, which reghdfe 6.13.1 does not produce. `creghdfe` exits with error 459 when the group and individual variables do not identify the observations (reghdfe intends this check, but it never runs).

## Errors

The names in `residuals()` and `groupvar()` and the names of saved fixed effects must be new, distinct variable names, with reghdfe's exceptions: each run drops `__hdfe*` variables, `residuals` without a name replaces `_reghdfe_resid`, and `absorb(..., replace)` replaces existing `newvar=` targets. If `creghdfe` fails or you press Break, the variables it added are dropped; `snapshot` uses `preserve` instead, and `fast` does not restore anything. `iterate()` and `tolerance()` must be positive. Unless you specify `abort(0)`, reaching the iteration limit without convergence returns error 430 and stores no estimates. If the solver breaks down numerically (for example, with extreme weights), `creghdfe` exits with error 498 and stores no estimates, even with `abort(0)`; check fixed-effect connectivity and scaling.

## See also

- [ctools Overview](../../README.md)
- [reghdfe](http://scorreia.com/software/reghdfe/) - Original Stata implementation
- [cqreg](cqreg.md) - Quantile regression
- [civreghdfe](civreghdfe.md) - IV regression with HDFE
- [HDFE benchmark datasets](../performance/HDFE_DATASETS.md) - `creghdfe` compared with `reghdfe` on 15 benchmark graphs

## Explicit reference behavior

LSMR without individual effects, and LSQR requests, use the installed
`reghdfe`. Its prediction and replay commands remain valid: `e(cmd)` is
`reghdfe`, with `e(ctools_cmd)` set to `creghdfe`. Ordinary fits and native
individual-effects LSMR retain the compiled path.
