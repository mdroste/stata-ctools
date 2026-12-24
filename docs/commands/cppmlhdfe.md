# cppmlhdfe

`cppmlhdfe` estimates Poisson pseudo-maximum likelihood in C. The compiled
estimator runs without `ppmlhdfe` or `reghdfe`.
Models can include regressors, only fixed effects, or no absorbed effects.

## Quick start

```stata
sysuse auto, clear
cppmlhdfe price weight mpg, absorb(foreign) d(fe_sum)
predict double fitted if e(sample), mu
```

## Syntax

```text
cppmlhdfe depvar [indepvars] [if] [in] [weight] [, absorb(absvars) options]
```

The outcome must be nonnegative. Analytic, frequency, and probability weights
are supported. Run `help cppmlhdfe` for the complete option reference.

Numeric and string fixed effects and clusters, categorical interactions,
heterogeneous slopes (`g#c.z`, `g##c.z`, `g##c.(z t)`, and `g##(c.z c.t)` as in ppmlhdfe), factor regressors,
frequency/probability/analytic weights, and offset/exposure are supported.
The compiled estimator accepts up to ten absorbed terms after expansion
and ten cluster variables. Each cluster variable must have at least two
clusters in the sample.

For more than ten expanded terms, use `compat(ppmlhdfe)`, for example
`cppmlhdfe y x, absorb(h1-h11) compat(ppmlhdfe)`. This requires the installed
`ppmlhdfe` and its dependencies. Use reference estimation options on these
calls. Speed, results, prediction and replay follow the installed version.
`e(cmd)` is `ppmlhdfe` and `e(ctools_cmd)` records `cppmlhdfe`.

## Common options

| Option | Purpose |
| --- | --- |
| `absorb(absvars)` | Absorb categorical effects or group-specific slopes |
| `vce(robust)`, `vce(cluster varlist)` | Robust or clustered covariance |
| `exposure(varname)`, `offset(varname)` | Add log exposure or an offset to the linear predictor |
| `d(newvar)` | Save the sum of fixed effects for prediction |
| `keepsingletons` | Retain singleton groups |
| `separation(methods)` | Separation checks; default `fe simplex relu` |
| `tolerance(#)` | Deviance convergence tolerance; default 1e-8 |
| `irlsmaxiter(#)` | Maximum IRLS iterations; default 10,000 |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `eform`, `irr` | Display exponentiated coefficients |

## Stored results

`e(b)` and `e(V)` contain coefficients and their covariance. `e(sample)` marks
retained observations, and `e(N)` is their number (with fweights, the sum of the
weights). `e(num_singletons)` counts the singletons dropped and, as in
`ppmlhdfe`, the groups with only zero outcomes that `separation(fe)` drops;
`e(num_separated)` counts the observations dropped by the other separation
checks. `e(ic)` is the number of IRLS iterations. See `help cppmlhdfe` for all
results.

If you use `capture`, check `_rc` before using `e()`. An early error, such as an
unknown variable in `absorb()` (error 111), leaves the previous estimates in
place. Once `cppmlhdfe` starts preparing the estimation sample, a failure, such
as an empty sample (error 2001) or no convergence (error 430), clears `e()`.
Saved effects replace existing variables only after the fit has succeeded.

With factor variables, the factor-variable information `ereturn post`'s `buildfvinfo` computes
(empty cells and the matrix `margins` checks estimability against) comes from a few thousand
observations of the final sample that the plugin picks, posted in a temporary frame, as `cqreg`
does (see its technical notes). It is kept only when it must equal the whole sample's; otherwise
`buildfvinfo` runs on the whole sample.

## Separation and estimation

The default, `separation(fe simplex relu)`, drops singleton chains and
fixed-effect groups whose outcomes are all zero, runs the simplex check, and
then runs the iterated-rectifier (ReLU) check for separation by the regressors
and fixed effects, including heterogeneous slopes, as `ppmlhdfe` does.
`separation(mu)` uses `ppmlhdfe`'s fitted-mean screening and refitting rule,
`separation(all)` uses all four methods, and `separation(none)` turns the
checks off. After separated observations are removed, singletons are removed
again and collinearity is checked again. The first singleton check counts rows,
whatever their frequency weights.

The ReLU check drops observations only after it has verified their certificate
of separation: a combination of the regressors and fixed effects that is
positive for these observations and zero for all others. The unweighted
projection of the certificate on the regressors and fixed effects may leave no
residual above `relu_tol()`, nor above a tenth of the certificate's smallest
positive value. If it does, the check goes on without the observations it has
shown not to be separated, and drops nothing when it reaches `relu_maxiter()`.
`ppmlhdfe` does not verify the certificate and can drop observations that are
not separated, mostly when nearly all outcomes are zero (three-way gravity
panels, for example); the sample and the estimates then differ.

With `relu` in `separation()`, observations that two absorbed effects separate
between them are found first, from the data alone: a worker's zero outcomes at
a firm, for example, when no other observation links that worker's group of
workers and firms to the firm's the other way round. All of them are found,
with a certificate of whole numbers, and reported as
`(dropped # observations separated by two fixed effects)`; they count in
`e(num_separated)`, and `tagsep()` and `zvarname()` include them. `ppmlhdfe`'s
ReLU check often misses these observations and keeps them, with fitted means
that fall toward zero as it iterates: its coefficients are then the same to
its tolerance, and its `e(N)` larger. The ReLU check then looks for what is
left, observations that a regressor or three or more effects separate
together, and is skipped when the data show that there can be none.

A dot in `maxiterations(.)` or `irlsmaxiter(.)` sets the outer
IRLS limit to 2,147,483,646. `iterate(.)` or `absorb(id, maxiterations(.))`
sets the projection limit independently. Positive integer limits up to the
same cap are allowed. Each cluster dimension requires at least two retained
groups (error 459).

If the fixed-effect projection fails, or IRLS reaches its iteration limit
without converging, `cppmlhdfe` exits with error 430; so does a fit whose
linear predictor becomes infinite. With an IRLS tolerance below 1e-10,
convergence also requires the fitted log-means to change by less than 1e-8.
As in `ppmlhdfe`, fitted means are floored at 2^-46 (in units of sd(y)) in the
IRLS weights only. When offsets or exposures vary greatly, `cppmlhdfe` and
`ppmlhdfe` can differ in the log likelihood, the deviance and occasionally the
coefficients, because of rounding in very small fitted means. Saved `d()`
uses the refitted linear predictor underlying the likelihood. This avoids
cancellation when a tiny mean makes the working response and residual very
large.

## Advanced controls

| Purpose | Options and defaults |
| --- | --- |
| Initial fitted means | `guess(simple)`, `guess(ols)`, `guess(variable varname)` |
| Scaling and collinearity | `standardize_data(1)`, `remove_collinear_variables(1)` |
| IRLS solves | `use_exact_solver(0)`, `use_exact_partial(1)`, `min_ok(1)` |
| Projection tolerance | `use_heuristic_tol(1)`, `start_inner_tol(1e-4)`, `itolerance(#)` |
| Step halving | `use_step_halving(0)`, `step_halving_memory(.9)`, `max_step_halving(2)` |
| ReLU | `relu_tol(1e-4)`, `relu_zero_tol(1e-8)`, `relu_maxiter(100)`, `relu_strict(0)`, `relu_accelerate(0)` |
| Simplex and mean screening | `simplex_tol(1e-12)`, `simplex_maxiter(1000)`, `mu_tol(1e-6)` |
| Projection method | `accel(cg)`, `none`, `sd`, `aitken`, `hybrid`, or `lsmr` (any case, any leading part, `off` for `none`, as reghdfe reads them) |
| Projection transform | `transform(symmetric_kaczmarz)`, `kaczmarz`, or `cimmino` (any case, any leading part) |
| ppmlhdfe's GLM properties | `target_inner_tol(#)` (= `itolerance()`), `relu_debug(0)`, `relu_report_r2(0)` (= `r2`); all the properties above may also be given inside `absorb(..., )` by their full names |
| Column pools and LSMR | `poolsize(0)` (all columns), `btol(1e-8)`, `conlim(1e8)` |

By default, `cppmlhdfe` solves for the coefficients of two to eight categorical
effects instead of iterating on the observations, and `e(ic2)` counts the steps
of that solver. It runs conjugate gradients on the symmetric Kaczmarz sweep with
heterogeneous slopes, more than eight effects or `iterate()` below 1,000. An
IRLS iteration whose weights differ by a factor of more than 1e8 is still
solved for with two effects. With three or more it is solved for when the
effects other than the two with the most levels have few levels in all (about
256, and up to 1,024 once such an iteration of the fit has run long on the
observations) and those two are poorly connected, as with workers who seldom
change firm; otherwise that iteration runs on the observations.
`accel(cg)` and `transform(symmetric_kaczmarz)` do not change this choice; any
other value runs the iteration it names.

`use_exact_partial(1)` (the default) partials the fixed effects out of the
working response and the original regressors in every iteration;
`use_exact_partial(0)` reuses the partialled values of the previous iteration.
`use_exact_solver(1)` uses weighted pivoted QR. `min_ok(#)` sets how many
convergence checks must pass. With `relu_strict(1)`, the ReLU check exits with
error 9010 if it reaches its iteration limit without establishing separation.
`tagsep(newvar)` runs only the ReLU check, ignoring `separation()`, and saves
an indicator of separated observations; no model is estimated.
`zvarname(newvar)` saves the ReLU certificate (the values that establish
separation), missing outside the sample checked; its normalization may differ
from `ppmlhdfe`'s. With `r2`, as in `ppmlhdfe`, when observations were
separated, the certificate is regressed on the regressors and absorbed effects
(with `creghdfe` instead of `reghdfe`); an R-squared of 1 confirms the
separation.

Individual effects can be saved with `absorb(firm_fe=firm year_fe=year)` or
`absorb(firm year, savefe)`; the latter creates `__hdfe1__`, `__hdfe2__`, ....
For `trend_fe=firm##c.trend`, the slope is saved as `trend_feSlope1`, and
further slopes get successive numbers. The saved effects add up to the saved
sum of effects: they are the least-squares fit of that sum on the absorbed
effects, weighted by the IRLS weights, with minimum-norm coefficients;
`iterate()` limits its iterations. Individual effects are not uniquely
identified, and their normalization can differ from `ppmlhdfe`'s. If an
automatic name (`_ppmlhdfe_d` for `d2`, `__hdfe1__` and so on for `savefe`) is
already used by the model (as a regressor, weight, offset, exposure, cluster or
absorbed variable), `cppmlhdfe` exits with error 198 and the data are not
changed.

As `ppmlhdfe` passes its remaining options to `reghdfe`, `absorb()` also
accepts the suboptions `generate`, `keepsingletons`, `tolerance`, `iterate` (or
`maxiterations`), `dofadjustments`, `acceleration`, `transform`, `poolsize`,
`verbose(#)` (`verbose(-1)` hides the note on dropped singletons), `prune`,
`condition`, `rre()`, `algorithm()`, `slopemethod()`, and the GLM properties by
their full names. `tolerance()`, `algorithm()`, `slopemethod()`, `rre()`, `prune`
and `condition` do not change the compiled estimates; `itolerance()` sets the
projection's accuracy. For actual degree-one
pruning and the corresponding `e(pruned)` and `e(num_pruned)`, specify
`cppmlhdfe y x, absorb(g h) keepsingletons prune compat(ppmlhdfe)`.
The installed estimator needs its pruning dependencies. The compiled
solver leaves the graph intact. `condition` (which requires two absorbed effects) stores
`e(finite_condition)` = -1, as `ppmlhdfe` does. As in `ppmlhdfe`,
`precondition` and `residuals()` are not allowed; `cppmlhdfe` exits with error
198 for them and for the other values `reghdfe` rejects (`ppmlhdfe` gives Mata
error 3498 for `precondition`, and `reghdfe` error 3598). `groupvar(newvar)` saves the first mobility-group identifier on the final
sample, matching `ppmlhdfe`'s numbering, long storage and label. No output
is created without an eligible pair or mobility-group dof accounting.
This uses the fitted factors and adds work only when requested.

## Output and replay

The output is that of `ppmlhdfe`: its notes on dropped and separated
observations and its warnings, the IRLS log, the header, the coefficient table,
and, with absorbed effects, the table of absorbed degrees of freedom.
`cppmlhdfe` without a variable list replays the last fit with the same parts;
`eform` (or its synonym `irr`, both shown as exp(b)), `noheader`, `notable` and
the display options apply, and the replay returns `_coef_table`'s `r()`.
`cppmlhdfe, version` shows the command's location and version and the ctools
plugin; `cppmlhdfe, reload` displays the command that reinstalls ctools
(`ctools, update force`).

## Covariance, inference, and prediction

Robust and clustered covariance include the reported constant. Multiway
clustering uses inclusion-exclusion over all nonempty cluster subsets, with a
multiplier based on the minimum marginal cluster count. Negative eigenvalues of
the full standardized covariance are set to zero before rescaling, as in
`ppmlhdfe`. Cost grows as `2^Q - 1`.

### Conley standard errors

`vce(conley #, latitude(var) longitude(var) [options])` allows correlation
between observations up to `#` km apart (coordinates in degrees) and, with
`lagcutoff()`, within a panel unit over time. `ppmlhdfe` has no such option.
The covariance is the robust sandwich of the PPML fit with a spatial meat:
observation i's score is s_i = w_i x~_i (y_i - mu_i), x~ the regressors
partialled out of the absorbed effects with the IRLS weights w mu (the scores
of `vce(robust)`), the bread is the inverse of x~' diag(w mu) x~, and the meat
is sum_ij k_ij s_i s_j' with the kernel weights k_ij. No small-sample factor is
applied (as in the linear references), and `e(df)` follows `vce(robust)`. A
word starting with `conl`, in any case, means `conley`; `vce(con)` and `vce(conv)` exit with
error 9, and `vce(conventional)` means `unadjusted`.

| Option | Description |
|--------|-------------|
| `latitude(var)`, `longitude(var)` | Coordinates in degrees (required) |
| `distcutoff(#)` | The cutoff, if not given after `conley` |
| `time(var)`, `panel(var)` (or `id()`) | Period (in its own units) and panel unit; default the `tsset`/`xtset` variables, the time in periods of its delta |
| `notime`, `nopanel` | Do not use the `tsset`/`xtset` variables |
| `lagcutoff(#)` | Serial correlation within a unit up to `#` periods apart (default 0) |
| `uniform`, `bartlett` | Spatial kernel: uniform (default), or Bartlett, 1 - d/`#` |
| `acreg` | `acreg`'s conventions instead of `ols_spatial_HAC`'s |
| `lagdistcutoff(#)` | With `acreg`: spatial pairs up to `#` periods apart |
| `hac` | With `acreg`: Bartlett weights in time |

Default (Hsiang's `ols_spatial_HAC` 3, which `reg2hdfespatial` calls): pairs
in the same period within the cutoff get weight 1 (or 1 - d/`#`), with d the
distance in a plane around the first observation,
sqrt((111 dlat)^2 + (111 cos(lat1) dlon)^2); pairs of one unit in different
periods up to `lagcutoff()` apart get 1 - |dt|/(lag + 1); V is averaged with
its transpose. With `acreg` (Colella et al. 2019): a unit sits at its first
observation; pairs of different units within the cutoff and at most
`lagdistcutoff()` periods apart get weight 1 (times 1 - |d/`#`| with
`bartlett`, times 1 - |dt|/(lagdist + 1) with `hac`); pairs of one unit up to
`lagcutoff()` periods apart get 1 (Bartlett in time with `hac`), or with
`lagcutoff(0)` only those of the same period; V takes the lower triangle of
acreg's product. Without a panel variable each observation is its own unit.
With the `tsset`/`xtset` time variable (no `time()`) the time values are divided by its delta, so that
`lagcutoff()` and `lagdistcutoff()` count periods (weekly dates with `delta(7)`: `lagcutoff(2)` is two weeks;
`e(conley_tdelta)` holds the delta when it is not 1); with `time()` they are in the units of that variable, as
in both references. Longitudes are not wrapped at +/-180: two points on either side of the date line are as
far apart as their longitudes say (as in both references).

The PPML covariance uses the fitted model's scores with the spatial and
temporal weights defined above. It applies no small-sample correction.
See [how it is tested](../development/REGRESSION.md#spatial-covariance-vceconley).

With fweights the copies of an observation share its location and are
correlated with each other, as on the expanded data (so a tiny cutoff gives
the cluster-by-row VCE, not `vce(robust)`). No eigenvalue adjustment is made
(the uniform kernel need not give a positive semidefinite covariance).
Observations with missing coordinates, time or panel are left out.
`vce(conley)` cannot be combined with `fevce(bootstrap)` or `wildbootstrap()`.
Stored results: `e(vce)` `conley`, `e(vcetype)` `Conley`, `e(title4)`,
`e(conley_lat)`, `e(conley_lon)`, `e(conley_time)`, `e(conley_panel)`,
`e(conley_kernel)`, `e(conley_method)`, `e(conley_cutoff)`, `e(conley_lag)`
(and `e(conley_lagdist)`, `e(conley_hac)` with `acreg`), `e(conley_pairs)`,
`e(conley_periods)`, `e(conley_units)` and, when the delta is not 1, `e(conley_tdelta)`. The header shows the cutoffs.

References: Conley, T. G. 1999. GMM estimation with cross sectional
dependence. *Journal of Econometrics* 92: 1-45. Hsiang, S. M. 2010.
Temperatures and cyclones strongly associated with economic production in the
Caribbean and Central America. *Proceedings of the National Academy of
Sciences* 107: 15367-15372. Colella, F., R. Lalive, S. O. Sakalli, and
M. Thoenig. 2019. Inference with arbitrary clustering. IZA Discussion Paper
12584.

`vce(bootstrap [, bootopts])` gives pairs-bootstrap standard errors (`ppmlhdfe`
has no such option) and stores what `vce(bootstrap)` stores after official
commands, so `estat bootstrap` works; the robust covariance of the fit is
stored in `e(V_modelbased)`. The options are those of `creghdfe`: `reps(#)`
(default 50), `seed(#)`, `cluster(clustvar)`, `strata(varlist)`,
`draws(stata|fast)` (default `stata`), `mse`, `level(#)`, `nodots`/`dots(#)`
and `saving()`. `e(p)` is the p-value of the Wald test `e(chi2)`. Each
replicate refits the model on the drawn observations, weighted by the number
of times each was drawn; the separation checks are repeated, separated
observations are dropped from that replicate, and heterogeneous slopes are
re-estimated. With `draws(stata)`, the results reproduce
`bootstrap _b, reps(#) seed(#): cppmlhdfe ...` to the IRLS tolerance. Weights
are allowed: aweights and pweights weight the resampled observations; with
`cluster()`, each drawn copy of an fweighted observation keeps its weight;
without `cluster()`, fweights are resampled as the observations they
represent, as in `creghdfe` (with `draws(stata)`, as the prefix draws them on
the expanded data). `vce(bootstrap)`, `fevce(bootstrap)` and `wildbootstrap()`
are not allowed with `tagsep()` or `zvarname()` or in a model without regressors
(error 198).

`fevce(bootstrap [, feopts])` gives bootstrap standard errors of the saved
fixed effects (`savefe`, `newvar=`) and of `d()`. Each replicate recovers its
effects as the fit does (minimum-norm coefficients of its d). The standard
error of a level is the standard deviation over the replicates in which the
level is estimable: it was drawn, and its connected set in the full sample
(over all effects) was not split.

- The standard errors are saved in `newvar_se`, in `__fese#__` for
  `__hdfe#__`, and in `name_se` for `d(name)` unless `dse()` gives another name.
  `nreps` (`..._nrep`, `__fenrep#__`) and `ci` (`..._lb`/`..._ub`,
  `__felb#__`/`__feub#__`) work as in `creghdfe`; `ci` needs effects saved by
  `absorb()`. Each run replaces the `__fe*` variables and, with `d2`,
  `_ppmlhdfe_d_se`; other names must be new.
- `sestub(stub)` names the standard errors `stub1`, `stub2`, ..., numbering the
  absorbed intercepts and slopes in the order of `e(dof_table)`.
- A slope saved in `__hdfe#__Slope1` has its standard error in
  `__fese#__Slope1`. It is estimable in replicates where the slope variable
  varies; a replicate that cannot estimate a slope the full fit estimates does
  not estimate that level's intercept either.
- With `vce(bootstrap)`, both use the same replicates. Put the design in `vce()`,
  as in `vce(bootstrap, reps(200) seed(1)) fevce(bootstrap)`. If `fevce()` names
  any of `reps()`, `seed()`, `cluster()`, `strata()` or `draws()`, all five must
  equal those of `vce()`, defaults included (error 198). `level()`, `mse` and
  `dots()` are those of `vce()`.
- With two or more absorbed intercepts, the standard errors of the saved effects
  depend on the normalization: a warning is shown and `e(fe_norm_warning)` is 1.
  That of `d()` does not depend on it.
- Stored results: `e(fevce)`, `e(fe_se)`, `e(fe_nrep)`, `e(fe_lb)`,
  `e(fe_ub)`, `e(fe_dse)`, `e(fe_bs_table)`, `e(fe_N_reps)`,
  `e(fe_split_reps)`, `e(fe_rngstate)`.

`wildbootstrap[(wildopts)]` adds score bootstrap p-values (Kline and Santos,
as boottest computes them for ML): per tested coefficient the model is refit
under H0: b = 0 (the regressor moves into the offset), and each replicate
perturbs the clusters' efficient score contributions and studentizes them,
recentered by cluster shares. `e(b)`, `e(V)` and the coefficient table are not
changed. It needs
`vce(robust)` or one-way `vce(cluster)`; with `vce(robust)` and fweights it also
needs `bootcluster()`. Options as in creghdfe, plus `ci` for
intervals by test inversion (a refit per trial value, about 30-50 per
coefficient); `nonull` is not available. Unweighted, the p-values equal
boottest's after `poisson` with dummies for the same seed. With weights, the
score contributions are weighted. `boottest` leaves them unweighted, so its
results with fweights differ from its results on the expanded data;
`cppmlhdfe` gives the expanded-data results. `wildbootstrap` can be combined
with `fevce(bootstrap)` but not with `vce(bootstrap)`; `nowildtable` hides the
table. Results: `e(wb_method)` =
`score`, `e(wb_t)` (Wald z), `e(wb_score)` (the score statistic the bootstrap
studentizes, shown in the table), `e(wb_p)`, `e(wb_fail)`, `e(wb_ci)` and `e(wb_cistatus)`
with `ci`, `e(wb_reps)`, `e(wb_misreps)`, `e(wb_enumerated)`, `e(wb_N_clust)`,
`e(wb_rngstate)`.

Inference uses normal critical values and a Wald chi-squared test. Residual
degrees of freedom are stored as `e(df)`. The command also reports absorbed-DF
components, nesting, singleton/separation counts, and `e(dof_table)`.
`e(title)` is `HDFE PPML regression`, or `PPML regression` without absorbed
effects (plain text, without `ppmlhdfe`'s help link), and `e(marginsnotok)` is
`ppmlhdfe`'s list. `e(rss)` and `e(rmse)` are `ppmlhdfe`'s statistics of the
final working regression (squared partialled working residuals weighted by the
IRLS weights rescaled to sum to N, or to the fweight total; the root mean square
on N - df_a - rank - df_a_nested). `e(ic2)` counts the partialling
subiterations of the IRLS; it equals `ppmlhdfe`'s with one absorbed effect or
none, and differs with several because the projection algorithms differ.
`e(title2)` and `e(N_hdfe)` count the `absorb()` terms, as `ppmlhdfe`
(`absorb(id##c.x year)` is two); `e(title3)` is `Statistics robust to
heteroskedasticity` with clustering or `vce(conley)`; `e(indepvars)` lists the estimated
regressors as `ppmlhdfe` does (factor levels in `#bn.` form, without base levels
and omitted terms) followed by `_cons`. `e(footnote)` and `e(estat_cmd)` name
`_cppmlhdfe_footnote` and `_cppmlhdfe_estat`; `estat` offers the same subcommands,
`summarize`, `vce` and `ic` with `e(df_m) + 1` degrees of freedom, and
`bootstrap` after `vce(bootstrap)`. With a
constant outcome, `e(b)` and both axes of `e(V)` mark omitted slopes with
`o.` and preserve factor base levels, following `ppmlhdfe`.

`d(name)` saves the sum of fixed effects; `d2` saves it in `_ppmlhdfe_d`.
`predict` supports `xb`, `mu` (default, with `ppmlhdfe_p`'s note "(option mu
assumed; predicted mean of depvar)"), `eta`/`xbd`, `d`, `stdp`, `response`,
`scores`, `pearson`, `deviance`, `anscombe`, and `working`, including after
`estimates store`/`estimates restore`. As in `ppmlhdfe`, models with absorbed
effects need `d()` for predictions other than `xb`. `xb` includes the constant and offset or
log exposure, and excludes the absorbed effects. The new variables carry
`ppmlhdfe_p`'s labels (`Predicted mean of y`, `Linear prediction: xb + d[...]`,
`Pearson residual`, ...). Without absorbed effects, `d` gives 0 (`ppmlhdfe_p`
fails there).

## Limitations

- `ppmlhdfe`'s hidden acceleration-scheduling controls are
  not available; unsupported options exit with an error.
- `septolerance()` is accepted and has no effect; use `mu_tol()` with
  `separation(mu)` to control fitted-mean screening.
- The ado-files and the plugin must come from the same ctools release;
  `cppmlhdfe` exits with an error with an older plugin.
