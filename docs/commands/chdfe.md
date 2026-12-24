# chdfe

Remove one or more sets of fixed effects from numeric variables. `chdfe` is a
C implementation of `hdfe` by Sergio Correia: it creates the transformed
variables and stores the absorbed degrees of freedom.

`chdfe` is pinned to the version of `hdfe` on SSC (distributed August 6, 2016;
file header `reghdfe 3.2.9 21feb2016`). See
[Attribution](../ATTRIBUTION.md#chdfe) for details.

## Quick start

```stata
sysuse auto, clear
chdfe price weight, absorb(foreign) generate(within_)
summarize within_price within_weight
```

## Syntax

```text
chdfe varlist [if] [in] [aw fw pw], absorb(absvars) generate(prefix) [sample(newvar) options]   (g() as in hdfe)
chdfe varlist [if] [in] [aw fw pw], absorb(absvars) clear [keepvars(varlist) keepids options]
```

Factor variables and time-series operators are allowed in the variable list. Base and omitted
indicators are excluded from output.

`generate()` creates double variables by adding a prefix to each input name.
Expanded terms use the `hdfe` naming convention: names start with `__`, dots
become `__`, and `#` becomes `_X_`. `sample()` creates an indicator equal to 1 for observations used in the transformation and 0 otherwise.

`clear` keeps the selected rows and transformed variables. As in `hdfe`, it also retains the
source variables needed for expanded terms and simple weight variables, but not the absorbed
or cluster variables. `keepvars()`
retains additional variables; to keep the original of a transformed variable,
list a copy with another name. `keepids` retains category IDs as `__ID1__`,
`__ID2__`, etc., and cluster IDs as `__CL1__`, etc. Failed calls restore the
original data.

The results in `e()` replace the active estimation results; use `estimates store`
first to keep them. A failed call can clear `e()` too.

A successful `clear` call replaces the Mata associative array
`varlist_cache`. Each input term maps to a space-separated string of its
actual output names in column order, including the leading blank used by
`hdfe`. For example, after `chdfe y i.a, absorb(id) clear`, use
`mata: asarray(varlist_cache, "i.a")` to find the transformed indicators.
Use `tokens()` to split the result. A missing key returns the empty string.
Failed calls and `generate()` leave the previous map intact.

## Fixed effects and sample

`absorb()` accepts categorical variables, `i.var`, and interactions such as
`firm#year`. It also accepts group-specific slopes: `firm#c.time` removes
slopes, while `firm##c.time` removes intercepts and slopes.
`firm##c.(time age)` allows several slopes. Categorical keys may be strings;
`strL` keys are limited to 2,045 bytes per value.
The number of effects is not limited. Fixed-effect coefficient output is not available. As in `hdfe`, slope variables
cannot carry time-series operators (`firm#c.L.x` is not allowed, error 101);
generate the lagged variable first.

Observations with missing inputs, missing absorbed or cluster categories, or
missing or zero weights are excluded; negative weights are not allowed.
Singletons are dropped repeatedly unless `keepsingletons` is specified. As in
`hdfe`, this includes singletons with frequency weights greater than one. The
transformed variables are missing outside the sample. If no observations
remain, `chdfe` exits with error 2000. A dataset with more than 2,147,483,647
observations returns error 920, even when `if` or `in` selects fewer.

## Options

| Option | Meaning |
|---|---|
| `clustervars(varlist)` | Cluster categories or interactions for absorbed degrees of freedom |
| `dofadjustments(list)` | `all` (default), `none`, or a selection of `pairwise`/`firstpair`, `clusters`, and `continuous` |
| `groupvar(newvar)` | Connected-component IDs for the first pair of nonnested categorical effects |
| `keepsingletons` | Keep singleton categories |
| `tolerance(#)` | Convergence tolerance, at least 1e-16 and below 1; default `1e-8` |
| `maxiterations(#)` | Maximum iterations; default 10,000; `.` for no practical limit. A limit below 1,000 selects hdfe's iteration over the observations |
| `poolsize(#)` | Number of variables, at least 1, from which fixed effects are removed together; default 10. Smaller values use less memory |
| `transform(str)`, `tra()` | `symmetric_kaczmarz` (default), `kaczmarz`, `cimmino`, or hdfe's experimental `random_kaczmarz`/`rand_kaczmarz` (a symmetric sweep in a random but reproducible order; Stata's random-number state is not changed) |
| `acceleration(str)` | `conjugate_gradient`/`cg` (default), `steepest_descent`/`sd`, `aitken`, `none`, or hdfe's experimental `hybrid` (three plain sweeps, then conjugate gradient) |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose`, `verbose(#)`, `verbosity(#)`, `timeit` | Display a timing breakdown after the results (with `#` from 1 to 5) |

As in `hdfe`, `chdfe` reports the singletons it drops and the number of
iterations. With two to eight categorical effects, `chdfe` solves for the
coefficients of the effects instead of iterating over the observations. It does
so with slopes too, when the sample has 50,000 rows or more, at least one effect
has an intercept, and there are at most 16 intercepts and slopes. The reported
number of iterations is 1 when one factorization gives the solution. This
requires that the effects other than the largest have about 1,000 levels or
fewer in total and that factoring costs less than iterating. Other models use
hdfe's iteration over the observations, as do weights that differ by a factor of
more than 1e8 and any `transform()` or `acceleration()`, even the default. With
`kaczmarz` and conjugate gradient, `chdfe` displays hdfe's warning that the
iteration is unlikely to converge; this choice is less accurate than the
others. Iteration counts and intermediate estimates may differ from `hdfe`'s
even when the final estimates agree. If the iteration does not converge,
`chdfe` exits with error 430. `groupvar()` requires the `pairwise` or
`firstpair` adjustment; if there is no eligible pair, the variable is not
created. With more than two categorical effects, the degrees of freedom are
generally an upper bound, as in `hdfe`.

If the nonzero weights, slopes, or variable values in the sample, or their
squared norms, span too wide a range to normalize, `chdfe` exits with error 498
and creates no output. Rescale or restrict the affected input.

## Saved results

`chdfe` stores the results of `hdfe`: `e(df_a)`, `e(N_hdfe)`, `e(N_hdfe_extended)`,
`e(mobility)`, `e(M_due_to_nested)`, and the per-effect scalars `e(Kj)`,
`e(Mj)`, `e(Mj_exact)`, `e(Mj_nested)`, and `e(Gj)`. `e(absvars)` and
`e(extended_absvars)` name the effects. `e(cmd)` is `chdfe`.

It also stores `e(N)` (the rows used, also with fweights), `e(num_singletons)`, `e(iteration)`,
`e(converged)`, and `e(dofmethod)`. `chdfe, version` reports the ctools release
and stores `e(version)`.

## Examples

```stata
sysuse nlsw88, clear
chdfe wage hours, absorb(industry occupation) generate(within_)
chdfe wage hours [aw=ttl_exp], absorb(industry occupation) generate(r_) sample(used)
chdfe wage hours, absorb(industry##c.age) clear keepvars(industry age)
```

See also [creghdfe](creghdfe.md) and `help chdfe` in Stata.
