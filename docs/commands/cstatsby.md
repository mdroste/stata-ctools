# cstatsby

Run a command on each group of observations and collect its results in a
dataset with one observation per group. `cstatsby` has the syntax and results
of Stata's `statsby`.

`cstatsby` is pinned to `statsby.ado` 3.7.2 (April 9, 2024). See
[Attribution](../ATTRIBUTION.md#cstatsby).

```stata
sysuse auto, clear
cstatsby _b _se e(N), by(foreign rep78) clear: regress price mpg weight
list
```

## Syntax

```text
cstatsby [exp_list] [, by(varlist[, missing]) total subsets clear saving(filename[, replace double every(#)])
    double basepop(exp) forcedrop force nodots dots(#) noisily trace nolegend verbose
    threads(#) compat(statsby)] : command
```

`exp_list`, the options and `command` are those of `statsby`: without an
`exp_list`, the results are `_b` after an estimation command and every scalar
in `r()` after another. Weights, `if` and `in` may be given to `cstatsby` or
to `command`; `statsby` does not allow `pweight`s.

| Option | Description |
|--------|-------------|
| `force` | Run a `svy` command, which is otherwise refused (error 199), as in `statsby` |
| `verbose` | Show the expressions of `_b` and `_se` in the legend, as `statsby` does, and a timing breakdown |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `compat(statsby)` | Run Stata's `statsby` |

## How the groups run

`statsby` runs `command` once for every group on the whole dataset, with an
`if` or `in` range, so its time grows with the number of observations times
the number of groups. `cstatsby` finds the groups once and chooses how to
compute the requested results.

**In the plugin.** For these commands, without `basepop()`, every group is
computed in one parallel pass over the data, without running `command`:

| Command | Forms | Results |
|---------|-------|---------|
| `count` | `if` and `in` | `r(N)` |
| `summarize` | plain variable names; `detail`, `meanonly`, `format`, `separator()`; `aweight`s, `fweight`s, `iweight`s | every `r()` scalar `summarize` returns |
| `regress` | plain variable names, at most 60 regressors; `noconstant`, `level()`; `aweight`s, `fweight`s, `iweight`s | `_b`, `_se`, `e(N)`, `e(df_m)`, `e(df_r)`, `e(F)`, `e(r2)`, `e(rmse)`, `e(mss)`, `e(rss)`, `e(r2_a)`, `e(ll)`, `e(ll_0)`, `e(rank)` |
| `mean` | at most 60 plain variable names; `level()`; `fweight`s | `_b`, `_se`, `e(N)`, `e(df_r)` |

The plugin computes only the groups whose results it can vouch for. A
`regress` group with no more observations than coefficients plus one, a
regressor without variation or nearly collinear with the others (where
`regress` could omit it), no variation of the dependent variable or a
near-perfect fit runs `regress` in a work frame (below), as does a `mean`
group of one observation. When the first call of `command` on the whole
sample, which `statsby` makes to name the result variables, would not be
reproduced (a regressor collinear on the whole sample, a negative weight that
`summarize` refuses, a noninteger frequency weight), every group runs in the
work frame. With `regress` and `mean` the last group runs there too, so that
`e()` holds its results as after `statsby`.

**Common calculations after Stata checks the command.** For `ci means` of
one numeric variable, `cstatsby` uses the plugin's grouped counts, means and
variances to compute standard errors and Student's t intervals. This covers
`level()`, analytic and frequency weights. Poisson intervals and exposure
variables use the work frame. For arithmetic on `summarize` results, such as
`iqr=(r(p75)-r(p25))`, the plugin computes each input once per group and
Stata evaluates the expression over the result rows.

For `mean` with analytic weights and unweighted `correlate` with two
variables, Mata can compute the usual results directly from each group's
complete observations. Simple robust regressions use Stata's built-in
regression routine for coefficients, standard errors and selected fit
statistics. Exceptional groups and the final estimation use the original
command.

**In a work frame.** For other commands and expressions the plugin lists
each group's observations once. The observations are then
copied into a frame, with the variables' labels, formats, characteristics and
`tsset` settings, and `command` runs there; the expressions are evaluated on
the data in memory, as in `statsby`. The observations are in the order of the
dataset or, where `statsby` sorts `tsset` data (for a command that accepts
`in`), by panel and time. A group costs what its own observations
cost, so the time grows with the number of observations plus the number of
groups. A command that changes a group's number of observations or variables,
or the order of the variables, stops `cstatsby` with error 459; use
`compat(statsby)` for such commands.

**statsby itself** runs, after the note `(cstatsby: run by Stata's statsby)`,
before Stata 16 (no frames), without `by()` or with more than 64 `by()` variables,
above 2,147,483,647 observations, for `statsby`'s old syntax without a colon, with
`noisily` or `trace`, with `subsets` for a command not computed in the plugin, and
when `command` reads observations by number (`_n`, `_N`, *x*`[`*#*`]`), uses time-series operators on `tsset` data, names variables
through wildcards that could reach `statsby`'s temporary variables (or names
none and would read them all), or when an expression reads a variable. Each of
these sees `statsby`'s sorted dataset with its temporary variables. With
`compat(statsby)` it runs without the note.

`by()` variables cannot be `strL` (error 109), as in `statsby`. `recast str2045`
converts one whose text fits.

## Results

The result dataset is the one `statsby` makes: the `by()` variables with
their storage types, value labels and variable labels; one variable per
result (`float`, or `double` with `double`), named and labeled as `statsby`
names and labels them; observations sorted by the `by()` variables; the data
label `statsby: command`. `r(N_groups)` (or `r(N_subsets)`) and `r(by)` are
stored, and `e()` is left as `statsby` leaves it.

The values agree with `command`'s to at least seven significant figures;
counts and `by()` values are identical. The plugin sums in the order of the
observations, in double-double precision as `summarize` forms its sums, so
its results do not depend on the number of threads. The legend, dots, notes,
messages and return codes are `statsby`'s, including its own failures: a
string `by()` variable with `total` is error 109, and no group at all is
error 198 after the data are replaced by the empty result dataset.

## Differences from statsby

- Nothing in memory changes before the result dataset is complete, apart from
  what `command`'s first call does, as in `statsby`: an error or Break leaves
  the data and their sort order as they were, where `statsby` can leave them
  sorted by the `by()` variables.
- `e(cmdline)` of the last group's results has no `in` range.
- With `saving()`, the data are left sorted as `statsby` sorts them;
  observations with the same `by()` values, which `statsby` puts in a random
  order, can be in another order. The same holds for result rows with the
  same `by()` values (`total` or `subsets` with missing keys).
- Each group's command in the work frame sees only the group's observations
  and the dataset's own variables; `statsby` shows it the whole dataset with
  its temporary variables (the cases where that matters run `statsby`).

## Performance

`statsby` runs the command once per group, each time on the whole dataset, so
its time grows with observations times groups. The commands `cstatsby` computes
in the plugin take one pass over the data however many groups there are, and gain
most when there are many. In the work frame the command's own time per group is
most of the cost.

Groups with no more observations than coefficients plus one run `regress` in the
work frame, so many very small groups are slower than fewer large ones.

The [README benchmark profile](../benchmarks/readme_profile/results.md) times `regress` by 100
groups (`statsby`) and by firm (`statsby_many`), `summarize` (`statsby_sum`) and
`ci means` (`statsby_generic`) on its 20-variable data. See
[how it is run](../performance/README.md#run-from-stata).
[Additional timings](../../benchmarks/cstatsby.do) cover weighted results,
expressions, correlations, robust regressions and different group sizes.
