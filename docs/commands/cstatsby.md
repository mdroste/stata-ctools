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

```stata
cstatsby [exp_list] [, by(varlist[, missing]) total subsets clear saving(filename[, replace double every(#)])
    double basepop(exp) forcedrop nodots dots(#) noisily trace nolegend verbose
    threads(#) compat(statsby)] : command
```

`exp_list`, the options and `command` are those of `statsby`: without an
`exp_list`, the results are `_b` after an estimation command and every scalar
in `r()` after another. Weights, `if` and `in` may be given to `cstatsby` or
to `command`; `statsby` does not allow `pweight`s.

| Option | Description |
|--------|-------------|
| `verbose` | Show the expressions of `_b` and `_se` in the legend, as `statsby` does, and a timing breakdown |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `compat(statsby)` | Run Stata's `statsby` |

## How the groups run

`statsby` runs `command` once for every group on the whole dataset, with an
`if` or `in` range, so its time grows with the number of observations times
the number of groups. `cstatsby` runs the groups in one of two ways.

**In the plugin.** For these commands every group is computed in one parallel
pass over the data, without running `command`:

| Command | Forms | Results |
|---------|-------|---------|
| `count` | `if` and `in` | `r(N)` |
| `summarize` | plain variable names; `detail`, `meanonly`, `format`, `separator()`; `aweight`s, `fweight`s, `iweight`s | every `r()` scalar `summarize` returns |
| `regress` | plain variable names; `noconstant`, `level()`; `aweight`s, `fweight`s, `iweight`s | `_b`, `_se`, `e(N)`, `e(df_m)`, `e(df_r)`, `e(F)`, `e(r2)`, `e(rmse)`, `e(mss)`, `e(rss)`, `e(r2_a)`, `e(ll)`, `e(ll_0)`, `e(rank)` |
| `mean` | plain variable names; `level()`; `fweight`s | `_b`, `_se`, `e(N)`, `e(df_r)` |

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

**In a work frame.** For any other command (or form) the plugin finds the
groups and lists their observations once. Each group's observations are then
copied into a frame, with the variables' labels, formats, characteristics and
`tsset` settings, and `command` runs there; the expressions are evaluated on
the data in memory, as in `statsby`. A group costs what its own observations
cost, so the time grows with the number of observations plus the number of
groups. A command that changes a group's number of observations or variables
stops `cstatsby` with error 459; use `compat(statsby)` for such commands.

**statsby itself** runs, after the note `(cstatsby: run by Stata's statsby)`,
before Stata 16 (no frames), without `by()`, with `noisily` or `trace`, with
a `strL` `by()` variable, with `subsets` for a command not computed in the
plugin, and when `command` reads observations by number (`_n`, `_N`,
*x*`[`*#*`]`), uses time-series operators on `tsset` data, names variables
through wildcards that could reach `statsby`'s temporary variables (or names
none and would read them all), or when an expression reads a variable. Each of
these sees `statsby`'s sorted dataset with its temporary variables.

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

Seconds (StataNow/MP 19.5 on an Apple M4 Pro with 12 ctools threads, other
work running; the median of three runs; three numeric variables and a group
key drawn at random):

| Command | Observations | Groups | `statsby` | `cstatsby` | Speedup |
|---|---:|---:|---:|---:|---:|
| `regress y x1 x2` (`_b _se`) | 100,000 | 100 | 0.474 | 0.012 | 40× |
| `regress y x1 x2` (`_b _se`) | 100,000 | 10,000 | 22.9 | 0.223 | 103× |
| `regress y x1 x2` (`_b _se`) | 1,000,000 | 100 | 0.490 | 0.018 | 27× |
| `regress y x1 x2` (`_b _se`) | 1,000,000 | 10,000 | 35.6 | 0.017 | 2,097× |
| `summarize y` | 100,000 | 100 | 0.054 | 0.006 | 9.0× |
| `summarize y` | 100,000 | 10,000 | 0.545 | 0.007 | 78× |
| `summarize y` | 1,000,000 | 100 | 0.106 | 0.009 | 12× |
| `summarize y` | 1,000,000 | 10,000 | 0.633 | 0.010 | 63× |
| `summarize y, detail` | 100,000 | 100 | 0.108 | 0.013 | 8.3× |
| `summarize y, detail` | 100,000 | 10,000 | 1.074 | 0.011 | 98× |
| `summarize y, detail` | 1,000,000 | 100 | 0.340 | 0.030 | 11× |
| `summarize y, detail` | 1,000,000 | 10,000 | 1.337 | 0.032 | 42× |
| `count if x2 > 0` | 100,000 | 100 | 0.037 | 0.008 | 4.6× |
| `count if x2 > 0` | 100,000 | 10,000 | 0.178 | 0.006 | 30× |
| `count if x2 > 0` | 1,000,000 | 100 | 0.128 | 0.010 | 13× |
| `count if x2 > 0` | 1,000,000 | 10,000 | 0.288 | 0.010 | 29× |
| `mean y x1` (`_b _se`) | 100,000 | 100 | 3.309 | 0.014 | 236× |
| `mean y x1` (`_b _se`) | 100,000 | 10,000 | 186.2 | 0.035 | 5,319× |
| `mean y x1` (`_b _se`) | 1,000,000 | 100 | 13.6 | 0.035 | 390× |
| `mean y x1` (`_b _se`) | 1,000,000 | 10,000 | not run | 0.033 | |
| `ci means y` (work frame) | 100,000 | 100 | 0.363 | 0.075 | 4.8× |
| `ci means y` (work frame) | 100,000 | 10,000 | 13.6 | 1.568 | 8.7× |
| `ci means y` (work frame) | 1,000,000 | 100 | 1.296 | 0.132 | 9.8× |
| `ci means y` (work frame) | 1,000,000 | 10,000 | 114.7 | 1.703 | 67× |

`statsby` ran once where a run takes more than ten seconds; with `mean` on
1,000,000 observations and 10,000 groups it would take about half an hour.
With 10,000 groups of about 10 observations, about one `regress` group in a
hundred has no more observations than coefficients plus one and runs in the
work frame, which is most of `cstatsby`'s 0.22 seconds. In the work frame the
command's own time per group (0.15 milliseconds for `ci means`) is most of the
cost; `cstatsby` adds about 0.02 milliseconds.

The [README benchmark profile](../benchmarks/readme_profile/results.md) times
`statsby` (`regress` by 100 groups), `statsby_sum` (`summarize`),
`statsby_many` (`regress` by firm, 5,000 groups at 1M observations) and
`statsby_generic` (`ci means` by 100 groups) on its 20-variable data.
