# ccollapse

`ccollapse` replaces the dataset in memory with a dataset of summary statistics, one observation per `by()` group. It takes the syntax of Stata's `collapse` and produces the dataset `collapse` produces. The statistics are computed in parallel in the ctools plugin.

`ccollapse` reimplements `collapse` as shipped with StataNow 19.5 (`collapse.ado` 6.2.2); see [Attribution](../ATTRIBUTION.md#ccollapse).

## Syntax

```text
ccollapse clist [if] [in] [weight] [, by(varlist) cw fast clabel frame(name) compat(collapse) threads(#) verbose]
```

`clist` is any combination of

```text
[(stat)] varlist
[(stat)] target_var = varname
```

with `stat` one of `mean` (the default), `median`, `p1` to `p99`, `sd`, `semean`, `sebinomial`, `sepoisson`, `sum`, `rawsum`, `count`, `percent`, `max`, `min`, `iqr`, `first`, `last`, `firstnm` and `lastnm`. Variables in `clist` may carry time-series operators. `aweight`s, `fweight`s, `iweight`s and `pweight`s are allowed, with `collapse`'s restrictions on the standard-error statistics.

`percent` is the group's nonmissing observations (with weights, their total weight) as a percentage of those in all groups. `sebinomial` is missing unless every value is 0 or 1. `sepoisson` is the square root of the sum, rounded to an integer, divided by the number of values; it is missing if a value is negative. With `aweight`s, `sum` is the weighted mean times the number of nonmissing observations.

| Option | Meaning |
| --- | --- |
| `by(varlist)` | Groups over which the statistics are calculated; numeric or string |
| `cw` | Casewise deletion: leave out observations with a missing value in any source variable |
| `fast` | Passed on when `collapse` runs, otherwise no effect (see below) |
| `clabel` | Label targets "stat of varname" (an undocumented option of `collapse`) |
| `frame(name)` | Accepted and has no effect, as in `collapse` |
| `compat(collapse)` | Run `collapse` to reproduce its summation order and weighted percentile ranks. |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown |

## Stored results

`ccollapse` leaves these global scalars:

| Scalar | Content |
| --- | --- |
| `_ccollapse_nobs` | Observations used |
| `_ccollapse_ngroups` | Groups |
| `_ccollapse_threads` | Threads used |
| `_ccollapse_method` | How the groups were found: 1 one group, 2 observations already in order, 3 whole-number keys in a small range, 4 hash table, 5 sort |
| `_ccollapse_time_load`, `_time_sample`, `_time_group`, `_time_stats`, `_time_store`, `_time_total` | Seconds per step in the plugin. Starting at 16,384 observations, grouped requests can apply sample restrictions and assign groups while reading the data. The plugin counts this work under `load` and reports 0 for `sample`. |

## Speed and failures

`ccollapse` finds the groups without sorting the data, except with very long string keys or few observations. It evaluates most `if` conditions itself while it reads the data; conditions with random numbers, `sum()`, `strL` variables or functions that [`cgenerate`](cgenerate.md) does not have are evaluated by Stata first. The data in memory are not changed until all statistics are computed, so an error or Break leaves them as they were. This needs no copy of the data, except on Stata 14 and 15, where `ccollapse` uses `preserve` while it replaces the dataset.

Use `ccollapse (p50) x [aw=w], compat(collapse)` to reproduce a boundary
decision made by the installed `collapse`. This runs the original command
under the caller's version and leaves ctools timing and result scalars untouched.

## Differences from collapse

`ccollapse` gives the same results as `collapse`, except as follows.

- **Exact agreement.** `count`, `percent`, `min`, `max`, `first`, `last`, `firstnm`, `lastnm`, the percentiles and `iqr` are identical, apart from the weighted percentiles described next. `sum`, `rawsum`, `mean`, `sebinomial` and `sepoisson` are identical on data sorted by the `by()` variables.
- **Weighted percentiles.** Positive weights use `collapse`'s boundary rule, including its absolute 1e-6 tolerance just above a cumulative-weight boundary. Rounding of inexact weights can still change which adjacent values are selected; the difference can be half their gap. These percentiles are independent of observation order and thread count. Nonpositive iweight totals use `collapse`'s rescaled rule; a zero total gives missing.
- **Order of summation.** On data not sorted by the `by()` variables, `collapse` sums each group in an order that changes from run to run, so two runs can give sums that differ in the last digits. `ccollapse` sums in the order of the observations and gives the same result on every run and for any number of threads.
- **Standard deviations.** Stata/MP forms the sum of squared deviations of a group in as many pieces as it has processors, so `sd` and `semean` from `collapse` change in the last digit with `set processors`. With one processor `ccollapse` matches `collapse` exactly for unweighted, `fweight`ed and `iweight`ed data; with `aweight`s the two can differ in the last digit.
- **`fast`** has no effect when `ccollapse` computes the statistics. It is passed to `collapse` when that runs (`compat(collapse)`, strL variables, old versions).
- **`sepoisson`** is computed for groups whose total reaches 2^31, where `collapse` stores a value that is not a number.
- **Results beyond the largest double.** A result that overflows past Stata's largest double (about 8.99e307), such as the `sum` or `iqr` of values near that limit, is stored as missing (`.`); `collapse` stores the raw IEEE value, which Stata lists as `.z_`.
- **A `by()` variable may also be a source** (under another target name): `ccollapse (count) n = id, by(id)`. `collapse` stops with "failed to setup collapse problem".
- **strL variables.** The plugin cannot write strL values. With a strL `by()` or source variable `ccollapse` calls `collapse`.
- **Old versions.** Under `version 4` or earlier `ccollapse` calls `collapse`, which runs its old command.
- **`graphbar()`**, the undocumented option `graph bar` passes to `collapse`, is not available.

## Performance

When a request uses only `first`, `last`, `firstnm` and `lastnm` without
`by()`, `if`, weights or `cw`, `ccollapse` can read directly from the ends
of the selected range. If a search finds only missing values in the first
512 observations it checks, the command loads the columns for a full search.
For grouped requests, each search can stop once it has a value for every group.

To time sums, counts, percentages, extrema, standard deviations, standard
errors and row selections, run `do benchmarks/ccollapse.do build 7 0 operations`
from the repository root. Use `do benchmarks/ccollapse.do build 7 0 sd` to
compare standard deviations across ordered and unordered groups, with
weights, missing values and multiple source columns.
The [benchmark script](../../benchmarks/ccollapse.do)
reports whole-command times for 20,000 to 1,000,000 observations.

The [README benchmark profile](../benchmarks/readme_profile/results.md) times four requests on its
20-variable data, against `collapse`, `gcollapse` and `fcollapse`: means by a
numeric key, several statistics, a string key, and weighted means;
see [how it is run](../performance/README.md#run-from-stata).

## Examples

```stata
sysuse auto, clear
ccollapse price mpg, by(foreign)

sysuse auto, clear
ccollapse (mean) price (sd) sd_price=price (median) med_price=price (count) n=price, by(rep78)

webuse census, clear
ccollapse (p25) medage (p75) p75=medage (iqr) iqr=medage [fweight=pop], by(region)

sysuse auto, clear
ccollapse (first) make (last) last_make=make (max) price, by(foreign)
```
