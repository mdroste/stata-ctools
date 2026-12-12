# ccollapse

`ccollapse` replaces the dataset in memory with a dataset of summary statistics, one observation per `by()` group. It takes the syntax of Stata's `collapse` and produces the dataset `collapse` produces. The statistics are computed in parallel in the ctools plugin.

`ccollapse` reimplements `collapse` as shipped with StataNow 19.5 (`collapse.ado` 6.2.2); see [Attribution](../ATTRIBUTION.md#ccollapse).

## Syntax

```stata
ccollapse clist [if] [in] [weight] [, by(varlist) cw fast clabel frame(name) compat(collapse) threads(#) verbose]
```

`clist` is any combination of

```stata
[(stat)] varlist
[(stat)] target_var = varname
```

with `stat` one of `mean` (the default), `median`, `p1` to `p99`, `sd`, `semean`, `sebinomial`, `sepoisson`, `sum`, `rawsum`, `count`, `percent`, `max`, `min`, `iqr`, `first`, `last`, `firstnm` and `lastnm`. Variables in `clist` may carry time-series operators. `aweight`s, `fweight`s, `iweight`s and `pweight`s are allowed, with `collapse`'s restrictions on the standard-error statistics.

| Option | Meaning |
| --- | --- |
| `by(varlist)` | Groups over which the statistics are calculated; numeric or string |
| `cw` | Casewise deletion: leave out observations with a missing value in any source variable |
| `fast` | Accepted; no effect (see below) |
| `clabel` | Label targets "stat of varname" (an undocumented option of `collapse`) |
| `frame(name)` | Accepted and has no effect, as in `collapse` |
| `compat(collapse)` | Run `collapse` to reproduce its summation order and weighted percentile ranks. |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown |

## Saved results

`ccollapse` leaves these global scalars:

| Scalar | Content |
| --- | --- |
| `_ccollapse_nobs` | Observations used |
| `_ccollapse_ngroups` | Groups |
| `_ccollapse_threads` | Threads used |
| `_ccollapse_method` | How the groups were found: 1 one group, 2 observations already in order, 3 whole-number keys in a small range, 4 hash table, 5 sort |
| `_ccollapse_time_load`, `_time_sample`, `_time_group`, `_time_stats`, `_time_store`, `_time_total` | Seconds per step in the plugin |

## Speed and failures

`ccollapse` finds the groups without sorting the data when it can, so it is fastest when the data are already sorted by the `by()` variables or when the keys are whole numbers in a small range. The data in memory are not changed until all statistics are computed, so an error or Break leaves them as they were; no `preserve` copy is made.

Use `ccollapse (p50) x [aw=w], compat(collapse)` to reproduce a boundary
decision made by the installed `collapse`. This runs the original command
under the caller's version and leaves ctools timing and result scalars untouched.

## Differences from collapse

`ccollapse` gives the same results as `collapse`, except as follows.

- **Exact agreement.** `count`, `percent`, `min`, `max`, `first`, `last`, `firstnm`, `lastnm`, the percentiles and `iqr` are identical, apart from the weighted percentiles described next. `sum`, `rawsum`, `mean`, `sebinomial` and `sepoisson` are identical on data sorted by the `by()` variables.
- **Weighted percentiles.** Positive weights use `collapse`'s boundary rule, including its absolute 1e-6 tolerance just above a cumulative-weight boundary. Rounding of inexact weights can still change which adjacent values are selected; the difference can be half their gap. These percentiles are independent of observation order and thread count. Nonpositive iweight totals use `collapse`'s rescaled rule; a zero total gives missing.
- **Order of summation.** On data not sorted by the `by()` variables, `collapse` sums each group in an order that changes from run to run, so two runs can give sums that differ in the last digits. `ccollapse` sums in the order of the observations and gives the same result on every run and for any number of threads.
- **Standard deviations.** Stata/MP forms the sum of squared deviations of a group in as many pieces as it has processors, so `sd` and `semean` from `collapse` change in the last digit with `set processors`. With one processor `ccollapse` matches `collapse` exactly for unweighted, `fweight`ed and `iweight`ed data; with `aweight`s the two can differ in the last digit.
- **`fast`** has no effect: there is no copy of the data to skip.
- **`sepoisson`** is computed for groups whose total reaches 2^31, where `collapse` stores a value that is not a number.
- **Results beyond the largest double.** A result that overflows past Stata's largest double (about 8.99e307), such as the `sum` or `iqr` of values near that limit, is stored as missing (`.`); `collapse` stores the raw IEEE value, which Stata lists as `.z_`.
- **A `by()` variable may also be a source** (under another target name): `ccollapse (count) n = id, by(id)`. `collapse` stops with "failed to setup collapse problem".
- **strL variables.** The plugin cannot write strL values. With a strL `by()` or source variable `ccollapse` calls `collapse`.
- **Old versions.** Under `version 4` or earlier `ccollapse` calls `collapse`, which runs its old command.
- **`graphbar()`**, the undocumented option `graph bar` passes to `collapse`, is not available.

## Performance

Seconds on 10 million observations (Windows, Ryzen 9950X, 16 threads, StataNow 19.5 MP with 4 processors; the smallest of three runs for `ccollapse` and `gcollapse`, one run for `collapse`; `collapse` and `gcollapse` with `fast`). The machine was running other jobs, so read the ratios as approximate.

| Workload | `collapse` | `gcollapse` | `ccollapse` | vs `collapse` | vs `gcollapse` |
| --- | ---: | ---: | ---: | ---: | ---: |
| `(mean) x1 x2 x3, by(id)`: 1M groups, data sorted by `id` | 0.33 | 0.40 | 0.07 | 4.7× | 5.7× |
| `(mean) x1 x2 x3, by(year)`: 30 groups | 0.61 | 0.62 | 0.06 | 9.9× | 10× |
| `(mean) (sd) (count) (sum), by(g1 g2)`: 50,000 groups | 0.77 | 0.91 | 0.08 | 9.4× | 11× |
| `(mean) x1 x2 (max) x3, by(code)`: 1,000 string keys | 0.69 | 1.35 | 0.09 | 7.9× | 15× |
| `(median) x1 (p90) x2, by(g1)`: 1,000 groups | 1.03 | 0.88 | 0.09 | 12× | 10× |
| `(mean) x1 x2 (sd) x1 (p50) x2`: no `by()` | 0.12 | 0.43 | 0.05 | 2.6× | 9.2× |
| `(sum) x1 x2, by(big)`: 235,000 sparse integer keys | 0.69 | 0.69 | 0.12 | 5.6× | 5.7× |
| `(mean) x1 x2 (sd) x3 [aw=w], by(g1)` | 1.35 | 1.28 | 0.08 | 16× | 15× |
| Ten statistics, `by(year g2)`: 1,500 groups | 0.91 | 1.59 | 0.09 | 10× | 18× |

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
