# crangestat

`crangestat` computes statistics over windows of a numeric key, optionally
within groups, and stores them in new variables. Window bounds are inclusive.

```stata
webuse grunfeld, clear
crangestat (mean) mean_invest=invest (sd) sd_invest=invest, ///
    interval(year -2 0) by(company)
```

For a row with key `year`, this example uses observations of the same company
whose keys lie between `year - 2` and `year`. A bound is a number (added to the key),
`.` for an unbounded endpoint, or a numeric variable holding the bound itself for
each observation, as in `rangestat`.
Without an explicit output name, `(mean) price` creates `price_mean`.

Supported statistics include `count`, `obs`, `missing`, `mean`, `sum`, `min`,
`max`, `sd`, `variance`, `median`, `iqr`, `first`, `last`, `firstnm`, `lastnm`,
and the percentiles listed in [the help file](../../build/crangestat.sthlp).
Percentiles, `median` and `iqr` use Stata's `_pctile` definition. `if` and `in`
restrict the observations that enter windows and receive results, as in
`rangestat`. `(cov)`, `(corr)` and `(reg)` run in the plugin, also with variable
bounds, exclusions and strL keys; windows where rounding could affect the result
are recomputed in Mata. User-written functions run in Mata. All use `rangestat`'s
output names. With
`casewise`, observations with a missing value in any variable of a statistic
are left out of that statistic's windows, as in `rangestat`; this applies to
every statistic. `describe`,
`local(name)` and `nocheck` are accepted as in `rangestat`, and `r(newvars)` and
`r(rangestat_version)` are returned. Variable ranges may have spaces around the
dash (`x1 - x3`). `excludeself` omits the current
row from its window; `threads(#)` limits workers and `verbose` reports timings.
`by()` variables may be strL, with text of any length and binary values.

## Quick start

```stata
sysuse auto, clear
crangestat (mean) nearby_price=price, interval(mpg -2 2) by(foreign)
list mpg price nearby_price in 1/5
```

## Syntax

```text
crangestat (stat) [newvar=]varname [...] [if] [in] [weight], interval(key low high) [options]
```

Repeat `(stat) varlist` to request more statistics. Omitting `(stat)` requests
means. Bounds are inclusive: numbers are offsets from the key, variables
contain absolute bounds, and `.` leaves an endpoint unbounded.

## Options

| Option | Purpose |
| --- | --- |
| `interval(key low high)` | Numeric key and lower/upper bounds; required |
| `by(varlist)` | Restrict windows to each group |
| `excludeself` | Exclude the current observation |
| `excludeby(varlist)` | Exclude all observations sharing the current row's group |
| `casewise` | Exclude rows missing any input to a statistic |
| `describe`, `local(name)` | Describe outputs or store their names in a local macro |
| `threads(#)`, `verbose` | Set the thread limit or display timings; `threads(0)` uses the ctools setting |
| `snapshot`, `fast` | Use `preserve` for recovery or skip recovery; mutually exclusive |
| `compat(rangestat)` | Reuse user-written Mata results across equal bounds within groups, as in `rangestat` |
| `nocheck` | Disable callback reuse, even with `compat(rangestat)` |

The default evaluates a user function once per nonempty window. With
`compat(rangestat)`, the last eligible observation in key and original row
order represents each distinct pair of bounds in its group. Callbacks run
in key order at those representatives and results are copied to matching
rows. This affects random draws and other stateful functions. It requires a
second ordering of the sample and is opt-in. `nocheck`, `excludeself` and
`excludeby()` force separate calls. Built-in statistics use their usual paths.

## Stored results

`r(newvars)` lists the generated variables. `r(rangestat_version)` identifies
the reference version. Run `help crangestat` for timing scalars and the full
statistic list.

## Leave-group-out statistics and weights

Two ctools additions:

```stata
webuse nlswork, clear
crangestat (mean) peer_wage=ln_wage (sum) peer_hours=hours, ///
    interval(year 0 0) by(ind_code) excludeby(occ_code)
crangestat (mean) wpeer_wage=ln_wage [aw=hours], ///
    interval(year 0 0) by(ind_code) excludeby(occ_code)
```

`excludeby(varlist)` leaves out of each window the current row and every row
with the same values of `varlist`. Here each row gets
the mean log wage and total hours of the other occupations in its industry and
year, however many rows its own occupation has there. Values compare as `by()` groups them
(each missing code equals only itself); string and strL variables are allowed.
Left-out rows are treated as `excludeself` treats the current row: `obs` counts
them, `missing` counts them as missing, and `first`/`last` are missing at a
left-out endpoint. With a unique variable the results are those of
`excludeself`. It applies to every statistic, quantiles included, and to
`(cov)`, `(corr)`, `(reg)` and Mata functions.

`aweight`, `fweight`, `iweight` and `pweight` follow `collapse`:

- `count` is the number of values with aweights and the sum of the weights
  otherwise.
- `sum` is `sum(w*x)` (times `n/W` with aweights), and `mean` is `sum(w*x)/W`.
- `variance` and `sd` use `W-1` (with aweights, `(n/W)` and `n-1`).
- Percentiles, `median` and `iqr` use `_pctile`'s weighted definition.
  Positive weights use its relative boundary tolerance, 1e-7 of the window's
  total weight, on both sides of the crossing. If both sides are within
  tolerance, the crossing value is selected unless the cumulative total
  equals the target exactly. This differs from `collapse` near a boundary.
- `skewness` and `kurtosis` use weighted moments, as `summarize, detail` does,
  and allow only aweights and fweights (error 135).
- `min`, `max`, `first`, `last`, `firstnm`, `lastnm`, `obs` and `missing` do
  not use the size of the weight, only whether it is zero or missing (see below).

An observation with a missing or zero weight is treated in every window as if
its values were missing, but still gets its own results. As in `collapse`,
`crangestat` exits with error 401 for noninteger fweights, with error 402 for
negative aweights, fweights or pweights, and with error 135 for `sd` or
`variance` with pweights. Weights are not allowed with `(cov)`, `(corr)`,
`(reg)` or Mata functions (error 101). Sums are formed in key order rather than
observation order, so the last digits can differ from `collapse`. `sd` and
`variance` come from running sums and agree with `rangestat` to about 8
significant digits (relative differences up to about 2e-8); counts, sums,
means and percentiles agree to about 12 digits or better.

## Errors and missing keys

Output names must be new, distinct variable names, so a target cannot reuse the
name of a source or key variable. If `crangestat` fails or you press Break, the
new variables are dropped (no copy of the data is written to disk); `snapshot`
uses `preserve` instead, and `fast` does not restore anything. Observations
with a missing key are left out of every window, including unbounded windows
and with `excludeself`.
