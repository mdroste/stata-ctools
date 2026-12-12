# cegen

Create a variable from a function of the data. `cegen` has the syntax and
results of Stata's `egen`.

`cegen` is pinned to `egen` as it ships with Stata (`egen.ado` 3.4.2, April 13, 2020),
and its `xtile()` to `egenmore`'s (`_gxtile.ado` 2.1, January 14, 2019, by Ulrich
Kohler and Nicholas J. Cox).
See [Attribution](../ATTRIBUTION.md#cegen) for the authors of the functions.

## Quick start

```stata
sysuse auto, clear
cegen double mean_price = mean(price), by(foreign)
list foreign price mean_price in 1/5
```

## Syntax

```stata
cegen [type] newvar = fcn(arguments) [if] [in] [, by(varlist) fcn_options compat(egen) threads(#) verbose]
by varlist: cegen [type] newvar = fcn(arguments) [if] [in] [, fcn_options]
```

`by()` does not require sorted data and does not sort. The `by` prefix
requires data sorted by `varlist`.

| Option | Meaning |
|---|---|
| `by(varlist)` | Compute the function within groups. Missing values of the by-variables form groups; each missing code (`.`, `.a`, ...) is a separate group. |
| `compat(egen)` | Pass the original expression to `egen`, including observation subscripts. |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown (ctools addition). |

## Functions

Functions marked (by) accept `by()` and the `by` prefix.

| Family | Functions |
|---|---|
| Statistics of an expression (by) | `count()`, `mean()`, `total()` [`missing`], `sd()`, `min()` and `max()` [`missing`], `median()`, `pctile()` [`p(#)`, `altdef`, `weights(exp)`], `iqr()`, `mad()`, `mdev()`, `skew()`, `kurt()` |
| One value per observation (by) | `std()` [`mean(#) sd(#)`], `pc()` [`prop`], `rank()` [`field`, `track`, `unique`], `mode()` [`minmode`, `maxmode`, `nummode(#)`, `missing`], `seq()` [`from(#) to(#) block(#)`], `xtile()` [`nquantiles(#)`, `percentiles(numlist)`, `cutpoints(varname)`, `weights(exp)`, `altdef`] |
| Across variables | `rowtotal()` [`missing`], `rowmean()`, `rowsd()`, `rowmin()`, `rowmax()`, `rowmedian()`, `rowpctile()` [`p(#)`], `rowfirst()`, `rowlast()`, `rowmiss()`, `rownonmiss()` [`strok`], `anycount()`, `anymatch()`, `anyvalue()` [`values(numlist)`], `diff()` |
| Groups, bins, and sequences | `group()` [`missing`, `autotype`, `label`, `label(name, replace truncate(#))`], `tag()` [`missing`], `cut()` [`at(numlist)`, `group(#)`, `icodes`, `label`], `fill()`, `ma()` [`t(#) nomiss`] |
| Strings | `concat()` [`punct() decode maxlength(#) format(%fmt)`], `ends()` [`punct() head last tail trim`] |

The names `egen` kept from before Stata 9 are accepted: `sum()`, `any()`,
`eqany()`, `neqany()`, `rfirst()`, `rlast()`, `rmax()`, `rmean()`, `rmin()`,
`rmiss()`, `robs()`, `rsd()`, and `rsum()`.

`exp` may be any Stata expression. An expression other than a variable name is
first evaluated with `generate` (within by-groups if it uses `_n`, `_N`,
subscripts, or `sum()`), which takes one extra pass over the data.

## xtile()

```stata
cegen [type] newvar = xtile(exp) [if] [in] [, nquantiles(#) | percentiles(numlist) | cutpoints(varname)
    weights(exp) altdef by(varlist)]
```

`xtile()` numbers the observations by the quantile group of `exp` within each
by-group, as `egen newvar = xtile(exp)` does with `egenmore` installed: the
cut points are `_pctile`'s percentiles of the group's nonmissing values, and
an observation is in category 1 when `exp` is at most the first cut point and
in category k + 1 when it is above the k-th. Cut points that repeat (ties) skip
the numbers between, so categories are not always consecutive.

| Option | Meaning |
|---|---|
| `nquantiles(#)` | # groups of about equal size (cut points at the percentiles 100k/#); the default is 2, the median; at most 16,777,216, the largest count a `float` holds exactly. |
| `percentiles(numlist)` | Cut points at these percentiles, in ascending order, each strictly between 0 and 100; repeats are allowed. The values are those `_pctile` reads from the text as typed: every digit of a number (`numlist` shows only 13), and ranges such as `10(3.3)90` expanded as Stata expands them internally. |
| `cutpoints(varname)` | Cut points from the nonmissing values of `varname` over all observations, as Stata's `xtile` command takes them (the same for every by-group and whatever `if` and `in` select). Not combined with the other options. A sample without a nonmissing value of `exp` stops with r(2000), as `xtile` does. |
| `weights(exp)` | Analytic weights for the percentiles (`_pctile [aw=exp]`). Observations with zero or missing weights get a category but do not count in the percentiles; a group without a positive weight is all category 1; a negative weight is an error. |
| `altdef` | `_pctile`'s alternative percentile definition. Not with `weights()`. |

The result is the type before `newvar` (`float` by default), widened by
`replace` when an integer type cannot hold the categories, as in `egen`.

Compared with `egenmore`'s `xtile()`, `cegen` also takes an expression (not
only a variable name) and `cutpoints()`, and allows `nquantiles()` above 1,601 and more than 1,601 percentiles,
where `egenmore` stops with r(123) (above 4,097 quantiles, r(198)).

Compared with Stata's `xtile` command run in each group, the categories are
the same, except that `xtile` leaves observations with zero or missing weights
out of the sample (they get missing), also accepts `fweight`s and `pweight`s, and refuses more quantiles than
observations plus one; `xtile` always creates a `byte` (or wider) variable.

`pctile()` with `altdef` or `weights()` computes `_pctile`'s percentile with
those options within each group; without them it is `egen`'s `pctile()`.

## Results compared with egen

- **By-groups.** `egen` adds up each group in the order of the observations.
  `cegen` does the same, so on data sorted by the by-variables the two give
  identical values. On unsorted data `egen` sorts first, and Stata's sort
  orders ties at random, so `egen`'s own sums can differ in the last digits
  from run to run; `cegen` gives the same value every time.
- **No by-groups.** `egen` computes means and sums with `summarize`; `cegen`
  uses compensated summation. The results agree to rounding error.
- **Percentiles.** `egen` uses `_pctile` without by-groups and a formula on
  the sorted values with them. The two rules differ for a few combinations of
  group size and percentile (the 33.3rd percentile of 3,000 values is one).
  `cegen` keeps both rules.
- **Storage types.** The new variable has the storage type `egen` gives it,
  including when Stata promotes an integer type during `egen`'s `replace`
  steps: `egen byte x = rowtotal(a b)` becomes `float` when a sum has a
  fraction, with the partial sums before the promotion truncated, and `cegen`
  gives the same values.
- **Labels and messages.** Variable labels, value labels of `group()` and
  `cut()`, notes, display formats, and the "missing values generated" message
  are `egen`'s. The warnings of `mode()` have the same meaning, in different words.

### Expressions that depend on row position

Suppose `g x`, in order, are (1, 10), (1, 20), (2, 30), (2, 40).
For group 2, `cegen m = median(x[_n-1]), by(g)` gives 30. The first lag
in that group is missing. Adding `compat(egen)` calls `egen` and gives 25,
the median of 20 and 30. To specify the grouping and order independently
of the function, compute the lag first.

```stata
by g (x), sort: generate double lag = x[_n-1]
cegen m = median(lag), by(g)
```

## Differences from egen

For reproducible ties, `sort group value id` with a unique ID before
`cegen r = rank(value), unique by(group)`. This also fixes the order
for filtered `seq()`. Use `compat(egen)` for the original permutation,
accumulation order and messages. Reproduce the input order and sort seed
when comparing tied assignments.

- `rank(), unique`: `egen` breaks ties in the order its sort leaves them,
  which changes between runs. `cegen` breaks them in observation order.
- `seq()` with `by()` and `if`: `egen` numbers a group's observations in the
  order its sort leaves them. `cegen` numbers them in observation order,
  which is what `egen` gives on data sorted by the by-variables.
- `sd()` with by-groups of values whose squares overflow (beyond about
  1e154 in absolute value): `egen`'s running `sum()` skips the overflowed
  squares as missing values and reports a wrong standard deviation (0 for
  values near 1e306). `cegen` gives missing.
- `mdev()` retries an overflowing sum or deviation calculation with scaled
  values, so a representable result survives (four values equal to `8e307`
  have deviation 0). Native `egen` can instead skip missing intermediate
  values and report 0 for a nonconstant group. Ordinary inputs retain the
  usual accumulation order.
- Grouped `median()`, `pctile()`, `mad()` and `iqr()` retain a finite result
  when C can represent an intermediate sum that Stata treats as missing.
  For four double values equal to `8e307`, `cegen` gives median `8e307` and
  MAD/IQR 0; native `egen` gives missing.
- `rowmean()`, `rowsd()` and ungrouped `mad()` also retain finite results
  when their intermediate arithmetic is representable in C but would be
  missing in Stata. With double inputs `a=b=8e307`, the row mean is `8e307`
  and row standard deviation is 0; ungrouped MAD of four `8e307` values is
  0. Native `egen` returns missing in these cases. Results still have to fit
  the requested output type, and true IEEE overflow can still give missing.
- Qualifiers referencing `r()` are passed to native `egen`, so its helpers
  determine when returned results are read. For an accelerated fixed sample,
  save the cutoff in a local first: `local cutoff = r(mean)`, then
  ``if x < `cutoff'``. Other accelerated qualifiers are materialized before
  the result is computed.
- These calls are passed to `egen`, with the same arguments: `mtr()`;
  functions from other packages (such as the other functions of `egenmore`); `rowfirst()` and
  `rowlast()` of string variables; results or keys that need a `strL` longer
  than 2,045 bytes; calls with a word before the new variable that is not a
  storage type; and functions given no arguments (except `seq()` and
  `group()`).
- `rank(), suffix(text)` supports tied-rank value labels with `field`, `track` or `unique`. Expressions and qualifiers reading `r()` run through `egen` to retain its evaluation sequence.
- `cegen` does not sort the data, so it never changes the sort order or the
  sort marker. `egen` restores the order after its own sorts.

## Performance

Measured on one Windows machine (16 cores) with other work running, best of
two runs, 20-observation groups unless noted.

| Call | `egen` 10M | `cegen` 10M | Speedup | vs `gegen` at 2M |
|---|---:|---:|---:|---:|
| `mean(x)` | 0.31 s | 0.08 s | 4× | 3× |
| `median(x)` | 7.5 s | 0.17 s | 44× | 3× |
| `mean(x), by(g)`, unsorted | 5.0 s | 0.14 s | 36× | 5× |
| `sd(x), by(g)`, unsorted | 5.1 s | 0.16 s | 32× | 5× |
| `median(x), by(g)`, unsorted | 5.8 s | 0.24 s | 24× | 5× |
| `rank(x), by(g)`, unsorted | 6.3 s | 0.25 s | 25× | 5× |
| `mode(k), minmode by(g)` | 13.5 s | 0.23 s | 59× | 52× |
| `mean(x), by(g)`, sorted | 0.53 s | 0.12 s | 4× | 3× |
| `median(x), by(g)`, sorted | 2.0 s | 0.12 s | 17× | 4× |
| `group(g h)` (8.2M groups) | 7.8 s | 0.72 s | 11× | 1.3× |
| `tag(g)` | 7.2 s | 0.11 s | 63× | 4× |
| `rowtotal(a1 a2 a3 a4)` | 0.45 s | 0.17 s | 3× | 3× |
| `rowmedian(a1 a2 a3 a4)` | 9.6 s | 0.20 s | 48× | 41× |
| `cut(x), group(10)` | 7.6 s | 0.28 s | 27× | 17× |
| `concat(k h)` | 6.4 s | 0.15 s | 42× | 27× |

`gegen` passes the functions it does not implement to `egen`; those rows show
`cegen` against `egen`'s own speed.

On data already in key order, `cegen` reads consecutive groups directly.
For unordered string or mixed keys with repeated combinations, it ranks the
distinct combinations and groups observations in their original order within
each combination. When each column has few distinct values, it can combine
their ranks directly. High-cardinality keys can fall back to sorting rows.

For large unweighted samples, `xtile()`, `median()`, `pctile()`, `iqr()` and
`mad()` can locate the requested ranks in parallel. They select the exact
observed values needed for each cut point and apply the function's usual
averaging or interpolation rule.

## Examples

```stata
cegen mean_price = mean(price), by(foreign)
cegen double share = pc(price * 1.1) if mpg > 15, by(foreign rep78)
cegen p90 = pctile(price), p(90) by(rep78)
cegen r = rank(mpg), field by(foreign)
cegen long id = group(foreign rep78), label
cegen total = rowtotal(price weight length)
cegen q = cut(price), group(5)
cegen dec = xtile(price), nquantiles(10) by(foreign)
cegen tert = xtile(price), percentiles(33.3 66.7) weights(weight)
cegen key = concat(foreign rep78), punct("-")
bysort foreign (price): cegen run = total(price[_n-1])
cegen sd_price = sd(price), by(foreign) threads(4) verbose
```
