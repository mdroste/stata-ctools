# cwinsor

Winsorize or trim variables at percentiles. `cwinsor` replaces both `winsor2`
and `gstats winsor` (from `gtools`): it has `winsor2`'s options and percentile
rule, and the weights, stored results and several options of `gstats winsor`.

`cwinsor` is pinned to `winsor2` 1.1 (December 16, 2014) and to
`gstats winsor` from `gtools` 1.10.1 (December 5, 2022; `gstats.ado` 0.5.0).
See [Attribution](../ATTRIBUTION.md#cwinsor).

## Overview

Values below the lower cutoff are replaced with that cutoff and values above
the upper cutoff with the upper cutoff; with `trim`, those values become
missing. The default cutoffs are the 1st and 99th percentiles, computed from
the nonmissing observations of each variable and, with `by()`, of each group.

Without `suffix()`, `prefix()` or `generate()`, `cwinsor` changes the source
variables in place. New variables take the source variable's label, or its
name when it has none. New variables are missing outside `if`/`in`; in-place
changes leave the observations outside that sample unchanged.

## Syntax

```stata
cwinsor varlist [if] [in] [weight] [, cuts(# #) p(#) q(#) trim by(varlist) nomissing ///
    suffix(string) prefix(string) generate(namelist) replace label ///
    snapshot fast threads(#) verbose]
```

`aweight`s, `fweight`s, `iweight`s and `pweight`s are allowed, as in
`gstats winsor`.

## Options

| Option | Description |
|--------|-------------|
| `cuts(# #)` | Lower and upper percentiles, from 0 to 100, the lower first; 0 or 100 leaves that tail unchanged. Takes precedence over `p()` and `q()`. A reversed pair exits with error 198 |
| `p(#)` | Lower percentile (default 1). `p()` is also the abbreviation of `prefix()`, as in `gstats winsor`: a number is the percentile, a name the prefix |
| `q(#)` | Upper percentile (default 99); may equal, but not be less than, the lower one |
| `trim` | Set values outside the cutoffs to missing instead of to the cutoffs |
| `by(varlist)` | Compute the cutoffs separately within each group |
| `nomissing` | With `by()`, leave out observations with a missing value of any `by()` variable: they are neither used nor changed (new variables are missing there). Without it, missing values form groups of their own |
| `suffix(string)` | Create new variables named *varname* followed by `string` |
| `prefix(string)` | Create new variables named `string` followed by *varname*; with `suffix()` too, *prefix* *varname* *suffix* |
| `generate(namelist)` | Create the named variables, one per source variable; cannot be combined with `suffix()` or `prefix()` |
| `replace` | Without new variables, replace the source variables (the default). With `suffix()`, `prefix()` or `generate()`, allow the new variables to overwrite existing ones; otherwise an existing variable exits with error 110 |
| `label` | Append the cuts to the target's variable label, as `winsor2` writes them, such as `-Winsor(p1,p99)` or `-Trim(...)` |
| `snapshot` | Restore the data after a failure from a `preserve` snapshot (written to disk above `c(max_preservemem)`) |
| `fast` | Keep no copy for recovery; a failure or Break can leave changed values or partly filled new variables. Cannot be combined with `snapshot` |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the message |

`gstats winsor`'s gtools options are accepted so that its scripts run
unchanged:

| Option | Effect in `cwinsor` |
|--------|---------------------|
| `benchmark`, `benchmarklevel(#)` | Display the timing breakdown of `verbose` |
| `compress`, `forcestrl` | None |
| `hashmethod()` | None; must be `0`, `1`, `2`, `default`, `biject` or `spooky` (otherwise error 111) |
| `oncollision()` | None; must be `fallback` or `error` (otherwise error 198) |

An overwritten variable (with `replace` and new variables) keeps its position
in the dataset and otherwise gets what a new variable would get: values,
storage type, label, format, and missing values outside the sample. A target
may not be another source variable. A source variable may be its own target
(for example `generate(x) replace` for `x`) and is then winsorized in place,
but not with `if`, `in` or weights.

## Examples

```stata
* At the 1st and 99th percentiles (the default), in place
sysuse auto, clear
cwinsor price

* At the 5th and 95th percentiles, two equivalent forms
sysuse auto, clear
cwinsor price mpg, cuts(5 95) suffix(_cut)
cwinsor price mpg, p(5) q(95) suffix(_pq)

* Trim into a new variable
cwinsor price, trim generate(price_trim)

* Winsorize within groups
cwinsor price, by(foreign) generate(price_group)

* New variables
sysuse auto, clear
cwinsor price mpg, suffix(_w)
cwinsor price, prefix(w_)

* Weighted percentiles, as gstats winsor takes them, into a named variable
cwinsor price [aw=weight], cuts(5 95) generate(price_w5) label

* By group at the 2.5th and 97.5th percentiles
webuse nlswork, clear
cwinsor ln_wage, by(race) cuts(2.5 97.5)

* Four threads, with a timing table
sysuse auto, clear
cwinsor price mpg weight, threads(4) verbose
```

## How the cutoffs are computed

**Without weights**, the rule is `winsor2`'s. For sorted nonmissing values
x[1], …, x[N] and a percentile p, let h = N·p/100. If h is an integer, the
cutoff is (x[h] + x[h+1])/2; otherwise it is x[ceil(h)]. The endpoints are the
minimum and maximum. Without `by()`, the cutoffs pass through Stata local
macros, which can round them. With `by()`, each group's cutoffs are first
stored in the source's type, as `winsor2` stores them: truncated for `byte`,
`int` and `long`, rounded for `float`.

**With weights**, the cutoffs follow `gstats winsor`: weights are normalized
to sum to the number n of nonmissing values. Find the first cumulative total
that exceeds n·p/100 by at least 1e-6 (or the last value). If the preceding
total is within 1e-6 of the target, average the two adjacent values; otherwise
use the crossing value. This boundary tolerance differs from `_pctile`'s.
The endpoints are the minimum and maximum. Weighted cutoffs are used as computed. Observations with
missing or zero weights are treated like observations outside `if` and `in`.
Negative weights exit with error 402, also `iweight`s; noninteger `fweight`s
exit with error 401.

## What the result looks like

New outputs use these storage types:

| Operation | Storage type |
| --- | --- |
| Without `by()` | Source type |
| Grouped winsorization with unweighted `suffix()` alone | Stata's default numeric type |
| Grouped winsorization with `generate()`, `prefix()`, or weights | Double and long sources use double; other sources use Stata's default numeric type |
| Trimming with `by()` | Source type, except long sources use double with `generate()`, `prefix()`, or weights |

In-place trimming retains the source type. In-place winsorization without
`by()` promotes byte/int to float and long to double when cutoffs are
fractional. With weights and `by()`, in-place integer variables become double.
Ungrouped new integer outputs retain their integer type; recast the source to
double first if you need to retain fractional cutoffs.

New variables keep the source display format with `prefix()`, `generate()`,
or weights. Other new variables use the storage type's default format.

New variables are system missing (`.`) where the source value is missing.

**If something fails.** By default, `cwinsor` restores the data after an
error or Break. In place, it keeps a copy of the values it changes until it
finishes. When `replace` is combined with `generate()`, `suffix()` or
`prefix()`, it uses `preserve`, so that overwritten variables can be restored.
`snapshot` and `fast` change this as described under Options.

## Stored results

`cwinsor` stores the following in `r()`, as `gstats winsor` does:

| Result | Description |
|--------|-------------|
| `r(J)` | Number of groups (1 without `by()`) |
| `r(minJ)` | Observations in the smallest group |
| `r(maxJ)` | Observations in the largest group |
| `r(cutlow)` | Lower percentile |
| `r(cuthigh)` | Upper percentile |

With `verbose`, the timings are displayed but not stored.

## Differences from winsor2

- Without `suffix()`, `prefix()` or `generate()`, `cwinsor` replaces the
  variables in place; `winsor2` creates `x_w`.
- Weights, `prefix()`, `generate()` and `nomissing` come from
  `gstats winsor`; see the next section for how they differ from it.
- `label` writes every variable's label the way `winsor2` writes the first
  one's. `winsor2` adds one more 0 for each further variable (`p00.5` for the
  second, where the first gets `p0.5`).
- A reversed `cuts()` pair exits with error 198, as in `gstats winsor`;
  `winsor2` fails with error 111.

## Differences from gstats winsor

- Unweighted cutoffs follow `winsor2`'s percentile rule (see above).
- Negative `iweight`s exit with error 402; `gstats winsor` accepts them.
- With weights and `cuts(0 100)`, `cwinsor` leaves the values unchanged;
  `gstats winsor` sets every value to 0.
- `cwinsor` can replace the variables in place with weights, which is its
  default.
- `p(#)` with a number sets the lower percentile; otherwise it abbreviates
  `prefix()`, as in `gstats winsor`.
- `compress`, `forcestrl`, `hashmethod()` and `oncollision()` have no effect;
  `benchmark` shows the `verbose` timing.

## Performance

The README speedups come from the benchmark profile, which runs
`cwinsor x1 x2 x3, cuts(1 99) replace` against
`winsor2 x1 x2 x3, cuts(1 99) replace` and
`gstats winsor x1 x2 x3, cuts(1 99) replace` on its 20-variable datasets,
where `x1` is a `double` and `x2` and `x3` are `float` (see the
[published results](../benchmarks/readme_profile/results.md) and
[how the comparison is run](../performance/README.md#run-from-stata)).
One timed pass after an untimed warm-up of the ctools command, StataNow 19.5 MP
with 4 processors for the Stata commands, 12 threads for ctools, on an Apple M4 Pro:

| Stata command | Observations | Stata | `cwinsor` | Speedup |
|---------------|-------------:|------:|----------:|--------:|
| `winsor2` | 1M | 0.798 s | 0.021 s | 38.0× |
| `winsor2` | 10M | 11.241 s | 0.121 s | 92.9× |
| `winsor2` | 25M | 33.499 s | 0.302 s | 110.9× |
| `gstats winsor` | 1M | 0.190 s | 0.020 s | 9.5× |
| `gstats winsor` | 10M | 1.133 s | 0.127 s | 8.9× |
| `gstats winsor` | 25M | 2.297 s | 0.282 s | 8.1× |

## Explicit reference behavior

`compat(winsor2)` selects native default suffixes (`_w` or `_tr`), rejects
suffix with replace, treats `cuts(0 100)` as a no-op, and clears excluded
rows during grouped replacement as winsor2 does. It does not accept weights,
prefix, generate or nomissing. The uncommon excluded-row replacement uses
a snapshot for rollback unless `fast` is specified.

`compat(gstats)` selects the same default suffixes and retains source types
and formats in generated outputs, including grouped integer sources. Both
modes use the compiled engine. Established ctools defaults remain in place
without `compat()`. The documented weighted `cuts(0 100)` zeroing bug in
gstats is excluded from compatibility mode.
