# creplace

Change the values of a variable. `creplace` takes the syntax of Stata's
`replace` and gives its results. It is exploratory: common statements on large
datasets run in C, and everything else runs `replace` itself.

See [Attribution](../ATTRIBUTION.md#creplace).

## Quick start

```stata
sysuse auto, clear
creplace price = price * 1.05 if foreign == 1
```

## Syntax

```text
creplace varname = exp [if] [in] [, nopromote]
```

The `by:` prefix is allowed. `nopromote` keeps the storage type of `varname`, as
in `replace`: values that do not fit are truncated or become missing. There are
no added options; the number of threads is the session setting
(`ctools, threads(#)`).

## What runs in C

`creplace` runs a statement itself when the dataset, and the range of `in`, are
large enough for C to pay:

| Target | Observations |
|---|---:|
| integer types, `str#` | 10,000 |
| `float`, `double` with `by:`, a subscript or `sum()` | 20,000 |
| `float`, `double` with another function or an `if` condition | 50,000 |
| `float`, `double` with plain arithmetic | 100,000 |

and the expression and condition use only

- variables (the target may be abbreviated), numbers, missing values, `_n`, `_N`,
  scalars, and results such as `r(mean)`;
- arithmetic, comparisons, `&`, `|` and `!`;
- the [functions of `cgenerate`](cgenerate.md), except random numbers;
- subscripts such as `x[_n-1]`, including copies from the target's own rows,
  lags with an `if` condition and subscripts within `by:` groups;
- strings, for a `str#` target or in comparisons.

As in `replace`, a reference to an earlier row uses its updated value.
For example, `creplace x = x[_n-1] if _n > 1` copies the first value to
every subsequent row. For a `double` target, C also handles recurrences
such as `creplace x = x[_n-1] + y if _n > 1`.

A quotient below about -1.8e308 is missing at once in C, where `replace` carries
it through the rest of the expression as minus infinity
(see [`cgenerate`](cgenerate.md#what-runs-in-c)).

For a range of at least 50,000 observations, `creplace` can accelerate
numeric assignments that widen an integer variable. For example, in
`creplace count = count + 0.5`, Stata widens the variable on the first
fractional result and C fills the widened column. A late promotion, a
possible second widening or `nopromote` with values that do not fit sends
the assignment to `replace`.

`replace` runs the remaining statements under the caller's version, including
`strL`, random numbers and time-series operators.
Results are those of `replace` to the last bit: `ctools, exact()` does
not apply. On Linux and Windows a few functions also run in `replace`, because
Stata's own versions cannot be called there.

## Examples

Replace the variable names in these templates with your own.

```stata template
creplace income = income * 1.025
creplace income = sqrt(abs(income)) if !missing(income)
creplace flag = 0 if eligible == 1
creplace region = "Other" if category == 4
```

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) times
five statements that `creplace` runs in C, on the 20-variable datasets at 1M,
10M and 25M observations. Statements it passes to `replace` are not timed
there.

| Case | Statement |
|---|---|
| `replace` | `replace y = x1 * 2 + 1` (`double` arithmetic) |
| `replace_if` | `replace y = sqrt(abs(x1)) if x2 > 0` |
| `replace_float` | `replace x2 = x2 * 1.1` (`float` self-update) |
| `replace_int` | `replace count = 0 if flag == 1` |
| `replace_str` | `replace region = "Other" if category == 4` |

One statement takes milliseconds at 1M observations, so each of these cases
times ten identical statements in a row. Afterwards every variable is checked
against the result of `replace`.

## How it works

The ado file checks the statement and hands only the target and the referenced
variables to the plugin, which recognizes the expression before writing
anything (with the expression engine it shares with
[`cgenerate`](cgenerate.md)). It evaluates independent rows in parallel.
For a lead or a recurrence it can buffer one numeric value per row of
the range before writing. Stata parses decimal constants, so they have
the same bits as in `replace`. Break is held while the
values are written. If a write fails, `creplace` stops with an error and some
observations may already have their new values.

## Stored results

None, as `replace`.
