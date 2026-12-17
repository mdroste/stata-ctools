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

```stata
creplace varname = exp [if] [in] [, nopromote]
```

The `by:` prefix is allowed. There are no added options; the number of threads
is the session setting (`ctools, threads(#)`).

## What runs in C

`creplace` runs a statement itself when all of these hold:

- the dataset, and the range of `in`, have at least 500,000 observations
  (1,000,000 for a `double` target);
- the target is not one of the variables the data are sorted by;
- no storage type has to change: a `float` or `double` target, an integer
  target given a literal constant that fits, or a fixed-width string target
  given a quoted literal that fits;
- a numeric expression, and the `if` condition, use only variable names,
  numbers and missing values, `_n`, `_N`, parentheses, `+ - * /`, `!`,
  comparisons, `&`, `|`, and `abs()`, `sqrt()`, `floor()`, `ceil()`, `int()`,
  `sign()`, `missing()`, `min()`, `max()`, `inrange()` and `cond()`.

Anything else (other functions, subscripts, `by:`, string expressions, `strL`,
storage promotion, user scalars) is passed to `replace` unchanged, under the
caller's version. Those statements are no faster: in development timings they
ran at 0.8 to 1.1 times the speed of `replace`.

## Examples

```stata
creplace income = income * 1.025
creplace income = sqrt(abs(income)) if !missing(income)
creplace flag = 0 if eligible == 1
creplace region = "Other" if category == 4
```

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) times
five statements that `creplace` runs in C, on the 20-variable datasets at 1M,
10M and 25M observations. Statements it passes to `replace` are not timed
there and are no faster.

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

Measured speedups at 1M to 25M observations (Ryzen 9 9950X, StataNow/MP 19.5
with 4 processors):

| Case | Speedup |
|---|---:|
| `replace` | 1.4 to 1.6 |
| `replace_if` | 2.2 to 3.1 |
| `replace_float` | 2.0 to 2.3 |
| `replace_int` | 7.0 to 8.7 |
| `replace_str` | 8.5 to 18 |

## How it works

The ado file checks the statement and hands only the target and the referenced
variables to the plugin, which recognizes the expression before writing
anything (with the expression engine it shares with
[`cgenerate`](cgenerate.md)). It evaluates and stores in parallel over separate observations,
without temporary variables or a copy of the data. Decimal constants are parsed
by Stata, so they have the same bits as in `replace`. Break is held while the
values are written.

## Stored results

None, as `replace`.
