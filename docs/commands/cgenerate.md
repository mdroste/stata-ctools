# cgenerate

Create a new variable from an expression. `cgenerate` takes the syntax of
Stata's `generate` and gives its results, messages and errors; common
statements on large datasets run in C, and everything else runs `generate`
itself. `cgen` is its short name.

See [Attribution](../ATTRIBUTION.md#cgenerate).

## Quick start

```stata
sysuse auto, clear
cgenerate double ratio = price / weight if foreign == 1
```

## Syntax

```stata
cgenerate [type] newvar[:lblname] = exp [if] [in] [, before(varname) | after(varname)
    verbose threads(#) compat(generate)]
```

The `by:` prefix is allowed. `verbose` displays a timing breakdown,
`threads(#)` sets the maximum number of threads (default: the
`ctools, threads(#)` setting) and `compat(generate)` runs `generate`.

## What runs in C

`cgenerate` runs a statement itself when the dataset is large enough for the
plugin to save time (200,000 observations for plain arithmetic, 300,000 under
`by:`, 100,000 with functions, 50,000 with an `if` condition, a subscript,
`sum()` or a string literal) and the expression and `if` condition use only:

- variable names written in full, numbers, `.` and `.a`–`.z`, `_n`, `_N`,
  `_pi`, and quoted strings;
- subscripts such as `x[_n-1]`, `x[1]` and `x[_N]`, which refer to the
  by-group under `by:`;
- `+ - * / ^`, `!`, comparisons, `&` and `|`, and `+` and comparisons of
  strings;
- `abs()`, `sqrt()`, `exp()`, `ln()`, `log()`, `log10()`, `floor()`,
  `ceil()`, `int()`, `round()`, `mod()`, `sign()`, `logit()`,
  `invlogit()`, `min()`, `max()`, `missing()`, `inrange()`, `inlist()`,
  `cond()` and `sum()`;
- `substr()`, `strlen()`, `length()`, `strpos()`, `upper()`, `lower()`,
  `trim()`, `ltrim()` and `rtrim()`, and their `str*()` names.

Every result is the one `generate` stores, bit for bit: the sign of zero,
each extended missing value, `exp()`'s limits at ±709 and `x^y`'s term-by-term
products for integer powers up to 64. Decimal constants are converted by
Stata. A string result gets the narrowest `str#` that holds it.

`exp()`, `ln()`, `log()`, `log10()`, `logit()`, `invlogit()` and powers other than
integer constants up to 64 use the C library's `exp` and `log`, which match Stata's
bit for bit on macOS on Apple silicon. On other platforms, where that has not been
checked, statements that use them run `generate`.

Anything else runs `generate` unchanged under the caller's version: other
functions, abbreviated variable names, scalars, `r()` and `e()` results,
time-series operators, `strL` variables or string results longer than 2,045
bytes, `by:` with `in`, and statements `generate` rejects (it then reports
the error).

## Examples

```stata
cgenerate double income_k = income / 1000
cgenerate byte adult = age >= 18 if !missing(age)
cgenerate state_county = state + "-" + string_county
bysort firm (year): cgenerate double growth = sales / sales[_n-1] - 1
by firm: cgenerate double cumulative = sum(sales)
```

## Performance

The [README benchmark profile](../performance/README.md#compare-replace-generate-and-tsfill)
times six statements, each making ten new variables:

| Case | Statement |
|---|---|
| `generate` | `generate double r = x1 * 2 + 1` |
| `generate_if` | `generate double r = sqrt(abs(x1)) if x2 > 0` |
| `generate_float` | `generate r = x2 * 1.1` |
| `generate_fn` | `generate double r = round(ln(abs(x1) + 1), .001)` |
| `generate_lag` | `generate double r = x1 - x1[_n-1]` |
| `generate_str` | `generate r = region + "-" + sector` |

`benchmarks/cgenerate.do` times these and by-group statements (`_n`, `_N`,
lags and running sums within groups) at 100,000 and 1M observations.
Arithmetic is bound by the memory traffic of writing a new column, which
`generate` pays as well; conditions, functions, by-groups and especially
strings gain more.

## How it works

The ado file checks the statement and passes only the variables it names to
the plugin, which parses the expression completely before anything is
written. A numeric statement creates the new variable without filling it and
fills every observation in one parallel pass, missing outside `if` and
`in`. A string statement is evaluated first, so the variable can be created
with its final width, then written. `sum()` adds its terms in observation
order; with `by:` each group is added by one thread. The expression engine is
shared with [`creplace`](creplace.md).

If a statement fails after the new variable exists, or Break is pressed
while it is filled, the variable is dropped and the data and `c(changed)`
are as they were.

## Stored results

None, as `generate`.
