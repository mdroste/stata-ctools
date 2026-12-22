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
    exact verbose threads(#) compat(generate)]
```

The `by:` prefix is allowed. `exact` computes every function with the C
library functions Stata calls, for `generate`'s values bit for bit (see
[Math functions](#math-functions); `ctools, exact(on)` makes it the session
default and `ctools, exact(off)` restores the fast default). `verbose`
displays a timing breakdown, `threads(#)` sets the maximum number of threads
(default: the `ctools, threads(#)` setting) and `compat(generate)` runs
`generate`.

## What runs in C

`cgenerate` runs a statement itself when the dataset is large enough for the
plugin to save time (120,000 observations for plain arithmetic, 300,000 under
`by:`, 50,000 with functions, 35,000 with an `if` condition, a subscript or
`sum()`, 30,000 with `runiform()`, and 20,000 with strings or the other
random-number functions) and the expression and `if` condition use only:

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
- `sin()`, `cos()`, `atan()`, `atan2()`, `sinh()`, `cosh()`, `ln1p()`
  (`log1p()`), `ln1m()` (`log1m()`), `expm1()` and `invcloglog()`;
- `substr()`, `strlen()`, `length()`, `strpos()`, `upper()`, `lower()`,
  `trim()`, `ltrim()` and `rtrim()`, and their `str*()` names;
- the random-number functions `runiform()`, `runiform(a,b)`,
  `runiformint(a,b)`, `rnormal()`, `rnormal(m)`, `rnormal(m,s)`,
  `rexponential(b)`, `rlogistic()`, `rlogistic(s)` and `rlogistic(m,s)`,
  with arguments that do not draw themselves.

Every result follows `generate`'s definition: the sign of zero, each extended
missing value, `exp()`'s limits at ±709 and `x^y`'s term-by-term products for
integer powers up to 64. Apart from the functions under
[Math functions](#math-functions) in the default mode, it is the value
`generate` stores, bit for bit. Decimal constants are converted by Stata. A
string result gets the narrowest `str#` that holds it.

Random-number functions continue Stata's own stream. After `set seed`,
`cgenerate` draws the values `generate` draws, observation by observation in
`generate`'s order, and leaves `c(rngstate)` where `generate` leaves it. This
holds for Stata's default generator, the 64-bit Mersenne Twister (`set rng
default` or `mt64`). With `kiss32` or `mt64s`, before the first random draw of
a session, and when both the expression and the `if` condition draw,
`cgenerate` runs `generate`.

### Math functions

By default (fast mode), `exp()`, `ln()`, `log()`, `log10()`, `logit()`,
`invlogit()`, `sin()`, `cos()`, `atan()`, `atan2()`, `sinh()`, `cosh()`,
`ln1p()`, `ln1m()` and `expm1()` use ctools' own routines
(`src/ctools_fastmath.c`). They have no data-dependent branches and work on 2
observations at a time (4 with AVX2 on x86 CPUs that have it). The C library's
versions branch on the argument's sign and size, which is slow on mixed-sign
data. Each result is within 2 units in the last place of the exact value,
about 4.4e-16 relative. Missing values, domains and signs of zero are
`generate`'s, and every platform and lane width gives the same bits. Most
results equal `generate`'s and the rest differ in the last digit or two. An
expression can magnify such a difference relative to its result, as any
rounding can: a sum whose terms nearly cancel, or a discontinuous step at a
boundary (`floor()`, `round()`, a comparison; `floor(log10(1000))` is 2 in
Stata).

The C library functions Stata itself calls are used, bit for bit, for:

- every function under `exact` (or `ctools, exact(on)`);
- non-integer powers, which Stata computes as `exp(y*ln(x))`, so a last-bit
  difference in `ln()` would grow by a factor of `|y ln x|`;
- `invcloglog()`, whose `1 - exp(-exp(x))` cancels for negative `x`;
- the random-number functions, their arguments, and the `if` condition of a
  statement that draws. The same rows draw the same values in both modes.

On macOS those functions are the system's, compared with Stata on Apple
silicon and on Intel (under Rosetta 2). On Linux and Windows, `cgenerate` finds
at run time the functions Stata's executable imports (from libm, or from the
Microsoft C runtime) and calls exactly those. A function Stata does not import
leaves the statements that need it to `generate`. In fast mode this lookup
matters only for powers, `invcloglog()` and the random-number functions. These
two platforms have not been compared with Stata directly. Stata's own
definitions of `tan()`, `asin()`, `acos()`, `tanh()`, the inverse hyperbolic
functions, `lngamma()` and `cloglog()` differ from the C library's, so those run
`generate`.

`benchmarks/cgenerate.do` times both modes: its last argument `exact`
selects exact mode. At 1M observations of the 20-variable profile (route `c`,
12 threads, Apple M4 Pro), fast mode takes 8% less time than exact mode for
`exp()`, 3% for `sin()`, 18% for `atan()`, 32% for `atan2()`, 10% for
`invlogit()` and 20% for the five-function case `math5`. Narrower data save
more, because reading and storing the variables then takes a smaller share of
the time.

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
set seed 12345
cgenerate double noise = rnormal(0, 2) if !missing(income)
by firm: cgenerate double cumulative = sum(sales)
```

## Performance

The [README benchmark profile](../performance/README.md#compare-replace-generate-and-tsfill)
times seven statements, each making ten new variables:

| Case | Statement |
|---|---|
| `generate` | `generate double r = x1 * 2 + 1` |
| `generate_if` | `generate double r = sqrt(abs(x1)) if x2 > 0` |
| `generate_float` | `generate r = x2 * 1.1` |
| `generate_fn` | `generate double r = round(ln(abs(x1) + 1), .001)` |
| `generate_lag` | `generate double r = x1 - x1[_n-1]` |
| `generate_str` | `generate r = region + "-" + sector` |
| `generate_random` | `generate double r = rnormal()` |

`benchmarks/cgenerate.do` times these, by-group statements (`_n`, `_N`,
lags and running sums within groups) and random draws (`runiform()`,
`rnormal()`, `rnormal(2, 3)`, `runiformint(1, 6)`) at 100,000 and 1M
observations. Arithmetic is bound by the memory traffic of writing a new
column, which `generate` pays as well, so simple statements gain little;
conditions, functions, by-groups and especially strings gain more. The first
new numeric variables of a Stata session, and those made after a wide dataset
has been in memory, take `generate` two to four times as long as later ones;
the published timings leave this out (see the
[benchmark notes](../performance/README.md#compare-replace-generate-and-tsfill)). `generate` draws random numbers one observation
at a time; `cgenerate` draws them serially too, but faster, and writes them in
parallel: 5 times `generate`'s speed for `runiform()` and 3.5 times for
`rnormal()` at 1M observations, 2 and 2.4 times at 100,000.

## How it works

The ado file checks the statement and passes only the variables it names to
the plugin, which parses the expression completely before anything is
written. A numeric statement, including a numeric result of strings (such as
`s == "a"` or `strlen(s)`), creates the new variable without filling it and
fills every observation in one parallel pass, missing outside `if` and
`in`. A string statement is evaluated first, so the variable can be created
with its final width, then written. `sum()` adds its terms in observation
order; with `by:` each group is added by one thread. Random-number calls are
drawn first, in one serial pass: the ado file passes `c(rngstate)` to the
plugin, which continues the stream with Stata's own algorithms and returns
the new state, set with `set rngstate` once the variable is in place. The
expression engine is shared with [`creplace`](creplace.md).

If a statement fails after the new variable exists, or Break is pressed
while it is filled, the variable is dropped and the data and `c(changed)`
are as they were.

## Stored results

None, as `generate`.
