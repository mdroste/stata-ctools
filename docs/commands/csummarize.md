# csummarize

Calculate and display summary statistics with the syntax, output, stored
results and errors of Stata's `summarize`. Every statistic has `summarize`'s
value to the last bit (tested with StataNow 19.5 on Apple silicon). `csu`,
`csum` and `csumm` are short names.

## Quick start

```stata
sysuse auto, clear
csummarize price mpg
csu price, detail
bysort foreign: csu price mpg
```

## Syntax

```text
csummarize [varlist] [if] [in] [weight] [, detail meanonly format separator(#)
    display_options threads(#) verbose]
```

Without a variable list, all variables are summarized. The list may contain
factor variables and time-series operators. `by`, `collect`, `rolling` and
`statsby` are allowed. `aweight`, `fweight` and `iweight` are allowed;
`iweight` may not be used with `detail`.

| Option | Meaning |
|---|---|
| `detail` | Adds the variance, skewness, kurtosis, nine percentiles, and the four smallest and largest values |
| `meanonly` | Displays nothing and skips the variance; the fastest call when only the mean, sum, minimum or maximum is needed |
| `format` | Displays statistics in the variables' formats |
| `separator(#)` | Draws a line after every `#` variables; the default is 5, and 0 draws none |
| `vsquish`, `noemptycells`, `baselevels`, `allbaselevels`, `nofvlabel`, `fvwrap(#)`, `fvwrapon(style)` | Arrange the rows of factor variables |
| `threads(#)` | Maximum threads; `0` uses the ctools setting. The number of threads changes no result. |
| `verbose` | Displays a timing breakdown |

## Stored results

`r()` describes the last variable and, with `by`, the last group: `r(N)`,
`r(sum_w)`, `r(mean)`, `r(Var)`, `r(sd)`, `r(sum)`, `r(min)` and `r(max)`;
with `detail` also `r(skewness)`, `r(kurtosis)`, and `r(p1)`, `r(p5)`,
`r(p10)`, `r(p25)`, `r(p50)`, `r(p75)`, `r(p90)`, `r(p95)` and `r(p99)`.
`meanonly` leaves out `r(Var)` and `r(sd)`. A variable without observations
stores only `r(N)`, `r(sum_w)` and `r(sum)`, all 0.

## Differences from summarize

- A sum or variance too large for a double is missing (`.`). `summarize` can
  leave it blank.
- With `detail format` and a left-aligned date format such as `%-td`, the
  variance, skewness and kurtosis are displayed as numbers. `summarize`
  displays them as dates.
- `by varlist:` with `in` stops with r(190) before the first group's header.
- Above 2,147,483,647 observations, `csummarize` stops with r(920).

## When it is faster

The gain is largest with `detail`, where `summarize` sorts each variable, with
several variables, and with an `if` condition. A call takes about 0.1
milliseconds beyond the computation, so `summarize` is faster on a few
thousand observations. In a program, run it under `quietly`: no table is then
prepared.

The variance and `detail` need the values twice, so they are kept in memory,
8 bytes per value and per weight (9 per value with `detail`), at most 2 GiB at a time or one variable if that
is larger. `meanonly` keeps nothing.

The [README benchmark profile](../benchmarks/readme_profile/results.md) times both
commands on five variables, with and without `detail`, at 1M, 10M and 25M
observations. To compare the two commands on your machine, run
`do benchmarks/csummarize.do` from the ctools folder.

See `help csummarize` in Stata for formulas and more examples, and the
[developer notes](../development/COMMANDS.md#summary-statistics-csummarize) for
the implementation.
