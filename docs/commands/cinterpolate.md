# cinterpolate

Fill in missing values by linear or cubic interpolation. `cinterpolate` has
the syntax and results of Stata's `ipolate` and, with `cubic`, of Nicholas J.
Cox's `cipolate` (SSC).

`cinterpolate` is pinned to `ipolate.ado` 1.3.5 (April 23, 2020) and, for
`cubic`, to `cipolate` 1.0.0 (July 4, 2002). See
[Attribution](../ATTRIBUTION.md#cinterpolate).

## Overview

`cinterpolate` creates a new variable by interpolating `yvar` on `xvar`:
linearly by default, as `ipolate` does, or by local cubic interpolation with
`cubic`, as `cipolate` does. The compiled methods require neither command.
Only `cubic compat(cipolate)` requires the installed `cipolate`. Missing values of `yvar` between known points are filled in, and
observations stay in their original order.

## Syntax

```text
cinterpolate yvar xvar [if] [in], generate(newvar) ///
    [by(varlist) epolate cubic compat(cipolate) threads(#) verbose]
```

Both `ipolate` and `cipolate` accept `by()`. Use `by varlist:` in its
place if the data are sorted. Combining the two gives error 190.

## Options

| Option | Description |
|--------|-------------|
| `generate(newvar)` | Name of the new variable, stored as `double` in compiled modes (required) |
| `by(varlist)` | Interpolate separately within groups. Group variables may be numeric, string or `strL` (including long and binary values); missing values form groups of their own, with `.`, `.a`, `.b`, … each a separate group |
| `epolate` | Also extrapolate at both ends, along the line through the nearest two distinct known x values |
| `cubic` | Local cubic interpolation through the two nearest distinct known x values on each side of a gap. Not allowed with `epolate` |
| `compat(cipolate)` | Run the installed `cipolate`, for its choice of points, storage type and rounding. Requires `cubic` (error 198); `threads()` and `verbose` have no effect |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the results |

## Compiled results

- Within each group, nonmissing y values at the same x are averaged.
- The new variable is missing where `xvar` is missing, outside `if`/`in`,
  and, without `epolate`, outside the range of the known x values. `if` and
  `in` restrict both the known points used and the observations filled in.
- With `epolate`, a group with fewer than two known points cannot
  extrapolate.
- With `cubic`, y values at repeated x values are averaged before the four
  points are chosen. A gap stays missing unless each side has two known
  points, which includes gaps in the first and last known intervals. This is
  local Lagrange interpolation, not a spline, so interpolated values can lie
  outside the range of the known y values. Extended missing values in x and y
  are treated as missing.

## Examples

```stata
sysuse xtline1, clear
replace calories = . if mod(day, 7) == 0

* Linear, separately for each person
cinterpolate calories day, generate(calories_i) by(person)

* Also extrapolate at the ends, with the by prefix
bysort person: cinterpolate calories day, generate(calories_e) epolate

* Local cubic interpolation
cinterpolate calories day, generate(calories_c) by(person) cubic
```

## Stored results

As `ipolate` does, `cinterpolate` reports "(*#* missing value(s) generated)"
when the number is not zero and stores it in `r()`:

| Result | Description |
|--------|-------------|
| `r(N)` | Number of missing values generated |

## Differences from ipolate and cipolate

- Observations keep their order.
- With `cubic`, y values at repeated x values are averaged before the four
  points are chosen, and extended missing values are treated as missing.
- `cubic` does not extrapolate.

## Former ctools `cipolate`

Earlier versions of ctools had a linear-interpolation command named
`cipolate`; in scripts, replace it with `cinterpolate`. ctools no longer ships
`cipolate.ado` or `cipolate.sthlp`, so Cox's `cipolate` from SSC can be
installed alongside ctools. When updating, remove any old ctools copies of
those two files: find them with `which cipolate`, and check their headers
before deleting them.

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) times linear interpolation
within firms against `ipolate`, and `cubic` against `cipolate`, on its
20-variable data; see [how it is run](../performance/README.md#run-from-stata).

## Explicit reference behavior

`cubic compat(cipolate)` delegates to the installed `cipolate` for exact
anchor selection and intermediate rounding, including missing results from
duplicate anchors. The default compiled mode continues to use distinct
anchors. The explicit mode uses `cipolate`'s speed and Stata's default
numeric type. With `cipolate` 1.0.0 an extended missing outcome may be
interpolated or become system missing. `r(N)` counts system missing values. With `by(g)`, `cipolate` evaluates positional conditions such
as `if _n <= 20` or `in 1/15` in the original observation order and restores
that order after interpolation. An explicit `by g:` prefix retains the usual
Stata restrictions on `in`.
