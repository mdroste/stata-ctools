# ctsfill

Fill in the gaps of time-series and panel data. `ctsfill` has the syntax and
results of Stata's `tsfill`.

`ctsfill` is pinned to `tsfill.ado` 6.2.1 (May 2, 2007). See
[Attribution](../ATTRIBUTION.md#ctsfill).

## Overview

`ctsfill` adds the observations missing from a time series. Within each panel,
every time from the panel's first to its last observation, in steps of the
`tsset` delta, gets an observation; with `full`, every panel runs from the
earliest to the latest time in the data. The added observations carry the
panel and time values and are missing in every other variable (`""` for
strings and `strL`s). The result is sorted by panel and time and stays
`tsset` (or `xtset`) as before.

## Syntax

```stata
ctsfill [, full generate(newvar) compat(tsfill) threads(#) verbose]
ctsfill, restore
```

The data must be `tsset` or `xtset` with a time variable. As with `tsfill`,
there is no varlist, `if` or `in`.

## Options

| Option | Description |
|--------|-------------|
| `full` | Fill every panel from the earliest to the latest time in the data |
| `generate(newvar)` | Create the `byte` variable *newvar*: 1 for added observations, 0 for the others (a ctools extension) |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the results |
| `restore` | Put back data `ctsfill` still holds after a failed write (see below) |

## What the result looks like

`compat(tsfill)` calls Stata's `tsfill` before planning expansion. Use it
to match the original empty-panel error and sort-seed ties or to request
a result above the plugin limit on a sufficiently large Stata/MP system.
The fast path rejects such expansion before changing the data. The option
does not apply to `ctsfill, restore`.

- Observations are sorted by panel and time (`sortedby` is the panel and
  time variables, as after `tsfill`), and the `tsset` settings in the `_dta`
  characteristics are unchanged.
- The order, storage types, formats, variable and value labels and
  characteristics of the variables do not change; `generate()` adds its
  variable last.
- Missing time values are allowed without `full`: they sort last in their
  panel and nothing is filled around them. Missing panel values (`.`, `.a`,
  …) form panels of their own.
- Errors are those of `tsfill`, with its messages and return codes: data not
  `tsset` (111), a time value repeated within a panel (451), a missing time
  value with `full` (451). As with `tsfill`, the data are left sorted by
  panel and time after errors 451. A result of more than 2,147,483,647
  observations is error 901, before anything changes; data of more than
  2,147,483,647 observations (Stata/MP) are left to `tsfill`.
- When nothing is to be added, `ctsfill` only sorts by panel and time, as
  `tsfill` does, so `c(changed)` stays as it was; data already sorted that
  way are left alone.

## Examples

```stata
sysuse xtline1, clear
bysort person (day): drop if _n <= 5*person | mod(_n, 7) == 0
xtset person day

* Fill each person's gaps
ctsfill

* Every person over the whole period, marking the added days
ctsfill, full generate(added)
tabulate added
```

## Stored results

`tsfill` stores nothing. `ctsfill` stores:

| Result | Description |
|--------|-------------|
| `r(N_added)` | Number of observations added |

## How it works

The plugin reads the panel and time variables and works out every added
observation with the same arithmetic as `tsfill` (including Stata's order of
evaluation: `a + b - c` is `a + (b - c)`). On long data it then copies the
observations row by row, each value at its storage width, and writes the
filled dataset in one pass, so Stata's `expand` and its three sorts are not
needed; the sort order is set on the emptied dataset, before the observations
are written back. The dataset is first grown to its final size, so that a
lack of memory shows before anything changes. A failure after the data were
emptied restores them, sort order included; if even that fails, `ctsfill`
keeps the observations and `ctsfill, restore` puts them back (before any
other ctools command runs).

- Wide, short data (fewer than about 3,000 observations per variable), where
  Stata's own sort is faster than the copy, and data with `strL` or `str2045`
  variables, which a plugin cannot write, get the added observations at the
  end of the data, and Stata sorts them into place.
- When a panel's times are not on the grid of the delta (only possible when
  the data changed after `tsset`), or an added time cannot be held exactly by
  the time variable's storage type, `ctsfill` runs `tsfill` itself.

## Differences from tsfill

- `generate()` and `r(N_added)` are additions.
- Observations with the same missing time value in a panel keep their order;
  `tsfill` leaves them in the order of Stata's sort seed.
- Panel data without observations are sorted; `tsfill` fails with error 111
  on a temporary variable it could not create.

## Performance

Seconds (StataNow/MP 19.5 on a Ryzen 9 9950X with 16 ctools threads, other
work running; the smallest time of three runs; 10,000 panels with about 10% of
their times missing and four other variables, one of them a `str8`; filling
adds about 11% to the observations):

| Observations | `tsfill` | `ctsfill` | Speedup | `tsfill, full` | `ctsfill, full` | Speedup |
|---:|---:|---:|---:|---:|---:|---:|
| 1,000,000 | 0.978 | 0.018 | 54× | 1.381 | 0.016 | 86× |
| 10,000,000 | 13.079 | 0.132 | 99× | 16.485 | 0.133 | 124× |

On the 10-million-observation data, randomly ordered data take 0.48 seconds
(`tsfill` 16.3) and the route for `strL` data 2.1 seconds, most of it Stata's
sort. With nothing to add, data already sorted by panel and time take 0.04
seconds. The staged copy is no larger than the data (one million observations
of 150 `byte` variables: peak memory 437 MB, against 302 MB for `tsfill`), and
20,000 observations of 3,000 variables take 0.03 seconds (`tsfill` 0.07). The [README benchmark
profile](../benchmarks/readme_profile/results.md) also times `tsfill`,
`tsfill, full` and a single time series on its 20-variable data: `ctsfill` was
17 to 44 times as fast at 1M, 10M and 25M observations.
