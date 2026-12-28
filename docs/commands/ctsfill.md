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

```text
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
| `compat(tsfill)` | Run Stata's `tsfill`: use it to reproduce its order of observations with the same missing time value or its error on panel data without observations, or to fill beyond 2,147,483,647 observations. Not allowed with `restore` |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the results |
| `restore` | Put back data `ctsfill` still holds after a failed write (see below) |

## What the result looks like

- Observations are sorted by panel and time (`sortedby` is the panel and
  time variables, as after `tsfill`), and the `tsset` settings in the `_dta`
  characteristics are unchanged.
- As with `tsfill`, the order of observations with the same missing time value
  in a panel is not fixed: it can depend on the data size and on Stata's sort
  seed.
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
  `tsfill` does; data already sorted that way are left alone. `c(changed)`
  stays as it was unless `generate()` adds its variable.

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
other ctools command runs). Retry in the original frame. Leave its empty
dataset in place with the original variable names, order and storage types.

- Wide, short data (fewer than about 3,000 observations per variable), where
  Stata's own sort is faster than the copy, data with `strL` or `str2045`
  variables, which a plugin cannot write, and data with `e(sample)` set get the
  added observations at the end of the data, and Stata sorts them into place.
- When a panel's times are not on the grid of the delta (only possible when
  the data changed after `tsset`), or an added time cannot be held exactly by
  the time variable's storage type, `ctsfill` runs `tsfill` itself.

## Differences from tsfill

- `generate()` and `r(N_added)` are additions.
- Panel data without observations are sorted; `tsfill` fails with error 111
  on a temporary variable it could not create.

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) times `tsfill`, `tsfill, full`
and a single time series on its 20-variable data; see
[how it is run](../performance/README.md#compare-replace-generate-and-tsfill).

Data already sorted by panel and time are fastest. Data in another order take
longer, and `strL` data longest, because Stata sorts them. The copy of the data
kept while they are rearranged is no larger than the data.
