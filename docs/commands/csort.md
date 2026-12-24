# csort

Sort Stata datasets.

## Overview

By default, `csort` sorts observations in ascending key order and keeps tied observations
in their original order. It records the sort order unless you specify
`nosortedby`. Use `stream()` to reduce memory use on wide datasets.

Only `in` ranges are supported; `if` is not allowed. An `in` range or a dataset
containing `strL` variables runs `sort, stable` by default. This also
applies above 2,147,483,647 observations, and when `e(sample)` is set and the
dataset has no room for another variable (see `c(maxvar)`). Use
`compat(sort) unstable` for native tie order with the original sort seed.

Break takes effect after sorting finishes. If a read, write, or allocation
fails during reordering, `csort` restores the original row order. Reload the
data if the command reports that recovery also failed.

Stata marks data as sorted only through `sort`, which passes over the sort
variables of every observation. To avoid that pass, `csort` may empty the
dataset while it holds the sorted observations, mark the empty dataset and
grow it back before writing them. If Stata cannot allocate the observations
again, they are lost: `csort` reports the error and leaves the dataset with
no observations. `nosortedby` never empties the dataset.

## Syntax

```text
csort varlist [in] [, compat(sort) unstable options]
```

## Options

| Option | Description |
|--------|-------------|
| `algorithm(string)` | Sort algorithm: `auto` (default), `lsd`, `msd`, `timsort`, `sample`, `counting`, `merge`, or `ips4o` |
| `stream(#)` | Stream 1–16 variables at a time |
| `nostream` | Disable automatic streaming, which `csort` uses when its copy of the data would take more than half of the available memory. Overrides `stream()` |
| `nosortedby` | Skip the final step that records the data as sorted (the sort marker) |
| `compat(sort)` | Keep the caller's `r()` results, also after an error. The default posts sorting diagnostics. |
| `unstable` | With `compat(sort)`, call native `sort` for its seed-dependent tie order. Use only native sort options. |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown |
| `stable` | Accepted for compatibility with `sort`; `csort` is stable by default |

## Examples

To sort without losing the results of a restricted summary, use

```stata
sysuse auto, clear
summarize price if foreign
csort price, compat(sort)
display r(N)
```

The displayed count is 22. Without `compat(sort)`, `r(N)` is 74, the number of observations in the dataset.

```stata
sysuse auto, clear
csort foreign price
list foreign price in 1/5
csort make, stream(4)
```

## Algorithm selection guide

Use the default `algorithm(auto)` unless you are measuring a specific
workload. It selects counting or radix sorting from the key types and ranges.
`timsort` can help with partially sorted data. See the option table for all
available algorithms.

## Supported variable types

- Numeric variables (all Stata numeric types)
- Fixed-width string variables
- strL variables, as keys or not: datasets with strL variables are sorted by `sort, stable`; `nosortedby` then clears the sort marker
- Multiple sort keys (sorts by first variable, then second, etc.)

## Stored results

`csort` returns the following in `r()`.

| Result | Description |
|--------|-------------|
| `r(N)` | Observations in the dataset |
| `r(time_load)`, `r(time_sort)` | Seconds loading the data and finding the order |
| `r(time_store)` | Seconds reordering the observations and writing them back |
| `r(time_permute)`, `r(time_stream)` | Streaming mode: seconds reordering the sort variables and streaming the others; otherwise 0 |
| `r(time_cleanup)` | Seconds freeing memory; usually 0 |
| `r(time_total)` | Total C plugin time in seconds |
| `r(stream)` | Whether streaming was used |
| `r(threads_max)`, `r(openmp_enabled)` | Thread limit and OpenMP availability |
| `r(algorithm)`, `r(sortvars)`, `r(cmd)` | Algorithm, sort keys, and command name |

Without `in`, data already marked as sorted by exactly the varlist are left
alone, and all times are 0. When `sort, stable` does the work (see
[Overview](#overview)), all times are missing. In both cases, `r(stream)` is 0,
and `r(threads_max)` and `r(openmp_enabled)` are missing.

Native `sort` leaves the caller's `r()` results alone. By default, `csort` replaces them with the results above.

## Technical notes

By default, `csort` is stable and places numeric missing values after nonmissing values.

By default `csort` holds a copy of every observation while it sorts. It
streams instead (as with `stream()`) when that copy would take more than half
of the memory available now: free memory plus memory the operating system can
reclaim at once, such as its file cache and standby pages, within any cgroup
memory limit on Linux (containers and job schedulers). `verbose` reports the
size of the copy and the memory available. When the platform cannot report
available memory, `csort` streams datasets with more than 30 variables and 10
million observations.
`nosortedby` skips recording the sort order; later commands may then sort
again even though the observations are already ordered.

## See also

- [ctools Overview](../../README.md)
- [cmerge](cmerge.md) - Merge datasets
