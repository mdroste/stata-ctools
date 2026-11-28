# csort

Sort Stata datasets.

## Overview

`csort` sorts the data in ascending order of `varlist`, like `sort, stable`. `algorithm()` selects the sorting method:

- **LSD Radix Sort**: Best for numeric keys and short strings (up to 16 bytes), alone or combined
- **MSD Radix Sort**: Best for long variable-length strings with common prefixes
- **Timsort**: Best for partially sorted data (panel data, time series)

The default `auto` mode chooses an algorithm from the key types and ranges: counting sort (falling back to LSD) when every key is numeric, LSD when the string keys are at most 16 bytes wide (`str1`-`str16`), and MSD when any string key is wider. `sample`, `counting`, `merge`, and `ips4o` are also available. Like native `sort`, `csort` does not allow `if` but accepts `in`: `csort varlist in range` orders only the observations in the range and leaves the others in place. That form is run by `sort, stable` itself, which sets the sort marker only when the range covers the whole dataset.

`csort` keeps no copy of the dataset while it sorts, so it needs no memory or disk space for `preserve`. Break takes effect only once the data, the sort marker and `e(sample)` agree. If a sorted value cannot be written back, `csort` puts every variable back in its original order, leaves the sort marker as it was and exits with the error. Streaming mode (`stream()`, or chosen automatically for large, wide data) writes the variables back a few at a time; when a read, write or memory allocation fails after some of them were reordered, `csort` moves those back too, using memory it set aside before the first write. If restoring the order fails as well, `csort` says the data may be inconsistent, and the dataset should be reloaded.

## Syntax

```stata
csort varlist [in] [, options]
```

## Options

| Option | Description |
|--------|-------------|
| `algorithm(string)` | Sort algorithm: `auto` (default), `lsd`, `msd`, `timsort`, `sample`, `counting`, `merge`, or `ips4o` |
| `stream(#)` | Stream 1–16 variables at a time |
| `nostream` | Disable automatic streaming |
| `nosortedby` | Skip the final step that records the data as sorted (the sort marker) |
| `threads(#)` | Maximum threads |
| `verbose` | Display a timing breakdown |
| `stable` | Accepted for compatibility with `sort`; `csort` is always stable |

## Examples

```stata
* Basic usage - sort by single variable (uses automatic algorithm selection)
csort id

* Sort by multiple variables
csort state year firm_id

* Sort with timing output
csort myvar, verbose

* Short string and numeric keys together (automatic selection uses LSD)
csort state_code year

* Use MSD radix sort (better for long variable-length strings)
csort company_name, algorithm(msd)

* Use Timsort (better for partially sorted data)
csort id time, algorithm(timsort)
```

## Algorithm Selection Guide

### LSD Radix Sort
**Best for:**
- Numeric keys
- String keys of up to 16 bytes (codes, abbreviations, short names), alone or mixed with numeric keys
- General-purpose sorting when you're unsure

### MSD Radix Sort
**Best for:**
- Long variable-length strings (names, addresses, identifiers wider than 16 bytes)
- Strings with common prefixes (state names, company names)
- Data where elements can be distinguished by their first few characters

**Example use cases:**
```stata
* Sorting names - MSD stops early when prefixes differ
csort last_name first_name, algorithm(msd)

* Sorting categorical strings with common prefixes
csort state_name, algorithm(msd)
```

### Timsort
**Best for:**
- Partially sorted data (common in panel and time-series data)

**Example use cases:**
```stata
* Panel data already sorted by ID, needs time sort
sort panelid  // Already sorted by ID
csort panelid year, algorithm(timsort)  // Timsort exploits existing order

* Re-sorting data that's mostly in order
csort date_var, algorithm(timsort)
```

## Supported Variable Types

- Numeric variables (all Stata numeric types)
- Fixed-width string variables
- strL variables, as keys or not: datasets with strL variables are sorted by `sort, stable`; `nosortedby` then clears the sort marker, and the timing results are missing
- Multiple sort keys (sorts by first variable, then second, etc.)

## Stored Results

`csort` returns the following in `r()`.

| Result | Description |
|--------|-------------|
| `r(N)` | Observations in the sorted dataset |
| `r(time_load)`, `r(time_sort)`, `r(time_permute)` | Loading, ordering, and permutation times in seconds |
| `r(time_store)`, `r(time_stream)`, `r(time_cleanup)` | Storage, streaming, and cleanup times in seconds |
| `r(time_total)` | Total C plugin time in seconds |
| `r(stream)` | Whether streaming was used |
| `r(threads_max)`, `r(openmp_enabled)` | Thread limit and OpenMP availability |
| `r(algorithm)`, `r(sortvars)`, `r(cmd)` | Algorithm, sort keys, and command name |

A timing result is missing when the selected method does not measure that stage.

Native `sort` leaves the caller's `r()` results alone; `csort` replaces them with the results above.

## Technical Notes

- By default, `csort` records the dataset as sorted after reordering observations. Stata sets that record only through `sort`, which passes over the keys of every observation even when they are in order. Where that pass costs more than rewriting the dataset (from 100,000 observations, with a string key and observations up to 1,024 bytes wide, two or more numeric keys up to 256 bytes, or one numeric key from 1 million observations up to 128 bytes), `csort` instead keeps the sorted observations in the plugin, drops them, runs `sort, stable` on the empty dataset, restores the observation count with `set obs` and writes them back; otherwise it calls `sort, stable` on the sorted data. Both give the same data, sort marker and `c(sortrngstate)`. `nosortedby` skips this step
- Missing values are sorted to the end (consistent with Stata's convention)

## See Also

- [ctools Overview](../../README.md)
- [cmerge](cmerge.md) - Merge datasets
