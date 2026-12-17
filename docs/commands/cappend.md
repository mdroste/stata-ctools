# cappend

Append datasets stored on disk to the dataset in memory. `cappend` has the
syntax, results, messages and errors of Stata's `append`.

`cappend` is pinned to `append.ado` 1.0.2 (April 23, 2020). See
[Attribution](../ATTRIBUTION.md#cappend).

## Overview

`cappend` adds the observations of one or more `.dta` files to the end of the
data in memory and leaves what `append` leaves: the same values (extended
missing values included), variables in the same order, storage types widened
as `append` widens them, the same display formats, variable and value labels,
value-label definitions, notes and other characteristics, data label, sort
order (none) and `c(changed)`. Variables of the files that the data lack come
last, in each file's order.

## Syntax

```stata
cappend using filename [filename ...] [, generate(newvar) keep(varlist)
    nolabel nonotes force threads(#) verbose snapshot fast compat(append)]
```

A `filename` without an extension gets `.dta`; quote names with blanks.

## Options

| Option | Description |
|--------|-------------|
| `generate(newvar)` | Create *newvar*: 0 for the observations in memory, 1 for the first file, 2 for the second, ..., with `append`'s value label |
| `keep(varlist)` | Keep only these variables of the files, parsed against each file as `append` parses it |
| `nolabel` | Do not copy value-label definitions from the files |
| `nonotes` | Do not copy the files' notes |
| `force` | Append string to numeric and numeric to string; values of the other kind become missing |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the results |
| `snapshot` | Use `preserve` to protect the data in memory instead of the exact undo |
| `fast` | Skip recovery after an error or interruption |
| `compat(append)` | Run `append` itself |

## Examples

```stata
tempfile domestic foreign
sysuse auto, clear
keep if foreign
save "`foreign'"
sysuse auto, clear
keep if !foreign
save "`domestic'"

use "`domestic'", clear
cappend using "`foreign'", generate(source)
tabulate source
```

## Stored results

As `append` does, `cappend` leaves the results of `describe using` for the
last file in `r()`: `r(N)`, `r(k)`, `r(width)` and `r(datalabel)`.

## How it works

For each file, the plugin reads the file's description (storage types, names,
labels, characteristics, value labels) and checks that it can read the
observations: a format 118 or 119 file (Stata 14 and later) whose records are
all there. It writes the description without observations to a temporary
file, and `append` of that file makes every change `append` of the real file
would make except the observations: new variables, widened storage types,
copied value labels, notes and characteristics, the messages about them, and
its errors. Then `set obs` adds the observations, and the plugin reads the
file's records in blocks of rows, in parallel, and writes each value into
the new observations through the plugin interface. A system missing value or
an empty string is not written: `set obs` left it.

- A file whose variables are all in memory already, at least as wide, that
  has no notes or characteristics and whose value labels the data in memory
  define already (`append` keeps those definitions) changes no variable, so
  the description is not appended (the sort order is cleared at the end, as
  `append` clears it, and `append`'s "label already defined" messages are
  shown). Consecutive files of this kind with the same variables are added
  with one `set obs` and filled by one plugin call.
- Variables that widen: Stata converts each widened variable with a pass over
  the whole dataset, about 0.07 seconds per number and 0.12 per string at one
  million observations of 20 variables. `cappend` instead copies the
  variables from the first one that widens to the last into new variables of
  the new types and drops the old ones, one pass for all, when that takes at
  most 16 variables for each one that widens and none is a `strL`.
- `generate()` is filled by the plugin: zeros for the observations in memory,
  then the file number.

Files go to `append` itself, with the same result, when they hold a `strL`
variable, or a string variable that is a `strL` in memory (a plugin cannot
write `strL`s), meet a frame alias variable (Stata 18), are in a format older
than 118, are read from a URL, are small files that `append` appends faster
than the plugin's fixed steps (fewer than 80,000 values, observations times
variables, that need the description appended without widening a variable,
or fewer than 20,000 values appended to fewer than 10,000 observations), or
are the first file appended to an empty dataset (which `append` loads as
`use` does). Every file goes to `append` when the data in memory already
exceed 2,147,483,647 observations, or would with the file.

## Differences from append

- If `cappend` fails or is interrupted, it leaves the data in memory exactly as
  they were, without writing a copy to disk; `append` keeps the files it
  appended before the one that failed. `snapshot` uses `preserve` instead,
  and `fast` keeps whatever was done.
- With `generate()`, `append` answers an error in a file by dropping the
  appended observations and the marker variable and going on with the next
  file; the next file it appends fails with error 111, and without one
  `append` ends without an error. `cappend` gives the same results and
  return codes, except that a failure leaves the data as they were.

## Performance

Seconds (StataNow/MP 19.5 on an Apple M4 Pro, 12 ctools threads, other work
running; the median of nine runs, `append` and `cappend` taking turns) for
the 20-variable data of the README profile with these files appended: the
same 20 variables (`append`), four files of a quarter of the observations
each (`many`), 50 more variables (`wide`), two strings widened to `str20`
and eight new `str24`s (`str`), nine numeric variables widened to `double`
(`promote`), and two quarter files with `generate()` (`generate`):

| Observations | Case | `append` | `cappend` | Speedup |
|---:|---|---:|---:|---:|
| 100,000 | append | 0.015 | 0.0024 | 6× |
| 100,000 | many | 0.016 | 0.0035 | 5× |
| 100,000 | wide | 0.047 | 0.0076 | 6× |
| 100,000 | str | 0.035 | 0.0074 | 5× |
| 100,000 | promote | 0.041 | 0.0057 | 7× |
| 100,000 | generate | 0.010 | 0.0025 | 4× |
| 1,000,000 | append | 0.149 | 0.020 | 8× |
| 1,000,000 | many | 0.156 | 0.021 | 7× |
| 1,000,000 | wide | 0.455 | 0.062 | 7× |
| 1,000,000 | str | 0.411 | 0.059 | 7× |
| 1,000,000 | promote | 0.697 | 0.043 | 16× |
| 1,000,000 | generate | 0.094 | 0.013 | 7× |

Most of `cappend`'s time is the plugin interface's writes, about 6 ns a
value on one thread (decoding and reading included), scaling to about 8
threads; `set obs` and, for a file that adds variables, the template's
`append` take most of the rest. Strings write more slowly than numbers.
Small files gain where `append` is slow: `append` passes over the whole
dataset for each file and widens each variable separately, so ten files of
100 observations appended to 300,000 took 5.4 ms with `append` and 2.4 ms
with `cappend`, and one file of 1,000 observations that widens nine
variables of a million observations 0.68 s and 0.04 s. Small files that
need their description appended (notes, characteristics or new variables)
without widening a variable go to `append` and cost a little more than
`append` itself, as does the first file into an empty dataset, which
`append` loads as `use` loads it.

`benchmarks/profiles.do` holds the `append`, `append_many`, `append_wide` and
`append_str` comparisons of the README profile, and the `cappend_thresholds`
workload of `benchmarks/diagnostics.do` reproduces the size rules.
