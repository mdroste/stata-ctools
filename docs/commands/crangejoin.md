# crangejoin

Join observations whose key falls within an interval. `crangejoin` has the
syntax and results of Robert Picard's `rangejoin` (SSC).

`crangejoin` is pinned to `rangejoin` 1.1.3 (April 13, 2021). See
[Attribution](../ATTRIBUTION.md#crangejoin).

## Overview

Each observation of the data in memory (the master data) is paired with every
observation of the using file that has the same `by()` values and a key within
the master observation's interval, bounds included. Master observations
without a match are kept, with missing values in the using variables. The
result replaces the data in memory. The default path requires no community packages.

## Syntax

```stata
crangejoin keyvar low high using filename [, by(varlist) keepusing(varlist) ///
    prefix(string) suffix(string) all threads(#) verbose snapshot fast compat(rangejoin)]
```

`keyvar` must be numeric in the using file. `low` and `high` each take one of
three forms:

| Bound | Meaning |
|-------|---------|
| Numeric master variable | Absolute bound, observation by observation |
| Number | Offset from the master's `keyvar` when the master has it; otherwise an absolute bound |
| `.` (or a missing value in a bound variable) | No bound on that side |

For example, `date -1 1` matches using dates within one day of the master
date. `if` and `in` are not allowed; drop unwanted master observations first.

## Options

| Option | Description |
|--------|-------------|
| `by(varlist)` | Match only observations with the same values of these variables, numeric or string. Missing values form groups of their own, and each extended missing value (`.a`, `.b`, …) is a group of its own. `keyvar` cannot also be a `by()` variable |
| `keepusing(varlist)` | Using variables to keep; the key and `by()` variables are always kept |
| `prefix(string)` | Prefix for using variables whose names the master already has |
| `suffix(string)` | Suffix for those variables; `suffix(_U)` is the default when neither `prefix()` nor `suffix()` is given |
| `all` | Rename every using variable except the `by()` variables |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the join |
| `compat(rangejoin)` | Run the installed `rangejoin` and its `rangestat` dependency, with their own capacity limits and error behavior. Incompatible with `snapshot` or `fast`. |
| `snapshot` | Restore the master after a failure from a `preserve` snapshot (written to disk above `c(max_preservemem)`) |
| `fast` | Keep no copy of the master; a failure or Break can leave the data partly joined. Not allowed with `snapshot` |

`crangejoin` exits with an error if the renamed variables would have
conflicting names.

## Examples

Run each block in a do-file to keep its temporary dataset available.

```stata
* Every trading day within five days of each day
tempfile sp500_close
sysuse sp500, clear
keep date close
save "`sp500_close'"
crangejoin date -5 5 using "`sp500_close'"

* Cars priced within 100 of each car's price, with the bounds in variables
tempfile cars
sysuse auto, clear
keep make price
save "`cars'"
generate lower = price - 100
generate upper = price + 100
crangejoin price lower upper using "`cars'", keepusing(make)

* Every pair of days of the same person (missing bounds are unbounded)
tempfile diary
sysuse xtline1, clear
keep if day < td(1feb2002)
save "`diary'"
crangejoin day . . using "`diary'", by(person) suffix(_all)
```

## What the result looks like

**Observations.** The master observations stay in their original order. The
matches of each are ordered by the using key, with ties in their order in the
using file. Every matching pair is an observation of the result, so the result
can be much larger than either input.

**Which observations match.** Using observations with a missing key never
match. If the master has `keyvar`, its observations with a missing key never
match either, even with bound variables. An interval whose lower bound is
above its upper bound matches nothing. If no master observation has a valid
interval, or no using observation has a nonmissing key, `crangejoin` exits
with error 2000, as `rangejoin` does.

**Variables.** Variable metadata are kept. Variables may be numeric, `str#`
or `strL`, but `by()` variables cannot be `strL` (error 106 with `merge`'s
message, as in `rangejoin`).

## If something fails

By default, an error or Break restores the master data. The copy is kept in
memory on Stata 16 or later; Stata 14 and 15 use `preserve`. `snapshot` uses
`preserve` on every version, and `fast` keeps no copy. See
[When a command fails](../COMPATIBILITY.md#when-a-command-fails).

## Stored results

`crangejoin` stores no results in `r()` or `e()`.

## Differences from rangejoin

- The plugin limits each input and the result to 2,147,483,647 rows. It sums match counts and unmatched master rows before resizing the data and returns 920 on overflow. Use `compat(rangejoin)` to try the installed implementation. Its usable capacity depends on Stata and its dependencies.
- `threads()`, `verbose`, `snapshot` and `fast` are additions. `rangejoin`
  and `rangestat` are needed only for `compat(rangejoin)`.

## Performance

Memory use and run time grow with the number of matches, which can far exceed
the number of input observations.

Seconds from the README benchmark profile (the profile's 20-variable data;
StataNow/MP 19.5 on a Ryzen 9 9950X with 16 ctools threads; the smaller time
of two passes):

| Observations | `rangejoin` | `crangejoin` | Speedup |
|---:|---:|---:|---:|
| 1,000,000 | 5.319 | 0.296 | 18× |
| 10,000,000 | 55.783 | 2.735 | 20× |
| 25,000,000 | 154.562 | 7.056 | 22× |

See the [published results](../benchmarks/readme_profile/results.md) and
[how the comparison is run](../performance/README.md).
