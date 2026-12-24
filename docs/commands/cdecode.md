# cdecode

Convert labeled numeric variables to strings holding the label text. `cdecode`
has the syntax and results of Stata's `decode`, and also takes several
variables at once and a `replace` option.

`cdecode` is pinned to `decode` as built into StataNow 19.5 (revision 14 Oct
2026); built-in commands have no version line. See
[Attribution](../ATTRIBUTION.md#cdecode).

## Overview

For each observation, `cdecode` looks up the value of the source variable in
its value label and writes the label text to a string variable. Unlabeled
values, including unlabeled missing values, give empty strings. Labeled
extended missing values (`.a`, `.b`, …) are decoded, and label text is copied
literally. `cdecode` is the counterpart of [`cencode`](cencode.md).

## Syntax

```text
cdecode varlist [if] [in], {generate(newvars) | replace} [maxlength(#) threads(#) verbose]
```

The source variables must be numeric and have a value label attached. A
string variable exits with error 108 and a variable without a value label with
error 182, with `decode`'s messages.

## Options

| Option | Description |
|--------|-------------|
| `generate(newvars)` | New string variables, one distinct name per source variable; ranges such as `s1-s2` are not allowed |
| `replace` | Replace each source variable with its decoded string; the variable keeps its name, notes and characteristics |
| `maxlength(#)` | Keep at most `#` bytes per string, preserving whole characters. Specify an integer from 1 to 32,000. By default `decode` chooses the storage type, including `strL` for long labels. |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown and how many variables the plugin and `decode` each decoded |

Exactly one of `generate()` and `replace` is required.

## Examples

```stata
* Sample data with a value label
clear
set obs 100
generate region = ceil(runiform() * 4)
label define region_lbl 1 "North" 2 "South" 3 "East" 4 "West"
label values region region_lbl

* Decode one variable
cdecode region, generate(region_str)

* Keep at most three bytes
cdecode region, generate(region_short) maxlength(3)

* Decode only some observations
cdecode region if region <= 2, generate(region_ns)

* Two variables in one call, then replace the codes with strings
clonevar region2 = region
cdecode region region2, generate(label1 label2)
cdecode region region2, replace
```

## What the result looks like

Observations outside `if`/`in` get empty strings, also with `replace`. If a
conversion of several variables fails, the original variables are restored.

`cdecode` uses Stata's `decode` for all variables if the plugin is unavailable
or the dataset exceeds 2,147,483,647 observations. It also passes individual
variables to `decode` when the result needs `strL` storage or `maxlength()`
would truncate text containing multibyte characters. `r(N_plugin)` counts
the variables the plugin decoded.

## Stored results

Like `decode`, `cdecode` leaves the results already in `r()` in place, even
when it fails. It adds:

| Result | Description |
|--------|-------------|
| `r(N_vars)` | Number of variables decoded |
| `r(N_plugin)` | Number of those decoded by the ctools plugin |

## Differences from decode

- Several variables can be decoded in one call.
- `replace` decodes the variables in place; `decode` always creates a new
  variable.
- `r(N_vars)` and `r(N_plugin)` are added to `r()`.

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) runs
`cdecode category, gen(result)` against `decode` on its 20-variable data, where
`category` is a `byte` variable with four labeled values; see
[how it is run](../performance/README.md#run-from-stata).
