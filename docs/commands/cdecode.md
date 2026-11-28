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

```stata
cdecode varlist [if] [in], {generate(newvarlist) | replace} [maxlength(#) threads(#) verbose]
```

The source variables must be numeric and have a value label attached. A
string variable exits with error 108 and a variable without a value label with
error 182, with `decode`'s messages.

## Options

| Option | Description |
|--------|-------------|
| `generate(newvarlist)` | New string variables, one distinct name per source variable |
| `replace` | Replace each source variable with its decoded string; the variable keeps its name, notes and characteristics |
| `maxlength(#)` | Truncate the strings to at most `#` characters, by `decode`'s rules; `#` is an integer from 1 to 32,000. By default the storage type is the one `decode` chooses, `strL` for long labels |
| `threads(#)` | Maximum threads; zero uses the ctools thread setting. No effect on variables decoded by `decode` itself |
| `verbose` | Display a timing breakdown |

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

* Keep at most three characters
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

`cdecode` passes a variable to Stata's `decode` when the result needs `strL`
storage (label text longer than 2,045 bytes), when `maxlength()` would cut
text that contains multibyte characters, or when the ctools plugin is not
available. `r(N_plugin)` counts the variables the plugin decoded.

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

The README speedups come from the benchmark profile, which runs
`cdecode category, gen(result)` on its 20-variable datasets, where `category`
is a `byte` variable with four labeled values (see the
[published results](../benchmarks/readme_profile/results.md) and
[how the comparison is run](../performance/README.md#run-from-stata)).
Smallest time of two passes, StataNow 19.5 MP with 4 processors for `decode`,
16 threads for ctools, on a machine shared with other work:

| Observations | `decode` | `cdecode` | Speedup |
|-------------:|---------:|----------:|--------:|
| 1M | 0.020 s | 0.009 s | 2.2× |
| 10M | 0.201 s | 0.051 s | 3.9× |
| 25M | 0.557 s | 0.113 s | 4.9× |
