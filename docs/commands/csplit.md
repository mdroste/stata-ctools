# csplit

Split a string variable into new variables. `csplit` has the syntax and
results of Stata's `split`.

`csplit` is pinned to `split.ado` 2.1.0 (November 2, 2021). See
[Attribution](../ATTRIBUTION.md#csplit).

## Overview

`csplit` splits a string variable into new variables *stub*1, *stub*2, …,
using spaces or the strings in `parse()` as delimiters. The number of new
variables is the largest number of fields in the selected observations.
Delimiters match literal bytes: quoted CSV fields are not interpreted (use
[`cimport`](cimport.md) to read a delimited file with quoted fields).

## Syntax

```stata
csplit strvar [if] [in] [, generate(stub) parse(parse_strings) notrim ///
    limit(#) destring force float ignore(strings) percent threads(#) verbose]
```

Observations outside `if`/`in` get empty strings (missing values after
`destring`). If no observation is selected, `csplit` exits with error 2000.

## Options

| Option | Description |
|--------|-------------|
| `generate(stub)` | Name the new variables *stub*1, *stub*2, …; the default stub is the name of `strvar`. The names must be new |
| `parse(parse_strings)` | One or more literal delimiters, which may be several characters long, for example `parse("\|" ";" "::")`. Without it, spaces separate the fields |
| `notrim` | Keep leading and trailing spaces; requires `parse()` |
| `limit(#)` | Create at most # fields; the rest of the text is discarded. # must be positive |
| `destring` | Convert the new variables to numeric using Stata's `destring` rules |
| `force` | With `destring`: values that cannot be converted become missing |
| `float` | With `destring`: store as `float` |
| `ignore(strings)` | With `destring`: remove these characters before converting |
| `percent` | With `destring`: convert percentages |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the results |

`force`, `float`, `ignore()` and `percent` require `destring`. Without
`force`, a variable that holds nonnumeric values stays a string.
For fixed-width input, [`cdestring`](cdestring.md) normally converts
the fields together. If staging all fields would exceed `maxvar`,
Stata's `destring` converts them one at a time.

## How fields are formed

- Without `parse()`, spaces separate the fields, and leading and trailing
  spaces are removed from the remaining text after each field is split off.
- With `parse()`, leading and trailing spaces of the string are removed
  before splitting (unless `notrim`), and no other spaces are removed.
- Where several delimiters match at the same position, the last one listed is
  used.
- Adjacent delimiters give an empty field. A trailing delimiter does not
  create another variable unless another observation needs it.

## Examples

```stata
sysuse auto, clear

* Split on commas
generate address = make + ", " + cond(foreign, "Foreign", "Domestic") + ", " + string(price)
csplit address, generate(part) parse(",")

* Two delimiters, at most four fields
generate codes = string(rep78) + "::" + string(mpg) + ":" + string(trunk)
csplit codes, parse("::" ":") limit(4)

* Convert the fields to numbers
generate values = string(headroom) + "," + string(turn)
csplit values, parse(",") destring
```

## Stored results

For a fixed-width string variable, `csplit` stores in `r()`:

| Result | Description |
|--------|-------------|
| `r(varlist)` | Names of the new variables, followed by a space, as in `split` |
| `r(nvars)` | Number of new variables (macro) |
| `r(k_new)` | Number of new variables (scalar) |

For a `strL` variable, the results are those of `split`.

## Differences from split

- A `strL` variable is split by Stata's `split` itself; the plugin handles
  fixed-width strings.
- `threads()` and `verbose` are additions.

## Performance

Seconds from the README benchmark profile (the profile's 20-variable data;
StataNow/MP 19.5 on a Ryzen 9 9950X with 16 ctools threads; the smaller time
of two passes):

| Observations | `split` | `csplit` | Speedup |
|---:|---:|---:|---:|
| 1,000,000 | 3.147 | 0.022 | 143× |
| 10,000,000 | 25.305 | 0.149 | 170× |
| 25,000,000 | 79.286 | 0.389 | 204× |

See the [published results](../benchmarks/readme_profile/results.md) and
[how the comparison is run](../performance/README.md).
