# cencode

Convert strings to labeled numeric variables.

## Overview

`cencode` converts string variables to numeric variables with value labels. It accepts multiple variables and can replace the originals.

## Syntax

```stata
cencode varlist [if] [in], {generate(newvarlist) | replace} [options]
```

## Options

| Option | Description |
|--------|-------------|
| `generate(newvarlist)` | Names of the new variables, one per source variable; required unless `replace` is specified |
| `replace` | Replace each source with its encoded numeric variable; cannot be combined with `generate()` |
| `label(name)` | Name for the value label (default: same as newvar) |
| `noextend` | Do not extend existing value label |
| `verbose` | Display a timing breakdown |
| `threads(#)` | Maximum number of threads, from 1 to 256; zero uses the ctools thread setting (by default the number of usable CPUs, at most 16) |

## Examples

```stata
* Basic usage - encode a string variable
sysuse auto, clear
cencode make, generate(make_code)

* View the encoded values and labels
tabulate make_code
label list make_code

* Encode with a custom label name
cencode make, generate(make_num) label(car_makes)

* Encode with verbose timing output
cencode make, generate(make_verbose) verbose

* Encode only foreign cars
cencode make if foreign == 1, generate(foreign_make)
```

## Remarks

Codes are assigned to the distinct strings in sorted (bytewise) order, as by `encode`. With an existing value label, strings already labeled keep their value (the smallest, if a string has several), and new strings are numbered after the label's largest value, as with `encode`. Large value labels are installed quickly.

These cases are handled by `encode`: `strL` values longer than 2,045 bytes or holding binary data; `noextend` with an unlabeled string; existing labels with extended missing values or text longer than 2,045 bytes; and codes beyond the `long` range.

## Performance

See the [published profiler results](../benchmarks/readme_profile/results.md)
and [run metadata](../benchmarks/readme_profile/manifest.json) for measured
encoding times. Reproduce them with the [benchmark runner](../performance/README.md).
The C implementation keeps a four-byte code per observation and storage for the
unique strings, so memory use depends on both the number of rows and the number
and length of distinct values.

## Stored Results

`cencode` stores the following in `r()`. As with `encode`, other results already in `r()` are kept, even if the command fails.

| Scalar | Description |
|--------|-------------|
| `r(N_unique)` | Number of unique strings encoded for the last source variable |
| `r(N_vars)` | Number of variables encoded |

## Limitations

- Maximum of 65,536 unique values (Stata value label limit)
- Empty strings and observations excluded by `if`/`in` become numeric missing values, including with `replace`

## Comparison with Native `encode`

| Feature | Stata `encode` | `cencode` |
|---------|----------------|-----------|
| Multiple source variables | No | Yes |
| Replace source variables | No | Yes |

## Errors

New variable names must be distinct and must not already exist. If `cencode` fails, the variables and value labels are left as they were.

## See Also

- [ctools Overview](../../README.md)
- Stata's `encode` command: `help encode`
- Stata's `decode` command for reverse operation
