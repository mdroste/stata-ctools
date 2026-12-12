# cdestring

Convert strings containing numbers to numeric variables. `cdestring` extends
Stata's `destring` syntax with `if` and `in`.

`cdestring` is pinned to `destring.ado` 2.4.4 (September 15, 2016), originally
written by Nicholas J. Cox. See [Attribution](../ATTRIBUTION.md#cdestring).

## Overview

`cdestring` parses each string in double precision (or float precision with
`float`) and stores the result in the smallest storage type that holds those
values. It either creates new variables (`generate()`) or replaces the string
variables (`replace`).

Without a varlist, `cdestring`, like `destring`, works on every variable in
the dataset: string variables are converted, and numeric ones are reported as
already numeric and left alone. `generate()` must then name a new variable for
every variable in the dataset.

If a selected observation holds a value that is not a number (after the characters in
`ignore()` are removed), that variable is not converted unless `force` is
specified. `cdestring` displays a message such as
`x: contains nonnumeric characters; no generate`, converts the other
variables, and returns 0.

## Syntax

```stata
cdestring [varlist] [if] [in], {generate(newvarlist) | replace} ///
    [ignore("chars" [, aschars asbytes illegal]) force float percent dpcomma threads(#) verbose]
```

## Options

| Option | Description |
|--------|-------------|
| `generate(newvarlist)` | New numeric variables, one per source variable; ranges such as `n1-n3` are allowed. Each is placed right after its source |
| `replace` | Replace the string variables with numeric variables of the same name, keeping their positions, notes and characteristics |
| `ignore("chars")` | Remove these characters before converting; for example `ignore("$,")` turns `"$1,234.56"` into `"1234.56"` |
| `ignore(..., aschars)` | `chars` are Unicode characters (the default) |
| `ignore(..., asbytes)` | `chars` are bytes, removed one by one; cannot be combined with `aschars` or `illegal` |
| `ignore(..., illegal)` | Also remove invalid Unicode (every byte outside well-formed UTF-8) |
| `force` | Convert nonnumeric values to missing instead of leaving the variable unconverted |
| `float` | Parse as `float` instead of `double` before compression |
| `percent` | Remove `%` signs. If any selected value of a variable contains `%`, divide all converted values of that variable by 100 |
| `dpcomma` | The first comma is the decimal point; a value containing a period is nonnumeric |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown |

Exactly one of `generate()` and `replace` is required. The `ignore()` string
must be quoted when it contains a comma or suboptions are given. Numbers
outside the range of a `double` (such as `"1e400"`), or of a `float` with
`float`, count as nonnumeric.

## What is converted

Under `version 13` or earlier, an unqualified call uses Stata's byte
parser. For example, `version 13: cdestring money, gen(n) ignore(,)`
accepts a bare comma. Qualifiers remain a ctools extension with modern
parsing. With `replace`, values outside the selection become missing.

| String | Result |
|--------|--------|
| `"123"`, `"-456"`, `"+789"` | Integers |
| `"123.456"`, `"-0.123"`, `".5"` | Decimals |
| `"1.23e4"`, `"1.23E-4"`, `"1e10"` | Scientific notation; the exponent needs a digit (`"1e+"` is nonnumeric) |
| `"1.8X+004"`, `"-1.0x-1"` | Stata's hexadecimal format (`%21x`), as `real()` reads it: 24 and -.5 |
| `"1234,56"` | 1234.56 with `dpcomma`; with `ignore(".")` also `"1.234,56"` |
| `""`, blanks only, `"."` | System missing (`.`) |
| `".a"` to `".z"` | Extended missing values `.a` to `.z`; with `percent`, `.` when the variable is divided by 100 |
| `"NA"`, `"NaN"`, other text | Nonnumeric |

Only observations selected by `if`/`in` are converted. New variables are
missing outside that sample; with `replace`, unselected observations also
become missing, because the variable changes from string to numeric. Each
converted variable gets the characteristics `destring` (the characters
removed) and `destring_cmd` (the `cdestring` command).

`percent` checks each variable separately. If the selection includes
`"2%"` and `"4"` in the same variable, they become 0.02 and 0.04.
If the only percent sign lies outside the selection, `"4"` becomes 4.
Use `ignore("%")` alone to remove the sign and keep the original scale.

With `if` or `in`, the entire dataset must fit within 2,147,483,647 observations
(error 920). Without qualifiers, `cdestring` calls `destring` on larger
datasets or under `version` 13 or earlier. Those calls ignore `verbose`
and `threads()` and leave all ctools scalars unchanged.

Both `str#` and `strL` variables are supported. A `strL` variable holding text
longer than 2,045 bytes, or binary values, is converted in Stata instead of
the plugin.

## Examples

```stata
* Sample data with numbers stored as strings
clear
set obs 100
generate str10 price_str = string(runiform()*1000, "%9.2f")
generate str10 qty_str = string(round(runiform()*100))

* Convert two variables
cdestring price_str qty_str, generate(price qty)

* Currency symbols and thousands separators
generate str15 cost = "$" + string(runiform()*10000, "%10.2fc")
cdestring cost, replace ignore("$,")

* Decimal comma, period as thousands separator
generate str12 euro_price = "1.234,56"
cdestring euro_price, generate(euro_num) dpcomma ignore(".")

* Only observation 1 contains a percent sign
generate str2 pct = cond(_n == 1, "2%", "4")
cdestring pct, generate(pct_frac) percent
cdestring pct if _n > 1, generate(pct_sub) percent
assert pct_frac == .04 & pct_sub == 4 if _n > 1

* Nonnumeric values become missing
replace price_str = "N/A" in 1/10
cdestring price_str, generate(price_forced) force

* Four threads, with a timing table
cdestring qty_str, generate(qty_parallel) threads(4) verbose
```

## Stored results

`cdestring` stores the following global scalars, read with
`scalar(_cdestring_...)`:

| Result | Description |
|--------|-------------|
| `_cdestring_n_converted` | Number of values that were numbers or missing-value strings |
| `_cdestring_n_failed` | Number of nonnumeric values, summed over variables (with or without `force`) |

The plugin records the following diagnostics even without `verbose`.
They cover only conversions handled by the plugin. If all string inputs
take the `strL` path in Stata, the times are zero and thread diagnostics can be
absent or reflect a previous call. With only numeric inputs, `cdestring`
sets both counts above to zero and leaves these diagnostics unchanged.
Delegating the entire call to `destring` leaves all scalars unchanged.

| Result | Description |
|--------|-------------|
| `_cdestring_time_parse` | Seconds parsing the arguments |
| `_cdestring_time_load` | Seconds selecting rows and loading inputs when the plugin varlist contains strL |
| `_cdestring_time_convert` | Seconds converting strings and determining output types, including reads when all plugin inputs are fixed-width strings |
| `_cdestring_time_store` | Seconds writing the converted values |
| `_cdestring_time_total` | Seconds in the C plugin |
| `_cdestring_openmp_enabled` | 1 if OpenMP is enabled, 0 otherwise |
| `_cdestring_threads_max` | Maximum number of threads available |

## Performance

The README speedups come from the benchmark profile, which runs
`cdestring number, gen(result)` on its 20-variable datasets, where `number`
is a `str16` variable holding numbers with two decimals (see the
[published results](../benchmarks/readme_profile/results.md) and
[how the comparison is run](../performance/README.md#run-from-stata)).
One timed pass after an untimed warm-up of the ctools command, StataNow 19.5 MP
with 4 processors for `destring`, 12 threads for ctools, on an Apple M4 Pro:

| Observations | `destring` | `cdestring` | Speedup |
|-------------:|-----------:|------------:|--------:|
| 1M | 0.475 s | 0.015 s | 31.7× |
| 10M | 4.513 s | 0.140 s | 32.2× |
| 25M | 11.211 s | 0.356 s | 31.5× |
