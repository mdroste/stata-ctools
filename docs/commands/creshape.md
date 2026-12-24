# creshape

Convert data from wide to long form and back. `creshape` has the syntax and
results of Stata's `reshape`.

`creshape` is pinned to `reshape.ado` 4.7.1 (October 4, 2023). See
[Attribution](../ATTRIBUTION.md#creshape).

## Overview

```
 long                          wide
+----------------+            +-------------------+
| i  j   stub    |            | i   stub1  stub2  |
|----------------|  creshape  |-------------------|
| 1  1   4.1     | <--------> | 1   4.1    4.5    |
| 1  2   4.5     |            | 2   3.3    3.0    |
| 2  1   3.3     |            +-------------------+
| 2  2   3.0     |
+----------------+
```

`creshape long` turns one observation per `i` into one per `i` and `j`;
`creshape wide` does the reverse. The result is the same as with `reshape`,
except as noted under [Differences from reshape](#differences-from-reshape).
This includes the reshape settings stored with the data, so `reshape` and
`creshape` can be mixed on one dataset: `creshape long ...` followed by
`reshape wide` works, and so does the reverse.

## Syntax

```text
creshape long stubnames, i(varlist) [j(varname [values]) string atwl(chars) ///
    favor(speed|memory) compat(reshape) verbose threads(#)]
creshape wide stubnames, i(varlist) [j(varname [values]) string atwl(chars) ///
    favor(speed|memory) compat(reshape) verbose threads(#)]

* back to long or wide, with the settings stored in the data
creshape long [, compat(reshape) verbose threads(#)]
creshape wide [, compat(reshape) verbose threads(#)]

creshape i varlist                       // advanced syntax, as in reshape
creshape j varname [values] [, string]
creshape xij fvarnames [, atwl(chars)]
creshape xi [varlist]
creshape [query]
creshape clear
creshape error
```

A stub may contain `@` where the value of `j` appears in the names of the wide
form: `inc@r` stands for `inc80r`, `inc81r`, … and for `incr` in long form.

## Options

| Option | Description |
|--------|-------------|
| `i(varlist)` | The variables that identify a logical observation (required) |
| `j(varname [values])` | The variable holding the sub-observation: new in `creshape long`, existing in `creshape wide`. `values` restricts the values used; without `j()` the variable is `_j` |
| `string` | `j` holds strings |
| `atwl(chars)` | Text that replaces `@` in the names of the long form. `reshape` takes it only in `reshape xij`; `creshape` also takes it in the basic syntax |
| `favor(speed\|memory)` | Record the choice in `_dta[ReS_favor]` for Stata's `reshape`. The plugin keeps its fast method |
| `compat(reshape)` | Use Stata's `reshape`, including the saved preference on reversals. `r(cmd)` identifies this route as `reshape` |
| `verbose` | Display a timing breakdown after the reshape table |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |

## Examples

```stata
* Wide to long, and back
webuse reshape1, clear
creshape long inc ue, i(id) j(year)
creshape wide

* Long to wide
webuse reshape6, clear
creshape wide inc ue, i(id) j(year)

* String values of j
webuse reshape4, clear
creshape long inc, i(id) j(sex) string

* j in the middle of the variable names
webuse reshape3, clear
creshape long inc@r ue, i(id) j(year)

* Timings, on four threads
creshape wide, verbose threads(4)
```

## What the result looks like

**Observations.** The result is sorted by `i` (and by `j` in long form) and
marked as sorted. `creshape long` gives every `i` one observation for every
value of `j`, with missing values where a stub has no variable for that value.
`creshape wide` gives one observation per `i`, with missing values where an
`i` has no observation for a value of `j`.

**Variables.** In order: the `i` variables; `j` and then the stubs (long), or
the stubs for each value of `j` in turn (wide); then every other variable, in
the order of the dataset.

| Variable | In the result |
|----------|---------------|
| `j` (long) | The smallest storage type that holds its values, with that type's default format |
| A stub's variable (long) | The widest storage type of its wide variables (`byte` < `int` < `long` < `float` < `double`; the longest `str#`); the format and value label of the last of them in order of `j`; no variable label; all their characteristics (a later variable's wins) and their notes, each once |
| A stub's variables (wide) | The long variable's type, format, value label, notes and characteristics; the label is the value of `j` and the name, such as `80 inc` |
| Other variables | Unchanged |

**Labels across a round trip.** `creshape wide` sets aside the variable label
and value label of `j` and the variable labels of the long variables in
characteristics of the dataset (`_dta[__JVarLab]`, `_dta[__JValLabName]`,
`_dta[__JValLab]`, `_dta[__XijVarLab…]`), and `creshape long` puts them back,
as `reshape` does.

**Settings.** `_dta[ReS_i]`, `_dta[ReS_j]`, `_dta[ReS_jv]`, `_dta[ReS_Xij]`,
`_dta[ReS_str]`, `_dta[ReS_atwl]`, `_dta[Res_Xi]` and the summary
characteristics `_dta[ReS_Xij_n]`, `_dta[ReS_Xij_wide#]`, `_dta[ReS_Xij_long#]`
are those of `reshape`. The subcommands that only declare, show or clear them
(`creshape i`, `j`, `xij`, `xi`, `query`, `clear`) and `creshape error` are
carried out by `reshape` itself.

## What is checked

A request that would lose information exits with `reshape`'s message and
return code, and the observations and variables are not changed:

| Condition | Return code |
|-----------|-------------|
| Wide form: `i` does not identify the observations | 9 |
| Long form: a value of `j` repeats within `i` | 9 |
| Long form: a variable that is not reshaped varies within `i` | 9 |
| `j` has missing values, or a string `j` has leading or trailing blanks | 498 |
| A string `j` holds a value with a space | 111 |
| No variable carries a stub (`creshape long`) | 111 |
| A stub's wide variables mix strings and numbers | 198 |
| A new variable would take an existing name | 110 |
| A value of `j` makes an invalid variable name (a fraction, a negative number) | 198 |
| `j` takes on more values than `c(maxvar)` (`creshape wide`) | 134 |
| The result would have more variables than `c(maxvar)` | 900 |
| `creshape long` would give more than 2,147,483,647 observations | 920 |

`creshape error` then lists the problem observations. As with `reshape`, the
settings of the failed request replace earlier ones.

As with `reshape`, `mi set` data are not allowed (error 119); use `mi reshape`.
Nor are frame alias variables (error 109); use `frunalias` first.

**If something fails.** `creshape` does not respond to Break once its checks
have run. If Stata cannot build the new form (for lack of memory, for
example), the original data are restored, including their sort order,
`c(changed)` and `c(filename)`.

## Differences from reshape

`compat(reshape)` forwards the call before ctools declares stubs or holds
the estimation sample. Use it when scripts rely on native errors, sorting
or stored settings after a failed command. Check large suffixes and gaps
in `j()` before requesting `favor(speed) compat(reshape)`. The installed
speed method can lose information in these cases.

- **`strL` and very wide strings.** A dataset with a `strL` variable, a
  `str2045` variable, or a string variable whose values would take more than
  2 GB is reshaped by `reshape`. So is one with more than 2,147,483,647
  observations.
- **Large values of `j`.** `creshape long` stores `j` in the smallest type
  that holds its values. `reshape` with `favor(speed)` stores values beyond
  2,147,483,620 as missing.
- **Listed values without observations.** With values listed in `j()`,
  `reshape wide` with `favor(speed)` reports "no data" for every value listed
  after one that has no observations, and leaves out their variables.
  `creshape` leaves out only the values that have no observations.
- **Listed values with leading zeros.** Numeric values listed in `j()` name the
  variables as they are typed: `j(t 07 08)` stands for `v07` and `v08`, as in
  `reshape` with `favor(memory)`. `reshape` with `favor(speed)`, the default,
  looks for `v7` and `v8`.
- **Very long lists of variables.** When the wide names of a stub take more
  than 67,784 bytes, the longest a characteristic can be, `creshape` leaves out
  `_dta[ReS_Xij_n]`, `_dta[ReS_Xij_wide#]` and `_dta[ReS_Xij_long#]`. `reshape`
  exits with error 1004 after it has reshaped the data.
- **Failed checks.** When a check fails, `reshape` leaves the data sorted by
  `i`; `creshape` leaves them as they were.
- **Data that are already wide.** `creshape wide` without arguments, on data
  that are already wide, displays "(data are already wide)" and returns 0, as
  `reshape` with `favor(memory)` does; `reshape` with `favor(speed)`, the
  default, exits with error 111. With stubs, `i()` and `j()`, both commands
  exit with error 111.
- **`if`, `in` and weights** are not allowed (error 101), and no settings are
  recorded. `reshape` records them in `_dta[ReS_Xij]` as if they were stubs
  and then exits with error 110 or 101.
- **Unattached value labels** are kept; `reshape` drops them.
- **No observations.** `creshape` returns the empty dataset in the new form;
  `reshape` with `favor(speed)` exits with a Mata error.
- **Old syntax.** The syntax of Stata 10 and earlier (`reshape groups`,
  `vars`, `cons`) is passed to `reshape`, as are datasets whose settings were
  declared in it.

## Stored results

`creshape long` and `creshape wide` store in `r()`:

| Result | Description |
|--------|-------------|
| `r(N)`, `r(k)` | Observations and variables of the result |
| `r(N_before)`, `r(k_before)` | Observations and variables before |
| `r(time_load)` | Seconds copying the data into the plugin |
| `r(time_plan)` | Seconds ordering and checking the data |
| `r(time_levels)`, `r(time_sort)`, `r(time_groups)` | Parts of `r(time_plan)` with `wide`: finding the values of `j`, ordering by `i` and `j`, finding the groups and cells |
| `r(time_schema)` | Seconds describing the result |
| `r(time_store)` | Seconds writing the result |
| `r(threads_max)` | Maximum number of threads |
| `r(cmd)` | `creshape` |

It stores nothing when the data are already in the requested form, or when it
runs `reshape` for `strL` or very wide string variables.

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) reshapes its data in both
directions against `reshape`, `greshape` and `fastreshape`; see
[how it is run](../performance/README.md#run-from-stata). `reshape` is timed with `favor(speed)`,
its default in StataNow 19.5; `favor(memory)` is slower.

`creshape` builds the output without a separate Stata call for each variable.

**Memory.** The default plugin path holds the original data in the plugin
(8 bytes per numeric value, the declared width plus one per string) next to
the reshaped data in Stata. For Stata's file-backed method, specify
`favor(memory) compat(reshape)`. Use `creshape wide, compat(reshape)` or
`creshape long, compat(reshape)` to reuse that preference. The installed
command uses its own memory and temporary-file rules and can take longer
or use more memory on some datasets. Without `compat(reshape)`, a saved
preference alone does not switch methods.
