# cjoinby

Form all pairwise combinations within groups. `cjoinby` has the syntax and
results of Stata's `joinby`.

`cjoinby` is pinned to `joinby.ado` 2.1.0 (December 22, 2022). See
[Attribution](../ATTRIBUTION.md#cjoinby).

## Quick start

```stata
clear
input family parent
1 11
1 12
2 21
end
tempfile parents
save `parents'
clear
input family child
1 101
1 102
2 201
end
cjoinby family using `parents'
list
```

## Overview

`cjoinby` joins each observation of the dataset in memory (the master data)
with each observation of the using file that has the same values of the key
variables. A group with *m* master and *u* using observations gives *m* × *u*
observations. The result replaces the data in memory.

## Syntax

```text
cjoinby [varlist] using filename [, unmatched(none|both|master|using) update replace ///
    _merge(varname) nolabel threads(#) verbose snapshot fast compat(joinby)]
```

Without a varlist, the join is on the variables the two datasets have in
common; `cjoinby` displays their names. Missing key values form groups like any other
value, and each extended missing value (`.a`, `.b`, …) is a value of its own.
Numeric keys compare as doubles, strings by their bytes. Key variables cannot
be `strL`.

## Options

| Option | Description |
|--------|-------------|
| `unmatched(none)` | Leave out observations found in only one dataset (the default) |
| `unmatched(both)` | Keep them from both datasets |
| `unmatched(master)` | Keep them from the data in memory |
| `unmatched(using)` | Keep them from the using file |
| `update` | A missing master value of a variable both datasets have takes the using value |
| `replace` | With `update`: a nonmissing using value also replaces a nonmissing master value |
| `_merge(varname)` | Name of the variable marking each observation's source (default `_merge`) |
| `nolabel` | Do not copy value-label definitions from the using file |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the join; also sets `r(time)` |
| `snapshot` | Restore the master after a failure from a `preserve` snapshot (written to disk above `c(max_preservemem)`) |
| `fast` | Keep no copy of the master; a failure or Break can leave the data partly joined. Before Stata 16 it has no effect: `cjoinby` always uses `preserve` |
| `compat(joinby)` | Run Stata's `joinby`; see [Differences from joinby](#differences-from-joinby). Not allowed with `snapshot` or `fast` |

The words of `unmatched()` may be abbreviated. As in `joinby`, the `_merge`
variable is created only with `unmatched(master)`, `unmatched(using)`,
`unmatched(both)` or `_merge()`.

## Examples

These are templates for your own datasets. Load the master before each join.
[Quick start](#quick-start) creates its own data.

```stata template
* Every child with every parent of the same family
cjoinby family_id using parent.dta

* Keep the observations without a match and mark the source
cjoinby family_id using parent.dta, unmatched(both)
tabulate _merge

* Join on two keys; fill in missing values of the other shared variables
cjoinby firm year using deals.dta, update

* Join on every variable the datasets have in common
cjoinby using deals.dta

* Two keys, four threads, with a timing table
cjoinby firm year using deals.dta, threads(4) verbose
```

## What the result looks like

**Observations.** Each master observation is followed by its pairings, in the
order of the observations in the using file, and the master observations keep
their order. Observations kept from the using file only come after them, in
key order. When the master is sorted, the result is sorted the same way, as
with `joinby`; using-only observations are placed by their values of the sort
variables, after the master observations they tie with. If `update` changes a
sort variable, the result is sorted by its new values. A using-only observation
holds its key values and missing values in the master's other variables.

`joinby` leaves tied observations in an order that depends on
`set sortseed`. `cjoinby`'s order is the same on every run and for every
thread count.

**Variables.** The master's variables come first, then `_merge` if there is
one, then the variables only the using file has, with their formats, labels,
notes and characteristics.

| Variable | In the result |
|----------|---------------|
| Key variables | The wider of the two storage types; a string's display format widens with it |
| Other variables both datasets have | The wider storage type; the master's values, unless `update` |
| … of using-only observations | Missing, unless `update` (this is `joinby`'s behavior) |
| … string in one dataset, numeric in the other | The master's variable and values, whatever the options |
| Variables only the using file has | Added after the master's |

`long` with `float` gives `double`. Key and shared variables gain the using
variable's notes and the characteristics the master's variable lacks; with
`update` they also take its variable label and value label where the master's
variable has none.

**Value labels.** Definitions of the using file are copied unless the master
already defines the name. With `nolabel` only the labels attached to the using
file's key variables are copied, as in `joinby`. `joinby` also defines the
value label `__MERGE` on every non-empty join, with or without a `_merge`
variable, and so does `cjoinby`.

## `_merge` values

| Value | Meaning |
|-------|---------|
| 1 | Observation from the master data only |
| 2 | Observation from the using data only |
| 3 | Pairing of a master and a using observation |

`update` does not add codes 4 and 5 (only `joinby`'s value label mentions
them).

## Stored results

`joinby` stores nothing; `cjoinby` stores the following in `r()`:

| Result | Description |
|--------|-------------|
| `r(N)` | Number of observations in the result |
| `r(N_1)` | Observations from the master data only |
| `r(N_2)` | Observations from the using data only |
| `r(N_3)` | Pairings |
| `r(time)` | Elapsed seconds with `verbose`; missing otherwise |
| `r(using)` | Name of the using file |
| `r(keyvars)` | Key variable names |

## Differences from joinby

Use `compat(joinby)` to give the installed `joinby` the original keys and
options. This reproduces its abbreviation rules, empty-file errors, pairing
order and placement of `e(sample)`. The original supplies its own returned
results and failure behavior. Omit `fast` and `snapshot` on this route.

- The order of observations within ties is fixed (see above).
- Without a varlist, the common variables are found by their exact names;
  `joinby` accepts a master variable name that abbreviates a using variable.
- A using file without observations gives the result of a join without
  matches. `joinby` exits with error 111.
- A key variable that is a frame alias in the master data is not allowed
  (error 106); use `frunalias` first. Alias variables that are not keys follow their link
  variable, as in `joinby`.
- An error or Break leaves the master as it was. `joinby` can leave a
  half-joined dataset (for example after `replace` without `update`).
- `e(sample)` stays with the first pairing of each master observation;
  `joinby` leaves it with one of them.

## strL variables

`strL` variables are supported except as keys. Their values are copied by
Stata after the join, which is slower than the rest of the join.

## Performance

Memory: a copy of the using data and of the master observations whose position
changes, at 8 bytes per numeric variable and width + 1 bytes per string
variable, plus 8 bytes per master observation. With `fast`, the copy of the
master observations is freed right after the join instead of being kept for a
rollback. The default also uses `preserve` during the final step if sorting
can move additional rows or the join replaces or truncates `strL` columns.

The [README benchmark profile](../benchmarks/readme_profile/results.md) joins its 20-variable data with a
small using file; see
[how it is run](../performance/README.md#compare-pairwise-joins). When both files are large, reading
the using file and adding the new observations in Stata take about as long as
the plugin's own work.
