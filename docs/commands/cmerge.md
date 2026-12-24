# cmerge

Merge Stata datasets.

## Quick start

```stata
sysuse auto, clear
keep make price
tempfile prices
save `prices'
sysuse auto, clear
drop price
cmerge 1:1 make using `prices'
tabulate _merge
```

## Overview

`cmerge` joins datasets by matching key variables. It uses C code for data loading, sorting, and matching, and calls Stata's `merge` in [a few cases](#storage-types-and-strl-variables), such as datasets with `strL` variables.

## Syntax

```text
cmerge merge_type varlist using filename [, options]
```

Where `merge_type` is one of:
- `1:1` - One-to-one merge
- `m:1` - Many-to-one merge
- `1:m` - One-to-many merge
- `m:m` - Pair repeated keys sequentially, repeating the shorter group's last row; this does not form all combinations

As with `merge`, `1:n`, `n:1`, `n:n`, `n:m` and `m:n` are accepted for these types.
Use `cmerge 1:1 _n using filename` to merge by observation number.
The pre-Stata 11 syntax without a match type (`cmerge [varlist] using f1 [f2 ...] [, unique ...]`)
is passed to Stata's `merge`; an invalid match type such as `2:2`
exits with `merge`'s message and error 198. As `merge` does, `cmerge` notes each master variable whose
storage type it widens ("variable x was byte, now int to accommodate using data's values") and, with
`force`, each using variable whose string or numeric values it discards.

Observations are in the order `merge` gives: first the master observations in
key order (the first pairing of each), then, in key order, the using-only
observations and the other `1:m` or `m:m` pairings. A `1:1` result without
using-only observations is sorted by the keys. When `merge` sorts a master with
tied keys, its order within ties depends on `set sortseed`; `cmerge` keeps the
existing order. When `merge` does the work (see
[below](#storage-types-and-strl-variables)), ties follow the sort seed here
too: `preserve_order(1)` restores the master's order, and `set sortseed` makes the
ties repeatable. With `m:m`, the order of ties can change which payloads are paired,
including which last row gets repeated. Prefer unique keys or add a sequence
number within each key. To replicate a prior run, restore the input order
and sort seed and specify `compat(merge)`.

## Options

| Option | Description |
|--------|-------------|
| `keep(results)` | Keep `master`, `using`, `match`, `match_update`, `match_conflict`, or codes 1–5. With `update`, `match` is only code 3; `keep(3 4 5)` keeps every match |
| `assert(results)` | Verify merge results match expected values |
| `generate(varname)` | Name for merge indicator variable (default: `_merge`) |
| `nogenerate` | Do not create merge indicator variable |
| `keepusing(varlist)` | Variables to keep from using dataset |
| `sorted` | Assert that both datasets are marked as sorted by the keys, as after `sort` or `csort`. Data without the mark give error 5, even when they are in order. `cmerge` skips the sort of marked data even without this option |
| `force` | Retain master type for incompatible non-key variables; key types must match |
| `noreport` | Suppress merge result table |
| `verbose` | Display a timing breakdown after the merge table |
| `nolabel` | Do not copy value labels from using data (`nolabels` is accepted, as in `merge`) |
| `nonotes` | Do not copy notes from using data |
| `update` | Fill missing master values from same-named using variables |
| `replace` | Replace conflicting nonmissing values; requires `update` |
| `preserve_order(#)` | Preserve master observation order when set to 1 |
| `compat(merge)` | Pass the modern merge syntax to `merge`. Use only its options. |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `debug` | Show the command that performs the merge (`merge`'s undocumented option) |
| `snapshot` | Restore the master after a failure from a `preserve` snapshot (written to disk above `c(max_preservemem)`) |
| `fast` | Keep no copy of the master; a failure or Break can leave the data partly merged |
| `tempdta` | Merge data with `strL` variables in the plugin, through a temporary `.dta` file, instead of `merge` |

## Examples

These are independent templates for your own datasets. Load the master
before each merge. The named using file must contain the indicated keys
and any variables listed in `keepusing()`. See [Quick start](#quick-start)
for an example that creates its own inputs.

```stata template
* One-to-one merge
cmerge 1:1 id using data2.dta

* Many-to-one merge keeping only matched observations
cmerge m:1 state year using statedata.dta, keep(match)

* Keep only specific variables from using dataset
cmerge 1:1 id using fulldata.dta, keepusing(var1 var2)

* Merge with verbose output and no merge variable
cmerge m:1 id using lookup.dta, nogenerate verbose

* Assert all observations should match
cmerge 1:1 id using data2.dta, assert(match)

* Retain master types when non-key variables have incompatible types
cmerge m:1 code using lookup.dta, force
```

## Merge indicator values

The `_merge` variable (or variable specified by `generate()`) indicates:

| Value | Label | Meaning |
|-------|-------|---------|
| 1 | Master only (1) | Observation from master, no match in using |
| 2 | Using only (2) | Observation from using, no match in master |
| 3 | Matched (3) | Observation matched without an update or conflict |
| 4 | Missing updated (4) | Missing master values updated, without a conflict |
| 5 | Nonmissing conflict (5) | Conflicting nonmissing values found |

## Stored results

`cmerge` stores the following in `r()`:

### Scalars

| Result | Description |
|--------|-------------|
| `r(N)` | Number of observations in the result, after `keep()` |
| `r(N_1)` | Number of observations only in master |
| `r(N_2)` | Number of observations only in using |
| `r(N_3)` | Number of matches; with `update`, only those neither updated nor in conflict |
| `r(N_4)` | With `update`, matches with missing values updated |
| `r(N_5)` | With `update`, matches with conflicting nonmissing values |
| `r(time)` | With `verbose`, elapsed time in seconds (the breakdown's wall clock total); missing otherwise, and when `merge` is used |

`r(N_1)` to `r(N_5)` count the merge results before `keep()` drops any. Without
`update`, `r(N_4)` and `r(N_5)` are absent, or 0 when `merge` does the work.

### Macros

| Result | Description |
|--------|-------------|
| `r(using)` | Name of using file |
| `r(keyvars)` | Key variable names |

## Technical notes

- Key variables must both be numeric or both be string, even with `force`
- The using file must be a Stata `.dta` file (extension can be omitted)
- Variable name conflicts: master values are kept by default
- Missing values in key variables are treated as valid match keys

## Storage types and strL variables

Shared variables are widened to hold the values of both datasets; a `long`
combined with a `float` becomes `double`. With `force`, a non-key variable of
incompatible type keeps the master's type, and the using values are treated as
missing. Key variables must both be numeric or both be string, even with
`force`.

`cmerge` runs `merge` when either dataset has a `strL` variable that the merge
keeps, when either has no observations, or when there are more than 32 key
variables. With `tempdta`, `cmerge` does the `strL`
merges itself, with the same result, through a temporary `.dta` file about the
size of the merged data. This can be much faster than `merge` for large merges
(about 10 million observations) and somewhat slower for smaller ones. The option is
not the default because the file may be written to disk. It has no effect
without strL variables and is not used when the master has frame alias
variables.

For a key that is a frame alias in both datasets, use `compat(merge)`
with the linked frame still available. Stata verifies the link and backing
variable. The compiled path refuses overlapping aliases. A matching pair
of aliases can work for `merge` while `joinby` still rejects the key.

## Failures

If `assert()` fails, the merged result stays in memory, as with `merge`. After
any other failure, or Break, the master data are restored.

By default, `cmerge` keeps an in-memory copy of the master observations until the merge succeeds. If the command fails or is interrupted, it restores the observations and reverses changes to variables and dataset attributes. Merges involving `strL`, and certain merges with empty datasets, keep a separate copy in a Stata frame. If that copy does not fit in memory, the merge fails before changing the dataset. On Stata 15 and earlier, those merges use `preserve`.

Two options change this:

- `snapshot` preserves the whole dataset for every merge (written to disk above `c(max_preservemem)`).
- `fast` keeps no copy at all, like `collapse, fast`. A failure or Break after the merge has started changing the data is reported, but the data are left partly merged. Key errors are still found before any change. It saves memory, and time only where a copy would otherwise be taken (`keep()` or `update` on data already in key order, strL variables, empty data).

## See also

- [ctools Overview](../../README.md)
- [csort](csort.md) - High-performance sorting
