# Recovery after an error or Break

[Developer guide](README.md) · [Style](STYLE.md)

This page explains how a command puts the data, the estimation results and
output files back when it fails or the user presses Break.
[Runtime and shared APIs](RUNTIME.md) covers the plugin side: calls and phases,
data transfer, sorting, threads and memory.
[When a command fails](../COMPATIBILITY.md#when-a-command-fails) tells users
what each command restores.

- [Rules](#rules)
- [The wrapper](#the-wrapper)
- [Choosing a method](#choosing-a-method)
- [The undo record](#the-undo-record)
- [Undo copies in the plugin](#undo-copies-in-the-plugin)
- [Building the result elsewhere](#building-the-result-elsewhere)
- [Commands without a full undo](#commands-without-a-full-undo)
- [Estimation results and e(sample)](#estimation-results-and-esample)
- [Output files](#output-files)
- [Testing](#testing)

## Rules

- **No disk snapshot by default.** `preserve` writes large datasets to disk. A
  command undoes its own changes, or keeps a copy in memory. The option
  `snapshot` asks for `preserve`; `fast` keeps no copy and undoes nothing.
  Together they are r(198).
- **A failing plugin call restores what it changed before it returns.** The
  dispatcher frees a command's retained data after any nonzero return code, so
  a later `rollback` call would find no copy. A call whose data must survive
  its own failure returns 0 and reports the error in a local, as `creshape
  store` (`__creshape_rc`) and `ctsfill write` (`ctsfill_wrc`) do.
- **Roll back before any other ctools call.** A plugin call by another command,
  `_ctools_group` included, frees the undo copy.
- **Restoring must not need memory.** `ctools_rowstage_store()` with a NULL
  `source` writes staged rows back in order without an allocation.
- **Undo in this order.** First the plugin writes the original values back,
  while the original variables still have the positions and storage types it
  copied them with (`set obs` first if observations are missing). Then the
  wrapper drops what was added and puts back storage types, formats, labels and
  characteristics. The sort marker and `c(changed)` come last, because the
  other steps change them.
- **Create a variable unfilled only if a failure drops it.** `st_addvar(..., 1)`
  leaves arbitrary values until the plugin writes every row. Under `fast`,
  nothing drops the variable, so `cmerge` and `crangestat` fill it.
- **Say when the result is final.** `cjoinby` and `crangejoin` set
  `$CTOOLS_<command>_done` once the join is complete. A failure after that
  keeps the result.
- **SPI writes tell Stata nothing.** They change neither `c(changed)` nor the
  sort marker. After writing, call `st_updata(1)`, and clear the marker if the
  order or a sort variable changed (`_ctools_unsort`).

## The wrapper

Commands that undo their changes run the work in a program of its own. Break is
accepted only inside that program, so the undo cannot be interrupted:

```stata
_ctools_mode `0'                        // mode: snapshot, fast or empty
nobreak {
    if "`mode'" == "snapshot" preserve
    else if "`mode'" == "" _ctools_undo record CTOOLS_u_newcmd_
    capture noisily break _newcmd_impl `0'
    local rc = _rc
    if `rc' {
        if "`mode'" == "snapshot" restore
        else if "`mode'" == "" _ctools_undo rollback CTOOLS_u_newcmd_
        exit `rc'
    }
    if "`mode'" == "snapshot" restore, not
    else if "`mode'" == "" _ctools_undo clear CTOOLS_u_newcmd_
}
```

`_ctools_mode` reads the options after the first comma outside parentheses and
quotes, so `if inlist(g, 1, 2)` does not confuse it. `creghdfe`, `crangestat`
and `cwinsor` use it; `cappend`, `cimport`, `cjoinby`, `cmerge` and
`crangejoin` parse `snapshot` and `fast` themselves. `ccollapse, fast` is
`collapse`'s option and unrelated.

The inner program stores what the undo needs before each change, in globals or,
with `c_local`, in the wrapper's locals: the record, the plugin's path (a
plugin's registration is local to the ado program that made it) and the
variables the plugin copied. The wrapper drops these globals on every path.

A Break pressed while the plugin runs stops the command only if the call
returns an error; Stata discards it when the call returns 0. A command that
holds the only copy of the observations keeps `nobreak` on until they are
written back (`csort`, `creshape`, `ctsfill`).

## Choosing a method

| The command | Method | Used by |
| --- | --- | --- |
| Only adds variables | Undo record | `creghdfe`, `crangestat`, `cwinsor` with new variables |
| Adds observations and variables, widens types, adds labels | Undo record plus the types and descriptions it changes | `cappend` |
| Overwrites or moves observations | Undo record plus an undo copy in the plugin | `cmerge`, `cjoinby`, `crangejoin`, `cwinsor` in place |
| Rebuilds the dataset from staged observations | The staged rows are the undo copy | `creshape`, `ctsfill` |
| Replaces the dataset with a smaller result | Build it in a new frame, then swap | `ccollapse`, `cstatsby`, `cgeonear` (long form) |
| Replaces the dataset with a file | Copy the old data to a frame | `cimport` |
| Writes new or replacement variables | Temporary names, then rename | `cencode`, `cdecode`, `cdestring`, `csplit`, `cinterpolate`, `cegen`, `chdfe`, `cppmlhdfe`, `civreghdfe` |
| Works in place of the master for long stretches | `preserve` | `cfuzzyjoin link` and `match`, `cpsmatch` |

Frames need Stata 16. Before that, commands that use one `preserve` instead.

## The undo record

`src/ado/_ctools_undo.ado` undoes additions without a copy of the data. Its
header lists the subcommands. `record` saves `_N`, `c(k)`, the sort marker,
`c(changed)`, the value-label names and the `_dta` characteristics, notes
included. `rollback` drops observations, variables and value labels added since,
and puts the rest back. It relies on additions being at the end of the dataset:
a command that calls `order` must first restore the order of the variables, as
`cappend` does. `varlabels` adds variable labels to the record. When the
observations are back in their order, a stable `sort` only sets the marker.

What a command changes beyond this it records itself:

- `cappend` keeps the storage type, format, labels and characteristics of the
  variables a file names (`_cappend_undo_vars`) and the variable order
  (`_cappend_undo_order`). See [Appending](COMMANDS.md#appending-cappend).
- `cjoinby` keeps the same for the key and shared variables
  (`_cjoinby_undo_record`). They go back after the added observations are gone,
  when every value fits its old type again.
- `crangejoin` and `cwinsor` list the variables they recast in a global.
- `cmerge` has its own record and undo (`_cmerge_record`, `_cmerge_rollback`),
  which also cover the promoted and shared variables.

## Undo copies in the plugin

The phases below are enforced by `ctools_command_begin()`; see
[Commands with several plugin calls](RUNTIME.md#commands-with-several-plugin-calls).

| Command | Calls | Undo copy |
| --- | --- | --- |
| `cmerge` | `describe`, `load_using`, `stream` (and `tail`) or `plan` and `execute`, then `commit` or `rollback` | The master rows, or full columns when strings are too wide to stage |
| `cjoinby` | `using`, `plan`, `write`, then `clear` or `rollback` | The master rows from the first one that moves; all of them with `update` |
| `crangejoin` | `using`, `prepare`, `write`, then `clear` or `rollback` | The full master when the join expands it. Otherwise the plugin writes only new variables. |
| `cwinsor` in place | the main call with `undo`, `apply` (without `by()`), then `commit` or `rollback` | The target values and their observation numbers |
| `creshape` | `plan`, `schema`, `store`; `restore` or `clear` | Every variable of every observation |
| `ctsfill` | `plan`, `write stage=1`, `write`; `write restore=1` or `clear` | Every variable of every observation |

**cmerge.** `describe` writes the description of a format 118 or 119 using file
as a `.dta` without observations. The wrapper looks up names, types and labels
in it, and `load_using` reads the wanted columns of the file itself. Other files
are loaded with `use`.

For `1:1` and `m:1`, `stream` first tries the case of a master in key order: in
one pass it checks the order, finds the using rows and writes the new variables,
which the wrapper has added before. `tail` writes the using-only observations.
Only new variables and observations are written, so dropping them undoes it. If
the master is not in key order, the merge goes on with `plan`.

`plan` reads the master's keys and checks the join, so key, sortedness and
uniqueness errors stop before a master value changes. It leaves out the results
that `keep()` drops. Integer keys of a small range are matched through a table
(`cmerge_rows_direct()`), other keys by sorting both sides. `execute` copies
the master, writes, and restores the copy itself if a write fails. It keeps the
copy after a success, for a Break or a later ado error. It makes no copy when
no original value is overwritten and `keep()` drops nothing, nor with `nocopy`,
which the wrapper passes under `snapshot`, `fast` and `tempdta`. With `tempdta`
the plugin writes the merged data to a file and never overwrites the master's
values. Once `use` has loaded that file, the merge stands. A failed `assert()`
also ends in `commit`: the merged data stay in memory, as after `merge`.

The wrapper gives the new variables their formats, labels, characteristics and
notes, as `merge` does, through Mata (`_cmerge_meta_collect` in the using data,
`_cmerge_meta_apply` in the master). With `tempdta`, and on Stata 15 and
earlier, it appends an empty template file instead. Adding a variable fills it on every observation, so by default
`_cmerge_tpl_addvars` first creates the variables unfilled and
`_cmerge_tpl_meta_apply` then copies the formats, variable labels and
value-label names that `append` skips for existing variables. This path is not
used with `fast`, with `tempdta` or when a new variable is a strL.
`execute` writes every row of each new variable, missing where no using value
applies. `tests/stata/commands/cmerge/new_columns.do` compares the result with
`merge`.

When `merge` itself runs (strL variables without `tempdta`), it can fail after
sorting the master. `cmerge` then keeps a copy of the dataset in a frame.

**cjoinby and crangejoin.** Both read the using data in a frame of their own.
strL values cannot pass through the plugin: the join carries observation
numbers, and the wrapper copies the values afterwards into new variables, so
the master's own strL variables stay intact until the join is complete.
`cjoinby` applies the merge label before dropping any rows. It also guards
the final sort or destructive strL replacement with `preserve` when those
steps could discard data outside the plugin's undo copy. Before Stata 16, the using data replace the master in memory, inside `preserve`.
`_cjoinby_impl` calls `preserve` itself, because `restore, preserve` works only
in the program that preserved. `$CTOOLS_cjoinby_noframes` and
`$CTOOLS_cmerge_noframes` set to 1 run the older path on later versions.

**cwinsor.** `replace` together with new-variable options, and grouped
winsorizing under `compat(winsor2)` with `if` or `in`, overwrite values the undo
copy does not hold. The wrapper switches these to `snapshot`.

**creshape and ctsfill.** From the moment the dataset is emptied, the staged
rows are the only copy. [Reshaping](COMMANDS.md#reshaping) describes the calls
of `creshape`. If `ctsfill` cannot write the rows back, for example because
`set obs` finds no memory, it keeps them and asks the user to free memory and
type `ctsfill, restore` before any other ctools command. The retry checks
the frame, a temporary dataset characteristic, the empty row count and the
ordered variable names and storage types before writing. A rejected retry
keeps the staged observations.

## Building the result elsewhere

**Frame swap.** `ccollapse`, `cstatsby` and `cgeonear` fill a new frame,
rename the caller's frame out of the way, give its name to the result and drop
the old one. The renames run inside `nobreak`. An error before them leaves the
caller's frame untouched.

**Copy and restore.** `cimport` loads into the current frame, so it first copies
the dataset to another one and, after a failure, restores it with `frame copy
..., replace`. It does not swap frames: in StataNow 19.5, after `import excel`,
giving another frame the name of the frame that held the workbook's data makes
a later `import spss` return wrong strings. The copy fails before anything
changes when memory is short. A dataset without observations and variables can
still hold value labels and characteristics; `cimport` protects it with
`preserve`. SAS, SPSS, XPORT, dBase and shapefile imports clear the data before
reading, as Stata's do. Only `snapshot` protects the data there.

**Temporary names.** Outputs are complete under temporary names before any
user variable changes. One `nobreak` step then renames them. When an output
replaces a variable, keep the original under a temporary name until the renames
succeed, and put it back if they fail (`_cppmlhdfe_publish`, `cdestring`).
`cppmlhdfe` posts `e()` and publishes its automatic outputs in one such step,
so results never refer to variables that do not exist. `cencode` also restores
the value labels it changed.

**preserve.** `cfuzzyjoin link` and `match` load the using file in place of the
master, and the plugin keeps the master's columns between its calls. `link`
adds its variables to the restored master, appending an empty dataset of the
using variables to carry their descriptions. `match` replaces the data with the
pairs. The `match_*` and `link_*` calls must follow the order in
`ctools_command_begin()`, and the wrapper sends `clear` after a failure. `group`
is one call that only fills its new variable. `cpsmatch` keeps the data
preserved and the previous estimates held until everything is published.

`cbinscatter` never changes the dataset. It draws and saves bins from
temporary frames.

## Commands without a full undo

- **`csort`** keeps no copy of its own. The plugin holds the original rows while
  it writes and puts them back if a write fails. To set the sort marker cheaply
  on large data, `csort` empties the dataset, sorts zero observations, grows it
  back with `set obs` and lets the plugin write the rows (`hold`, then `put`).
  If `set obs` fails, the observations are lost: `csort` says so, frees the
  held rows and exits. `nosortedby` never takes this route.
- **`csample`** may move a small sample to the top of the dataset. The plugin
  writes the overwritten rows back if this fails, but once observations are
  dropped they are gone.
- **`cbsample`** drops and expands observations as `bsample` does. If the
  plugin's expansion fails, the wrapper drops the new observations and runs
  `expand`.
- **`creplace`** and **`csql ..., replace`** can leave some rows updated after a
  failed write. `creplace` sets `c(changed)` in that case.

## Estimation results and e(sample)

`creghdfe` and `cppmlhdfe` keep the previous `e()` after an error in the varlist
or options, and clear it when they fail after sample preparation has started.
`civreghdfe` clears `e()` after most errors. A failed run must also drop its
scalars and matrices (`_ctools_cleanup`). A program that runs another estimator
internally holds the caller's results with `_estimates hold <name>, restore`,
which also brings them back after a Break.

### Moving e(sample) with the observations

Stata keeps `e(sample)` in a hidden column that the plugin cannot reach. A
plugin that moves observations would leave it on the old rows. Stored samples
(`_est_*`) are ordinary variables and move with the rest.

When `: e(functions)` contains `sample`, the wrapper runs

```stata
_estimates hold `eshold', restore varname(`esvar')
```

This turns the hidden column into the variable `esvar`. `_estimates unhold`
turns it back, and must run on every path. `restore` brings the estimates back
if a Break comes first. Do not add hold's `copy` option: it rewrites the column
twice, and hold with unhold then took 75 ms instead of 13 ms for 10 million
observations of 4 variables (`benchmarks/sorting.do csort_esample`).

| Command | What happens to the column |
| --- | --- |
| `csort` | The plugin reorders it with the other variables. |
| `cmerge` | It is a master variable of the merge. Using-only rows become 0, as after `merge`. |
| `cjoinby` | As `cmerge`. Only the first pairing of a master observation keeps its value, because `joinby` creates the others with `expand`. |
| `crangejoin` | It leaves the data before the plugin runs, with its values in a Mata vector. After a success `e(sample)` is empty, as after `rangejoin`. After a failure the wrapper recreates the variable from the vector and unholds. |
| `creshape` | It stays in the data as a temporary variable, which the plugin stages with the others. After a success `e(sample)` is empty, as after `reshape`. After a failure, or when the data already have the requested form, it is there again and the wrapper unholds. |

Three details matter:

- **List the variables after the hold.** The new variable keeps the hidden
  column's place, which need not be the last. Variables created after the
  estimation stand behind it.
- **Call no `st_nvar()` or `st_addvar()` before the hold.** With `e(sample)`
  set, both can move the hidden column behind variables created later, which
  rewrites every observation. For the same reason `cgenerate` creates its
  variable with `generate ... in 1` instead of `st_addvar()` when `e(sample)` is
  set.
- **The variable needs a free slot.** Near `c(maxvar)`, `csort` leaves the work
  to `sort`.

If `fast` leaves the variable missing after a failure, `cmerge` and `cjoinby`
unhold anyway and `e(sample)` is empty.

Other commands leave the hidden column to Stata. With `e(sample)` set,
`ctsfill` adds its observations at the end and lets `sort` order them,
`cbsample` uses `expand`, and `csample` does not compact.

## Output files

The `cexport` formats and the [`.dta` writer](DTA_WRITER.md) publish files
through `src/formats/ctools_output.h`. `ctools_output_prepare()` reserves a
temporary file beside the target. The writer fills it, and
`ctools_output_commit()` renames it into place. `ctools_output_cleanup()`
removes the temporary file on any other path. A failed export therefore leaves
an existing file as it was.

- `commit` returns 602 if the target exists and `replace` was not given, 603
  if it cannot be moved, and 608 if the target is read-only. Each command maps
  608 to the code of the command it replaces.
- With `replace`, the new file keeps the old one's permissions and, where
  allowed, its group and access list. A symbolic link becomes a regular file and
  its target stays untouched.
- `ctools_output_commit_group()` publishes several files (a shapefile and its
  index, for example). It undoes the first ones if a later one fails, but it is
  not atomic: another process can see part of the group.

## Testing

A validation hook fails a command at a named stage after it has begun to change
something. Set the global `CTOOLS_<command>_fault` to the stage; `clogistic` and
`cprobit` share `CTOOLS_cbinary_fault`. To list a command's stages, search its
ado file for `_fault`. Add a stage for each new point where a failure would
leave a different state behind.

| Test | What it checks |
| --- | --- |
| `_ctools_rb_case` in `tests/stata/lib/rollback_helpers.do` | A failed call in the default, `snapshot` and `fast` modes: values, variables, types, formats, labels, notes, characteristics, sort marker and `c(changed)`, and that no record, plugin handle or frame remains. Under `fast` the data must differ, which proves the fault came after the first change. |
| `_ctools_rb_state` in the same file | One description of the dataset, for commands without these options |
| `tests/stata/commands/<command>/rollback.do` or `parity.do` | The stages of one command |
| `tests/stata/shared/late_fault_rollback.do` | Late failures, including those after the result is final |
| `_ctools_esample_case` in `tests/stata/lib/esample_helpers.do` | `e(sample)`, predictions, stored samples and `c(changed)` against the original command |
| `tests/stata/shared/esample_carried.do`, `tests/stata/commands/csort/esample.do` | The same with variables created after the estimation, and after failures |
| `test_contracts_native` | Which calls keep and which free retained data |
| `test_csort_recovery_native`, `test_csort_stream_recovery_native` | `csort` writes the original rows back |
| `test_command_failure_paths_native` | `csample`'s compaction and other failure paths under fault injection |
| `test_atomic_output_native`, `test_xlsx_integrity_output_rollback_native` | Published files, single and grouped |

## See also

- [Runtime and shared APIs](RUNTIME.md)
- [Shared ado helpers](ADDING_COMMANDS.md#shared-ado-helpers-and-error-handling)
- [Write a Stata test](../../tests/README.md#write-a-stata-test)
