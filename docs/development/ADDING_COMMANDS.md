# Adding and maintaining commands

[Developer guide](README.md) · [Style](STYLE.md)

- [Adding a new command](#adding-a-new-command)
- [Shared C headers](#shared-c-headers)
- [Shared ado helpers and error handling](#shared-ado-helpers-and-error-handling)
- [Running the original command](#running-the-original-command)
- [Maintaining shared code](#maintaining-shared-code)

## Adding a new command

### 1. Create the source files

```
src/newcmd/
  newcmd_impl.c
  newcmd_impl.h
```

The folder has the command's public name; the package checks look for it.

### 2. Write the entry point

This example reads three numeric variables and writes them back.

```c
// newcmd_impl.h
#ifndef NEWCMD_IMPL_H
#define NEWCMD_IMPL_H
#include "stplugin.h"
ST_retcode newcmd_main(const char *args);
#endif

// newcmd_impl.c
#include "newcmd_impl.h"
#include "ctools_types.h"
#include "ctools_config.h"
#include "ctools_runtime.h"
#include "ctools_parse.h"
#include "ctools_spi.h"

ST_retcode newcmd_main(const char *args)
{
    const double t_start = ctools_timer_seconds();
    int verbose = ctools_parse_bool_option(args, "verbose");

    // Parse arguments
    const char *cursor = args;
    int var_indices[10];
    size_t nvars = 3;
    if (ctools_parse_int_array(var_indices, nvars, &cursor) != 0) {
        ctools_error("newcmd", "Failed to parse variable indices");
        return 198;
    }

    // Load data with if/in filtering
    ctools_filtered_data fd;
    ctools_filtered_data_init(&fd);

    stata_retcode rc = ctools_data_load(&fd, var_indices, nvars, 0, 0,
                                         CTOOLS_LOAD_CHECK_IF);
    if (rc != STATA_OK) {
        ctools_error("newcmd", "Failed to load data");
        ctools_filtered_data_free(&fd);
        return ctools_stata_rc(rc);
    }

    // This example accepts numeric columns only.
    for (size_t k = 0; k < nvars; ++k) {
        if (fd.data.vars[k].type != STATA_TYPE_DOUBLE) {
            ctools_filtered_data_free(&fd);
            return 109;
        }
    }

    // Process... (fd.data.vars[k].data.dbl[i])

    // Store results
    // Map selected rows back to their original Stata observations.
    // This example handles numeric columns; use ctools_store_filtered_str for strings.
    for (size_t k = 0; k < nvars && rc == STATA_OK; ++k) {
        rc = ctools_store_filtered(fd.data.vars[k].data.dbl, fd.data.nobs,
                                   var_indices[k], fd.obs_map);
    }
    ctools_filtered_data_free(&fd);

    // The ado shows the times (_ctools_timing)
    if (verbose && rc == STATA_OK) {
        ST_retcode save_rc = ctools_scal_save("_newcmd_time_total",
                                              ctools_timer_seconds() - t_start);
        if (save_rc)
            return save_rc;
    }

    return ctools_stata_rc(rc);
}
```

### 3. Connect the command to the plugin

Include the implementation header in `src/ctools_plugin.c` and add a
`CTOOLS_COMMAND` entry to `src/ctools_commands.def`. If the command keeps data
between calls, give it a unique owner value in `ctools_runtime.h` and a cleanup
function that is safe to call more than once. In `ctools_command_begin()`,
define which steps may follow each other. Test invalid sequences and switching
to another command while data are retained. A command that keeps nothing uses
the owner `CTOOLS_CMD_OTHER` and `NULL` for the cleanup function.

### 4. Build the new sources

The Makefile uses `scripts/build.mk` to find ctools' C files recursively.
Compiled objects go in `build/obj`, separated by platform, compiler and flags.
The compiler records header and `.inc` dependencies so edits rebuild the affected
objects. Adding or removing a source file relinks the plugin. When nothing has
changed, the build checks the existing plugin's checksum.

A failed compile or link leaves the previous plugin in place.
`scripts/build_plugin.py` applies library-specific flags and include paths only
to the relevant bundled sources. See [build requirements](PLATFORMS.md) before
changing platform flags.

### 5. Add Stata files

Create `build/newcmd.ado` and `build/newcmd.sthlp`. In `build/ctools.pkg`, add
an `f` line for each of them and for any prediction program, and a description
line (`d   newcmd   - ...`). Helpers that several commands share live in
`src/ado/` and are not listed: `scripts/sync_release.py` copies the ones the ado
file calls into it (see
[Shared ado helpers](#shared-ado-helpers-and-error-handling)).

A minimal wrapper for the plugin command above:

```stata
program define newcmd
    version 14.1
    syntax varlist(numeric min=3 max=3) [if] [in] [, THReads(integer 0) Verbose]
    * Before any helper: the condition may name r() or e() results
    marksample touse, novarlist
    quietly _ctools_clock start
    if _N > 2147483647 exit 920
    if !inrange(`threads', 0, 256) {
        di as error "threads() must be between 0 and 256"
        exit 198
    }
    _ctools_load
    capture program ctools_plugin, plugin using("`__ctools_plugin'")
    if _rc != 0 & _rc != 110 exit 601
    * threads() comes first: the dispatcher removes it from the arguments
    local threadopt
    if `threads' local threadopt threads(`threads')
    * With string variables, call _ctools_strw `varlist' here
    quietly _ctools_clock call
    capture noisily plugin call ctools_plugin `varlist' if `touse', ///
        "newcmd `threadopt' 1 2 3 `verbose'"
    local rc = _rc
    if !`rc' & "`verbose'" != "" {
        quietly _ctools_clock done
        local ctime = scalar(_newcmd_time_total)
        _ctools_timing newcmd, c("Total" `ctime') ///
            stata("Setup" `=`call' - `start'' "Plugin call overhead" `=`done' - `call' - `ctime'') ///
            wall(`=`done' - `start'')
    }
    _ctools_cleanup newcmd
    exit `rc'
end
```

Return code 110 means that the plugin is registered already. A command that
changes existing data also needs an undo: see [Recovery](RECOVERY.md).

The package checks require that the ado file

- uses only Stata and Mata functions available in Stata 14.1;
- loads the plugin through `_ctools_load`;
- tests `_N > 2147483647`, the most observations the plugin interface can
  address, and either stops with error 920 or runs Stata's command.

The help file needs `syntax`, `description` and `examples` markers, each with a
`viewerjumpto` entry.

### 6. Add tests, documentation and credits

1. **Stata tests:** at least one `.do` file under `tests/stata/commands/newcmd/`,
   named for what it checks (`parity.do`, `options.do`, `errors.do`,
   `rollback.do`). See [Write a Stata test](../../tests/README.md#write-a-stata-test).
   C tests go in `tests/c/<area>/`, run by a `test_*` function in that folder's
   `test_<area>.py`.
2. **Options:** a case in `tests/options.py`, or an entry in
   `tests/option_evidence.json`, for every option in the public `syntax` line.
   The inventory reads the programs `newcmd`, `_newcmd_impl` and `newcmd_excel`
   of `build/newcmd.ado`; if another program parses the options, add it to
   `inventory()` in `tests/options.py`. Then run
   `python3 -m tests.repo.checks options --write` to update
   [the option coverage table](../OPTION_COVERAGE.md).
3. **Guide:** `docs/commands/newcmd.md`, linked from [the index](../README.md),
   and a row in [Compatibility](../COMPATIBILITY.md).
4. **Credits:** an entry in `config/attribution.json` with the original command
   and its version, under `new_commands` if ctools replaces no command. Then run
   `python3 scripts/sync_attribution.py`.

### 7. Update the generated files and check

```sh
python3 scripts/sync_release.py        # versions, inlined helpers, licenses
python3 scripts/sync_architecture.py   # docs/development/COMMAND_INVENTORY.md
python3 scripts/sync_attribution.py    # credits
pytest tests/repo
pytest tests/stata/commands/newcmd
```

Run the three scripts again with `--check` before committing. The release
version is set only in `config/release.json`.

## Shared C headers

| Header | Contents |
|--------|----------|
| `stplugin.h` | Stata's plugin interface |
| `ctools_types.h` | Data structures, loading, storing, sorting |
| `ctools_config.h` | Constants, OpenMP settings, thread count; includes the checked and aligned allocators of `ctools_alloc.h` |
| `ctools_runtime.h` | Messages, return codes, clocks, command lifecycle |
| `ctools_spi.h` | Checked writes of scalars and matrices |
| `ctools_parse.h` | Arguments of a plugin call |
| `ctools_threads.h`, `ctools_arena.h`, `ctools_hash.h` | Thread pool, arena allocators, hash tables |
| `ctools_ols.h`, `ctools_matrix.h`, `ctools_hdfe_utils.h` | Regression functions: see [Regression internals](REGRESSION.md#shared-numerical-functions) |

[Runtime and shared APIs](RUNTIME.md) explains how to use them.

## Shared ado helpers and error handling

The helpers that several ado files share (`_ctools_load`, `_ctools_group`,
`_ctools_hdfe_vce`, ...) live in `src/ado/`, not in the package: Stata's
`net install` stops with r(640) "package file too long" above 100 files.
`scripts/sync_release.py` (through `scripts/ado_helpers.py`) appends to each ado
file in `build/` the helpers it calls, directly or through another helper,
between `ctools-helpers:begin` and `ctools-helpers:end` markers. There they are
the file's own subprograms, which Stata finds before any other program of the
same name, including a copy an older ctools left in PLUS. Edit the helper in
`src/ado/` and run `scripts/sync_release.py`. In CI, `sync_release.py --check`
rejects a stale copy and `scripts/package_contract.py` rejects a package of
more than 100 files. A helper that only one ado file calls is written in that file.

Mata functions share a namespace across ado files, so a helper that several
wrappers carry drops its Mata functions before defining them. Tests that call a
helper directly find it in `src/ado`, which `tests/stata/lib/validate_setup.do`
puts on the adopath.

Keep the HDFE programs named in `e(predict)`, `e(estat_cmd)` and `e(footnote)`
in individual ado files. Stata saves their names with the estimates and can
call them in a new session before the estimator has run. A local subprogram
is visible only inside its own ado file.

### Plugin lines in the package file

In `build/ctools.pkg`, `f` lines list the files every user gets. The plugins have
`g` lines instead, which name a platform, so a user downloads one plugin and only
that one counts toward the 100 files. Each plugin needs a line for every name
Stata gives its platform (`NET_PLATFORMS` in `scripts/package_contract.py`):
GUI and console Stata for Mac have separate names, Windows is `WIN64A` in Stata 14
and `WIN64` later, and Linux is `LINUX64` or, before Stata 17 on systems with
libpng 1.6, `LINUX64P`. Without a matching line, `net install` leaves the plugin
out and reports no error.

### Loading the plugin

`_ctools_load` finds the platform's plugin, or `ctools.plugin` if that file is
missing, and checks its identity. If the plugin fails to load, it prints the
plugin name, `c(os)`, `c(machine_type)` and the path `findfile` found, then stops
with Stata's return code and message. Each wrapper registers the plugin itself,
because Stata keeps a registration local to the calling ado file.

The plugin's `version` call returns its protocol, an integer that
`scripts/sync_release.py` stamps from `config/release.json` into
`src/ctools_version.h` and `src/ado/_ctools_load.ado`, and so into every ado
file's copy of the loader. When the plugin reports another protocol, or none, the
loader stops with r(9) before the caller changes data or files, and asks the user
to reinstall ctools and restart Stata. Raise the protocol whenever an
ado-to-plugin argument or result format changes.

The loader is not rclass and leaves the caller's `r()` in place. It sets these
locals in the caller:

- `__ctools_plugin`, the file to register, and `__ctools_plugin_version`,
  `__ctools_plugin_revision` and `__ctools_plugin_protocol`;
- `__ctools_plugin_hdfe_screen`, `__ctools_plugin_hdfe_markout` and
  `__ctools_plugin_hdfe_fvlevels`, 1 when the plugin can screen missing values
  and list factor levels (see
  [Missing values](REGRESSION.md#missing-values)).

`tests/stata/commands/ctools/loader.do` covers mismatched, missing and damaged
plugins.

### Order in a wrapper

1. Parse with `syntax`.
2. Turn `if` into a marker before calling any helper that can replace the `r()`
   or `e()` results the condition names. Pass that marker to the plugin.
3. Check output names, options and the observation limit before changing data.
4. Load and register the plugin, and call it.
5. On an error, free what the plugin keeps, undo changes
   ([Recovery](RECOVERY.md)) and drop the scalars.

Keep a statistic between plugin calls in a `tempname` scalar, not under a global
name. Store timing totals in local macros: Stata's numbered timers belong to the
user.

### Helpers

The header of each file in `src/ado/` gives its syntax. `scripts/ado_helpers.py`
inlines the ones a file calls.

| Helper | Purpose |
|--------|---------|
| **Plugin and messages** | |
| `_ctools_load` | Finds and checks the plugin (above) |
| `_ctools_mark` | Creates the marker variable of an `if` condition, like `mark`, in C from 100,000 observations. |
| `_ctools_strw` | Tells the plugin the width of each string variable, so that it reads strings into flat buffers. Call it before a plugin call that reads strings. |
| `_ctools_clock`, `_ctools_lap` | Seconds from a clock that cannot jump backward, and the time since the last lap. Both keep `r()`. |
| `_ctools_timing` | The `verbose` breakdown in the layout all commands use, from pairs of label and seconds |
| `_ctools_cleanup` | Drops every scalar and matrix named `__<command>_*` or `_<command>_*`. Call it on entry, after a plugin error and on exit. |
| `_ctools_reference` | Runs the original command ([below](#running-the-original-command)) |
| **Variables and samples** | |
| `_ctools_newvars` | Checks all proposed output names before any variable is created |
| `_ctools_home` | Reads a leading `~` in a file name as the home directory, as Stata's file commands do. Call it before the plugin opens the file. |
| `_ctools_use` | Loads the keys and the `keepusing()` variables of a `.dta` file, each named once. Do not give `use varlist using` a list that can repeat names: a list longer than the file's variables damages Stata's memory. |
| `_ctools_group` | Group identifiers in place of `egen group()`: numbers a varlist's distinct values in sort order (missing keys stay missing). `label` also builds the value label; `count` only counts. Do not call `egen` from ctools ado files. |
| `_ctools_strlkey` | Integer stand-ins for `strL` keys that hold binary values or more than 2,045 bytes, which the plugin cannot read |
| `_ctools_data_if` | Replaces `c(k)`, `c(width)`, `c(changed)` and `c(memory)` in an `if` with their values before temporary variables change them |
| `_ctools_weight` | Evaluates a weight expression into a temporary variable and checks it. With `marked`, when the caller's `marksample` has already checked the weight, a single variable is used as it is and nothing is created. |
| `_ctools_mode` | Reads `snapshot` or `fast` from a command line before the command's own `syntax` |
| `_ctools_undo` | Records and restores what a command adds to the dataset ([Recovery](RECOVERY.md)) |
| **Factor variables and results** | |
| `_ctools_fvnative` | Levels of `i.v`, `ib#.v` and `ibn.v` from one plugin pass, in place of `fvexpand` and `fvrevar`. Interactions, time-series operators and other forms leave the caller on Stata's path. |
| `_ctools_fvcross` | Names and columns of interactions for `creghdfe` and `civreghdfe`. `fvexpand` runs in a frame of a few rows that hold every combination of values, and the plugin fills the products. Forms it does not take, and errors, leave the caller on Stata's path. |
| `_ctools_fvfreq` | Replaces each `ib(freq).f` of a varlist by `ib#.f` with the level of the largest sum of weights, as `regress`, `areg` and `qreg` choose it (`fvexpand` and `fvrevar` take no weights). |
| `_ctools_fvsplit` | Splits an `fvexpand` list into the terms for the plugin and the base or omitted placeholders. A term is a placeholder only when every `#`-component carries `b.` or `o.` (`1b.a#2.b` and `0b.foreign#c.weight` are estimated). |
| `_ctools_ebv` | Builds `e(b)` and `e(V)` from the plugin's compact results: zeros for placeholders and dropped columns, `o.` names for dropped columns, optional `_cons`. It reads the constant from its scalar, never through a local. |
| `_ctools_fvpost` | `ereturn post ..., buildfvinfo` for `cqreg`, `cppmlhdfe`, `creghdfe`, `clogistic` and `cprobit` without a pass over the whole sample. It posts on rows the plugin picks (`ctools_fv_hrows()`), keeps the result only when it must equal the whole sample's, and otherwise uses the whole sample. |
| **Estimators** | |
| `_ctools_binary` | All of `clogistic` and `cprobit` ([Binary outcomes](REGRESSION.md#binary-outcomes-clogistic-and-cprobit)) |
| `_ctools_absorb_check` | Stops with r(111) for a misspelled `absorb()` variable before the previous results are released |
| `_ctools_hdfe_screen` | `plan` decides whether the plugin can mark incomplete rows before factors are expanded; `mark` does it |
| `_ctools_hdfe_absorb` | Parses `absorb()` for `creghdfe` and `civreghdfe` as `reghdfe` does, marks out the sample and returns each effect's name, variables and whether `_ctools_group` must number it. `slopes` also accepts heterogeneous slopes, `##` and `newvar=` targets. `cppmlhdfe` has its own parser. |
| `_ctools_vce` | Classifies a `vce()` string. Each command decides which kinds it accepts. |
| `_ctools_hdfe_vce` | `vce()` of the three HDFE estimators: the kind and, for clusters, each dimension's name, variables and grouping flag, with the sample marked out. Call it before factor variables are expanded. |
| `_ctools_conley_vce`, `_ctools_conley_post` | Parse `vce(conley)` and post its results |
| `_ctools_hdfe_dof` | `dofadjustments()` with `reghdfe`'s abbreviations |
| `_ctools_hdfe_post` | The `e()` results of absorbed effects, degrees of freedom and clusters that `creghdfe` and `cppmlhdfe` share. `civreghdfe` follows `ivreghdfe`'s conventions and posts its own. |
| `_ctools_dof_table` | `reghdfe`'s table of absorbed degrees of freedom |
| `_ctools_hdfe_boot`, `_ctools_wild_table` | The bootstraps and the wild bootstrap table ([Bootstrap](REGRESSION.md#bootstrap-for-the-hdfe-estimators)) |

## Running the original command

A ctools command hands some requests to the command it replaces:

- the user asks for it with `compat(<original>)`;
- the plugin does not compute the request;
- the data exceed the 2,147,483,647 observations of the plugin interface;
- in `cgenerate` and `cappend`, the data are too small for the plugin to pay.

[Execution paths](../OPTION_COVERAGE.md#execution-paths) lists the tested cases.
These requests run at the original's speed. A new route must follow these rules:

- **Decide first.** Choose the original before changing data, creating variables
  or calling a helper that replaces the `r()` or `e()` results a qualifier may
  read.
- **Recognize the exact case.** Do not retry every failure with the original: a
  plain r(198) can mean bad syntax or bad data. `cimport delimited` runs
  `import delimited` only when the plugin's scan reports an encoding it knows but
  cannot convert (`__cimport_native_encoding`).
- **Pass the request on unchanged.** Run it under the caller's version
  (``version `=_caller()': ...``) with the arguments as typed, less ctools' own
  options. An option that changes results must reach the original or be refused,
  never dropped. Under `by`, pass the by-group as a marker or condition, because
  it exists only inside the wrapper.
- **Let the results through:** return code, messages, `r()` (`return add` in an
  rclass wrapper) and `e()`. Estimates keep the original's `e(cmd)`, so its
  `predict` and `estat` work. Add a result that sends a replay to the same
  command: `e(ctools_cmd)` in the HDFE estimators, the hidden `e(cregress_route)`
  in `cregress`.
- **Tell the user.** `cregress`, `clogistic`, `cprobit` and `cstatsby` print a
  note such as `(cregress: estimated by Stata's regress)`; most other commands do
  not. List the requests that run the original in the command guide.
- **Expect the original to be missing.** A community command that is not installed
  gives r(199), with the data unchanged.

`_ctools_reference <command> <arguments>` does this for the HDFE estimators. It
removes `threads()`, `snapshot`, `fast` and `compat()`, turns a bare `verbose`
into the `verbose(1)` that `reghdfe` expects, runs the command under the caller's
version and explains r(199). The caller adds `e(ctools_cmd)`.

Test a route against the original's results, and test that ordinary calls still
use the plugin. Examples: `tests/stata/commands/creghdfe/options_reghdfe.do`,
`tests/stata/commands/civreghdfe/stock_watson.do`,
`tests/stata/commands/cimport/encodings.do` and
`tests/stata/shared/hdfe/extended_designs.do`.

## Maintaining shared code

C column indices, group positions and permutations start at zero. SPI variable
indices and observation numbers start at one. Numeric indices refer to positions
in the plugin varlist. Use shared data-transfer functions or `SD_SAFEMODE` for
direct SPI calls: `SD_FASTMODE` writes can use different indices and overwrite
other inputs.

Keep these behaviors when changing the shared code:

- `ctools_group_ranges` uses exact numeric equality, distinguishes extended
  missing values and treats a NULL string as empty.
- `ctools_rng` keeps the seeded sequence and the order of draws.
- OpenMP can grant fewer threads than requested, and the count can differ from the
  pthread and CPU counts. A parallel loop must cover every row with any number of
  threads. Sorting runs with one worker when OpenMP is disabled.
  `tests/stata/commands/ctools/threads.do` and `tests/c/sort/test_sort.py` check
  this; `CTOOLS_TEST_OPENMP_PREFIX` names the OpenMP installation for the runs that
  limit the team.
- `_ctools_load`, `_ctools_newvars` and `_ctools_weight` work in their callers'
  scope: check every caller's variables and sample after a change.

For numerical code, see [Regression internals](REGRESSION.md). See
[C tests](../../tests/README.md) for shared helpers and for tests that include
source files directly to simulate allocation failures,
[generated import tables](../../tools/generation/README.md) for generated files,
and [code style](STYLE.md) for formatting.
