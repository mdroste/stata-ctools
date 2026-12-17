# Runtime and shared APIs

[Developer guide](README.md) · [Style](STYLE.md)

- [Architecture Overview](#architecture-overview)
- [Core Data Structures](#core-data-structures)
- [Data I/O](#data-io)
- [Sorting Algorithms](#sorting-algorithms)
- [Thread Pool](#thread-pool)
- [Choosing OpenMP or the Thread Pool](#choosing-openmp-or-the-thread-pool)
- [Timing and Profiling](#timing-and-profiling)
- [Argument Parsing](#argument-parsing)
- [Error Handling](#error-handling)
- [Memory Management](#memory-management)
- [Arena Allocators](#arena-allocators)
- [Hash Tables](#hash-tables)

## Architecture Overview

### Running a command

Most commands load data into C memory, compute results and write them back to
Stata.

```
Stata -> C Plugin -> Stata
  1. Load data from Stata into C memory
  2. Process (sort, merge, regress, etc.)
  3. Store results back to Stata
```

For each command, `ctools_plugin.c`:

1. Finds the command in `ctools_commands.def` and reads `threads()`.
2. Calls `ctools_command_begin()` to check that the requested step is allowed and free data retained by the previous command if necessary.
3. Runs the command's function and stops the worker threads.
4. Calls `ctools_command_finish(rc)`. An error or the last step frees the retained data; commands with more steps to run can keep their data for the next call.

Version and timing queries leave an active import or merge unchanged. Cleanup
functions can be called repeatedly without causing errors. The `cio` module
keeps its dataset between calls and passes a pointer to the functions that read
it. Each regression command keeps its own fixed-effects estimation state; the
shared solver receives that state as an argument.

### Finishing a fit while Stata posts e(sample)

Stata's `ereturn post, esample()` reads every observation in turn: about 6.5 ms
per million observations. `ctools_async.h` lets an estimation command finish its
computation meanwhile. `creghdfe` uses it (subcommands `fitstart` and
`fitfinish`); `cregress`, `clogistic` and `cprobit` have their own split of
the same kind (a load step on Stata's thread, then the computation on a
thread of its own).

- `ctools_async_run()`, in the first plugin call, runs the fit on a thread of
  its own. Until the fit calls `ctools_async_detach()`, Stata's thread answers
  the fit's calls to Stata (scalars, macros, output, variable information) and
  the fit's reads and writes of the data run as they do from OpenMP workers.
- The fit detaches once its sample is final and the marker written. The plugin
  call then returns, and the ado posts `e(sample)` with placeholder `e(b)` and
  `e(V)` of the final size.
- From then on the fit must not touch the data. Its output, scalars, matrices
  and macros are kept, and `ctools_async_finish()`, in the second call, writes
  them in the order they were made. Any other call to Stata waits for the second
  call (`ctools_async_stalls()` counts them; a stall forgoes the overlap). The
  ado then reposts `e(b)` and `e(V)`.
- Any plugin call other than the second drops the fit first, through the
  command's cleanup (`ctools_async_drop()` asks it to stop with
  `ctools_cancel_request()` and waits). An error after the detach leaves no
  results, as an error after the sample is marked always does.
- The fit's thread keeps the plugin call's thread count
  (`ctools_set_thread_max_threads()`), queues its releases for the second call
  (`ctools_release.h`), and the global pool outlives the first call while the
  fit runs.

`test_async_job_native` (`tests/c/host/async_job.c`) checks the routing, the
order of the kept writes, a stall, and a drop.

### Memory Model

- **Column-major storage**: Each variable is a contiguous array
- **Numeric variables**: `double[]` (8 bytes per observation)
- **String variables**: `char*[]` pointing into owned flat buffers or arenas, with individually allocated fallback strings
- **Aligned allocations**: 64-byte cache line alignment for SIMD/prefetch efficiency

### Key Files

| File | Purpose |
|------|---------|
| `src/ctools_plugin.c` | Main dispatcher - routes commands to implementations |
| `src/ctools_types.h` | Includes the data, transfer, sorting and conversion headers |
| `src/ctools_data.h`, `ctools_data_io.h`, `ctools_sort.h`, `ctools_convert.h` | Data storage, Stata Plugin Interface (SPI) transfers, sorting and conversions |
| `src/ctools_alloc.h`, `ctools_platform.h/c` | Memory allocation and CPU cache/prefetch settings |
| `src/ctools_data_plan.c`, `ctools_data_io.c`, `ctools_data_store.c`, `ctools_transport.c` | Select observations, read and write values, and check data transfers |
| `src/ctools_rowstage.h/c` | Temporary row storage for commands that move whole observations (`csort`, `cmerge`) |
| `src/hdfe/` | Shared fixed-effects projection, group numbering and estimation-sample functions |
| `src/formats/` | ZIP/XML, Excel cell addresses and replacing files only after writing succeeds |
| `src/formats/ctools_dta_schema.h/c` | A dataset's description without its observations: read, edit and write a 0-observation `.dta` (`creshape`) |
| `src/ctools_text.h/c` | CSV/Excel text transfers with length and format checks |
| `src/ctools_rng.h`, `ctools_group.h/c`, `sort/sort_block.h` | Random sampling, groups of rows and stable block radix sorting |
| `src/ctools_config.h` | Aligned alloc, prefetch, thread management, constants |
| `src/ctools_runtime.h/c` | Error reporting, timing and freeing command data |
| `src/ctools_parse.h/c` | Argument parsing utilities |
| `src/ctools_threads.h/c` | Persistent thread pool |
| `src/ctools_release.h/c` | Returns a command's working memory on a helper thread after the plugin call |
| `src/ctools_async.h/c` | Finishes an estimation on its own thread while Stata posts `e(sample)` |
| `src/ctools_arena.h/c` | Arena allocators (growing + string) |
| `src/ctools_hash.h/c` | Hash tables and label utilities |
| `src/ctools_ols.h/c` | Cholesky, precision arithmetic, dot products, collinearity |
| `src/ctools_matrix.h/c` | Matrix multiplication and sandwich VCE |
| `src/ctools_hdfe_utils.h/c` | Singleton detection, FE remapping, union-find, DOF |
| `src/ctools_spi.h` | Stata Plugin Interface convenience wrappers |
| `src/ctools_simd.h` | SIMD intrinsic utilities |
| `src/ctools_select.h` | Selection algorithms (nth element) |
| `src/ctools_order.h/c` | Stable lexicographic row-index ordering with distinct extended missing keys |
| `src/ctools_sort_pairs.h` | Pair sorting utilities |
| `src/ctools_unroll.h` | Loop unrolling macros |
| `src/ctools_eisel_lemire.h` | Fast float parsing (Eisel-Lemire algorithm) |
| `src/stplugin.c/h` | Stata Plugin Interface (DO NOT MODIFY) |

### Command definitions

[`src/ctools_commands.def`](../../src/ctools_commands.def) lists commands, the
C functions that implement them, and the functions that free their retained data.
Run `python3 scripts/sync_architecture.py --check` to check the generated
[command list](COMMAND_INVENTORY.md). The list also includes internal calls and
alternative names used by the ado code.

---

## Core Data Structures

Include: `#include "ctools_types.h"`

### perm_idx_t

This type stores observation indices. Using `uint32_t` instead of `size_t`
halves their memory use on 64-bit systems. Stata's SPI limits observations to
fewer than 2^31.

```c
typedef uint32_t perm_idx_t;
#define PERM_IDX_MAX UINT32_MAX
```

### stata_variable

Represents a single Stata variable in C memory:

```c
typedef struct {
    stata_vartype type;      // STATA_TYPE_DOUBLE or STATA_TYPE_STRING
    size_t nobs;             // Number of observations
    union {
        double *dbl;         // Numeric: contiguous double[nobs]
        char **str;          // String: char*[nobs], column-owned storage
    } data;
    size_t str_maxlen;       // Max string length (string vars only)
    void *_arena;            // Internal: string arena for bulk free
} stata_variable;
```

### stata_data

Complete dataset in C memory:

```c
typedef struct {
    size_t nobs;             // Number of observations
    size_t nvars;            // Number of variables (columns)
    stata_variable *vars;    // Array of all variables [nvars]
    perm_idx_t *sort_order;  // Identity/order [nobs], or NULL with NO_SORT_ORDER
} stata_data;
```

### ctools_filtered_data

A dataset containing only observations selected by `if` and `in`:

```c
typedef struct {
    stata_data data;         // Standard data (N = N_filtered)
    perm_idx_t *obs_map;     // obs_map[i] = 1-based Stata obs for filtered index i
    size_t n_range;          // Original range size (before filtering)
    int was_filtered;        // 1 if any filtering occurred, 0 if identity
} ctools_filtered_data;
```

### Return Codes

```c
typedef enum {
    STATA_OK = 0,               // Success
    STATA_ERR_MEMORY = 1,       // Memory allocation failed
    STATA_ERR_INVALID_INPUT = 2,// NULL pointer or invalid parameter
    STATA_ERR_STATA_READ = 3,   // Stata plugin read error
    STATA_ERR_STATA_WRITE = 4,  // Stata plugin write error
    STATA_ERR_UNSUPPORTED_TYPE = 5,
    STATA_ERR_CANCELLED = 6,
    STATA_ERR_SINGULAR = 7,
    STATA_ERR_NONCONVERGENCE = 8
} stata_retcode;
```

Convert these internal statuses with `ctools_stata_rc()` at the command boundary.
Do not convert a native SPI return code a second time.


---

## Data I/O

Include: `#include "ctools_types.h"`

### Loading Data from Stata

`ctools_data_load()` reads selected variables and applies `if` and `in` restrictions:

```c
ctools_filtered_data fd;
ctools_filtered_data_init(&fd);

// Load specific variables (1-based indices) with if/in filtering
int var_indices[] = {1, 3, 5};
stata_retcode rc = ctools_data_load(&fd, var_indices, 3, 0, 0, CTOOLS_LOAD_CHECK_IF);

// Access data: fd.data.vars[k].data.dbl[i]
// Observation count: fd.data.nobs (= N_filtered)
```

Parameters:

- `var_indices`: Array of 1-based plugin-visible Stata variable indices, or `NULL` to load all
- `nvars`: Number of variables (ignored if `var_indices` is NULL)
- `obs_start`, `obs_end`: 1-based range (0 = use `SF_in1()`/`SF_in2()`)
- `flags`: Bitwise OR of the options below

| Flag | Value | Behavior |
|------|-------|----------|
| `CTOOLS_LOAD_CHECK_IF` | `0x00` | Evaluate `SF_ifobs()` in the resolved observation range. |
| `CTOOLS_LOAD_SKIP_IF` | `0x01` | Load every observation in the range; use only when the caller knows filtering is unnecessary. |
| `CTOOLS_LOAD_NO_SORT_ORDER` | `0x02` | Omit the identity permutation and leave `fd.data.sort_order == NULL`. |
| `CTOOLS_LOAD_MARKER` | `0x04` | Select the rows where the last plugin variable, a numeric sample marker, is nonzero or missing, as with `if`. Load-all mode leaves the marker out. |
| `CTOOLS_LOAD_ROW_TILES` | `0x08` | Read all loaded variables one tile of rows at a time when loading two or more variables and at least 200,000 selected rows, including string variables. Loads do so without the flag unless the build sets `IO_AUTO_TILES` to 0. |

The function records selected observations in `obs_map`, using their original
one-based Stata observation numbers, then reads their values. Memory use is
O(N_selected x K).

Stata stores an observation's values together, so reading one variable at a
time touches every observation once per variable. A load of two or more
variables with at least 200,000 selected rows (`IO_AUTO_TILE_MIN_VARS`,
`IO_AUTO_TILE_MIN_ROWS`) therefore reads row tiles without the flag, string
variables included when their widths are known (`_ctools_strw`) and none is a
strL. A load selected by a marker reads the marker in the same tiles, from one
variable on, so the records are read once. Tiles go to whichever worker is
free, in chunks of 4,096 rows. `ctools_data_store()` and its variants write
row tiles whenever the columns can be tiled: at least four columns, 200,000
rows and no strL. A command that loads and stores through these functions gets
both without a flag of its own.
[DATA_TRANSFER_TILES.md](DATA_TRANSFER_TILES.md) has the measurements, the
`IO_AUTO_TILES` switch and how to compare the two rules on another machine.

Stata evaluates `SF_ifobs()` one observation at a time. With an `if` condition,
each call costs about 11 ns: about 0.11 seconds per 10 million rows, even when
every row is selected. Ado wrappers that already have a `touse` variable append
it to the plugin varlist and use `CTOOLS_LOAD_MARKER` instead. Worker threads
can then read that variable in parallel.

Regression commands indicate this with the scalar `__<cmd>_touse`. `cpsmatch`,
`_ctools_group`, `csample`, `cbsample`, `cdecode` and the SAS, SPSS and dBase
exporters use the `touse` argument. Functions that need only the selected
observation numbers call `ctools_data_select()`. `csample` and `cbsample` read
the marker column instead because their memory tests replace only the loading
function. `cexport`'s strL loader accepts the same flags.

`_ctools_group`, `cdestring`, `cencode`, `cexport delimited` and the SAS, SPSS
and dBase exporters pass `skipif` when no `if` is supplied. If an `if` names a
numeric variable, `_ctools_group` and `cdecode` use that variable directly as
the marker. Otherwise they call `mark`, taking about 0.04 seconds per 10 million
rows, unless `in` restricts the range. Put a new marker last and drop it after
the plugin call. Dropping a middle variable or narrowing an earlier variable
rewrites every row.

The default load creates an identity `sort_order`. Callers that only inspect or
transform columns can add `CTOOLS_LOAD_NO_SORT_ORDER`; filtering, column order,
and `obs_map` are unchanged. This saves `sizeof(perm_idx_t) * N_selected` bytes
and their initialization.

Do not pass such a result to sorting or permutation routines that need
`sort_order`; if later processing sorts, load with the default flags. Ordinary
and filtered stores still work, and `ctools_data_store_sorted()` rejects a
nonempty dataset with no order.

`ctools_data_load_ex()` optionally accepts string-width hints. Its array is
indexed by **plugin-visible variable index minus one** and must have
`SF_nvars()` entries, even when the loaded varlist selects or reorders a subset.
Passing `NULL` reads the caller's `_ctools_strw` metadata when available.
Width hints determine how much memory to reserve; reads still check their
bounds. For `str2045` columns, the function reserves up to 2 GiB per column in
shared string storage. If allocation fails, it retries with 64 bytes per row.
Strings occupy only the space they need. The operating system determines how
much reserved memory is backed by physical pages.

`strL` reads stay on the calling thread. Fixed strings and numeric columns may
be read by worker threads. Numeric writes use the checked SPI function because
unchecked writes can overwrite values in other columns.

For small transfers, a work estimate based on column widths determines whether
to start worker threads. All-numeric loads use blocks of 512 rows when there are at least 128 columns and
50,000 selected observations. `tests/c/transport/test_transport.py`
checks these thresholds. Measure performance again before changing them.

### Storing Data to Stata

```c
// Write all variables back (obs1 = first observation, 1-based)
stata_retcode rc = ctools_data_store(&fd.data, obs1);

// Write specific variables to specific Stata variable indices
rc = ctools_data_store_selective(&fd.data, var_indices, nvars, obs1);

// Write filtered results back using obs_map
rc = ctools_store_filtered(values, N, var_idx, fd.obs_map);

// Write with permutation mapping (for merge operations)
rc = ctools_stream_var_permuted(var_idx, source_rows, output_nobs, obs1);
```

### Writing a .dta File

Include: `#include "formats/ctools_dta.h"`

The SPI cannot store strL values, create variables or write labels. For a
result that replaces the dataset, the plugin can instead write a format 118
`.dta` (119 above 32,767 variables) to a `tempfile` that the ado file
loads with `use, clear`. Columns name their storage type and source: doubles,
NUL-terminated strings, fixed-width slots, byte spans (binary-safe), or a
producer that fills groups of rows on demand. An optional row map gathers
through a permutation. The writer never calls the SPI. It validates names,
formats and values (a value that does not fit its storage type is r(459)),
and it removes the file on failure.

```c
ctools_dta_column cols[2] = {
    {.name = "id", .type = CTOOLS_DTA_LONG, .source = CTOOLS_DTA_SRC_F64, .data = ids},
    {.name = "text", .type = CTOOLS_DTA_STRL, .source = CTOOLS_DTA_SRC_SPAN, .data = spans},
};
ctools_dta_spec spec;
ctools_dta_spec_init(&spec);
spec.nobs = n;
spec.ncols = 2;
spec.cols = cols;
spec.temporary = 1;              /* a short-lived tempfile */
ctools_dta_result res;
int rc = ctools_dta_write(path, &spec, &res);   /* res.message says why it failed */
```

`use` is slower than the SPI for numeric columns that already exist, so keep
SPI stores for in-place updates. [DTA_WRITER.md](DTA_WRITER.md) records the
format facts the writer relies on and the measurements behind this choice.
The opt-in `tempdta` options of cimport (`cimport fulldta` and `cimport
strldta`) and cmerge (merges with strL variables) use the writer. A strL
column gathered through `rows` can set `CTOOLS_DTA_COL_SHARE`, so repeated
source rows share one stored value, as in Stata's own files. Read strL
values through the SPI on the calling thread only: reading one strL variable
from several threads corrupts Stata's heap. The internal plugin command `dta`
(`src/formats/ctools_dta_plugin.c`) drives the tests in
`tests/stata/shared/io/dta_writer.do`.

### Moving Whole Observations

Include: `#include "ctools_rowstage.h"`

`csort` and `cmerge` copy whole rows into temporary storage instead of reading
one variable at a time. They read and write each row once, in blocks small
enough to fit in the CPU cache; reordering then needs one lookup per output row.

```c
ctools_rowstage staged;                      // zero-based staged rows
if (ctools_rowstage_supported(vars, nvars, widths, nobs)) {
    rc = ctools_rowstage_load(&staged, vars, nvars, widths, obs1, nobs);
    rc = ctools_rowstage_column(&staged, col, &key);        // dense copy of one column
    rc = ctools_rowstage_store(&staged, source, n_out, obs1); // obs1+d <- staged row source[d]
    ctools_rowstage_free(&staged);
}
```

`vars` contains one-based plugin variable indices. `widths` follows the
`ctools_data_load_ex()` convention: `NULL` reads the caller's `_ctools_strw`
values. Numeric variables and fixed strings with a width hint below 2045 can
use row storage. strL, strings without width hints, and string columns whose
reserved space would exceed 2 GiB use column transfers instead.

`source[]` lists the rows to write. It may repeat rows or use `CTOOLS_ROW_NONE`
to write missing numerics and empty strings, as needed for joins. Reads finish
before any Stata values change. Writes check all ranges and row indices first
and use the checked SPI function for numerics. The temporary rows require
`nobs * stride` bytes: 8 bytes per numeric variable and `width + 1` per string.
An in-order write (`source == NULL`) copies these rows without another allocation.

Stata keeps `e(sample)` in a hidden column that the plugin cannot reach, so a
plugin that moves or replaces observations would leave it on the old rows
(stored `_est_*` samples are ordinary variables and move anyway). When
`: e(functions)` contains `sample`, `csort` and `cmerge` run
`_estimates hold <name>, copy varname(<tempvar>)`, include the copy in the
plugin varlist and `_estimates unhold` afterwards, also after a failure
(`cmerge` sets using-only rows to 0, as `merge` does). `crangejoin` matches
`rangejoin`, whose `use` empties `e(sample)`: it holds, drops the copy and
unholds. `cjoinby` carries the copy as `cmerge` does, then clears it on every
pairing of a master observation after the first, because `joinby` creates
those pairings with `expand` and new observations are outside the sample.
`tests/stata/lib/esample_helpers.do` compares each against the
native command.

`cmerge` keeps the copied master rows so it can undo a failed merge. If strings
are too wide for row storage, it keeps full columns instead. The steps are:

1. `load_using` reads the using dataset.
2. `plan` reads the master keys and checks the join before the ado code changes the master.
3. `execute` copies the master before overwriting values. It restores the copy if a write fails and keeps it after a successful write.
4. `rollback` restores the master after a Break or later ado error; `commit` completes the merge.

Before `execute`, the ado adds the new variables (kept using variables and
`_merge`) by appending an empty template file, which brings their formats,
labels, characteristics and notes as `merge` does. Adding a variable fills it
on every observation, so unless `fast` (no undo) is given, the output is a
`.dta` or a new variable is a strL, `_cmerge_tpl_addvars` first creates them
unfilled with `st_addvar(..., 1)` and the append adds none; the template's
display formats, variable labels and value-label names are then set from it.
`execute` writes every row of each new variable, missing where no using value
applies. `tests/stata/commands/cmerge/new_columns.do` compares the result with
`merge`.

The ado code records changes to variables with `_cmerge_record` and undoes them
under `nobreak` with `_cmerge_rollback`. Cases it cannot undo this way, including
strL and some empty-data merges, keep a copy in another frame. `snapshot` uses
whole-dataset `preserve`; `fast` skips the copy (`nocopy` in `plan`). Tests use
`$CTOOLS_cmerge_fault` to simulate a failure at each step.

Other commands also keep enough information to undo changes without writing a
disk snapshot by default. `_ctools_mode` parses `snapshot` and `fast` after the
first comma outside parentheses and quotes, so commas in `if inlist(g,1,2)` do
not count. Specifying both options returns r(198).

Before a change, `_ctools_undo record` saves `_N`, `c(k)`, the sort marker,
`c(changed)`, value-label names and `_dta` characteristics, including notes, in
`CTOOLS_u_<command>_*` globals. After the plugin has restored overwritten values,
`rollback` runs under `nobreak`. It removes appended observations, variables and
value labels, and restores characteristics, recorded variable labels, sort order
and `c(changed)`. Each ado wrapper runs `nobreak { capture noisily break <impl> }`.

- `creghdfe`, `crangestat` and `cwinsor` with `suffix()` or `prefix()` only add variables, so this record is enough to undo their changes.
- In-place `cwinsor` uses `undo` to copy target values and observation numbers before writing. It restores them after a write error and keeps them in runtime phase 1 until `cwinsor commit` or `cwinsor rollback`.
- From Stata 16, `crangejoin` reads using data in a temporary frame. Earlier versions use `preserve` because loading the data replaces the master. `write` keeps the master copy loaded by `prepare` in phase 3 and restores it after a partial write failure unless `norestore` is set. `crangejoin rollback` restores it after a later failure; `crangejoin clear` frees it.
- `cjoinby` follows the same phases (`using`, `plan`, `write`, then `clear` or `rollback`). `plan` reads only the master's keys, so a join that cannot be made fails before anything changes. `write` stages the master observations from the first one that moves, or all of them under `update` (which changes shared variables in place), and keeps them in phase 3 when called with `undo`. A join can widen or extend the key and shared variables, so besides the `_ctools_undo` record `_cjoinby_undo_record` records their storage type, format, labels and characteristics, and the ado restores them after the added observations are removed. Before Stata 16, `_cjoinby_impl` preserves the master itself while it reads the using data in its place, because `restore, preserve` works only in the program that preserved. `$CTOOLS_cjoinby_noframes` forces that path on later Stata versions for testing.
- `cfuzzyjoin link` and `match` read the master data and then the using file in place of it, inside `preserve`, so an error brings the master back. The plugin keeps the master's columns between its calls: `link_master`, `link_using`, `link_layout` and `link_store` for `link`, and `match_master`, `match_using` and `match_store` for `match`. `link` adds its variables to the restored master, appending an empty dataset of the using variables to carry their descriptions; `match` replaces the data with the pairs. `group` is one call that only fills its new variable.
- `cimport` and `_cio_import` copy the dataset into a temporary frame before replacing it, then restore it with `frame copy ..., replace` if needed. They use `preserve` before Stata 16 or with an empty dataset. Replacing the original frame by renaming another frame triggers a StataNow 19.5 bug: after `import excel`, a later `import spss` can return the wrong string for a user-missing value. Copying the data back avoids that problem.
- `cbinscatter` leaves the dataset unchanged; `savedata()` builds the bins in a temporary frame.
- `cappend` only adds observations and variables, widens storage types and adds labels, notes and characteristics, so the `_ctools_undo` record, with the types, formats, labels and characteristics of the variables each file names and the order of the variables, undoes it; the plugin keeps nothing (see [Appending](COMMANDS.md#appending-cappend)).

Tests set `$CTOOLS_<command>_fault` to simulate errors after a command starts
changing data: `outputs` or `post` for `creghdfe` and `crangestat`; `outputs`,
`store` or `post` for `cwinsor`; `schema`, `store` or `post` for `crangejoin`;
`record`, `schema`, `store`, `post` or `strl` for `cjoinby`; `gen`, `widen`,
`schema`, `setobs`, `store`, `native` or `post` for `cappend`;
and `load` for `cimport`. `tests/stata/lib/rollback_helpers.do` tests each
case in the default, `snapshot` and `fast` modes.

### Cleanup

Freeing a filtered result releases its columns, string storage, observation map
and optional sort order. Free the old result before loading new data into the
same object. Release strings through the result's cleanup function: individual
pointers may refer to a shared block. If a caller keeps a buffer, clear its
pointer in the result before cleanup. Keeping a string column also requires
keeping its pointer array and the information describing its shared storage.

```c
ctools_filtered_data_free(&fd);  // Safe to call multiple times

// Or for raw stata_data:
stata_data_free(&data);
```

### Testing data transfers

The C tests replace the SPI with test functions and compile with and without
OpenMP:

| Named check in `tests/c/transport/test_transport.py` | What it checks |
| --- | --- |
| `test_transport_native` | Selected observations, values, string-width limits and which buffers to free |
| `test_transport_scheduling` | Work split by variable or row, reordered data, destination indices and SPI errors |
| `test_transport_adaptive_native` | Size thresholds for wide numeric loads, allocation retries, packed strings, optional sort order and reordered loads with errors |
| `test_transport_store_native` | Duplicate or invalid destination indices, sparse data, allocation failures, writes, cancellation and size thresholds for sorted writes |
| `test_rowstage_native` | Which data can use row storage, copied values, extracted columns, repeated or absent sources, errors before writing, cancellation and incorrect width hints |

Run a test directly with Python, or run all C tests with
`pytest -m "native or repo"`. `CTOOLS_TEST_SOURCE` selects an
alternative source directory. `CTOOLS_SANITIZERS=address,undefined` builds the
tests with AddressSanitizer and UndefinedBehaviorSanitizer. Linux CI runs these tests and checks adaptive loads and
sorted writes with both sanitizers and leak detection. Tests in Stata check the
actual SPI calls and timings.

---

## Sorting Algorithms

Include: `#include "ctools_types.h"`

### Available Algorithms

`csort` defaults to `algorithm(auto)`, which chooses a sorting algorithm based
on the data. C callers choose an algorithm through `ctools_sort_dispatch()`.

Each algorithm computes the row order in `data->sort_order` while leaving the
loaded columns in place.

| Algorithm | Best For | Order-only function |
|-----------|----------|---------------------|
| LSD Radix | Fixed-width keys | `ctools_sort_radix_lsd_order_only()` |
| Radix records | Any keys, strings of any width (auto for string keys) | `ctools_sort_radix_records_order_only()` |
| MSD Radix | Variable-length strings | `ctools_sort_radix_msd_order_only()` |
| Timsort | Partially sorted data | `ctools_sort_timsort_order_only()` |
| Sample Sort | Large datasets, many cores | `ctools_sort_sample_order_only()` |
| Counting Sort | Integers with small range | `ctools_sort_counting_order_only()` |
| Merge Sort | Stable, predictable O(n log n) | `ctools_sort_merge_order_only()` |
| IPS4o | Memory-efficient parallel | `ctools_sort_ips4o_order_only()` |

`ctools_sort_ips4o_with_perm()` also reorders `data->vars` and returns the permutation; cmerge uses it.

### Usage

```c
// Sort by variables 1 and 2 (1-based indices); computes sort_order only
int sort_vars[] = {1, 2};
stata_retcode rc = ctools_sort_dispatch(&data, sort_vars, 2, SORT_ALG_AUTO);

// Then either write straight to Stata in sorted order...
rc = ctools_data_store_sorted(&data, 1);
// ...or physically reorder the loaded columns first
rc = ctools_apply_permutation(&data);
```

### Algorithm Enum

```c
typedef enum {
    SORT_ALG_LSD = 0,      // LSD radix sort
    SORT_ALG_MSD = 1,      // MSD radix sort
    SORT_ALG_TIMSORT = 2,  // Timsort
    SORT_ALG_SAMPLE = 3,   // Sample sort
    SORT_ALG_COUNTING = 4, // Counting sort
    SORT_ALG_MERGE = 5,    // Parallel merge sort
    SORT_ALG_IPS4O = 6,    // IPS4o
    SORT_ALG_AUTO = 7      // Auto-select based on data
} sort_algorithm_t;
```

### Choosing an Algorithm

`SORT_ALG_AUTO` first returns without sorting when the keys are already in order and `sort_order` is the identity (`ctools_sort_ordered.h`, the screen csort uses too: 1,024 leading pairs, the last 64, then the middle in parallel). Otherwise it uses the radix record sort (`ctools_sort_radix_records_order_only`) for any key list with a string key, whatever its width, and counting sort for all-numeric keys. Counting sort falls back to LSD when the numeric data are unsuitable. An explicit `SORT_ALG_LSD` keeps strings wider than 16 bytes on its byte-by-byte path. An explicit `SORT_ALG_COUNTING` also falls back to LSD:

```c
ctools_sort_dispatch(&data, sort_vars, nsort, SORT_ALG_COUNTING);
```

---

## Thread Pool

Include: `#include "ctools_threads.h"`

ctools reuses worker threads between tasks within a command. This avoids
creating a new set of threads for each operation. The dispatcher stops them
when the plugin call finishes.

### Global Pool (Most Common)

```c
// Get the singleton pool (lazily initialized)
ctools_persistent_pool *pool = ctools_get_global_pool();
if (!pool) { /* handle error */ }

// Submit a single work item
ctools_persistent_pool_submit(pool, my_worker, &my_arg);

// Submit a batch of work items (like parallel-for)
my_args args[8];
// ... fill in args ...
ctools_persistent_pool_submit_batch(pool, my_worker, args, 8, sizeof(args[0]));

// Wait for all submitted work to complete
int result = ctools_persistent_pool_wait(pool);
if (result != 0) { /* a worker failed */ }
```

### Manual Pool Management

```c
ctools_persistent_pool pool;

// Initialize with specific worker count
ctools_persistent_pool_init(&pool, num_threads);

// Submit and wait (same API as global pool)
ctools_persistent_pool_submit_batch(&pool, my_worker, args, 8, sizeof(args[0]));
int result = ctools_persistent_pool_wait(&pool);

// Destroy when done
ctools_persistent_pool_destroy(&pool);
```

### Thread Function Signature

```c
typedef void *(*ctools_thread_func)(void *arg);
// Return NULL for success, non-NULL for failure
```

### Thread Count Management

```c
int n = ctools_get_max_threads();      // Current thread limit
ctools_set_max_threads(4);             // Override
ctools_reset_max_threads();            // Reset to the resolved default
```

`ctools_thread_policy_get()` in `src/ctools_threads.c` determines the process
default. Settings take precedence in this order: `threads()` on the command,
the session global `CTOOLS_THREADS` (`ctools, threads(#)`), the
`CTOOLS_NUM_THREADS` environment variable, the saved per-user setting
(`ctools, threads(#) permanently`), `OMP_NUM_THREADS`, and finally
`CTOOLS_DEFAULT_THREAD_CAP` (16). The requested count is limited by the CPUs the
process may use (Linux affinity mask and cgroup CPU quota, Windows process
affinity, macOS `hw.activecpu`), `OMP_THREAD_LIMIT`, and `CTOOLS_MAX_THREADS`.
The dispatcher applies these limits with `ctools_clamp_thread_request()`;
`ctools_set_max_threads()` itself does not, so C tests can request more workers
than the machine has CPUs. The saved setting lives in
`%APPDATA%\ctools\ctools.conf` (Windows),
`~/Library/Application Support/ctools/ctools.conf` (macOS), or
`$XDG_CONFIG_HOME/ctools/ctools.conf`, default `~/.config/ctools/ctools.conf`
(Linux). `ctools, environment_check` reports every input.

---

## Choosing OpenMP or the Thread Pool

The sorting algorithms, `cmerge`'s merge steps, the regression code and
`cqreg` use OpenMP. `ctools_data_io.c`, `cmerge`'s radix histogram and scatter
steps, and the radix and Timsort permutation stages use the persistent pool
(`ctools_persistent_pool`).

### When to pick which

- **OpenMP**: recursive tasks, and tight, uniform loops where per-iteration work is similar and data access is contiguous.
- **Persistent pool**: many small/medium independent tasks, per-variable work, or repeated batches across a command where thread reuse saves overhead.
- Avoid starting OpenMP work inside a pool task; the resulting threads can compete for the same CPUs.

### OpenMP tuning tips

- `OMP_NUM_THREADS`: ctools uses its first value as the default when no higher-precedence setting is given (see [Thread Count Management](#thread-count-management)). `CTOOLS_NUM_THREADS` sets ctools alone without affecting other OpenMP programs.
- `OMP_PROC_BIND=spread` and `OMP_PLACES=cores`: keep threads on assigned cores and reduce repeated cache loads.
- `OMP_DYNAMIC=FALSE`: keep the thread count fixed when allocating work.
- `OMP_WAIT_POLICY=PASSIVE` (lower CPU use when waiting) or `ACTIVE` (lower latency for short tasks).
- `GOMP_CPU_AFFINITY` (GNU OpenMP) or `KMP_AFFINITY` (Intel/OpenMP) to assign threads to specific CPUs.

---

## Timing and Profiling

Include: `#include "ctools_runtime.h"`

### Initialize Once

```c
ctools_timer_init();  // Call at plugin start
```

### Timing a Code Block

```c
double elapsed;
CTOOLS_TIME_BLOCK(elapsed) {
    // code to time
}
printf("Elapsed: %.3f ms\n", elapsed);
```

### Phase Timing

```c
CTOOLS_TIMER_START(load);
// ... loading code ...
CTOOLS_TIMER_END(load);
printf("Load took %.3f sec\n", _timer_load_elapsed);
```

### Store to Variable

```c
double t_load, t_sort, t_store;

CTOOLS_TIMER_BEGIN(load);
ctools_data_load(&fd, NULL, 0, 0, 0, 0);
CTOOLS_TIMER_STORE(load, t_load);

CTOOLS_TIMER_BEGIN(sort);
ctools_sort_dispatch(&fd.data, sort_vars, nsort, SORT_ALG_AUTO);
CTOOLS_TIMER_STORE(sort, t_sort);
```

### Raw Functions

```c
double start = ctools_timer_seconds();
// ... work ...
double elapsed = ctools_timer_seconds() - start;

double ms = ctools_timer_ms();  // Millisecond variant
```

---

## Argument Parsing

Include: `#include "ctools_parse.h"`

Arguments are passed from Stata as a space-separated string.

### Check for Flags

```c
if (ctools_parse_bool_option(args, "verbose")) {
    verbose = 1;
}

if (ctools_parse_bool_option(args, "stable")) {
    use_stable_sort = 1;
}
```

### Get Option Values

```c
// Get integer option ("key=value" format)
int nthreads = 4;  // default
if (ctools_parse_int_option(args, "threads", &nthreads) == CTOOLS_PARSE_INVALID) {
    return 198;
}

// Get double option with default
double pctl = ctools_parse_double_option(args, "p", 1.0);

// Get string option
char name[64];
ctools_parse_status parsed = ctools_parse_string_option(args, "name", name, sizeof(name));
if (parsed == CTOOLS_PARSE_INVALID) return 198;
if (parsed == CTOOLS_PARSE_OK) {
    // name = value from "name=value"
}
```

### Parse Integer Arrays

```c
// Parse leading integers from cursor position
const char *cursor = args;  // e.g., "1 2 3 verbose"
int arr[3];
if (ctools_parse_int_array(arr, 3, &cursor) == 0) {
    // arr = {1, 2, 3}, cursor points past them
}

// Parse one value at a time
int ival;
ctools_parse_next_int(&cursor, &ival);
```

---

## Error Handling

Include: `#include "ctools_runtime.h"`

### Display Messages

```c
// Informational (goes to SF_display)
ctools_msg("csort", "Loaded %zu observations", nobs);

// Error (goes to SF_error)
ctools_error("csort", "Failed to open file: %s", filename);

// Verbose (only if flag set)
ctools_verbose("csort", verbose, "Sorted in %.1f ms", elapsed);
```

### Allocation Errors

```c
ctools_error_alloc("csort");
// Output: "csort: memory allocation failed"
```

### Check Macros

```c
// Check and return on failure
double *buf = malloc(n * sizeof(double));
CTOOLS_CHECK_ALLOC(buf, "csort", STATA_ERR_MEMORY);

// Check with cleanup
double *buf = malloc(n * sizeof(double));
CTOOLS_CHECK_ALLOC_CLEANUP(buf, "csort", { free(other); }, STATA_ERR_MEMORY);
```

---

## Memory Management

Include: `#include "ctools_config.h"`

### Aligned Allocation

Always use aligned allocation for data arrays (enables SIMD, better cache behavior):

```c
// Allocate (64-byte aligned)
double *data = ctools_aligned_alloc(CACHE_LINE_SIZE, n * sizeof(double));
if (!data) { /* handle error */ }

// Free (required - regular free() crashes on Windows)
ctools_aligned_free(data);  // Safe with NULL
```

### Safe Allocation (Overflow-Checked)

```c
// Two-factor: ptr = malloc(a * b) with overflow check
double *buf = ctools_safe_malloc2(n, sizeof(double));

// Three-factor: ptr = malloc(a * b * c) with overflow check
double *mat = ctools_safe_malloc3(N, K, sizeof(double));

// Zero-initialized variants
double *zbuf = ctools_safe_calloc2(n, sizeof(double));

// Aligned variant
double *abuf = ctools_safe_aligned_alloc2(CACHE_LINE_SIZE, n, sizeof(double));
```

All return `NULL` on overflow or allocation failure.

### Prefetching

```c
// Prefetch for reading
CTOOLS_PREFETCH(&data[i + 16]);

// Prefetch for writing
CTOOLS_PREFETCH_W(&output[i + 16]);
```

### Branch Hints

```c
if (CTOOLS_LIKELY(ptr != NULL)) {
    // common path
}

if (CTOOLS_UNLIKELY(error)) {
    // rare path
}
```

### Configuration Constants

| Constant | Default | Purpose |
|----------|---------|---------|
| `MIN_OBS_PER_THREAD` | 100,000 | Minimum obs per thread for parallel sort |
| `CACHE_LINE_SIZE` | 64 | Alignment for allocations |
| `RADIX_BITS` | 8 | Radix sort bucket size (256 buckets) |
| `CTOOLS_IO_BUFFER_SIZE` | 64 KB | File I/O buffer size |
| `CTOOLS_EXPORT_CHUNK_SIZE` | 10,000 | Rows per CSV formatting chunk |
| `CTOOLS_ARENA_DEFAULT_BLOCK_SIZE` | 1 MB | Growing-arena block size (`ctools_arena.h`) |
| `CTOOLS_MAX_VARNAME_LEN` | 32 | Maximum Stata variable name length |
| `CTOOLS_MAX_STRING_LEN` | 2045 | Maximum Stata string length |
| `CTOOLS_MAX_COLUMNS` | 32,767 | Maximum Stata columns |

### Thread Count

Thread limits are resolved at plugin entry, and per-command limits come from
`threads()`; see [Thread Count Management](#thread-count-management).

---

## Arena Allocators

Include: `#include "ctools_arena.h"`

An arena allocates memory in blocks that can be freed together. ctools provides
two types:

### Growing Arena (unknown total size)

The growing arena adds a fixed-size block when the current block fills up.
Freeing the arena releases all its blocks.

```c
ctools_arena arena;
ctools_arena_init(&arena, CTOOLS_ARENA_DEFAULT_BLOCK_SIZE);  // 1MB blocks

// Allocate (8-byte aligned)
void *ptr = ctools_arena_alloc(&arena, 256);

// Aligned allocation (e.g., cache-line)
void *aligned = ctools_arena_alloc_aligned(&arena, 1024, 64);

// String duplication
char *s = ctools_arena_strdup(&arena, "hello");

// Reset (keep blocks, mark as empty - for reuse)
ctools_arena_reset(&arena);

// Free everything
ctools_arena_free(&arena);
```

### String Arena (known/estimated total size)

The string arena stores strings in one contiguous block. Choose one of three
behaviors when it fills up:

```c
// Create with estimated capacity and fallback mode
ctools_string_arena *sa = ctools_string_arena_create(
    1024 * 1024,                           // 1MB capacity
    CTOOLS_STRING_ARENA_STRDUP_FALLBACK    // fall back to strdup if full
);

// Duplicate strings into the arena
char *s1 = ctools_string_arena_strdup(sa, "value1");
char *s2 = ctools_string_arena_strdup(sa, "value2");

// Check ownership (useful for selective freeing)
if (ctools_string_arena_owns(sa, s1)) { /* arena-owned */ }

// Free (strings from STRDUP_FALLBACK must be freed separately)
ctools_string_arena_free(sa);
```

When full:

- `CTOOLS_STRING_ARENA_NO_FALLBACK` - return NULL when full
- `CTOOLS_STRING_ARENA_STRDUP_FALLBACK` - fall back to `strdup()` (caller must track and free)
- `CTOOLS_STRING_ARENA_STATIC_FALLBACK` - return a static empty string (never NULL)

---

## Hash Tables

Include: `#include "ctools_hash.h"`

`cencode` uses a hash table to map strings to integers. It uses linear probing
to resolve collisions and grows when 75% full. `cdecode` reads the value-label
mapping from its ado code and finds values in a direct table or by binary search.
Its ado code reads the value labels through Mata and leaves strL results and
`maxlength()` cuts inside multibyte text to Stata's `decode`. It saves the
output only after every variable succeeds.

### String -> Integer (for cencode)

```c
ctools_str_hash_table ht;
ctools_str_hash_init(&ht, 1024);

// Insert with auto-assigned value (1-based)
uint32_t hash = ctools_str_hash_compute("label_text");
int code = ctools_str_hash_insert(&ht, "label_text", hash);  // returns assigned code

// Insert with a specific value (0 on success, -1 on allocation failure)
ctools_str_hash_insert_value(&ht, "other", 42);

// Lookup (returns 1 and sets val if found, 0 otherwise)
int val;
if (ctools_str_hash_lookup(&ht, "label_text", &val)) { /* ... */ }

ctools_str_hash_free(&ht);
```

### Value Label Output

```c
// Write length-prefixed label data for cencode's Mata reader.
if (ctools_label_write_file(strings, codes, n_labels, "labels.dat") != 0) {
    /* handle the write error */
}
```

---
