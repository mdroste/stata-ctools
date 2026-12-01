# ctools Developer Guide

This guide explains how ctools reads Stata data, runs C code and returns results.
It also describes the shared functions used to add or maintain commands.
See [build requirements](PLATFORMS.md) for compiler and library setup and the
[testing guide](../../tests/README.md) for tests and benchmarks.

## Table of Contents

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
- [OLS and Regression Functions](#ols-and-regression-functions)
- [Adding a New Command](#adding-a-new-command)
- [Performance Guidelines](#performance-guidelines)
- [Quick Reference](#quick-reference)
- [Tests and installation packages](#tests-and-installation-packages)
- [Shared ado helpers and error handling](#shared-ado-helpers-and-error-handling)
- [Bootstrap for the HDFE estimators](#bootstrap-for-the-hdfe-estimators)
- [Interpolation, splitting, and interval joins](#interpolation-splitting-and-interval-joins)
- [Geodetic nearest neighbors and distances (cgeonear)](#geodetic-nearest-neighbors-and-distances-cgeonear)
- [SQL through DuckDB (csql)](#sql-through-duckdb-csql)
- [Maintaining shared code](#maintaining-shared-code)
- [Repository conventions](#repository-conventions)

---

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
| `CTOOLS_LOAD_ROW_TILES` | `0x08` | Read all loaded variables one tile of rows at a time when loading two or more variables and at least 200,000 selected rows, including string variables. |

The function records selected observations in `obs_map`, using their original
one-based Stata observation numbers, then reads their values. Memory use is
O(N_selected x K).

Stata stores an observation's values together, so reading one variable at a
time touches every observation once per variable. A load of two or more
numeric variables with at least 200,000 selected rows (`IO_AUTO_TILE_MIN_VARS`,
`IO_AUTO_TILE_MIN_ROWS`) therefore reads row tiles without the flag; a load
that includes a string variable reads by column unless the flag is given.
`ctools_data_store()` and its variants write row tiles whenever the columns can
be tiled: at least four columns, 200,000 rows and no strL. A command that loads
and stores through these functions gets both without a flag of its own.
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
`tests/stata/shared/dta_writer.do`.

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

Tests set `$CTOOLS_<command>_fault` to simulate errors after a command starts
changing data: `outputs` or `post` for `creghdfe` and `crangestat`; `outputs`,
`store` or `post` for `cwinsor`; `schema`, `store` or `post` for `crangejoin`;
`record`, `schema`, `store`, `post` or `strl` for `cjoinby`;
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

`SORT_ALG_AUTO` uses MSD when a string key is wider than 16 bytes, LSD when all string keys fit within 16 bytes, and counting sort for all-numeric keys. Counting sort falls back to LSD when the numeric data are unsuitable. An explicit `SORT_ALG_COUNTING` also falls back to LSD:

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

## OLS and Regression Functions

### Linear Algebra (`ctools_ols.h`)

```c
// Cholesky decomposition: A = L * L' (in-place, returns L in lower triangle)
ST_int ctools_cholesky(ST_double *A, ST_int n);

// Matrix inversion via Cholesky
ST_int ctools_invert_from_cholesky(const ST_double *L, ST_int n, ST_double *inv);

// Solve Ax = b
ST_int ctools_solve_cholesky(const ST_double *A, const ST_double *b, ST_int n, ST_double *x);

// Compensated and fast double-precision dot products
ST_double kahan_dot(const ST_double *x, const ST_double *y, ST_int N);
ST_double fast_dot(const ST_double *x, const ST_double *y, ST_int N);

// Double-double accumulation of sums of squares
ST_double dd_sum_sq(const ST_double *x, ST_int N);
ST_double dd_sum_sq_weighted(const ST_double *x, const ST_double *w, ST_int N);

// Compute X'X and X'y (Kahan-compensated)
void compute_xtx_xty(const ST_double *data, ST_int N, ST_int K,
                      ST_double *xtx, ST_double *xty);
void compute_xtx_xty_weighted(const ST_double *data, const ST_double *weights,
                               ST_int weight_type, ST_int N, ST_int K,
                               ST_double *xtx, ST_double *xty);

// Collinearity detection via modified Cholesky
ST_int detect_collinearity(const ST_double *xx, ST_int K,
                           ST_int *is_collinear, ST_int verbose);

// The same screen on an equilibrated copy: variables flagged on entry are
// excluded (zero rows/columns) and stay flagged
ST_int detect_collinearity_scaled(ST_double *xx, ST_int K, ST_int *is_collinear, ST_int verbose);

// (K+1)x(K+1) inverse of [X, 1]'W[X, 1] from that of the mean-centred X
void ctools_inverse_add_constant(const ST_double *inv, ST_int K, const ST_double *means,
                                 ST_double sum_w, ST_double *out);

// Double-double sum((w[i] * x[i]) * y[i]); w == NULL means unit weights
dd_real dd_dot_weighted(const ST_double *x, const ST_double *y, const ST_double *w, ST_int N);

// The same sums for n right-hand vectors, four interleaved per pass
void dd_dot_weighted_multi(const ST_double *x, const ST_double *const *ys, ST_int n,
                           const ST_double *w, ST_int N, dd_real *out);
```

### Matrix Operations (`ctools_matrix.h`)

```c
// C = A' * B  (A: N x K1, B: N x K2, C: K1 x K2)
void ctools_matmul_atb(const ST_double *A, const ST_double *B,
                       ST_int N, ST_int K1, ST_int K2, ST_double *C);

// C = A * B  (A: K1 x K2, B: K2 x K3, C: K1 x K3)
void ctools_matmul_ab(const ST_double *A, const ST_double *B,
                      ST_int K1, ST_int K2, ST_int K3, ST_double *C);

// C = A' * A  (upper triangle computed in parallel, then mirrored; identical
// to ctools_matmul_atb(A, A, ...))
void ctools_matmul_ata(const ST_double *A, ST_int N, ST_int K, ST_double *C);

// y += X * b and C = X * B for a tall N x K column-major X: every output
// element accumulates over the K columns in order (plain double arithmetic),
// as a per-row loop would; rows run in cache-sized blocks, in parallel
void ctools_matvec_add(const ST_double *X, ST_int N, ST_int K, const ST_double *b, ST_double *y);
void ctools_matmul_xb(const ST_double *X, ST_int N, ST_int K, const ST_double *B, ST_int M,
                      ST_double *C);

// C = A' * diag(w) * B  (weighted)
void ctools_matmul_atdb(const ST_double *A, const ST_double *B, const ST_double *w,
                        ST_int N, ST_int K1, ST_int K2, ST_double *C);
```

### Sandwich VCE (`ctools_matrix.h`)

```c
// Data bundle for VCE computation
typedef struct {
    const ST_double *X_eff;   // Effective regressors (X for OLS, P_Z*X for IV)
    const ST_double *D;       // Bread: (X'X)^-1 or (XkX)^-1
    const ST_double *resid;   // Residuals
    const ST_double *weights; // NULL if unweighted
    ST_int weight_type;       // 0=none, 1=aweight, 2=fweight, 3=pweight
    ST_int N, K;
    ST_int normalize_weights; // 1=normalize aw/pw (OLS), 0=raw (IV)
} ctools_vce_data;

ST_retcode ctools_vce_robust(const ctools_vce_data *d, ST_double dof_adj, ST_double *V);
ST_retcode ctools_vce_cluster(const ctools_vce_data *d, const ST_int *cluster_ids,
                        ST_int num_clusters, ST_double dof_adj, ST_double *V);
```

### HDFE Utilities (`ctools_hdfe_utils.h`)

```c
// FE factor and caller-owned HDFE state
typedef struct { ST_int num_levels, max_level; ST_int *levels; ... } FE_Factor;
typedef struct { ST_int G, N, K; FE_Factor *factors; ... } HDFE_State;

// Singleton detection: peels to the fixed point (cascading chains included);
// with fweights a level is a singleton only when its total fweight is 1
ST_int ctools_remove_singletons(ST_int **fe_levels, ST_int G, ST_int N,
                                 ST_int *mask, const ST_double *fweights, ST_int verbose);

// Cluster/FE remapping to contiguous indices
ST_int ctools_remap_cluster_ids(ST_int *cluster_ids, ST_int N, ST_int *num_clusters);

// Dense 0-based ids in order of first appearance, for integer codes and for
// (a[i], b[i]) pairs (multiway clustering). Uses a table over the code range
// when it is narrow, a sort otherwise; O(N) memory.
ST_int ctools_dense_cluster_ids(const ST_int *codes, ST_int N, ST_int *ids, ST_int *num_groups);
// ... and numbered in ascending code order (egen group() minus one)
ST_int ctools_dense_cluster_ids_sorted(const ST_int *codes, ST_int N, ST_int *ids,
                                       ST_int *num_groups);
ST_int ctools_intersect_cluster_ids(const ST_int *a, const ST_int *b, ST_int N,
                                    ST_int *ids, ST_int *num_groups);
// ... and numbered in ascending (a, b) order
ST_int ctools_intersect_cluster_ids_sorted(const ST_int *a, const ST_int *b, ST_int N,
                                           ST_int *ids, ST_int *num_groups);

// Connected components (for mobility groups / DOF)
ST_int ctools_count_connected_components(const ST_int *fe1_levels, const ST_int *fe2_levels,
                                          ST_int N, ST_int num_levels1, ST_int num_levels2);

// FE nesting check
ST_int ctools_fe_nested_in_cluster(const ST_int *fe_levels, ST_int num_fe_levels,
                                    const ST_int *cluster_ids, ST_int N);

// DOF calculation from the first pair of effects
// (dof_adjust_type: 0=all, 1=none, 2=firstpair, 3=pairwise)
ST_int ctools_compute_hdfe_dof(const FE_Factor *factors, ST_int G, ST_int N,
                                ST_int dof_adjust_type, ST_int *df_a, ST_int *mobility_groups);

// Redundant intercept coefficients per effect, as reghdfe counts them
ST_int ctools_hdfe_redundant_intercepts(const FE_Factor *factors, ST_int G, ST_int N,
                                         const ST_int *nested, ST_int flags, ST_int *redundant);

// Allocate CG solver buffers
ST_int ctools_hdfe_alloc_buffers(HDFE_State *state, ST_int alloc_proj, ST_int max_columns);

// Cleanup
void ctools_hdfe_state_cleanup(HDFE_State *state);
```

### Parallel loops and reproducibility

Parallel regression code assigns independent outputs to different threads and
adds the terms of each sum in a fixed order. This applies to column cross
products, the middle matrix of sandwich covariance estimators, double-double
normal equations and PPML projection. Element-wise updates can divide rows
into blocks. Keeping each sum on one thread makes the result independent of
thread count and scheduling.

Fixed-effect group sums, deviance and residual sums of squares stay on one
thread when splitting them would change the order of addition. Preserve this
rule in new code and compare `e()` results bit for bit before and after the change.

Declare every index and accumulator of a parallel loop inside the loop. A
variable declared at function scope is shared by all threads: an inner
`for (k = ...)` over such a `k` races, and once the body calls a function the
index can be reloaded from memory and run past the end of an array.

`cbinscatter` and `cqreg` follow the same rule: `cbinscatter` demeans one
variable per thread and builds its normal equations with
`cbinscatter_normal_equations()` (`cbinscatter_resid.h`); `cqreg`'s `X'DX`
functions preserve the sequential grouping of arithmetic operations and assign
one row of the triangular matrix to each thread. `cqreg` solves its two auxiliary quantiles side by
side only for small samples, because a `parallel sections` region turns the
loops inside each solve serial.

On builds without the NEON kernels and Accelerate (Windows and Linux x86-64),
the Frisch-Newton iteration runs as six fused passes over the rows (`fuse_*` in
`cqreg_fn.c`); the QR retry and the NEON builds keep one loop per formula.
After changing a pass, build with `CQREG_FUSE_ONE_CHUNK` (or use N below
8,192) and compare the result bit for bit with the loop-by-loop code: with one
chunk every sum is formed as the loops form it.

The solver is memory-bound. Each pass covers everything between two
whole-sample results (the normal equations, a step length, the centering sum)
for one cache-sized block of rows, and recomputes short-lived values (`r`,
`ds`, `q*r`, `X*dy`, `1/x`, `1/s`) from the arrays it already reads. This cuts
the N-vector reads and writes per iteration from about 150 to about 70 at
K = 4. Rows are split into chunks that depend only on N and K; each chunk adds
its terms in row order from zero and the chunk sums are added in chunk order,
so the result does not depend on the thread count.

### HDFE Estimation Sample (`hdfe/hdfe_sample.h`)

`creghdfe`, `civreghdfe` and `cppmlhdfe` build their `HDFE_State` factors
through the same two functions; row selection (singletons, PPML separation)
stays with each estimator.

```c
// Raw FE columns -> 1-based levels with counts, one factor per thread
ST_retcode hdfe_load_factors(HDFE_LoadedFactor *factors, ST_int G,
                             const ST_double *const *values, ST_int N);

// S->factors on the kept rows: surviving levels renumbered 1..num_levels in
// order of first appearance, counts, and weighted counts in row order
ST_retcode hdfe_build_factors(HDFE_State *S, ST_int G, ST_int *const *levels,
                              const ST_int *level_max, ST_int N_in, const ST_int *keep,
                              ST_int N, const ST_double *weights, ST_int weighted);

// Copy the kept rows of K columns (column-major, row order preserved)
void hdfe_compact_columns(const ST_double *src, ST_int N_in, ST_int K, const ST_int *keep,
                          ST_double *dst, ST_int N);
```

**Missing-value screening.** In plain numeric, unweighted models the ado
leaves missing-value screening to the plugin. OLS and PPML scan the loaded
inputs before remapping the fixed effects, in 4,096-row blocks: an all-valid
sample needs one flag per block and no compaction. Rows with a missing value
(numeric or extended missing, or NaN) lose their private sample marker before
singleton and separation decisions, and the columns and observation map are
compacted in row order, in parallel across columns only (parallel in-place
writes across row blocks could overwrite another worker's input). OLS reports
this as `Missing screening` in its timing table. Large samples use the
command's default thread budget even when the model has fewer variables than
threads; `threads(1)` runs it serially. IV keeps its own parallel screening.

Weighted and factor-variable models screen in an earlier native streaming pass,
after Stata has evaluated and checked the weights and excluded zero or missing
ones, so invalid-weight errors, weight expressions that use previous estimates,
and the observations that choose factor levels and base categories do not
change. That pass uses bounded per-thread buffers, updates only the private
sample marker (no second copy of the data, no full row mask), also screens
base and omitted factor inputs, and counts toward the Stata setup time. String,
interacted and sloped absorbed effects and PPML offsets and exposures keep
their own checks after it. IV keeps its original preparation and its explicit
row count for weighted `e(N_full)`. Time-series terms, the bootstraps,
`individual()`/`group()` models and IV options that need earlier sample
preparation keep the ado's screening. Separate plugin capabilities keep older
plugins working, including those that support only the scan after loading.

The wrappers create constant byte outputs with `mark`, and selected
missing-valued outputs with Mata's `st_addvar()`, whose missing fill must stay:
skipping it would leave excluded rows undefined. Clock laps reuse the
registered clock plugin; estimator loading still checks the plugin's identity
and protocol.

---

## Adding a New Command

### 1. Create Implementation Files

```
src/newcmd/
  newcmd_impl.c
  newcmd_impl.h
```

### 2. Implement Main Entry Point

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

ST_retcode newcmd_main(const char *args)
{
    ctools_timer_init();
    CTOOLS_TIMER_START(total);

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

    if (verbose) {
        CTOOLS_TIMER_END(total);
        ctools_verbose("newcmd", verbose, "Total time: %.3f sec",
                       _timer_total_elapsed);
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
to another command while data are retained.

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

Create `build/newcmd.ado` and `build/newcmd.sthlp`, and list every ado, prediction
helper and help file in `build/ctools.pkg`. Set the version in
`config/release.json` and copy it into the package files with
`scripts/sync_release.py`.


---

## Performance Guidelines

### Exploratory replace

`creplace` accepts `replace` syntax and forwards unrecognized cases unchanged
to native `replace`, using the caller's version. Its closed C grammar accelerates
row-local numeric arithmetic/comparisons, eleven common numeric functions and
fixed-string literal assignments. Subscripts, other functions, user scalar
references, by groups, promotions, strL and other string expressions retain
native evaluation. Decimal/exponent literals are parsed once by Stata into
temporary scalars and bound to C constants on the calling thread, avoiding a
second implementation of Stata's number parser. Only numeric literal tokens
are evaluated during binding; arbitrary user expressions are never evaluated.
See `help creplace` for the precise accelerated subset and size thresholds.

The implementation streams disjoint observations, uses checked numeric stores,
counts actual changes in the write loop, and holds Break during the write.
It creates no sample column, dataset copy or observation map. Only referenced
columns enter the plugin. A recognized expression must neither promote the
target nor change another observation's input; unsupported syntax is rejected
before any write. Never retry native replace after a streaming write error.
Sorted targets stay native so sort metadata is invalidated as Stata expects.
Common assignments fuse evaluation and stores. Other expressions use a
topologically ordered, 256-row tiled evaluator with one read per unique source
per expression, rather than recursive interpretation per row. Each worker has
256 KiB of fixed scratch, independent of dataset size. Conditions select rows
before evaluating the replacement. Arithmetic order, missing propagation and
checked stores are preserved; compilation must disable fast-math and FMA
contraction. Float expressions use double intermediates and round only at the
store. Ordinary values and canonical missing codes have an inline conversion;
rare underflow/range/noncanonical encodings use a checked store/readback, so
actual stored values determine change counts. Float and double loops are
specialized outside the row loop, and numeric store bookkeeping is inlined.
Unchecked stores remain prohibited: the shared transfer implementation records
real Stata corruption with concurrent unchecked stores.

The four-thread crossover is 500k rows for floats, integers and fixed strings,
and 1M for doubles. Smaller datasets take a short native path before parsing.
Literal binding skips ordinary integers, function scans run only when needed,
and an already-loaded plugin verifies its protocol directly before dispatch;
missing or incompatible plugins still use the shared loader and diagnostics.

Run `pytest tests/stata/commands/creplace` for exact
differential checks. The three tests are in `tests/stata/commands/creplace/`:
`parity` compares values, storage types, output, errors, sort metadata, RNG
state and saved results; `numerics` adds decimal rounding, all missing
codes, function nesting/arity, extreme finite values and direct C tile-boundary
checks; `float_rounding` checks float sources/targets, exact rounded change
counts, all missing codes, extreme encodings, underflow and no-op metadata.
Extreme float comparisons stay in memory because cf reports a mismatch for
some noncanonical encodings even when comparing native output with its own saved file.
`test_creplace_paths_native` (`tests/c/commands/creplace_paths.c`) tests the recognizer, boundary conditions,
parallel row coverage and injected store failures. Run
`do benchmarks/creplace.do` from the repository root for repeated
AB/BA timings at 1,000 through 10 million rows; it writes
`temp/creplace/timings.csv` and checks values and types outside timed regions.
The fourth argument sets ctools workers; compare both the default and Stata's
licensed core count. Optional fifth/sixth arguments select an ado build directory
and case list, allowing old/new implementations to use identical fixtures.
This is an exploration, not a claim that every replace
statement is faster. Rebuild the plugin from the current sources before use.
`benchmarks/creplace_numeric.do` measures the four-thread float/double
crossover on compact and padded layouts, from 1k to 10M rows. The default is six
alternating measured trials plus a warm-up, with identical physical target
columns, resets and comparisons outside timing, and exact value/type assertions.

### Measuring changes

Measure changes with the same data and options in both builds. The
three-command benchmark compares `cinterpolate`, `csplit` and `crangejoin` with
Stata or SSC commands at 1M, 5M and 20M rows. Use
`python3 benchmarks/bench.py readme` with a saved build,
then `python3 benchmarks/bench.py summarize-readme` to check the
logs and summarize all trials. The scripts alternate execution order, use a clock
that cannot jump backward, and check every output cell outside the timed code.

`python3 benchmarks/bench.py all-commands` compares public commands on 40
mixed-type columns. Run baseline and candidate builds in B-C-C-B order, each in
a separate Stata process. The script copies the plugin and ado files for each
run and checks that every planned timing and output comparison is present.

For `cinterpolate` and `csplit`, pass the original observation selection to the
plugin. Use `skipif` only when there is no `if` condition to evaluate. Write
every value of a new output, including missing interpolation results and absent
split fields. Outputs restricted to a subset of observations must still be
initialized elsewhere.

`cdestring` converts in two plugin calls so that Stata never rewrites the new
variable. `parse` reads the strings, keeps the numbers and reports, for each
variable, the storage type `compress` would choose, the number of missing
values and the `ignore()` characters it contained. The ado then creates each
destination with its final type and `store` fills it. This replaces a
`compress` (a `recast` of a 10-million-row variable takes about 0.55 seconds,
several times the conversion), a `count if missing()` and one `count if
strpos()` per `ignore()` character. The numbers stay in the plugin between the
calls: the wrapper holds Break, calls `cdestring discard` if it cannot create a
variable, and any other plugin call frees them. `order` rewrites every row, so
the wrapper skips it when the new variables are already in place.

`csort` and `cbsample` keep no `preserve` copy of the data. Above
`c(max_preservemem)` Stata writes that copy to disk, which took 0.5 seconds per
call on 1.4 GB of data, as long as the sort itself. They hold Break with
`nobreak` until the data, sort marker and `e(sample)` agree.

`cwinsor` can read the original variables and write separate floating-point
outputs. This keeps double precision during computation and avoids repeated
Stata `recast` copies. Changes to this path must keep trimming, integer outputs
and undo of in-place changes working. Ungrouped `cwinsor` keeps its loaded columns between computing
and applying cutoffs. Stata expands each variable's two cutoffs through numeric
locals to match `winsor2` rounding; the plugin then applies them and writes the
results once. The runtime clears pending work after interruption, failure,
commit or a different command. A successful apply keeps the undo copy.

### Parallelization

1. **Check data size before parallelizing**:
   ```c
   if (nobs < MIN_OBS_PER_THREAD) {
       // Use sequential path
   }
   ```

2. **Choose OpenMP or the persistent pool**: see [Choosing OpenMP or the Thread Pool](#choosing-openmp-or-the-thread-pool).

### Memory Access

1. **Process data in cache-friendly order** (sequential access):
   ```c
   // Good: sequential access
   for (size_t i = 0; i < n; i++) {
       sum += data[i];
   }

   // Bad: strided access
   for (size_t i = 0; i < n; i++) {
       sum += data[i * stride];
   }
   ```

2. **Prefetch for indirect access**:
   ```c
   for (size_t i = 0; i < n; i++) {
       if (i + 16 < n) CTOOLS_PREFETCH(&data[order[i + 16]]);
       output[i] = data[order[i]];
   }
   ```

### Allocation and timing checks

Allocate and free as described in [Memory Management](#memory-management) and
[Check Macros](#check-macros): matching allocation and free functions (a
mismatch crashes on Windows), `CTOOLS_CHECK_ALLOC`, and `ctools_safe_malloc2/3`
for sizes from user data. Free in reverse order of allocation, and support the
`verbose` option for timing output.

---

## Quick Reference

### Common Includes

```c
#include "stplugin.h"        // Stata plugin interface
#include "ctools_types.h"    // Data structures, I/O, sorting
#include "ctools_config.h"   // Aligned alloc, prefetch, constants, thread count
#include "ctools_runtime.h"  // Error reporting, timing, lifecycle cleanup
#include "ctools_parse.h"    // Argument parsing
#include "ctools_threads.h"  // Persistent thread pool
#include "ctools_arena.h"    // Arena allocators
#include "ctools_hash.h"     // Hash tables and label utilities
#include "ctools_ols.h"      // Cholesky, dot products, collinearity
#include "ctools_matrix.h"   // Matrix multiplication, sandwich VCE
#include "ctools_hdfe_utils.h" // FE factors, singletons, DOF
```

### Typical Command Structure

```c
ST_retcode mycmd_main(const char *args)
{
    ctools_timer_init();
    int verbose = ctools_parse_bool_option(args, "verbose");

    // 1. Parse arguments (ctools_parse.h)
    // 2. Load data: ctools_data_load()
    // 3. Process data
    // 4. Store results: ctools_data_store() or ctools_store_filtered()
    // 5. Cleanup: ctools_filtered_data_free()
    // 6. Report timing if verbose

    return 0;
}
```

## Tests and installation packages

Follow the [test instructions](../../tests/README.md) to check ctools.
For timing comparisons, follow the [benchmark instructions](../performance/README.md).

### Create an installation package

`make package` prepares installation files for the current platform. The package
checker verifies that the required plugins and ado helpers are present.
Continuous integration (CI) builds packages for all four platforms and checks
the C code and required libraries. Windows plugins also need a valid signature
and timestamp, and both Mac plugins verified Developer ID signatures and
notarization; see [Windows signing](WINDOWS_SIGNING.md) and
[macOS signing](MACOS_SIGNING.md) for the credentials and GitHub configuration.
CI needs no self-hosted runners. Licensed Stata tests run separately from this
workflow.

`scripts/archive_package.py` checks the file checksums and all four plugins,
then creates `ctools-<version>.zip` using `config/release.json`. The ZIP's files
can be copied directly into a directory on Stata's ado-path. It contains the
files listed in the package, installation metadata and `BUILD_INFO.json`, which
records the version, date, source revision and file checksums.

CI saves the ZIP as a downloadable workflow artifact. Creating a GitHub Release
starts a build that attaches the ZIP after checks pass. To update plugins in
`main/build`, run **Build Plugins** manually on `main` and select
**publish_plugins**, which is off by default. That update requires successful
package checks and `main` to still point to the commit that was built. Ordinary
pushes run CI without creating releases or committing plugins.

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
`_ctools_hdfe_boot.ado` stays a package file, so its Mata is compiled only when
a bootstrap runs. Tests that call a helper directly find it in `src/ado`, which
`tests/stata/lib/validate_setup.do` puts on the adopath.

An ado wrapper prepares a Stata command's arguments, calls the plugin and
returns its results. `_ctools_load` selects the platform's plugin and checks
its identity. Each wrapper registers that plugin itself because Stata keeps
registration local to the calling ado. If the platform file is missing, the
helper may use `ctools.plugin`. If the plugin fails to load, the helper prints
the plugin name, `c(os)`, `c(machine_type)` and the path `findfile` found, then
stops with Stata's return code and message for the failed load. The plugin's `version` call
returns its protocol, an integer that `scripts/sync_release.py` stamps from
`config/release.json` into `src/ctools_version.h` and `src/ado/_ctools_load.ado`,
and so into every ado file's copy of the loader. When
the plugin reports another protocol, or none, the loader stops with r(9) before
the caller changes data or files, and asks the user to reinstall ctools and
restart Stata. Change the protocol in `config/release.json` whenever an ado-to-plugin
argument or result format changes. The `loader` case in
`tests/stata/shared/ctools_loader.do` covers mismatched, missing and damaged plugins.
The loader is not rclass and leaves the caller's `r()` in place; it returns the
plugin file and identity in the caller's locals `__ctools_plugin`,
`__ctools_plugin_version`, `__ctools_plugin_revision` and
`__ctools_plugin_protocol`. A wrapper marks its
`if` straight after `syntax`, before any helper can replace the `r()` or `e()`
results the condition names, and passes that marker to the plugin.

`_ctools_newvars.ado` checks all proposed output names before creating variables.
`_ctools_weight.ado` evaluates weight expressions into temporary variables; each
command chooses its own estimation sample. `cqreg` uses Stata's `qreg_p` for
predictions.

The estimation wrappers (`creghdfe`, `civreghdfe`, `cppmlhdfe`, `cqreg`,
`cbinscatter`) share these private helpers:

| Helper | Purpose |
|--------|---------|
| `_ctools_fvsplit` | Splits an `fvexpand` list into the terms sent to the plugin and the base/omitted placeholders. A term is a placeholder only when every `#`-component carries a `b.` or `o.` marker (`1b.a#2.b` and `0b.foreign#c.weight` are estimated). |
| `_ctools_ebv` | Builds `e(b)` and `e(V)` in Mata from the plugin's compact results: zeros for placeholders and dropped columns, `o.` names for dropped columns, optional `_cons`. The constant is read from its scalar, never through a local. |
| `_ctools_cleanup` | Drops every scalar and matrix named `__<command>_*` or `_<command>_*`. Each wrapper calls it on entry, after a plugin error and on exit. |
| `_ctools_home` | Sets a caller's local to a file name with a leading `~` read as the home directory (HOME, or USERPROFILE on Windows), as Stata's file commands read it. The import and export wrappers call it before the plugin opens the file. |
| `_ctools_lap` | Measures time since the preceding `_ctools_lap` call or the initial `_ctools_clock` call, then restarts the clock. |
| `_ctools_vce` | Classifies a `vce()` string (cluster, robust, unadjusted, ols, iid, bootstrap); which kinds a command accepts stays with the command. |
| `_ctools_hdfe_absorb` | `absorb()` terms of `creghdfe` and `civreghdfe` as reghdfe accepts them (variables, string variables, `i.`, `a#b`): marks out the sample and returns each effect's name, variables and whether `_ctools_group` must number it. Slopes, `##` and `newvar=` are refused; `cppmlhdfe` keeps its own parser for them. |
| `_ctools_hdfe_vce` | `vce()` of the three HDFE wrappers: the `_ctools_vce` kind and, for clusters, each dimension's name, variables and grouping flag (`i.`, `a#b`, strings), with the sample marked out. Call it before factor variables are expanded. Accepted kinds, dimension limits and messages stay with each command. |
| `_ctools_hdfe_dof` | `dofadjustments()` with reghdfe's abbreviations: `s(flags)`, `s(methods)` (as `e(dofmethod)`), `creghdfe`'s `s(type)` and `s(clusters)`. |
| `_ctools_hdfe_post` | The reghdfe `e()` fields `creghdfe` and `cppmlhdfe` share: `e(absvars)`, `e(extended_absvars)`, `e(N_hdfe*)`, `e(dof_table)` from the plugin's per-effect scalars, `e(df_a_initial)`, `e(df_a_redundant)`, `e(dofmethod)`, `e(vce)`/`e(vcetype)` and the cluster fields. `civreghdfe` follows ivreghdfe's conventions and posts its own. |
| `_ctools_group` | Group identifiers in place of `egen group()`: the `group` plugin command numbers a varlist's distinct values in sort order (missing keys stay missing), and `label` rebuilds `egen group(, label)`'s value label in Mata from one observation per group. `count` only counts groups. Do not call `egen` from ctools ado files. |

A wrapper that keeps a statistic between plugin calls holds it in a `tempname`
scalar, not a global name.

`partial_out_columns()` returns an error status, convergence status and iteration
count. It has two solvers behind it:

- **Coefficient space** (`src/hdfe/hdfe_coef*.c`, interface in `hdfe_coef.h`):
  two to eight categorical effects without slopes, when `S->maxiter` is at
  least `HDFE_COEF_MIN_MAXITER` (1,000). The effect with the most levels is
  eliminated from its level means; the coefficients of the others solve
  `S b = Dk' W M_B x` by dense Cholesky (about 1,000 kept levels or fewer), or
  by conjugate gradients on the distinct cells for up to 16 columns at once.
  The diagonal of `S` is the preconditioner; two effects switch to an
  approximate Cholesky factor of the graph Laplacian when 60 iterations were
  not enough, three or more to such a factor of each large kept effect's
  block of `S` (block Jacobi) when the rate over the last of 20 iterations
  says more than 60 are left and a factor fits in what those iterations would
  cost (an effect crossed at random fills in, so it keeps the diagonal);
  otherwise they go on as the diagonal alone would, to the same result.
  Three or more sweep the rows grouped by the eliminated effect: a kept
  effect with 2^17 levels or more (and the largest others once the rest pass
  2^18 levels) adds its terms through bins by block of levels rather than
  through private copies per chunk, so the additions stay within the cache
  however many levels there are. A column that reaches the rounding of its
  own size before the tolerance is solved
  again from its residuals (at most three rounds).
- **Row space** (`hdfe_solver.c`): conjugate gradients on the symmetric
  Kaczmarz sweep, reghdfe's default. It handles slopes, more than eight
  effects, small iteration limits, every call of
  `partial_out_columns_options()`, and weights whose positive values span more
  than `HDFE_COEF_WEIGHT_SPAN` (1e8). Small limits stay on the rows because
  reghdfe's `iterate()` counts its sweeps; tests pin `iterate(1)` as r(430)
  and the result after `iterate(2) abort(0)`.

The wrappers send `technique()`, `transform()`, `acceleration()` and
`preconditioner()` to the row-space iteration even at their default values
(`__creghdfe_map`, `__civreghdfe_map`, `chdfe`'s `rowspace` argument).
`cppmlhdfe` projects through `partial_out_columns()` too (`ppml_partial()`).
Its IRLS weights fall without bound for zero outcomes whose mean tends to
zero. An effect linked to the others only through such rows then has a pivot
below rounding that a coefficient solve cannot place, so the weight-span rule
sends those iterations to the row iteration. Related rules in `cppmlhdfe`,
tested on low-mobility panels in `tests/stata/commands/cppmlhdfe/`:

- The refit of eta after the loop (`ppml_refit_fixed_effects()`) projects its
  residual a second time when the weights span more than 1e4. One projection
  is accurate only relative to the whole column, so a row a million times
  lighter than the others can be left anywhere. With exact projections in the
  loop such rows end further out than with the row iteration, and a single
  refit projection moves them by several units.
- A row that `separation(mu)` flags gets weight zero for the rest of the pass,
  not the 2^-46 marker of its mean: the projection can neither use nor certify
  a positive weight that far below the others.
- The row iteration's breakdown rule (`cg_breakdown_result()`) treats a
  residual at the rounding floor as r(498) when the positive weights span more
  than 1/(128 eps), about 3.5e13, because rows that light can hide an
  unresolved effect (`support/creghdfe_numerics.do`, `native/hdfe_numerics.c`).
  Zero outcomes push the IRLS weights past that span after enough iterations,
  so a floor that ppmlhdfe accepts, reached one iteration earlier at a
  narrower span, would become r(498) (seen on the low standardized outcome of
  PPML-17, the `slopes4` panel). `cppmlhdfe` therefore sets
  `HDFE_State.floor_any_weight_span`: the floor counts as convergence at any
  span unless the user's weights alone span that range
  (`hdfe_weight_span_too_wide()`). Every other caller keeps the rule.
- The separation checks keep the row iteration where its result depends on
  it. Each first asks the coefficient solve whether there is anything to do,
  on rows of positive weight where the projection is unique, and only then
  runs the row iteration. The simplex check has a suspect only when a
  regressor, on the rows with a positive outcome, comes near the span of the
  effects and the regressors before it (`ppml_simplex_clear()`); the tableau
  that follows reads residuals on the zero rows, which depend on the
  solution the row iteration picks. The ReLU check ends at its first step
  when every fitted value of the zero-outcome rows is inside the band that
  counts as zero: `ppml_relu_screen()` takes that step from one solve of the
  regressors and the indicator together and their weighted cross products,
  and accepts it only with a margin (`PPML_RELU_SCREEN_MARGIN`); where the
  cross products cannot tell which regressors count (collinear ones), the
  same step is taken with the basis. Each later step's residual comes from
  `ppml_reference_partial()`, the row iteration: on
  quasi-separated panels the check's result depends on how inexact that
  iteration is on rows a million times lighter, and an exact solve flags one
  more observation.
  With few columns that routine runs its loops over the rows in parallel
  instead of one column per thread, with the same sums in the same order.

Before the loop, the sample is not copied when no row was dropped, each
column's scale comes from sums over fixed blocks of rows
(`ppml_column_scale()`), and the regressors projected for the collinearity
check are kept for the first iteration, which has the same weights and then
projects the working variable alone (`x_partialled_tol`).

From that pre-pass to the end of the fit the factors stay as they are and only
the IRLS weights change, so the projections share a plan (`hdfe_coef_plan` in
`hdfe_coef.h`, reached through `partial_out_columns_plan()` and
`ppml_partial_kept()`). Which rows share a level, the cells of the effects
and the layout of the sweeps depend on the levels alone: the first projection
finds them, and every later one only sums the new weights into the cells
(`hdfe_crossplan_values()`), in the order a call without a plan adds them. The
residuals are those of `partial_out_columns()` to the last bit, which
`tests/c/hdfe/hdfe_coef.c` checks call by call for every method, with
changing weights and batches, failed allocations and Break. Do not change a
plan's level arrays in place while the plan is kept: it describes the arrays it
was built from. The factors' weighted level counts, which only the row iteration
reads, are summed when a projection on the rows is about to run or the loop
ends (`ppml_projection.counts_stale`), not after every weight update.

The update of an iteration is three passes over the rows
(`ppml_irls_step_eta()`, `ppml_irls_step_means()`,
`ppml_irls_step_weights()`): the step's linear predictor; eta, the means, the
largest change of eta, the floor flag and the deviance together; the weights
and their sum. Each pass keeps the per-row arithmetic and summation order of a
separate loop per quantity, and the deviance reuses the mean computed for mu
instead of calling `exp()` again. After changing these passes, compare `e(b)`,
`e(V)`, `e(ll)` and the iteration counts with the previous build to 15 digits,
not within a tolerance.

`cppmlhdfe, verbose` reports the plugin's time by step
(`_cppmlhdfe_time_*`): load, remap, singletons, degrees of freedom, the two
separation checks (with the ReLU check's steps), starting values, the IRLS
loop split into working variable, projections, weighted least squares and
update, the final solve, the covariance and the stored results.

Both solvers are deterministic across thread counts: sums run over fixed
blocks that are combined in a fixed order. The coefficient-space module keeps
no static data and allocates with `malloc`/`calloc`/`free` only, so bootstrap
replicates may call it concurrently and the native harnesses can fail each of
its allocations (`tests/c/hdfe/hdfe_coef.c`).
`benchmarks/benchmark_hdfe_coef.c` times every method on
synthetic designs without Stata and backs the thresholds in the source.

The cross products of the estimators follow the same rule. Each kernel makes
one cache-blocked pass over the rows for all pairs of columns, in parallel
over row ranges that depend only on N, and adds the ranges in order, so an
element is the same sum at every thread count and depends only on its two
columns, the weights and N:

- `ctools_matmul_ata()`, `ctools_matmul_atb()`, `ctools_matmul_atdb()`
  (`ctools_matrix.c`): ordinary double sums. The three agree bit for bit on
  the same columns, and a product of a matrix with itself is exactly
  symmetric.
- `ctools_kahan_cross()` and `ctools_kahan_cross_weighted()` (`ctools_ols.c`):
  compensated sums with exact product errors, for `creghdfe`'s X'X and X'y,
  `civreghdfe`'s X'PzX and X'Pzy, and the meat of the robust covariance. Up to
  `CTOOLS_KAHAN_BLOCK` rows an element is exactly `kahan_dot()` of its
  columns; beyond that the blocks are summed that way and added in
  double-double.

These functions return nothing: when their scratch allocation fails they
compute the same sums column by column instead, without it. Kernels of
error-free products (`kahan_dot()`, the `dd_*` sums, `ppml_quad_dot()`) are
compiled twice on baseline x86-64, with Dekker's split product and for the FMA
instruction, and pick at run time (`CTOOLS_FMA_VARIANTS` in `ctools_ols.h`).
Both forms give the exact error of every product, so the choice changes no
result; this relies on `-ffp-contract=off`, as the rest of the numerical code
does. `tests/c/estimators/cross_products.c` holds all of this to sequential
references bit for bit.

A failed projection must return an error to Stata. The shared robust and
clustered covariance functions return 920 when an allocation or the cluster
sort fails, and 498 for invalid covariance settings; unlike the cross products,
they do not switch to another path when an allocation fails. Return matrices
only after success. The clustered meat sums each cluster's e'X in row order. It
makes one pass per regressor over the rows when there are at most a quarter as
many clusters as rows and the sums fit `CTOOLS_VCE_CLUSTER_SUMS`, and otherwise
works from observations sorted by cluster; both give the same result. Zero
residual variance produces a valid zero covariance matrix.

Sorting uses the number of workers available to OpenMP, which can differ from
the pthread count or CPU count. OpenMP loops must cover every row even when the
runtime supplies fewer threads than requested. Sorting runs with one worker
when OpenMP is disabled.

The tests under `tests/stata/shared/` and
`tests/c/sort/test_sort.py` check these behaviors. The C test
accepts `CTOOLS_TEST_OPENMP_PREFIX` to test a limited number of OpenMP workers
and `CTOOLS_SANITIZERS` (see [Testing data transfers](#testing-data-transfers)).
The Stata tests are included in the full correctness run.

## Bootstrap for the HDFE estimators

`creghdfe`, `cppmlhdfe` and `civreghdfe` offer a pairs bootstrap of the
coefficients (`vce(bootstrap)`) and of the saved fixed effects
(`fevce(bootstrap)`), and a wild bootstrap of the coefficients
(`wildbootstrap()`). `tests/stata/shared/bootstrap_conventions.do` checks the conventions of Stata's
`bootstrap` and of boottest that they follow.

### Where the code lives

| File | Role |
|------|------|
| `src/hdfe/hdfe_boot.{h,c}` | Pairs engine: resampling frame (`hdfe_boot_design`), `draws(fast)` draws, `bsample`'s draw-to-unit mapping, scheduler (`hdfe_boot_run`), accumulators, the `_bs_sum` summary, fixed-effect SEs and percentile bounds |
| `src/hdfe/hdfe_boot_stata.{h,c}` | The SPI side of the pairs engine: a chunk's draws read from the call's variables (`hdfe_boot_read_draws`) and replicate rows stored for `saving()` (`hdfe_boot_store_rows`) |
| `src/hdfe/hdfe_wild.{h,c}` | Wild engine: WCR/WCU kernels (aggregate and projected paths), score bootstrap, enumeration, p-values, test inversion |
| `src/civreghdfe/civreghdfe_wre.{h,c}` | WRE engine for the k-class estimators |
| `src/hdfe/hdfe_fe_recover.{h,c}` | Fixed-effect recovery without the SPI (creghdfe's `savefe` and the creghdfe and civreghdfe replicates) |
| `src/<cmd>/<cmd>_boot.{h,c}` | Per command: the retained model, the replicate fit, the `boot_*` and `wild_*` subcommands |
| `src/ctools_runtime.c` | Phase rules that keep the retained model between plugin calls |
| `build/_ctools_hdfe_boot.ado` | Shared ado helper: `parse`, `seed`, `uniforms`, `run`, `savefinish`, `wildparse`, `wilddraw`, `wildweights`, `wildclear` |
| `src/ado/_ctools_wild_table.ado` | The wild table of cppmlhdfe and civreghdfe, inlined into both (creghdfe keeps `_creghdfe_wild_table`) |

`hdfe_boot.c`, `hdfe_wild.c` and `civreghdfe_wre.c` take arrays and callbacks
and never call `SF_*`, so native tests compile them alone. All Stata reads and
writes (variables, scalars, matrices, messages) happen on the Stata thread in
`hdfe_boot_stata.c` and the `<cmd>_boot.c` subcommands, before or after the
engine runs. Each fit reaches its `_boot.c` only through retain and release
hooks that the command's dispatcher installs, so harnesses that compile the fit
alone still link.

### Phase protocol

The model is fitted once. The plugin keeps the fit's compact columns, weights,
levels, collinearity flags, b̂ and a frozen copy of the options the replicates
read. Later calls run the replicates on that model:

| Plugin call | Requires | Afterwards |
|-------------|----------|------------|
| `<cmd> full_regression retain` (`civreghdfe`: `iv_regression retain`) | — | phase 1, model kept |
| `boot_chunk first=# count=# total=# ...` | phase 1 | phase 1 |
| `boot_finish ...` | phase 1 | model freed |
| `wild_setup`, `wild_chunk ...` | phase 1 | phase 1 |
| `wild_finish ... [keep]` | phase 1 | freed; `keep` stays in phase 1 for the `fevce()` replicates |
| `boot_release`, or any other call | — | model freed |

- A call that requires phase 1 without it fails with r(198)
  (`ctools_command_begin`). Any nonzero return code frees the model
  (`ctools_command_finish`), and so does the cleanup function listed in
  `ctools_commands.def`.
- Order in the ado: fit with `retain`, then the wild bootstrap if requested,
  then the pairs chunks, then `boot_finish`. Then the ado posts `e()`.
  `wildbootstrap()` and `vce(bootstrap)` exclude each other; `wildbootstrap()`
  and `fevce()` share one session through `wild_finish keep`.
- **Observation count check.** `retain` records `SF_nobs()`, and every later call fails with
  r(459) when it differs. The finish call writes SE variables at the
  observation numbers stored at retain. Between calls, the ado may add
  variables (the helper adds its draw variables) but must not sort, add or drop
  observations. Only the count is checked, so a sort goes undetected.
- **Plugin registration.** Registration is local to each ado file (see
  [Shared ado helpers](#shared-ado-helpers-and-error-handling)), so
  `_ctools_hdfe_boot run` and each `_<cmd>_bs_release` call `_ctools_load` and
  register `ctools_plugin` themselves. The shared library, and with it the
  retained model, is the same for every caller.
- **Break and failure.** Break takes effect between plugin calls, so between
  chunks. On any error, Break included, the model must be released:
  - creghdfe runs `_creghdfe_impl` inside `capture noisily break`. Its failure
    path rolls back the data (`_ctools_undo` or the snapshot), clears `e()`
    and calls `_creghdfe_bs_release`, which sends `boot_release`.
  - cppmlhdfe and civreghdfe run their `_<cmd>_wild` and `_<cmd>_bootstrap`
    steps under `capture noisily`. On a nonzero `_rc` they call
    `_<cmd>_bs_release` and `_ctools_cleanup`.
  - The helper drops its draw variables before it exits with an error.

### Draws

Stata's generator is the only source of randomness. `seed()` runs `set seed`.
`e(rngstate)` is `c(rngstate)` before the first draw, and the RNG is left
advanced past the draws, as the `bootstrap` prefix leaves it. A fit without a
bootstrap takes no draw.

- **`draws(fast)`**. `_ctools_hdfe_boot seed, fast` takes two
  `runiform()` values as 31-bit halves, which `boot_chunk` receives as
  `seedhi=`/`seedlo=` at `first=0`. Replicate r seeds its own generator from
  the master seed and r (`hdfe_boot_draw_fast`) and draws the strata in order:
  n units with replacement per stratum. For observation resampling with
  fweights (`unit_freq`), it draws Multinomial(F, fw/F) by conditional
  binomials. The draws do not depend on threads or chunking, and they are not
  `bsample`'s.
- **`draws(stata)`** (default) reproduces `bsample` as the prefix calls it. Per chunk,
  `_ctools_hdfe_boot uniforms` draws in Mata, for each replicate, U uniforms
  for the draws and then U for the tie-breaks, and packs them into double
  variables `__ctools_bsu1, ...`. Value q is in variable `floor(q/_N)+1`,
  observation `mod(q,_N)+1`. `boot_chunk ... stata` maps them in C
  (`hdfe_boot_map_stata`).
  - Unit order: strata ascending. Within a stratum, units are rows in data
    order or clusters in ascending value, and a cluster that crosses strata is
    a unit in each. The cluster mapping and the observation mapping differ.
    Draws follow Stata's `int(u*n+1)` rounding.
  - Fweighted rows (observations resampled): the observation mapping runs on
    the fweight-expanded frame in the order `expand` leaves it. Within a
    stratum, the first copy of each row comes first, then each row's further
    copies, row by row. U (scalar `__<cmd>_bs_U`, set at retain) is then Σ fw.
  - `strataobs`: when strata are resampled by observation, the prefix's
    `bsample` draws U extra uniforms in each replicate where `expand` added
    rows, which happens when a stratum drew one of its units twice. Its strata
    sort check fails on `expand`'s unsorted data and it redraws an order; the
    extra draws do not change the sample. So that the final RNG state matches,
    the helper draws and discards the same uniforms in those replicates. It
    finds those replicates from the strata of two or more units that the
    plugin saves at retain (`hdfe_boot_save_dup_strata`: scalars
    `__<cmd>_bs_dupK`, `__<cmd>_bs_dupo#`, `__<cmd>_bs_dupn#`). With more than
    64 such strata, a replicate without a repeated draw has probability below
    2^-64, so the extras are always taken. The wrappers pass `strataobs` when
    `strata()` is given without `cluster()`.
  - A chunk holds at most about 1,000 variables and about 2^26 values
    (512 MB) of uniforms, but always at least one replicate; when one
    replicate needs more than 1,000 variables, the command stops with
    r(900).
- **`_bsdraws(varlist)`** (hidden, for validation) takes one variable of
  multiplicities per replicate, constant within a unit. With fweighted rows, a
  row's value is the number of its observations drawn. `r(draws)` is then
  `supplied`, and `hdfe_boot_read_draws` checks the values (r(198)).

The workers receive the same `unit_mult` array from every source.

### Replicate fits

Each command implements `hdfe_boot_model_ops`:

- `fit(model, ws, unit_mult, out)` runs on a worker thread. It must not call
  the SPI, print or write globals. All of its inputs come from the retained
  model.
  - A statistical failure goes into `out->status` (`COLLINEAR`, `EMPTY`,
    `NOCONV`, `OTHER`) and makes the replicate missing. Returning an error
    code (920) aborts the run.
  - The result must not depend on `out->threads`: use those threads only for
    column parallelism, with each column on one thread.
- `workspace_bytes` sizes a replicate in flight against the memory budget, and
  the optional `thread_bytes` sizes each extra thread. The three commands
  allocate their scratch inside `fit()`.

A replicate:

1. Keeps the drawn rows and weighs each by its multiplicity times the user's
   weight. When fweighted rows are resampled through `unit_freq`, the weight is
   the count drawn.
2. Applies the command's singleton rule, and for PPML the separation
   screening, to the drawn data. Each copy counts, as on expanded data (with
   fweights, creghdfe counts copies × fw). cppmlhdfe refits after a separation
   check removes rows, at most 10 passes.
3. Builds factors on the full-sample level codes, so its effects map back to
   full-sample levels without renumbering. Heterogeneous slopes are set up on
   the drawn rows as the fit sets them up (`creghdfe_setup_slopes` under the
   replicate weights; in cppmlhdfe the same slope arrays, centered when the
   fit centers them), from the slope variables the retained model keeps.
4. Starts warm. creghdfe and civreghdfe partial the full-sample *partialled*
   columns (M_r(x − Dα̂) = M_r x). cppmlhdfe starts its IRLS from the full
   fit's η̂.
5. Applies the fit's collinearity rules. A pattern of omitted coefficients
   that differs from the full fit's makes the replicate `COLLINEAR`, as in the
   prefix.
6. Estimates. creghdfe runs `creghdfe_ols`. cppmlhdfe runs the IRLS
   (`ppml_irls_loop`). civreghdfe applies `partial()` by FWL, then
   `ivest_fit_core` with the copy-aware S: each drawn copy is an observation,
   and under clustered GMM each drawn copy of a cluster is its own cluster.
7. With `fe`, recovers the replicate's effects (`hdfe_fe_recover`,
   `ppml_fe_minnorm`). A level is estimable when it is drawn and its
   full-sample connected set did not split. The set is over the intercept
   effects jointly, and creghdfe and civreghdfe also check consecutive pairs.
   A slope is estimable where the replicate's slope variable varies (it is
   identified within its level, so the sets concern intercepts only). d is
   the sum of the effects (slopes times their variable) on every row whose
   levels are all estimable. With civreghdfe's `partial()`, the replicate
   keeps the partialled columns' cross products before its FWL step and
   recovers their coefficients, as the fit's savefe does by FWL.

**Scheduling.** `hdfe_boot_run` runs P = `hdfe_boot_parallel()` replicates at
once:

- P = min(threads, budget / slot), with each slot holding a workspace, U ints
  and the outputs. The budget is half of physical memory.
- P < 1 stops the command with r(909) before any replicate runs.
- Replicates are taken dynamically from a window. Threads left over go to each
  replicate's column parallelism within `thread_bytes`, with nested OpenMP
  enabled for the run.
- Results fold into the accumulator in replicate order on the Stata thread,
  so sums do not depend on the schedule.
- Retain saves P as `__<cmd>_bs_par`. The helper sizes chunks as the multiple
  of P nearest 50, at most 400, and at most `c(matsize)` with `saving()`.

### Outputs

- `boot_chunk` leaves each replicate's status in `__<cmd>_bs_status`. The
  helper prints `.` for success and `x` for anything else.
- `boot_finish coef` calls `hdfe_boot_summarize`, which follows `_bs_sum`:
  - complete replicates only;
  - V about the replicate mean, or about e(b) with `mse`;
  - `b_bs`, `se`, `bias`, `z0`, and normal, percentile (`_pctile`) and
    bias-corrected intervals;
  - r(2000) with fewer than two complete replicates.

  The ado posts what Stata's `vce(bootstrap)` posts (`_<cmd>_bootstrap_post`):
  e(V) through `_ctools_ebv`, the fit's own VCE as e(V_modelbased), e(b_bs),
  e(reps), e(se), e(bias), e(z0), e(ci_*), e(boot_status) (counts by status),
  e(N_reps), e(N_misreps), e(bs_version), e(exp#), e(rngstate), e(draws),
  e(prefix), the Wald chi2 and e(vce)/e(vcetype). `estat bootstrap` and replay
  then work.
- **Fixed effects.** Welford accumulators (count, mean, M2), updated in
  replicate order, hold each level's effect and, with `dse()`, each row's d.
  The SE is sqrt(M2/(n − 1)) for n ≥ 2. `boot_finish fe` writes the SE
  variables on e(sample) (counts with `nreps`), `__<cmd>_bs_fe_table` and the
  split count.
  `fevce(bootstrap, ci)` keeps every replicate's effects as floats, L × R,
  through `hdfe_boot_acc_keep_fe` at `first=0`. Above the budget the command
  stops with r(909) and a message. The bounds use `_pctile`.
- **`saving()`.**
  1. The helper opens a `postfile` with `_r1 ... _rKb` (double) on a tempfile.
  2. `boot_chunk ... rows` stores the chunk's coefficients in
     `__<cmd>_bs_rows`, missing for failed replicates, and the helper posts
     them.
  3. After e(b) is posted, `_ctools_hdfe_boot savefinish` writes the file in
     the format of `bootstrap`'s `saving()`: one variable per e(b) term
     (zero for omitted and base terms, through `map()`), the prefix's names,
     labels and characteristics, and floats unless `double`. `bstat` reads the
     file.

### Wild bootstrap

| Command | Method | Engine | Work per call |
|---------|--------|--------|---------------|
| creghdfe | WCR, or WCU with `nonull` | `hdfe_wild_setup`/`_run` | `wild_chunk` computes each replicate's five numbers, so t*(b0) is closed-form for any b0 |
| cppmlhdfe | score bootstrap | `hdfe_wild_score_*` | `wild_chunk` stores weights; `wild_finish` runs restricted IRLS fits under H0 and at each inversion point |
| civreghdfe | WRE, or WUE with `nonull` | `civ_wre_*` | `wild_chunk` stores weights (one byte for discrete types); `wild_finish` prepares cross products and evaluates batches of b0 |

- **Paths** (creghdfe and civreghdfe, scalar `__<cmd>_wb_path`):
  - 0, nested: every absorbed effect is nested in the bootstrap clusters.
    Aggregates over the (`vce()` cluster × bootstrap cluster) groups are exact.
  - 1, projected: `fedgp(full)` with an effect that is not nested. A
    `project()` callback partials the perturbed columns on the full sample's
    factors, in batches sized by a quarter of RAM (capped at 2 GB in creghdfe
    and 4 GB in civreghdfe).
  - 2: `fedgp(partialled)`.
  - 3: the projected path forced by the hidden `_projected` on a nested design,
    for validation.
- **Weights.** `wilddraw` draws in Mata exactly as boottest's
  `MakeWildWeights` does: one C × (reps + 1) matrix (two for Webb), first
  column dropped, unit variance. The draws stay in `_ctools_wild_v`.
  `wildweights` packs 50 replicates per chunk into `__ctools_wbv#`, and
  `wildclear` drops the draws.
- **Enumeration.** Rademacher weights with C ln 2 < ln(reps) + 1e-6 (unless
  `noenumerate`) are generated in the plugin in boottest's `count_binary`
  order. The ado draws nothing, so the RNG state is unchanged.
- **Statistics.** The observed statistic is the replicate with every weight 1,
  through the same code, so v = ±1 ties with it exactly. p-values follow
  boottest's `getp` over feasible replicates. A zero se* gives NaN, which is
  counted in e(wb_misreps).
- **Inversion.** creghdfe uses `hdfe_wild_invert` (65-point grid over
  ±2z·se, widened by doubling to 1000·se, bisection to 1e-6·se). cppmlhdfe
  and civreghdfe use `hdfe_wild_invert_batch`, which evaluates points side by
  side and warm-starts chains. Bounds are the exact crossings (boottest stops
  within one replicate step). Open, disjoint and empty sets go to
  `__<cmd>_wb_cistat`. cppmlhdfe computes intervals only with `ci`.

### Validation

Each bootstrap test compares the commands with an independent reference on
the same draws:

| Test under `tests/stata/` | Reference |
|------|-----------|
| `shared/bootstrap_conventions` | Stata only: the Mata `bsample` emulation and the prefix's conventions |
| `shared/bootstrap_helpers` | `_ctools_hdfe_boot` parsing, seeds, and uniforms that reproduce `bsample` and its final RNG state |
| `commands/creghdfe/bootstrap`, `commands/cppmlhdfe/bootstrap` | `bootstrap _b:` around reghdfe or cppmlhdfe with `draws(stata)` and the same seed: summaries, N_reps, N_misreps, final RNG state |
| `commands/civreghdfe/bootstrap` | ivreghdfe on each replicate's expanded data (ivreghdfe cannot run under the prefix), with copy ids for clustered GMM2S |
| `commands/*/bootstrap_fixed_effects` | the command or reghdfe with `absorb(fe=...)` on each expanded replicate |
| `shared/wild_draws` | boottest's per-replicate statistics and p-value from the `wilddraw` weights, for every weight type and enumeration |
| `commands/*/wild_bootstrap` | boottest 4.5.5 p-values (after reghdfe/areg, after poisson with dummies, after ivreg2 with dummies), bounds through boottest's p just inside and outside, and Mata oracles where boottest cannot run |
| `commands/civreghdfe/savefe` | reghdfe and ivreghdfe saved effects |
| `shared/bootstrap_options` | `saving()` against the prefix's file and `bstat`; strata and fweighted `draws(stata)` against the prefix (and the RNG state); `_bsdraws()`; `ci` bounds against reghdfe, ppmlhdfe and civreghdfe on the same draws; slopes against reghdfe and ppmlhdfe, and the wild bootstrap against the slopes as regressors; civreghdfe `partial()` against the model without it |

`tests/stata/lib/bootstrap_reference.do` holds the oracles:

- `bsref_draws`: the prefix's draws, through `_bsref_obs` and `_bsref_clust`;
- `_bsref_wild_t` and `_bsref_wild_t2`: replicate-by-replicate WCR;
- `_bsref_wre_t`: the Mata WRE;
- `_bsref_packed`: reads the packed variables.

To run one, use `pytest tests/stata/commands/creghdfe/bootstrap.do`. Without
pytest, from the repository root in Stata, run
`do "tests/stata/commands/creghdfe/bootstrap.do"`.
`validate_setup.do` puts `build/` and `$CTOOLS_TEST_PLUGIN_DIR` on the adopath.
The references need reghdfe, ppmlhdfe, ivreghdfe, ivreg2 and boottest.

Native tests in `tests/c/hdfe/boot_engine.c` and `wild_engine.c` run through
`tests/c/hdfe/test_hdfe.py`:

- `test_bootstrap_engine_native`:
  - `bsample` fixtures generated by Stata for four designs;
  - `draws(fast)` properties and binomial moments;
  - a toy model through the scheduler, invariant to chunks and threads, with
    supplied draws, casewise drops and return codes 198, 909 and 2000;
  - percentiles.
- `test_wild_engine_native`:
  - t* against a dense computation on both paths;
  - determinism, exact ties and enumeration order;
  - inversion and the score kernel.

Both also run with OpenMP outside Windows.

### Adding the bootstrap to another estimator

1. Split the fit so that the coefficient step runs on in-memory arrays without
   the SPI, with options read into a struct on the Stata thread. Check that
   every `e()` result is bit for bit the same before and after the change.
2. Write `<cmd>_boot.{h,c}`:
   - a source struct that the fit hands to the retain hook;
   - a retain function that copies the columns, records `SF_nobs()`, builds
     the frame in `bsample`'s unit order (`unit_freq` for fweighted rows) and
     saves `__<cmd>_bs_U`, `_S` and `_par`;
   - the hooks, installed from the dispatcher, with release called from the
     command's cleanup function.
3. Implement `hdfe_boot_model_ops` under the worker rules above, with statuses
   for failed replicates.
4. Add `boot_chunk`, `boot_finish` and `boot_release` (and `wild_*`). Each
   starts with the nobs check and uses `hdfe_boot_read_draws` and
   `hdfe_boot_store_rows`. Name the matrices `__<cmd>_bs_*` so that
   `_ctools_hdfe_boot run` finds them.
5. Add the command's phase rules to `ctools_command_begin`.
6. In the ado:
   - parse with `_ctools_hdfe_boot parse`;
   - mark out and number the cluster and strata variables (`_ctools_hdfe_vce`,
     `_ctools_group`);
   - add `retain`;
   - call `_ctools_hdfe_boot run, cmd(<cmd>)`, with `strataobs` when it
     applies;
   - size the result matrices and call `boot_finish`;
   - post `e()` as `_creghdfe_bootstrap_post` does and call `savefinish`;
   - release the model in the wrapper's failure path.
7. Add a `bootstrap_reference.do` case against the prefix or an expanded-data
   oracle with `draws(stata)`. Update the seeds check, option evidence, help
   files and command pages. When the plugin's argument format changes, change
   the protocol in `config/release.json`.

## Interpolation, splitting, and interval joins

`cinterpolate` sorts observation indices once, preserving the order of ties, then
scans each group. Linear mode preserves `ipolate` arithmetic and optional
endpoint extrapolation. Cubic mode averages ties, maintains a rolling window
of four distinct anchors, and evaluates a Lagrange polynomial only in the
middle interval. Gaps without two anchors on each side remain missing;
`cubic epolate` is rejected. Ratio products avoid cubing large x differences.
The cubic scan needs only four anchor indices per worker, with no extra
per-observation allocation. `tests/stata/commands/cinterpolate/parity.do` checks known
polynomials, edge cases, grouped results, and SSC `cipolate` comparisons on
unique x values (install SSC `cipolate` to run these comparisons). `csplit`
first determines output sizes, then writes temporary variables. `crangejoin` keeps the using columns, finds matches, checks output
counts and writes the expanded dataset. `csplit` and `crangejoin` register
cleanup functions with `ctools_runtime` because they make multiple plugin calls;
their ado wrappers clear retained data after errors.

All three command tests run under pytest. Tests of `crangejoin`
against SSC `rangejoin` require version 1.1.3 and `rangestat`. Using `crangejoin`
itself requires neither package. Run
`pytest -k test_newcommands_native` to test the C
functions with UndefinedBehaviorSanitizer and simulate each allocation failure.
Set `CTOOLS_SANITIZERS=address,undefined` to add AddressSanitizer; Linux CI uses
both. `benchmarks/commands.do` measures complete
commands and compares their results.

The shared stable-sort function uses radix sorting for large numeric inputs,
parallel merge sorting for string or mixed inputs, and skips sorting data already
in order. It preserves extended missing values and the order of ties. Check it
with `pytest -k test_order_parallel`. On macOS, set
`CTOOLS_LIBOMP_PREFIX` to the OpenMP installation directory; Linux uses
`-fopenmp`.

`pytest -k test_split_tokens_native` checks in-place
string storage, using test substitutes for SPI and allocation functions. It also
accepts `CTOOLS_SANITIZERS`. The command's tests under `tests/stata/commands/`
compare results with the original Stata or community commands; run it through
`pytest tests/stata` to capture errors.

For repeated timings, use `python3 benchmarks/bench.py commands` and
`python3 benchmarks/bench.py summarize-commands`.
They run saved baseline and candidate plugins in separate processes and use a
clock that cannot jump backward.

## Geodetic nearest neighbors and distances (cgeonear)

`cgeonear` (`src/cgeonear/`) reproduces two of Robert Picard's commands:
`geonear` when it is given a using file (or `neighbors()`), and `geodist`
when it is given four coordinates. The wrapper picks the form with one
`syntax` call before either form parses its own options. The files:

| File | Purpose |
|------|---------|
| `cgeo_math.h/c` | The haversine and Vincenty formulas, and the math functions Stata uses |
| `cgeonear_tree.h/c` | Balanced k-d tree over the neighbor locations in three dimensions |
| `cgeonear_search.h/c` | The search of every base location; no SPI calls |
| `cgeonear_locs.c` | Base and neighbor locations as `geonear_prep_locations` makes them |
| `cgeonear_impl.c` | The plugin calls of the nearest-neighbor form |
| `cgeonear_dist.c` | The distance form (`cgeonear dist vars` and `cgeonear dist scalar`) |

`cgeonear` makes three or four plugin calls:

- `base`, in the master data: one location per identifier, in identifier
  order, and each observation's location.
- `using`, in a frame holding the three neighbor variables (on Stata 14 and
  15, in place of the preserved master).
- `compute`: in wide form, writes the new variables for every observation and
  frees everything; in long form, keeps the pairs.
- `store` (long form only): writes the pairs into a dataset the ado has set up
  with that many observations. The ado sorts it by baseid, distance and nborid
  while it has 0 observations, so that `set obs` keeps the sort marker.

`clear` frees what is held, and the runtime rejects calls out of order. Base locations come
first so that `geonear`'s errors come in its order (base data, then the file,
then the neighbor data, then r(2001)). The distance form keeps nothing
between calls; its scalars and macros are named `__cgeonear_d*` and
`cgeonear_d*`.

**Distances to the last digit.** The kernels repeat `geonear`'s and
`geodist`'s Stata expressions operation by operation, which needs three facts
about Stata, measured on StataNow 19.5 for Windows:

- Division binds tighter than multiplication: `a*b/c` is `a*(b/c)`, `a*b*c/d`
  is `(a*b)*(c/d)`, and `a*b/c/d` is `a*((b/c)/d)`. `x^2` is `x*x`.
- `tan(x)` is `sin(x)/cos(x)` and `asin(y)` is `atan(y/sqrt(1-y*y))`.
- `sin()`, `cos()` and `atan2()` are those of the Universal C Runtime
  (`ucrtbase.dll`), whose results differ from MinGW's in the last bit for 3%
  (sin, cos) to 33% (tan) of arguments; `atan()` is MinGW's (UCRT's differs in
  0.1%). `cgeo_math_init()` resolves the UCRT functions at run time.
  `atan2()` still differs from Stata's in 7 of 100,000 arguments.

Elsewhere the plugin and Stata share the system math library. Missing
coordinates, divisions by zero and Vincenty failures give the missing values
Stata would give: the kernels branch where Stata's expression would be missing
and `geodist` would replace it (both points on the equator), and report
non-convergence through a status. `geodist` without variables counts its
iterations one more than it runs them and reports a failure when it converges
on its last pass; the distance form reproduces both.

**The search.** Every point is placed on the unit sphere (great-circle
distances) or at its earth-centred position in km (the ellipsoid). A chord is
never longer than the surface path between its ends, so a chord bound from the
k-th nearest exact distance found so far keeps every neighbor that can still
be nearer. The bound (`chord_bound2()`) has margins for rounding and for
Vincenty's sub-millimetre error, and nothing is pruned beyond 15,000 km.
Points that pass the bound get their exact distance; candidates are ranked by
exact distance, then by location number (the rank of the identifier). The
result equals a comparison of every base with every neighbor, and so equals
`geonear`'s, whose regions also keep every neighbor that could be nearer. Long
form keeps the first `nearcount()` ranked candidates or every candidate within
`within()`, whichever is longer, then cuts at `limit()`. `within()` defaults to
0, so a neighbor at the same place is always included.

Bases are searched in parallel in the order of a Morton curve (consecutive
searches then share the tree's nodes in cache), each with its own heap and
candidate list; results are written by base, so they do not depend on the
thread count. The tree is built by median splits on the dimension of the
largest extent (Hoare partitioning, so runs of co-located points split
evenly), in OpenMP tasks above 65,536 points per node.

**Tests.** `tests/c/commands/cgeonear_paths.c` compares the search with
brute force (the same exact distances, every neighbor) for both models and
forms, `nearcount()`, `within()` (also 0), `limit()`, `ignoreself`,
co-located points, grids with many equal distances, the poles and the date
line, trees built in parallel and one or four threads, and pins the kernels
to `geodist`'s results. `tests/stata/commands/cgeonear/` compares the two
forms with `geonear` and `geodist` in its cases `cgeonear` and
`cgeonear_dist` (results, metadata, sort order, return codes, `e(sample)`,
messages); `tests/options.py` has a differential case for every option.

## SQL through DuckDB (csql)

`csql` (`src/csql/`) runs SQL in DuckDB. ctools does not link DuckDB: the
plugin opens the official shared library by its full path at run time and
resolves the C API functions listed in `csql_api.h` (`CSQL_API_FUNCTIONS`;
optional ones may be missing in older releases). Types come from DuckDB's
header, vendored as `src/vendor/duckdb/duckdb.h`. The plugin stays a C build,
every other command works without DuckDB, and users can point `library()` at
another release. `csql, install` downloads the release archive the ado pins
(URL and SHA-256 in `_csql_release`), and `csql install` in the plugin checks
the checksum, unpacks the library from the `.tar.gz` with libdeflate and moves
it into place (`csql_install.c`).

The first call of a Stata session opens an in-memory database, the session,
and registers the table functions; the database stays open between calls
until `csql, close` (`csql_impl.c`). Each call sets the session's threads
(and, for the call only, `memory()`), attaches `database()` for the call and
makes it the default (`USE`, then `DETACH` at the end), creates the views
`stata`, `stata_n` and `data` (or drops the ones it has no data for), splits
the script with `duckdb_extract_statements`, runs every statement and sends the
rows of the last one to their destination. Between calls DuckDB's workers wait
idle; nothing of the data in memory or of a `.dta` file is kept, and the
table functions read `csql_ctx g_ctx`, which every call fills anew. A call
that fails rolls back an open transaction; a session DuckDB invalidated, or
one that no longer answers after Break, is closed. Loading another library
closes the session first (its handles belong to the old library's functions).

- **Execution.** Statements run as pending results: the Stata thread executes
  DuckDB tasks one at a time and, between them, polls Break
  (`ctools_cancel_requested`, then `duckdb_interrupt`) and serves strL reads.
- **Tables.** `__csql_stata()` (the data in memory, `csql_stata_scan.c`) and
  `read_dta()` with a replacement scan for `FROM 'file.dta'`
  (`csql_dta_scan.c`, formats 113–119, either byte order, file mapped into
  memory) share `csql_scan.c`. Both push projections down. The ado describes
  the data in memory (types, formats, labels) in a file the plugin reads
  (`csql_meta.c`), because the SPI does not report them. Worker threads read
  numeric and `str#` values through the SPI; strL values are read on the Stata
  thread, which serves the workers' requests.
- **Row order.** With `preserve_insertion_order` (DuckDB's default), a plain
  `SELECT`, filter or join reads a source that reports no batch order on one
  thread, and the C API has no way to report one. When only one DuckDB thread
  reads a scan, the scan decodes 32 chunks ahead on a private
  `ctools_persistent_pool` (created by the call, destroyed when it ends);
  OpenMP is not used on DuckDB's threads, whose thread teams would outlive
  the call. This made a filtered 20M-row `.dta` read 4–5 times faster.
  Strings from a mapped `.dta` point into the mapping, which outlives the query.
- **Results.** Loads and `.dta` files use a materialized result, read chunk by
  chunk through `duckdb_result_get_chunk` so that DuckDB's copy is the only one;
  listings stream and keep only the rows shown. One parallel pass measures each
  column (integer range, longest string, NUL bytes) and fixes the Stata type,
  then `ctools_dta_write`'s producer interface pulls row groups of chunks on its
  worker threads (`csql_result.c`), and the ado runs `use`. Parquet, CSV and
  JSON results go through `COPY (<last statement>) TO ...`. Columns of types
  csql does not store are cast to `VARCHAR` by wrapping the last statement,
  which `csql_sql_last_statement` finds with the parser's quoting rules.
- **Metadata.** A result column takes the variable label, format and value
  label of a source variable whose SQL name it has, from the first source the
  statements bound, then from the frames copied in.
- **Storing into the data (`generate`, `replace`).** `stata_n` is
  `__csql_stata(obs := true)`, whose first column is `_n` (the scan's `lead`
  shifts the strL columns read on the Stata thread). The run keeps the last
  statement's materialized result in the session, checks `_n` (a whole number
  from 1 to `_N`, each at most once: an atomic bitmap over observations),
  decides the target types (new: as for a load; existing: promoted, never
  demoted) and writes a plan (`N`, `T` and `L` records in the meta file's
  field format). The ado's `_csql_plan` defines the value labels
  (`st_vlmodify`), adds the variables (`st_addvar`, unfilled when every
  observation gets a value; `append` would clear the sort order) and recasts
  promoted ones; `csql store` then stores every chunk on its own thread
  (`safestore`/`sstore`). The SPI cannot write strL, so strL values go to a
  file that `_csql_strls` stores with `st_sstore`. A replaced sort variable
  clears the sort order (a change Stata sees on observation 1, then put back),
  as `replace` would.
- **Frames.** The ado finds `frames.<name>` in the SQL (`_csql_frames_used`,
  Stata 16 and later) and, under `frame <name>:`, has `csql frame` copy each
  other frame into table `frames.main.<name>` of an attached in-memory
  catalog (the SPI reads only the current frame); `frames.<current frame>` is
  a view of `__csql_stata()`. The run drops the copies when it ends, and
  `csql discard` drops them after an error in the ado.

- **Selection.** `csql varlist if in` passes all variables, with `if` a
  marksample variable, to the plugin; `ctx->stata_cols` (the varlist) and
  `ctx->stata_obs` (the observations `SF_ifobs` selects) shape the table
  `stata`, whose row r reads observation `stata_obs[r]`.
- **Descriptions.** The ado's description of the data adds every value label
  in memory, the data label (`D`) and characteristics (`C`); the .dta reader
  parses the data label and characteristics too, and `stata_vars`,
  `stata_labels` and `stata_chars` (`csql_info.c`) list them. A result takes
  the data label and `_dta` characteristics of the first source read
  (`first_source`) and each column's characteristics from its source variable
  (`res_col.vsrc`); `_dta[csql_query]` is the last statement only.
  `csql_parquet_kv` writes the description into a Parquet `COPY` as
  `KV_METADATA` in parqit's keys; `load_parquet_meta` reads those keys
  (`parquet_kv_metadata`, the first file of a `glob`) from the Parquet files
  named in the script's string literals or the using file into sources in
  `ctx->files` (`csql_meta_parquet.c`, `csql_json.c`). Remote paths are
  skipped.
- **COPY to .dta.** A statement `COPY ... TO 'x.dta'` (or `FORMAT dta`) is
  found by `csql_sql_statements`/`csql_sql_copy` (the same lexer as the
  splitter) and written by csql's .dta path; `PARTITION_BY` makes a temporary
  table, its distinct values, and one `SELECT * EXCLUDE (...) WHERE ...` per
  folder `col=value`. `saving(x.dta, partition())` builds such a statement.
- **Parameters, first row, matrix.** `args()` values (a file the ado's
  `_csql_args` writes) are bound to every statement's parameters
  (`duckdb_nparams`); statements with parameters skip the cast wrapper, whose
  column types are not known before binding. The first row goes to
  `__csql_v<j>`/`_csql_t<j>` for `r()`, `scalar()` and `local()`;
  `matrix()` is an output mode writing doubles that `_csql_matrix` reads.
- **Stata functions, periods, progress, explain.** `csql_stata_fn.c` registers
  scalar function sets (dates exact; distributions by incomplete gamma/beta
  and safeguarded Newton, agreeing with Stata to about 1e-13). `%tm`, `%tq`,
  `%th`, `%tw` variables map to `DATE` (`CSQL_MAP_DATE_M`...); a `DATE` column
  whose source has such a format stores the period (`res_col.period`).
  `csql_execute` polls `duckdb_query_progress` (the connection sets
  `enable_progress_bar`; the database config does not take it) every five
  seconds. `explain` runs `EXPLAIN ANALYZE` and lists the plan text.

The tests are in `tests/stata/commands/csql/`; they are skipped where no DuckDB library is
found (set `CSQL_DUCKDB` to the library file to run it).

## Maintaining shared code

The estimator `*_input` files read ado scalars into C configuration structures.
The `*_result` files write the completed matrices and other results back to
Stata; they use the estimator's memory without freeing it or recomputing estimates.
PPML functions receive read-only options as explicit arguments.

When moving numerical code, preserve the order of arithmetic, thresholds,
precision and covariance formulas. The OLS and quantile-regression headers
specify matrix layouts and which functions modify their inputs. Share a
triangular solve through `ctools_linalg.h` only when the callers' substitutions
are identical.

`_ctools_clock` returns a timestamp in a caller's local macro and preserves
`r()`. It uses a clock that cannot jump backward. Ado wrappers store their timing
totals in local macros, leaving Stata's numbered timers available to users.
Use this helper for new ado timing. Keep `_ctools_load`, `_ctools_newvars` and
`_ctools_weight` consistent with each caller's variable scope and sample selection.

C column indices, group positions and permutations start at zero. SPI variable
indices and observation numbers start at one. Numeric indices refer to positions
in the plugin varlist. Use shared data-transfer functions or `SD_SAFEMODE` for
direct SPI calls: `SD_FASTMODE` writes can use different indices and overwrite
other inputs. Keep these behaviors when changing the shared helpers:
`ctools_group_ranges` uses exact numeric equality, distinguishes extended
missing values and treats a NULL string as empty, and `ctools_rng` keeps the
seeded sequence and the order of draws.

See [C tests](../../tests/README.md) for shared helpers and tests that
include source files directly to simulate allocation failures. See
[generated import tables](../../tools/generation/README.md) for updating generated
files, and [code style](STYLE.md) for formatting conventions.

## Repository conventions

Build from the repository root with `make`. `make check` checks dependencies;
`make clean` removes compiled files.

Edit Stata ado and help files in `build/`, the directory used for installation.
Shared ado helpers are the exception: edit them in `src/ado/` and run
`scripts/sync_release.py`, which inlines them into `build/` (see
[Shared ado helpers](#shared-ado-helpers-and-error-handling)).
ctools' C commands live in `src/<command>/`; shared fixed-effects and file-format
code lives in `src/hdfe/`, `src/formats/` and `src/io/`. Bundled libraries live
in `src/vendor/`, with compiler settings applied only to those libraries. Keep
Stata's SDK files `src/stplugin.c/h` unchanged.

Set the release version, date, minimum Stata version and ado/plugin protocol in
`config/release.json`. Run `python3 scripts/sync_release.py`, then run it with `--check`. Commit the
updated package files together. The script also copies `LICENSE` and
`docs/licenses/THIRD_PARTY_NOTICES` into `build/` and writes both texts into
`build/ctools_licenses.sthlp`, which `net install` installs (the plain files are
ancillary). Every `src/vendor/*/LICENSE` or `COPYING` must appear in the notices;
`pytest tests/repo` enforces it. Rebuild the plugin to update
its embedded version.

Keep tracked documentation about current behavior. Investigation reports go in
ignored `reports/` subdirectories with dated filenames. Logs, temporary do-files
and generated data go in `temp/`. Tracked documentation and source comments
should link to files available in a clean clone.

`docs/benchmarks/` holds the results regenerated by
`benchmarks/profiles.do` and
`python3 benchmarks/bench.py hdfe --write-doc`. To add results
there, provide a script that regenerates them at fixed paths, link them from a
tracked document and add the paths to the documentation-tree check. When a
measurement supports a threshold in the code, explain the relevant numbers and
name the script that reproduces them beside that threshold.

## Counting values and transforming fixed effects

`cdistinct` uses `src/cdistinct/cdistinct_impl.c`. Its ado wrapper marks the
sample and formats the count table. C counts exact distinct combinations
without changing Stata data or observation order.

`cdistinct` loads only selected keys, without a copied sample column or an
initial permutation. It counts sorted inputs in one pass. Other inputs use an
open-addressed hash table, with exact row comparisons for matching hashes and
normalized signed zero. The table stops growing at 4,096 slots (64 KiB), then
falls back to the shared radix/merge sorter. This bounds memory used by the
hashing attempt when most values are unique. The workload in
`benchmarks/cdistinct.do` compares ordered, numeric, string, mixed,
and restricted samples against a separate frozen build.

`chdfe` parses factor/time-series syntax in ado and uses C group IDs for
absorbed categories. Its C adapter builds a local `HDFE_State`, removes
singletons, prepares weights and slopes, computes absorbed degrees of freedom,
and calls the shared projection routines. Intercepts and slopes are separate
factors; slopes paired with an intercept are centered within their category.
Weights, slopes, and projection inputs are rescaled by powers of two to keep
squared norms in range; residuals are returned in the original units.
Projection columns are processed in pools. The default calls
`partial_out_columns()`, as `creghdfe` does (coefficient space for categorical
effects, the symmetric Kaczmarz/conjugate-gradient iteration otherwise);
`transform()` and `acceleration()` go through `partial_out_columns_options()`.

Each call frees its C allocations before returning. Result variables are
added only after all projections succeed. With `clear`, the original dataset is
retained until the replacement dataset is ready. `tests/stata/commands/cdistinct/parity.do` and
`tests/stata/commands/chdfe/parity.do` compare results with the reference commands and check outputs and error codes.

## Reshaping

`creshape` (`src/creshape/`) replaces the whole dataset, like `cmerge` and
`crangejoin`, but its result has other variables as well as other
observations. The SPI moves values only, so the variables' descriptions
travel through a `.dta` file without observations.

### Plugin calls

| Call | Requires | Does | Afterwards |
|------|----------|------|------------|
| `creshape plan long\|wide string=# report=# xilist=# maxvar=# verbose=#` | — | Stages every variable of every observation (`ctools_rowstage`), reads the request from the ado's locals (`__creshape_vars`, `_i`, `_j`, `_jv`, `_xij`, `_xi`, `_atwl`), checks it and plans the result; returns `__creshape_N`, `__creshape_k`, or `__creshape_fallback` when the ado must run `reshape` (strL, strings too wide to stage) | phase 1 |
| `creshape schema` | phase 1 | Reads the template the ado saved (`__creshape_template`) and writes the result's description (`__creshape_schema`) | phase 2 |
| `creshape store` | phase 2 | Fills the result, prints reshape's summary table, frees the staged copy | phase 3, nothing kept |
| `creshape restore` | any phase | Writes the staged observations back in order (after the ado loaded the template and `set obs`) | freed |
| `creshape clear` | — | Frees everything | freed |

Between `plan` and a successful `store` the staged copy is the only copy of
the user's observations. `ctools_command_finish()` frees a command's state on
any nonzero return code, so `schema` and `store` report a failure in the local
`__creshape_rc` and return zero; the ado then loads the template again, sets
the observations and calls `restore`. `plan` fails with an ordinary return
code: nothing has changed yet. The wrapper holds Break (`nobreak`) from `plan`
to the end.

### The ado's part

```stata
unab __creshape_vars : *
_ctools_strw `__creshape_vars'
plugin call ctools_plugin `__creshape_vars', "creshape plan ..."
drop in 1/l                                        // 1 ms on 2M x 34
save `"`__creshape_template'"', emptyok orphans    // the description; orphans keeps unattached labels
plugin call ctools_plugin, "creshape schema"
use `"`__creshape_schema'"', clear                 // 4 ms for 2,000 variables
set obs `__creshape_N'                             // 0.04 s for 20M observations
plugin call ctools_plugin *, "creshape store"
```

The settings (`_dta[ReS_i]`, `_dta[ReS_j]`, `_dta[ReS_jv]`, `_dta[ReS_Xij]`,
`_dta[ReS_atwl]`, `_dta[ReS_str]`, `_dta[Res_Xi]`) are reshape's own
characteristics. The basic syntax sets them through `reshape clear`,
`reshape i`, `reshape j` and `reshape xij`, as `reshape` does. Subcommands
that only declare, show or clear them are passed to `reshape`, as are data
declared in Stata 10 syntax (`_dta[ReS_ver]` is `v.1`). The measurements above and below are from StataNow 19.5 MP on a
Ryzen 9 9950X under Windows 11 (November 26, 2026).

### Files

| File | Role |
|------|------|
| `creshape_impl.c` | The plugin calls, the state and its lifetime, messages of refused requests, the summary table |
| `creshape_names.c` | Names and `j` values as text (no Stata calls): `real()` of what a name can hold, numbers as Stata writes them in a macro, valid names, the name table |
| `creshape_plan.c` | The request from the ado's locals; for `long`, the `j` values from the names, each stub's variables and their string/numeric agreement; the xi variables; the result's variable list with name checks |
| `creshape_keys.c` | Everything that reads the staged rows: order by `i` (and `j`), uniqueness, the `j` values in long data, groups of `i`, the row of each (group, value) cell, constant xi variables |
| `creshape_schema.c` | The result's description from the template: types, formats, labels, characteristics, notes, the labels reshape sets aside for a round trip, the summary characteristics, the sort list |
| `creshape_store.c` | The parallel writers for long and wide results |
| `formats/ctools_dta_schema.{h,c}` | Read a format 118/119 file's description, edit it, write it with no observations; fields are copied byte for byte and value labels stay in their file encoding |

### Facts the design relies on

- **A sort marker without a sort.** `use` of a file without observations
  takes the file's sort list, `set obs` from zero observations keeps it, and
  SPI stores do not clear it. The description names the result as sorted by
  `i` (and `j`), and the store writes the observations in that order, so Stata
  never sorts or verifies: `sort` on 20M already sorted observations takes
  0.29 s, more than the whole of `creshape`. The order must therefore be
  exactly Stata's (numbers as doubles with the missing values last in their
  order, strings by their bytes); `creshape_order_rows()` uses the shared
  sorter, and the suite sorts each result again and compares the order.
- **Data in order are not sorted.** One parallel pass compares neighbouring
  rows. For long data the same pass (`keys_scan_j`) collects the `j` values in
  per-thread sets, checks them, and flags where `i` changes; the sorter runs
  only if a row is out of order.
- **Wide results.** `creshape_wide_groups()` gathers the group starts from the
  flags (each thread its share, laid end to end) and fills one cell per group
  and `j` value with the staged row that holds it. Groups are contiguous in
  the order, so threads write disjoint cells; the same loop compares each
  row's xi variables with the first row of its group.
- **Stores.** As in `ctools_rowstage.c`, each thread owns a range of result
  observations and writes every variable of a tile of them (about 64 KiB of
  records) before the next tile; a tile gathers and prefetches its source
  rows first.
- **`SF_error` prints SMCL literally; `SF_display` reads it.** Error text goes
  through `SF_error` so that it shows under `quietly`, and is turned into
  plain, wrapped lines first (`creshape_error_text()`). Neither function may
  be given a string that starts with a newline or holds one before its end:
  Stata then prints blank lines without end. One line per call.
- **What a variable of the result inherits** was measured against `reshape`
  with `favor(speed)`, StataNow's default; `creshape_schema.c` lists the
  rules at its top. Two of them are easy to miss: the notes of a stub's wide
  variables are gathered each text once and renumbered, and `label values`
  widens a display format to the longest label (in bytes), which reshape
  applies to the new `j`.
- **Differences** from `reshape` are listed in
  [the command guide](../commands/creshape.md#differences-from-reshape).

### Validation

`$CTOOLS_creshape_fault` fails the wrapper after the observations are dropped
(`template`), after the description is written (`schema`) or after the new
form is loaded and sized (`store`); `tests/stata/commands/creshape/` checks with
`_ctools_rb_case` that the data come back exactly, and compares `creshape`
with `reshape` in both directions on labelled, random and large datasets.
`tests/stata/shared/plugin_contracts.do` checks that `schema` and `store` are refused
without a plan and that `clear` can be repeated.
