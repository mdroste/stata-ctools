# Runtime and shared APIs

[Developer guide](README.md) · [Style](STYLE.md)

This page covers what every command shares inside the plugin: how a call runs,
Break, data transfer between Stata and C, sorting, threads, arguments and
memory. [Recovery after an error or Break](RECOVERY.md) covers how a command
puts the data, `e(sample)` and output files back when it fails.

The headers document types, flags and signatures. This page says which function
to choose and what goes wrong when a rule is broken.

- [How a plugin call runs](#how-a-plugin-call-runs)
- [Shared modules](#shared-modules)
- [Data in C memory](#data-in-c-memory)
- [Loading data](#loading-data)
- [Storing data](#storing-data)
- [Moving whole observations](#moving-whole-observations)
- [Writing files](#writing-files)
- [Testing data transfers](#testing-data-transfers)
- [Sorting](#sorting)
- [Threads](#threads)
- [Arguments](#arguments)
- [Errors and timing](#errors-and-timing)
- [Memory management](#memory-management)

## How a plugin call runs

`stata_call()` in `src/ctools_plugin.c`:

1. Answers `version` and `clock` queries at once.
2. Waits until the previous command's memory is freed, resets the thread limit
   and answers thread-setting queries (`threads_info`, `threads_save`).
3. Applies a leading `threads(#)` or the session setting, and finds the command
   in [`src/ctools_commands.def`](../../src/ctools_commands.def).
4. Calls `ctools_command_begin()`, which checks that this step may follow the
   last one and frees retained data that must not survive.
5. Runs the command's function with Break polling on.
6. Calls `ctools_command_finish(rc)`.
7. Frees memory the command queued and stops the worker threads, on a helper
   thread if anything was queued.

The queries of steps 1 and 2 leave retained data and a running fit alone.

`ctools_commands.def` lists each command, its owner, the C function that runs
it and the function that frees its retained data. Internal calls and other
names used by the ado code are listed too.
`python3 scripts/sync_architecture.py --check` compares it with the generated
[command inventory](COMMAND_INVENTORY.md).

### Commands with several plugin calls

A command that keeps data between calls needs an owner value of its own, a
cleanup function and a case in `ctools_command_begin()`. The case says which
phase a step requires, which phase it leaves and whether it keeps data without
requiring a phase. Names with the same owner share their phases.

- A step without its phase returns r(198) and frees the data.
- Any nonzero return code frees the data. So does any call by another owner. An
  undo copy does not survive either; see the [recovery rules](RECOVERY.md#rules).
- A cleanup function must be safe to call twice and before anything was
  allocated.

`test_contracts_native` (`tests/c/host/contracts.c`) checks the sequences. Add
yours there.

State stays with its owner. Each regression command holds its own fixed-effects
state and passes it to the shared solver as an argument, and `cio` hands its
dataset to the functions that read it as a pointer.

### Finishing a fit while Stata posts e(sample)

`ereturn post, esample()` reads every observation in turn, about 6.5 ms per
million. An estimation command can finish computing meanwhile.
`src/ctools_async.h` provides this for `creghdfe` (`fitstart`, `fitfinish`).
`cregress`, `clogistic` and `cprobit` have a simpler split of their own: they
load on Stata's thread, then compute on another thread that never calls Stata.

- `ctools_async_run()`, in the first call, runs the fit on a thread of its own.
  Until the fit calls `ctools_async_detach()`, Stata's thread answers its calls
  to Stata.
- The fit detaches once its sample is final and the marker is written. The call
  returns, and the ado posts `e(sample)` with placeholder `e(b)` and `e(V)` of
  the final size.
- After that the fit must not touch the data. Its messages, scalars, matrices
  and macros are kept, and `ctools_async_finish()` writes them in order in the
  second call. Any other call to Stata waits for the second call, which loses
  the overlap; `ctools_async_stalls()` counts these. The ado then reposts
  `e(b)` and `e(V)`.
- Any plugin call that goes through the lifecycle, other than the second one,
  stops and drops the fit (`ctools_async_drop()`). An error after the detach
  leaves no results.
- The fit keeps the first call's thread count
  (`ctools_set_thread_max_threads()`) and queues its releases for the second
  call. The global thread pool stays alive while it runs.

`test_async_job_native` checks the routing, the order of the kept writes, a
stall and a drop.

### Break

Only the thread that runs the plugin call can ask Stata whether the user
pressed Break. `ctools_cancel_requested()` (`src/ctools_cancel.h`) asks when
that thread calls it; on any other thread it reads a flag.

- Call it between units of work that take milliseconds, not once per row.
- In a long OpenMP region the calling thread may finish its share first and wait
  at the barrier, and then nobody asks Stata. End such a region with a `nowait`
  loop followed by `ctools_cancel_wait(&team)`, with a zero-initialized counter
  for each team. The calling thread then asks about once a millisecond until all
  workers arrive.
- Return `STATA_ERR_CANCELLED`, which `ctools_stata_rc()` turns into r(1). A
  data access that returns 1 also means Break: convert it with
  `ctools_spi_status()`, or the user sees a read or write error instead.

### Returning memory after the call

Freeing the large blocks of a fit takes tens of milliseconds on Windows. In its
final cleanup, a command can hand blocks to `ctools_release_later()`,
`ctools_release_later_aligned()` or `ctools_release_later_call()`
(`src/ctools_release.h`). A helper thread frees them while Stata goes on, and the
next plugin call waits for it. `ctools_filtered_data_release()` and
`ctools_rowstage_release()` do this for whole results. A queued block stays
allocated until the call returns, so free scratch memory directly while the
command runs.

## Shared modules

New code includes only the headers it uses. `ctools_types.h` is an umbrella for
older code.

| Module in `src/` | Purpose |
| --- | --- |
| `ctools_plugin.c`, `ctools_commands.def` | Dispatcher and command list |
| `ctools_runtime.h` | Phases, messages, clock |
| `ctools_async.h`, `ctools_cancel.h`, `ctools_release.h` | Overlapped fits, Break, returning memory |
| `ctools_data.h`, `ctools_data_io.h` | Columns in C memory; loads and stores |
| `ctools_data_plan.c`, `ctools_data_io.c`, `ctools_data_store.c`, `ctools_transport.c`, `ctools_transport_internal.h` | Selection, loads, stores, checks and thresholds behind that API |
| `ctools_rowstage.h` | Whole observations |
| `ctools_sample.h` | An `if` that depends on the state of the dataset, evaluated before the wrapper adds a variable (`cencode`, `cdecode`) |
| `ctools_text.h` | Text for CSV and Excel exports, with length and format checks |
| `ctools_spi.h` | Scalar and matrix writes that report errors |
| `ctools_config.h`, `ctools_alloc.h`, `ctools_platform.h` | Thresholds and thread limits; allocation; caches and available memory |
| `ctools_threads.h` | Thread pool and thread policy |
| `ctools_parse.h` | Arguments from the ado |
| `ctools_file.h`, `formats/ctools_output.h` | UTF-8 paths; publishing complete files |
| `formats/ctools_dta.h`, `formats/ctools_dta_schema.h` | `.dta` files; see [DTA writer](DTA_WRITER.md) |
| `formats/`, `io/` | ZIP, XML and Excel addresses; readers and writers of other formats |
| `ctools_sort.h`, `ctools_sort_ordered.h`, `ctools_sort_pairs.h`, `ctools_sort_weighted.h`, `sort/sort_block.h` | Sorting |
| `ctools_order.h`, `ctools_group.h`, `ctools_bygroups.h` | Row order by several keys, groups of rows, and the groups of a `by` prefix |
| `ctools_select.h` | Order statistics without a full sort |
| `ctools_convert.h`, `ctools_eisel_lemire.h`, `ctools_utf8.h` | Number and text conversion |
| `ctools_arena.h`, `ctools_hash.h` | Block allocation; strings to codes and value-label files |
| `ctools_ols.h`, `ctools_matrix.h`, `ctools_linalg.h`, `ctools_invsym.h` | Linear algebra and covariance; see [Regression internals](REGRESSION.md) |
| `ctools_hdfe_utils.h`, `hdfe/` | Fixed effects: samples, factors, solver, bootstrap; see [Regression internals](REGRESSION.md) |
| `ctools_conley.h` | Spatial covariance of the HDFE estimators |
| `ctools_fvinfo.h` | Rows that carry a fit's factor-variable information; see [the ado helpers](ADDING_COMMANDS.md#shared-ado-helpers-and-error-handling) |
| `ctools_expr.h`, `ctools_fastmath.h`, `ctools_stata_math.h`, `ctools_stata_rng.h` | Stata expressions, math functions and random numbers in C; see [Performance](PERFORMANCE.md) |
| `ctools_rng.h` | ctools' own random stream for sampling and bootstraps |
| `ctools_fpenv.c` | Floating-point state of worker threads; see [Platforms](PLATFORMS.md) |
| `ctools_simd.h`, `ctools_unroll.h` | Vector and unrolling macros |
| `stplugin.c`, `stplugin.h` | Stata's plugin interface (SPI). Do not edit. |

## Data in C memory

Each loaded variable is one contiguous array: `double` for numeric variables,
`char *` pointers for strings. Observation indices are 32-bit (`perm_idx_t`),
because the SPI addresses fewer than 2^31 observations.

- **Strings share a block.** Free them through `ctools_filtered_data_free()` or
  `stata_data_free()`, never one by one. To keep a buffer beyond its result, set
  its pointer in the result to NULL first. To keep a string column, keep its
  pointer array and `_arena` together.
- **Say who owns a column you build.** A zeroed `stata_variable` claims owned,
  aligned storage. Set `buffer_storage` and `string_storage` for anything else.
  `ctools_apply_permutation()` refuses other storage.
- **`missing_state` is known only for loaded columns.** Zero means unknown, not
  "no missing values".
- **Free before you load again.** Loading into a result that still holds data
  leaks it.

Functions return internal codes (`stata_retcode`). Convert them with
`ctools_stata_rc()` where the command returns to Stata, and nowhere else: 1 means
"no memory" internally and Break in Stata. Never pass it an SPI return code.

## Loading data

`ctools_data_load()` reads the listed variables for the observations that
`if` and `in` select. It records their observation numbers in `obs_map` and
allocates memory for those observations only. `ctools_data_select()` makes the
map without loading anything.

Streaming exporters can opt into `ctools_data_select_stream()`. With
`CTOOLS_LOAD_SKIP_IF` it returns a one-based start and count without allocating
an identity map. For a true filter it owns the usual map of absolute row
numbers. Use `ctools_stream_obs()` for either representation. A call to
`ctools_data_load_batch()` borrows a slice of that map or takes a contiguous
range. The batch owns its columns only. Keep the selection alive through the
last batch and free it once. The serial and parallel cases in
`tests/c/transport/transport_values.c` exercise both representations.

| Flag | Use it when |
| --- | --- |
| `CTOOLS_LOAD_CHECK_IF` | The call carries an `if`. Stata evaluates it one observation at a time. |
| `CTOOLS_LOAD_SKIP_IF` | Every observation in range is used. |
| `CTOOLS_LOAD_MARKER` | The last plugin variable is a numeric sample marker. Nonzero and missing select, as in `if marker`. |
| `CTOOLS_LOAD_FILL_MARKER` | With `SKIP_IF`: the wrapper created the marker without values. The load writes 1 for every observation in range. Used by the regression commands. |
| `CTOOLS_LOAD_NO_SORT_ORDER` | Nothing will be sorted. Saves 4 bytes per observation. A sort or `ctools_data_store_sorted()` then needs `ctools_data_ensure_sort_order()` first. |

`CTOOLS_LOAD_ROW_TILES` changes nothing in the default build, which tiles these
loads anyway. With a NULL variable list, the load reads every plugin variable,
but not the marker of `CTOOLS_LOAD_MARKER`.

**Conditions.** `mark touse if ...` reads every observation on one thread, and the
plugin then reads the marker. `ctools_condition.h` evaluates an `if` condition on
the loading threads instead, in exact mode, with the grammar of `ctools_expr.h`.
`ctools_condition_read()` takes the condition's text, variables and literals from
the caller's locals and returns NULL when Stata must mark the sample.
`ctools_data_load_if()` loads the observations for which it holds. `ccollapse`
uses it.

Commands that need the sample as a variable call the ado helper
`_ctools_mark newvar if exp [in range]` instead of `mark`. From 100,000
observations it fills the marker in C (`src/ctools_mark.c`), and it leaves other
conditions, and every error, to `mark`. Pass the condition through `macval()`.
Wrappers that have already registered the plugin in their scope can call
`_ctools_mark_loaded` directly. This lets the decoder keep its optional
plugin path and its pure Stata fallback separate.
A program with `byable(recall)` must keep `mark` or `marksample` under `by`, where
they also select the group. `tests/stata/shared/if_marker.do` runs the commands
both ways; the global `CTOOLS_mark` set to `stata` turns the C route off.

### Selecting observations from the ado

Evaluating `if` through the SPI costs about 0.1 seconds per 10 million
observations even when all are selected, while worker threads read a marker in
parallel. Compare the `filtered` and `marker` modes of
`python3 -m benchmarks.bench transport`.

- If the wrapper has a `touse` variable, pass it last and add the word `touse`.
- If there is no `if`, add `skipif`.
- If an `if` just names a numeric variable, that variable is the marker.
- Mark any other `if` first, except when `in` limits the range, because marking
  covers every observation.

The regression commands announce the marker with the scalar `__<command>_touse`
instead. Create a new marker as the last variable and drop it right after the
call. Dropping or narrowing any earlier variable rewrites every observation.
`grep -l touse build/*.ado` finds examples.

A load of 200,000 observations or more by marker reads the marker and the values
in one pass. It reserves memory for the whole range and gives the excess back
when fewer than half are selected.

### Strings

`_ctools_strw` puts the string widths in a local that the plugin reads. Call it
with the exact plugin varlist right before the call. With a width, a column is
read into fixed slots, and large loads can be tiled; without one it takes a
slower path. Widths only size the memory: a longer value fails the load.
`ctools_data_load_ex()` accepts widths directly. The array is indexed by plugin
variable number minus one and needs `SF_nvars()` entries even if fewer variables
are loaded.

For `str2045` columns the loader reserves up to 2 GiB per column and, if that
fails, 64 bytes per observation. It packs the values at their actual length.

**Read strL values only on the calling thread.** Reading one strL variable from
several threads corrupts Stata's heap. The loader accepts strL text up to 2,045
bytes; `_ctools_strlkey` gives longer or binary keys numbers instead.

### How the work is split

Large loads and stores work in tiles of rows, so that each observation's memory
is fetched once for all variables. [Row tiles](DATA_TRANSFER_TILES.md) has the
exact conditions and how to measure them. Small transfers stay on the calling
thread. The thresholds are in `ctools_transport_internal.h`;
`test_transport_adaptive_native` checks them. Measure again before changing one.

## Storing data

| Function | Writes | Notes |
| --- | --- | --- |
| `ctools_data_store()` | All columns, in order | Parallel |
| `ctools_data_store_selective()` | Columns to the given plugin variables | Parallel |
| `ctools_data_store_sorted()` | All columns in `sort_order` | Parallel; the columns stay as they are |
| `ctools_store_filtered_cols()` | Several numeric columns through `obs_map` | Parallel, one pass. The map must increase strictly. With `fill_rows` it also writes the observations outside the map, so the wrapper can create the variables unfilled. |
| `ctools_store_filtered_rowpar()` | One numeric column through a map in any order | Parallel if the function can show that no observation repeats; otherwise serial, and the last value wins |
| `ctools_store_filtered_str()` | One string column through a map | Parallel if the map increases strictly |
| `ctools_store_filtered()` | One numeric column through a map | Serial |

All check variables and observation numbers before the first write. A failure
during the writes leaves some values changed and says so in a message. Messages
must come from Stata's thread, so workers call `ctools_store_filtered_quiet()`
and the caller passes the result to `ctools_store_filtered_report()` afterwards.

**Use these functions, or `SF_vstore()` and `SF_sstore()`, for every write.** The
SPI's unchecked numeric store takes variable numbers of the dataset instead of
the plugin varlist, so it overwrites other variables. `IO_VSTORE_FN` must
therefore stay on the checked one. Infinite and NaN results become `.`.

The SPI cannot write strL values, create variables or write labels. Results that
need these go through a [`.dta` file](DTA_WRITER.md) or Mata. The SPI is several
times faster than `use` for numeric and `str#` variables that already exist.

## Moving whole observations

Commands that move whole observations stage them as rows
(`src/ctools_rowstage.h`). They read and write each observation once, in blocks
that fit in the cache, and reordering needs one lookup per output row. `csort`,
`cmerge`, `cjoinby` and `creshape` use it.

- Call `ctools_rowstage_supported()` first. Numeric variables and strings with a
  known width below 2,045 can be staged. strL variables cannot, nor can a string
  column that would need more than 2 GiB. Use column transfers for those.
- `ctools_rowstage_column()` copies one staged column out, to sort or join on.
- In `ctools_rowstage_store()`, `source[d]` is the staged row for output row
  `d`. Rows may repeat. `CTOOLS_ROW_NONE` writes missing values and empty
  strings.
- Every range and index is checked before the first write.
- The rows take 8 bytes per numeric variable and the width plus 1 per string,
  for every observation. They double as the
  [undo copy](RECOVERY.md#undo-copies-in-the-plugin).

## Writing files

Paths from Stata are UTF-8. Open them with `ctools_fopen()` and the other
functions of `src/ctools_file.h`. Plain `fopen()` fails on Windows for names
outside the code page.

Write every user file through `src/formats/ctools_output.h`, so that a failure
leaves an existing file unchanged; see [Output files](RECOVERY.md#output-files).

## Testing data transfers

The C tests replace the SPI with test functions and compile with and without
OpenMP.

| Check in `tests/c/transport/test_transport.py` | What it checks |
| --- | --- |
| `test_transport_values_native` | Selected observations, values, string-width limits and which buffers to free |
| `test_transport_scheduling_native` | Work split by variable or row, reordered data, destination indices and SPI errors |
| `test_transport_adaptive_native` | Row-tile and size thresholds, marker loads, allocation retries, packed strings, optional sort order |
| `test_transport_store_native` | Duplicate or invalid destinations, sparse data, allocation failures, cancellation, thresholds of sorted writes |
| `test_rowstage_native` | Which data can be staged, copied values, repeated or absent sources, errors before writing, incorrect width hints |
| `test_sorted_store_native` | Bulk stores of sorted data |
| `test_transport_spi_failures_native` | Clean failure when an SPI read or write returns an error |
| `test_store_safety_native` | Numeric stores use the checked SPI and map nonfinite values to missing |
| `test_strl_check_host_thread` | strL checks stay on the calling thread |

Run them with `pytest tests/c/transport`, one of them with
`pytest -k test_rowstage_native`, and everything that needs no Stata with
`pytest -m "native or repo"`; see [Tests](../../tests/README.md).
`CTOOLS_TEST_SOURCE` selects another source directory.
`CTOOLS_SANITIZERS=address,undefined` adds AddressSanitizer and
UndefinedBehaviorSanitizer. A Linux CI step runs the adaptive-load, store and
row-staging tests with both and with leak detection. The command tests in Stata
exercise the real SPI.

## Sorting

```c
int keys[] = {1, 2};                       // one-based columns of data
rc = ctools_sort_dispatch(&data, keys, 2, SORT_ALG_AUTO);
rc = ctools_data_store_sorted(&data, 1);   // write to Stata in sorted order, or
rc = ctools_apply_permutation(&data);      // reorder the loaded columns
```

The sort computes `data.sort_order` and leaves the columns in place. Every
engine is stable: `csort`'s parity test compares each with `sort, stable`.

`SORT_ALG_AUTO` suits almost every caller:

1. If the keys are already in order, it returns at once
   (`ctools_sort_ordered.h`: the first 1,024 pairs, the last 64, then the rest in
   parallel).
2. If any key is a string, it sorts records of 64-bit words
   (`ctools_sort_radix_records_order_only()`), whatever the width.
3. Otherwise it tries a counting sort, which needs integers, and falls back to a
   radix sort (LSD) if the values do not fit, if their range is too wide for the
   number of rows and threads (`counting_range_worth()` in
   `ctools_sort_counting.c`), or if there is no memory for its counters.

`ctools_sort.h` lists the other engines. `csort, algorithm()` offers them for
comparison. An explicit `SORT_ALG_LSD` sorts strings wider than 16 bytes one byte
position at a time, which is slow.

Other tools for narrower jobs:

- `ctools_order_stable()` orders rows by several keys and keeps the extended
  missing values apart. `ctools_group_starts()` then finds the groups.
- `ctools_sort_order_pairs()` sorts (key, row) pairs with bounded integer keys.
- `ctools_multiselect_double()` and `ctools_quickselect_double()` find medians and
  percentiles without sorting.

## Threads

### Thread count management

`ctools_get_max_threads()` returns the limit of the running call. The first
setting present wins:

1. `threads()` on the command
2. the session global `CTOOLS_THREADS` (`ctools, threads(#)`)
3. the `CTOOLS_NUM_THREADS` environment variable
4. the saved setting (`ctools, threads(#) permanently`)
5. the first value of `OMP_NUM_THREADS`
6. `CTOOLS_DEFAULT_THREAD_CAP` (16)

The result is limited to the CPUs the process may use (Linux affinity mask and
cgroup quota, Windows process affinity, active CPUs on macOS),
`OMP_THREAD_LIMIT` and `CTOOLS_MAX_THREADS`. The dispatcher applies this limit
with `ctools_clamp_thread_request()`. `ctools_set_max_threads()` does not, so C
tests can ask for more workers than the machine has CPUs.

The saved setting is in `%APPDATA%\ctools\ctools.conf` (Windows),
`~/Library/Application Support/ctools/ctools.conf` (macOS) or
`$XDG_CONFIG_HOME/ctools/ctools.conf`, by default
`~/.config/ctools/ctools.conf` (Linux). `ctools, environment_check` reports every
input.

- **In OpenMP code**, use `ctools_get_openmp_threads()`, which is 1 in a build
  without OpenMP. The runtime may supply fewer threads than requested, so split
  rows with work-sharing loops, not by thread number alone.
- **When each worker needs scratch memory**, use `ctools_workspace_threads()`. It
  lowers the count so that all workers together stay within 256 MiB, but always
  allows one.

### Choosing OpenMP or the thread pool

Use OpenMP for uniform loops over rows or columns. The sorts, row tiles, the
fixed-effects solver, `cqreg` and most command kernels do. A loop over rows is
usually worth sharing from `2 * MIN_OBS_PER_THREAD` (200,000) observations.

Use the persistent pool (`src/ctools_threads.h`) for independent tasks of
uneven size, or for tasks that run while the caller does something else. It
serves `cimport` and `cexport`, Parquet decoding, the `.dta` writer, column
transfers that are not tiled, `ctools_sort_order_pairs()`, and the column and
release jobs of `creghdfe` and `civreghdfe`. `csql` scans use a pool of their
own.

- `ctools_get_global_pool()` creates the pool on first use and can return NULL.
  It ends with the plugin call, except while a fit runs.
- `ctools_persistent_pool_submit_batch()` queues all tasks or none. On -1, run
  them in the caller.
- A worker returns NULL for success. `ctools_persistent_pool_wait()` returns -1
  if any task failed.
- Do not start OpenMP work inside a pool task. The teams compete for the same
  CPUs.

Workers of either kind may call the SPI only to read or write numeric and `str#`
values. Messages, scalars, macros, matrices and strL values belong to Stata's
thread.

`OMP_PROC_BIND`, `OMP_PLACES`, `OMP_WAIT_POLICY` and the affinity variables of
the OpenMP library work as usual. `CTOOLS_NUM_THREADS` sets the count for ctools
without affecting other OpenMP programs.

## Arguments

The ado passes one string: positional integers first, then flags and
`key=value` pairs. `src/ctools_parse.h` reads it.

```c
const char *cursor = args;                 // "3 7 nbins=20 stable"
int vars[2], nbins = 10;
if (ctools_parse_int_array(vars, 2, &cursor)) return 198;
if (ctools_parse_int_option(args, "nbins", &nbins) == CTOOLS_PARSE_INVALID) return 198;
int stable = ctools_parse_bool_option(args, "stable");
```

- Test for `CTOOLS_PARSE_INVALID`. An absent option leaves the variable as it
  was; a malformed or repeated one must stop the command.
- `ctools_parse_double_option()` returns NaN for invalid input.
  `ctools_parse_double_checked()` returns a status instead.
- Do not parse `threads()`. The dispatcher removes it and sets the limit.
- Stata limits the length of a plugin argument. Pass long lists, such as the
  positions of many variables, in a local that the plugin reads with
  `SF_macro_use()`. SPI names of locals start with an extra underscore.

Change the protocol number when the format of an argument or result changes; see
[Releasing](RELEASING.md).

## Errors and timing

`ctools_error("newcmd", ...)` prints one line, prefixed with the command's name
and ended with a newline. `ctools_error_alloc()` reports a failed allocation.
Both need Stata's thread. Return a Stata code after printing.

For `verbose`, take times with `ctools_timer_seconds()`, save them as scalars
named `_<command>_time_<step>`, and let the ado print them with
`_ctools_timing`:

```c
double start = ctools_timer_seconds();
stata_retcode status = ctools_data_load(&fd, vars, 2, 0, 0, CTOOLS_LOAD_MARKER);
if (status) return ctools_stata_rc(status);
ST_retcode rc = ctools_scal_save("_newcmd_time_load", ctools_timer_seconds() - start);
```

`printf()` does not reach the Results window. The ado drops the scalars with
`_ctools_cleanup`.

## Memory management

- Allocate data arrays with `ctools_cacheline_alloc()` or
  `ctools_safe_cacheline_alloc2()`, and free them with `ctools_aligned_free()`.
  Mixing these with `malloc()` and `free()` crashes on Windows and goes
  unnoticed elsewhere.
- When a size comes from the data, use the overflow-checked functions
  (`ctools_safe_malloc2()`, `ctools_safe_malloc3()`, `ctools_safe_calloc2()`, ...).
  They return NULL on overflow.
- Check every allocation. Free in reverse order.

`ctools_arena` (`src/ctools_arena.h`) allocates many small pieces that are freed
together, when their total size is unknown. `ctools_string_arena` stores strings
in one block of known size. With `CTOOLS_STRING_ARENA_STRDUP_FALLBACK`, strings
that no longer fit come from `strdup()`. The caller must free those: ask
`ctools_string_arena_owns()`.

`src/ctools_hash.h` maps strings to integer codes and moves value-label mappings
between C and Mata in files. `cencode` uses both. `cdecode` receives its mapping
from the ado and leaves strL results, and `maxlength()` cuts inside multibyte
text, to Stata's `decode`.

## See also

- [Recovery after an error or Break](RECOVERY.md)
- [Adding and maintaining commands](ADDING_COMMANDS.md)
- [Performance development](PERFORMANCE.md)
- [Row tiles in the loader and bulk store](DATA_TRANSFER_TILES.md)
