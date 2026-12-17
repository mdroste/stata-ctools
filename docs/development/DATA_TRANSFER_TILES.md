# Row tiles in the shared loader and bulk store

Status: implemented in `ctools_data_load_ex()` (`src/ctools_data_io.c`) and
`ctools_io_data_store_impl()` (`src/ctools_data_store.c`). Every command that
reads or writes through `ctools_data_load()`, `ctools_data_load_ex()` or
`ctools_data_store*()` uses them where the [rules](#rules) apply, without a
flag. The first measurements below come from StataNow 19.5 MP on a Ryzen 9
9950X (16 cores, 32 threads, 94 GB RAM, two channels of DDR5-4800) under
Windows 11, with the plugin built by MSYS2 GCC 16; the later ones (loads with
strings, one-pass marker loads, how tiles are handed out) from an Apple M4 Pro
under macOS. Linux has not been measured; [Other machines](#other-machines)
says what to expect and how to measure.

## Why

Stata keeps the values of one observation next to each other in memory. A
plugin reads them through the SPI one value at a time (`SF_vdata()`), so the
order of the reads decides how often each observation's memory is fetched:

- column by column (the loader's chunked scheduler, one variable per task),
  every observation's cache lines are fetched once per variable;
- in row tiles (`ctools_io_load_tiled_variables()`: 512 observations, all
  variables), they are fetched once for all the variables of the load.

Writes behave the same way, with a read of each line before it is written.
The values loaded or stored do not depend on the order; only the time does.
The chunked scheduler also rebuilds its thread pool in every plugin call; the
tiles' OpenMP loop does not need one.

## Rules

| Path | Rows tiled when | With `IO_AUTO_TILES` 0 |
|---|---|---|
| Load | 2 or more variables (`IO_AUTO_TILE_MIN_VARS`) and 200,000 or more selected rows (`IO_AUTO_TILE_MIN_ROWS`), string variables included when their widths are known (`_ctools_strw`) and none is a strL | only with `CTOOLS_LOAD_ROW_TILES`, 128+ numeric variables, or 256+ bytes of string columns |
| Load selected by a sample marker (`CTOOLS_LOAD_MARKER`) | 1 or more variables and 200,000 or more rows in range, under the same conditions on strings: the marker is read in the tiles (one pass over the records) | never: the marker is read in a pass of its own |
| Bulk store (`ctools_data_store*`) | 2 to 4 variables with enough threads, or 4+ tileable variables (no strL) and 200,000+ rows | 2 to 4 variables, or 256+ bytes of string columns |

Otherwise one variable is loaded or stored row-parallel. A load marked
`CTOOLS_LOAD_ROW_TILES` is tiled when it has two or more variables and 200,000
or more selected rows, strings included (strL excluded).

The tiles of a load are handed out in chunks of eight (`IO_LOAD_CHUNK_TILES`,
4,096 rows) to whichever worker is free, and so are the rows of a
row-parallel load: on a processor whose cores differ in speed an equal share
of the rows per thread leaves the fast cores waiting for the slow ones. In a
one-pass marker load each chunk puts its selected rows at its own start, and
the chunks are closed up in order at the end. Stores do the same with units
of `IO_STORE_TILE_ROWS` (4,096) rows once every thread gets at least one
(`ctools_io_store_dynamic()`); smaller stores keep an equal share per thread.

`IO_AUTO_TILES` (`src/ctools_transport_internal.h`, default 1) switches the
defaults off when it is defined as 0. It exists for A/B measurements on
other machines (see below); the native test
`test_transport_adaptive_native` fails when it is 0.

## Measurements on Windows

### The loader and store alone

A benchmark-only subcommand loaded the plugin's variables once per plugin
call, as a command does, alternating the two routes (four calls per
repetition, ABBA). Every loaded value was hashed and compared. Median
milliseconds:

| Load | Column route | Row tiles | Ratio |
|---|---:|---:|---:|
| 10M rows, 2 doubles of 64 in memory | 48.7 | 34.6 | 0.71 |
| 10M rows, 4 doubles | 95.0 | 50.5 | 0.53 |
| 10M rows, 8 doubles | 162.9 | 81.8 | 0.50 |
| 10M rows, 12 doubles | 250.0 | 113.5 | 0.45 |
| 10M rows, 24 doubles | 450.3 | 208.9 | 0.46 |
| 10M rows, 12 doubles, nothing else in memory | 244.1 | 97.7 | 0.40 |
| 10M rows, 6 of byte/int/long/float/double | 129.6 | 52.9 | 0.41 |
| 10M rows, 3 str12/str24 | 131.2 | 130.2 | 0.99 |
| 1M rows, 2 to 24 doubles | 4.4 to 30.9 | 3.1 to 22.0 | 0.37 to 0.81 |
| 300K rows, 2 to 24 doubles | 1.1 to 9.8 | 0.9 to 8.2 | 0.48 to 0.98 |

The rows above load every row or select them with a sample marker. A marker
selecting half of the rows gave ratios of 0.52 to 0.93. With an `if`
condition both routes spend most of their time in Stata's per-observation
`if` evaluation (340 ms for 10M rows), so the ratio there is 0.76 to 1.03.
String loads, which keep their old rule, were at 0.94 to 1.09. With 1, 2 or
4 threads the ratio was 0.53 to 0.87.

| Bulk store, 10M rows | Column chunks | Row tiles | Ratio |
|---|---:|---:|---:|
| 5 doubles | 156.6 | 53.1 | 0.34 |
| 8 doubles | 235.6 | 70.9 | 0.30 |
| 12 doubles | 344.5 | 93.1 | 0.27 |
| 24 doubles | 616.1 | 164.1 | 0.27 |
| 6 of mixed storage types | 179.9 | 77.6 | 0.43 |
| 4 doubles and 2 str12 | 192.2 | 91.7 | 0.48 |

At 1M rows the store ratios were 0.35 to 0.56. Two to four variables already
used row tiles. The dataset signature was the same before and after every
store.

### Commands

Wall time of the command, 10M rows, the median of 6 runs in 3 interleaved
rounds, build of 2026-11-27 without and with the two rules. Every result
matched bit for bit (e(b), e(V), generated variables, sort order).

| Command | Without (s) | With (s) | Change |
|---|---:|---:|---:|
| `civreghdfe y x1 (xe = z1 z2), absorb(firm grp)` | 0.893 | 0.776 | -13% |
| `civreghdfe y x1-x6 (xe = z1 z2), absorb(id year) vce(cluster id)` | 4.561 | 4.147 | -9% |
| `cppmlhdfe yc x1 x2, absorb(firm grp)` | 1.973 | 1.923 | -3% |
| `cbinscatter y x1, controls(x2 x3 x4) absorb(firm grp)` | 1.026 | 0.917 | -11% |
| `chdfe x1-x5, absorb(id year) generate(hd_)` | 0.569 | 0.508 | -11% |
| `cegen double sx = total(x2), by(grp year)` | 0.160 | 0.138 | -14% |
| `cegen double mx1 = mean(x1), by(firm)` | 0.112 | 0.101 | -10% |
| `cwinsor x1-x6, cuts(1 99) prefix(w_)` | 0.839 | 0.768 | -9% |
| `cdistinct id year grp` | 0.904 | 0.814 | -10% |
| `ccollapse (mean) x1-x8, by(id)` (1M rows out) | 0.204 | 0.186 | -9% |
| `cmerge m:1 firm using ...` | 0.317 | 0.307 | -3% |
| `csort rid1 x1`, `csample 50`, `cbsample`, `creghdfe` | | | 0% |

csort, creghdfe and most of cmerge already read and wrote through row tiles
or their own fused paths; csample and cbsample wrote only their sample flag
in these runs.

## Measurements on macOS

Apple M4 Pro (8 performance and 4 efficiency cores, 48 GB), StataNow 19.5 MP,
12 threads (the ctools default there). A benchmark plugin loaded the plugin's
variables once per plugin call, as a command does; every loaded value, the
row map and the missing-value flags were hashed and matched between the
builds. Median milliseconds of 18 to 30 loads in separate Stata processes,
alternating the builds, before and after loads with strings took row tiles,
one-pass marker loads took one column or string columns, and tiles were
handed out in chunks. The numeric data hold 34 variables (20 doubles in the
loads), the string data 12:

| Load | Before | After | Ratio |
|---|---:|---:|---:|
| 10M rows by marker, 21 doubles | 133.5 | 119.6 | 0.90 |
| 10M rows by marker, 6 doubles | 64.9 | 55.8 | 0.86 |
| 10M rows by marker, 2 doubles | 48.1 | 40.1 | 0.83 |
| 10M rows by marker, 1 double | 54.5 | 35.5 | 0.65 |
| 10M rows by marker, 8 floats | 73.4 | 65.3 | 0.89 |
| half of 10M rows by marker, 21 doubles | 98.3 | 88.9 | 0.90 |
| a tenth of 10M rows by marker, 21 doubles | 55.8 | 53.1 | 0.95 |
| 10M rows, marker filled (`CTOOLS_LOAD_FILL_MARKER`), 21 doubles | 125.9 | 115.6 | 0.92 |
| 10M rows, 6 doubles | 56.3 | 46.3 | 0.82 |
| 10M rows, 1 double | 29.1 | 24.4 | 0.84 |
| 5M rows by marker, str32 | 27.2 | 17.0 | 0.63 |
| 5M rows by marker, str8 and str32 | 47.1 | 23.2 | 0.49 |
| 5M rows by marker, a double, str8 and str32 | 58.7 | 25.6 | 0.44 |
| 5M rows by marker, str8, str32, str80 and a double | 94.5 | 41.8 | 0.44 |
| 5M rows by marker, `CTOOLS_LOAD_ROW_TILES`, 6 doubles, str8, str32, str80 | 66.8 | 45.3 | 0.68 |
| half of 5M rows by marker, str32 | 24.2 | 21.8 | 0.90 |
| half of 5M rows by marker, `CTOOLS_LOAD_ROW_TILES`, 6 doubles and str32 | 36.1 | 33.4 | 0.93 |
| 5M rows, str32 | 14.6 | 13.0 | 0.89 |
| 5M rows, str8 and str80 | 36.7 | 23.6 | 0.64 |
| 5M rows, 6 doubles, str8, str32 and str80 | 98.4 | 46.7 | 0.47 |

Loads with strings alone, in row tiles against the column route, took 0.49
to 0.87 of the time with every row selected and 0.87 to 0.99 with half.

An `SF_vdata()` call costs about 3.3 ns on one core when the data are in
cache. The old load scaled linearly to 6 threads and not beyond 8 (962 ms on 1
thread, 139 ms on 8, 131 ms on 12 for 21 columns): with equal shares the
efficiency cores finished last. The first touch of the loaded columns' memory
costs the rest (36 ms for 1.68 GB on 12 threads, 19 ms if the pages had been
written before); tiles of 128 to 1,024 rows and chunks of 2 to 16 tiles
measured the same.

Stores, the same way (the values written are the values loaded; a first,
untimed store of changed values was read back cell by cell), equal shares
before and units handed out after:

| Store | Before | After | Ratio |
|---|---:|---:|---:|
| `ctools_data_store`, 10M rows, 20 doubles | 79.3 | 68.6 | 0.87 |
| `ctools_data_store`, 10M rows, 6 doubles | 30.6 | 24.7 | 0.81 |
| `ctools_data_store`, 10M rows, 8 floats | 38.8 | 32.0 | 0.83 |
| `ctools_data_store`, 10M rows, 1 double | 15.7 | 14.9 | 0.95 |
| `ctools_store_filtered_cols`, 10M rows, 20 doubles | 90.0 | 77.2 | 0.86 |
| `ctools_store_filtered_cols`, 10M rows, 5 doubles, filled | 31.0 | 24.7 | 0.80 |
| `ctools_store_filtered_rowpar`, 10M rows, 2 doubles | 33.9 | 32.3 | 0.95 |
| `ctools_store_filtered_str`, 5M rows, str32 | 20.1 | 16.1 | 0.80 |
| `ctools_store_filtered_str`, 5M rows, str8, str32 and str80 | 55.2 | 45.6 | 0.83 |
| `ctools_data_store`, 5M rows, 6 doubles, str8, str32 and str80 | 80.8 | 80.5 | 1.00 |

The commands that store through these functions spend little of their time
there: `chdfe x1-x5, absorb(g) generate()`, `cwinsor`, `cencode`, `ccollapse`
to 1M rows and `csort` moved by -2% to +1%. `cegen` and `creghdfe` keep their own store
loops (rounding to the storage type, extended missing codes, rows dropped as
singletons), which hand out units the same way: storing their results
through `ctools_store_filtered_cols()` took longer (16.8 against 15.0 ms for
one column of 10M rows; 22.5 against 16.3 ms for two columns with dropped
rows, whose observations must be listed first).

Commands before and after the load changes (wall time, 10M rows of the numeric
data above and a str8 with 5,000 values, median of 10 runs in two rounds; the
results matched):

| Command | Before (s) | After (s) | Change |
|---|---:|---:|---:|
| `cregress y x1-x20` | 0.268 | 0.246 | -8% |
| `cregress y x1-x5` | 0.137 | 0.125 | -9% |
| `cregress y x1-x5 if x6 > 0` | 0.215 | 0.204 | -5% |
| `cregress y x1-x5, vce(cluster cl)` | 0.159 | 0.147 | -8% |
| `creghdfe y x1-x5, absorb(g yr)` | 0.200 | 0.190 | -5% |
| `cegen double m = mean(x1), by(g)` | 0.251 | 0.242 | -4% |
| `cegen double m = mean(x1), by(s8)` | 0.340 | 0.300 | -12% |
| `ccollapse (mean) x1-x8, by(cl) fast` | 0.112 | 0.098 | -13% |
| `cdistinct g cl yr` | 0.128 | 0.117 | -9% |
| `cdistinct s8 g` | 0.127 | 0.117 | -8% |
| `cbinscatter y x1, controls(x2 x3) nograph` | 0.436 | 0.426 | -2% |
| `cwinsor x1-x6, cuts(1 99) prefix(w_)` | 1.386 | 1.369 | -1% |

## Other machines

The cause is the same on every platform: Stata stores data observation by
observation, and the SPI reads one value per call. The direction of the result
should therefore hold on macOS and Linux, but the size need not:

- Apple silicon has 128-byte cache lines, more memory bandwidth per core
  and larger shared caches than the Windows PC, yet loads with strings
  gained more there (0.49-0.87 of the column route's time against 0.94-1.09).
- When the time goes to the SPI calls themselves rather than to memory, the
  order matters less. This is the case with an `if` condition, and may be
  the case on a machine with fast memory.
- macOS builds use libomp, and the chunked scheduler's pthread pool behaves
  differently from Windows' threads.

`benchmarks/bench_transport.py`,
written for macOS, compiles the loader and store of two source trees into
benchmark plugins and times `ctools_data_load()` and `ctools_data_store()` in
Stata. To compare the two rules on a Mac, from the repository root:

```sh
# a copy of the sources with the old rules
rm -rf /tmp/rowtiles-old && cp -R src /tmp/rowtiles-old
printf '#define IO_AUTO_TILES 0\n' | cat - src/ctools_transport_internal.h \
    > /tmp/rowtiles-old/ctools_transport_internal.h

# build both and write the Stata do-file (Homebrew llvm and libomp, or set
# CC and LIBOMP_PREFIX)
python3 -m benchmarks.bench transport \
    --variant baseline=/tmp/rowtiles-old --variant candidate=src \
    --output /tmp/rowtiles/run1 --rows 10000000 --columns 12 \
    --shapes numeric mixed --widths 8 32 --modes identity filtered marker \
    --hints 1 --repetitions 5 --threads 8

# run it (the path to Stata varies)
/Applications/Stata/StataMP.app/Contents/MacOS/stata-mp -b do /tmp/rowtiles/run1/run.do

# medians and paired speedups (baseline / candidate)
python3 -m benchmarks.bench summarize-transport /tmp/rowtiles /tmp/rowtiles/rowtiles
```

`/tmp/rowtiles/rowtiles_summary.csv` then holds `load_speedup` and
`store_speedup` for each shape and mode; above 1 means the row tiles are
faster. The `identity` mode loads every row and stores through the bulk
store; `filtered` loads with an `if` condition and stores one variable at a
time, so its store is the same in both builds. The `numeric` shape cycles
through byte, int, long, float and double with missing values; `mixed`
alternates them with string variables. The `marker` mode selects the
`--predicate` rows with a byte variable passed last (`CTOOLS_LOAD_MARKER`)
and stores nothing.

## Tests

`tests/c/transport/transport_adaptive.c` (`test_transport_adaptive_native`) loads
three numeric variables with exactly 200,000 selected rows, filtered and not,
and checks that the tiled allocation is reached (fault injection makes it fail
and the column route take over without changing a value), and two variables
one row short of the gate, which must not reach it. Marker loads of one and
three numeric columns, and of string columns with numeric ones (widths 8, 40
and 64), are checked against `if marker` at five selection densities and 1, 4
and 12 threads, with allocation failures that fall back to the two-pass load
and read errors in either kind of column; loads with string columns are
checked tiled, filtered and not, with a slot buffer that cannot be allocated.
Its other cases cover the older gates, allocation retries and errors.
`tests/c/transport/transport_store.c` (`test_transport_store_native`) stores
100,000 rows with 1, 4 and 12 threads through the bulk store (in order and
sorted), the row-parallel store and the multi-column filtered store, filled and
not, so that units are handed out, and checks every row, that workers take
part, and that write errors and cancellation propagate. On
Windows the native transport suites do not build through the test harness (it
compiles them as Unix code); they were built by hand with `-DSYSTEM=STWIN32`
for the first of these checks.
