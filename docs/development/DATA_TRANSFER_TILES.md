# Row tiles in the shared loader and bulk store

[Developer guide](README.md) · [Style](STYLE.md)

`ctools_data_load()` and the bulk stores move large data in tiles of rows. This
page explains why, when they do it, and how to check the choice on another
machine. [Runtime and shared APIs](RUNTIME.md#loading-data) describes the
functions. The code is in `ctools_data_load_ex()` (`src/ctools_data_io.c`) and
`ctools_io_data_store_impl()` (`src/ctools_data_store.c`), and the thresholds are
in `src/ctools_transport_internal.h`.

## Why

Stata keeps the values of one observation next to each other in memory, and the
SPI reads one value per call. The order of the reads decides how often each
observation's memory is fetched:

- column by column, once per variable;
- in row tiles, once for all the variables of the load.

Writes behave the same way. The values do not depend on the order, only the time
does.

## Rules

| Path | Tiled when |
|---|---|
| Load | 2 or more variables and 200,000 or more selected observations |
| Load of numeric variables only | Also 128 or more variables and 50,000 or more observations |
| Load by sample marker (`CTOOLS_LOAD_MARKER`) with a variable list | 1 or more variables and 200,000 or more observations in range. The marker is read in the same tiles, in one pass. |
| Bulk store (`ctools_data_store*`) | 200,000 or more observations, and either 4 or more variables or 2 to 4 variables with at least twice as many threads |

A string variable is tiled in a load only if its width is known
(`_ctools_strw`), is below 2,045 bytes, and its slots fit in 2 GiB. One string
variable that fails this, or any strL, sends the whole load to the column route.
A store needs known string widths too, unless it has at most 4 variables and
enough threads. Builds without OpenMP never tile.

If the memory for a tiled load is not available, the loader falls back to the
column route, which packs strings more tightly. Data that are not tiled go by
column, or by ranges of rows when there are only one to three variables.

For a contiguous range, a tile takes observation numbers from the first
row and the position in the tile. The loader still returns the observation
map to callers that need it. Numeric reads check the SPI return code after
each call and test for missing values after every four calls, then handle
any remaining rows individually. A selection with gaps uses the map for
each read and marker write.

**Tiles go to whichever worker is free.** Equal shares would leave fast cores
waiting for slow ones on processors with both kinds. A load hands out chunks of 8
tiles of 512 observations (`IO_LOAD_CHUNK_TILES`, `IO_LOAD_TILE_ROWS`). In a
one-pass marker load, each chunk packs its selected rows at its own start, and
the chunks are then closed up in order. A store hands out 4,096 observations at a
time (`IO_STORE_TILE_ROWS`) once each thread gets at least that many; smaller
stores give each thread an equal share.

Commands that write whole observations do the same with tiles of about 64 KiB,
16 at a time: staged rows (`src/ctools_rowstage.c`), and the output of `cmerge`,
`cjoinby`, `creshape` and `ctsfill`. `creplace` hands out 16 of its own tiles, and
`crangejoin` one tile of 4,096 observations.

`IO_AUTO_TILES`, 1 by default, turns these rules off when it is defined as 0.
Loads are then tiled only with `CTOOLS_LOAD_ROW_TILES`, with 128 or more numeric
variables, or with 4 or more variables that include 256 or more bytes of
strings; stores with 2 to 4 variables or that many bytes of strings. Use it only
to compare the two routes. `test_transport_adaptive_native` fails with 0.

## What the thresholds rest on

Time in row tiles as a share of the column route's time:

| Transfer | Share |
|---|---|
| Loads of 2 to 24 numeric variables, 300,000 observations or more | 0.4 to 1.0 |
| Loads with strings | 0.5 to 0.9 on one machine, 0.9 to 1.1 on another |
| Bulk stores of 5 or more variables, 1 million observations or more | 0.3 to 0.6 |

An `if` condition hides most of the gain, because evaluating it takes longer
than the reads; pass a marker instead. Handing out chunks instead of equal shares
saved 5 to 20% with 8 fast and 4 efficiency cores, and nothing with four threads
on fast cores. Tiles of 128 to 1,024 observations and chunks of 2 to 16 tiles
gave the same times.

The direction should hold everywhere, because the cause is how Stata stores data.
The size of the gain depends on memory speed, cache size and the cost of an SPI
call. Measure on a new kind of machine before changing a threshold.

## Measuring

`benchmarks/bench_transport.py` compiles the loader and store of two source
trees and times them in Stata. To compare the two routes, run this from the
repository root:

```sh
# a copy of the sources with the tile rules off
rm -rf temp/rowtiles && mkdir -p temp/rowtiles
cp -R src temp/rowtiles/src-columns
printf '#define IO_AUTO_TILES 0\n' | cat - src/ctools_transport_internal.h \
    > temp/rowtiles/src-columns/ctools_transport_internal.h

# build both and write the Stata do-file (Homebrew LLVM and libomp on
# macOS, MinGW GCC on Windows; CC and LIBOMP_PREFIX override them)
python3 -m benchmarks.bench transport \
    --variant baseline=temp/rowtiles/src-columns --variant candidate=src \
    --output temp/rowtiles/run1 --rows 1000000 --columns 12 \
    --shapes numeric mixed --widths 8 32 --modes identity filtered marker \
    --hints 1 --repetitions 5 --threads 8

# run temp/rowtiles/run1/run.do in batch Stata, then summarize
python3 -m benchmarks.bench summarize-transport temp/rowtiles temp/rowtiles/rowtiles
```

`temp/rowtiles/rowtiles_summary.csv` holds `load_speedup` and `store_speedup` for
each shape and mode. Above 1, row tiles are faster.

| Mode | Load | Store |
|---|---|---|
| `identity` | Every observation | Bulk store |
| `filtered` | With an `if` condition (`--predicate`) | One variable at a time, so the same in both builds |
| `marker` | The same observations through a marker variable | None |

The `numeric` shape cycles through the numeric storage types with missing values.
`mixed` alternates them with strings. To compare tile or chunk sizes, change the
constants in the copied tree instead of `IO_AUTO_TILES`. For whole commands, use
`benchmarks/profiles.do`.

## Tests

`tests/c/transport/transport_adaptive.c` (`test_transport_adaptive_native`)
covers loads just above and below the thresholds, filtered and not. It covers
marker loads of numeric and string variables at several selection densities and
thread counts, against `if marker`. Fault injection fails the tiled allocation
and checks that the other route gives the same values, and that read errors are
reported.

`tests/c/transport/transport_store.c` (`test_transport_store_native`) stores
enough observations with 1, 4 and 12 threads that units are handed out. It checks
every row in the bulk, sorted, row-parallel and multi-column stores, that workers
take part, and that write errors and Break are passed on.

## See also

- [Runtime and shared APIs](RUNTIME.md)
- [Performance development](PERFORMANCE.md)
