# Documentation

## Install and use ctools

- [Installation](INSTALLATION.md): install ctools or build it from source.
- [Usage](USAGE.md): command examples.
- [Interpolation](USAGE.md#interpolation-cinterpolate), [string splitting](USAGE.md#string-fields-csplit), [interval joins](USAGE.md#interval-joins-crangejoin), [nearest neighbors and geodetic distances](USAGE.md#nearest-neighbors-and-distances-cgeonear), [pairwise joins](USAGE.md#pairwise-joins-cjoinby), [fuzzy joins](USAGE.md#fuzzy-joins-cfuzzyjoin), and [reshaping](USAGE.md#reshaping-creshape).
- [SQL queries](USAGE.md#sql-queries-csql) on data and on Parquet, CSV, JSON and .dta files, through DuckDB.
- [Features](FEATURES.md): additional features provided by ctools.
- [Compatibility](COMPATIBILITY.md): supported syntax and differences from the commands ctools replaces.
- [Attribution](ATTRIBUTION.md): the original command behind each ctools command, its authors, and the pinned version.
- [Import and export](IO_PARITY.md): supported file formats and Excel workbook behavior.
- [Check command options](OPTION_COVERAGE.md).

In Stata, run `help <command>` for syntax and options. These guides give more
detail about individual commands:

| Data and file operations | Estimation and statistics |
| --- | --- |
| [csort](commands/csort.md) | [creghdfe](commands/creghdfe.md) |
| [cmerge](commands/cmerge.md) | [civreghdfe](commands/civreghdfe.md) |
| [cjoinby](commands/cjoinby.md) | [cppmlhdfe](commands/cppmlhdfe.md) |
| [creshape](commands/creshape.md) | [chdfe](commands/chdfe.md) |
| [ccollapse](commands/ccollapse.md) | [cqreg](commands/cqreg.md) |
| [cegen](commands/cegen.md) | [cbinscatter](commands/cbinscatter.md) |
| [cencode](commands/cencode.md) | [crangestat](commands/crangestat.md) |
| [cdistinct](commands/cdistinct.md) | [cineq](commands/cineq.md) |
| [cimport](commands/cimport.md) |  |
| [cexport](commands/cexport.md) |  |
| [csql](commands/csql.md) |  |
| [cfuzzyjoin](commands/cfuzzyjoin.md) |  |
| [cgeonear](commands/cgeonear.md) |  |
| [ctsfill](commands/ctsfill.md) |  |
| [creplace](commands/creplace.md) |  |

## Build, test and contribute

- [Developer guide](development/README.md): how the code works and how to add commands.
- [Build requirements](development/PLATFORMS.md): compilers, OpenMP and required libraries for each platform.
- [Code style](development/STYLE.md): formatting conventions.
- [Command implementations](development/COMMAND_INVENTORY.md): generated list of commands, C functions and cleanup functions.
- [Run the tests](../validation/README.md).
- [Generated import tables](../tools/generation/README.md): check or regenerate character encoding and locale tables.

## Benchmarks

- [Run timing comparisons](performance/README.md).
- [HDFE comparisons](performance/HDFE_DATASETS.md): compare fixed-effects regression on example datasets.
