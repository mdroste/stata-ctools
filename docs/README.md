# Documentation

Start with [Installation](INSTALLATION.md), then try the [examples](USAGE.md).
When replacing an existing command, check [Compatibility](COMPATIBILITY.md).
[Upgrading](UPGRADING.md) lists changes that affect older do-files.
In Stata, run `help command` for the complete reference.

## Command guides

| Task | Commands |
| --- | --- |
| Sort and reshape | [csort](commands/csort.md), [creshape](commands/creshape.md) |
| Geographic distances | [cgeonear](commands/cgeonear.md) |
| Join and append datasets | [cmerge](commands/cmerge.md), [cappend](commands/cappend.md), [cjoinby](commands/cjoinby.md), [crangejoin](commands/crangejoin.md), [cfuzzyjoin](commands/cfuzzyjoin.md) |
| Read, write, and query files | [cimport](commands/cimport.md), [cexport](commands/cexport.md), [csql](commands/csql.md) |
| Convert and split strings | [cencode](commands/cencode.md), [cdecode](commands/cdecode.md), [cdestring](commands/cdestring.md), [csplit](commands/csplit.md) |
| Transform data | [cgenerate](commands/cgenerate.md) (`cgen`), [cegen](commands/cegen.md), [creplace](commands/creplace.md), [cinterpolate](commands/cinterpolate.md), [ctsfill](commands/ctsfill.md), [cwinsor](commands/cwinsor.md) |
| Sample observations | [csample](commands/csample.md), [cbsample](commands/cbsample.md) |
| Summarize data | [csummarize](commands/csummarize.md) (`csu`, `csum`, `csumm`), [ccollapse](commands/ccollapse.md), [cstatsby](commands/cstatsby.md), [crangestat](commands/crangestat.md), [cdistinct](commands/cdistinct.md), [cineq](commands/cineq.md), [cbinscatter](commands/cbinscatter.md) |
| Estimate models | [creghdfe](commands/creghdfe.md), [civreghdfe](commands/civreghdfe.md), [cppmlhdfe](commands/cppmlhdfe.md), [cqreg](commands/cqreg.md), [cregress](commands/cregress.md) (`creg`), [clogistic](commands/clogistic.md), [cprobit](commands/cprobit.md), [cpsmatch](commands/cpsmatch.md) |
| Remove fixed effects | [chdfe](commands/chdfe.md) |

## Reference

- [Additional features](FEATURES.md)
- [Compatibility with the original commands](COMPATIBILITY.md)
- [File-format compatibility](IO_PARITY.md)
- [Attribution and pinned reference versions](ATTRIBUTION.md)

## Build, test, and contribute

- [Developer guide](development/README.md)
- [Platform and build requirements](development/PLATFORMS.md)
- [Code and documentation style](development/STYLE.md)
- [Command implementations](development/COMMAND_INVENTORY.md)
- [Tests](../tests/README.md) and [option coverage](OPTION_COVERAGE.md)
- [Generated import tables](../tools/generation/README.md)

## Benchmarks

- [Run timing comparisons](performance/README.md)
- [Published results](benchmarks/readme_profile/results.md)
- [HDFE comparisons](performance/HDFE_DATASETS.md)
