# Additional features

Most ctools commands use the syntax of the command they replace. These add
options or capabilities. See [Compatibility](COMPATIBILITY.md) for changed
defaults and restrictions, and the [command index](README.md) for all commands.

| Command | Replaces | Additional features |
| --- | --- | --- |
| [csort](commands/csort.md) | `sort` | Memory-saving `stream()` mode; algorithm selection |
| [cmerge](commands/cmerge.md) | `merge` | `preserve_order(1)` keeps the master's row order; match counts in `r()`; `tempdta` for large merges with `strL` variables |
| [cappend](commands/cappend.md) | `append` | A failed or interrupted call leaves the data in memory as they were, without a copy on disk |
| [cjoinby](commands/cjoinby.md) | `joinby` | Repeatable row order; match counts in `r()` |
| [cgeonear](commands/cgeonear.md) | `geonear`, `geodist` | Nearest neighbors and pairwise distances in one command |
| [cfuzzyjoin](commands/cfuzzyjoin.md) | `reclink`, `matchit`, `strgroup` | Record linkage, similarity joins, and string groups in one command |
| [creshape](commands/creshape.md) | `reshape` | `atwl()` in the basic syntax; handles empty datasets |
| [cimport](commands/cimport.md), [cexport](commands/cexport.md) | `import`, `export` | Parquet import and export; SAS (`.sas7bdat`) export; see [supported formats](IO_PARITY.md) |
| [cencode](commands/cencode.md), [cdecode](commands/cdecode.md) | `encode`, `decode` | Multiple variables per call; replace source variables |
| [cdestring](commands/cdestring.md) | `destring` | `if` and `in`; counts of converted and nonnumeric values |
| [cgenerate](commands/cgenerate.md) | `generate` | `exact` for `generate`'s bits from every function; `threads()` and `verbose`; the short name `cgen` |
| [cegen](commands/cegen.md) | `egen`, `egenmore`'s `xtile()` | `by()` without sorting; extended `xtile()` and `pctile()` options |
| [cinterpolate](commands/cinterpolate.md) | `ipolate`, `cipolate` | `by()` without changing row order |
| [ctsfill](commands/ctsfill.md) | `tsfill` | `generate()` marks added observations; `r(N_added)` counts them; `ctsfill, restore` after a failed recovery |
| [cwinsor](commands/cwinsor.md) | `winsor2` | Weights; `generate()` and `prefix()` outputs; see also `gstats winsor` compatibility |
| [ccollapse](commands/ccollapse.md) | `collapse` | A grouping variable can also be a source variable |
| [cstatsby](commands/cstatsby.md) | `statsby` | `verbose` adds a timing breakdown; an error or Break leaves the data and their sort order as they were |
| [csummarize](commands/csummarize.md) | `summarize` | `threads()` and `verbose`; the short names `csu`, `csum` and `csumm` |
| [cineq](commands/cineq.md) | `ineqdeco`, `ineqdec0` | More inequality measures, shares, Lorenz ordinates, Gini decomposition, bootstrap standard errors, and result datasets |
| [csample](commands/csample.md) | `sample` | `count(#)` as an alternative to `#, count` |
| [crangestat](commands/crangestat.md) | `rangestat` | Percentiles, weights, and `excludeby()` for leave-group-out statistics |
| [creghdfe](commands/creghdfe.md) | `reghdfe` | Spatial HAC covariance; integrated coefficient, fixed-effect, and wild bootstrap inference |
| [civreghdfe](commands/civreghdfe.md) | `ivreghdfe` | Spatial HAC covariance; integrated coefficient, fixed-effect, and wild bootstrap inference |
| [cppmlhdfe](commands/cppmlhdfe.md) | `ppmlhdfe` | Spatial HAC covariance; integrated coefficient, fixed-effect, and score bootstrap inference |
| [cqreg](commands/cqreg.md) | `qreg` | Clustered standard errors |
| [cregress](commands/cregress.md) | `regress`, `areg` | One command for both; the short name `creg`; more than one absorbed effect runs `creghdfe` |
| [clogistic](commands/clogistic.md), [cprobit](commands/cprobit.md) | `logit`, `probit` | `threads()` and `verbose` only; results, notes, iteration log and postestimation are the originals' |
| [cbinscatter](commands/cbinscatter.md) | `binscatter`, `binsreg` | Several absorbed effects; more than 100 bins; `method(binsreg)` for fixed-bin covariate adjustment. `compat(binsreg)` runs the installed `binsreg` for confidence bands and optimal bins |
| [csql](commands/csql.md) | New command | DuckDB SQL on Stata data and files, with results saved in memory or on disk |

## Threads

By default, ctools uses at most one thread per available CPU, up to 16.
Use `ctools, threads(#)` for the session or add `permanently` to save the
setting. A command's `threads(0)` uses that setting. See `help ctools` for
environment variables and platform limits.
