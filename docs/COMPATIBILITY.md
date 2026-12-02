# Compatibility

Most commands use the syntax of the command they replace. Each follows a
specific reference version, listed in [Attribution](ATTRIBUTION.md).
Use `help command` for the complete syntax and restrictions.

## Before switching

- `cwinsor` replaces source values unless you request new variables.
- Sampling commands can draw different samples from the same seed.
- String limits, recovery after errors, and numerical differences vary by command.
- Some compatibility options are accepted but have no effect.
- `cbinscatter, method(binsreg)` implements fixed-bin means; it does not provide
  the full `binsreg` interface.

## Command overview

`aw`, `fw`, `pw`, and `iw` denote Stata weight types. A dash means weights are
not accepted. Follow a command link for its detailed differences.

| Command | Replaces | Weights | Main differences |
| --- | --- | --- | --- |
| [cimport](commands/cimport.md) | import | — | Parquet support; FRED and Haver use Stata. See [file-format compatibility](IO_PARITY.md). |
| [cexport](commands/cexport.md) | export | — | Parquet support; see [file-format compatibility](IO_PARITY.md) for conversions and metadata. |
| [cdistinct](commands/cdistinct.md) | distinct | — | Follows version 1.4.3; SSC distributes 1.2.1. With `in`, every variable uses the same observations. |
| [cegen](commands/cegen.md) | egen | — | Grouped sums and ties use observation order. Unsupported functions and long strings fall back to `egen`; see the guide for numerical limits. |
| [creplace](commands/creplace.md) | replace | — | Exploratory. Accelerates supported expressions on large datasets; other cases run `replace`. |
| [chdfe](commands/chdfe.md) | hdfe | aw/fw/pw | Supports categorical effects and slopes. Solver iteration counts can differ. |
| [csort](commands/csort.md) | sort | — | Stable by default. `in` ranges and datasets containing `strL` use `sort, stable`. Replaces the caller's `r()` unless `compat(sort)` is requested. |
| [cmerge](commands/cmerge.md) | merge | — | Keys must have matching string/numeric types, even with `force`. Failed `assert()` leaves the merged data in memory. |
| [cjoinby](commands/cjoinby.md) | joinby | — | Pairs follow master order, then using order. Keys cannot be `strL`. |
| [cfuzzyjoin](commands/cfuzzyjoin.md) | reclink / matchit / strgroup | — | `match` supports complete long text; `link` and `group` retain a 2,045-byte limit. Duplicate pairing, ties, and blank trimming have documented differences. |
| [creshape](commands/creshape.md) | reshape | — | Can be mixed with `reshape`. `favor()` has no effect; see the guide for empty data, labels, and large `j` values. |
| [csql](commands/csql.md) | New command | — | SQL numeric missing values become `NULL` and return as `.`. SQL names ignore case; check integer and metadata limits. |
| [cineq](commands/cineq.md) | ineqdeco / ineqdec0 | aw/fw/pw/iw | Retains double precision for weights and intermediates. Adds measures and bootstrap inference. |
| [ccollapse](commands/ccollapse.md) | collapse | aw/fw/pw/iw | Summation and weighted-percentile boundaries can differ through rounding. `strL` sources or groups use `collapse`. |
| [csample](commands/csample.md) | sample | — | The same seed can produce different draws. Without `by()`, retained rows keep their order. A result-publication failure after compaction does not restore overwritten rows; see the documented failure-path gap. |
| [cbsample](commands/cbsample.md) | bsample | — | The same seed can produce different draws. |
| [cencode](commands/cencode.md) | encode | — | Accepts multiple variables and `replace`; adds `r(N_unique)` and `r(N_vars)`. |
| [cdecode](commands/cdecode.md) | decode | — | Accepts multiple variables and `replace`; adds `r(N_vars)` and `r(N_plugin)`. |
| [cdestring](commands/cdestring.md) | destring | — | Uses `destring` syntax and storage rules. |
| [cinterpolate](commands/cinterpolate.md) | ipolate / cipolate | — | Linear by default; `cubic` uses local four-point interpolation. Keeps row order. See [upgrading](UPGRADING.md). |
| [ctsfill](commands/ctsfill.md) | tsfill | — | Adds `generate()` and `r(N_added)`. Off-grid times and datasets above the plugin limit use `tsfill`. |
| [csplit](commands/csplit.md) | split | — | Uses `split` syntax; unsupported string cases use `split`. |
| [crangejoin](commands/crangejoin.md) | rangejoin | — | `by()` keys cannot be `strL`. Output is limited to 2,147,483,647 observations. |
| [cgeonear](commands/cgeonear.md) | geonear / geodist | — | Ties use neighbor identifiers. Existing wide-output names cause an error; `strL` identifiers are unsupported. |
| [cwinsor](commands/cwinsor.md) | winsor2 / gstats winsor | aw/fw/iw/pw | Modifies source variables by default. Weights follow `gstats winsor`; output types depend on grouping and output options. |
| [cbinscatter](commands/cbinscatter.md) | binscatter / binsreg | aw/fw/pw/iw | `method(binsreg)` covers fixed-bin means, not the full `binsreg` interface. It retains singleton groups. |
| [crangestat](commands/crangestat.md) | rangestat | aw/fw/iw/pw | Adds weights, percentiles, and `excludeby()`. Weighted percentiles follow `_pctile`; summation and variance rounding can differ. |
| [creghdfe](commands/creghdfe.md) | reghdfe | aw/fw/pw | Solver choices and some covariance corrections differ. Weighted `individual()` models use weighted least squares; see the guide for restrictions. |
| [civreghdfe](commands/civreghdfe.md) | ivreghdfe | aw/fw/pw; iw without absorb() | Adds bootstrap inference. Absorbed regressors, some estimator/VCE combinations, and weighted prediction differ. |
| [cppmlhdfe](commands/cppmlhdfe.md) | ppmlhdfe | aw/fw/pw | Adds bootstrap and spatial HAC inference. Extreme offsets and exposures can produce rounding differences. |
| [cqreg](commands/cqreg.md) | qreg | fw/iw/pw | Different solvers can select different coefficients at a nonunique optimum. Rejects negative iweights; `absorb()` is unavailable. |
| [cpsmatch](commands/cpsmatch.md) | psmatch2 | — | Follows version 4.1.0. Tied-neighbor matching and some error cases differ; see below. |

## cpsmatch matching

With `ties` and more than one neighbor, `cpsmatch` includes each donor at or
within the k-th distance once. `psmatch2` can reuse a donor or omit donors tied
at that distance. See [matching details](commands/cpsmatch.md#matching-details).

## cpsmatch standard errors

`cpsmatch` follows `psmatch2` 4.1.0. Its default and `ai()` standard errors
differ from ctools 1.3.0 and earlier. See [Upgrading](UPGRADING.md) and the
[standard-error definitions](commands/cpsmatch.md#standard-errors).

## String variables

String support depends on the command and the variable's role. Fixed-length
strings can contain up to 2,045 bytes. A `strL` variable can hold longer text
or binary data, but some commands reject those values or use Stata to process them.

| Command or role | `strL` behavior |
| --- | --- |
| `cencode`, `cdecode`, `csplit`, `cmerge`, `creshape`, `csort` | Use Stata commands where the plugin cannot process the strings. See the command guide for restrictions. |
| `cegen` | Passes unsupported string operations and values longer than 2,045 bytes to `egen`. |
| `ccollapse` | Calls `collapse` for `strL` source or grouping variables. |
| `cfuzzyjoin` matching variables | `match` supports long text; `link` and `group` require text within 2,045 bytes. Binary values cause an error. |
| `chdfe` grouping keys | Text must fit within 2,045 bytes. |
| `cgeonear` identifiers | Cannot be `strL`. |
| `cjoinby` keys and `crangejoin` `by()` variables | Cannot be `strL`; other variables may be `strL`. |

For other commands, check the command reference before using long or binary
strings. Import and export support also depends on the file format; see
[file-format compatibility](IO_PARITY.md).

## When a command fails

Recovery depends on the command and options:

| Command | Default recovery |
| --- | --- |
| `cmerge`, `cjoinby`, `crangejoin`, `cwinsor`, `crangestat` | Restore changes after an error or Break. A failed `cmerge, assert()` leaves the merged data in memory, as `merge` does. |
| `creghdfe` | Removes new output variables and clears estimates after an error or Break. Existing `__hdfe*` variables are dropped at the start of a run. |
| `cimport delimited`, `cimport excel`, `cimport parquet` | Restore the original data after an error or Break. |
| `cimport sas`, `spss`, `sasxport5`, `sasxport8`, `dbase`, `shp` | Clear the data before reading. Use `snapshot` to protect the original dataset. |
| `creshape` | Restores the original data if reshaping fails. Break takes effect after the command finishes. |
| `csort`, `cbsample` | Keep no recovery copy. Break waits until the command finishes. `csort` restores row order if a sorted value cannot be written; a failed sample expansion can leave `cbsample` partly complete. |

Where supported, `snapshot` uses `preserve` to protect the whole dataset.
Stata may write that copy to disk. `fast` skips recovery and can leave the
data partly changed after a failure. The two options cannot be combined.
`creshape`, `csort`, and `cbsample` have neither option.

Recovery can use frames, saved columns, or `preserve`, depending on the command
and Stata version. Stata 14 and 15 use `preserve` for operations that use frames
in later releases. Run `preserve` yourself when you need protection beyond a
command's default recovery.

If a command reports incomplete or partly modified data, reload the data
before continuing. See each command's reference for output-name restrictions
and options that overwrite existing variables.

## Estimation errors

- **One cluster.** A clustered covariance matrix isn't defined with a single cluster. `creghdfe` and `civreghdfe` exit with error 498. `cppmlhdfe` exits with error 459, since it needs at least two clusters in every cluster dimension. `cqreg` posts a zero covariance with `e(rank)` 0 and displays no standard errors, as `qreg` does.
- **No convergence.** Exhausting the fixed-effect solver's iterations in `creghdfe`, `civreghdfe`, or `cppmlhdfe`, or the PPML iterations in `cppmlhdfe`, gives error 430 instead of estimates (`creghdfe ..., abort(0)` keeps the projection with `e(converged)` 0). Numerical breakdown of the fixed-effect solver gives error 498, even with `abort(0)`.

## Performance

Speedups depend on the number of observations and variables, variable types, options, hardware, and thread count. In some cases ctools is slower than the command it replaces. See the [benchmarks](performance/README.md) for measured results.
