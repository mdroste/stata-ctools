# Compatibility

Most commands use the syntax of the command they replace.
[Attribution](ATTRIBUTION.md) lists the reference versions used for testing.
When ctools delegates a request, the installed command handles it.
Use `help command` for the complete syntax and restrictions.

## Before switching

- `cwinsor` changes the source in place. Use `compat(winsor2)` or
  `compat(gstats)` for the original suffix and storage conventions.
  With `compat(winsor2) by() replace`, winsorization changes excluded
  observations and extended missing values to `.`. Trimming preserves both.
- To reproduce a decomposition use `cineq x, bygroup(g)` or
  `cineq x, by(g) compat(ineqdeco)`. Use `compat(ineqdec0)` for nonpositive
  incomes. Plain `by(g)` gives separate estimates, including a missing-key group.
- `cbinscatter, savedata(stem) compat(binscatter)` writes `stem.csv` and
  `stem.do`. Use an explicit `.dta` path for a Stata dataset.
- For exact replication of a randomized workflow, restore the input order,
  RNG state and sort seed. Use `compat(sample)` or `compat(bsample)` for
  the draw. Use `compat(merge)` if tied keys determine record pairs.
- Use `compat(sort)` to keep a prior command's `r()` results. With `csort`
  alone, `r(N)` counts all observations in memory, even with `in`.

## Choosing a compatibility mode

Specify a mode on the call where the distinction matters. Some modes select
a ctools implementation of the reference rules. Others call the installed
original, which can take longer and requires its dependencies. Check the
[execution paths](OPTION_COVERAGE.md#execution-paths) and the command guide
for the exact syntax. The installed version can differ from the reference.

| Task | Request | Execution |
|---|---|---|
| Reproduce grouped positional expressions or a weighted percentile boundary | `cegen, compat(egen)` or `ccollapse, compat(collapse)` | Installed command |
| Reproduce Stata's method on a reshape or reversal | `creshape, compat(reshape)` | Installed command honors the saved `favor()` setting |
| Get `generate`'s exact bits from `exp()`, `ln()`, `sin()` and the other C-library functions | `cgenerate ..., exact`, or `ctools, exact(on)` for the session | ctools, with the C library functions Stata itself calls |
| Match headers, separators and precision or select the first workbook tab | `cimport delimited` or `cimport excel` with `compat(import)` | Installed delimited reader. Excel uses the ctools reader unless `locale()` is also specified, which invokes Stata's reader |
| Limit concurrent Parquet decoding | `cimport parquet, favormemory compat(import)` | Plugin decodes one selected column at a time |
| Reject an empty XPORT5 export or apply XPORT8's missing-value mask | `cexport` with `compat(export)` | ctools. The XPORT8 mask can drop all rows with string columns |
| Reproduce `binsreg`'s bin selection or confidence bands, tied donors or duplicate links | `compat(binsreg)`, `compat(psmatch2)` or `compat(reclink)` on the corresponding command | Installed command |
| Fit individual effects with group-level slopes or mobility groups | `creghdfe, compat(reghdfe)` | Installed `reghdfe` |
| Use more than ten expanded absorbed effects | `compat(reghdfe)`, `compat(ivreghdfe)` or `compat(ppmlhdfe)` on the corresponding estimator | Installed command, with its own postestimation methods |
| Replay native sorting or join order | `csort, compat(sort) unstable` or `cjoinby, compat(joinby)` | Stata with the original input order and sort seed |
| Use original quantile starts, trace and cluster thresholds | `cqreg, compat(qreg)` | Stata's `qreg` with its own weight, variance and replay syntax |
| Recover the original weighted IV partial-prediction convention | `predict double u, residuals compat(ivreg2)` after an unabsorbed fit | The auxiliary projection drops estimation weights |
| Replay original range-window callbacks | `crangestat, compat(rangestat)` | Reuse identical intervals unless row-specific exclusions or `nocheck` prevent it |

## Command overview

`aw`, `fw`, `pw`, and `iw` denote Stata weight types. A dash means weights are
not accepted. Follow a command link for its detailed differences.

| Command | Replaces | Weights | Main differences |
| --- | --- | --- | --- |
| [cimport](commands/cimport.md) | import | — | Adds Parquet. Without `sheet()`, Excel import takes the first worksheet in the file, not the first tab. Mixed columns with large integers use `double`. FRED and Haver use Stata. See [file-format compatibility](IO_PARITY.md). |
| [cexport](commands/cexport.md) | export | — | Adds Parquet and SAS (`.sas7bdat`). An empty XPORT5 selection writes nothing. See [file-format compatibility](IO_PARITY.md) for conversions and metadata. |
| [cdistinct](commands/cdistinct.md) | distinct | — | Follows version 1.4.3; SSC distributes 1.2.1. With `in`, every variable uses the same observations. |
| [csummarize](commands/csummarize.md) | summarize | aw/fw/iw | Same output and the same bits in `r()`. A sum or variance too large for a double is `.`, where `summarize` can leave a blank. |
| [cegen](commands/cegen.md) | egen | — | Grouped sums and ties use observation order. Unsupported functions and long strings fall back to `egen`; see the guide for numerical limits. |
| [cgenerate](commands/cgenerate.md) | generate | — | `exp()`, `ln()`, `sin()` and eleven other functions use ctools' own routines by default, within 2 units in the last place of `generate`'s values; `exact` gives `generate`'s bits. Expressions outside its C grammar, `strL` results and small datasets (below 20,000 to 300,000 observations, by statement) run `generate`. |
| [creplace](commands/creplace.md) | replace | — | Exploratory. Accelerates supported expressions on large datasets; other cases run `replace`. |
| [chdfe](commands/chdfe.md) | hdfe | aw/fw/pw | Supports categorical effects and slopes. Solver iteration counts can differ. |
| [csort](commands/csort.md) | sort | — | Stable by default. `in` ranges and datasets containing `strL` use `sort, stable`. Replaces the caller's `r()` unless `compat(sort)` is requested. |
| [cmerge](commands/cmerge.md) | merge | — | Keys must have matching string/numeric types, even with `force`. Failed `assert()` leaves the merged data in memory. |
| [cappend](commands/cappend.md) | append | — | Same result, messages and return codes. A failure leaves the data in memory as they were, where `append` keeps the files appended before the error. Files with `strL`s, older formats, URLs and small files use `append`. |
| [cjoinby](commands/cjoinby.md) | joinby | — | Pairs follow master order, then using order. Keys cannot be `strL`. |
| [cfuzzyjoin](commands/cfuzzyjoin.md) | reclink / matchit / strgroup | — | `match` and `link` compare full text. Use `longtext` for grouping beyond 2,045 bytes. Duplicate pairing, ties, and blank trimming have documented differences. |
| [creshape](commands/creshape.md) | reshape | — | `favor()` records the method. `compat(reshape)` uses it. The default plugin path avoids the file-backed method. |
| [csql](commands/csql.md) | New command | — | SQL numeric missing values become `NULL` and return as `.`. SQL names ignore case; check integer and metadata limits. |
| [cineq](commands/cineq.md) | ineqdeco / ineqdec0 | aw/fw/pw/iw | `by()` gives separate estimates unless a reference mode requests decomposition. `bygroup()` always requests decomposition. |
| [ccollapse](commands/ccollapse.md) | collapse | aw/fw/pw/iw | Summation and weighted-percentile boundaries can differ through rounding. `strL` sources or groups use `collapse`. |
| [cstatsby](commands/cstatsby.md) | statsby | aw/fw/iw | Needs Stata 16 (frames); earlier versions, `noisily`, `trace`, no `by()` and commands that read observations by number use `statsby`. Each group's command runs on a copy of its observations; a command that changes them stops with error 459. |
| [csample](commands/csample.md) | sample | — | The fast draw retains input order within groups. `compat(sample)` reproduces the reference draw and subsequent RNG state. |
| [cbsample](commands/cbsample.md) | bsample | — | Draws and row order can differ even with `weight()`. Use `compat(bsample)` for replication. |
| [cencode](commands/cencode.md) | encode | — | Accepts multiple variables and `replace`; adds `r(N_unique)` and `r(N_vars)`. |
| [cdecode](commands/cdecode.md) | decode | — | Accepts multiple variables and `replace`; adds `r(N_vars)` and `r(N_plugin)`. |
| [cdestring](commands/cdestring.md) | destring | — | Adds `if` and `in`. With `percent`, a percent sign among the selected values triggers scaling for that variable. |
| [cinterpolate](commands/cinterpolate.md) | ipolate / cipolate | — | Linear by default; `cubic` uses local four-point interpolation. Keeps row order. See [upgrading](UPGRADING.md). |
| [ctsfill](commands/ctsfill.md) | tsfill | — | Adds `generate()` and `r(N_added)`. Off-grid times, added times that the time variable's storage type cannot hold, and datasets above the plugin limit use `tsfill`. |
| [csplit](commands/csplit.md) | split | — | Uses `split` syntax; adds `r(nvars)`. Unsupported string cases use `split`. |
| [crangejoin](commands/crangejoin.md) | rangejoin | — | `by()` keys cannot be `strL`. Output is limited to 2,147,483,647 observations. |
| [cgeonear](commands/cgeonear.md) | geonear / geodist | — | Wide output keeps existing columns and lists them in `r(skipped)`. Rename old results before interpreting new neighbors. Ties use neighbor IDs. `compat(geonear)` accepts `strL` neighbor IDs. |
| [cwinsor](commands/cwinsor.md) | winsor2 / gstats winsor | aw/fw/iw/pw | Modifies source variables by default. Weights follow `gstats winsor`; output types depend on grouping and output options. |
| [cbinscatter](commands/cbinscatter.md) | binscatter / binsreg | aw/fw/pw/iw | `method(binsreg)` computes fixed-bin means and retains singleton groups. `compat(binsreg)` runs installed `binsreg`; `compat(binscatter7)` reproduces version 7's weighted ties and subsample draws. |
| [crangestat](commands/crangestat.md) | rangestat | aw/fw/iw/pw | Adds weights, percentiles, and `excludeby()`. Weighted percentiles follow `_pctile`; summation and variance rounding can differ. |
| [creghdfe](commands/creghdfe.md) | reghdfe | aw/fw/pw | Solver choices and some covariance corrections differ. Weighted `individual()` models use weighted least squares; see the guide for restrictions. |
| [civreghdfe](commands/civreghdfe.md) | ivreghdfe | aw/fw/pw; iw without absorb() | The default projection retains rank safeguards. `compat(ivreghdfe)` uses the original omission and inference rules. Use `compat(ivreg2)` without absorption. |
| [cppmlhdfe](commands/cppmlhdfe.md) | ppmlhdfe | aw/fw/pw | Extreme offsets and exposures can produce rounding differences. |
| [cqreg](commands/cqreg.md) | qreg | fw/iw/pw | `iterate()` limits each interior-point solve. Version 12 and earlier use historical `qreg`, including analytic weights. Negative iweights and `absorb()` are unavailable. |
| [cregress](commands/cregress.md) | regress / areg | aw/fw/iw/pw | `vce(hac)`, more than eight cluster variables, and HC2/HC3 with clusters or `dfadjust` run `regress`; HC2/HC3 with `absorb()` run `areg`; more than one absorbed effect runs `creghdfe`. `suest`, `dfbeta` and the diagnostic plots (`avplot`, `rvfplot`, ...) do not accept its results. |
| [clogistic](commands/clogistic.md) | logit | fw/iw/pw | Posts `e(cmd)` `logit`. `from()`, `technique()` and `constraints()` run `logit`. One cluster variable at most, as in `logit`. Where `logit`'s last step is below the rounding of its log likelihood, estimates can differ by about 1e-7 standard errors. |
| [cprobit](commands/cprobit.md) | probit | fw/iw/pw | As `clogistic`, with `probit`. |
| [cpsmatch](commands/cpsmatch.md) | psmatch2 | — | Follows version 4.1.0. Tied-neighbor matching and some error cases differ; see below. |

## cpsmatch matching

With `ties` and more than one neighbor, `cpsmatch` includes each donor at or
within the k-th distance once. `psmatch2` can reuse a donor or omit donors tied
at that distance. Distinct scores can still have equal distances.
Use `compat(psmatch2)` to reproduce the original donor multiplicities.
See [matching details](commands/cpsmatch.md#matching-details).

## cpsmatch standard errors

`cpsmatch` follows `psmatch2` 4.1.0. Its default and `ai()` standard errors
differ from ctools 1.3.1 and earlier. See [Upgrading](UPGRADING.md) and the
[standard-error definitions](commands/cpsmatch.md#standard-errors).

## String variables

String support depends on the command and the variable's role. Fixed-length
strings can contain up to 2,045 bytes. A `strL` variable can hold longer text
or binary data, but some commands reject those values or use Stata to process them.

| Command or role | `strL` behavior |
| --- | --- |
| `cencode`, `cdecode`, `cdestring`, `csplit`, `cmerge`, `cappend`, `creshape`, `csort` | Use Stata commands where the plugin cannot process the strings. See the command guide for restrictions. |
| `cgenerate`, `creplace` | Run `generate` and `replace` for `strL` results and operands. |
| `cegen` | Passes unsupported string operations and values longer than 2,045 bytes to `egen`. |
| `ccollapse` | Calls `collapse` for `strL` source or grouping variables. |
| `cstatsby` `by()` variables | Cannot be `strL`, as in `statsby` (error 109). |
| `cfuzzyjoin` matching variables | `match` and `link` read full text. For `group` specify `longtext` above 2,045 bytes. Binary matching values cause an error. |
| `chdfe` grouping keys | Text must fit within 2,045 bytes. |
| `cgeonear` identifiers | The plugin requires fixed width. `compat(geonear)` accepts `strL` neighbor IDs. |
| `cjoinby` keys and `crangejoin` `by()` variables | Cannot be `strL`; other variables may be `strL`. |
| `cinterpolate`, `csample`, `cbsample`, `crangestat` and `cdistinct` grouping variables | Any `strL` value. |
| `cwinsor` `by()` variables | Text must fit within 2,045 bytes (error 109 otherwise). |
| `cineq` `by()`, `bygroup()`, `cluster()` and `strata()` variables | Cannot be `strL`. |

For other commands, check the command reference before using long or binary
strings. Import and export support also depends on the file format; see
[file-format compatibility](IO_PARITY.md).

## Observation limits

The Stata plugin interface uses signed 32-bit observation indices. A dataset
with more than 2,147,483,647 rows can exceed that limit even with a small
`if` or `in` selection. An expansion can also exceed the limit when each input
fits. The installed Stata edition, host memory and file formats impose
separate limits.

- `cappend`, `cdecode`, `cdistinct`, `cgenerate`, `clogistic`, `cprobit`,
  `cqreg`, `cregress`, `creplace`, `creshape`, `csort`, `csplit`, `cstatsby` and
  `ctsfill` use the original command for oversized data; keep to its syntax
  there. `cencode` does so for one source with `generate()`, and `cdestring`
  without `if` or `in`.
- Use `compat(sample)`, `compat(bsample)`, `compat(merge)`, `compat(joinby)`,
  `compat(egen)`, `compat(collapse)`, `compat(cipolate)` with `cubic`, or
  `compat(rangejoin)` to request an original command before the plugin size check. Explicit original
  estimator modes likewise bypass the signed index limit. Their own
  dependencies and limits still apply.
- For panel growth above the limit, request `compat(tsfill)` up front.
  The default stops before resizing. Bootstrap counts are checked against
  Stata's capacity and `idcluster()` requires the expanded rows to fit the
  plugin. `cfuzzyjoin` checks both inputs and the number of output pairs.
- For supported native writers see [file-format limits](IO_PARITY.md).
  Other compiled operations can still reject an oversized input with
  error 920. Splitting a dataset can alter ranks, the RNG stream or
  matching results.

## When a command fails

Recovery depends on the command and options:

| Command | Default recovery |
| --- | --- |
| `cmerge`, `cappend`, `cjoinby`, `crangejoin`, `cwinsor`, `crangestat` | Restore changes after an error or Break. A failed `cmerge, assert()` leaves the merged data in memory, as `merge` does. |
| [`creghdfe`](commands/creghdfe.md#errors) | The compiled estimator removes new output variables on failure. Early validation errors can leave previous estimates in `e()`. Errors after sample preparation starts clear `e()`. A successful fit drops existing `__hdfe*` variables even without `savefe`. |
| [`cppmlhdfe`](commands/cppmlhdfe.md) | As `creghdfe`: early errors keep the previous estimates and later ones clear `e()`. Saved outputs replace existing variables only after the fit succeeds. |
| [`civreghdfe`](commands/civreghdfe.md) | New output variables are not created. Most errors, including rejected options, clear `e()`; store estimates you need first. |
| [`chdfe`](commands/chdfe.md) | The data are unchanged. `chdfe` posts its own `e()` results, so it replaces the active estimates on success and clears them on failure. |
| `cgeonear`, `cfuzzyjoin` | Restore the original data after an error or Break. |
| `ccollapse`, `cstatsby` | Replace the data only when the result dataset is complete. An error or Break leaves them unchanged. |
| `cimport delimited`, `cimport excel`, `cimport parquet` | The compiled readers restore the original data after an error or Break. [Delegated imports](IO_PARITY.md) use Stata's recovery rules. |
| `cimport sas`, `spss`, `sasxport5`, `sasxport8`, `dbase`, `shp` | Clear the data before reading. Use `snapshot` to protect the original dataset. |
| [`csql`](commands/csql.md) | A late error in `scalar()` or `local()` leaves completed writes in place. If `replace` fails during storage, existing variables can retain changes. |
| `creshape` | Restores the original data if reshaping fails. Break takes effect after the command finishes. |
| `csample` | If a plugin result write fails after compaction, the plugin restores the prefix from its existing buffer. A failed recovery write or later truncation error can leave incomplete data. |
| [`csort`](commands/csort.md) | Keeps no recovery copy. Break waits until the sort finishes. If a sorted value cannot be written, `csort` restores row order. With 100,000 or more observations, `csort` may empty the dataset while the plugin holds the sorted rows. If Stata then cannot allocate them again, they are lost. `nosortedby` never does this. |
| [`ctsfill`](commands/ctsfill.md) | Puts the original data back. If that fails, it keeps them: free memory and type `ctsfill, restore` before any other ctools command. |
| [`cbsample`](commands/cbsample.md#if-something-fails) | An expansion error can leave partly sampled data. With `compat(bsample)`, even a size error can drop an existing `idcluster()` variable. |

Where supported, `snapshot` uses `preserve` to protect the whole dataset.
Stata may write that copy to disk. `fast` skips recovery and can leave the
data partly changed after a failure. The two options cannot be combined.
`creshape`, `csort`, `ctsfill`, `csample` and `cbsample` have neither option.

Recovery can use frames, saved columns, or `preserve`, depending on the command
and Stata version. Stata 14 and 15 use `preserve` for operations that use frames
in later releases. Run `preserve` yourself when you need protection beyond a
command's default recovery.

If a command reports incomplete or partly modified data, reload the data
before continuing. See each command's reference for output-name restrictions
and options that overwrite existing variables.

## Estimation errors

- **One cluster.** A clustered covariance matrix isn't defined with a single cluster. `creghdfe` exits with error 498. `civreghdfe` and `cppmlhdfe` require at least two retained clusters in each dimension and exit with error 459. `cqreg` posts a zero covariance with `e(rank)` 0 and displays no standard errors, as `qreg` does. `cregress`, `clogistic` and `cprobit` post the coefficients without standard errors, as `regress`, `logit` and `probit` do.
- **No convergence.** Exhausting the fixed-effect solver's iterations in `creghdfe`, `civreghdfe`, or `cppmlhdfe`, or the PPML iterations in `cppmlhdfe`, gives error 430 instead of estimates (`creghdfe ..., abort(0)` keeps the projection with `e(converged)` 0). Numerical breakdown of the fixed-effect solver gives error 498, even with `abort(0)`. `clogistic` and `cprobit` display "convergence not achieved" and post their last estimates with `e(converged)` 0, as `logit` and `probit` do. `civreghdfe, cue` prints a warning when its search reaches 100 iterations and posts the last estimates with return code 0.

## Performance

Speedups depend on the number of observations and variables, variable types, options, hardware, and thread count. In some cases ctools is slower than the command it replaces. See the [benchmarks](performance/README.md) for measured results.
