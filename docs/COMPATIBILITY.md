# Compatibility

Most ctools commands use the same syntax as the commands they replace.
Check these defaults before changing a do-file.

| Command | What changes |
| --- | --- |
| [`cwinsor`](commands/cwinsor.md) | **`cwinsor income` overwrites `income`.** To keep `income` and create `income_w`, use `cwinsor income, compat(winsor2)`. |
| [`csort`](commands/csort.md) | Ties keep their original order. `csort` replaces the previous command's `r()` results. Use `compat(sort)` to keep them. |
| [`cineq`](commands/cineq.md) | `by(region)` estimates inequality separately for each region. To decompose inequality into within- and between-region components, use `bygroup(region)`. |
| [`cimport excel`](IO_PARITY.md#import) | `cimport` reads the first worksheet, skipping chart tabs. Use `sheet()` to choose a worksheet. |
| [`cbinscatter`](commands/cbinscatter.md#saving-bin-data) | By default, `savedata(plot)` writes `plot.dta`, `plot.csv` and `plot.do`. Add `compat(binscatter)` for just the CSV and do-file. |
| [`cregress`](commands/cregress.md) | To use `suest`, `dfbeta` or diagnostic plots such as `rvfplot` after estimation, add `compat(regress)`. |

## Reproducing results

For random samples, restore the observation order and the state of the
random number generator. Use `compat(sample)` with [`csample`](commands/csample.md)
or `compat(bsample)` with [`cbsample`](commands/cbsample.md) to reproduce
the original draw and subsequent draws.

If ties matter, restore the original order and sort seed. Use
`csort id, compat(sort) unstable` to reproduce Stata's order within ties.
For a many-to-many merge, add `compat(merge)` to [`cmerge`](commands/cmerge.md)
to reproduce the pairings.

| Command | What can differ | How to match the original |
| --- | --- | --- |
| [`cgenerate`](commands/cgenerate.md#math-functions) | Rounding of `ln()`, `exp()` and similar functions | `exact` |
| [`ccollapse`](commands/ccollapse.md) | Which observations determine a weighted percentile | `compat(collapse)` |
| [`cpsmatch`](commands/cpsmatch.md#matching-details) | Which controls enter the estimate when several neighbors tie | `compat(psmatch2)` |
| [`cqreg`](commands/cqreg.md) | Starting values and clustered standard errors | `compat(qreg)` |
| [`creghdfe`](commands/creghdfe.md) | Some clustered standard errors and weighted estimates with `individual()` | `compat(reghdfe)` |
| [`civreghdfe`](commands/civreghdfe.md) | Which regressors or instruments the estimator drops after removing fixed effects | `compat(ivreghdfe)` |

Some `compat()` options run the original command. In those cases, Stata
uses the version you have installed. See the [versions used for comparison](ATTRIBUTION.md)
and the [command guides](README.md) for details.

## Observation limits

The ctools plugin handles up to **2,147,483,647 observations**. The limit
applies to the whole dataset, even with `if` or `in`. A join can exceed it
even when both inputs fit. For larger datasets, use the original command.

## When a command fails

When a command offers `snapshot`, use it to save a copy of your data for
recovery. This matters for [SAS, SPSS, XPORT, dBase and shapefile imports](IO_PARITY.md#when-an-import-or-export-fails),
which clear your data before reading the file. `fast` skips recovery and
can leave partial changes.

If `ctsfill` reports that it still holds your data, free memory and run
`ctsfill, restore` **before any other ctools command**.
