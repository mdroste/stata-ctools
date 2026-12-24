# Upgrading

On Windows, run `ctools, update` first in a fresh Stata session. The command
installs the latest GitHub release if it is newer than the installed ado
version. Restart Stata after installation, then run `ctools, version` to
check the ado and plugin versions. See [Installation](INSTALLATION.md#updating-an-installation)
for forced updates and conflicting copies.

## Changes that affect existing do-files

| Earlier installation | Change | Action |
| --- | --- | --- |
| ctools 1.7.0: `cgenerate` | `exp()`, `ln()`, `sin()` and eleven other functions now use ctools' own routines. Their results are within 2 units in the last place of `generate`'s; in 1.7.0 they were the same bit for bit. | For `generate`'s bits add `exact`, or run `ctools, exact(on)` for the session; see [math functions](commands/cgenerate.md#math-functions). |
| ctools 1.7.0 or earlier: `creghdfe` and `chdfe` with heterogeneous slopes | From 50,000 observations, models that also absorb an intercept use a faster solver. `e(ic)` in `creghdfe` and `e(iteration)` in `chdfe` count its steps. Coefficients agree to the tolerance. | To reproduce the old counts, use `technique(map)` in `creghdfe` or name a `transform()` in `chdfe`. |
| ctools 1.7.0 or earlier: `cimport excel` with a column list in which only some names have a column, such as `id=B v` | The names without a column take columns A, B, C, ... among themselves, as in `import excel`. They took the column at their place in the whole list, so `v` was read from B instead of A. | Check data imported with such a list. |
| ctools 1.7.0 or earlier: `civreghdfe` with `liml fuller(#)` | A positive `fuller(#)` applies Fuller's correction also with `liml`, as in `ivreg2`; the fit was unmodified LIML. | For unmodified LIML specify `liml` alone. |
| ctools 1.7.0 or earlier: `suest` after `civreghdfe` | It is refused with error 322, as after `ivreg2`; its standard errors were wrong. | Estimate the equations jointly another way. |
| ctools 1.7.0 or earlier: `cregress` with `absorb()` | `eform()` and `plus` are refused, as in `areg`; they had no effect. `compat(regress)` with more than one absorbed variable is refused; it was ignored. | Remove the option. |
| ctools 1.7.0 or earlier: `csql` with `saving()` to a Parquet, CSV or JSON file | `r(k)` is the number of columns saved; it was 0. `r(changed)` is set only when a statement changes a table. | Use `r(N)` for the number of rows saved. |
| ctools 1.3.1 or earlier: `cpsmatch` | Standard errors now follow `psmatch2` 4.1.0. The default control variance includes all controls on support; ATU and ATE standard errors are reported. | Recheck inference when reproducing older results. Point estimates and matches are unchanged apart from the documented correction outputs. |
| ctools 1.3.1 or earlier: `cpsmatch, ai()` | Population variance is now the default; `samplevar` requests sample variance. The `population` option has been removed. | Replace `ai(#) population` with `ai(#)`. To retain the former sample-variance choice, use `ai(#) samplevar`. Score-estimation corrections may also affect results. |
| An installation containing ctools' `cipolate` | The ctools command is now `cinterpolate`; `cipolate` belongs to the SSC cubic-interpolation package. | Change calls to ctools' old linear command to `cinterpolate`. Check for stale files as described below. |

See [cpsmatch standard errors](commands/cpsmatch.md#standard-errors) for the
definitions and returned results. Changes relative to other commands are
listed in [Compatibility](COMPATIBILITY.md).

## Remove an old ctools cipolate installation

Run `which cipolate` and inspect the file header. Remove `cipolate.ado` and
`cipolate.sthlp` only if they came from ctools; keep files from the SSC package.
Use `cinterpolate` for linear interpolation or add `cubic` for local cubic
interpolation. See the [command guide](commands/cinterpolate.md).
