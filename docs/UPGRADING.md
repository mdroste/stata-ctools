# Upgrading

On Windows, run `ctools, update` first in a fresh Stata session. The command
installs the latest GitHub release if it is newer than the installed ado
version. Restart Stata after installation, then run `ctools, version` to
check the ado and plugin versions. See [Installation](INSTALLATION.md#updating-an-installation)
for forced updates and conflicting copies.

## Changes that affect existing do-files

| Earlier installation | Change | Action |
| --- | --- | --- |
| ctools 1.3.0 or earlier: `cpsmatch` | Standard errors now follow `psmatch2` 4.1.0. The default control variance includes all controls on support; ATU and ATE standard errors are reported. | Recheck inference when reproducing older results. Point estimates and matches are unchanged apart from the documented correction outputs. |
| ctools 1.3.0 or earlier: `cpsmatch, ai()` | Population variance is now the default; `samplevar` requests sample variance. The `population` option has been removed. | Replace `ai(#) population` with `ai(#)`. To retain the former sample-variance choice, use `ai(#) samplevar`. Score-estimation corrections may also affect results. |
| An installation containing ctools' `cipolate` | The ctools command is now `cinterpolate`; `cipolate` belongs to the SSC cubic-interpolation package. | Change calls to ctools' old linear command to `cinterpolate`. Check for stale files as described below. |

See [cpsmatch standard errors](commands/cpsmatch.md#standard-errors) for the
definitions and returned results. Changes relative to other commands are
listed in [Compatibility](COMPATIBILITY.md).

## Remove an old ctools cipolate installation

Run `which cipolate` and inspect the file header. Remove `cipolate.ado` and
`cipolate.sthlp` only if they came from ctools; keep files from the SSC package.
Use `cinterpolate` for linear interpolation or add `cubic` for local cubic
interpolation. See the [command guide](commands/cinterpolate.md).
