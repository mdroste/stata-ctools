# csample

Draw a random sample without replacement using Stata's `sample` syntax
or the `count(#)` option.

`csample` is pinned to `sample.ado` 2.4.0 (January 20, 2021). See
[Attribution](../ATTRIBUTION.md#csample).

## Overview

Within the observations selected by `if` and `in`, `csample` drops those not
drawn; observations outside that selection stay in the dataset. The number
after `csample` is a percentage from 0 to 100, and the number of observations
drawn is rounded to the nearest integer, separately within each `by()` group.
With `count` or `count(#)`, the number is a count of observations instead, and
a group with fewer observations is kept whole.

**Check the count before sampling.** `csample -1, count` displays a message,
drops every eligible observation and returns success. `csample, count(-1)`
stops with error 125 and leaves the data intact. Use `count(#)` if an
invalid negative count should stop your do-file.

On nonempty data, 100 percent or a count of at least `_N` exits before
evaluating the selection, sorting or updating the stored scalars.

For plugin draws, the entire input dataset must fit within 2,147,483,647
observations (error 920), even with `if` or `in`. Calls to `sample` use
Stata's own limits.

## Syntax

```stata
csample # [if] [in] [, count by(varlist) pduplicates(#) compat(sample) threads(#) verbose]
csample [if] [in], count(#) [by(varlist) pduplicates(#) compat(sample) threads(#) verbose]
by varlist: csample # [if] [, count ...]
```

## Options

| Option | Description |
|--------|-------------|
| `count` | Interpret the preceding integer as the number to draw. A negative count is treated as zero after a message |
| `count(#)` | Draw up to `#` observations. Specify a nonnegative integer and omit the number before the comma |
| `by(varlist)` | Draw separately within each group. The `by varlist:` prefix is an alternative |
| `pduplicates(#)` | Controls the uniforms in `compat(sample)` only |
| `compat(sample)` | Use `sample` for its exact draw, row order and subsequent RNG state. |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the message |

Both `csample 0, count` and `csample, count(0)` drop every eligible observation.
Combining `by:` with `by()` gives error 190. Omit `in` for grouped draws.
`csample` checks this restriction (error 190) after the early exits for a
full sample or no eligible observations.
Group variables may be numeric, string or `strL` (including binary values) and
missing group values form groups. Weights are not allowed.

## Examples

```stata
* A 10% sample
sysuse auto, clear
csample 10

* Exactly 20 observations
sysuse auto, clear
csample, count(20)

* A 50% sample within each value of foreign
sysuse auto, clear
csample 50, by(foreign)

* Five observations from each group
sysuse auto, clear
csample 5, count by(foreign)

* A reproducible sample
sysuse auto, clear
set seed 12345
csample 25
```

## What the result looks like

After a grouped draw, the data are sorted by the grouping variables.
The fast draw retains the original order within each group. `sample` can
change that order. Without `by()` the fast draw keeps the original order.

`set seed` reproduces a draw with the same data, observation order and
options.

## Stored results

`csample` stores the following global scalars, read with
`scalar(_csample_...)`:

| Result | Description |
|--------|-------------|
| `_csample_nobs` | Number of observations eligible for sampling |
| `_csample_kept` | Number of eligible observations kept |
| `_csample_dropped` | Number of eligible observations dropped |
| `_csample_ngroups` | Number of groups |
| `_csample_threads` | Number of threads used |

If the dataset is empty or the selection is evaluated and no observations
qualify, the counts and `_csample_threads` are zero and no sort occurs.
On nonempty data, `csample 100` and counts of at least `_N` skip the selection
entirely. Even `csample 100 if 0` leaves these scalars absent or unchanged
from a previous call. Calls delegated to `sample` also leave them unchanged.

## Differences from sample

- `csample` and `sample` use different random-number generators, so the same
  seed need not select the same observations. Under `version 6` or earlier,
  `csample` calls `sample`, so old scripts reproduce their samples;
  `threads()` and `verbose` are then ignored.
- Without `by()`, the kept observations keep their original order; `sample`
  leaves them in random order.
- `count(#)` accepts only nonnegative integers. The positional count
  follows `sample`'s rule for negative values.
- With `by()`, `csample` retains the input order within each group. `sample`
  may permute ties. `compat(sample)` uses the caller's version of `sample`
  and reproduces both the row order and the subsequent random stream.
  It translates `count(#)` and forwards `pduplicates()`. It leaves plugin
  scalars unchanged and ignores `threads()` and `verbose`.
- For small whole-data draws, the plugin retains the overwritten prefix
  through publication of its result scalars. If a scalar write fails, it
  writes the prefix back. This uses the same buffer as the original move.
  A host failure during recovery or a subsequent Stata error during
  truncation can still leave partial changes.

## Performance

The README speedups come from the benchmark profile, which runs `csample 10`
on its 20-variable datasets (see the
[published results](../benchmarks/readme_profile/results.md) and
[how the comparison is run](../performance/README.md#run-from-stata)).
One timed pass after an untimed warm-up of the ctools command, StataNow 19.5 MP
with 4 processors for `sample`, 12 threads for ctools, on an Apple M4 Pro:

| Observations | `sample` | `csample` | Speedup |
|-------------:|---------:|----------:|--------:|
| 1M | 0.192 s | 0.024 s | 8.0× |
| 10M | 3.147 s | 0.278 s | 11.3× |
| 25M | 8.535 s | 0.746 s | 11.4× |
