# csample

Draw a random sample without replacement. `csample` has the syntax, messages
and return codes of Stata's `sample`.

`csample` is pinned to `sample.ado` 2.4.0 (January 20, 2021). See
[Attribution](../ATTRIBUTION.md#csample).

## Overview

Within the observations selected by `if` and `in`, `csample` drops those not
drawn; observations outside that selection stay in the dataset. The number
after `csample` is a percentage from 0 to 100, and the number of observations
drawn is rounded to the nearest integer, separately within each `by()` group.
With `count` or `count(#)`, the number is a count of observations instead, and
a group with fewer observations is kept whole.

With 100 percent, or a count of at least `_N`, nothing is dropped and nothing
is displayed. A negative count is treated as zero, after a message.

## Syntax

```stata
csample # [if] [in] [, count by(varlist) pduplicates(#) threads(#) verbose]
csample [if] [in], count(#) [by(varlist) pduplicates(#) threads(#) verbose]
by varlist: csample # [if] [in] [, count ...]
```

## Options

| Option | Description |
|--------|-------------|
| `count` | `#` is a number of observations, not a percentage |
| `count(#)` | Draw up to `#` observations; the same as `#, count`. Cannot be combined with a `#` before the comma. `count(0)` drops every observation in the sample |
| `by(varlist)` | Sample separately within each group of `varlist`; the `by varlist:` prefix does the same |
| `pduplicates(#)` | Accepted for `sample` compatibility (an undocumented `sample` option); no effect |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the message |

Group variables may be numeric, string or `strL` (including binary values);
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

With `by()`, the data are left sorted by the `by()` variables, with the kept
observations in their original order within each group, as with `sample`.
Without `by()`, the kept observations stay in their original order.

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

If no observations are eligible, the counts and `_csample_threads` are 0.

## Differences from sample

- `csample` and `sample` use different random-number generators, so the same
  seed need not select the same observations. Under `version 6` or earlier,
  `csample` calls `sample`, so old scripts reproduce their samples;
  `threads()` and `verbose` are then ignored.
- Without `by()`, the kept observations keep their original order; `sample`
  leaves them in random order.
- `count(#)` is an alternative to `sample`'s `#, count`.
- `pduplicates()` is accepted and has no effect.
- If Stata refuses a result-scalar write after the small-sample compaction
  succeeds, `csample` can exit with an error before dropping observations,
  while some original rows have already been overwritten. This late host-error
  path does not restore the original dataset. Full rollback is deferred to
  preserve sampling speed; normal successful draws are unaffected.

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
