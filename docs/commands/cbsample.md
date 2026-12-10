# cbsample

Draw a bootstrap sample with replacement. `cbsample` has the syntax and
results of Stata's `bsample`.

`cbsample` is pinned to `bsample.ado` 2.0.8 (January 17, 2025). See
[Attribution](../ATTRIBUTION.md#cbsample).

## Overview

A sampling unit is an observation, or a cluster with `cluster()`. By default,
the number of draws in each stratum equals its original number of sampling
units. The sample replaces the data in memory: selected observations are
repeated as many times as they were drawn, and the others, including those
outside `if`/`in` or with missing strata, are dropped. With clusters of
unequal size, the number of observations can differ from the original.

With `weight()`, the data are kept and the draw counts are stored in a
variable instead.

## Syntax

```stata
cbsample [exp] [if] [in] [, strata(varlist) cluster(varlist) idcluster(newvar) ///
    weight(varname) threads(#) verbose]
```

`exp` is the number of draws within each stratum, such as `50` or `_N/2`. It
is evaluated in the sample, or within each stratum with `strata()`, where `_N`
is the number of observations in the stratum. It must be a constant integer
(otherwise error 198) and between 1 and the number of sampling units in each
stratum (otherwise error 498). As with `bsample`, a sample or stratum with a
single cluster exits with error 460 ("singleton cluster detected").

## Options

| Option | Description |
|--------|-------------|
| `strata(varlist)` | Resample independently within each stratum. Missing strata are excluded; cluster values reused across strata are separate units |
| `cluster(varlist)` | Resample whole clusters instead of observations |
| `idcluster(newvar)` | Number each drawn copy of a cluster, so a cluster drawn twice becomes two clusters; requires `cluster()`, cannot be combined with `weight()`. An existing variable of that name is replaced |
| `weight(varname)` | Keep all observations and overwrite this existing numeric variable with the number of times each was drawn (0 if not drawn) |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown |

`strata()` and `cluster()` variables may be `strL` (including binary values).

With `idcluster()`, the copies are numbered 1, 2, … in cluster order,
continuing across strata in stratum order; under `version 13` or earlier the
numbering restarts in each stratum. When a stratum draws fewer clusters than
it has, the copies are numbered in random order. The data are sorted by
strata, the new variable and the original observation order. The expanded
sample may have at most 2,147,483,647 observations.

## Examples

```stata
* A bootstrap sample of the original size
sysuse auto, clear
cbsample

* 50 draws
sysuse auto, clear
cbsample 50

* Store draw counts instead of resampling
sysuse auto, clear
generate double bsweight = 0
cbsample, weight(bsweight)
regress price mpg [fw=bsweight]

* Stratified
sysuse auto, clear
generate double bsweight = 0
cbsample, strata(foreign) weight(bsweight)

* Cluster bootstrap
webuse nlswork, clear
generate double bsweight = 0
cbsample, cluster(idcode) weight(bsweight)

* Cluster bootstrap for a panel estimator
webuse nlswork, clear
cbsample, cluster(idcode) idcluster(newid)
xtset newid year
```

`set seed` reproduces a draw with the same data, observation order and
options.

## If something fails

Without `weight()`, `cbsample` drops and repeats observations in place and
keeps no copy of the dataset, like `bsample`. Break takes effect only after
the sample is complete. If an error occurs while the sample is being expanded
(for example, for lack of memory), the data are left partly sampled, and an
existing `idcluster()` variable has already been replaced. Run `preserve`
first if you cannot reload the data.

## Stored results

`cbsample` stores the following global scalars, read with
`scalar(_cbsample_...)`:

| Result | Description |
|--------|-------------|
| `_cbsample_n_selected` | Number of distinct observations drawn at least once |
| `_cbsample_total_weight` | Sum of the draw counts; the size of the expanded sample |
| `_cbsample_nobs` | Number of eligible observations |
| `_cbsample_threads` | Number of threads used |
| `_cbsample_nclusters` | Number of clusters (with `cluster()`) |
| `_cbsample_nstrata` | Number of strata (with `strata()`) |

## Differences from bsample

- `cbsample` and `bsample` need not draw the same sample from the same seed.
  Under `version 7` or earlier, `cbsample` calls `bsample`'s old algorithm
  (`bsample_7`), so old scripts reproduce their resamples; `threads()` and
  `verbose` are then ignored.

## Performance

The README speedups come from the benchmark profile, which runs `cbsample`
without options on its 20-variable datasets (see the
[published results](../benchmarks/readme_profile/results.md) and
[how the comparison is run](../performance/README.md#run-from-stata)).
One timed pass after an untimed warm-up of the ctools command, StataNow 19.5 MP
with 4 processors for `bsample`, 12 threads for ctools, on an Apple M4 Pro:

| Observations | `bsample` | `cbsample` | Speedup |
|-------------:|----------:|-----------:|--------:|
| 1M | 0.192 s | 0.055 s | 3.5× |
| 10M | 3.010 s | 0.569 s | 5.3× |
| 25M | 8.387 s | 1.463 s | 5.7× |
