# cbsample

Draw a bootstrap sample with replacement using the syntax of Stata's `bsample`.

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

Choose a new name for `idcluster()`. A successful draw replaces an existing
variable of that name. With `compat(bsample)`, a failed draw can also drop it.
Use `preserve` first if you need the original data.

## Syntax

```stata
cbsample [exp] [if] [in] [, strata(varlist) cluster(varlist) idcluster(newvar) ///
    weight(varname) compat(bsample) threads(#) verbose]
```

`exp` gives the number of draws. It must be a constant integer within each
stratum (error 198), between 1 and the number of eligible sampling units
there (error 498). A sample or stratum with a single cluster gives error 460.

- Without `strata()`, `_N` counts every observation in memory. With 74 rows,
  `cbsample _N/2 in 1/50` draws 37 observations from the first 50. To draw 25,
  [count the eligible observations first](#examples). A subscript such as
  `x[1]` uses the order with eligible rows first, sorted by cluster if specified.
- With `strata()`, `_N` counts eligible observations within the current
  stratum. The number of draws can differ across strata.

In both cases `_N` counts observations even when sampling clusters.
If `_N` is odd, `_N/2` fails the integer requirement.

## Options

| Option | Description |
|--------|-------------|
| `strata(varlist)` | Resample independently within each stratum. Missing strata are excluded; cluster values reused across strata are separate units |
| `cluster(varlist)` | Resample whole clusters. Missing cluster IDs form a group |
| `idcluster(newvar)` | Number each drawn copy of a cluster, so a cluster drawn twice becomes two clusters; requires `cluster()`, cannot be combined with `weight()`. An existing variable of that name is replaced |
| `weight(varname)` | Keep all observations and overwrite this existing numeric variable with the number of times each was drawn (0 if not drawn) |
| `compat(bsample)` | Use `bsample` for its exact draws, multiplicities, ordering and subsequent RNG state. |
| `threads(#)` | Thread limit for preparation. The default `0` uses the ctools setting. The draw uses one thread. |
| `verbose` | Display a timing breakdown |

`strata()` and `cluster()` variables may be `strL` (including binary values).
On nonempty data, an empty unstratified selection gives error 198.
With `strata()`, an empty selection gives zero observations or, with
`weight()`, zero draw counts for every observation.

With `idcluster()`, the copies are numbered 1, 2, … in cluster order,
continuing across strata in stratum order; under `version 13` or earlier the
numbering restarts in each stratum. When a stratum draws fewer clusters than
it has, the copies are numbered in random order. The data are sorted by
strata, the new variable and the original observation order.

For plugin draws, the entire input dataset must fit within 2,147,483,647
observations (error 920). Before expanding a draw, `cbsample` checks
Stata's `c(max_N_theory)` (error 901). With `idcluster()` the expanded
sample must also fit within the plugin limit. Calls to `bsample` use
Stata's own limits.

## Examples

```stata
* A bootstrap sample of the original size
sysuse auto, clear
cbsample

* 50 draws
sysuse auto, clear
cbsample 50

* Draw half of the first 50 observations
sysuse auto, clear
generate double bsweight = 0
count in 1/50
local draws = floor(r(N)/2)
cbsample `draws' in 1/50, weight(bsweight)
assert _cbsample_total_weight == 25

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
confirm new variable newid
cbsample, cluster(idcode) idcluster(newid)
xtset newid year
```

`set seed` reproduces a draw with the same data, observation order and
options.

## If something fails

By default, an existing `idcluster()` variable survives a noninteger size
(error 198) or a singleton cluster (error 460). With `compat(bsample)`,
Stata's `bsample` can drop that variable before reporting either error.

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
| `_cbsample_threads` | Threads used for the draw (1) |
| `_cbsample_nclusters` | Number of clusters (with `cluster()`) |
| `_cbsample_nstrata` | Number of strata (with `strata()`) |

## Differences from bsample

- `cbsample` and `bsample` need not draw the same sample from the same seed.
  Under `version 7` or earlier, `cbsample` calls `bsample`'s old algorithm
  (`bsample_7`), so old scripts reproduce their resamples; `threads()` and
  `verbose` are then ignored.
- With `weight()` the fast path stores frequencies without a final sort.
  Without `weight()` it drops zero counts and expands the remaining rows.
  With `idcluster()` it sorts the copies by stratum, new cluster ID and
  original position. `bsample` can permute rows even with `weight()`.
- Use `compat(bsample)` for the reference row order, draw and subsequent
  random stream from the same initial state. This calls `bsample` under
  the caller's version. The plugin's scalars are unchanged and `threads()`
  and `verbose` are ignored.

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
