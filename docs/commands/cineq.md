# cineq

Inequality measures and distributional statistics: percentiles and percentile
ratios, the Gini coefficient, generalized entropy and Atkinson indices,
equally-distributed-equivalent incomes and welfare indices, top and bottom
income shares, Lorenz ordinates, and their decomposition by population
subgroups, with `by()` groups, bootstrap inference and datasets of results.

Without options `cineq` computes, displays and stores what `ineqdeco` by
Stephen P. Jenkins computes, under the same names; `nonpositive` follows
`ineqdec0`. `cineq` is pinned to `ineqdeco` and `ineqdec0` 2.2.0 (March 2024).
See [Attribution](../ATTRIBUTION.md#cineq) for details and references.

**Migrating a decomposition.** Replace `ineqdeco income, by(g)` with
`cineq income, bygroup(g)` or `cineq income, by(g) compat(ineqdeco)`.
Both exclude missing group keys and report within- and between-group terms.
For `ineqdec0` use `compat(ineqdec0)` to retain zero and negative incomes.
Plain `cineq income, by(g)` gives separate estimates and includes a group
for missing keys.

## Syntax

```text
cineq varname [if] [in] [weight] [, stats(statlist) welfare lorenz(#) glorenz(#)
    shares(#) sgini(numlist) sumdist(#) sources(varlist) graph(type[, twoway_options])
    nonpositive summarize by(varlist) bygroup(varname) compat(name)
    reps(#) seed(#) cluster(varname) strata(varlist) level(#) percentile
    saving(filename[, replace]) subgroupsaving(filename[, replace nomatrix])
    clear frame(name[, replace]) noprint format(%fmt)
    threads(#) verbose]
```

`aweight`s, `fweight`s, `pweight`s and `iweight`s are allowed. As in
`ineqdeco`, each kind weights the observations, observations with a zero or
missing weight are left out, a negative weight is r(402) and a noninteger
frequency weight r(401).

| Option | Meaning |
|---|---|
| `stats(statlist)` | Statistics to compute, in display order (see below). Default: `p90p10 p90p50 p10p50 p75p25 gem1 ge0 ge1 ge2 gini ahalf a1 a2`, `ineqdeco`'s. |
| `welfare` | Add `edehalf ede1 ede2 whalf w1 w2 wgini`, as `ineqdeco, welfare`. |
| `lorenz(#)`, `glorenz(#)` | Add the (generalized) Lorenz ordinates at `#` equally spaced points. |
| `shares(#)` | Add the income shares of `#` groups (2 to 100) of equal population size. |
| `sgini(numlist)` | Add the S-Gini (extended Gini) with each parameter (> 0 and at most 100; 2 is the Gini), as `sgini` (Van Kerm). |
| `sumdist(#)` | Add `sumdist`'s (Jenkins) table of `#` quantile groups (`xtile`'s groups): quantile, % of median, share, cumulative share L(p), GL(p); results `q#`, `qrel#`, `sh#`, `cush#`, `gl#` and `r(ngps)`, as `sumdist` names them. |
| `sources(varlist)` | Decompose the Gini and each S-Gini by income source (the sources must add up to the income variable): Lerman–Yitzhaki shares, own indices, concentration indices, Gini correlations, contributions, shares of the index and elasticities, as `descogini`; and Shorrocks's cov(source, total)/var(total), as `ineqfac`. In `r(sources)`. Not with `reps()` or `bygroup()`. |
| `graph(type[, twoway_options])` | Draw the Lorenz curve (`lorenz`, default), generalized Lorenz curve (`glorenz`) or Pen's parade (`pen`) of each group or subgroup (at most 20) from the ordinates at every percent; the data in memory are not changed. |
| `nonpositive` | Keep incomes of zero and below, as `ineqdec0`; statistics not defined for them are missing. |
| `summarize`, `s`, `su` | Display the selected groups' summary statistics. With either `compat()` mode, use Stata's weighted `summarize, detail` on the selected sample and each decomposition subgroup. |
| `compat(ineqdeco)`, `compat(ineqdec0)` | Interpret `by(g)` as `bygroup(g)`. Give one variable in one option. `ineqdec0` selects `nonpositive`, which `ineqdeco` disallows. Both use the compiled engine. |
| `by(varlist)` | By default, every statistic separately for each group, numeric or string; missing values form groups. Group, cluster and stratum variables cannot be `strL` (error 109). |
| `bygroup(varname)` | Decompose GE and Atkinson indices (as `ineqdeco`) and the Gini coefficient (within, between, overlap) by subgroups. Missing values are left out. |
| `reps(#)`, `seed(#)` | Bootstrap standard errors and confidence intervals with `#` replications; without `seed()` the seed comes from Stata's generator. |
| `cluster(varname)`, `strata(varlist)` | Resample clusters, within strata. Observations with a missing value are left out of all results, the estimates included. The same cluster value in two strata or `by()` groups is two clusters. |
| `level(#)`, `percentile` | Confidence level; percentile instead of normal intervals. |
| `clear`, `saving()`, `frame()` | Keep the results as a dataset with one observation per group: by() variables, `N`, `sumw`, one variable per statistic and decomposition term, and `_se`, `_lb`, `_ub` with `reps()`. |
| `subgroupsaving(filename[, replace nomatrix])` | Write a row per decomposition subgroup using a temporary results frame (Stata 16 or later). Use `nomatrix` to avoid allocating a tall subgroup matrix or posting per-level scalars. |
| `noprint`, `format(%fmt)` | No tables; display format of every statistic. |
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display a timing breakdown after the results. |

## Statistics

| Name | Statistic |
|---|---|
| `N`, `sumw`, `mean`, `total`, `min`, `max` | Observations, sum of weights, mean, sum of weight × income, extremes |
| `sd`, `var` | As `summarize` with aweights computes them |
| `p#`, `median`, `iqr` | Percentile `#` (0 < `#` < 100, decimals allowed), median, interquartile range |
| `p#p#` | Ratio of two percentiles (`p90p10`) |
| `gini` | Gini coefficient |
| `ge#`, `gem#`, `ge(#)`, `mld`, `theil` | Generalized entropy GE(#); MLD = GE(0), Theil = GE(1) |
| `a#`, `ahalf`, `a(#)` | Atkinson A(#), # > 0 |
| `ede#`, `edehalf`, `w#`, `whalf`, `wgini` | Yede(#), welfare W(#), Sen's mean × (1 − Gini) |
| `top#`, `bottom#`, `share(#-#)` | Income share of the top or bottom # percent, or between two percentiles |
| `s#s#`, `palma` | Share above one percentile over the share below another (`s80s20`); Palma = `s90s40` |
| `lorenz#`, `glorenz#` | Lorenz and generalized Lorenz ordinates at # percent |
| `sgini#`, `sgini(#)` | S-Gini with parameter #: 1 − Σ d_i x_i / mean, d_i = (1 − F_(i−1))^# − (1 − F_i)^#; tied incomes share their weight |
| `qsh(j/n)`, `qcush(j/n)`, `qgl(j/n)`, `q(j/n)`, `qrel(j/n)` | `sumdist`'s quantile group j of n: share, cumulative share, GL ordinate, largest value and that over the median (named `sh`j, `cush`j, `gl`j, `q`j, `qrel`j) |
| `cv`, `vlog`, `sdlog`, `hoover`, `rmd` | Coefficient of variation, variance and SD of logs, Hoover index, relative mean deviation |

In names a decimal point becomes `_` and a minus sign `m`: `ge(-1)` is
`gem1`, `p99.9` is `p99_9`.

## Stored results

The pooled matrices and subgroup table have separate limits. When the
subgroup table alone exceeds Stata's matrix limit, pooled estimates and
decompositions remain available. `r(N_subgroups)` counts all subgroup rows.
`r(subgroup_matrix)` is zero when `r(subgroups)`, `r(levels)` and individual
subgroup scalars are omitted. The pooled matrices must still fit unless
a dataset destination is given (error 915). With `sources()` the matrices must fit.

`subgroupsaving()` includes the original grouping variables, `N`, `sumw`,
`v`, `mean`, `lambda`, `theta`, `lgmean` and the requested statistics.
`r(subgroup_file)` gives the path. Use a separate filename for pooled
results. The key names must differ from the output statistics. For many
levels, `nomatrix` avoids a large Stata allocation even below the row limit.
This template uses your own variables:

```stata template
cineq income [aw=w], bygroup(region) stats(gini) ///
    subgroupsaving(regions, nomatrix) noprint
display r(gini)
```

Without `by()`, every statistic computed is a scalar under its name, among
them all of `ineqdeco`'s: `r(mean)`, `r(Var)`, `r(sd)`, `r(sumw)`, `r(N)`,
`r(min)`, `r(max)`, `r(p5)` to `r(p95)`, `r(p90p10)` to `r(p75p50)`,
`r(gini)`, `r(gem1)` to `r(ge2)`, `r(ahalf)`, `r(a1)`, `r(a2)`, and with
`welfare` `r(edehalf)` to `r(wgini)`. With `bygroup()`: `r(within_*)`,
`r(between_*)`, `r(overlap_gini)`, each subgroup's `r(<stat>_<k>)`,
`r(mean_k)`, `r(lgmean_k)`, `r(theta_k)`, `r(lambda_k)`, `r(v_k)`,
`r(sumw_k)`, and `r(levels)`. If a scalar name also denotes a pooled
statistic, the subgroup name takes the prefix `sg_`. For example, `r(p99_9)`
is the pooled 99.9th percentile and `r(sg_p99_9)` is group 9's 99th percentile
when both are requested. Names over 32 characters are omitted. With `reps()`: `r(se_<stat>)`.

Matrices: `r(stats)` (one row per group, one column per displayed statistic
and decomposition term), `r(se)`, `r(lb)`, `r(ub)`, `r(nreps)`; with `by()`
`r(groups)` (N and sum of weights) and `r(byvalues)` (the by() values); with `bygroup()`
`r(subgroups)`. Macros: `r(cmd)`, `r(varname)`, `r(statlist)`, `r(by)`,
`r(bygroup)`, `r(wtype)`, `r(wexp)`, `r(seed)`, `r(citype)`, and with `reps()` `r(cluster)` and `r(strata)`.

## How it works

`cineq` computes group statistics in parallel. Results are independent of
thread count. With a fixed seed, bootstrap draws are also independent of
thread count.

## Differences from ineqdeco

- Results agree with `ineqdeco`'s to about 15 significant digits. `ineqdeco`
  stores the weight, A_k(1) and (`ineqdec0`) subgroup weight sums as floats;
  `cineq` retains double precision for these intermediates. With weights
  a float does not hold exactly, results can differ after about seven digits.
- The entropy indices are summed as terms of one sign, which keeps their
  accuracy for nearly equal distributions where `ineqdeco`'s sums lose digits.
  Bootstrap replications use the same centered calculations when cached
  moments lose precision, without changing the resampling draws.
- With `nonpositive`, Gini and GE(2) are defined for a negative nonzero mean
  (Gini is signed), and both are zero for an all-zero sample. A zero-mean
  subgroup with variation has missing standalone relative indices, but its
  dispersion still contributes to the overall Gini and GE(2) decomposition
  when the overall mean is nonzero. Other relative measures require a
  positive mean and their usual income domain.
- Extreme common income or weight scales are normalized internally when
  necessary. Dimensionless indices remain valid even if a dimensional
  result such as total income exceeds Stata's numeric range.
- Percentiles follow `summarize, detail` exactly, including its tolerance: a
  cumulative weight within 1e-7 of the total weight of the target counts as
  reaching it, but only when no other cumulative weight is that close (with
  more than 5 million unit weights two are, and the tolerance stops applying).
- `bygroup()` accepts string variables and values that are not nonnegative
  integers; subgroup scalars are then numbered 1, 2, ... in sort order, as they
  are when a name `<stat>_<value>` would be longer than 32 characters.
- Tables are laid out as one row per statistic (or per group).

## Performance

The [README benchmark profile](../benchmarks/readme_profile/results.md) times the default statistics
against `ineqdeco`, and `nonpositive` against `ineqdec0`, both with analytic
weights; see [how it is run](../performance/README.md#compare-inequality-measures). The gain is larger
where the originals need a loop or a prefix: separate results for many groups
(`by()`) and bootstrap standard errors (`reps()`) come from one call.

## Examples

```stata
sysuse nlsw88, clear
cineq wage
cineq wage, bygroup(race) welfare
cineq wage, by(industry) stats(gini theil mld p90p10 top10 bottom50 palma)
cineq wage, stats(gini) shares(5) lorenz(10)
cineq wage, stats(gini ge0 top10) reps(500) seed(12345)
cineq wage, by(occupation married) stats(gini top10) clear
sysuse nlsw88, clear
cineq wage, stats(gini) sgini(1.5 3) sumdist(5)
generate double base = 0.7*wage
generate double extra = wage - base
cineq wage, stats(gini) sources(base extra) sgini(3)
cineq wage, by(race) stats(gini) graph(lorenz, title("Wages by race"))
```

The S-Gini and the quantile groups are statistics like the others: they
work with `by()`, `reps()` and the datasets of results. The quantile groups
match `sumdist` 2.1.0 to the last digits (weights are copied into a float by
`sumdist`, so give it float weights to compare); the S-Gini and the source
terms were checked against their definitions computed in Stata
(`tests/stata/commands/cineq/extensions.do`) and in C
(`tests/c/commands/cineq_kernels.c`).
