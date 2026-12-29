# cpsmatch

Propensity score and Mahalanobis matching. `cpsmatch` has the syntax and
results of `psmatch2` by Edwin Leuven and Barbara Sianesi (SSC).

`cpsmatch` is pinned to `psmatch2` 4.1.0 (June 11, 2026), whose standard errors
differ from those of 4.0.12. See [Attribution](../ATTRIBUTION.md#cpsmatch) and
[Upgrading](../UPGRADING.md).

## Overview

`cpsmatch` implements the matching estimators of `psmatch2`:
nearest-neighbor, radius, kernel, local linear regression and spline matching
on a propensity score, and nearest-neighbor, kernel and local linear
regression matching on the Mahalanobis metric of covariates. With
`outcome()`, it reports the average treatment effect on the treated (ATT), and
with `ate` also on the untreated (ATU) and overall (ATE). It creates the
variables listed [below](#what-the-result-looks-like). Observation weights
are not supported.

**Before matching**, save any variables with matching output names and any
value labels named `_treated` or `_support` that you need to keep. The command
can overwrite both, even when you restrict the sample.

## Syntax

```text
cpsmatch treatvar [varlist] [if] [in] [, options]
```

Give covariates for the score model (factor variables allowed) or an existing
score in `pscore()`, not both. Observations with `treatvar` equal to 1 are
matched to those equal to 0. Without `strict`, other treatment codes stay in the
sample, on support, with `_weight` equal to `_treated`, and are not used in
matching.

## Options

**Propensity score**

| Option | Description |
|--------|-------------|
| `pscore(varname)` | Use an existing propensity score instead of estimating one |
| `probit` | Estimate the score by probit (the default) |
| `logit` | Estimate the score by logit |
| `index` | Match on the score model's linear index instead of the probability |
| `odds` | Store the log odds of the score in `_pscore` and match on them with nearest neighbors, `spline` and Epanechnikov `llr`, which then exclude scores of 0 and 1. Kernel, radius and other `llr` matching still use the score |
| `quietly` | Do not display the score model |
| `warnings` | Warn about supported controls with equal scores (with `ate`, also treated) |

**Matching method**

| Option | Description |
|--------|-------------|
| `neighbor(#)` | Number of nearest neighbors (default 1) |
| `caliper(#)` | For nearest neighbors, require a score difference strictly below # or a computed squared Mahalanobis distance at most #. Omitting it or specifying 0 leaves distances unrestricted. Rounding can affect comparisons at the boundary. |
| `radius` | Match every eligible control at a score distance at most `caliper()`, with equal weights. Omitting the caliper or setting it to 0 includes every eligible control. |
| `kernel` | Kernel matching; each control within the bandwidth gets a kernel weight, normalized to sum to one |
| `llr` | Local linear regression matching. Needs `outcome()` with the Epanechnikov kernel on the score; not allowed with `kernel` |
| `kerneltype(string)` | `epan` (default), `normal`, `biweight`, `uniform` or `tricube` |
| `bwidth(#)` | Bandwidth for kernel and `llr` matching (default 0.06) |
| `spline` | Spline-smoothing matching; needs the user-written `spline` package (error 198 without it, as in `psmatch2`) |
| `nknots(#)` | Interior knots for `spline`; the default is the fourth root of the number of supported controls |
| `mahalanobis(varlist)` | Match on the Mahalanobis distance of `varlist` (factor variables allowed) instead of the score |
| `w(matrix)` | Weighting matrix of the quadratic metric, in place of the inverse covariance matrix |

With `llr` on the score and the default Epanechnikov kernel, `bwidth()`
controls the initial smoothing of the outcomes. Then `caliper()` restricts
which nearest neighbors can supply their smoothed outcomes. The same
distance restriction applies after `spline`. Kernel matching and the other
forms of `llr` ignore `caliper()`.

**Matching options**

| Option | Description |
|--------|-------------|
| `strict` | Reject treatment codes other than 0 and 1 (error 459) before score estimation or changes to variables or labels, including with `compat(psmatch2)`. The check respects `if` and `in` and precedes exclusions for missing outcomes or supplied scores. |
| `common` | Impose common support: treated observations with scores outside the range of the controls' scores are off support (with `ate`, also the reverse) |
| `trim(#)` | Impose common support by dropping treated observations where the controls' score density is zero or among its lowest # percent. The default, `trim(100)`, does not trim. Below 100 this rule replaces the range rule of `common` |
| `noreplacement` | Match without replacement; only with one-to-one nearest-neighbor matching on the score |
| `ties` | Include every match tied at the boundary distance |
| `compat(psmatch2)` | Run the installed `psmatch2` to replicate donor selection and multiplicity, including same-arm matches for `ai()` |
| `descending` | Match in descending score order; requires `noreplacement` |

**Outcomes**

| Option | Description |
|--------|-------------|
| `outcome(varlist)` | Outcome variables; the ATT of each is computed and displayed |
| `ate` | Also match each control to the treated and report the ATU and ATE |
| `ai(#)` | Abadie–Imbens (2006) standard errors with # same-arm neighbors (nearest-neighbor matching only) |
| `samplevar` | With `ai()`: standard errors of the sample rather than the population effects |
| `altvariance` | With `ai()`: the conditional variance of Abadie et al. (2004) |
| `debug` | With `ai()`: also return the parts of the correction for the estimated score |

**Performance**

| Option | Description |
|--------|-------------|
| `threads(#)` | Maximum threads; `0` uses the ctools setting |
| `verbose` | Display progress and elapsed times |

On Stata 16 or later, `cpsmatch` can fit the score model in a temporary
frame containing only the model variables and the selected observations.
For samples of at least 100,000 observations, ordinary nearest-neighbor
matching with replacement can use the C estimators in [`clogistic`](clogistic.md)
and [`cprobit`](cprobit.md). The plugin computes the fitted probabilities
and returns them to their original rows. This path supports multiple
neighbors and `ate`. It requires a binary treatment, plain numeric
regressors, full rank and convergence without exclusions.

The order of floating-point operations differs from Stata's. The last
digits of `_pscore` and `_pdif` can therefore differ. Before publishing
matches, the plugin checks adjacent scores in each arm and the distances
to competing donors at each rank. A gap within 64 double-precision
machine epsilons triggers a refit with Stata and a fresh matching pass.
This check does not change the tie rule or guarantee identical results
for every ill-conditioned model. Use `pscore()` with Stata's predictions
when the exact fitted probabilities matter.

Options that impose score cutoffs, transform the score, or change the
matching rule (including `common`, `caliper()`, `ties` and `ai()`) retain
Stata's score estimation. For eligible full-rank fits this can use
Stata's likelihood evaluator through `moptimize()`. Other fits go through
`logit` or `probit`.

Matching skips sorting when scores are already ordered within treatment
and support groups. Equal scores retain their observation order. For
`neighbor(#)`, the plugin writes all donor IDs in the same pass as the
matched outcomes.

`help cpsmatch` describes each option in full, including how `llr`, `ai()`,
`noreplacement` and `ties` choose their matches.

## Examples

```stata
webuse cattaneo2, clear

* Nearest-neighbor matching on a probit score
cpsmatch mbsmoke mage medu, outcome(bweight)

* Logit score; five neighbors; a caliper
cpsmatch mbsmoke mage medu, outcome(bweight) logit
cpsmatch mbsmoke mage medu, neighbor(5) outcome(bweight)
cpsmatch mbsmoke mage medu, caliper(0.05) outcome(bweight)

* ATT, ATU and ATE with Abadie-Imbens standard errors
cpsmatch mbsmoke, mahalanobis(mage medu) outcome(bweight) ate ai(2)

* Radius, kernel and local linear regression matching
cpsmatch mbsmoke mage medu, radius caliper(0.1) common
cpsmatch mbsmoke mage medu, kernel kerneltype(normal) bwidth(0.06)
cpsmatch mbsmoke mage medu, llr outcome(bweight) trim(5)

* A score estimated beforehand
logit mbsmoke mage medu
predict pscore, pr
cpsmatch mbsmoke, pscore(pscore) outcome(bweight)

* Without replacement, with a timing breakdown
cpsmatch mbsmoke mage medu, noreplacement outcome(bweight) verbose
```

The next example uses artificial data. Adjacent scores differ by 1/101,
so a caliper of 0.001 leaves every treated observation without a match.

```stata
preserve
clear
set obs 100
generate double p = _n/101
generate byte t = mod(_n,2)
generate double y = p^2
cpsmatch t, pscore(p) llr outcome(y)
assert r(n_matched) == 50
cpsmatch t, pscore(p) llr outcome(y) caliper(.001)
assert r(n_matched) == 0 & missing(r(att))
restore
```

## What the result looks like

**Sample.** The matching sample excludes observations with missing
treatment, covariates, scores, Mahalanobis variables and, when given,
outcomes. An estimated score also restricts matching to the score model's
estimation sample. Observation order is preserved. Failed matching calls restore the previous dataset, including existing matching outputs and their labels, and the incoming estimation results. A successful call clears `e()`, as `psmatch2` does; the score model's results are not kept.

**Variables and value labels.** By default, `cpsmatch` drops existing
`_pscore`, `_weight`, `_id`, `_pdif`, `_support`, `_treated`, `_nn`,
`_n1` through `_n`*k* for `neighbor(k)`, and `_`*outcome* for each outcome.
Some methods recreate only a subset. The command also replaces
`_s_`*outcome* when smoothing and `_self_`*outcome* with `ai()`. Other
outputs may survive. For instance, after `neighbor(2)` followed by
`neighbor(1)`, `_n2` can still contain the first run's matches.

The command redefines the value labels `_treated` and `_support`. Other
variables using those labels display the new text. The variables created
depend on the method and their variable labels begin with `cpsmatch:`.

| Variable | Contents |
|----------|----------|
| `_pscore` | Estimated or given propensity score (the log odds with `odds`, the linear index with `index`) |
| `_treated` | Treatment as a byte, labeled Untreated/Treated |
| `_support` | Common support, labeled Off support/On support |
| `_weight` | Weight of the matched controls (with `ate`, also of the treated); `char _weight[Type]` is `aweight` |
| `_`*outcome* | Matched outcome of each treated observation (with `ate`, also of each control) |
| `_id` | Position in the matching order (nearest-neighbor matching) |
| `_n1` … `_n`*k* | `_id` of the *k* nearest neighbors (nearest-neighbor matching) |
| `_nn` | Number of matches (nearest neighbors, and kernel and radius matching on the score); missing for the controls when `ai()` corrects for the estimated score without `ate` |
| `_pdif` | Absolute score difference to the nearest neighbor (nearest-neighbor matching on the score); also filled for the controls when `ai()` corrects for the estimated score |
| `_s_`*outcome* | Smoothed outcome (`llr` on the score with the Epanechnikov kernel, `spline`) |
| `_self_`*outcome* | Mean same-arm matched outcome, or the conditional variance with `altvariance` (`ai()`) |

`_id` and `_n`*k* are positions in the matching order, not observation
numbers. To look up the first match, sort by `_id`, as in `sort _id` followed
by `generate double match_y = y[_n1]`. An input variable may not have the
name of a variable `cpsmatch` creates; the command then exits with an error
before changing any variable.

**Ties.** When scores tie, nearest-neighbor results depend on the sort order
of the data, as with `psmatch2`: among tied controls, the first in the
current order is used. To break ties at random but reproducibly, set the seed
and sort the data randomly before matching.

## Standard errors

`cpsmatch` reports the same ATT standard error as `psmatch2` does by default:

```
SE = sqrt(s1²/n1 + s0² · Σ w0² / n1²)
```

Here `n1` is the number of matched treated observations, `s1²` and `s0²` are the unweighted outcome variances among the matched treated observations and among the controls on support, and `w0` are the controls' matching weights. Squaring the weights accounts for controls used more than once and for fractional matches. Like `psmatch2`'s default, this ignores the uncertainty from estimating the propensity score. With `ate`, the ATU and ATE have standard errors of the same kind (the formulas are in `help cpsmatch`).

The Unmatched row also follows `psmatch2`: its standard error comes from an OLS regression of the outcome on treatment.

With `ai(#)`, `cpsmatch` reports the Abadie–Imbens (2006) standard errors of the population effects, and the `samplevar` and `altvariance` (Abadie et al. 2004) variants, as `psmatch2` does. When `cpsmatch` estimates the score itself, they are also corrected for that estimation (Abadie and Imbens 2016) under the conditions `psmatch2` applies, and `debug` returns the parts of the correction.

## Stored results

`cpsmatch` stores the following in `r()`:

| Result | Description |
|--------|-------------|
| `r(N)` | Number of observations |
| `r(n_treated)`, `r(n_controls)` | Treated and control observations |
| `r(n_matched)`, `r(n_off_support)` | Treated observations on and off support |
| `r(n_undefined_odds)` | Observations excluded for undefined log odds |
| `r(n_missing_score)` | Observations excluded for a missing score (`verbose`) |
| `r(n_negative_treatment)`, `r(n_other_treatment)` | Negative treatment values and positive values other than 1 in the matching sample (`verbose`) |
| `r(common_min)`, `r(common_max)` | Smallest and largest score among the controls, on the scale used for matching (log odds with `odds`, the index with `index`); missing with `mahalanobis()` unless a score is estimated |
| `r(att)`, `r(att_se)`, `r(att_t)` | ATT, its standard error and t statistic (with `outcome()`) |
| `r(seatt)` | Same as `r(att_se)`, as in `psmatch2` |
| `r(atu)`, `r(ate)`, `r(seatu)`, `r(seate)` | ATU, ATE and their standard errors (with `ate`) |
| `r(att_`*outcome*`)`, `r(seatt_`*outcome*`)` | Each outcome's ATT and standard error (also ATU and ATE with `ate`) |
| `r(ai)` | The number in `ai()`; 0 without it |
| `r(ai_pscorr)` | 1 if the `ai()` standard errors are corrected for the estimated score (with `ai()`) |
| `r(method)` | `nearest`, `radius`, `kernel`, `llr` or `spline` |
| `r(metric)` | `pscore` or `mahalanobis` |
| `r(treatvar)`, `r(outcome)` | Treatment and outcome variables |
| `r(depvar)`, `r(exog)` | Outcome variables and score covariates, as `psmatch2` names them |
| `r(ai_vartype)` | `population` or `sample` (with `ai()`) |
| `r(ai_pscorr_method)` | `AI2016_ps_decomposition` when the correction applies |
| `r(table)` | With `outcome()`: a column for each outcome's ATT (with `ate`, also ATU and ATE), as in `psmatch2` |
| `r(ai_parts)` | With `debug` and the estimated-score correction, one column per outcome containing the uncorrected standard errors and variance adjustments |

Use `r(table)` for corrected estimates and standard errors when an outcome's scalar name exceeds 32 characters. Diagnostic scalars are omitted if their names exceed that limit or coincide with a primary result. All diagnostics remain available in `r(ai_parts)`.

With `outcome()`, `r(att)` and `r(seatt)` hold the last outcome's results. For an outcome named `se` or `t`, `r(att_se)` or `r(att_t)` is that outcome's ATT, as in `psmatch2`; its standard error is `r(seatt_se)` or `r(seatt_t)`.
With `debug`, the parts of the correction are also returned; see
`help cpsmatch`.

## Differences from psmatch2

- With `ties` and more than one neighbor, matching with replacement,
  `cpsmatch` matches every donor at most as far away as the *k*-th nearest
  one, each once; `psmatch2` can match a donor twice and leave out donors tied
  at the *k*-th distance. With tied distances, weights, effects and standard
  errors then differ. See
  [matching details](#matching-details).
- Observations with negative treatment values are not used in matching;
  `psmatch2` matches them as treated or controls.
- With `odds` and a method that matches on the log odds, observations without log odds are
  excluded from the sample.
- Radius and kernel matching on the score also create `_nn`.
- `altvariance` works with several outcomes, where `psmatch2` fails.
- With `ai()`, where `psmatch2` stops with Mata error 3301 (an arm with a
  single observation on support and none after it, or `mahalanobis()` with
  `w()`), `cpsmatch` exits with error 2001 and a message.
- In Mahalanobis matching, adding a constant to a covariate does not lose
  precision.
- Variable labels begin with `cpsmatch:` instead of `psmatch2:`.
- `threads()` and `verbose` are additions.

## Matching details

Distinct propensity scores can produce tied distances. A treated score of
0.5 is equally far from donors at 0.25 and 0.75. For replication use, for
example, `cpsmatch treated, pscore(ps) outcome(y) neighbor(2) ties compat(psmatch2)`.
After input and output-name checks this runs the installed `psmatch2`.
It uses that version's speed, donor ordering, generated variables and
returned results. For the reference standard errors install 4.1.0.
`threads()` and `verbose` apply only to the compiled engine.

With `ties` and k > 1 neighbors, matching with replacement, `cpsmatch` matches every donor that is at most as far away as the k-th nearest one, each once. `psmatch2` matches the donors tied with the nearest one and then the k − 1 next positions around the nearest. This can count a donor twice or omit a donor at the k-th distance. With tied distances, the compiled command's `_weight`, `_nn`, matched outcomes, effects and standard errors differ from `psmatch2`'s. The first k entries of a row's matches (`_n1` to `_nk`) are the ones `psmatch2` lists without `ties`.

The rule covers `neighbor(k)` and the same-arm matches of `ai(k)` (`_self_<outcome>`, and through them the `ai()` standard errors). This difference requires more than one neighbor and a tie in distances. Without replacement `cpsmatch` follows `psmatch2`, including for `ai()`: a row's first same-arm match is taken without replacement and its other `ai()` matches are the rows around that one, used or not.

With `ai()`, an arm with a single observation on support has no same-arm match. Matching on the score, `psmatch2` then takes the observation that follows it in its sort order as the match, if that one has a score within the caliper: the first observation of the other arm, one with another treatment code, one off support, or one outside the sample. `cpsmatch` does the same, so the two agree. When no observation follows (a single treated observation that is last in that order), and with `mahalanobis()` and `w()`, `psmatch2` stops with a Mata error, r(3301); `cpsmatch` exits with error 2001 and a message.

In Mahalanobis matching, adding a constant to a covariate does not lose precision, as it can in `psmatch2`. If an input variable has the name of a generated variable (including `_n#` and the names derived from the outcomes), `cpsmatch` exits with an error before anything is replaced.

## Performance

Kernel matching on the score with the Epanechnikov, biweight, uniform or
tricube kernel takes time proportional to N log N. With the normal kernel,
with Mahalanobis matching, and with `llr` and a kernel other than
Epanechnikov, run time is proportional to the number of treated times the
number of controls, as in `psmatch2`.

The [README benchmark profile](../benchmarks/readme_profile/results.md) times nearest-neighbor
matching on a logit score, and the same with five neighbors, a probit score and
`ate`, on its 20-variable data; see
[how it is run](../performance/README.md#run-from-stata).
