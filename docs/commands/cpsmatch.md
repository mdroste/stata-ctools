# cpsmatch

Propensity score and Mahalanobis matching. `cpsmatch` has the syntax and
results of `psmatch2` by Edwin Leuven and Barbara Sianesi (SSC).

`cpsmatch` is pinned to `psmatch2` 4.1.0 (June 11, 2026). ctools 1.3.0 and
earlier follow `psmatch2` 4.0.12, which has different standard errors. See
[Attribution](../ATTRIBUTION.md#cpsmatch).

## Overview

`cpsmatch` implements the matching estimators of `psmatch2`:
nearest-neighbor, radius, kernel, local linear regression and spline matching
on a propensity score, and nearest-neighbor, kernel and local linear
regression matching on the Mahalanobis metric of covariates. With
`outcome()`, it reports the average treatment effect on the treated (ATT), and
with `ate` also on the untreated (ATU) and overall (ATE). It creates the
variables `psmatch2` creates. Observation weights are not supported.

## Syntax

```stata
cpsmatch treatvar [varlist] [if] [in] [, options]
```

Give covariates for the score model (factor variables allowed) or an existing
score in `pscore()`, not both. Observations with `treatvar` equal to 1 are
matched to those equal to 0. Observations with any other value stay in the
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
| `odds` | Match on the log odds of the score, stored in `_pscore`; observations with a score of 0 or 1 are excluded |
| `quietly` | Do not display the score model |
| `warnings` | Warn about supported controls with equal scores (with `ate`, also treated) |

**Matching method**

| Option | Description |
|--------|-------------|
| `neighbor(#)` | Number of nearest neighbors (default 1) |
| `caliper(#)` | Maximum distance for a match: on the score the distance must be less than #, on the Mahalanobis metric the squared distance at most #. Kernel and `llr` matching ignore it |
| `radius` | Every control within `caliper()` is a match, with equal weights; without `caliper()` (or with 0), every control is a match |
| `kernel` | Kernel matching; each control within the bandwidth gets a kernel weight, normalized to sum to one |
| `llr` | Local linear regression matching. Needs `outcome()` with the Epanechnikov kernel on the score; not allowed with `kernel` |
| `kerneltype(string)` | `epan` (default), `normal`, `biweight`, `uniform` or `tricube` |
| `bwidth(#)` | Bandwidth for kernel and `llr` matching (default 0.06) |
| `spline` | Spline-smoothing matching; needs the user-written `spline` package (error 198 without it, as in `psmatch2`) |
| `nknots(#)` | Interior knots for `spline`; the default is the fourth root of the number of supported controls |
| `mahalanobis(varlist)` | Match on the Mahalanobis distance of `varlist` (factor variables allowed) instead of the score |
| `w(matrix)` | Weighting matrix of the quadratic metric, in place of the inverse covariance matrix |

**Matching options**

| Option | Description |
|--------|-------------|
| `common` | Impose common support: treated observations with scores outside the range of the controls' scores are off support (with `ate`, also the reverse) |
| `trim(#)` | Impose common support by dropping treated observations where the controls' score density is zero or among its lowest # percent |
| `noreplacement` | Match without replacement; only with one-to-one nearest-neighbor matching on the score |
| `ties` | Include every match tied at the boundary distance |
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

## What the result looks like

**Sample.** The matching sample excludes observations with missing
treatment, covariates, scores, Mahalanobis variables and, when given,
outcomes. An estimated score also restricts matching to the score model's
estimation sample. Observation order is preserved. Failed matching calls restore the previous dataset, including existing matching outputs and their labels, and the incoming estimation results.

**Variables.** Each run replaces these variables. Their labels are those of
`psmatch2`, beginning with `cpsmatch:`.

| Variable | Contents |
|----------|----------|
| `_pscore` | Estimated or given propensity score (the log odds with `odds`) |
| `_treated` | Treatment as a byte, labeled Untreated/Treated |
| `_support` | Common support, labeled Off support/On support |
| `_weight` | Weight of the matched controls (with `ate`, also of the treated); `char _weight[Type]` is `aweight` |
| `_`*outcome* | Matched outcome of each treated observation (with `ate`, also of each control) |
| `_id` | Position in the matching order (nearest-neighbor matching) |
| `_n1` … `_n`*k* | `_id` of the *k* nearest neighbors |
| `_nn` | Number of matches |
| `_pdif` | Absolute score difference to the nearest neighbor |
| `_s_`*outcome* | Smoothed outcome (`llr` with the Epanechnikov kernel, `spline`) |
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

These standard errors are the ones of `psmatch2` 4.1.0, which differ from 4.0.12 and from ctools 1.3.0 and earlier:

- Without `ai()`, `s0²` covers every control on support. Before, it covered only the controls used as a match, so the ATT standard error changes whenever a control goes unused. ATU and ATE standard errors used to be missing.
- `ai()` reports the population variance by default and `samplevar` requests the sample variance. Before, the sample variance was the default and `population` requested the other; `population` is no longer an option. `ai(#)` now equals the old `ai(#) population`, plus the correction where it applies, and `ai(#) samplevar` equals the old `ai(#)`.
- New stored results: `r(ai)`, `r(ai_vartype)`, `r(ai_pscorr)`, `r(ai_pscorr_method)` and the matrix `r(table)`.

Matches, weights, generated variables and point estimates are the same in both versions, except that an ATT-only call with the correction leaves `_nn` missing and `_pdif` filled for the controls.

## Stored results

`cpsmatch` stores the following in `r()`:

| Result | Description |
|--------|-------------|
| `r(N)` | Number of observations |
| `r(n_treated)`, `r(n_controls)` | Treated and control observations |
| `r(n_matched)`, `r(n_off_support)` | Treated observations on and off support |
| `r(common_min)`, `r(common_max)` | Smallest and largest control score |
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

With `outcome()`, `r(att)` and `r(seatt)` hold the last outcome's results.
With `debug`, the parts of the correction are also returned; see
`help cpsmatch`.

## Differences from psmatch2

- With `ties` and more than one neighbor, matching with replacement,
  `cpsmatch` matches every donor at most as far away as the *k*-th nearest
  one, each once; `psmatch2` can match a donor twice and leave out donors tied
  at the *k*-th distance. With tied scores, weights, effects and standard
  errors then differ. See
  [matching details](#matching-details).
- Observations with negative treatment values are not used in matching;
  `psmatch2` matches them as treated or controls.
- With `odds`, observations without log odds are excluded from the sample.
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

With `ties` and k > 1 neighbors, matching with replacement, `cpsmatch` matches every donor that is at most as far away as the k-th nearest one, each once. `psmatch2` matches the donors tied with the nearest one and then the k − 1 next positions around the nearest. A donor tied with the nearest is therefore matched twice and weighs twice, and donors tied at the k-th distance are left out. `cpsmatch` corrects both, so with tied scores its `_weight`, `_nn`, matched outcomes, effects and standard errors differ from `psmatch2`'s. The first k entries of a row's matches (`_n1` to `_nk`) are the ones `psmatch2` lists without `ties`.

The rule covers `neighbor(k)` and the same-arm matches of `ai(k)` (`_self_<outcome>`, and through them the `ai()` standard errors). With one neighbor (`neighbor(1)`, `ai(1)`) or a score without ties, both commands match the same donors. Without replacement `cpsmatch` follows `psmatch2`, including for `ai()`: a row's first same-arm match is taken without replacement and its other `ai()` matches are the rows around that one, used or not.

With `ai()`, an arm with a single observation on support has no same-arm match. Matching on the score, `psmatch2` then takes the observation that follows it in its sort order as the match, if that one has a score within the caliper: the first observation of the other arm, one with another treatment code, one off support, or one outside the sample. `cpsmatch` does the same, so the two agree. When no observation follows (a single treated observation that is last in that order), and with `mahalanobis()` and `w()`, `psmatch2` stops with a Mata error, r(3301); `cpsmatch` exits with error 2001 and a message.

In Mahalanobis matching, adding a constant to a covariate does not lose precision, as it can in `psmatch2`. If an input variable has the name of a generated variable (including `_n#` and the names derived from the outcomes), `cpsmatch` exits with an error before anything is replaced.

## Performance

Kernel matching on the score with the Epanechnikov, biweight, uniform or
tricube kernel takes time proportional to N log N. With the normal kernel,
with Mahalanobis matching, and with `llr` and a kernel other than
Epanechnikov, run time is proportional to the number of treated times the
number of controls, as in `psmatch2`.

Seconds from the README benchmark profile (the profile's 20-variable data;
StataNow/MP 19.5 on a Ryzen 9 9950X with 16 ctools threads; the smaller time
of two passes):

| Observations | `psmatch2` | `cpsmatch` | Speedup |
|---:|---:|---:|---:|
| 1,000,000 | 3.781 | 0.593 | 6.4× |
| 10,000,000 | 32.002 | 7.791 | 4.1× |
| 25,000,000 | 77.788 | 18.200 | 4.3× |

See the [published results](../benchmarks/readme_profile/results.md) and
[how the comparison is run](../performance/README.md).
