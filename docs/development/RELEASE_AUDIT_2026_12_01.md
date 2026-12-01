# Release bug audit and remediation plan

Audit date: December 1, 2026. Scope: `cimport`, `cexport`, `csort`, `cmerge`,
`cjoinby`, `crangejoin`, `creshape`, `ccollapse`, `cegen`, `creplace`,
`crangestat`, `cdistinct`, `cencode`, `cdecode`, `cdestring`, `csplit`,
`cinterpolate`, `ctsfill`, `cwinsor`, `csample`, and `cbsample`. The requested
`tsfill` review is interpreted as the repository's `ctsfill` implementation
and its compatibility with Stata's `tsfill`.

Fix the weighted percentile behavior in **ccollapse, crangestat, and cwinsor
before release**. Each has a reproducible disagreement with its documented
reference: on values 0 and 10 with almost equal weights, it returns 10 where
the reference returns 5. The discrepancy persists with exactly representable
float weights; it is not merely a difference in the last significant digit.

Two further `cegen` compatibility gaps need an explicit policy and regression
tests: extreme-value arithmetic and qualifiers that reference `r()`. Some of
these differences give more useful answers than native `egen`, so they should
not all be resolved by copying native behavior without considering the
documented contract.

This document preserves the original investigation and implementation plan.
F1–F5 have now been addressed: F1–F3 have separate reference-compatible
weighted boundary rules; F4 has a rare scaled `mdev` repair and documented
finite-quantile policy; F5 has an explicit frozen-qualifier policy and tests.
See the [implementation and validation report](../../reports/performance/release_fixes_20261201/README.md)
for regression results and before/after speed measurements. The observations
and candidate identities below describe the original, unfixed snapshot.
There was no confirmed new command defect in the remaining 17 implementations
within the coverage described below.

## Findings and release disposition

Priorities distinguish urgency from certainty: P2 means a confirmed
correctness or compatibility issue to resolve in the normal release cycle;
P3 means a narrower compatibility/documentation decision. No P0 or P1 issue
was established by this audit.

| ID | Priority | Command | Finding | Recommended disposition |
| --- | --- | --- | --- | --- |
| F1 | P2 | `ccollapse` | Positive-weight percentiles require exact cumulative equality where `collapse` also averages at nearby boundaries | Fix before release |
| F2 | P2 | `crangestat` | Weighted percentile tolerance is too narrow for the documented `_pctile` behavior | Fix before release |
| F3 | P2 | `cwinsor` | Weighted cutoffs disagree with `gstats winsor`, changing winsorized values | Fix before release |
| F4 | P2 | `cegen` | Grouped `mdev`, `median`, `mad`, and `iqr` have undocumented extreme-value differences | Choose and document the intended behavior; fix or narrowly fall back where exact compatibility is required |
| F5 | P3 | `cegen` | `r()` in an `if` qualifier can select the same output rows but produce different statistics from `egen` | Add an explicit compatibility rule and tests; use native fallback if exact substitution is promised |

F1–F3 are three affected implementations of a related problem. Their fixes
must retain their different reference rules: `collapse`, `_pctile`, and
`gstats winsor` do not agree in every boundary case.

## Candidate and reference versions

The executable tests used a frozen copy of the existing `build/` files at
`temp/release_audit_20261201/build`. The working tree already contained changes
and continued changing during the audit. Consequently, these results identify
that frozen candidate, not every later version of `build/` or a clean HEAD
build.

| Item | Identity |
| --- | --- |
| Repository HEAD at audit start | `7e4a6eb831714414058cf92596a93f214bf5e36b` |
| Candidate version reported by Stata | ctools ado 1.5.0; plugin 1.5.0 `(local)`; protocol 5 |
| Windows plugin size | 5,509,120 bytes |
| Windows plugin modification time | December 1, 2026, 12:41:04 PM, America/Los_Angeles |
| Windows plugin SHA-256 | `0e0f45a9fea3f14b4e6b8bdeb2ac30290206233ff236c124c519dde7a277d9c1` |
| Stata reference | StataNow/MP 19.5 for Windows, 64-bit x86-64; revision October 14, 2026 |
| `gstats` reference ado | Version 0.5.0, header dated June 11, 2019 |

Source references below identify the files and function names inspected;
line numbers are navigation aids for this working tree. Rebuild and repeat
the tests against the final release artifact after implementation.

## F1 ccollapse skips the reference boundary average

**Observed behavior.** With `x = (0, 10)` and float weights
`w = (1, 1 + 2^-23)`, native `collapse (median)` returns 5 and `ccollapse`
returns 10. The reproduction uses one Stata processor, excluding the
documented MP summation-order variation as its explanation.

The [ccollapse documentation](../commands/ccollapse.md) explicitly says
weighted percentiles agree when sums are exact, including float weights.
Its exception concerns exact boundaries with inexact decimal weights. This
example instead has an exactly representable total and a percentile target
slightly above the first cumulative weight.

**Implementation.** In
[ccollapse_quantile.c](../../src/ccollapse/ccollapse_quantile.c),
`cc_weighted_percentiles_sorted` at line 273 advances while
`cumulative < P` and averages only when `cumulative == P`. It therefore
selects the second observation in the reproduction. The special handling
for nonpositive total `iweight`s is a separate branch and does not repair
the ordinary positive-weight case.

**Fix plan.**

1. Characterize `collapse`'s boundary rule with positive `aw`, `fw`, `iw`,
   and `pw`, several group sizes, and weight rescalings. Include values on
   both sides of a boundary. Do not substitute `_pctile`'s rule without
   checking it: the measured references differ, as shown below.
2. Implement the resulting comparison and averaging rule in
   `cc_weighted_percentiles_sorted`, including the previous cumulative
   weight when the search has crossed a near boundary. Preserve deterministic
   tie handling, zero-weight handling, and the negative-`iweight` branch.
3. Apply the rule consistently to `median`, `p1` through `p99`, and both
   component percentiles of `iqr`. Check that small and large weighted-group
   execution paths use the repaired implementation.
4. Add regression coverage in
   [ccollapse parity tests](../../tests/stata/commands/ccollapse/parity.do)
   and a focused native quantile test. Keep the existing documented
   inexact-weight exception narrowly scoped.

**Acceptance.** The exact-float reproduction returns 5. The reference matrix
passes for supported weights, grouped and ungrouped data, one and multiple
threads, tied values, missing values, and the existing nonpositive-total
`iweight` cases. Any remaining documented exception must be separately
tested rather than accepted through a broad numeric tolerance.

## F2 crangestat uses the wrong weighted percentile tolerance

**Observed behavior.** Put both observations of the same reproduction into
one interval. `crangestat (median)`, with analytic weights, returns 10 for
both rows; `_pctile, p(50)` returns 5. The
[crangestat documentation](../commands/crangestat.md) specifically assigns
weighted percentiles, median, and IQR to `_pctile`'s definition.

**Implementation.** In
[crangestat_general.c](../../src/crangestat/crangestat_general.c),
`crs_weighted_percentile` at line 809 uses
`tolerance = 1e-12 * fabs(W)`. That tolerance treats this boundary as a
strict crossing, while the reference averages the adjacent observations.
The existing `_pctile` compatibility code in
[cegen_xtile.c](../../src/cegen/cegen_xtile.c), `cuts_weighted` around
lines 783–804, uses `1e-7 * W` and examines both the current and previous
cumulative totals. It is useful prior work, not sufficient evidence that
one constant change covers every `crangestat` case.

**Fix plan.**

1. Define the positive-weight boundary rule from `_pctile`, including the
   case where both adjacent cumulative totals are within tolerance.
2. Use a shared helper with an explicit reference policy if that reduces
   duplication; otherwise implement the same tested rule locally. Keep
   the existing collapse-like extension for nonpositive `iweight` totals
   distinct from positive-weight `_pctile` behavior.
3. Verify the rule after each window's exclusions, missing-value removal,
   and weight filtering. Exercise `by()`, `excludeby()`, repeated bounds,
   singleton windows, and empty windows.
4. Add differential cases to
   [bounds and statistics tests](../../tests/stata/commands/crangestat/bounds_and_statistics.do)
   and [kernel path tests](../../tests/stata/commands/crangestat/kernel_paths.do).
   Derive expected values from `_pctile` on the actual retained window.

**Acceptance.** Both rows return 5 in the reproduction, including after
interval and group exclusions. Test weighted `median`, `p25`, `p75`, and
`iqr` as well as tail percentiles, across all supported weight types.

## F3 cwinsor changes data using incompatible weighted cutoffs

**Observed behavior.** On the same two observations,
`cwinsor x [aw=w], cuts(50 50) generate(cw)` creates `(10, 10)`.
`gstats winsor x [aw=w], cuts(50 50)` creates `(5, 5)`.
Equal cuts are explicitly allowed by the
[cwinsor documentation](../commands/cwinsor.md); they make the cutoff
error easy to see. With the ordinary unequal cuts `cuts(25 50)`, the same
candidate produces `(0, 10)` while the reference produces `(0, 5)`.

The disagreement also occurs with integer weights `(10000000, 10000001)`
for **all four supported weight types**: `aw`, `fw`, `iw`, and `pw`.
`cwinsor` returns 10 and `gstats winsor` returns 5. Thus, this finding is
not limited to decimal weights or their binary representation.

**Implementation.** In
[cwinsor_impl.c](../../src/cwinsor/cwinsor_impl.c),
`weighted_percentile` at line 189 uses `1e-12 * fabs(total)` to recognize
a boundary. `weighted_two_percentiles` at line 210 rescales weights by
their maximum and uses compensated summation. Those choices limit overflow
and rounding error, but do not implement the reference's boundary rule.

**Fix plan.**

1. Characterize weighted `gstats winsor` cutoffs directly, including their
   behavior under weight rescaling. Preserve the separate unweighted
   `winsor2` contract.
2. Repair the boundary selection in `weighted_percentile`; explicitly
   account for normalization and the adjacent cumulative totals. Check
   the reference's behavior for tiny intervening weights and tied values.
3. Test both returned cutoff matrices and transformed values. Cover
   `generate()`, `replace`, `trim`, `by()`, integer/float/double storage,
   and excluded or missing observations.
4. Add the small deterministic cases to
   [cwinsor parity tests](../../tests/stata/commands/cwinsor/parity.do)
   and retain [rounding tests](../../tests/stata/commands/cwinsor/rounding.do)
   and [rollback tests](../../tests/stata/commands/cwinsor/rollback.do)
   as required checks.

**Acceptance.** Both weighted reproductions agree with `gstats winsor`.
Test an ordinary unequal pair of cutoffs as well as `cuts(50 50)`.
Preserve the documented `cuts(0 100)` behavior and negative-weight rejection.

## Reproducing F1 through F3

Run from the repository root with the intended candidate first on `adopath`.
The following code is self-contained apart from ctools and the installed
`gstats` reference. Restore the desired processor count afterward if running
in an interactive session.

```stata
clear all
set more off
adopath ++ build
set processors 1
set obs 2
generate double x = 10*(_n-1)
generate float w = 1 + (_n==2)*2^(-23)
generate byte k = 1

_pctile x [aw=w], p(50)
display r(r1)                         // reference: 5

preserve
collapse (median) x [aw=w]
list x                               // reference: 5
restore

preserve
ccollapse (median) x [aw=w]
list x                               // candidate: 10
restore

crangestat (median) cr=x [aw=w], interval(k 0 0)
cwinsor x [aw=w], cuts(50 50) generate(cw)
gstats winsor x [aw=w], cuts(50 50) suffix(_g)
list x cr cw x_g                      // cr=10, cw=10, x_g=5
```

Additional measured boundaries used double weights `(1, 1 + 10^-e)` with
the same `x`. The table records the single median or cutoff, not a relative
error measure.

| Weight perturbation | `collapse` | `ccollapse` | `_pctile` | `crangestat` | `gstats winsor` | `cwinsor` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `10^-4` or `10^-5` | 10 | 10 | 10 | 10 | 10 | 10 |
| `10^-6` | 5 | 10 | 10 | 10 | 5 | 10 |
| `10^-7` through `10^-11` | 5 | 10 | 5 | 10 | 5 | 10 |
| `10^-12` through `10^-15` | 5 | 10 | 5 | 5 | 5 | 5 |
| Integer weights `(10000000, 10000001)`, analytic weight | 10 | 10 | 5 | 10 | 5 | 10 |

This table is why the implementation plan calls for separate reference
policies. In particular, the integer-weight row passes for `ccollapse`
while exposing the other two defects.

## F4 cegen has additional extreme arithmetic differences

**Observed behavior.** For a by-group containing four double values equal
to `8e307`, double-output `egen` and `cegen` produce:

| Function | `egen` | `cegen` | Interpretation |
| --- | ---: | ---: | --- |
| `mdev` | 0 | missing | C's overflowed group sum contaminates deviations; the true deviation of this constant group is 0 |
| `median` | missing | `8e307` | C retains a finite median that native's intermediate expression loses |
| `mad` | missing | 0 | The differing median propagates into absolute deviations |
| `iqr` | missing | 0 | The differing quartiles propagate into their difference |

The existing documented `sd()` overflow exception was also reproduced,
but is **not a new finding**. The documentation does not currently identify
the other four differences.

**Implementation.** Relevant sites in
[cegen_stats.c](../../src/cegen/cegen_stats.c) are `order_pair_mean` at
line 87, `order_statistic` at line 159, the grouped `CEGEN_FN_MDEV` case
at line 594, and the unsorted grouped moment path around lines 897–924.
The deviation paths add raw values before dividing by the count. Four
values of `8e307` overflow that sum. The order-statistic path computes an
adjacent-value average in C without all of Stata's intermediate
missing-value conversions.

**Fix plan.** Treat this as a specific contract decision, not a reason to
rewrite all arithmetic globally.

1. Add the reproduction below for sorted and interleaved groups, with
   float and double outputs. Add nearby magnitudes and mixed signs to
   distinguish intermediate overflow from a genuinely unrepresentable result.
2. For `mdev`, choose either exact native compatibility through a narrow
   overflow fallback, or a stable finite-mean/deviation calculation for
   cases with a representable result. If choosing improved arithmetic,
   document how it differs from native's missing-term treatment. Do not
   change ordinary group accumulation order incidentally.
3. For `median`, `mad`, and `iqr`, retaining the mathematically meaningful
   C results is reasonable. State the exception in
   [cegen documentation](../commands/cegen.md) and
   [cegen help](../../build/cegen.sthlp), and test it explicitly. If exact
   native parity is required instead, restrict the fallback or arithmetic
   emulation to the affected extreme cases and grouped execution path.
4. Keep the existing `sd()` exception unchanged unless a separate decision
   intentionally expands the scope.

**Acceptance.** Every row above has an explicit expected result and a
documented policy. Both grouped execution paths implement that policy;
ordinary-value parity and storage-promotion tests continue to pass.

```stata
clear
set obs 4
generate double x = 8e307
generate byte g = 1
foreach f in mdev median mad iqr {
    egen double native = `f'(x), by(g)
    cegen double candidate = `f'(x), by(g)
    list x native candidate, noobs
    drop native candidate
}
```

## F5 cegen evaluates an r dependent qualifier differently

**Observed behavior.** After summarizing `x = 1, ..., 10`, the following
calls both leave rows 6–10 missing, but native `egen` writes 5.5 into
rows 1–5 and `cegen` writes 3.

```stata
foreach cmd in egen cegen {
    clear
    set obs 10
    generate double x = _n
    quietly summarize x, meanonly
    `cmd' double y = mean(x) if x < r(mean)
    list x y, noobs
}
```

The C answer is the mean of the observations selected by the caller's
original `r(mean)`. Native `egen` reuses the unevaluated qualifier through
its internal summarize/generate sequence, during which `r()` changes.
Consequently, this is a substitution-compatibility issue; it does not
establish that 3 is a mathematically inferior answer.

**Implementation.** [cegen.ado](../../build/cegen.ado), around lines
849–863, turns the qualifier into a sample marker before computation.
The installed reference `_gmean.ado` evaluates the qualifier during
multiple native operations. `cegen`'s documented compatibility exceptions
do not currently describe this distinction.

**Fix plan.**

1. Add this case to [cegen parity tests](../../tests/stata/commands/cegen/parity.do),
   keeping a separate fresh `summarize` before each command. Otherwise
   the comparison itself can alter `r()` and invalidate the test.
2. If exact native substitution is required, route affected calls through
   the existing native fallback before sample materialization or any
   helper that changes returned results. Detect actual result references,
   with tests for quoted text and nested expressions, rather than a broad
   substring match that catches harmless strings.
3. Alternatively, document that accelerated calls freeze the sample from
   the caller's current results. Recommend materializing a cutoff into a
   local scalar value before calling either command when scripts require
   stable selection. Test preservation of caller results independently.
4. Probe other result-dependent functions and `e()`/`s()` references before
   generalizing the policy. Only this `mean()`/`r(mean)` reproduction is
   established here.

**Acceptance.** The documented contract predicts the reproduction exactly.
If parity is chosen, native and candidate results agree. If frozen sampling
is retained, the behavior is an explicit tested exception.

## Validation completed

### Command and shared Stata suites

The repository harness ran **70 distinct cases: 69 passed and one was
blocked by its reference-version guard**. Passing cases reported **8,919
counted checks**, zero failed checks, and zero skipped checks; some additional
cases use assertions rather than counted checks.

The 70 cases comprise 64 command cases across all 21 requested implementations
and six shared I/O cases. The malformed-file import case initially produced
no log because a relative output directory was interpreted inside a disposable
fixture workspace. Repeating it with an absolute output path passed. It is
not classified as a `cimport` crash.

The six additional shared suites all passed: delimited options, Excel
options, file integrity, I/O parity, encoding, and XLSX text nodes. They
cover areas that the command-only suites do not fully exercise.

### Independent differential probes

| Probe | Outcome |
| --- | --- |
| Weighted percentile perturbation sweep, exact float weights, and four weight types | Reproduced F1–F3 |
| Grouped extreme-value `cegen` statistics | Reproduced F4; separately confirmed the documented `sd()` exception |
| `r(mean)` qualifier with fresh native/candidate inputs | Reproduced F5; analogous `collapse`/`ccollapse` probe agreed |
| `cdestring` on 2,563 deterministic numeric/malformed/Unicode strings, seed 20261201 | No discrepancy at the existing seven-significant-figure standard across `force`, `force float`, `force percent`, and `force dpcomma`; missing-code comparisons were exact |
| `creplace` intermediate overflow and extended missing values on one million rows | No discrepancy for the selected arithmetic, comparison, `floor`, `ceil`, and `int` expressions |
| `creshape` Unicode and invalid string suffixes | Selected native/candidate outcomes agreed |
| `cdistinct` on 50,000 rows with numeric/string keys, missing codes, filtering, and sorted joint keys | Seven independent cardinality checks against native `egen tag()` passed |

### Native failure and kernel tests

The normal native test invocation could not link the requested undefined
behavior sanitizer with the installed MinGW toolchain. An audit-only runner
then retained assertions, floating-point flags, and serial/OpenMP variants,
removed the unavailable sanitizer flag, and selected `STWIN32`. It did not
modify production sources or committed tests.

Seven of eleven invoked test functions completed successfully: command
failure paths, joinby paths, replace paths, group windows, label paths,
new command kernels, and split tokens. This included selected allocation,
publication, transfer-error, stale-cache, and parallel execution checks.

Four functions remained incomplete in that adapted environment:

| Test function | Observed obstacle |
| --- | --- |
| `test_cbsample_rangestat_failures_native` | Undefined reference to `ctools_sort_dispatch` |
| `test_destring_paths_native` | Undefined references to string-arena and sort implementation functions |
| `test_encode_labels_native` | Fixture's temporary-file creation assertion failed |
| `test_winsor_transport_native` | Fixture uses `posix_memalign`, unavailable in the selected Windows compilation |

These are unresolved validation/fixture problems, not proof of runtime bugs
in the corresponding Stata commands. A supported sanitizer runner remains
a release requirement; these adapted executions are not sanitizer coverage.

### Distinct reference gap

`commands/cdistinct/parity` requires `distinct` 1.4.3. The installed reference
is 1.2.1, and the suite correctly refused to compare against it. Attempts to
retrieve the pinned reference from the official archive did not succeed.
The independent cardinality checks above cover core counting only. Table
formatting, filtering defaults, error behavior, and full 1.4.3 parity still
need the correct package before release. Do not bypass the version guard or
change expected results to those of 1.2.1.

## Coverage by command

Source review concentrated on sample selection, missing values, numeric
boundaries, key ordering, cardinality growth, metadata, allocation failure,
and publication/rollback behavior. It was a targeted source audit supported
by executable tests, not an exhaustive proof over every path or platform.

| Command | Command cases | Main review and validation focus | Result |
| --- | ---: | --- | --- |
| `cimport` | 6 passed | Dispatch, parsing/type inference, chunked strings, malformed inputs, paths, Parquet; shared encoding/Excel/integrity suites | No new defect confirmed |
| `cexport` | 4 passed | Buffered/asynchronous output, file commit/error cleanup, dates, metadata, Excel edits, Parquet | No new defect confirmed |
| `csort` | 4 passed | Dispatch and ordered shortcuts, stable ties, missing keys, row staging, qualifiers and aliases | No new defect confirmed |
| `cmerge` | 5 passed | Key comparison, missing codes, type/metadata handling, using lists, frames, rollback | No new defect confirmed |
| `cjoinby` | 2 passed | Join expansion, unmatched/update behavior, allocation and transfer failures, serial/parallel paths | No new defect confirmed |
| `crangejoin` | 1 passed | Inclusive bounds, grouping, invalid/missing bounds, output cardinality limits and cleanup | No new defect confirmed |
| `creshape` | 2 passed | Key/name validation, wide/long options, metadata, Unicode suffix probes | No new defect confirmed |
| `ccollapse` | 2 passed | Weights, quantiles, grouped paths, reference exceptions | F1 |
| `cegen` | 4 passed | Grouped/row statistics, percentile formulas, sample timing, storage types, extreme arithmetic | F4–F5 |
| `creplace` | 3 passed | Accelerated expression boundaries, fallback, storage rounding, extended missings, error paths | No new defect confirmed |
| `crangestat` | 8 passed | Window bounds/exclusions, weighted statistics, kernel dispatch, missing keys, variance | F2 |
| `cdistinct` | 1 reference-blocked | Ordered/hash counting, mixed keys, missing codes, qualifiers; seven independent count assertions | No new defect confirmed; full parity remains incomplete |
| `cencode` | 5 passed | Existing/new labels, mapping, string staging, errors, label-file protocols | No new defect confirmed |
| `cdecode` | 2 passed | Label parsing, extended missing codes, string width, metadata and publication | No new defect confirmed |
| `cdestring` | 3 passed | Parsing and ignore options, Unicode, overflow/missing conversions, deterministic fuzz inputs | No new defect confirmed |
| `csplit` | 1 passed | Delimiter precedence, token limits, whitespace, empty fields, UTF-8 and staged output | No new defect confirmed |
| `cinterpolate` | 1 passed | Duplicate keys, linear/cubic evaluation, endpoints, missing values and publication | No new defect confirmed |
| `ctsfill` | 1 passed | Panel/time grids, full expansion, missing panels, integer limits and storage widening fallback | No new defect confirmed |
| `cwinsor` | 4 passed | Cutoff computation, weights, rounding, grouped data and rollback | F3 |
| `csample` | 3 passed | Draw counts, group/qualifier handling, RNG and staged publication | No new defect confirmed |
| `cbsample` | 2 passed | Strata/clusters, counts/weights, generated cluster IDs and rollback | No new defect confirmed |

Passing existing suites does not negate the new findings: the focused boundary
cases produced failures outside those suites' current coverage. Likewise,
the conversion commands' passing results apply to the frozen candidate;
concurrent edits require fresh validation on the final artifact.

## Implementation sequence and release gates

1. **Preserve the reproductions.** Add small deterministic tests for F1–F3
   before changing their implementations. Add F4–F5 as explicitly labeled
   compatibility tests once the intended contract is selected. Pin the native
   reference versions and record returned values, not only relative errors.
2. **Repair the weighted rules.** Implement F1 separately from the `_pctile`
   rule used by F2. Characterize F3's `gstats` rule independently. A common
   sorting/cumulative-search utility is reasonable, but reference policy,
   negative-weight extensions, and normalization must remain explicit.
3. **Resolve cegen compatibility.** Implement the narrowly selected fixes
   or fallbacks, and update both Markdown documentation and Stata help for
   retained exceptions. Avoid changing stable accumulation behavior for
   ordinary inputs as a side effect.
4. **Close validation gaps.** Install `distinct` 1.4.3 in an isolated test
   reference directory. Run native fault/sanitizer tests on a supported
   toolchain, resolving missing fixture dependencies or portability issues
   without disabling assertions or silently dropping failing cases.
5. **Build the release candidate.** Rebuild from the intended final source,
   freeze the resulting package, and record its source revision and plugin
   hashes. On Windows, use the PowerShell/OpenMP build procedure in AGENTS.md.
6. **Run the final release checks.** Repeat the 64 command cases, the six
   shared I/O cases, new regression cases, and supported native tests against
   that frozen artifact. Include serial and parallel execution for affected
   grouped paths. Run repository documentation checks after help changes.
   Run the platform matrix required by the project's release process; this
   audit's executable evidence is Windows-only.

Release acceptance requires F1–F3 to match their selected references, F4–F5
to have explicit tested behavior, the distinct suite to pass with its pinned
reference, and the final package to pass the required command and native
checks. Performance smoke checks may follow correctness changes, but the
published README benchmark data and chart should be refreshed only through
the documented benchmark workflow if a refresh is separately requested.

## Local audit evidence

The working-copy evidence directory is `temp/release_audit_20261201/`.
It is scratch output, not a durable checked-in test artifact. The reproductions
above are included here so that the findings remain usable without that directory.

| Evidence | Files within the audit directory |
| --- | --- |
| Command suite results and logs | `baseline/results.json`, `baseline/*.log` |
| Corrected malformed-input and shared I/O results | `io_followup/results.json`, `io_followup/*.log` |
| Weighted failures | `probe_exact_weights.do/.log`, `probe_weight_grid.do/.log`, `probe_weight_types.do/.log` |
| cegen compatibility | `probe_egen.do/.log`, `probe_r_results.do/.log` |
| Minimal report examples and unequal winsor cutoffs | `verify_report.do/.log` |
| Additional probes | `probe_strings.py`, `probe_strings.do/.log`, `probe_replace.do/.log`, `probe_reshape_names.do/.log`, `probe_distinct.do/.log` |
| Native execution limitations and adapted results | `native.txt`, `run_native.py`, `native_windows.txt`, `native_windows_results.json` |

