# Command compatibility audit, fixes, and validation

Audit and implementation date: December 1, 2026.

Grouped `cwinsor` now uses the exact grouped-`egen` percentile boundary rule.
This fixes the highest-priority numerical defect: a fixture where 999 output
values were 500 instead of the reference's 0. The other changes accept valid
reference syntax, preserve stored results and metadata, and extend accepted
inputs, with explicit modes for incompatible existing contracts.

All 17 findings below now have implementations and regression coverage. The
implementation record gives the actual interfaces and routing decisions;
the original audit and proposals follow it for context. Reference behaviors
that discard values or change an established ctools contract are available
through explicit compatibility options. Ordinary supported operations retain
their compiled implementations. A few previously unsupported cases use the
installed reference command, as detailed below.

## Implementation record

| ID | Implemented behavior | Regression coverage |
| --- | --- | --- |
| 01 | Unweighted grouped `cwinsor` uses the exact grouped-`egen` percentile boundary test, including a single by-group. `compat(gstats)` selects the gstats rule. Both existing quickselect paths remain in place. | [rounding.do](../../tests/stata/commands/cwinsor/rounding.do): 33.3% boundaries, one/multiple groups, float/double, winsor/trim, and an ungrouped control. |
| 02 | `cegen rank(), suffix()` labels tied integer ranks for `field`/`track` and accepts `unique` with its existing deterministic tie ordering. Label work runs only when requested; reference option conflicts retain their errors. | [options.do](../../tests/stata/commands/cegen/options.do): values, labels, qualifiers, no ties, unique ranks, and invalid combinations. |
| 03 | `cegen` delegates expressions or qualifiers containing `r(...)` to `egen` before a helper can change the incoming results. Normal expressions remain compiled. | [options.do](../../tests/stata/commands/cegen/options.do): `mean`, `total`, and `rank` with a freshly established `r(mean)` qualifier for each reference/candidate call. |
| 04 | `csort, compat(sort)` preserves the caller's complete `r()` state. The default still returns csort diagnostics. The preservation branch recurses without `compat()`; ordinary sorting has no additional worker call. | [reference_mode.do](../../tests/stata/commands/csort/reference_mode.do): scalars, macros, matrices, already-sorted/plugin/native-strL paths, `in`, `stable`, `verbose`, and errors. |
| 05 | `cwinsor, compat(winsor2)` and `compat(gstats)` create `_w`/`_tr` outputs by default. Existing ordinary `cwinsor` calls retain their output policy. | [reference_modes.do](../../tests/stata/commands/cwinsor/reference_modes.do): both reference modes, winsor/trim, and unchanged source values. |
| 06 | `compat(gstats)` preserves source storage and formats for generated targets and does not pre-round cutoff values to source storage. Integer rounding occurs when results are stored, as in gstats. | [reference_modes.do](../../tests/stata/commands/cwinsor/reference_modes.do): five storage types, grouped/ungrouped, winsor/trim, weighted/unweighted, values and metadata. |
| 07 | Strict `compat(winsor2)` grouped replacement clears excluded rows for winsorization and retains them for trimming. A snapshot protects the extra writes on this specific path, unless `fast` was explicitly requested. | [reference_modes.do](../../tests/stata/commands/cwinsor/reference_modes.do): `if`/`in`, winsor/trim, and fault-injected rollback of excluded rows. |
| 08 | Strict winsor2 mode accepts reversed cuts and returns without creating or changing outputs for the all-endpoints pair. It also uses winsor2's suffix/replace conflict and target-collision errors. | [reference_modes.do](../../tests/stata/commands/cwinsor/reference_modes.do): existing outputs, reversed endpoints, no-op, and validation. |
| 09 | Wide `cgeonear` routes an overlapping output slot to a temporary variable and preserves the existing master column, including its type, format, label, and position. A collision with the master merge key remains an error. | [existing_outputs.do](../../tests/stata/commands/cgeonear/existing_outputs.do), [options.do](../../tests/stata/commands/cgeonear/options.do), and [parity.do](../../tests/stata/commands/cgeonear/parity.do): one/two neighbors, id/distance/both overlaps, incompatible existing types, and key protection. |
| 10 | Wide `cgeonear` returns 106 for a strL master identifier, matching the reference branch. Other branches retain their existing validation. | [existing_outputs.do](../../tests/stata/commands/cgeonear/existing_outputs.do): direct reference return-code comparison. |
| 11 | The CSV scan distinguishes a recognized but unavailable charset converter from bad input. Only that capability result routes to native `import delimited`, before dataset mutation, with original import options and returned results. | [encodings.do](../../tests/stata/commands/cimport/encodings.do): four audited converter gaps, non-ASCII HKSCS, stateful Japanese text, return metadata, and an unknown-name failure that preserves existing data. |
| 12 | `cfuzzyjoin match` routes custom similarity, scoring, and weighting callbacks to `matchit`. Built-in functions keep the compiled path. Reference lookup errors propagate. | [extensions.do](../../tests/stata/commands/cfuzzyjoin/extensions.do): individual/combined custom Mata callbacks, column comparisons, joins, and a missing callback. |
| 13 | Built-in matching loads complete long strL text. For joins with strL output, the plugin returns source-row indexes and Mata publishes the complete strings. Ordinary fixed-string joins retain the original five-output layout; link/group limits are unchanged. | [extensions.do](../../tests/stata/commands/cfuzzyjoin/extensions.do) and [options.do](../../tests/stata/commands/cfuzzyjoin/options.do): long column comparisons and joins, multiple scoring modes, exact output text, and the former 3,000-byte rejection fixture. |
| 14 | `creghdfe` routes ordinary `technique(lsmr)` and `technique(lsqr)` to `reghdfe`, preserving native estimation and prediction/replay contracts. The existing compiled individual-effect LSMR implementation remains selected for that supported case. | [options_reghdfe.do](../../tests/stata/commands/creghdfe/options_reghdfe.do): exact coefficients, covariance matrices, samples, command identity, and replay for both techniques. |
| 15 | `cppmlhdfe, groupvar()` reuses fitted FE factors and shared connectivity code, numbers components in reference order, and stages the requested output for publication after success. No connectivity output is computed without the option. | [mobility_groups.do](../../tests/stata/commands/cppmlhdfe/mobility_groups.do): FE order, nested effects, separation, qualifiers, DOF choices, values, metadata, collisions, and failed-fit cleanup. |
| 16 | `civreghdfe, sw` routes to `ivreghdfe` before estimator setup, retaining the complete Stock–Watson covariance and auxiliary statistics, native prediction, and replay. | [stock_watson.do](../../tests/stata/commands/civreghdfe/stock_watson.do): coefficients, covariance, F/identification statistics, samples, robust/small variants, replay, and missing panel declaration. |
| 17 | `cinterpolate, cubic compat(cipolate)` delegates to `cipolate` with the original selection and grouping. The ordinary distinct-anchor cubic algorithm remains compiled. Reference-only setup is isolated from the ordinary call path. | [reference_mode.do](../../tests/stata/commands/cinterpolate/reference_mode.do): duplicate anchors, grouped calls, qualifiers, invalid mode use, and the retained distinct-anchor result. |

The shared estimator delegation helper is
[`src/ado/_ctools_reference.ado`](../../src/ado/_ctools_reference.ado).
It removes ctools execution controls and normalizes bare `verbose` without
discarding analytical options. Delegated estimates retain the reference's
`e(cmd)` and add `e(ctools_cmd)` so ctools replay can select the same reference.
These routes require the corresponding community package to be installed.
They run at reference-command speed; native LSMR/LSQR and Stock–Watson
acceleration remain future work, rather than silently substituting a different
solver or covariance estimate.

The new interfaces are documented in the ten affected command guides and
help files, [compatibility overview](../COMPATIBILITY.md), and
[I/O notes](../IO_PARITY.md). The option evidence inventory includes the new
options. The ado/plugin protocol is now **6**, since the import capability
signal, long-text output layout, and PPML output slot require a matched build.

Two deliberate policies remain: ordinary `cwinsor` keeps its established
replacement/type behavior, and even `compat(gstats)` does not reproduce the
reference's weighted all-endpoints zeroing defect. No published benchmark
chart or timing file was edited.

## Validation record

- **Stata regression suites:** 44 distinct selected command suites passed
  across the broad run and targeted reruns. Coverage included every cegen,
  cwinsor, csort, cgeonear, cinterpolate, cimport, and cfuzzyjoin suite, plus
  the affected OLS, IV, and PPML suites. PPML's existing parity suite alone
  checked 1,310 comparisons; separation, rollback, and mobility output suites
  also passed. Final sorting/interpolation dispatch changes were followed by
  their seven suites and a corrected reference-mode rerun.
- **Test isolation:** the cfuzzyjoin child-process test driver now derives its
  filename from its unique result path, avoiding a collision with another
  simultaneous test session. Its full options suite passed after this fix.
- **Repository checks:** 17 of 21 repository checks passed. The remaining four
  are host/harness limitations: `build.compiler_probes` requires Windows
  symlink privileges; `build.fail_fast` does not produce its POSIX fake-compiler
  log on this host; `build.incremental` loses Windows path separators through
  POSIX argument parsing; and `release.macos_signing` requires unavailable
  `shasum`. These are not recorded as passing. Package checking verifies every
  embedded protocol stamp, including multiple consistent stamps in a loader.
- **Documentation and release checks:** release synchronization passed, the
  documentation checker passed for 68 files, and all 724 public options have
  test evidence. The scoped whitespace check passed.
- **Build:** the OpenMP Windows plugin built successfully in an isolated output
  directory. The normal `build/ctools_windows.plugin` was locked by an existing
  Stata session, which was left running. Tests used the matching isolated
  ado/help/plugin directory through `CTOOLS_TEST_PLUGIN_DIR`. Close the Stata
  session before rebuilding the normal location with the command below; the
  protocol-6 ado files cannot use the older loaded plugin.

Local logs, frozen baseline, candidate build, and timing scripts are in
`temp/compatibility-fixes/` (ignored by Git). The broad suite log is
`regressions.txt`; corrected suites are in `corrected-tests.txt`,
`dispatch-tests.txt`, and `interpolate-dispatch-test.txt`. Repository outcomes
are in `repo-supported.txt` and `repo-posix-path.txt`; the final supported
subset passed together in `repo-final.txt` (17 passed, four excluded).

```powershell
$env:MSYSTEM='MINGW64'
& C:\msys64\usr\bin\bash.exe -lc "cd /g/GitHub/stata-ctools && make windows"
```

## Performance validation

The pre-edit `build/` was frozen before implementation. Both builds were run
in fresh Stata processes on this Windows host, with a warmup and repeated
measurements. The larger-workload sequence was baseline/candidate/candidate/
baseline, giving 12 measured observations per task and build. After an initial
small-call timing pass identified dispatch overhead, sorting and interpolation
dispatch were simplified and the small-call measurements repeated with longer
loops. These are local regression checks, not published speed claims: other
work was active on the host, and short timings remain sensitive to scheduling.

Larger-workload medians (milliseconds per command):

| Workload | Observations | Before | After | Change |
| --- | ---: | ---: | ---: | ---: |
| `cegen_mean` | 1,000,000 | 10.0 | 9.0 | -10.0% |
| `cegen_rank` | 1,000,000 | 23.5 | 22.5 | -4.3% |
| `cwinsor` | 1,000,000 | 23.5 | 23.0 | -2.1% |
| `cwinsor_by` | 1,000,000 | 27.5 | 24.0 | -12.7% |
| `csort` | 1,000,000 | 23.0 | 22.0 | -4.3% |
| `cinterpolate` | 1,000,000 | 38.0 | 36.0 | -5.3% |
| `creghdfe` | 150,000 | 19.0 | 18.5 | -2.6% |
| `civreghdfe` | 150,000 | 27.0 | 26.0 | -3.7% |
| `cppmlhdfe` | 150,000 | 86.5 | 74.0 | -14.5% |
| `cfuzzyjoin` | 75,000 | 18.0 | 16.0 | -11.1% |
| `cimport` | 75,000 | 13.0 | 13.0 | +0.0% |
| `cgeonear` | 20,000 × 2,000 neighbors | 10.0 | 10.0 | +0.0% |

No larger-workload median increased in this snapshot comparison. The observed
decreases are not claimed as speedups attributable to these fixes.

Small-call follow-up: 12 alternating baseline/candidate pairs in one Stata
session, clearing programs and selecting the appropriate frozen ado/plugin
directory between builds. Each measurement follows a warmup and executes
1,000 calls on 100 rows. The table reports milliseconds per call, including
the same loop/cleanup overhead for both builds. The last column is the median
of each paired percentage change, rather than the ratio of the two overall
medians; disagreement between those statistics illustrates the timing noise.

| Workload | Before (ms/call) | After (ms/call) | Median paired change |
| --- | ---: | ---: | ---: |
| `cegen_small` | 0.7920 | 0.8665 | +4.8% |
| `csort_sorted` | 0.0765 | 0.0735 | +5.7% |
| `cwinsor_small` | 0.8855 | 0.8940 | +1.1% |
| `cinterpolate_small` | 0.2775 | 0.2950 | +2.6% |

The final small-call comparison suggests roughly 1–6% fixed overhead, with
substantial host variation. It does **not** establish zero regression for
tiny repeated calls. Ordinary paths do not add observation-level passes;
remaining overhead includes the compatibility-option checks and state-sensitive
expression detection. New rank labels, PPML connectivity output, long-string
publication, and strict winsor2 snapshots are charged only to the requesting
paths. Reference-delegated calls run at reference speed.

Raw and aggregate measurements are in `timings-raw.json`,
`timings-small-raw.json`, and `timings-paired-raw.json`, with corresponding
`*-summary.json` files under `temp/compatibility-fixes/`. The timing scripts
are `timing.do`/`timing.py`, `timing-small.do`/`timing-small.py`, and
`timing-paired.do`/`timing-paired.py`. The frozen baseline plugin SHA-256 is
`77ce194eebf6e228db4533c1bd729ace188358d803cac629d45d7bbcaf3dcaad`;
the tested candidate plugin SHA-256 is
`aadaee7b2cfc03fe6a99f14070d6e2259ea5b7fd15def3a3b8685b607f450cc4`.
These are snapshots of a working tree with pre-existing and concurrent edits,
not an isolated release-to-release benchmark.


## Original audit: scope and evidence

- Reviewed the compatibility overview, file-format notes, all 32 command
  guides, and the wrappers, C implementations, and tests relevant to the
  candidate differences. This is a targeted compatibility audit, not a claim
  that every command and option has been exhaustively tested.
- During the audit, reproduced the findings in four temporary Stata probe files, using the
  repository's `tests.harness.stata.run_do` launcher. Each completed probe had
  a verified completion marker. Tests used generated data and temporary files;
  no implementation, existing tests, plugin, or published benchmark was edited
  in that phase. Implementation and validation followed the user's next request.
- Runtime: StataNow/MP 19.5 for Windows, revision October 14, 2026. Repository
  `build/` was first on the ado-path. References included `egen` 3.4.2,
  `_grank` 3.2.0, `winsor2` 1.1, `gstats.ado` 0.5.0, `geonear` 2.0.3,
  `reghdfe` 6.13.1, `ivreghdfe` 1.1.4, and `ppmlhdfe` 2.3.3.
- Audited the existing **modified working tree**, based on commit
  `7e4a6eb831714414058cf92596a93f214bf5e36b`; findings describe those files and
  the installed references, not an untouched release. The tested Windows
  plugin's SHA-256 was
  `77ce194eebf6e228db4533c1bd729ace188358d803cac629d45d7bbcaf3dcaad`.
- Source locations below name functions or branches as well as approximate
  line numbers, so they remain useful as the working tree evolves. Reference
  source means the installed ado implementation, with versions recorded above;
  see also [pinned references](../ATTRIBUTION.md).

## Priorities and implementation order

P1 means values or source data can change materially during a command-name
substitution. P2 means valid workflows fail, lose state, or change metadata.
P3 means a narrow error-contract difference or optional emulation of a
reference quirk. Effort is relative: small is chiefly an ado change; medium
crosses parsing, publication, or shared helpers; large adds a numerical method.

| ID | Command and difference | Priority | Recommended disposition | Effort |
| --- | --- | --- | --- | --- |
| 01 | `cwinsor` grouped percentile boundary | P1 | Fix current calculation | Small–medium |
| 02 | `cegen rank()` rejects `suffix()` | P2 | Support or narrowly delegate | Small |
| 03 | `cegen` changes state-sensitive qualifiers | P2 | Offer exact reference routing | Small–medium |
| 04 | `csort` clears the caller's `r()` | P2 | Add a state-preserving compatibility path | Small |
| 05 | `cwinsor` changes sources by default | P1 | Explicit reference mode and migration plan | Medium |
| 06 | `cwinsor` generated types differ from `gstats winsor` | P2 | Define and implement a gstats output policy | Medium |
| 07 | Grouped `cwinsor, replace` retains excluded rows | P3 | Emulate only in strict winsor2 mode | Small–medium |
| 08 | `cwinsor, cuts(0 100)` creates outputs unlike winsor2 | P3 | Early no-op in strict winsor2 mode | Small |
| 09 | `cgeonear` rejects existing wide output variables | P2 | Preserve existing columns as geonear does | Medium |
| 10 | `cgeonear` returns a different strL key error | P3 | Match the applicable reference branch | Small |
| 11 | Windows `cimport` rejects accepted encodings | P2 | Targeted native fallback, then converters | Medium |
| 12 | `cfuzzyjoin match` rejects custom Mata callbacks | P2 | Delegate custom-function calls | Small–medium |
| 13 | `cfuzzyjoin match` rejects long text that matchit handles | P2 | Targeted fallback or dynamic text loader | Medium |
| 14 | `creghdfe` rejects valid LSMR and LSQR requests | P2 | Reference fallback, then shared solver work | Small fallback; large native |
| 15 | `cppmlhdfe` rejects `groupvar()` | P2 | Reuse connectivity output machinery | Medium |
| 16 | `civreghdfe` rejects Stock–Watson `sw` | P2 | Reference fallback, then moment-covariance work | Small fallback; large native |
| 17 | Cubic `cinterpolate` differs on duplicate anchors | P3 | Optional exact cipolate routing | Small fallback |

Implement 01 first. Next take 02, 09, 11–13, and 15, which extend accepted
reference workflows without choosing a worse numerical answer. Resolve the
compatibility policy for 03–08 before changing their defaults. Treat 14 and
16 as separate numerical projects if native acceleration is required.

## Itemized findings

### 01 Grouped cwinsor uses the wrong percentile boundary rule

**Observed behavior.** Both commands succeed, but the following produces
`x_ref == 0` and `x_ct == 500` in the first 999 observations:

```stata
clear
set obs 3000
generate double x = cond(_n <= 999, 0, 1000)
generate byte g = 1
winsor2 x, by(g) cuts(33.3 99) suffix(_ref)
cwinsor x, by(g) cuts(33.3 99) suffix(_ct)
count if x_ref != x_ct
```

With `x = _n`, the lower cutoffs are 999 and 999.5. With `trim`, observation
999 is retained by `winsor2` and becomes missing under `cwinsor`. This is a
selection difference as well as a potentially large value difference.

**Cause and locations.**
[cwinsor_impl.c](../../src/cwinsor/cwinsor_impl.c), `percentile_position()`
and `compute_two_percentiles()` near lines 63–165, apply `_pctile`'s tolerant
integer-boundary rule. Both the one-group and multiple-group compute branches
call it. Grouped `winsor2` instead calls `_gpctile.ado`, whose exact equality
test and expression evaluation differ. ctools already implements that rule
in [cegen_stats.c](../../src/cegen/cegen_stats.c),
`cegen_percentile(..., by_formula)` near line 107.

**Proposed implementation.**

1. Select the grouped-egen rule for unweighted winsor2 semantics whenever
   `nby > 0`; do not infer it from the number of groups. One by-group still
   uses grouped semantics.
2. Reuse or extract the percentile index calculation already in
   `cegen_percentile`: compute `h = n * (p / 100)`, `k = floor(h + 0.5)`;
   average adjacent values only when `100*k == n*p`, otherwise select
   zero-based index `floor(h)`. Preserve the evaluation order.
3. Adapt the two-cut quickselect optimization to those selected indices.
   Keep the existing ungrouped rule and weighted gstats rule separate.
   Handle 0 and 100 with minimum/maximum explicitly: the egen percentile
   helper itself excludes those endpoints. Apply source-type rounding after
   selecting each grouped cutoff.
4. Update the unqualified cutoff description in
   [cwinsor's guide](../commands/cwinsor.md), which currently describes one
   unweighted rule for both routes.

**Acceptance tests.** Extend
[rounding.do](../../tests/stata/commands/cwinsor/rounding.do) with both fixtures
above; one and multiple groups; trim and winsorize; suffix and replace;
integer, float, and double sources; `if`/`in`; and 1 versus 8 threads. Include
noninteger percentiles at both endpoints and nearby values that must not be
averaged. Compare missing patterns and values exactly. Existing grouped tests
mainly use integer percentiles and do not exercise this boundary.

### 02 cegen rank rejects the supported suffix option

**Observed behavior.** For `x = (1, 1, 2, 100)`,
`egen r = rank(x), field suffix(T)` succeeds. The corresponding `cegen` call
returns 198. `_grank.ado` labels tied integer ranks with the suffix.

**Cause and locations.** The rank parser in
[cegen.ado](../../build/cegen.ado), near line 259, accepts only `field`,
`track`, and `unique`. The installed `_grank` accepts `suffix(string)`;
it rejects `by()` with a suffix with 190 and requires one of those rank modes.

**Proposed implementation.** Add `suffix()` parsing. The smallest complete
fix is to route calls containing it through `_cegen_egen`, preserving caller
version, expression, qualifiers, and original function options. A native
follow-up can keep C ranks and create labels in ado using `_getnewlabelname`:
count occurrences of each resulting rank, label only ranks occurring more
than once, and attach the label only when at least one tie exists. Avoid
scanning the entire dataset separately for every possible rank.

**Acceptance tests.** Extend
[cegen parity](../../tests/stata/commands/cegen/parity.do) for field, track,
and unique modes; ties and no ties; quoted suffixes; missing values; explicit
storage types; and invalid by/mode combinations. Compare decoded label text,
label attachment, return codes, and absence of leftover labels after errors.
The existing random-order difference for `unique` ties is a separate policy.

### 03 cegen evaluates returned-result qualifiers differently

**Observed behavior.** This reproducer gives `a = (2.5, 2.5, ., .)` and
`b = (1, ., ., .)` on the audited Stata version:

```stata
clear
set obs 4
generate double x = _n
quietly summarize x in 1/2
egen a = mean(x) if x < r(mean)
quietly summarize x in 1/2
cegen b = mean(x) if x < r(mean)
```

The same incoming `r(mean)` therefore does not imply the same output sample.
Native egen's internal commands can change returned results before evaluating
or reevaluating the qualifier. cegen materializes a selection marker.

**Locations.** [cegen.ado](../../build/cegen.ado), saved `ifexp` and the sample
block near line 849; `_cegen_egen` near line 1214; installed `_gmean.ado`.
This difference is already disclosed in [the guide](../commands/cegen.md).

**Proposed implementation.** Provide exact reference routing for qualifiers
that depend on mutable returned results. Dispatch before expression
materialization or helper commands can alter the incoming state; hold and
restore `r()` around any preliminary inspection. A conservative token-aware
detection of `r(...)` outside quoted strings can route these uncommon calls
to `_cegen_egen`. Also investigate state-dependent expressions and options
with the same mechanism. An explicit exact-reference option is preferable
if the parser cannot safely identify such dependencies.

**Acceptance tests.** Rerun the reproducer from separately reset incoming
results for each command. Test `mean`, `total`, `min`, `max`, and `pctile`,
with and without grouping, both first-load and already-loaded ado state.
Test quoted text containing `r(` to avoid false positives. Preserve the fast
path for a fixed local cutoff. Do not implement this by freezing the incoming
`r(mean)` and assuming that matches native egen; the example disproves it.

### 04 csort destroys returned results that sort preserves

**Observed behavior.** After `summarize x` on `x = (4, 3, 2, 1)`, native
`sort x` leaves `r(mean) == 2.5`; `csort x` leaves `r(mean)` missing. The
plugin path, already-sorted shortcut, and `in` fallback all showed the loss.
A later `generate centered = x - r(mean)` can consequently become all missing.

**Locations.** [csort.ado](../../build/csort.ado) is `rclass` at line 5.
Each success path posts its own statistics, including the block near line
310. This is a documented extension, not an accidental helper call.

**Proposed implementation.** Separate the worker's diagnostic results from
the public wrapper. In a reference-compatible path, use a non-rclass wrapper
that holds the complete incoming return set, runs the worker under capture,
and restores the saved results after success and cleanup. Preserve scalars,
macros, and matrices, not just `r(mean)`. Keep diagnostic publishing available
through an explicit option or the existing mode during migration. Do not
attempt exact compatibility with `return add`: colliding names such as
`r(N)` still have different meanings.

**Acceptance tests.** Extend
[sort parity](../../tests/stata/commands/csort/parity.do) with a sentinel
return set on plugin, already-sorted, `in`, strL fallback, and verbose paths.
Compare error behavior with native sort separately. Audit internal callers
before changing defaults, since existing ctools users may consume timings.

### 05 cwinsor modifies sources when both replacements create outputs

**Observed behavior.** On `double x = (1, 2, 3, 100)`:

- `winsor2 x, cuts(25 75)` and `gstats winsor x, cuts(25 75)` preserve `x`
  and create `x_w = (1.5, 2, 3, 51.5)`.
- `cwinsor x, cuts(25 75)` overwrites `x` with those values.
- With `trim`, the references default to `_tr` outputs; ctools changes the
  source's first value to missing.

Both the installed source and the
[gstats reference](https://gtools.readthedocs.io/en/master/usage/gstats_winsor/index.html)
specify generated suffixes by default. This is the largest interface hazard
when substituting the command name, although ctools documents its behavior.

**Locations.** [cwinsor.ado](../../build/cwinsor.ado), target validation and
`local inplace` near lines 169–196, and output creation near line 266.

**Proposed implementation.** Introduce a proposed
`compat(winsor2)` / `compat(gstats)` policy, resolving the output mode before
creating variables or undo state. A reference mode supplies `_w` or `_tr`
when the user has not requested in-place replacement or named outputs.
Keep the current default until an explicit migration/release decision is made.
For eventual drop-in defaults, require `replace` for source mutation.

The two references also differ on `suffix()` plus `replace`: winsor2 rejects
the combination, whereas gstats supports overwriting named targets. Preserve
that distinction in the policy instead of inferring a reference from whichever
option happens to appear. Share the policy with items 06–08.

**Acceptance tests.** Run equivalent calls from fresh copies of the four-row
fixture and compare original columns, generated names, values, types, labels,
formats, and return codes. Include default winsorization, default trimming,
explicit replace, existing `_w`/`_tr`, custom suffix, prefix, and generate.

### 06 cwinsor does not reproduce gstats generated storage types

**Observed behavior.** With `int x = (1, 2, 3, 100)` and `g = 1`:

```stata
gstats winsor x, by(g) generate(ref) cuts(25 75)
cwinsor x, by(g) generate(ct) cuts(25 75)
```

Both produce `(1, 2, 3, 51)`, but `ref` is `int` and `ct` is `float` under
the default numeric type. Metadata-dependent code, memory use, subsequent
assignment precision, and equality checks can change despite matching values.

**Locations.** [cwinsor.ado](../../build/cwinsor.ado), `precise_generated` and
direct-output type selection near line 252, weighted recasts near line 393,
and final `recast` near line 489.

**Proposed implementation.** Implement one output-type decision function
per reference policy and use it in both direct output allocation and staged
publication. In gstats mode, reproduce gstats target initialization and
storage decisions rather than borrowing winsor2's grouped `egen` default.
Keep working cutoffs in the precision required by that reference and round
at the same stage. Do not globally change suffix-only winsor2 output types.
Build the complete type matrix from reference runs before generalizing the
observed `int` case to weights or other types.

**Acceptance tests.** Add a gstats metadata matrix to
[cwinsor parity](../../tests/stata/commands/cwinsor/parity.do): all five numeric
types, `set type float` and `double`, grouped and ungrouped, trim, weights,
suffix/prefix/generate, and existing generated targets with replace. Check
storage, format, labels, and values independently; value-only tests miss this.

### 07 Grouped winsor2 replacement clears rows that cwinsor retains

**Observed behavior.** For `x = (1, 2, 3, 100)` and `g = 1`, run these on
separate copies:

```stata
winsor2 x if x < 100, by(g) replace cuts(25 75)
cwinsor x if x < 100, by(g) replace cuts(25 75)
```

The fourth value becomes missing under winsor2 and remains 100 under cwinsor.
The reference builds a temporary winsorized variable only for selected rows,
then replaces the source from that variable without a qualifier. The trimming
branch does not use that same unconditional replacement.

**Locations.** Installed `winsor2.ado`, grouped replace/winsorize branch;
[cwinsor.ado](../../build/cwinsor.ado), sample marking and in-place targets;
[cwinsor_impl.c](../../src/cwinsor/cwinsor_impl.c), selected-row publication.

**Proposed implementation.** Keep current sample-respecting behavior by
default. In strict winsor2 mode only, materialize the reference result column
with system missing outside the selected sample and publish that whole column
for grouped, unweighted, in-place winsorization. Include those extra writes in
rollback state. Do not apply this rule to trimming or gstats mode. Verify the
reference's treatment of `.a`–`.z` in this branch as part of implementation.

**Acceptance tests.** Compare `if`, `in`, their combination, missing source
values, multiple by-groups, and selected-empty groups. Assert the outside-
sample values explicitly and inject failure after publication to verify undo.
This is reference-quirk emulation, not a recommendation to erase excluded data.

### 08 The winsor2 all-endpoints call is a no-op

**Observed behavior.** `winsor2 x, cuts(0 100) suffix(_out)` returns 0 and
creates no output. `cwinsor` returns 0 and creates `x_out`. The reference exits
before checking output-name collisions; ctools continues through publication.

**Locations.** Installed `winsor2.ado`, the early `cuts()` check;
[cwinsor.ado](../../build/cwinsor.ado), cutoff parsing near line 149 and target
construction near line 266.

**Proposed implementation.** In strict winsor2 mode, recognize this pair and
return successfully before target creation, metadata changes, or collision
checks, matching reference validation order. Keep current behavior in the
ordinary ctools mode. Do not share this branch with gstats: its weighted
endpoint behavior is different again.

**Acceptance tests.** Check default outputs, suffix, replace, trim, existing
target names, dataset changed flag, labels, and sort metadata. Confirm no new
columns and no source changes. Keep tests of the weighted gstats endpoint
quirk separate; do not introduce its zeroing behavior as a general fix.

### 09 cgeonear rejects existing wide result columns

**Observed behavior.** With a base at `(0,0)`, two neighbors at `(0,1)` and
`(0,2)`, and an existing base variable `nid = 999`, this reference call succeeds:

```stata
geonear bid lat lon using neighbors, neighbors(nid nlat nlon) nearcount(1)
```

It keeps `nid == 999` and adds `km_to_nid` at about 111.19493. The matching
`cgeonear` call returns 110. For `nearcount(1)` the name is `nid`, not `nid1`.

**Locations.** [cgeonear.ado](../../build/cgeonear.ado), wide output creation
near lines 415–442: every output is required to be new. Native geonear's final
merge keeps existing master columns.

**Proposed implementation.** Build a publication map separating existing
and absent output names. Compute all neighbor IDs and distances into temporary
targets, then publish only absent columns and discard temporary counterparts
of existing columns. This avoids forcing a plugin store into an existing
column with an incompatible type. Keep existing values, labels, formats, and
positions. Retain the current checks for intrinsically invalid or internally
duplicated requested names. Extend undo tracking to temporary outputs.

**Acceptance tests.** Extend
[geonear parity](../../tests/stata/commands/cgeonear/parity.do) for existing
identifier, distance, and both columns; 1 and several neighbors; custom
generated stubs; miles; and existing columns of different types. Assert values
and metadata of retained columns, publication of absent columns, and rollback.

### 10 cgeonear reports the wrong error for a strL base identifier

**Observed behavior.** In the wide-form fixture above, changing `bid` to a
short-valued `strL` makes geonear return 106 and cgeonear return 109. Neither
command supports that base key in the reproduced call, so this is an error
contract mismatch, not evidence that cgeonear needs to accept it.

**Locations.** [cgeonear.ado](../../build/cgeonear.ado), strL checks near lines
352 and 623. [The existing parity test](../../tests/stata/commands/cgeonear/parity.do)
near line 408 deliberately asserts 109 for a strL identifier.

**Proposed implementation.** Match the observed reference return code for
the wide strL base-key branch. Probe neighbor identifiers and long output
separately before changing their codes; they may fail at a different reference
operation. Update tests from ctools-only expected codes to paired reference
checks, retaining validation before mutation.

**Acceptance tests.** Base and neighbor strL identifiers, wide and long
output, empty datasets, and valid short `str#` controls. Compare return codes
and dataset preservation independently of diagnostic wording.

### 11 Windows cimport lacks converters for accepted encoding names

**Observed behavior.** A file containing the ASCII bytes `x\nhello\n` imports
successfully with native `import delimited` under each of `Big5-HKSCS`,
`x-EUC-TW`, `x-ISCII91`, and `ISO-2022-JP-2`. The corresponding `cimport`
calls return 198 on this Windows build. Even the ASCII subset is rejected.

```stata
import delimited using "ascii.csv", clear encoding(Big5-HKSCS)
cimport delimited using "ascii.csv", clear encoding(Big5-HKSCS)
```

**Locations.** [cimport_encoding.c](../../src/cimport/cimport_encoding.c),
`cimport_convert_named_to_utf8()` near line 694;
[cio_iconv_win.h](../../src/io/cio_iconv_win.h), the system-code-page mapping
and `cio_iconv_open()`; [cimport.ado](../../build/cimport.ado), delimited
dispatch. [File-format notes](../IO_PARITY.md) already document the limitation.

**Proposed implementation.** Add a capability result that distinguishes a
recognized but unavailable converter from invalid syntax and malformed input.
Initially route only that case to native `import delimited`, before the
plugin mutates the dataset. Preserve import options and returned results,
strip only ctools execution controls, and retain the wrapper's rollback
contract. Document that these cases require Stata's native importer and its
runtime dependencies. Do not retry arbitrary 198 failures as imports.

For a fully native implementation, add exact converter tables/state machines
or a supported conversion dependency. Mapping Big5-HKSCS to plain Big5, or
ISO-2022-JP-2 to ISO-2022-JP, would silently misdecode valid text and is not a
fix. Respect the project's generated-table workflow for any generated data.

**Acceptance tests.** Extend
[import parity](../../tests/stata/commands/cimport/parity.do) with ASCII and
actual non-ASCII fixtures for every newly supported encoding, aliases,
state transitions, malformed sequences adjacent to delimiters, `rowrange`,
`colrange`, and `stringcols`. The audit verified acceptance differences with
ASCII; it did not validate non-ASCII converter correctness. Exercise the
failure/rollback path and keep working converters on their current route.

### 12 cfuzzyjoin match rejects valid custom Mata functions

**Observed behavior.** Define this score callback and use two string columns:

```stata
mata:
real scalar score_auditcustom(real scalar n, real scalar a, real scalar b) {
    return(n / sqrt(a*b))
}
end
matchit s1 s2, score(auditcustom) generate(ref)
cfuzzyjoin match s1 s2, score(auditcustom) generate(ct)
```

On `("alpha","alpha")` and `("beta","bet")`, matchit succeeds and
cfuzzyjoin returns 3499. matchit resolves function pointers named
`score_<name>()`; its source similarly supports `weight_<name>()` and
`simf_<name>()`. ctools accepts fixed built-in lists.

**Locations.** [cfuzzyjoin.ado](../../build/cfuzzyjoin.ado),
`_cfuzzyjoin_match`, weight and score checks near lines 229 and 251;
[cfuzzyjoin_match.c](../../src/cfuzzyjoin/cfuzzyjoin_match.c), built-in scoring.
The limitation is disclosed in [the command guide](../commands/cfuzzyjoin.md).

**Proposed implementation.** Before plugin loading or output creation,
recognize non-built-in function requests and delegate the complete match call
to matchit, stripping only `threads()` and ctools timing syntax. Preserve
similarity arguments, file options, `override`, output naming, and `keepmata`.
Let the reference resolve loaded or library-backed functions and report a
missing callback correctly. Do not attempt to execute Mata callbacks inside
OpenMP worker threads. If avoiding the matchit dependency is required later,
compute windows/grams in C and invoke callbacks serially through Mata.

**Acceptance tests.** Extend
[fuzzy parity](../../tests/stata/commands/cfuzzyjoin/parity.do) with custom
score, weight, and tokenizer functions, both column and using-file forms,
optional tokenizer arguments, callbacks returning missing, and errors raised
by callbacks. Verify no partially published output. Retain native routing for
all built-ins. Only the custom-score case was runtime-probed in this audit;
the other callback contracts are established by the reference source.

### 13 cfuzzyjoin match rejects long text supported by matchit

**Observed behavior.** With two observations containing 2,050-byte `strL`
strings, one equal pair and one disjoint pair, `matchit a b, generate(ref)`
succeeds with scores 1 and 0. `cfuzzyjoin match a b, generate(ct)` returns 198.

**Locations.** [cfuzzyjoin_impl.c](../../src/cfuzzyjoin/cfuzzyjoin_impl.c),
`CFJ_STR_MAXLEN`, `strl_has_long()`, `load_strl_cut()`, and `cfj_load()`;
[cfuzzyjoin.ado](../../build/cfuzzyjoin.ado), match dispatch.

**Proposed implementation.** Share the reference router from item 12 and
delegate match calls containing text the plugin cannot load. Inspect both
datasets for using-file calls before publication. Preserve full strings;
shortening to 2,045 bytes changes similarity. A later native route can read
text with length-checked dynamic buffers and extend the gram/token indexes
to accept those lengths. Audit embedded-NUL handling separately; this finding
does not establish support for binary strL values.

**Acceptance tests.** Exact scores for lengths 2,044, 2,045, 2,046, and 2,050;
equal prefixes with different tails; multibyte text crossing the byte limit;
column and using-file calls; and output string retention. Check that the
fallback is restricted to `match`: reclink and strgroup have different
long-string behavior and cannot share this policy by assumption.

### 14 creghdfe rejects valid LSMR and LSQR solver requests

**Observed behavior.** On the 200-observation regression fixture below,
both `reghdfe y x, absorb(g) technique(lsmr)` and `technique(lsqr)` succeed.
Both corresponding `creghdfe` calls return 198. ctools implements LSMR only
for its individual-effects path and refuses LSQR entirely.

**Locations.** [creghdfe.ado](../../build/creghdfe.ado), explicit rejection
near line 169 and `_creghdfe_solver_opts`;
[hdfe_indiv.c](../../src/hdfe/hdfe_indiv.c), `indiv_op` and `lsmr_column()`;
[hdfe_solver.c](../../src/hdfe/hdfe_solver.c), categorical absorption.

**Proposed implementation.**

1. An initial compatibility fix can forward these otherwise-valid reference
   calls to reghdfe before ctools creates estimates or output variables.
   Retain reference `e(cmd)`, prediction hooks, saved effects, and replay
   behavior; do not relabel results without a complete adapter. Do not
   silently discard ctools-only analytical options that cannot be mapped.
2. For native support, extract matrix-vector and transpose-product operators
   from the individual-effects solver into a shared absorbed-design interface.
   Supply categorical intercept and heterogeneous-slope blocks with weights.
3. Add generic LSMR and LSQR implementations using that interface. Implement
   the requested none/diagonal/block-diagonal preconditioning, stopping rules,
   tolerance, iteration limit, and nonconvergence reporting. Keep the requested
   solver distinct; replacing it with MAP does not honor the option.
4. Feed the resulting projection through the existing coefficient, covariance,
   residual, and saved-effect paths, with bounded workspace and cancellation.

**Acceptance tests.** Extend
[options_reghdfe.do](../../tests/stata/commands/creghdfe/options_reghdfe.do):
one and multiple effects, disconnected graphs, slopes, analytic/frequency/
probability weights, collinearity, singleton removal, all preconditioners,
iteration exhaustion, and saved effects. Compare `e(sample)`, fitted values,
coefficients, covariance, degrees of freedom, and postestimation. Compare
projections as well as coefficients where FE normalizations are nonunique.

### 15 cppmlhdfe omits the reference groupvar output

**Observed behavior.** On the positive-outcome version of the regression
fixture, `ppmlhdfe y x, absorb(g h) groupvar(mobref)` succeeds and creates
`mobref`; `cppmlhdfe ... groupvar(mobct)` returns 198. This is a missing output
feature, not a different PPML solver result.

**Locations.** [cppmlhdfe.ado](../../build/cppmlhdfe.ado), option parsing and
unknown-option rejection near line 121;
[creghdfe_regress.c](../../src/creghdfe/creghdfe_regress.c),
`build_groupvar()` near line 468;
[creghdfe.ado](../../build/creghdfe.ado), groupvar allocation and labels near
lines 1114 and 1495. The existing helper uses shared connected-component
roots and numbers groups by the first effect's raw values.

**Proposed implementation.** Extract the connectivity and numbering helper
into a shared HDFE module. Parse `groupvar(newvar)` in cppmlhdfe, validate its
name against other generated targets, and include it in cleanup tracking.
Establish the reference's exact sample stage for mobility groups, especially
when PPML separation or iterative singleton removal drops observations. Then
run the shared helper on that stage's factor levels and observation map,
publish the appropriate type and label, and leave excluded observations as
the reference does. Reproduce the reference cases in which no mobility output
is created, rather than fabricating a universal all-ones group.

**Acceptance tests.** Add comparisons to
[PPML parity](../../tests/stata/commands/cppmlhdfe/parity.do) and
[separation](../../tests/stata/commands/cppmlhdfe/separation.do): disconnected
components, reordered input, string effect keys, cluster nesting, a single
effect, `dof()` choices, separated observations, and singleton cascades.
Check that adding groupvar does not change `e(b)` or `e(V)`. Exercise output
collisions and rollback after the variable has been allocated.

### 16 civreghdfe rejects Stock–Watson covariance

**Observed behavior.** After `xtset g t` on the regression fixture,
`ivreghdfe y (x=z), sw` succeeds; `civreghdfe y (x=z), sw` returns 198.
The rejection is explicit, so this is not an unidentified numerical failure.

**Locations.** [civreghdfe.ado](../../build/civreghdfe.ado), `sw` rejection
near line 204;
[civreghdfe_omega.h](../../src/civreghdfe/civreghdfe_omega.h) and
[civreghdfe_omega.c](../../src/civreghdfe/civreghdfe_omega.c), shared
moment-covariance state and builder;
[civreghdfe_vce.c](../../src/civreghdfe/civreghdfe_vce.c), sandwich covariance.
The reference passes `sw` into ivreg2's `m_omega` machinery.

**Proposed implementation.** Initially forward supported `sw` invocations
to ivreghdfe before ctools-specific model setup, using the same estimation
fallback rules as item 14. For native support, recover the pinned ivreg2
Stock–Watson correction and add it to the shared moment-covariance builder,
including panel ordering and panel-length handling. Route every consumer of
that covariance consistently: VCE, GMM weighting, and applicable diagnostic
statistics. Adding an adjustment only to final `e(V)` would leave the model's
other inference inconsistent. Match the reference restrictions on clustering,
kernels, weights, and small panels before enabling combinations.

**Acceptance tests.** Extend
[IV option tests](../../tests/stata/commands/civreghdfe/options_ivreg2.do)
with balanced and unbalanced panels, shuffled input, multiple instruments,
missing observations, and accepted versus rejected option combinations.
Compare `e(b)`, `e(V)`, `e(S)`, applicable `e(W)`, diagnostic scalars, sample,
and reported covariance metadata. The initial audit establishes acceptance
for the stated unabsorbed 2SLS case; it does not establish every sw combination.

### 17 Cubic cinterpolate uses distinct anchors where cipolate can fail

**Observed behavior.** Both commands succeed on this input, but at `x == 2`
the reference result is missing and ctools gives approximately 8.6666667:

```stata
clear
input double x y
0 0
1 1
1 3
2 .
3 27
4 64
end
cipolate y x, generate(ref)
cinterpolate y x, cubic generate(ct)
```

Both average the two observed `y` values at `x == 1` to 2. The difference is
in subsequent anchor selection: cipolate's observation-based logic can select
the duplicate x twice and divide by zero, whereas ctools selects four
distinct x values. Describing the difference only as averaging duplicates is
therefore incomplete.

**Locations.** [cinterpolate_impl.c](../../src/cinterpolate/cinterpolate_impl.c),
`cubic_value()` and the distinct-anchor loop near line 200; installed
`cipolate.ado`, following/preceding anchor construction.

**Proposed implementation.** Keep the finite interpolation as the normal
behavior. If exact cipolate interchangeability is required, add a proposed
strict-reference path that delegates relevant duplicate-anchor inputs to
cipolate with the same `by`, `if`, `in`, and output name. Preserve the reference
precision, result count, and missing-value behavior within that mode. A native
emulation would need to reproduce its observation-based anchor selection and
float intermediates, not merely change the duplicate mean.

**Acceptance tests.** Extend
[interpolation parity](../../tests/stata/commands/cinterpolate/parity.do)
with the fixture, duplicates on either side of a gap, repeated targets,
extended missings, grouped data, and selected samples. Retain existing tests
of the distinct-anchor algorithm in ordinary mode. This item is optional
reference-quirk emulation, not a numerical repair.

## Shared regression fixture

Items 14–16 were reproduced with the following setup. Recreate it before
each independent comparison so earlier estimates and generated variables do
not affect a later command:

```stata
clear
set seed 12012026
set obs 200
generate g = ceil(_n/10)
generate h = mod(_n,5)
generate t = mod(_n-1,10)+1
generate double z = rnormal()
generate double x = z + rnormal()
generate double y = 1 + 2*x + g/20 + rnormal()

* For the Stock–Watson comparison:
xtset g t

* For the PPML comparison, replace the outcome:
* replace y = ceil(exp(1 + .2*x + .1*rnormal()))
```

Capture each command's `_rc` immediately, before `count`, `describe`, or
another command replaces it. Save reference data or estimates before calling
the candidate. A command returning zero is insufficient evidence of parity;
compare the relevant values, metadata, sample, and saved results.

## Differences not promoted to default fixes

- **Mixed-type merge keys with `force`.** Both `merge` and `cmerge` returned
  106 for numeric master keys and string using keys. The documented restriction
  is not a demonstrated compatibility defect. Do not interpret the general
  `force` option in [Stata's merge manual](https://www.stata.com/manuals/dmerge.pdf)
  as permission to coerce keys.
- **Quantile-regression resampling syntax.** Both installed `qreg` and `cqreg`
  returned 198 for the tested `vce(bootstrap, reps(12) seed(834))` and
  `vce(jackknife)` calls. Do not list their rejection as a ctools-only gap;
  bootstrap-prefix support is a separate interface.
- **All-missing winsor input.** Both winsor2 and cwinsor succeeded on the
  tested all-missing four-row variable. The suspected failure mismatch was
  not reproduced.
- **Range-statistic callbacks.** Current crangestat already implements
  custom Mata functions and `(cov)`, `(corr)`, `(reg)` dispatch. Adding that
  support again would duplicate existing work.
- **PPML prediction options.** Both wrappers explicitly reject `hat`,
  `cooksd`, and `likelihood`; ctools' rejection alone is not evidence of a gap.
- **Random draws and unstable tie ordering.** Matching a reference's exact
  random-number consumption or arbitrary tied order is a separate replay
  project. Keep deterministic ctools ordering unless exact replay is requested.
- **Other reference defects and precision improvements.** Do not default to
  gstats' weighted all-endpoints zeroing, repeated-donor psmatch2 behavior,
  overflowed egen intermediates, lost large reshape identifiers, or truncated
  strgroup prefixes. These may be emulatable, but reverting to them would need
  an explicit reference-behavior policy and targeted tests.
- **Full binsreg support.** The missing smoothing, bin-selection, and inference
  interface is substantial feature development. It should have its own design
  and statistical validation, not be presented as a small compatibility patch.

## Delivery and validation plan

1. **Capture failing comparisons first.** Add the smallest fixture for each
   selected item to its existing command/topic test file. For errors, compare
   return codes and resulting data. For successful commands, compare values,
   extended missing codes, storage, formats, labels, sort metadata, and saved
   results where applicable. Keep the current expected behavior of explicitly
   selected legacy modes in separate cases.
2. **Implement small independent changes.** Separate the percentile repair,
   accepted-option extensions, publication changes, and compatibility-policy
   work. Share pure helpers where semantics agree; keep reference-specific
   percentile and storage rules explicit. Shared ado helpers are maintained in
   `src/ado/`; do not hand-edit generated helper blocks in `build/*.ado`.
3. **Make fallback behavior complete.** Detect the unsupported capability
   before mutation; preserve caller version and meaningful reference options;
   keep error cleanup and postestimation consistent. Never silently drop an
   analytical option. If a community reference package is unavailable, return
   an informative error without altering the input. Document which cases lose
   C acceleration because they use the reference.
4. **Rebuild only when implementation work begins.** C changes need a matching
   plugin before runtime validation. On Windows use PowerShell and the
   OpenMP-enabled build command from `AGENTS.md`:

   ```powershell
   $env:MSYSTEM='MINGW64'
   & C:\msys64\usr\bin\bash.exe -lc "cd /g/GitHub/stata-ctools && make windows"
   ```

5. **Run focused checks.** Set `CTOOLS_STATA_EXECUTABLE` and run the changed
   command suites. The first numerical fix should run all of
   `tests/stata/commands/cwinsor`, including rounding, weighted percentiles,
   data transfer, and rollback. Add focused C tests only where an extracted
   numerical helper has meaningful boundary cases. HDFE changes require the
   affected OLS/IV/PPML suites and shared solver tests, not just option parsing.
6. **Update contracts and release notes.** Update the relevant help, command
   guide, compatibility overview, and upgrade notes when defaults or return
   behavior change. Run `python -m tests.repo.checks docs` and applicable
   release/inventory checks after those edits. Preserve the pinned reference
   versions unless intentionally adopting a newer reference.
7. **Measure only affected performance paths.** After numerical parity passes,
   check that ordinary supported calls still reach the plugin. If published
   speed benchmarks are later requested, use `bench.py refresh-profile` for
   only the affected entries under the repository instructions. This audit
   does not require republishing benchmark results.

