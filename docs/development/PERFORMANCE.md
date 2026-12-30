# Measuring and improving performance

[Developer guide](README.md) · [Style](STYLE.md)

- [How creplace works](#how-creplace-works)
- [Benchmark drivers](#benchmark-drivers)
- [Measuring changes](#measuring-changes)
- [Parallelization](#parallelization)
- [Memory access](#memory-access)
- [Allocation and timing checks](#allocation-and-timing-checks)

## Performance guidelines

### How creplace works

`creplace` accepts `replace` syntax and forwards unrecognized cases unchanged
to native `replace`, using the caller's version. One plugin call (`creplace scan`)
splits the statement in local `0`, lists its names and literals and reports the
protocol. The wrapper checks the names, lets Stata convert each literal into a
temporary scalar, and calls `creplace run <type>`, which is `cgenerate`'s engine
with a store in place (`cgenerate_replace()`), always in exact mode.

The C side refuses unsupported expressions before writing. It writes disjoint
segments, counts the real changes, and holds Break. An integer result that does
not fit stops the pass. C restores the values written so far from an undo log.
An unconditional constant or copy that fails on the first row needs no log.
For independent integer updates that do need a log, workers take segments
alternately from the start and end. A late overflow in sorted data can
then stop the pass before it writes most of the column. At 1M rows with
four workers, `promotion_late` in `benchmarks/creplace.do` took 36.4 ms
with this order and 40.3 ms starting from the first segment. Segment
numbers still index the undo log. Self-references retain their own ordering.
String results that may be too long are measured before the first write. A sort
key whose values changed loses its sort marker as after `replace`. Never retry
native `replace` after a write error.

After a clean refusal on a plain integer assignment over at least 50,000
rows, `creplace` handles an unconditional numeric constant directly.
For a data-dependent promotion, Stata loads `_creplace_probe.ado` on
demand. A copy reads the source column directly. For arithmetic and simple
conditions the probe evaluates up to 256 rows in a temporary double column,
leaving excluded rows missing. A hidden `e(sample)` disables the probe.

The probe checks the first value directly. If it fits or is missing, Stata
counts the observations for which the running sum of out-of-range or
fractional nonmissing values is still zero. That count gives the offset
of the first value that requires widening. The probe saves and restores
`r()` around the count. If all 256 rows fit, native `replace` takes over.
Only a first misfit that settles the final type qualifies. For example, a
fraction widens a byte to float, but if a large integer comes first the
column may reach long and then double. An integer step must cover every
result of the constant or source type. Stata widens the actual variable
on that one row. The ado restores the old value, reruns C on the wider
type, and counts the first misfit even if the float conversion rounded it
back to the original value. Ambiguous cases and `nopromote` use native
`replace`. At 100,000 observations the `promotion`, `promotion_int` and
`promotion_if` cases in `benchmarks/creplace.do` took 1.6–2.1 ms compared
with 2.9–3.1 ms in Stata/MP 4 on Apple silicon with 12 ctools workers.

Common assignments fuse evaluation and stores. For whole ranges the loop
computes row numbers directly and keeps change counts in local variables.
It handles two-column arithmetic, including `x * 2 + y`, reusing either
operand when it is also the target. With an `if`, one-source assignments
reuse any source and target values read by the condition.
Other expressions use a topologically ordered evaluator with one read per
unique source per tile. Each `creplace` tile holds 64 rows. To preserve
arithmetic order, missing propagation and checked stores, compilation must
disable fast-math and FMA contraction. Float expressions use double
intermediates and round only at the store. Ordinary values and canonical
missing codes have an inline conversion. Rare underflow, range and noncanonical
encodings use a checked store and readback, so
actual stored values determine change counts. Float and double loops are
specialized outside the row loop, and numeric store bookkeeping is inlined.
Unchecked stores remain prohibited: the shared transfer implementation records
real Stata corruption with concurrent unchecked stores.

For an ungrouped numeric copy from a fixed row, the source cannot
change. A consecutive `x = x[_n-1]` also has a single source, the row
before the range, with missing before row one. `cg_fixed_copy` reads
that value once. For `x = x[_n+1]`, `cg_pack` saves the selected leads
before any writes. For a double target and a recurrence such as
`x = x[_n-1] + y if _n > 1`, workers evaluate the independent operand
and one thread applies the arithmetic in row order. Both cases use the
usual checked stores and change counts. The `self_first`, `self_last`,
`self_lag`, `self_lead`, `self_add` and `self_diff` cases in
`benchmarks/creplace.do` exercise these paths.

C starts at 10,000 rows for integer and fixed-string targets, which `replace`
works through one row at a time. For floats and doubles, which it spreads over its
processors, C starts at 20,000 rows with `by`, subscripts or `sum()`, 50,000
with another function or condition and 100,000 with plain arithmetic.
The relevant size is the length of the `in` range. Without `by`, the ado
can rule out C from the dataset size alone below 10,000 rows, or from
the target type below 20,000. Before the first plugin load, Stata's
`syntax` resolves relative bounds and single observations to an inclusive
range. Fewer than 10,000 selected rows go straight to `replace` without
loading the library. Once loaded, the C scanner handles the bounds and
skips exporting the expression on short ranges. Early calls to `replace`
inherit the caller's version because they precede the ado's `version`
statement. Setting `CTOOLS_creplace_min` disables the size shortcuts for
validation.

On 20,000 selected rows with 12 workers, `in_lag` and `in_sum` in
`benchmarks/creplace.do` ran 1.5 and 1.2 times as fast as Stata/MP 4.
At 15,000 they were close to even. These cases use up to 30,000 rows
starting at observation two. Set the dataset size to the desired range
length plus one and use `global CTOOLS_creplace_min 1` to time C directly.
At 1M rows of 20 variables
`count = count + 1` takes 2.6 ms in C and 28 ms in `replace`, `y = ln(abs(y))` 2.7
and 8.5 ms.
Literal binding skips ordinary integers, function scans run only when needed,
and an already-loaded plugin verifies its protocol directly before dispatch;
missing or incompatible plugins still use the shared loader and diagnostics.

Run `pytest tests/stata/commands/creplace` for exact differential checks.
`startup` checks the native shortcut before registration and the first
load of the promotion helper.
`promotion_prefix` checks the 256-row limit, integer endpoints, gaps in
the selection and preservation of caller results.
`dispatch` covers short ranges, the 10,000-row boundary and overrides.
`parity` compares values, storage types, output, errors, sort metadata, RNG
state and saved results; `numerics` adds decimal rounding, all missing
codes, function nesting/arity, extreme finite values and direct C tile-boundary
checks; `float_rounding` checks float sources/targets, exact rounded change
counts, all missing codes, extreme encodings, underflow and no-op metadata.
Extreme float comparisons stay in memory because cf reports a mismatch for
some noncanonical encodings even when comparing native output with its own saved file.
`test_creplace_paths_native` (`tests/c/commands/creplace_paths.c`) tests the recognizer, boundary conditions,
parallel row coverage and injected store failures. Run
`do benchmarks/creplace.do` from the repository root for repeated
AB/BA timings at 1,000 through 10 million rows; it writes
`temp/creplace/timings.csv` and checks values and types outside timed regions.
The fourth argument sets ctools workers; compare both the default and Stata's
licensed core count. Optional fifth/sixth arguments select an ado build directory
and case list, allowing old/new implementations to use identical fixtures.
For short arithmetic calls, the seventh argument amortizes clock overhead
over a batch of updates with different addends. For example, run

```stata
do benchmarks/creplace.do temp/dispatch.csv 100000 15 4 build "in_one in_few in_middle in_tail in_short" 320
do benchmarks/creplace.do temp/reload.csv "1000 100000" 41 4 build in_reload
do benchmarks/creplace.do temp/promotion.csv 100000 35 4 build "promotion_reload promotion"
```

With a warm plugin on Stata/MP 4, median time per call for `in l` was
8.1 µs. Updating 20 rows at the start, middle or end took about 8.5 µs
and 1,000 rows took 23.7 µs. Native `replace` took 1.0, 1.4 and 16.3 µs,
respectively. These timings include the loop. The separate `in_reload`
case times one `in l` call after `discard`, including ado loading. It took
183 µs on 1,000 rows and 305 µs on 100,000 rows. The clock itself loads
the plugin library before timing starts.

`promotion_reload` runs a one-row update after `discard` and then times
the first copy that widens a byte column. The one-row update loads the
wrapper outside the timed interval. The `promotion` case measures the
same copy with the helper already loaded. On 100,000 rows with four
workers, paired first and second copies took 1.80 and 1.76 ms on
Stata/MP 4. The median difference within pairs was 59 µs. Loading the
helper on demand keeps this cost off short updates.

`benchmarks/creplace_numeric.do` measures the four-thread float/double
crossover on compact and padded layouts, from 1k to 10M rows. The default is six
alternating measured trials plus a warm-up, with identical physical target
columns, resets and comparisons outside timing, and exact value/type assertions.

### Expressions in C (cgenerate and creplace)

`src/ctools_expr.c` parses a Stata expression into nodes in topological
order and evaluates them for tiles of 256 observations, one node at a time.
Both commands use the full grammar (`CE_GRAMMAR_GENERATE`), with `^`, subscripts,
`sum()` and strings; `CE_GRAMMAR_REPLACE` is a subset without them.
The parser reads nothing but bound scalars and variable types, and refuses
anything outside its grammar, so both commands decide before their first
write. The inline functions in `ctools_expr.h` are Stata's definitions,
established by comparing every function with Stata over wide random ranges:
`abs()`, `sign()` and `min()`/`max()` keep the sign of an exact zero (and
`min`/`max` the first of equal arguments), `int(-0.3)` is +0, `round(x, y)`
is `y*floor(x/y + .5)` (missing `y` first, then missing `x` unchanged),
`mod(x, y)` is `x - y*floor(x/y)` plus `y` once if negative, `exp()` is 0
below -709 and missing above 709, `log10(x)` is `ln(x)/ln(10)`, and `x^y`
multiplies term by term for integer exponents up to 64 in magnitude (by
`1/x` for negative ones) and is `exp(y*ln|x|)` otherwise. `sum()` adds its
terms in observation order. Arithmetic keeps finite results beyond missing,
as Stata does; powers turn them into missing. `sin()`/`cos()` are the
library's for |x| <= 1e18, `sinh()`/`cosh()` are missing below -709 and
for results at or beyond missing, `ln1p(x)` is `log1p(x)`, `ln1m(x)` is
`log1p(-x)`, `invcloglog(x)` is `1 - exp(-exp(x))` with Stata's `exp()`;
these matched the C library on 400,000 random arguments. Functions whose
results differed from the C library in the last bit (`normal()`, `tan()`,
`asin()`, `acos()`, `tanh()`, the inverse hyperbolic functions, `lngamma()`,
`cloglog()`) are not in the grammar. Library calls go through
`src/ctools_stata_math.h`: Stata's macOS binary imports `exp`, `log`,
`expm1`, `log1p`, `sin`, `cos`, `atan`, `atan2`, `sinh` and `cosh` from the
system library, so on Linux the plugin accepts a function only when Stata's
executable imports it from libm (its undefined dynamic symbols), and on
Windows calls the address in Stata's import table for the Microsoft C
runtime. `tests/c/commands/cgenerate_kernels.c`
pins these values without Stata; `tests/stata/commands/cgenerate/numerics.do`
compares each function with `generate` bit for bit, including the sign of
zero. This is exact mode (`cgenerate ..., exact`, or `ctools, exact(on)`,
which sets the global `CTOOLS_EXACT`).

In the default fast mode, `exp()`, `ln()`, `log10()`, `logit()`, `invlogit()`,
`sin()`, `cos()`, `atan()`, `atan2()`, `sinh()`, `cosh()`, `ln1p()`, `ln1m()` and
`expm1()` run through `src/ctools_fastmath.c` instead, on whole tiles. The C
library branches on the argument's sign and range. On mixed-sign data those
branches mispredict: Apple's `exp` costs 4.8 ns on N(0,1) arguments but 1.5 ns on
U(0,1), and `atan` costs 10 ns. The kernels have no data-dependent branches and
work on 2 doubles (NEON, SSE2) or 4 (AVX2, chosen at run time on x86). They do
not use fused multiply-add, because the x86 builds target baseline x86-64.
Every platform and lane width therefore gives the same bits:
`tests/c/commands/cgenerate_kernels.c` pins a hash of their outputs, and
arm64, x86 SSE2 and x86 AVX2 builds reproduce it.

The kernels are written once in `ctools_fastmath_kernels.inc` with GCC/clang
vector extensions. GCC, which builds the Linux and Windows plugins,
auto-vectorized none of them as plain scalar code.

The algorithms:

- `exp` uses a 128-entry table of 2^(i/128) with tails and a degree-5
  polynomial (ARM's optimized-routines design; the table comes from
  `tools/generation/generate_fastmath_tables.py`).
- `ln` is fdlibm's formula with its branches turned into selects. A
  table-driven `ln` matched the C library more often, but cost more than the
  library because it computes two paths.
- `sin` and `cos` use a TwoSum Cody-Waite reduction by pi to about 100 bits
  and one degree-21 series. fdlibm's two kernels with a quadrant select cost
  half again as much.
- `atan` and `atan2` follow fdlibm, with selects for its intervals.
- `expm1` uses a degree-14 series after reduction by ln 2.
- `sinh` and `cosh` use their series below 1 and the table `exp` above.

Each kernel except `logit()` is within 2 ulp of the correctly rounded value
(mpmath references). `logit()` takes the log of the rounded quotient `p/(1-p)`,
as Stata does. All are within 3.2e-16 relative of exact mode over 170M arguments. Missing values,
domains, signed zeros and the C library's results outside the fast ranges are
those of the matching `ce_*` function. The fast ranges exclude subnormal `exp`
results, |x| > 1.5e6 for `sin` and `cos`, |x| > 708 for `expm1`, `sinh` and
`cosh`, and `atan2(0, 0)`. The C library also keeps three cases in both modes:

- powers other than integers up to 64 in magnitude, `exp(y*ln(x))` in Stata, where a last-bit difference in
  `ln` grows by `|y ln x|` (1e-13 for `x^30.5`);
- `invcloglog()`, where `1 - exp(-exp(x))` cancels (about 2e-12 at x = -10);
- random-number functions, their arguments, and the `if` condition of a
  statement that draws. Any difference there would change which draws are
  made.

`tests/stata/commands/cgenerate/fastmath.do` compares fast mode with `generate`
within 1e-15 relative, and the other suites run under `exact`. With
`benchmarks/cgenerate.do` (1M observations, route `c`, 12 threads), fast mode
saved 8% for `exp()`, 18% for `atan()`, 32% for `atan2()` and 20% for the
five-function case `math5`. On 3-variable data, where reads and stores cost
less, it saved 23%, 37%, 31% and 32%.

Random-number functions (`src/ctools_stata_rng.c`) continue Stata's default
generator, mt64: the reference MT19937-64 with the `genrand64_real3`
conversion, read from and written back to `c(rngstate)` (312 words, the next
word's index and a check, documented in `ctools_stata_rng.h`). `rnormal()` is
Stata's rectangle-wedge-tail method with a 64-slot alias table; its tables,
`runiformint()`'s rejection rule and each function's argument rules were
measured from Stata's results with the state set to chosen uniforms. Stata
evaluates a function's arguments last to first and operators left to right,
so the parser numbers draws in that order (`ce_reverse_draws`); the draws in
the `if` condition come before the expression's, at every observation of `in`.
One thread advances mt64. For a single call with constant arguments over
a contiguous range, `ctools_srng_fill` converts complete or partial blocks
of mt64 words for `runiform()`. For `runiformint()`, each rejection leaves
the output cursor in place. Both stop at the last word consumed by Stata.
`ctools_srng_fill_parallel` transforms uniforms in parallel for
`runiform(a,b)`, `rexponential()` and `rlogistic()`. It checks the parameters
before drawing because some calls consume no words.

For a single draw with an `if` or varying arguments, workers evaluate
the condition and arguments in exact mode. Each segment packs the
selected arguments in row order, reusing the draw buffer for the first
varying argument. The calling thread consumes the segments in order.
Workers then move the draws back to their original rows, starting at
the end of each segment so they cannot overwrite unread draws. Multiple
calls still interleave within each observation. Use `runiform_sparse`,
`rnormal_if` and `runiform_var` in `benchmarks/cgenerate.do` to time
the selection and argument cases.
Word generation takes about 0.6 ns per word on Apple silicon, so
`rnormal()` (three words and a table) costs about 6 ns serially and
`runiform()` about 1 ns. The `random.do`, `selected_draws.do` and `parallel_draws.do` tests in
`tests/stata/commands/cgenerate/` compare values and the final state with
`generate`.

A legacy `version 8: set seed` can change the normal rejection rule while
leaving the reported mt64 state unchanged. The first draw at seed 986843
distinguishes the two rules. For initialized mt64 streams, the ado tests
that draw inside `nobreak` and restores the saved state before dispatch.
It uses the plugin only if the draw matches. The check in
`tests/stata/commands/cgenerate/versioned_normal.do` covers both rules.

`cgenerate` creates the new variable without filling it (`st_addvar` with
nofill costs microseconds) and writes every observation, missing outside the
selection. Constants, copies and simple arithmetic such as `x * 2 + 1`
use the same loop as `creplace`. It writes missing values outside an `in`
range without reading either operand. With a hidden `e(sample)`, plain
arithmetic goes to `generate` to avoid a second pass after column creation.
For new variables the loop counts missing values before storage and writes
every result without reading the destination.
For a whole numeric column without grouping or running sums,
`cg_numeric_fill` writes the result of each tile directly. A standalone
random call can write from its draw buffer. For a constant assignment to
an existing float, `creplace` rounds an ordinary value once before comparing
it with the stored values. Exceptional encodings retain host conversion.
`verbose` uses the tile evaluator to time reading, evaluation and storage
separately.

For `a*b+c`, if the magnitudes of all three operands are below 2^511,
both intermediate results have magnitude below the system missing value
2^1023. The loop checks constants once and variables once per row. Larger
values and missing codes use the full checks at each operation.
Both paths preserve operand order and round the product before adding.
At 500,000 rows on Apple silicon with 12 workers, the `arithmetic` case
in `benchmarks/cgenerate.do` took 0.85 ms for `cgenerate` and 1.95 ms for
`generate`. In `benchmarks/creplace.do` it took 0.75 ms for `creplace`
and 2.13 ms for `replace` with four Stata processors.

An `if` condition is evaluated for the whole tile and its rows are
selected without a branch, as many conditions are unpredictable; a numeric
variable it shares with the expression is read once (`cg_share_reads`).
Together these save about 0.5 ms per million observations (Apple M4 Pro, 12
threads). Workers take segments of 32 tiles dynamically. For numeric
generation with fewer than two segments per worker, eight tiles per
segment spread the remaining work more evenly. For expressions such
as `x - x[_n-1]`, the evaluator reuses the tile's read of `x` when it holds
the requested row. It checks group bounds and the actual row number to
handle gaps left by `if`.

Both commands compare adjacent keys to locate by-groups after Stata checks
the sort. With one numeric key, four equal comparisons trigger an exponential
search followed by bisection. Equal endpoints guarantee that every row
between them belongs to the group. With grouped `sum()`, segments start at group boundaries. The
accumulator resets whenever the group of the next selected row changes.
Without groups, workers pack selected terms in order at the start of each
segment. A serial pass adds just those terms in observation order. Each
worker then reads its segment's sums directly. Only an `if` needs a selection
bitmap. Use cases `sum` and `sum_if` in `benchmarks/cgenerate.do` and
`benchmarks/creplace.do` to measure both paths.

String results are evaluated into per-segment buffers first, so the
variable is created with its final `str#` width, then written.
Each kept value ends in its terminator, so the store hands Stata the kept
bytes. Numeric results of
strings fill in one pass: a numeric storage type, or a parse-only plugin
call (`probe`), tells the ado file. String reads find their length a word
at a time and short copies are inlined: library `strlen` and `memcpy` calls
took a third of a string concatenation's time. The ado file checks the
statement and scans the expression once in Mata (names, literals,
functions), not with regular expressions; a Mata call costs about 6
microseconds, `regexm` 2.5, an ado line about 0.5.

Every SPI read and store costs a few nanoseconds more than `generate`'s own
access (a lone read of one variable per observation took 8-10 ns single
threaded at 1M observations of 20 variables, a store 5 ns), and each call
costs about 0.13 milliseconds in the ado file and plugin. Small datasets
therefore run `generate` without parsing. The crossover depends on the
statement. With `benchmarks/cgenerate.do` (route `c`, StataNow/MP 4
processors, 12 ctools threads), plain arithmetic broke even near 100,000
observations (1.04× at 100,000, 1.39× at 150,000). The `in` case reached
0.88× at 100,000 and 1.13× at 150,000, so it starts at 120,000.
The initial scan also splits simple positive `in` bounds, including
`f` and `l`, on plain assignments without options. C always fills the
whole new variable. When at most 20,000 rows need arithmetic, setup costs
are a larger share of the time. The `in_short` and `in_mid` cases at
120,000 rows reached 0.86× and at 150,000 rows about 1×, so the short
range cutoff is 135,000 observations in the dataset.
Grouped row numbers, lags and sums reached 0.96–1.06× at 100,000 and
1.29–1.53× at 150,000. The crossover for an `if` condition, a subscript
or `sum()` is near 35,000 (0.69× at 20,000, 1.43× at 50,000). Functions
break even near 50,000 (0.87× at 40,000, 1.16–1.35× at 50,000 in
either math mode). String expressions ran 2–3× as fast at 20,000–30,000
and 5–10× as fast at 1M. Between 20,000 observations and the minimum for
the statement, `_cgenerate_strvar` scans the right-hand side for string
variables. A worker takes at
least 8,192 rows (`CG_MIN_ROWS`). Random draws (`benchmarks/cgenerate.do`
cases `runiform`, `rnormal`; StataNow/MP, 12 ctools threads): `runiform()`
broke even near 30,000 observations (1.02-1.08 times `generate`'s speed),
`rnormal()` and `runiformint()` near 15,000-20,000 (1.24 at 20,000), reaching
5 and 3.5 times at 1M.

### Benchmark drivers

`python3 benchmarks/bench.py <action> --help` lists the arguments of an action.
Timings that are published are described in the
[benchmark instructions](../performance/README.md); these drivers publish nothing.

| Action or file in `benchmarks/` | Times |
|---|---|
| `bench.py commands`, `readme` | `cinterpolate`, `csplit` and `crangejoin` against the original commands |
| `bench.py all-commands` | 28 cases of the older commands, two builds |
| `bench.py io`, `compare_io.py`, `io_import_steps.py`, `io_investigation.py` | Text and Excel import and export, by build |
| `bench.py encode`, `group`; `string_conversion_overhead.do` | `cencode`, `cdecode`, `cdestring` and the grouping helper |
| `bench.py sort`; `sorting.do` (`csort_hold_breakeven`, `csort_integer_range`, `csort_esample`) | `csort`, the size from which it holds observations in the plugin, the key range up to which it counts, and the cost of `e(sample)` |
| `bench.py matching` | `cpsmatch` |
| `bench.py transport`, `transport-campaign`, `bigdata` | Reads and writes through Stata's plugin interface; see [data transfer](DATA_TRANSFER_TILES.md) |
| `sampling.do`, `csample_compaction_lifetime.do` | `csample` and `cbsample` |
| `creplace.do`, `creplace_numeric.do`, `cgenerate.do`, `csummarize.do` | The command in the name |
| `cegen_improvements.py`, `cegen_investigation.py` | `cegen`, two builds or one |
| `hdfe_ado_overhead.do` | Ado code of the fixed-effects estimators |
| `numeric_paths.py`, `release_numerics.py`, `core_release_paths.do`, `core_release_ado_paths.do` | Numerical paths of several commands, two builds |
| `speed.do`, `diagnostics.do` | Every command on synthetic data; single probes |

Run a workload in `speed.do`, `sorting.do`, `io.do`, `groups.do`, `commands.do` or
`diagnostics.do` by its name, the text compared with `__workload` in the file:
`python3 benchmarks/bench.py do cappend_thresholds --output temp/cappend`.

### Measuring changes

Measure changes with the same data and options in both builds. The
three-command benchmark compares `cinterpolate`, `csplit` and `crangejoin` with
Stata or SSC commands at 1M, 5M and 20M rows (`--sizes` selects others). It
needs a built copy of the source tree and a folder with the original
`ipolate.ado`, `split.ado` and `rangejoin.ado`:

```sh
python3 benchmarks/bench.py readme --snapshot <source tree> --reference <folder> \
    --output temp/readme_commands
# run the Stata commands it prints, then
python3 benchmarks/bench.py summarize-readme temp/readme_commands \
    --csv temp/readme_commands/timings.csv
```

The runs alternate execution order, use a clock that cannot jump backward, and
check every output cell outside the timed code.

`python3 benchmarks/bench.py all-commands` times 28 cases of the older commands
on 40 mixed-type columns. Run the two builds in B-C-C-B order, each in a
separate Stata process, then summarize:

```sh
python3 benchmarks/bench.py all-commands --build <build B> --label b1 --output temp/all_commands
# the same with --build <build C> --label c1 and c2, then <build B> --label b2
python3 benchmarks/bench.py all-commands --output temp/all_commands --summarize
```

The script copies the plugin and ado files for each run and checks that every
planned timing and output comparison is present.

For `cinterpolate` and `csplit`, pass the original observation selection to the
plugin. Use `skipif` only when there is no `if` condition to evaluate. Write
every value of a new output, including missing interpolation results and absent
split fields. Outputs restricted to a subset of observations must still be
initialized elsewhere.

`cdestring` parses ordinary fixed-point strings of up to 15 digits directly
from the input cell. Both the integer and its decimal divisor are exactly
representable in double precision. Other formats go through the full parser.
The workers collect missing counts and storage ranges as they convert each
slice. With `percent`, they collect these during the scaling pass because
one percent sign affects every selected value in its column.

`cdestring` converts in two plugin calls so that Stata never rewrites the new
variable. `parse` reads the strings, keeps the numbers and reports, for each
variable, the storage type `compress` would choose, the number of missing
values and the `ignore()` characters it contained. The ado then creates each
destination with its final type and `store` fills it. This replaces a
`compress` (a `recast` of a 10-million-row variable takes about 0.55 seconds,
several times the conversion), a `count if missing()` and one `count if
strpos()` per `ignore()` character. The numbers stay in the plugin between the
calls: the wrapper holds Break, calls `cdestring discard` if it cannot create a
variable, and any other plugin call frees them. `order` rewrites every row, so
the wrapper skips it when the new variables are already in place.

`cencode` shares an insert-only dictionary across workers. A worker publishes
a pointer to immutable text in its own arena and records the dictionary slot
for each row. Sorting the distinct strings in byte order makes final codes
independent of insertion order. The arenas live until the codes and label
text have been written. Stata's 65,536-label limit bounds the dictionary
at 131,072 slots. On little-endian machines, text up to seven bytes plus
its terminator fits in one 64-bit word. The encoder clears the bytes
after the terminator and hashes and compares the word directly. Longer
values use the general string hash in the same dictionary.

For existing labels, `cencode` and `cdecode` use `_ctools_labelmap` to format
each common byte length once and pack the entries into a preallocated string.
`cdecode` uses the smaller of a direct array of text pointers and a hash table
of integer codes and pointers. Extended missing codes have their own slots.
For a direct array and an unfiltered range, each worker looks up the
integer code and writes the string in one pass. Workers take 4,096 rows
at a time, the same chunk size used for data transfer. Both ado files
check the loaded plugin's protocol before searching the ado-path.

Both commands allow one worker per 8,192 rows up to the configured limit,
the same minimum work per worker as for string expressions. At 100,000 rows
and 20 labels, `benchmarks/string_conversion_overhead.do` (one variable,
`generate`, full sample) on Apple silicon took 3.10 ms for `cencode` and
2.01 ms for `cdecode` with one worker and 1.54 and 1.04 ms with 12.
Under heavy CPU contention the same comparison favored one worker
(4.42 and 3.32 ms against 6.00 and 5.57 ms).

`csort` and `cbsample` keep no `preserve` copy of the data. Above
`c(max_preservemem)` Stata writes that copy to disk, which took 0.5 seconds per
call on 1.4 GB of data, as long as the sort itself. They hold Break with
`nobreak` until the data, sort marker and `e(sample)` agree.

`csample` and `cbsample` remove observations with `st_keepobsif()` on a flag
or count column that the plugin writes for every observation, so the wrapper
creates the column without filling it. On 1M observations of 20 variables,
`st_keepobsif()` took 16–20 ms at every fraction kept, against 28–38 ms for
`drop if` or `keep if`. Without `weight()`, `cbsample` then adds each drawn
observation's extra copies with `set obs` and a parallel plugin pass instead
of `expand`. The commands took 0.84–0.88 of the time they took with `expand`,
at 1M and 5M observations. The pass writes only the new observations, so the
wrapper undoes a failed pass by dropping them and runs `expand`. Data with a
strL variable or `e(sample)` use `expand` from the start. `expand 2 in l`
clears the sort marker first, as `expand` does when it adds observations.
With `weight()`, the plugin stores the counts in the user's variable when all
of them fit its storage type exactly and the variable is neither a sort key
nor a frame alias. Otherwise the wrapper copies them with `replace`.
`benchmarks/sampling.do` reproduces these timings.

`cegen`, `cdistinct` and `cwinsor` opt into `CTOOLS_LOAD_SMALL_TILES`.
The loader can distribute even a single column once the sample supplies
eight chunks of 4,096 rows. The grouping and counting kernels in `cegen`
and `cdistinct` allow one worker per 8,192 rows. At 100,000 rows on Apple
silicon with 12 threads, the combined load and command optimizations cut
median times from 2.67 to 1.17 ms for `egen_tag`, 7.85 to 2.41 ms for
`distinct` and 2.50 to 1.02 ms for `winsor`. Use the ctools commands and
20-column fixture in `benchmarks/profiles.do` to reproduce these workloads.

`cegen` stores an ungrouped scalar statistic once and rounds it once when
writing the selected observations. It checks the range of a numeric result
only for automatic storage or integer promotion. With unsorted numeric
groups, `sd()`, `std()`, `mdev()`, `skew()` and `kurt()` use stable runs
when there are at least four workers, at least one group per worker and
at most one counter per four rows across the team. Each worker processes
whole groups, preserving observation order within each sum. For numeric
`rank()` and `mode()`, the per-group sort keeps equal values in observation
order and skips constant bytes of the sort keys. A whole-sample rank can
split the sorted column at tie boundaries.

Grouped `iqr()` gathers the nonmissing values in one pass. With at least
24 values it partitions them between two existing work buffers. A split
between the quartiles lets each search use just its own side. When the
nonmissing count is divisible by four, each search keeps both ranks of
its average together. Small or uneven partitions use bounded quickselect.

`anycount()` processes 512 rows at a time for up to eight distinct values.
Each column contributes the multiplicity of each match in `values()`.
Longer lists use binary search. When the number of input columns times
the expanded list length is at most 100, every count fits in a Stata
byte and the wrapper skips the range check.

On the 20-column fixture in `benchmarks/profiles.do` with one million
observations and 12 threads on Apple silicon, `iqr(yi), by(firm)` took
5.59 ms compared with 6.29 ms for two full-group selections.
`anycount(month group category), values(1 2 3 4)` took 4.24 ms compared
with 4.95 ms for row-by-row matching and a result range check.

`rowmean()` and `rowsd()` work down columns within 256-row blocks.
`rowmedian()` and `rowpctile()` use fixed compare-exchanges for up to eight
inputs. On wider rows they select the requested value and, when needed,
its neighbor. `cut()` and `xtile()` share the parallel selection of exact
order statistics from 65,536 nonmissing values. A histogram with 4,096 bins
locates up to 32 requested ranks. For longer lists 16,384 bins reduce the
number of values copied for selection. The histogram never determines the
value of a quantile.

On Apple silicon with 12 threads and 100,000 rows of 128 normal variables
with 5% missing values, selecting the row median took 24.6 ms compared
with 61.9 ms for sorting each row. The column blocks took 10.6 ms for
`rowsd()` compared with 17.2 ms for processing one row at a time.
`benchmarks/cegen_improvements.py` includes these widths in `rows_100k`.
The `survey` and `scaling` suites in `benchmarks/cegen_investigation.py`
cover numeric and string groups, ranks, modes and quantiles. The latter
also varies group sizes for `iqr()` and list lengths for `anycount()`.

`cwinsor` reads the original variables in double precision and can write
separate floating-point outputs without repeated Stata `recast` copies.
For large unweighted samples it uses 1,024 evenly spaced observations to
choose which tails to retain. It checks the exact percentile ranks against
the retained counts and falls back to full selection if either tail is too
short. With `by()`, it gathers values and weights in group order and writes
the results back in observation order.

Ungrouped `cwinsor` keeps its loaded columns while Stata expands each pair
of cutoffs through numeric locals to match `winsor2` rounding. For in-place
changes with undo enabled, those columns serve as the undo copy and the
plugin writes only observations outside the cutoffs. The runtime clears
pending work after interruption, failure, commit or a different command.
A successful apply keeps the undo copy.

### Parallelization

1. **Check data size before parallelizing**:
   ```c
   if (nobs < MIN_OBS_PER_THREAD) {
       // Use sequential path
   }
   ```

2. **Choose OpenMP or the persistent pool**: see [Choosing OpenMP or the Thread Pool](RUNTIME.md#choosing-openmp-or-the-thread-pool).

### Memory access

1. **Process data in cache-friendly order** (sequential access):
   ```c
   // Good: sequential access
   for (size_t i = 0; i < n; i++) {
       sum += data[i];
   }

   // Bad: strided access
   for (size_t i = 0; i < n; i++) {
       sum += data[i * stride];
   }
   ```

2. **Prefetch for indirect access**:
   ```c
   for (size_t i = 0; i < n; i++) {
       if (i + 16 < n) CTOOLS_PREFETCH(&data[order[i + 16]]);
       output[i] = data[order[i]];
   }
   ```

### Allocation and timing checks

Allocate and free as described in [Memory management](RUNTIME.md#memory-management):
matching allocation and free functions (a mismatch crashes on Windows), and
`ctools_safe_malloc2/3` for sizes from user data. Free in reverse order of allocation, and support the
`verbose` option for timing output.
