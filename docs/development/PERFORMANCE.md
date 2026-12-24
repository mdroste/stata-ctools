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

The C side refuses before any write what it cannot do. It writes disjoint
segments, counts the real changes, and holds Break. An integer result that does
not fit stops it: the values written so far are put back from an undo log, and
`replace` runs the statement and widens the variable. String results that may be
too long are measured before the first write. A sort
key whose values changed loses its sort marker as after `replace`. Never retry
native `replace` after a write error.
Common assignments fuse evaluation and stores. Other expressions use a
topologically ordered, 256-row tiled evaluator with one read per unique source
per expression, rather than recursive interpretation per row. Each worker has
256 KiB of fixed scratch, independent of dataset size. Conditions select rows
before evaluating the replacement. Arithmetic order, missing propagation and
checked stores are preserved; compilation must disable fast-math and FMA
contraction. Float expressions use double intermediates and round only at the
store. Ordinary values and canonical missing codes have an inline conversion;
rare underflow/range/noncanonical encodings use a checked store/readback, so
actual stored values determine change counts. Float and double loops are
specialized outside the row loop, and numeric store bookkeeping is inlined.
Unchecked stores remain prohibited: the shared transfer implementation records
real Stata corruption with concurrent unchecked stores.

C starts at 10,000 rows for integer and fixed-string targets, which `replace`
works through one row at a time. For floats and doubles, which it spreads over its
processors, C starts at 50,000 rows with a function or condition, 150,000 with
plain arithmetic and 20,000 with `by`. At 1M rows of 20 variables
`count = count + 1` takes 2.6 ms in C and 28 ms in `replace`, `y = ln(abs(y))` 2.7
and 8.5 ms.
Literal binding skips ordinary integers, function scans run only when needed,
and an already-loaded plugin verifies its protocol directly before dispatch;
missing or incompatible plugins still use the shared loader and diagnostics.

Run `pytest tests/stata/commands/creplace` for exact
differential checks. The tests are in `tests/stata/commands/creplace/`:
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
A serial pass draws before the parallel passes, a tile at a time when one call
has constant arguments (`ctools_srng_fill`); word generation, about 0.6 ns per
word on Apple silicon, bounds it, so `rnormal()` (three words and a table) costs
about 6 ns serially, `runiform()` about 1 ns. `tests/stata/commands/cgenerate/random.do`
compares values and the final state with `generate`.

`cgenerate` creates the new variable without filling it (`st_addvar` with
nofill costs microseconds) and writes every observation, missing outside the
selection. An `if` condition is evaluated for the whole tile and its rows are
selected without a branch, as many conditions are unpredictable; a numeric
variable it shares with the expression is read once (`cg_share_reads`).
Together these save about 0.5 ms per million observations (Apple M4 Pro, 12
threads). Workers take segments of 32 tiles dynamically. By-groups come from
comparing each row's keys with the row above (Stata has checked the sort);
with `sum()` the segments start at group boundaries so that one worker adds
each group in order; without by-groups a parallel pass reads the terms, a
serial pass adds them and the main pass reads the sums. String results are
evaluated into per-segment buffers first, so the variable is created with
its final `str#` width, then written; each kept value ends in its
terminator, so the store hands Stata the kept bytes. Numeric results of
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
statement (`benchmarks/cgenerate.do` with route `c`, StataNow/MP 4
processors, 12 ctools threads): plain arithmetic broke even near 120,000
observations (0.96 times `generate`'s speed at 100,000, 1.22 at 150,000),
by-groups near 300,000 (0.8 at 100,000, 0.93-1.27 at 200,000); an `if`
condition, a subscript or `sum()` near 35,000 (0.69 at 20,000, 1.43 at
50,000), functions near 50,000 (0.87 at 40,000, 1.16-1.35 at 50,000, in
either math mode), and anything with
strings was 2-3 times faster at 20,000-30,000 and 5-10 times at 1M (string
variables are found by a short Mata scan, `_cgenerate_strvar`, for
statements between 20,000 observations and their minimum). A worker takes at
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

`cwinsor` can read the original variables and write separate floating-point
outputs. This keeps double precision during computation and avoids repeated
Stata `recast` copies. Changes to this path must keep trimming, integer outputs
and undo of in-place changes working. Ungrouped `cwinsor` keeps its loaded columns between computing
and applying cutoffs. Stata expands each variable's two cutoffs through numeric
locals to match `winsor2` rounding; the plugin then applies them and writes the
results once. The runtime clears pending work after interruption, failure,
commit or a different command. A successful apply keeps the undo copy.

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
