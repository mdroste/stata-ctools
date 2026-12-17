# Measuring and improving performance

[Developer guide](README.md) · [Style](STYLE.md)

- [Performance Guidelines](#performance-guidelines)

## Performance Guidelines

### Exploratory replace

`creplace` accepts `replace` syntax and forwards unrecognized cases unchanged
to native `replace`, using the caller's version. Its closed C grammar accelerates
row-local numeric arithmetic/comparisons, eleven common numeric functions and
fixed-string literal assignments. Subscripts, other functions, user scalar
references, by groups, promotions, strL and other string expressions retain
native evaluation. Decimal/exponent literals are parsed once by Stata into
temporary scalars and bound to C constants on the calling thread, avoiding a
second implementation of Stata's number parser. Only numeric literal tokens
are evaluated during binding; arbitrary user expressions are never evaluated.
See `help creplace` for the precise accelerated subset and size thresholds.

The implementation streams disjoint observations, uses checked numeric stores,
counts actual changes in the write loop, and holds Break during the write.
It creates no sample column, dataset copy or observation map. Only referenced
columns enter the plugin. A recognized expression must neither promote the
target nor change another observation's input; unsupported syntax is rejected
before any write. Never retry native replace after a streaming write error.
Sorted targets stay native so sort metadata is invalidated as Stata expects.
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

The four-thread crossover is 500k rows for floats, integers and fixed strings,
and 1M for doubles. Smaller datasets take a short native path before parsing.
Literal binding skips ordinary integers, function scans run only when needed,
and an already-loaded plugin verifies its protocol directly before dispatch;
missing or incompatible plugins still use the shared loader and diagnostics.

Run `pytest tests/stata/commands/creplace` for exact
differential checks. The three tests are in `tests/stata/commands/creplace/`:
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
This is an exploration, not a claim that every replace
statement is faster. Rebuild the plugin from the current sources before use.
`benchmarks/creplace_numeric.do` measures the four-thread float/double
crossover on compact and padded layouts, from 1k to 10M rows. The default is six
alternating measured trials plus a warm-up, with identical physical target
columns, resets and comparisons outside timing, and exact value/type assertions.

### Expressions in C (cgenerate and creplace)

`src/ctools_expr.c` parses a Stata expression into nodes in topological
order and evaluates them for tiles of 256 observations, one node at a time.
`creplace` uses its original grammar (`CE_GRAMMAR_REPLACE`); `cgenerate` adds
`^`, subscripts, `sum()`, more functions and strings (`CE_GRAMMAR_GENERATE`).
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
as Stata does; powers turn them into missing. Functions whose results
differed from the C library in the last bit (`normal()`, trigonometric
functions) are not in the grammar. `tests/c/commands/cgenerate_kernels.c`
pins these values without Stata; `tests/stata/commands/cgenerate/numerics.do`
compares each function with `generate` bit for bit, including the sign of
zero.

`cgenerate` creates the new variable without filling it (`st_addvar` with
nofill costs microseconds) and writes every observation, missing outside the
selection. Workers take segments of 32 tiles dynamically. By-groups come from
comparing each row's keys with the row above (Stata has checked the sort);
with `sum()` the segments start at group boundaries so that one worker adds
each group in order; without by-groups a parallel pass reads the terms, a
serial pass adds them and the main pass reads the sums. String results are
evaluated into per-segment buffers first, so the variable is created with
its final `str#` width, then written. The ado file scans the expression once
in Mata (names, literals, functions), not with regular expressions, which
cost more than the C work at 100,000 observations.

Every SPI read and store costs a few nanoseconds more than `generate`'s own
access (a lone read of one variable per observation took 8-10 ns single
threaded at 1M observations of 20 variables, a store 5 ns), and each call
costs about 0.13 milliseconds in the ado file and plugin. Small datasets
therefore run `generate` without parsing. The crossover depends on the
statement (`benchmarks/cgenerate.do` with route `c`, StataNow/MP 4
processors, 12 ctools threads): plain arithmetic broke even near 200,000
observations (0.82 times `generate`'s speed at 100,000, 1.1 at 200,000),
by-groups near 300,000 (0.8 at 100,000, 0.93-1.27 at 200,000); an `if`
condition, a subscript or `sum()` were 1.5-2.6 times faster at 50,000, a
string expression 2-4 times, and functions 1.35 at 100,000. A worker takes at
least 8,192 rows (`CG_MIN_ROWS`).

### Measuring changes

Measure changes with the same data and options in both builds. The
three-command benchmark compares `cinterpolate`, `csplit` and `crangejoin` with
Stata or SSC commands at 1M, 5M and 20M rows. Use
`python3 benchmarks/bench.py readme` with a saved build,
then `python3 benchmarks/bench.py summarize-readme` to check the
logs and summarize all trials. The scripts alternate execution order, use a clock
that cannot jump backward, and check every output cell outside the timed code.

`python3 benchmarks/bench.py all-commands` compares public commands on 40
mixed-type columns. Run baseline and candidate builds in B-C-C-B order, each in
a separate Stata process. The script copies the plugin and ado files for each
run and checks that every planned timing and output comparison is present.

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

### Memory Access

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

Allocate and free as described in [Memory Management](RUNTIME.md#memory-management) and
[Check Macros](RUNTIME.md#check-macros): matching allocation and free functions (a
mismatch crashes on Windows), `CTOOLS_CHECK_ALLOC`, and `ctools_safe_malloc2/3`
for sizes from user data. Free in reverse order of allocation, and support the
`verbose` option for timing output.

---
