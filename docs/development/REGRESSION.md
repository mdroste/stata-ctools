# Regression and bootstrap internals

[Developer guide](README.md) · [Style](STYLE.md)

This page explains the code behind the estimation commands. Running a fit
while Stata posts `e(sample)`, threads and the data loader are in
[Runtime and shared APIs](RUNTIME.md).

- [Which command uses what](#which-command-uses-what)
- [Shared numerical functions](#shared-numerical-functions)
- [Reproducible sums](#reproducible-sums)
- [Sandwich covariances](#sandwich-covariances)
- [HDFE estimation sample](#hdfe-estimation-sample-hdfehdfe_sampleh)
- [HDFE solvers](#hdfe-solvers)
- [PPML: cppmlhdfe](#ppml-cppmlhdfe)
- [Quantile regression: cqreg](#quantile-regression-cqreg)
- [Linear regression: cregress](#linear-regression-cregress)
- [Binary outcomes: clogistic and cprobit](#binary-outcomes-clogistic-and-cprobit)
- [Bootstrap for the HDFE estimators](#bootstrap-for-the-hdfe-estimators)

## Which command uses what

| Command | Source | Shared parts |
|---------|--------|--------------|
| `creghdfe` | `src/creghdfe/` | sample, solvers, compensated sums, sandwich covariances, bootstrap |
| `civreghdfe` | `src/civreghdfe/` | the same; its moment covariances are in `civreghdfe_omega.c` |
| `cppmlhdfe` | `src/cppmlhdfe/` | the same, with a solver plan kept over its iterations |
| `chdfe`, `cbinscatter` | `src/chdfe/`, `src/cbinscatter/` | solvers; `chdfe` also builds its sample with the shared steps |
| `cqreg` | `src/cqreg/` | collinearity screen; its solver is its own |
| `cregress` | `src/cregress/` | the missing-value screen; it takes out one absorbed variable itself |
| `clogistic`, `cprobit` | `src/binary/` | `cregress`'s column sums and indicators by level |

In the three HDFE estimators, the `*_input` files read the ado's scalars into C
structures on Stata's thread, and the `*_result` files write finished matrices
back; they use the estimator's memory without freeing it or computing anything
again. `cppmlhdfe` passes its options to its functions as a read-only argument.

## Shared numerical functions

The headers state each function's layout, scratch memory and return codes. This
table says which one to use.

| Task | Function | Reason |
|------|----------|--------|
| X'X and X'y of the regression | `ctools_kahan_cross()`, `compute_xtx_xty()` (`ctools_ols.h`) | Columns with fixed effects taken out lose digits to cancellation. Compensated sums with exact product errors match the precision of `reghdfe`'s `quadcross()`. |
| Residual and total sums of squares | `dd_sum_sq()` and the other `dd_*` sums (`ctools_ols.h`) | Double-double accumulation, for the same reason |
| Other cross products and products with a small matrix | `ctools_matmul_*()`, `ctools_matvec_add()` (`ctools_matrix.h`) | Ordinary double sums |
| Collinear regressors | `detect_collinearity()`, `detect_collinearity_scaled()` (`ctools_ols.h`) | The first compares pivots with an absolute bound too, so its answer can depend on units; the second gives the matrix a unit diagonal first |
| Generalized inverse as Stata's | `ctools_invsym()`, `ctools_invsym_ordered()` (`ctools_ols.h`) | The pivot order decides which collinear column is dropped: the largest remaining diagonal, as `invsym()`, or column order, as `_rmcoll` |
| Eigenvalues of a symmetric matrix | `ctools_sym_eigen()` (`ctools_matrix.h`) | Errors are of the order of the rounding of the largest elements: refine small eigenvalues where they matter, as `creg_cluster_psd()` does |
| Triangular solves | `ctools_linalg.h` | Only for callers whose substitutions are identical operation by operation |
| Singletons, cluster ids, nesting, degrees of freedom | `ctools_hdfe_utils.h` | Levels are 1-based, dense cluster ids 0-based. `ctools_hdfe_redundant_intercepts()` counts redundant coefficients for every effect as `reghdfe` does; `ctools_compute_hdfe_dof()` looks at the first pair of effects |

When moving numerical code, keep the order of arithmetic, thresholds, precision
and covariance formulas.

## Reproducible sums

A result must not depend on the number of threads. Split a sum only into blocks
that depend on N and K, never on the thread count, and add the block sums in
order. A sum that must reproduce a sequential reference bit for bit, such as the
weighted level counts, stays on one thread, with one factor or column per
thread. After changing a parallel loop, compare the `e()` results bit for bit
with those of the previous build.

Declare every index and accumulator of a parallel loop inside the loop. A
variable declared at function scope is shared by all threads: an inner
`for (k = ...)` over such a `k` races, and once the body calls a function the
index can be reloaded from memory and run past the end of an array.

The cross-product kernels make one cache-blocked pass over the rows for all
pairs of columns, so an element depends only on its two columns, the weights
and N:

- `ctools_matmul_ata()`, `ctools_matmul_atb()` and `ctools_matmul_atdb()` agree
  bit for bit on the same columns, and a product of a matrix with itself is
  exactly symmetric.
- `ctools_kahan_cross()` and `ctools_kahan_cross_weighted()` give exactly
  `kahan_dot()` of the two columns up to `CTOOLS_KAHAN_BLOCK` rows; beyond that
  the blocks are summed that way and added in double-double. `creghdfe`'s X'X
  and X'y, `civreghdfe`'s X'PzX and X'Pzy and the robust covariance use them.

These functions return nothing: when their scratch allocation fails they compute
the same sums column by column without it.

The error-free products (`kahan_dot()`, the `dd_*` sums, `ppml_quad_dot()`) are
compiled twice on baseline x86-64, with Dekker's split product and for the FMA
instruction, and choose at run time (`CTOOLS_FMA_VARIANTS` in `ctools_ols.h`).
Both give the exact error of every product, so the choice changes no result.
This relies on `-ffp-contract=off`, as the rest of the numerical code does.

`tests/c/estimators/cross_products.c` compares the cross products, and the
covariances built on them, with sequential references bit for bit.

## Sandwich covariances

`ctools_vce_robust()` and `ctools_vce_cluster()` (`ctools_matrix.h`) compute
`V = D * meat * D * dof_adj` from a `ctools_vce_data`: effective regressors, the
bread `D`, residuals and weights. `normalize_weights` is 1 for OLS (analytic and
probability weights are scaled to sum to N), 2 when they already do, and 0 for
IV, which uses them as given. The `_shifted` versions take regressors kept
centered, with their shifts and a constant, instead of a stored matrix of the
original values.

Both return 920 when an allocation fails and 498 for invalid settings. Unlike the cross products, they do not switch to another method.
Return matrices to Stata only after success. Zero residual variance gives a
valid covariance of zeros.

The clustered meat sums each cluster's e'X in row order and adds the outer
products in cluster order, so the result has the same bits by any of three
routes and at any number of threads:

- Rows grouped by cluster, with the clusters numbered along the rows: blocks of
  clusters, whose sums the threads form a stretch of rows at a time.
- Few clusters, or long runs of rows of one cluster: one pass over the rows per
  regressor, the regressors in parallel, when the sums fit
  `CTOOLS_VCE_CLUSTER_SUMS`.
- Otherwise (many clusters, rows in no order): the rows are copied, with their
  regressors, into buckets of consecutive clusters, and each bucket is summed on
  its own. The copy is made in passes that hold at most half the memory of the
  regressors, or 64 MB if that is more.

Each element of the meat is one chain of additions over the clusters, so a
thread adds a tile of elements side by side rather than splitting a chain.
`benchmarks/benchmark_vce_clusters.c` times the three routes by the size and the
row order of the clusters.

`ctools_numeric_to_cluster_ids()` ranks compact integer codes by counting.
Values already in ascending order are numbered along the rows. Above 200,000
rows, sparse or fractional keys are ranked by the parallel route of
`ctools_intersect_cluster_ids_sorted()`, from their high and low bits. Otherwise
it can borrow a numeric column and sort row indices using the same radix passes
as `ctools_order_stable()`. The two paths share the numeric sorter's 32,768-row threshold. Invalid labels retain ID
−1 on the fallback path. `chdfe, keepids` adds one to the retained ranks.

One builder, `civ_omega_build()` in `civreghdfe_omega.c`, serves `civreghdfe`'s
covariance, GMM weights, J and C statistics and Kleibergen-Paap statistics, so
all of them use the same cluster and kernel structure. Two-way clusters are
summed over the rows once, into the intersection clusters, whose sums give those
of either variable. The robust first-stage F and the sandwich reuse the
covariances the other statistics need, and go back to a pass over the rows when
a block is rank deficient or the sandwich would cancel more than four digits
(`tests/c/estimators/iv_moments.c`).

### Spatial covariance: `vce(conley)`

`src/ctools_conley.{h,c}` computes the covariance for the three HDFE estimators.
The header states its two conventions, `ols_spatial_HAC`'s and `acreg`'s: which
pairs of observations count, how distance is measured and which triangle is kept.
The uniform kernel can give an indefinite covariance; no eigenvalue is corrected.

`tests/stata/commands/{creghdfe,civreghdfe,cppmlhdfe}/conley.do` compare `e(V)`
with a computation in Mata over every pair of observations, for both conventions
and kernels, serial lags and weights. They also check two identities:

- A cutoff below every distance, with `notime nopanel`, gives the robust
  covariance without its N/(N-1) correction. Frequency-weight copies share a
  location, so with them it is the cluster-by-row covariance.
- Clusters at one point each, further apart than the cutoff, give the one-way
  clustered covariance without its G/(G-1) correction.

The Mata reference agreed with `ols_spatial_HAC` 3 within 2e-13 and with `acreg`
within 1e-12 (relative) for OLS, and with `acreg`'s 2SLS within 1e-14. The tests
do not need those packages. Neither has a Poisson covariance to compare with.

## HDFE estimation sample (`hdfe/hdfe_sample.h`)

`creghdfe`, `civreghdfe`, `cppmlhdfe` and `chdfe` build the absorbed factors of
an `HDFE_State` in three steps. Each step passes on what it learned, so that a
sample that loses few rows is not numbered twice:

1. **Load.** `hdfe_load_factors_ordered()` numbers each effect's values in order
   of first appearance and notes the rows alone in their level
   (`HDFE_FactorOrder`). `civreghdfe` uses this loader when all loaded rows
   are valid. If any are incomplete, it compacts and remaps one effect at
   a time with `hdfe_remap_levels_ordered()`, reusing one temporary column.
   For repeated codes, a prefix can establish first appearances and show that
   every level seen so far occurs at least twice. A negative ID in the
   prefix table marks a level seen once. The second occurrence clears
   the sign. Workers check every remaining row against the completed
   table. For periods in a balanced panel, the
   first run can instead suggest a common block width of at least 64 rows.
   The block starts establish the order and workers verify every value
   while filling the levels. With at least 131,072 rows and parallel row
   blocks, `hdfe_remap_columns_ordered()` can check up to ten effects
   together. Each has a 64 KiB table of codes. Small nonnegative integers
   index it directly. Sparse or fractional labels can use a parallel
   array of 64-bit keys, with at most 8,192 labels and 32 probes per
   lookup. More than 1,000 distinct labels in the first 1,024 rows
   ends the sparse attempt early. For uniform independent draws the
   expected counts are 963 with 8,192 labels and 1,014 with 50,000.
   The prefix covers at most one twelfth of the rows, capped at 262,144.
   At 4,194,304 rows or more the early stop also requires at least 16
   rows per distinct code seen. In the 25 million row draw in
   `benchmarks/hdfe_random.do`, 998 of the 1,000 labels of the third
   effect have occurred twice before the remaining two appear.
   Workers share a queue of 16,384-row blocks across effects, checking
   runs even when they cross block boundaries. Only a column that fails
   a check or lacks a table needs the ordinary remap on its original values.
   For large columns with nonnegative integer labels, the ordinary remap
   can validate codes and mark first sightings in one pass. A sample
   selects a power-of-two bound up to 4,194,304 codes. Extending the
   usual 262,144-code bound requires at least four rows per possible
   code and enough space in the bitset budget. An out-of-range value
   restarts the range check. When blocks exchange the new level numbers
   by ranges of codes, the block that first saw each singleton records
   its row while numbering. The final lookup can then run in independent
   blocks of 16,384 rows.
2. **Select.** `hdfe_drop_singletons()` removes singletons until none is left,
   starting from those rows (`HDFE_Singletons`). With fweights a level is a
   singleton only when its total weight is 1, as in `reghdfe`. `cppmlhdfe`
   selects its own rows, because levels without a positive outcome drop out in
   the same rounds, and passes the result on with `hdfe_singletons_from_keep()`.
3. **Build.** `hdfe_build_factors_ordered()` makes the factors of the rows that
   are left. It keeps the loaded levels when no row was dropped, shifts them
   when few were, and otherwise works out the new numbers from the loaded order.

`hdfe_build_factors()` renumbers from scratch with the same result. The
bootstrap replicates, `cbinscatter` and `creghdfe`'s `individual()` models use
it. `tests/c/hdfe/hdfe_sample_ordered.c` compares both ways with an independent
reference.

In the five-effect `creghdfe` case of `benchmarks/profiles.do` at one million
rows on Apple silicon with 12 threads, median loading time fell from
3.80 to 3.50 ms in period order and from 4.10 to 3.40 ms in firm order.
Numbering the effects and counting levels fell from 1.20 to 0.70 ms
and from 1.30 to 0.60 ms, respectively. Both steps precede sample posting.

### Missing values

`_ctools_load` tells the ado what the plugin can screen, and the ado chooses one
of three routes:

| Route | Models | Who drops incomplete rows |
|-------|--------|---------------------------|
| 1 | Numeric variable names, with no weight or one numeric weight variable | The plugin, after loading (`hdfe_screen_missing()`) |
| 2 | Factor variables, weight expressions, `offset()` or `exposure()`, iweights in IV | The plugin, in a streaming pass over the marker before Stata expands factors and evaluates weights (`_ctools_hdfe_screen`, `hdfe_markout`) |
| 3 | Time-series operators, the bootstraps, `group()` and `individual()` models, and IV with `partial()`, `orthog()`, `endogtest()`, `redundant()` or a kernel | `marksample`, `markout` |

`chdfe`, `cregress`, `clogistic` and `cprobit` use `hdfe_screen_missing()` too.

**Route 1** runs before the effects are numbered and before singleton and
separation decisions. It skips a column the load found without missing values
and reads the others in blocks of 4,096 rows, with one flag per block, so a
complete sample costs neither a row mask nor a copy. A row with a missing value
(numeric or extended missing, or NaN) loses its sample marker, and the columns
and the observation map are compacted in row order. Compaction is parallel
across columns only: with row blocks, one worker could overwrite another's input.

**Route 2** comes after Stata has checked the weights and left out zero and
missing ones, so error messages, weight expressions that use earlier results and
the rows that decide factor levels and base categories stay Stata's. It writes
only the sample marker. String, interacted and sloped absorbed effects and PPML
offsets and exposures are checked after it.

**The marker.** In a plain model without `if`, `in` or weights the marker is
created unfilled (`st_addvar(..., 1)`), the load writes its 1s, and the screen
clears the rows it drops. Create other outputs filled: leaving the fill out
would leave excluded rows undefined.

`tests/c/hdfe/hdfe_missing.c` checks the screen.

## HDFE solvers

`partial_out_columns()` (`hdfe_solver.h`) replaces columns with their residuals
from the absorbed effects and returns a status, a convergence flag and an
iteration count. Return a failed projection to Stata as an error. One effect is
taken out exactly. With more, the function chooses among three solvers:

| Solver | Used for | Method |
|--------|----------|--------|
| Coefficients (`hdfe_coef*.c`, `hdfe_coef.h`) | Two to eight categorical effects, no slopes | Eliminates the effect with the most levels, B, through its level means and solves `S b = Dk' W M_B x` for the coefficients of the others (dummies `Dk`, weights `W`, `M_B` the residual maker of B) |
| Coefficients with slopes (`hdfe_coef_slope.inc`) | At least one slope and one categorical effect, up to 16 factors in all, 50,000 rows or more, and no kept plan | Eliminates the largest categorical effect together with a centered slope on its levels; conjugate gradients for the rest |
| Rows (`hdfe_solver.c`) | Everything else | Conjugate gradients on the symmetric Kaczmarz sweep, `reghdfe`'s default |

The first two also need

- **an iteration limit of at least `HDFE_COEF_MIN_MAXITER` (1,000).**
  `reghdfe`'s `iterate()` counts sweeps over the rows, and a direct solve has
  none. Tests pin `iterate(1)` as r(430) and the result after
  `iterate(2) abort(0)`.
- **positive weights that span at most `HDFE_COEF_WEIGHT_SPAN` (1e8).** An
  effect linked to the others only through far lighter rows has a pivot below
  rounding, which a solve for coefficients cannot place. `cppmlhdfe`'s IRLS
  and final projections are the exception: they call
  `partial_out_columns_wide()`, which forms the system of two effects from
  sums that keep that pivot's digits. Three or more effects are composed of
  that solve for the two with the most levels and the indicators of the
  others' levels, when those are at most 256 beside one of each and the two
  are poorly connected; otherwise the rows iterate (`hdfe_coef.h` states the
  rule and what the path does not solve). cppmlhdfe passes its own limit to
  `partial_out_columns_wide_levels()` from what the fit's last projection
  under such weights did (`ppml_compose_levels()`): none after a projection
  on the rows of at most 16 iterations, so that the next one goes to the rows
  unprobed, and up to 1,024 levels after one that took long.

When a coefficient solver runs out of memory, or the slope solver's level sums
would take too much of it, the row iteration takes over. What the first solver
already subtracted lies in the span of the effects, so the projection is the
same. If the state has no buffers for the row iteration, the error 920 stands.

`technique()`, `transform()`, `acceleration()` and `preconditioner()` select the
row iteration even at their default values: the ado sets `__creghdfe_map` or
`__civreghdfe_map`, `chdfe` passes `rowspace`, and the plugin calls
`partial_out_columns_options()`.

`cbinscatter` projects one absorbed factor itself, in parallel over fixed blocks
of rows, and two or more with `partial_out_columns()`.

### How the coefficient system is solved

`S` is factored (dense Cholesky) when the kept effects have at most 1,000 levels
in all and the factor costs less than the iteration is expected to. Otherwise
conjugate gradients solve for up to 16 columns at once, preconditioned by the
diagonal of `S`. What an iteration works on depends on the effects:

- **Two effects:** `S` written out as a sparse matrix over the kept effect's
  levels, when it has at most 2.5 entries per cell of the two effects;
  otherwise the cells themselves.
- **Three or more, one kept effect large and the others small** (worker, firm
  and year): the large effect alone, through the cells it shares with the
  eliminated one. The small effects are eliminated by a dense factor
  (`hdfe_coef_reduced.inc`, which states its limits).
- **Three or more otherwise:** all kept effects, with `S` applied by a sweep
  over the rows. A thread adds a chunk's terms to sums of its own; an effect
  with 131,072 levels or more, or with 65,536 when its level changes from row
  to row within a level of the eliminated effect (a county by year within a
  worker), has its terms written to bins and added up block by block, which
  keeps the additions in the cache.

In a panel sorted by period, the solver checks whether every period lists
each unit once in the same order. If so, it groups rows by unit with a
transpose that preserves their order within unit.

For unordered rows below 2,097,152 observations, direct grouping computes
one stable permutation. With fewer than 64 observations per eliminated
level and at least 32 ranges, the solver can first partition the rows by
ranges of levels. Both methods preserve the input order within a level.

For two to four kept effects, the direct method can scatter a single
64-bit word per row and then unpack consecutive blocks into the output
columns. The word holds a 20-bit row index and up to four 11-bit level
IDs. The solver checks each ID against its effect's level count before
grouping. If the largest validated count fits the fields, the counting
pass can skip a second scan for oversized IDs. Otherwise it checks the
actual IDs before packing. This path requires the
row index, no weight column to move, and 262,144 to 1,048,576 rows.
With fewer than 64 observations per eliminated level, the lower bound
drops to 100,001 rows. Packing the row index takes precedence over
ranges for four kept effects at these sizes.
When the IDs are too wide or scratch allocation fails, the ordinary
parallel scatter moves one field from up to 8,192 input rows per task.

When grouping by ranges, each field has a separate bit budget. The
first kept effect has 17 bits. With two kept effects the second gets
12 bits. With three or four, the next two get 10 bits each and the
fourth gets 12. If all validated counts fit their respective fields,
the range histogram reads only the eliminated effect. Otherwise it
checks the IDs before packing. In the three-effect design from
`benchmarks/hdfe_random.do` at 25 million rows, the 100,000 and 1,000
level limits fit their respective fields. This saves a second read of
about 200 MB of integers.

In two-effect dense solves, a sparse row of the cross-tabulation contributes
once per unordered pair of its cells. The larger column index determines
both the destination triangle and which cell weight is multiplied by the
inverse count first.

In a sequence of weighted projections, the row order stays fixed. With
at least 256 levels of the eliminated effect and more than 100,000 rows,
the solver can gather the new weights and sum each level in one pass.
It does so when the average group size experienced by a row is at most
512, so a few large groups are less likely to delay the other workers.
Each sum follows the original order within its level.

For the iterative solver, a table of two effects uses the second level
as the inner index when forming the cells and summing them back into the
effects. The first level's sum stays local until the row of cells is
complete. The reduction advances 16 independent sums at a time, adding
the chunks in fixed order. It runs on the calling thread when the output
has at most 4,096 doubles or the chunk inputs total at most 2 MiB.
Larger reductions distribute blocks of 128 output entries across workers.
In `benchmarks/benchmark_hdfe_coef.c` with `BENCH_SHUFFLE=1`, three
unweighted columns, tolerance 1e-8 and 12 threads on Apple silicon,
median conjugate-gradient time at 200,000 rows fell from 1.14 to 0.85 ms
for `readme4` and from 1.29 to 1.01 ms for `readme5`. At one million rows
the corresponding times fell from 2.09 to 1.90 ms and from 2.82 to 2.58 ms.

With up to three columns and two or three tables, the compiler
can also expand the loops over tables when forming the right-hand side
and recovering the eliminated effect.

With two or three tables and up to three columns, recovery
advances four sums together if all groups of the eliminated effect have
the same size of at least 32 rows. Each group still visits rows and
cell tables in its original order. The product of
the largest group size and the number of groups must equal the row count.
Unequal groups and the last one to three groups use the ordinary loop.
In `benchmarks/benchmark_hdfe_coef.c` with the `plan` method, three columns,
one million weighted rows and 12 threads on Apple silicon, this reduced
median recovery time from 0.17 to 0.13 ms on `readme4` and from 0.23 to
0.15 ms on `readme5`. The conjugate-gradient iterations took 2.13 and
2.83 ms respectively.

When a column of a conjugate-gradient direction is exactly zero, the
cell-table sweep can omit it. The solver checks every entry before
omitting a column, including on a warm start. The weighted and
unweighted sweeps pack the remaining columns in their original order
and restore the full stride from the last entry backwards.
To limit the work of packing and restoring the columns, this requires
at least 32 active rows per kept level, counting levels across all kept
effects. With shared tables the output buffer holds the packed input
until the tables are expanded. Otherwise the unused cell buffer holds it.
The other columns keep their summation order and convergence tests.
With `BENCH_ZERO_COLUMN=2` in the same shuffled one-million-row designs,
omitting the inactive middle column reduced conjugate-gradient time
from 2.10 to 1.34 ms for four effects and from 2.82 to 1.36 ms for five.
In `benchmarks/benchmark_hdfe_coef.c`, the `plan` method on `readme5` with
`BENCH_ZERO_FIRST=1` took 3.4 ms per projection, down from 4.7–5.0 ms
for the full sweep. This used one million rows, three columns, uniform
positive weights, tolerance 1e-8 and 12 threads on Apple silicon.

The diagonal calculation visits a whole level table when it has at most
as many entries as the group has rows. For a dense solve with two kept
effects and at most 256 kept levels in total, a group with at least that
many rows can accumulate both diagonal blocks and the cross block in one
pass. The within-effect products can extend into the unused upper triangle
if the original diagonal is restored. In the same benchmark on `readme3`
with all three columns active, dense setup fell from 0.9 to 0.7 ms.

When a group has fewer than half as many rows as the two kept effects
have levels, four 64-bit masks record which levels occur. If at most
half the levels occur, the solver visits the set bits in increasing
order. Otherwise it uses the dense update. Intermediate group sizes
use lists of occupied levels. In a sparse update, four matrix rows
share the column lookups up to the first diagonal, then each finishes
its own triangle. Both updates preserve the order of additions to each
entry.

To compare input orders in `benchmarks/benchmark_hdfe_coef.c`, use
`readme3`, `readme4` or `readme5`. Rows start in period order.
`BENCH_SHUFFLE=1` shuffles whole observations and `BENCH_GROUP_FIRST=1`
groups them by firm. Set `BENCH_FIRMS` to the observations per firm.
With `-DHDFE_COEF_TRACE`, the profile separates bin and cell setup
from the remaining setup work. When recovery and residuals share
a pass, the recovery time includes both.

With one million shuffled observations, three unweighted columns,
tolerance `1e-8` and 12 threads on Apple silicon, median system setup
time (`hcm system`, including grouping) for 200 observations per firm
fell from 1.00 to 0.86 ms on `readme3` and from 1.27 to 1.05 ms on
`readme5`. On `readme3` with 120 kept
levels, dense setup fell from 3.86 to 2.09 ms at 20 observations per
firm and from 3.34 to 1.92 ms at 40. At 80, retaining the list update
kept setup at 1.73 ms. On `readme5` with 200 observations per firm,
recovery fell from 0.22 to 0.15 ms. The six conjugate-gradient steps
still took about 3 ms.

When every active unit has exactly 20 rows, the sweep can keep a unit's
20 fitted values per column in local storage. This requires two or three
lookup tables, at most five columns and no prefetching. In
`benchmarks/benchmark_hdfe_coef.c`, this reduced projection time by 21%
relative to the general sweep in both unit order (`panel20`) and period
order (`panel20t`). The comparison used 50,000 units, three columns,
12 threads on Apple silicon and the default solver without weights.

For a six-column unweighted projection, the 1 GiB bin budget can force
two solves. When the first kept effect alone needs bins, the solver can
instead process two consecutive groups of chunks per sweep. The second
group continues the first group's sums in row order. Both groups must
fit separately, as must the diagonal. This path requires three to five
effects, at most 64 rows per eliminated level, and at most 4,096 levels
in the unbinned kept effects combined.

Each wave can use up to 128 chunks. The reduction waits for the last
chunk, so splitting the work more finely limits the time that other
workers spend waiting. The row count and the space for private sums
still limit the total across both waves. In the 25 million row design
in `benchmarks/hdfe_random.do`, this gives 256 chunks of about 98,000
rows each. It adds about 6 MB of private sums for the 1,000-level effect
and 3 MB of gather buffers. The bin allocation stays the same. The
boundaries are independent of thread count. Changing the number of
chunks can change rounding in sums over the unbinned effects.

When observations arrive grouped by the eliminated effect, each change
of level identifies the first row of the new level and any empty levels
immediately before it. Workers can fill these offsets independently.
The scan for active levels also records the largest group size. With
more than 100,000 levels the solver builds the list in parallel. It
compacts the list in order if any level has fewer than two observations
or the sum of squared group sizes exceeds the exact integer range of a
double.

At 25 million rows, six columns of terms occupy about 1.2 GB. Reusing
the bins halfway through the sweep cuts this to about 600 MB. When the
grouped read jumps more than 4,096 rows in a majority of sampled steps,
the solver transposes complete six-row tiles in place. The six values
for one observation then lie together in memory. Workers gather up to
512 rows at a time, prefetching 64 rows ahead. Each group is summed in
order. If a window ends inside a group, the next window begins at the
start of that group. With singletons, the solver restores the columns
before reading their values. Otherwise it transposes back in blocks of
3,072 rows and computes residuals while each block is still in cache.
An early exit restores the columns without subtracting the fit. Already
grouped rows skip the transposes and the windowed gather.

On Apple silicon, the conjugate-gradient sweep buffers 16 six-column
terms per bin and writes each full run with non-temporal stores. The
limit of 32 bins bounds this buffer at 24 KiB per worker. Each worker
copies its last partial run before the reduction, preserving the order
of additions. For a single projection that needs two groups of chunks,
the solver halves the block size from 8,192 to 4,096 levels when all
blocks still fit the buffer. This gives 25 independent reductions for
100,000 levels, up from 13. Reusable plans retain the default layout.
With three effects and 4,096-level bins, the initial projection uses
the same buffering for tiled reads and grouped input.

For three effects on scattered rows with 4,096-level bins, each worker
saves a 32-bit destination alongside each row's six direction values.
The low 12 bits hold the small effect's zero-based level and the high
bits hold the bin. After computing the group mean, the worker reads
those destinations instead of looking up both level arrays again.
With at most 64 rows in the group, this takes 256 bytes per worker.
For a grouped three-effect projection with two groups of chunks,
the solver recovers the eliminated coefficients for a block of levels
and immediately subtracts the fit from its contiguous span of rows.

Once a column converges, the solver sets its search direction to zero.
The sweep checks every entry before omitting a direction. If
at most three columns remain, their terms for all rows fit in the space
reserved for six columns over the larger group of chunks. The solver
can then read the packed directions from the output buffer and finish
the entire sweep before the reduction overwrites them. With four or
more live columns, the second group still needs the original directions.

The same short-group sweep works with up to six columns in a single
batch, including IV projections and the changing weights in PPML. Each
group accumulates the weighted sum of its row directions. Multiplying
by the reciprocal of the group weight gives the mean. The sweep sends
each centered direction times its row weight to the bin and private sums.
The split into two waves remains specific to unweighted projections.

On the last step of a column, CG needs the step length but discards the
updated residual. In either layout the solver can compute `p' S p` by
summing the weighted squares of the centered row directions. Those
columns need no bins. If one column is likely
to continue, the solver bins only its values and takes its usual dot
product. The same shortcut works when only one active column remains.

The diagonal preconditioner gives a cheap prediction. If the step length
were one, the decrease would be `r' M^-1 r`. The solver tries the shortcut
when all active columns except at most one are below half the stopping
threshold on that prediction. Columns that converged earlier have zero
directions and take no part in the test.
It checks each omitted column's actual decrease against half the updated
threshold before changing the iterate. This margin allows for different
summation orders. If the check fails, the ordinary sweep runs on the same
directions. Both paths use the same convergence test and iteration limit.

In the three-effect design in `benchmarks/hdfe_random.do` at 25 million
rows and 12 threads on Apple silicon, all five regressors converge in
six iterations. Only the outcome needs the seventh. The gather and
accumulation take about 49 ms with 512-row windows and 70 ms when
interleaved with group sums. Including the transpose, initial reduction
and residuals, the work takes about 109 ms versus 138 ms with a separate
restore and group-by-group reads. The first five sweeps took 131 ms
with 128 chunks per wave and 132 ms with 64 in a paired profile.
Binning only the outcome cuts the sixth sweep from 24 to 14 ms.
The seventh takes 4 ms with no bins versus 9 ms with one column of bins.
This saves about 15 ms of the 155 ms CG solve at tolerance `1e-8`.
Pass `sorted` as the third argument to
`benchmarks/hdfe_random.do` to group the same draw by the first effect.
The optional fourth argument selects the estimator. With one million
rows, `shuffled civreghdfe` projects six columns and `shuffled cppmlhdfe`
fits a Poisson model with two regressors. Both use the same draws for
the three to five effects as the default `creghdfe` benchmark.

For pairwise degrees of freedom with two to ten effects and at least
100,000 rows, `ctools_hdfe_redundant_intercepts()` probes nonnested
pairs in parallel. Each effect must have at most 65,536 levels and average
at least four rows per level. The smaller effect must average at least
64 rows per level. The probe uses 257 pairs of rows across the sample,
then at most the first eighth. It stores one neighbor per level of the
larger effect and joins that neighbor to each subsequent one.

With R levels on the smaller side, R − 1 successful joins prove
connectivity. Every level of the larger effect occurs in the sample,
so even the levels the probe missed attach to the same component.
Otherwise workers finish the same forest over all rows, installing missing
neighbors atomically. A disconnected pair therefore requires no further
work on pairs already proved connected. Pairs outside the limits use
the general component counts, including the joint check for a large
first effect.

For the five-effect `creghdfe` design in `benchmarks/profiles.do` at one
million rows, sorting by `noise id` gives a shuffled panel. On Apple
silicon with 12 threads, median fit time fell from 16.78 to 15.52 ms.
With firms relabeled as `200003*firm - 17` to exercise the sparse
table, the median fell from 18.49 to 16.35 ms. In separate verbose runs
remapping and counts fell from 3.1 to 1.5 ms. With 20 observations per
firm (`firm = mod(id-1,50000) + 1`) the five-effect fit fell from 21.45
to 19.01 ms and the two-effect fit from 17.04 to 14.34 ms. Firm and year
form ten components in this panel. The five-effect DoF count fell from
2.65 to 0.60 ms. Two-effect projection fell from 9.05 to 4.90 ms.

The diagonal is slow when the kept effects are poorly connected through the
eliminated one, as when workers rarely change firm. The solver therefore predicts
the iterations left from the rate of the last steps, after 14 iterations and
again after 60, and later each time the iterations since have about doubled:

- **Two effects, and the large effect of the reduced system:** when more than
  60 are left, it continues with an approximate Cholesky factor of the graph
  Laplacian, made and solved by parts where the graph splits into them.
- **Three or more on the rows:** with at most 1,000 kept levels it makes the
  dense factor of `S` if that costs less than what is left. Otherwise, when
  more than 40 are left, every kept effect whose graph is sparse gets such an
  approximate factor of its block of `S` (block Jacobi). Those are the effects
  that stay with a level of the eliminated one for long, whatever their number
  of levels: a worker's firm, occupation, county or state.

The rate can run low on these graphs, so the iterations left count as at least
those already taken.

A factor must cost less than the iterations it saves. An effect crossed at
random fills in, so its factor is refused and the iteration goes on with the
same arithmetic as without the check.

A column that reaches the rounding of its own size before the tolerance is solved
again from its residuals, at most three times.

The constants, and the measurements behind them, are in the comments of
`hdfe_coef.h`, `hdfe_coef.c` and `hdfe_coef_multi.c`, which also describe how
the sweep over three or more effects stays in the cache.
`benchmarks/benchmark_hdfe_coef.c` times every method on synthetic designs
without Stata; run it before changing a threshold.

### Splitting a projection

With a helper thread available per column, `creghdfe` can sum the loaded
columns while it indexes the fixed effects. This requires a million matrix
entries, or 500,000 entries with at least two effects and 131,072 rows.
Weighted fits also sum the weights. If all loaded rows survive singleton
removal, the fit can normalize analytic and probability weights as it
copies them. With at least three effects, an unweighted fit in ordinary
precision computes the column scales at the same time. For the default
solver without retained bootstrap inputs, workers also write the matrix
early if it fits in 64 MiB. This
caps the space reserved before singleton removal. Projection setup can
then start while workers finish the columns. Each column retains its row
order. If singleton removal changes the sample, the fit recomputes the
moments and rewrites the columns with the smaller row count.
Individual effects and heterogeneous slopes use the usual column pass.

In the two-effect `creghdfe` design of `benchmarks/profiles.do` on Apple
silicon with 12 threads, 200,000 rows give 600,000 matrix entries.
Overlapping column preparation reduced median command time from 6.15
to 5.69 ms without weights and from 8.16 to 7.47 ms with analytic weights.
At a million rows the three-column matrix occupies about 23 MiB.
With two effects, computing the sums early took 2.95 ms for partial-out,
compared with 3.30 ms when also computing the scales early. The timer
includes column preparation after the degrees-of-freedom calculation.

On an overlapped fit, `creghdfe, verbose` shows how much of the remaining
computation Stata waits for. Singleton removal fixes the sample. The
worker writes the marker at that point so Stata can post `e(sample)`
while the worker builds the retained factors and fits the model.
In period order with three, four and five effects at one million rows,
median partial-out times were 2.80, 4.60 and 5.50 ms. Posting the sample
took 7.30 ms and collecting the result took 0.10 ms in each case.
Reducing partial-out time then has little effect on wall time. When
singleton removal changes the sample, rebuilding the columns can take
the fit past the end of the post.

Much of a solve reads only the levels and the weights, not the columns. Three
variants use that, and their residuals must equal those of
`partial_out_columns()` to the last bit:

| Function | Use |
|----------|-----|
| `partial_out_prepare()`, then `partial_out_columns_prepared()` | The caller has the effects first and builds the columns meanwhile (`creghdfe`, `civreghdfe`) |
| `partial_out_columns_lazy()` | As above, when the level counts are not summed yet: the caller's function sums them only if the row iteration runs |
| `partial_out_columns_plan()` | The same effects again and again with new weights (`cppmlhdfe`) |

For a weighted two-effect solve, the plan can index the cells by kept
level at a cost of one integer per cell. Each level then accumulates
its count, diagonal and graph entries together.
In a reduced worker–firm–year solve, the plan also retains the worker–firm
grouping and graph. Each IRLS step recomputes the weight-dependent values.

`tests/c/hdfe/hdfe_coef.c` checks plans call by call, for every method, with
changing weights and batches, failed allocations and Break. After changing the
other two, compare builds bit for bit.

### Rules for changes

The coefficient solvers keep no static data and allocate only with `malloc`,
`calloc` and `free`. Bootstrap replicates can therefore call them concurrently,
and the native tests can fail each allocation (`tests/c/hdfe/hdfe_coef.c`,
`tests/c/hdfe/hdfe_slopes.c`). All three solvers follow the rule for
[reproducible sums](#reproducible-sums).

## PPML: cppmlhdfe

The loader maps each logical regressor to a physical input. A repeated
factor in `__cppmlhdfe_fvsrc` refers to an earlier regressor. Each indicator
still has its own design column and level. A cluster that aliases an effect
keeps its effect number separately from the load position.

For Q cluster dimensions the ado sends Q marginal columns. The number of
covariance terms remains 2^Q − 1. After singleton and separation removal,
the plugin ranks each dimension once for nesting and covariance. It visits
subsets in increasing mask order and intersects their dimensions in varlist
order. Sorting the pairs preserves the group order of explicit joint codes.
At most two temporary columns are needed for intersections. The case in
`tests/stata/commands/cppmlhdfe/cluster_sources.do` compares this design with
explicit indicators and recoded cluster variables.

With two regressors, `ppml_normal_equations()` accumulates the three
distinct entries of the weighted cross-product matrix and the two entries
of the right-hand side together. Each sum keeps its double-double precision
and original row order. Workers take blocks as they become available and
combine the partial sums in fixed block order.

The IRLS weight of an observation is its fitted mean times the user's weight.
For a zero outcome that mean can tend to zero without bound. The weights then
pass the span the coefficient solver accepts, and those iterations run on the
rows. The rules below follow from such rows. The low-mobility panels in
`tests/stata/commands/cppmlhdfe/parity.do` test them.

- **The refit of eta.** `ppml_refit_fixed_effects()` projects its residual a
  second time when the weights span more than 1e4. One projection is accurate
  relative to the whole column, so a row a million times lighter than the others
  can be left several units off.
- **Rows that `separation(mu)` flags** get weight zero for the rest of the pass,
  not the 2^-46 that marks their mean. A projection can neither use nor certify a
  positive weight that far below the others.
- **The rounding floor.** The row iteration treats a residual at the rounding
  floor as a breakdown, r(498), when the positive weights span more than
  1/(128 eps), about 3.5e13, because rows that light can hide an unresolved
  effect (`cg_breakdown_result()`; `tests/stata/lib/creghdfe_numerics.do`,
  `tests/c/hdfe/hdfe_numerics.c`). Zero outcomes reach that span after enough
  iterations, where `ppmlhdfe` accepts the floor. `cppmlhdfe` therefore sets
  `HDFE_State.floor_any_weight_span`, unless the user's own weights span that
  range (`hdfe_weight_span_too_wide()`). No other caller sets it.
  `upstream_examples.do` has such a case ("upstream slopes4").

### Separation checks

Rows that two fixed effects separate between them are found before either
check, exactly, by `ppml_pairs_separated()` (cppmlhdfe_separation.c), which the
sample selection calls with `separation(relu)` until it and the singleton screen
drop nothing more. For two effects, `a + b` that is zero on every positive
outcome is constant on each connected component of the positive rows, so a zero
row between two components is `c[p] - c[q]`; such rows can all be made positive,
with none negative, exactly when they join different strongly connected
components of the graph that the zero rows draw between components. That takes
one pass of unions and one search, with no regression, and finds every such
row; the certificate is the rows' depth in that graph, a whole number. A level
without a positive outcome is left to the one-effect screen.

For panels in firm order, the pair check can try the first two positive
observations among the first 16 rows of each apparent run. The rank
check below can use a positive row from each run as its reference. Both
use the actual levels of the rows they find. The spacing only determines
which rows to try first. A missing positive observation or a pair still
disconnected after these probes leaves the full checks available.
`tests/stata/shared/hdfe/firm_order.do` includes a pair that depends on
one positive outcome in the last firm.

With the million-row designs of `benchmarks/profiles.do` sorted by
firm and original row number, the five-effect PPML fit took 81.48 ms
on Apple silicon with 12 threads. The same fit in period order took
80.64 ms.

The simplex and ReLU checks can also rule out separation early.

- **Simplex.** `ppml_simplex_clear()` returns 1 when no regressor, on the rows
  with a positive outcome, comes near the span of the effects and the regressors
  before it. With unit weights on those rows, at least 131,072 observations,
  at most eight regressors and at most 8,192 intercept levels, it can try
  the first 16,384 observations. Each pivot is a minimum residual sum of
  squares, so restricting the rows gives a lower bound. The full sample's
  largest demeaned sum of squares is at most N times the largest squared
  regressor entry. All pivots must clear the usual margin against this
  upper bound. Otherwise the full check runs. The tableau still uses the
  row iteration (`ppml_reference_partial()`) because residuals on rows
  without weight depend on the solution picked.
- **ReLU.** With two effects the check is not run when nothing is left for it:
  `ppml_simplex_clear()` says no certificate can hold a regressor, and
  `ppml_effects_settled()` that the effects alone separate nothing more (every
  level has a positive outcome). With three or more intercept effects, once
  the regressors are clear, `ppml_positive_fe_rank()` can prove full rank on
  the positive rows. It differences within the largest effect against one
  positive row per level and omits one reference level per other effect.
  Full rank modulo two implies a minor with odd determinant, hence full
  real rank. No combination of effects that vanishes on the positives can
  then separate a zero. The check caps the remaining columns at 1,024
  (128 KiB of pivots). Missing levels, dependent columns or running out
  of probes leave the usual checks in place.

  `ppml_relu_screen()` takes one step from one solve of the regressors
  and the indicator and their weighted cross products, and ends the check when
  every fitted value of the zero outcomes lies inside the band that counts as
  zero, with the margin `PPML_RELU_SCREEN_MARGIN` (when the cross products
  cannot tell which regressors count, the step is taken again with an
  orthogonal basis); when it does not pass, the same question is asked, with
  the other effects tied through the cells of the two largest
  (`ppml_effects_settled()`). Otherwise the iteration runs, and each step's
  residual and the certificate's projection come from the coefficient solver
  (`ppml_relu_partial()`), with the row iteration where it does not apply. The
  row iteration stops by the weighted residual, which the zero rows, weighted
  2^-26 of the others, hardly enter: it took a step that had not touched them
  for a step that found nothing, or never settled.

In the million-row, five-effect `cppmlhdfe` case of `benchmarks/profiles.do`
with 12 threads on Apple silicon, the median simplex and ReLU checks took
2.1 and 0.9 ms, respectively, against 6.35 and 8.45 ms with the full
screens. Some projection setup then moves to the starting values.
`tests/stata/shared/hdfe/panel_screens.do` covers a design in which
three effects jointly separate rows even though every pair is connected.

`tests/stata/commands/cppmlhdfe/separation.do` has the cases: panels of few
moves, three effects that separate what no two do, and a 20,000-row panel of
five effects where the pairs give 161 rows and the iteration 28 more in 8 steps,
each with a certificate that `reghdfe` confirms, and where the iteration on the
rows (and `ppmlhdfe`'s) stops at its 100 steps and keeps all 189.
`tests/c/estimators/ppml_pair_separation.c` checks the pairs against a search
written independently, on 4,000 random designs.

With few columns `ppml_reference_partial()` runs the loops over the rows in
parallel instead of one column per thread, with the same sums in the same order.

### The iteration loop

From the collinearity check before the loop to the end of the fit the factors
stay fixed and only the weights change, so all projections share one plan
(`ppml_partial_kept()`, `hdfe_coef_plan`). Do not change the level arrays in
place while the plan is kept. The first iteration reuses the regressors that the
collinearity check projected with the same weights, and projects only the
working variable (`x_partialled_tol`).

Only the row iteration reads the factors' weighted level counts. They are summed
when a projection on the rows is about to run or the loop ends
(`ppml_projection.counts_stale`), not after every weight update.

An update takes two passes over the rows. `ppml_irls_step_eta()` forms the
linear predictor in blocks of 4,096 rows. With two regressors and no
offset it adds both terms and the working residual in one vectorizable
loop. Only blocks with a predictor above 709 need a second check for
overflow of the exponential. `ppml_irls_step_means()` computes 256
exponentials at a time, then updates eta, its largest change and the
weights. A separate loop uses the original 2 KiB of means for the deviance,
before the floor applied to the weights. The compensated deviance sum and the weight sum still
follow row order within the same 32,768-row blocks. With `separation(mu)`, which
can take rows out of the fit in between, and in the bootstrap replicates,
`ppml_irls_step_weights()` forms the weights in a pass of its own. Each pass
keeps the arithmetic and summation order of a separate loop per quantity. After
changing them, compare `e(b)`, `e(V)`, `e(ll)` and the iteration counts with the
previous build to 15 digits, not within a tolerance.

For the final refit, `ppml_fixed_effect_part()` saves the loop's predictor
as it forms the fixed effects. If the refit worsens the deviance the fit
can still recover the saved predictor. `ppml_means_deviance()` computes
the final exponentials in the same groups of 256. Each worker sums the
deviance using the raw means before storing the floored means. Workers
take blocks as they become free and the fit combines them in block order.

`verbose` shows the plugin's time by step, from the scalars
`_cppmlhdfe_time_*`. In the million-row, five-effect case of
`benchmarks/profiles.do` in period order on Apple silicon with 12 threads,
median update and deviance time across the iterations fell from 13.80 to
11.55 ms. The final projection and solve, including the refit and final
deviance, fell from 8.50 to 7.90 ms. Weighted projections took 18.25 ms.
The working variable converged before both regressors in five iterations,
so 13 of the 25 conjugate-gradient sweeps could omit its column.
The eliminated effect has 200 rows per level,
so the solver can gather weights and sum levels together.

## Quantile regression: cqreg

A numeric weight variable is read directly after sample selection. Its
sum stays in observation order. Large weighted order statistics can use the
shared numeric index sort. A small probe checks for ties with unequal
weights or opposite signed zeros. The full ordered pass checks them again
and uses the original pair sort if needed, preserving the accumulation at
quantile boundaries. For the unweighted median the response transformation
has already centered the data at the desired order statistic.

For the response median, median absolute deviation, unweighted sample
quantile, kernel quartiles and residual cutoffs, `cqreg_select_copy` narrows
the search from 16,384 values onward. A systematic sample of 1,024 values suggests
an interval extending 48 sample ranks beyond each requested boundary.
The solver counts all values below the interval and keeps all values in
it, including ties. It selects the exact ranks within that interval if
the counts cover them. Otherwise it selects from the full input. For the
kernel bandwidth, an integer percentile position still requires the mean
of the two adjacent order statistics. The residual density method selects
in place from its copy of the nonbasis residuals.

`cqreg_fn.c` uses the Frisch-Newton interior-point method. When both auxiliary
quantiles for the sparsity estimate need full solves, two threads fit them
side by side for up to 100,000 observations or with a two-thread limit. Larger
problems with more threads run the fits in sequence so each can use the full
team. With one thread all solves run in sequence.

Preprocessing saves the full residual vector from the last successful
sign check. Crossover can start from those residuals and only recomputes
them if the accepted coefficients differ bit for bit from the starting
coefficients. Both auxiliary fits use the final residuals from the
main fit, in the solver's weighted units, to select their initial bands.
Rows tied at a cutoff stay in the band. The sums outside it keep observation
order. A fit starting from supplied coefficients needs only the diagonal of
`X'X` for regularization. It skips the least-squares solve.

Two threads can fit the bands together when N is at most 1,250,000
(a nominal band of 100,000 rows) and N times K is at most 6,500,000,
including the constant. In `benchmarks/cqreg.do` on Apple silicon,
pairing the fits at 500,000 observations reduced the three-regressor
median regression from 84 to 74 ms. With twelve regressors at one million
observations the fits were faster in sequence, 194 versus 205 ms.

On builds without the NEON kernels and Accelerate (Windows and Linux x86-64) an
iteration runs as six fused passes over the rows (`fuse_*`). The solver is
limited by memory bandwidth, so each pass covers everything between two
whole-sample results for one cache-sized block of rows, and recomputes
short-lived values from arrays it already reads. Rows are split into chunks that
depend only on N and K, and the chunk sums are added in order.

NEON builds, the restart and the QR retry compute directions and step bounds
in blocks of 2,048 observations. NEON checks each pair of directions before
storing it. Only the two minimum step lengths are combined across blocks.
The centering and duality-gap sums keep their original order. The divisions
by the primal slacks run with the independent rows of the corrector
right-hand side. The solver obtains `ds` by negating `dx` and reconstructs
`xi` from the two reciprocals already used by the corrector. This saves
two N-element vectors per solver. From 32,768 observations the corrector
rows, direction blocks and groups of four columns of the `X'DX` triangle
can run in parallel. One task alongside the triangle computes the entire
predictor right-hand side with the same BLAS call as in the serial path.
Scaling forms the predictor right-hand side in the same pass and runs
in parallel from 65,536 observations.

Crossover selects the K smallest absolute residuals. It caches the position
of the first minimum in each block of 256 observations and rescans only the
blocks affected by a swap. NEON finds the minimum value and then scans
in row order for its first occurrence. This preserves the basis in a tie.

In `benchmarks/cqreg.do` the three-regressor median regression took
14 ms at 20,000 observations, 32 ms at 50,000 and 54 ms at 100,000 on
Apple silicon. At 200,000 observations the two auxiliary fits use
preprocessing and the command took 43.5 ms. At one million observations
all three fits use preprocessing and the command took 108 ms. These are
medians of eight calls after warm-up with other workloads running.

A fit that does not converge is tried again with QR and then restarted from a
point inside the feasible region with other steps (`cqreg_fn_solve` says why).
The restart serves tail quantiles of heavy-tailed responses, where the plain
iteration can need more than the 200 iterations of the default `maxiter()`. It
runs last, so a fit that converges without it keeps its result bit for bit.

After changing a pass, build with `CQREG_FUSE_ONE_CHUNK` (or use fewer than 8,192
observations) and compare the result bit for bit with the loop-by-loop code: with
one chunk every sum is formed as those loops form it.

## Linear regression: cregress

`cregress` reproduces `regress` and, with one absorbed variable, `areg`:
results, omitted variables, notes and display. It has its own engine, which
follows those commands' collinearity rules, degrees of freedom and treatment of
weights.

| File | Contents |
|------|----------|
| `build/cregress.ado` | Routes, sample, factor variables, `e()`, display. Its header documents the plugin's variable list, matrices and scalars. |
| `build/cregress_p.ado` | `predict` and `estat`. `xb`, `stdp`, residuals and scores come from the stored results; other statistics refit the model with `regress` on `e(sample)` and put `cregress`'s results back. |
| `src/cregress/cregress_impl.c` | The plugin calls, the load, the fit and its results |
| `src/cregress/cregress_cross.{h,c}` | Compensated column sums and cross products |
| `src/cregress/cregress_factor.{h,c}` | Designs whose `i.f` indicators are taken by level instead of formed as columns |
| `src/cregress/cregress_cluster.{h,c}` | Group sums and the clustered middle matrix |

### Requests that run another command

| Request | Runs |
|---------|------|
| `compat(regress)`; `vce(hac ...)`; `vce(hc2 clustvar)` and `vce(hc3 clustvar)`, also with `dfadjust`; more than 8 cluster variables; `dfci`, `dfpvalues` or `clustertable` without several cluster variables; more than 2,147,483,647 observations | `regress`, or `areg` with `absorb()` |
| `vce(hc2)` or `vce(hc3)` with one absorbed variable | `areg` |
| `noconstant` without regressors | `regress` |
| `absorb()` with several variables, interactions or suboptions | `creghdfe` |
| `vce(bootstrap)`, `vce(jackknife)` | Stata's prefix, which runs `cregress` on each replicate |

All but the last print a note. A fit by `regress` or `areg` keeps that command's
`e(cmd)` and gets the hidden `e(cregress_route)`, which sends a replay to the
same command.

### Plugin calls

| Call | Does | Afterwards |
|------|------|------------|
| `cregress check [fw]` | Says whether a noninteger fweight or an invalid factor value could still stop `regress` | nothing kept |
| `cregress fit` | Fits the model and returns the results | nothing kept |
| `cregress fitstart` | Loads the data, writes the sample marker and leaves the computation running on a thread | phase 1, or finished (`__cregress_started` is 0) |
| `cregress fitfinish` | Waits for that thread and returns the results; needs phase 1 | freed |
| `cregress fitdrop` | Drops a started fit, as any other plugin call does | freed |

### Sample

With numeric names the plugin drops incomplete rows as it loads them
([Missing values](#missing-values), route 1). `__cregress_screen` says what the
marker holds: the finished sample, only `if`, `in`, weights and the by-group, or
nothing yet, in which case the load writes it and applies `mark`'s weight rules.

`i.f` terms can take this route as well. The ado then finds the levels before
incomplete rows are dropped, so the plugin checks that each level still has a row
(`creg_levels_present()`). If one has none, `regress` would name other levels:
the plugin sets `__cregress_levels_lost`, and the ado builds the terms again on
the marker as it now stands.

The previous results are released before the marker is made, because holding them
costs a pass over the data. They stay when the qualifiers, weights or options may
read them, or when `regress` could still refuse the model before it estimates,
which keeps them. That is what `check` is for.

### The fit

1. **Means.** Compensated sums over fixed blocks of rows, or the group sums with
   an absorbed variable.
2. **Design.** Each column less its mean or its group's mean. A variable that no
   other column reads is centered where it was loaded. From three indicators on
   (`CREG_STRUCT_MIN`), a model without `absorb()` keeps them unformed: their
   products are counts and sums by level, one pass per factor.
3. **Cross products.** A fast arrangement first: plain sums over short runs,
   added error-free. The products are formed again with every operation
   error-free when a regressor is omitted or a variance inflation exceeds 1e6
   (`CREG_FAST_VIF`), so that which regressors are omitted rests on precise sums.
4. **Collinearity.** `ctools_invsym()`, which pivots on the largest remaining
   diagonal; with factor variables `ctools_invsym_ordered()`, which omits the
   later of two collinear terms. `regress` does the same.
5. **Coefficients.** One step of iterative refinement when a variance inflation
   exceeds 1e4 (`CREG_REFINE_VIF`). A residual sum of squares of at most 1e-14 of
   the total is a perfect fit (`CREG_RSS_FLOOR`).
6. **Covariance and tests.** OLS, HC1, HC2, HC3 or clusters.

Analytic and probability weights are scaled to sum to N, and so are iweights with
a robust or clustered covariance.

### Clusters

The middle matrix sums over every combination of the cluster variables (up to 8),
with alternating signs and a factor G/(G − 1) for each. The residual degrees of
freedom come from the combination with the fewest clusters. With several
variables, negative eigenvalues of the covariance are set to zero, as `regress`
does (`creg_cluster_psd()`), and the ado prints `regress`'s note.

Clusters are numbered in order of first appearance at every thread count, because
the sums add them in that order: use `creg_level_ids()`, not
`hdfe_remap_levels()`. The header of `cregress_cluster.c` explains how the
groups are summed when they are few, many or mostly single rows. When the clusters
differ from the absorbed variable, `areg` switches to its projection method and
stores other results; `__cregress_projection` selects them.

### Results posted during the fit

`fitstart` and `fitfinish` let the fit run while Stata posts `e(sample)`, which
reads every observation. The ado posts zeros for `e(b)` and `e(V)` and replaces
them with `ereturn repost`. It does so only when nothing the post needs depends on
the fit: no factor variables, no `hascons`, and the previous results already
released. Fits below `CREG_OVERLAP_MIN` loaded values finish in `fitstart`,
because the second call would cost more than it hides.

The started computation reads only its own memory and makes no Stata call, so it
needs none of `ctools_async.h`. After an error or Break between the two calls the
ado clears `e()` and calls `fitdrop`. `$CTOOLS_cregress_fault` (`between`,
`finish`) tests this.

### Factor variables and margins

`margins` checks estimability with the matrix H that `ereturn post, buildfvinfo`
computes from the whole sample, a pass of seconds on large data. The plugin
instead chooses 2,000 spaced rows and the first two rows of every level
(`creg_hrows()`). From Stata 16 on, `_cregress_post` posts on those rows in a
frame and keeps the result only if H drops exactly the columns the fit dropped.
Otherwise H comes from the whole sample, or is left out.

### Tests

`tests/stata/commands/cregress/` compares every stored result with `regress`
(`parity.do`, `multiway.do`) and `areg` (`absorb.do`), the printed output line by
line (`display.do`), refusals and the data and results left by an error
(`errors.do`), prefixes and routes (`prefixes.do`), and `predict`, `estat` and
`margins` (`postestimation.do`). `tests/c/estimators/cregress_cluster.c` checks the
clustered middle matrix against its definition, at several thread counts and with
failed allocations. The `regress` and `areg` comparisons of
`benchmarks/profiles.do` time it.

## Binary outcomes: clogistic and cprobit

`clogistic` and `cprobit` share one engine, `src/binary/binary_model.{h,c}`
(no SPI; `tests/c/estimators/binary_engine.c` runs it alone), and one adapter,
`src/binary/binary_impl.c`; the vector loops are in
`src/binary/binary_kernels.{h,c,inc}`. The ado side is `src/ado/_ctools_binary.ado`,
inlined into both wrappers; they post `e(cmd)` `logit` or `probit`, so
Stata's own `logit_p`, `probit_p`, `logit_estat`, `probit_estat`, `lroc`,
`lsens` and replay serve the results, and `e(ctools_cmd)` names the ctools
command.

The results reproduce `logit` and `probit` to their last digits because the
engine follows `ml`'s path, not only its maximum: `ml` stops some 1e-6
standard errors from the maximum, so a fit converged further agrees only to
about six digits. What the path depends on:

- `_rmcoll`'s checks (the plugin's for plain, `i.`, `ib#.` and `ibn.` terms;
  `_rmcoll` itself, called as `logit` calls it, for other factor-variable
  forms, whose kept terms the plugin then fits with `asis`): the outcome must
  vary; the perfect-prediction rules
  of `_binperfect`, screened over the terms in order (constant terms
  skipped, base levels included), restarting after each; then collinearity
  in order with the constant first, a pivot below 1e-9 of the term's raw
  weighted sum of squares omitting the term (pivots within a factor of four
  of that bound go to Stata).
- The start: `logit(n1/N)` or `invnormal(n1/N)`, less the offset's
  unweighted sum over the weights' sum rounded to an integer.
- The evaluator: observations whose linear prediction is beyond 18 (logit)
  or 6 (probit) on their own side have zero log likelihood, score and
  Hessian weight; the log likelihood is a compensated sum (`ml` takes a
  quad-precision sum: with a plain sum the step search's comparisons differ
  from `ml`'s on about one bootstrap replicate in 25).
- The step: the Newton step; if it lowers the log likelihood, halved up to
  60 times (then no step); otherwise continued by 1/8, 1/4, ... of it while
  the log likelihood rises. A change below 64 machine epsilons of the log
  likelihood counts as none, where `ml` follows its rounding.
- Convergence: `mreldif(b, b_prev) <= tolerance()` or
  `reldif(ll, ll_prev) <= ltolerance()`, and `g H^-1 g' < nrtolerance()`.

A negative Hessian whose relative pivot is below 4e-9 (`ml` calls it not
concave below about 1e-9 and steps otherwise), or a final one below 1e-6
(fewer than seven digits in its inverse), leaves the fit to Stata. The
reference cases are in `tests/stata/commands/clogistic/` and
`tests/stata/commands/cprobit/` (`parity`, `perfect_prediction`,
`display`, which compares the printed output line by line).

The engine leaves out work that cannot change that path. Each shortcut has a
test in `binary_engine.c` that compares it with the plain computation:

- **One pass per step.** Where the search will probably end at the full step
  (judged on 8,192 evenly spaced observations when there are at least 131,072), the
  likelihood, gradient and Hessian are evaluated there together. The log
  likelihood is concave, so the gradient and Hessian bound what the next
  eighth of a step can gain (`bin_no_rise()`); when the bound rules out a
  rise, that evaluation is left out. Negative weights always take the full
  search.
- **The start.** At a constant linear predictor every observation of an
  outcome has the same score and Hessian weight, so the first gradient and
  Hessian come from the cross products of the collinearity check, taken by
  outcome (`bin_start()`). An offset, and `cprobit` with indicators by level,
  evaluate the start as usual.
- **The screen.** A regressor whose values overlap strictly between the two
  outcomes meets no perfect-prediction rule, whatever its other observations
  hold, so its scan stops there (`bin_term_settles()`).
- **Factorization.** Newton steps solve with one blocked Cholesky factor
  (`bin_cholesky()`), which also gives the collinearity pivots, the rank and
  the inverse for the covariance.

The build does not let the compiler reorder floating-point sums, so plain
loops over the observations would run one value at a time.
`binary_kernels.inc` writes them for 2 lanes (NEON, SSE2) and 4 (AVX2, chosen
at run time) with four fixed chains per sum and no fused multiply-add: every
CPU gives the same bits, which the test pins with a hash. The logs of 8
observations are one log of their product unless the product is within 5% of
1, where the logs are taken one by one to keep their digits. With `i.` terms the
ado finds the levels before the plugin drops the observations with missing
values; the plugin checks that each level still has an observation
(`creg_levels_present()`), and the ado builds the terms again if one does not.
The `logit` and `probit` comparisons of `benchmarks/profiles.do` time both
commands.

## Bootstrap for the HDFE estimators

`creghdfe`, `cppmlhdfe` and `civreghdfe` offer a pairs bootstrap of the
coefficients (`vce(bootstrap)`) and of the saved fixed effects
(`fevce(bootstrap)`), and a wild bootstrap of the coefficients
(`wildbootstrap()`). `tests/stata/shared/hdfe/bootstrap_conventions.do` checks the conventions of Stata's
`bootstrap` and of boottest that they follow.

### Where the code lives

| File | Role |
|------|------|
| `src/hdfe/hdfe_boot.{h,c}` | Pairs engine: resampling frame (`hdfe_boot_design`), `draws(fast)` draws, `bsample`'s draw-to-unit mapping, scheduler (`hdfe_boot_run`), accumulators, the `_bs_sum` summary, fixed-effect SEs and percentile bounds |
| `src/hdfe/hdfe_boot_stata.{h,c}` | The SPI side of the pairs engine: a chunk's draws read from the call's variables (`hdfe_boot_read_draws`) and replicate rows stored for `saving()` (`hdfe_boot_store_rows`) |
| `src/hdfe/hdfe_wild.{h,c}` | Wild engine: WCR/WCU kernels (aggregate and projected paths), score bootstrap, enumeration, p-values, test inversion |
| `src/civreghdfe/civreghdfe_wre.{h,c}` | WRE engine for the k-class estimators |
| `src/hdfe/hdfe_fe_recover.{h,c}` | Fixed-effect recovery without the SPI (creghdfe's `savefe` and the creghdfe and civreghdfe replicates) |
| `src/<cmd>/<cmd>_boot.{h,c}` | Per command: the retained model, the replicate fit, the `boot_*` and `wild_*` subcommands |
| `src/ctools_runtime.c` | Phase rules that keep the retained model between plugin calls |
| `src/ado/_ctools_hdfe_boot.ado` | Shared ado helper: `parse`, `level`, `seed`, `uniforms`, `run`, `savefinish`, `wildparse`, `wilddraw`, `wildweights`, `wildclear` |
| `src/ado/_ctools_wild_table.ado` | The wild table of cppmlhdfe and civreghdfe, inlined into both (creghdfe keeps `_creghdfe_wild_table`) |

`hdfe_boot.c`, `hdfe_wild.c` and `civreghdfe_wre.c` take arrays and callbacks
and never call `SF_*`, so native tests compile them alone. All Stata reads and
writes (variables, scalars, matrices, messages) happen on the Stata thread in
`hdfe_boot_stata.c` and the `<cmd>_boot.c` subcommands, before or after the
engine runs. Each fit reaches its `_boot.c` only through retain and release
hooks that the command's dispatcher installs, so harnesses that compile the fit
alone still link.

### Phase protocol

The model is fitted once. The plugin keeps the fit's compact columns, weights,
levels, collinearity flags, b̂ and a frozen copy of the options the replicates
read. Later calls run the replicates on that model:

| Plugin call | Requires | Afterwards |
|-------------|----------|------------|
| `<cmd> full_regression retain` (`civreghdfe`: `iv_regression retain`) | — | phase 1, model kept |
| `boot_chunk first=# count=# total=# ...` | phase 1 | phase 1 |
| `boot_finish ...` | phase 1 | model freed |
| `wild_setup`, `wild_chunk ...` | phase 1 | phase 1 |
| `wild_finish ... [keep]` | phase 1 | freed; `keep` stays in phase 1 for the `fevce()` replicates |
| `boot_release`, or any other call | — | model freed |

- A call that requires phase 1 without it fails with r(198)
  (`ctools_command_begin`). Any nonzero return code frees the model
  (`ctools_command_finish`), and so does the cleanup function listed in
  `ctools_commands.def`.
- Order in the ado: fit with `retain`, then the wild bootstrap if requested,
  then the pairs chunks, then `boot_finish`. Then the ado posts `e()`.
  `wildbootstrap()` and `vce(bootstrap)` exclude each other; `wildbootstrap()`
  and `fevce()` share one session through `wild_finish keep`.
- **Observation count check.** `retain` records `SF_nobs()`, and every later call fails with
  r(459) when it differs. The finish call writes SE variables at the
  observation numbers stored at retain. Between calls, the ado may add
  variables (the helper adds its draw variables) but must not sort, add or drop
  observations. Only the count is checked, so a sort goes undetected.
- **Plugin registration.** Registration is local to each ado file (see
  [Shared ado helpers](ADDING_COMMANDS.md#shared-ado-helpers-and-error-handling)), so
  `_ctools_hdfe_boot run` and each `_<cmd>_bs_release` call `_ctools_load` and
  register `ctools_plugin` themselves. The shared library, and with it the
  retained model, is the same for every caller.
- **Break and failure.** Break takes effect between plugin calls, so between
  chunks. On any error, Break included, the model must be released:
  - creghdfe runs `_creghdfe_impl` inside `capture noisily break`. Its failure
    path rolls back the data (`_ctools_undo` or the snapshot), clears `e()`
    and calls `_creghdfe_bs_release`, which sends `boot_release`.
  - cppmlhdfe and civreghdfe run their `_<cmd>_wild` and `_<cmd>_bootstrap`
    steps under `capture noisily`. On a nonzero `_rc` they call
    `_<cmd>_bs_release` and `_ctools_cleanup`.
  - The helper drops its draw variables before it exits with an error.

### Draws

Stata's generator is the only source of randomness. `seed()` runs `set seed`.
`e(rngstate)` is `c(rngstate)` before the first draw, and the RNG is left
advanced past the draws, as the `bootstrap` prefix leaves it. A fit without a
bootstrap takes no draw.

With neither strata nor resampling clusters the retained row number is
the unit number. A null `stratum_start` represents the one stratum spanning
all rows. This skips the unit sort and leaves frequency expansion and
the sequence of draws unchanged.

- **`draws(fast)`**. `_ctools_hdfe_boot seed, fast` takes two
  `runiform()` values as 31-bit halves, which `boot_chunk` receives as
  `seedhi=`/`seedlo=` at `first=0`. Replicate r seeds its own generator from
  the master seed and r (`hdfe_boot_draw_fast`) and draws the strata in order:
  n units with replacement per stratum. For observation resampling with
  fweights (`unit_freq`), it draws Multinomial(F, fw/F) by conditional
  binomials. The draws do not depend on threads or chunking, and they are not
  `bsample`'s.
- **`draws(stata)`** (default) reproduces `bsample` as the prefix calls it. Per chunk,
  `_ctools_hdfe_boot uniforms` draws in Mata, for each replicate, U uniforms
  for the draws and then U for the tie-breaks, and packs them into temporary
  double variables, which later chunks use again. Value q is in variable
  `floor(q/_N)+1`, observation `mod(q,_N)+1`. `boot_chunk ... stata` maps them
  in C (`hdfe_boot_map_stata`).
  - Unit order: strata ascending. Within a stratum, units are rows in data
    order or clusters in ascending value, and a cluster that crosses strata is
    a unit in each. The cluster mapping and the observation mapping differ.
    Draws follow Stata's `int(u*n+1)` rounding.
  - Fweighted rows (observations resampled): the observation mapping runs on
    the fweight-expanded frame in the order `expand` leaves it. Within a
    stratum, the first copy of each row comes first, then each row's further
    copies, row by row. U (scalar `__<cmd>_bs_U`, set at retain) is then Σ fw.
  - `strataobs`: when strata are resampled by observation, the prefix's
    `bsample` draws U extra uniforms in each replicate where `expand` added
    rows, which happens when a stratum drew one of its units twice. Its strata
    sort check fails on `expand`'s unsorted data and it redraws an order; the
    extra draws do not change the sample. So that the final RNG state matches,
    the helper draws and discards the same uniforms in those replicates. It
    finds those replicates from the strata of two or more units that the
    plugin saves at retain (`hdfe_boot_save_dup_strata`: scalars
    `__<cmd>_bs_dupK`, `__<cmd>_bs_dupo#`, `__<cmd>_bs_dupn#`). With more than
    64 such strata, a replicate without a repeated draw has probability below
    2^-64, so the extras are always taken. The wrappers pass `strataobs` when
    `strata()` is given without `cluster()`.
  - A chunk holds at most about 1,000 variables and about 2^26 values
    (512 MB) of uniforms, but always at least one replicate. When one
    replicate needs more variables than 1,000, or than the dataset has room
    for, the command stops with r(900).
- **`_bsdraws(varlist)`** (hidden, for validation) takes one variable of
  multiplicities per replicate, constant within a unit. With fweighted rows, a
  row's value is the number of its observations drawn. `r(draws)` is then
  `supplied`, and `hdfe_boot_read_draws` checks the values (r(198)).

The workers receive the same `unit_mult` array from every source.

### Replicate fits

Each command implements `hdfe_boot_model_ops`:

- `fit(model, ws, unit_mult, out)` runs on a worker thread. It must not call
  the SPI, print or write globals. All of its inputs come from the retained
  model.
  - A statistical failure goes into `out->status` (`COLLINEAR`, `EMPTY`,
    `NOCONV`, `OTHER`) and makes the replicate missing. Returning an error
    code (920) aborts the run.
  - The result must not depend on `out->threads`: use those threads only for
    column parallelism, with each column on one thread.
- `workspace_bytes` sizes a replicate in flight against the memory budget, and
  the optional `thread_bytes` sizes each extra thread. The three commands
  allocate their scratch inside `fit()`.

A replicate:

1. Keeps the drawn rows and weighs each by its multiplicity times the user's
   weight. When fweighted rows are resampled through `unit_freq`, the weight is
   the count drawn.
2. Applies the command's singleton rule, and for PPML the separation
   screening, to the drawn data. Each copy counts, as on expanded data (with
   fweights, creghdfe counts copies × fw). cppmlhdfe refits until no separation
   check removes a row, as the full fit does.
3. Builds factors on the full-sample level codes, so its effects map back to
   full-sample levels without renumbering. Heterogeneous slopes are set up on
   the drawn rows as the fit sets them up (`creghdfe_setup_slopes` under the
   replicate weights; in cppmlhdfe the same slope arrays, centered when the
   fit centers them), from the slope variables the retained model keeps.
4. Starts warm. creghdfe and civreghdfe partial the full-sample *partialled*
   columns (M_r(x − Dα̂) = M_r x). cppmlhdfe starts its IRLS from the full
   fit's η̂.
5. Applies the fit's collinearity rules. A pattern of omitted coefficients
   that differs from the full fit's makes the replicate `COLLINEAR`, as in the
   prefix.
6. Estimates. creghdfe runs `creghdfe_ols`. cppmlhdfe runs the IRLS
   (`ppml_irls_loop`). civreghdfe applies `partial()` by FWL, then
   `ivest_fit_core` with the copy-aware S: each drawn copy is an observation,
   and under clustered GMM each drawn copy of a cluster is its own cluster.
7. With `fe`, recovers the replicate's effects (`hdfe_fe_recover`,
   `ppml_fe_minnorm`). A level is estimable when it is drawn and its
   full-sample connected set did not split. The set is over the intercept
   effects jointly, and creghdfe and civreghdfe also check consecutive pairs.
   A slope is estimable where the replicate's slope variable varies (it is
   identified within its level, so the sets concern intercepts only). d is
   the sum of the effects (slopes times their variable) on every row whose
   levels are all estimable. With civreghdfe's `partial()`, the replicate
   keeps the partialled columns' cross products before its FWL step and
   recovers their coefficients, as the fit's savefe does by FWL.

**Scheduling.** `hdfe_boot_run` runs P = `hdfe_boot_parallel()` replicates at
once:

- P = min(threads, budget / slot), with each slot holding a workspace, U ints
  and the outputs. The budget is half of physical memory.
- P < 1 stops the command with r(909) before any replicate runs.
- Replicates are taken dynamically from a window. Threads left over go to each
  replicate's column parallelism within `thread_bytes`, with nested OpenMP
  enabled for the run.
- Results fold into the accumulator in replicate order on the Stata thread,
  so sums do not depend on the schedule.
- Retain saves P as `__<cmd>_bs_par`. The helper sizes chunks as the smallest
  multiple of P of at least 50, at most 400, and at most `c(matsize)` with
  `saving()`.

### Outputs

- `boot_chunk` leaves each replicate's status in `__<cmd>_bs_status`. The
  helper prints `.` for success and `x` for anything else.
- `boot_finish coef` calls `hdfe_boot_summarize`, which follows `_bs_sum`:
  - complete replicates only;
  - V about the replicate mean, or about e(b) with `mse`;
  - `b_bs`, `se`, `bias`, `z0`, and normal, percentile (`_pctile`) and
    bias-corrected intervals;
  - r(2000) with fewer than two complete replicates.

  The ado posts what Stata's `vce(bootstrap)` posts (`_<cmd>_bootstrap_post`):
  e(V) through `_ctools_ebv`, the fit's own VCE as e(V_modelbased), e(b_bs),
  e(reps), e(se), e(bias), e(z0), e(ci_*), e(boot_status) (counts by status),
  e(N_reps), e(N_misreps), e(bs_version), e(exp#), e(rngstate), e(draws),
  e(prefix), the Wald chi2 and e(vce)/e(vcetype). `estat bootstrap` and replay
  then work.
- **Fixed effects.** Welford accumulators (count, mean, M2), updated in
  replicate order, hold each level's effect and, with `dse()`, each row's d.
  The SE is sqrt(M2/(n − 1)) for n ≥ 2. `boot_finish fe` writes the SE
  variables on e(sample) (counts with `nreps`), `__<cmd>_bs_fe_table` and the
  split count.
  `fevce(bootstrap, ci)` keeps every replicate's effects as floats, L × R,
  through `hdfe_boot_acc_keep_fe` at `first=0`. Above the budget the command
  stops with r(909) and a message. The bounds use `_pctile`.
- **`saving()`.**
  1. The helper opens a `postfile` with `_r1 ... _rKb` (double) on a tempfile.
  2. `boot_chunk ... rows` stores the chunk's coefficients in
     `__<cmd>_bs_rows`, missing for failed replicates, and the helper posts
     them.
  3. After e(b) is posted, `_ctools_hdfe_boot savefinish` writes the file in
     the format of `bootstrap`'s `saving()`: one variable per e(b) term
     (zero for omitted and base terms, through `map()`), the prefix's names,
     labels and characteristics, and floats unless `double`. `bstat` reads the
     file.

### Wild bootstrap

| Command | Method | Engine | Work per call |
|---------|--------|--------|---------------|
| creghdfe | WCR, or WCU with `nonull` | `hdfe_wild_setup`/`_run` | `wild_chunk` computes each replicate's five numbers, so t*(b0) is closed-form for any b0 |
| cppmlhdfe | score bootstrap | `hdfe_wild_score_*` | `wild_chunk` stores weights; `wild_finish` runs restricted IRLS fits under H0 and at each inversion point |
| civreghdfe | WRE, or WUE with `nonull` | `civ_wre_*` | `wild_chunk` stores weights (one byte for discrete types); `wild_finish` prepares cross products and evaluates batches of b0 |

- **Paths** (creghdfe and civreghdfe, scalar `__<cmd>_wb_path`):
  - 0, nested: every absorbed effect is nested in the bootstrap clusters.
    Aggregates over the (`vce()` cluster × bootstrap cluster) groups are exact.
  - 1, projected: `fedgp(full)` with an effect that is not nested. A
    `project()` callback partials the perturbed columns on the full sample's
    factors, in batches sized by a quarter of RAM (capped at 2 GB in creghdfe
    and 4 GB in civreghdfe).
  - 2: `fedgp(partialled)`.
  - 3: the projected path forced by the hidden `_projected` on a nested design,
    for validation.
- **Weights.** `wilddraw` draws in Mata exactly as boottest's
  `MakeWildWeights` does: one C × (reps + 1) matrix (two for Webb), first
  column dropped, unit variance. The draws stay in `_ctools_wild_v`.
  `wildweights` packs the 50 replicates of a chunk into temporary double
  variables, and `wildclear` drops the draws.
- **Enumeration.** Rademacher weights with C ln 2 < ln(reps) + 1e-6 (unless
  `noenumerate`) are generated in the plugin in boottest's `count_binary`
  order. The ado draws nothing, so the RNG state is unchanged.
- **Statistics.** The observed statistic is the replicate with every weight 1,
  through the same code, so v = ±1 ties with it exactly. p-values follow
  boottest's `getp` over feasible replicates. A zero se* gives NaN, which is
  counted in e(wb_misreps).
- **Inversion.** creghdfe uses `hdfe_wild_invert` (65-point grid over
  ±2z·se, widened by doubling to 1000·se, bisection to 1e-6·se). cppmlhdfe
  and civreghdfe use `hdfe_wild_invert_batch`, which evaluates points side by
  side and warm-starts chains. Bounds are the exact crossings (boottest stops
  within one replicate step). Open, disjoint and empty sets go to
  `__<cmd>_wb_cistat`. cppmlhdfe computes intervals only with `ci`.

### Validation

Each bootstrap test compares the commands with an independent reference on
the same draws:

| Test under `tests/stata/` | Reference |
|------|-----------|
| `shared/hdfe/bootstrap_conventions` | Stata only: the Mata `bsample` emulation and the prefix's conventions |
| `shared/hdfe/bootstrap_user_variables` | user variables with names like the internal ones keep their values, labels and characteristics |
| `shared/hdfe/bootstrap_helpers` | `_ctools_hdfe_boot` parsing, seeds, and uniforms that reproduce `bsample` and its final RNG state |
| `commands/creghdfe/bootstrap`, `commands/cppmlhdfe/bootstrap` | `bootstrap _b:` around reghdfe or cppmlhdfe with `draws(stata)` and the same seed: summaries, N_reps, N_misreps, final RNG state |
| `commands/civreghdfe/bootstrap` | ivreghdfe on each replicate's expanded data (ivreghdfe cannot run under the prefix), with copy ids for clustered GMM2S |
| `commands/*/bootstrap_fixed_effects` | the command or reghdfe with `absorb(fe=...)` on each expanded replicate |
| `shared/hdfe/wild_bootstrap_draws` | boottest's per-replicate statistics and p-value from the `wilddraw` weights, for every weight type and enumeration |
| `commands/*/wild_bootstrap` | boottest 4.5.5 p-values (after reghdfe/areg, after poisson with dummies, after ivreg2 with dummies), bounds through boottest's p just inside and outside, and Mata oracles where boottest cannot run |
| `commands/civreghdfe/savefe` | reghdfe and ivreghdfe saved effects |
| `shared/hdfe/bootstrap_options` | `saving()` against the prefix's file and `bstat`; strata and fweighted `draws(stata)` against the prefix (and the RNG state); `_bsdraws()`; `ci` bounds against reghdfe, ppmlhdfe and civreghdfe on the same draws; slopes against reghdfe and ppmlhdfe, and the wild bootstrap against the slopes as regressors; civreghdfe `partial()` against the model without it |

`tests/stata/lib/bootstrap_reference.do` holds the oracles:

- `bsref_draws`: the prefix's draws, through `_bsref_obs` and `_bsref_clust`;
- `_bsref_wild_t` and `_bsref_wild_t2`: replicate-by-replicate WCR;
- `_bsref_wre_t`: the Mata WRE;
- `_bsref_packed`: reads the packed variables.

To run one, use `pytest tests/stata/commands/creghdfe/bootstrap.do`. Without
pytest, from the repository root in Stata, run
`do "tests/stata/commands/creghdfe/bootstrap.do"`.
`validate_setup.do` puts `build/`, `src/ado/` and the folder named by the
environment variable `CTOOLS_TEST_PLUGIN_DIR` on the adopath.
The references need reghdfe, ppmlhdfe, ivreghdfe, ivreg2 and boottest.

Native tests in `tests/c/hdfe/boot_engine.c` and `wild_engine.c` run through
`tests/c/hdfe/test_hdfe.py`:

- `test_bootstrap_engine_native`:
  - `bsample` fixtures generated by Stata for four designs;
  - `draws(fast)` properties and binomial moments;
  - a toy model through the scheduler, invariant to chunks and threads, with
    supplied draws, casewise drops and return codes 198, 909 and 2000;
  - percentiles.
- `test_wild_engine_native`:
  - t* against a dense computation on both paths;
  - determinism, exact ties and enumeration order;
  - inversion and the score kernel.

Both also run with OpenMP outside Windows.

### Adding the bootstrap to another estimator

1. Split the fit so that the coefficient step runs on in-memory arrays without
   the SPI, with options read into a struct on the Stata thread. Check that
   every `e()` result is bit for bit the same before and after the change.
2. Write `<cmd>_boot.{h,c}`:
   - a source struct that the fit hands to the retain hook;
   - a retain function that copies the columns, records `SF_nobs()`, builds
     the frame in `bsample`'s unit order (`unit_freq` for fweighted rows) and
     saves `__<cmd>_bs_U`, `_S` and `_par`;
   - the hooks, installed from the dispatcher, with release called from the
     command's cleanup function.
3. Implement `hdfe_boot_model_ops` under the worker rules above, with statuses
   for failed replicates.
4. Add `boot_chunk`, `boot_finish` and `boot_release` (and `wild_*`). Each
   starts with the nobs check and uses `hdfe_boot_read_draws` and
   `hdfe_boot_store_rows`. Name the matrices `__<cmd>_bs_*` so that
   `_ctools_hdfe_boot run` finds them.
5. Add the command's phase rules to `ctools_command_begin`.
6. In the ado:
   - parse with `_ctools_hdfe_boot parse`;
   - mark out and number the cluster and strata variables (`_ctools_hdfe_vce`,
     `_ctools_group`);
   - add `retain`;
   - call `_ctools_hdfe_boot run, cmd(<cmd>)`, with `strataobs` when it
     applies;
   - size the result matrices and call `boot_finish`;
   - post `e()` as `_creghdfe_bootstrap_post` does and call `savefinish`;
   - release the model in the wrapper's failure path.
7. Add a `bootstrap_reference.do` case against the prefix or an expanded-data
   oracle with `draws(stata)`. Update the seeds check, option evidence, help
   files and command pages. When the plugin's argument format changes, change
   the protocol in `config/release.json`.
