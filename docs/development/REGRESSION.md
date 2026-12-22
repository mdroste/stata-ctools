# Regression and bootstrap internals

[Developer guide](README.md) · [Style](STYLE.md)

- [OLS and Regression Functions](#ols-and-regression-functions)
- [Binary outcomes: clogistic and cprobit](#binary-outcomes-clogistic-and-cprobit)
- [Bootstrap for the HDFE estimators](#bootstrap-for-the-hdfe-estimators)

## OLS and Regression Functions

### Linear Algebra (`ctools_ols.h`)

```c
// Cholesky decomposition: A = L * L' (in-place, returns L in lower triangle)
ST_int ctools_cholesky(ST_double *A, ST_int n);

// Matrix inversion via Cholesky
ST_int ctools_invert_from_cholesky(const ST_double *L, ST_int n, ST_double *inv);

// Solve Ax = b
ST_int ctools_solve_cholesky(const ST_double *A, const ST_double *b, ST_int n, ST_double *x);

// Compensated and fast double-precision dot products
ST_double kahan_dot(const ST_double *x, const ST_double *y, ST_int N);
ST_double fast_dot(const ST_double *x, const ST_double *y, ST_int N);

// Double-double accumulation of sums of squares
ST_double dd_sum_sq(const ST_double *x, ST_int N);
ST_double dd_sum_sq_weighted(const ST_double *x, const ST_double *w, ST_int N);

// Compute X'X and X'y (Kahan-compensated)
void compute_xtx_xty(const ST_double *data, ST_int N, ST_int K,
                      ST_double *xtx, ST_double *xty);
void compute_xtx_xty_weighted(const ST_double *data, const ST_double *weights,
                               ST_int weight_type, ST_int N, ST_int K,
                               ST_double *xtx, ST_double *xty);

// Collinearity detection via modified Cholesky
ST_int detect_collinearity(const ST_double *xx, ST_int K,
                           ST_int *is_collinear, ST_int verbose);

// The same screen on an equilibrated copy: variables flagged on entry are
// excluded (zero rows/columns) and stay flagged
ST_int detect_collinearity_scaled(ST_double *xx, ST_int K, ST_int *is_collinear, ST_int verbose);

// (K+1)x(K+1) inverse of [X, 1]'W[X, 1] from that of the mean-centred X
void ctools_inverse_add_constant(const ST_double *inv, ST_int K, const ST_double *means,
                                 ST_double sum_w, ST_double *out);

// Double-double sum((w[i] * x[i]) * y[i]); w == NULL means unit weights
dd_real dd_dot_weighted(const ST_double *x, const ST_double *y, const ST_double *w, ST_int N);

// The same sums for n right-hand vectors, four interleaved per pass
void dd_dot_weighted_multi(const ST_double *x, const ST_double *const *ys, ST_int n,
                           const ST_double *w, ST_int N, dd_real *out);
```

### Matrix Operations (`ctools_matrix.h`)

```c
// C = A' * B  (A: N x K1, B: N x K2, C: K1 x K2)
void ctools_matmul_atb(const ST_double *A, const ST_double *B,
                       ST_int N, ST_int K1, ST_int K2, ST_double *C);

// C = A * B  (A: K1 x K2, B: K2 x K3, C: K1 x K3)
void ctools_matmul_ab(const ST_double *A, const ST_double *B,
                      ST_int K1, ST_int K2, ST_int K3, ST_double *C);

// C = A' * A  (upper triangle computed in parallel, then mirrored; identical
// to ctools_matmul_atb(A, A, ...))
void ctools_matmul_ata(const ST_double *A, ST_int N, ST_int K, ST_double *C);

// y += X * b and C = X * B for a tall N x K column-major X: every output
// element accumulates over the K columns in order (plain double arithmetic),
// as a per-row loop would; rows run in cache-sized blocks, in parallel
void ctools_matvec_add(const ST_double *X, ST_int N, ST_int K, const ST_double *b, ST_double *y);
void ctools_matmul_xb(const ST_double *X, ST_int N, ST_int K, const ST_double *B, ST_int M,
                      ST_double *C);

// C = A' * diag(w) * B  (weighted)
void ctools_matmul_atdb(const ST_double *A, const ST_double *B, const ST_double *w,
                        ST_int N, ST_int K1, ST_int K2, ST_double *C);

// Eigenvalues and orthonormal eigenvectors (rows of U) of a symmetric matrix:
// Householder reduction and implicit QL, parallel for large n, the same bits at
// every thread count. Errors are of the order of the rounding of A's largest
// elements: refine small eigenvalues where they matter (creg_cluster_psd())
ST_retcode ctools_sym_eigen(const ST_double *A, ST_int n, ST_double *lambda, ST_double *U);
```

### Sandwich VCE (`ctools_matrix.h`)

```c
// Data bundle for VCE computation
typedef struct {
    const ST_double *X_eff;   // Effective regressors (X for OLS, P_Z*X for IV)
    const ST_double *D;       // Bread: (X'X)^-1 or (XkX)^-1
    const ST_double *resid;   // Residuals
    const ST_double *weights; // NULL if unweighted
    ST_int weight_type;       // 0=none, 1=aweight, 2=fweight, 3=pweight
    ST_int N, K;
    ST_int normalize_weights; // 1=normalize aw/pw (OLS), 0=raw (IV)
} ctools_vce_data;

ST_retcode ctools_vce_robust(const ctools_vce_data *d, ST_double dof_adj, ST_double *V);
ST_retcode ctools_vce_cluster(const ctools_vce_data *d, const ST_int *cluster_ids,
                        ST_int num_clusters, ST_double dof_adj, ST_double *V);
```

### HDFE Utilities (`ctools_hdfe_utils.h`)

```c
// FE factor and caller-owned HDFE state
typedef struct { ST_int num_levels, max_level; ST_int *levels; ... } FE_Factor;
typedef struct { ST_int G, N, K; FE_Factor *factors; ... } HDFE_State;

// Singleton detection: peels to the fixed point (cascading chains included);
// with fweights a level is a singleton only when its total fweight is 1
ST_int ctools_remove_singletons(ST_int **fe_levels, ST_int G, ST_int N,
                                 ST_int *mask, const ST_double *fweights, ST_int verbose);

// Cluster/FE remapping to contiguous indices
ST_int ctools_remap_cluster_ids(ST_int *cluster_ids, ST_int N, ST_int *num_clusters);

// Dense 0-based ids in order of first appearance, for integer codes and for
// (a[i], b[i]) pairs (multiway clustering). Uses a table over the code range
// when it is narrow, a sort otherwise; O(N) memory.
ST_int ctools_dense_cluster_ids(const ST_int *codes, ST_int N, ST_int *ids, ST_int *num_groups);
// ... and numbered in ascending code order (egen group() minus one)
ST_int ctools_dense_cluster_ids_sorted(const ST_int *codes, ST_int N, ST_int *ids,
                                       ST_int *num_groups);
ST_int ctools_intersect_cluster_ids(const ST_int *a, const ST_int *b, ST_int N,
                                    ST_int *ids, ST_int *num_groups);
// ... and numbered in ascending (a, b) order
ST_int ctools_intersect_cluster_ids_sorted(const ST_int *a, const ST_int *b, ST_int N,
                                           ST_int *ids, ST_int *num_groups);

// Connected components (for mobility groups / DOF)
ST_int ctools_count_connected_components(const ST_int *fe1_levels, const ST_int *fe2_levels,
                                          ST_int N, ST_int num_levels1, ST_int num_levels2);

// FE nesting check
ST_int ctools_fe_nested_in_cluster(const ST_int *fe_levels, ST_int num_fe_levels,
                                    const ST_int *cluster_ids, ST_int N);

// DOF calculation from the first pair of effects
// (dof_adjust_type: 0=all, 1=none, 2=firstpair, 3=pairwise)
ST_int ctools_compute_hdfe_dof(const FE_Factor *factors, ST_int G, ST_int N,
                                ST_int dof_adjust_type, ST_int *df_a, ST_int *mobility_groups);

// Redundant intercept coefficients per effect, as reghdfe counts them
ST_int ctools_hdfe_redundant_intercepts(const FE_Factor *factors, ST_int G, ST_int N,
                                         const ST_int *nested, ST_int flags, ST_int *redundant);

// Allocate CG solver buffers
ST_int ctools_hdfe_alloc_buffers(HDFE_State *state, ST_int alloc_proj, ST_int max_columns);

// Cleanup
void ctools_hdfe_state_cleanup(HDFE_State *state);
```

### Parallel loops and reproducibility

Parallel regression code assigns independent outputs to different threads and
adds the terms of each sum in a fixed order. This applies to column cross
products, the middle matrix of sandwich covariance estimators, double-double
normal equations and PPML projection. Element-wise updates can divide rows
into blocks. Keeping each sum on one thread makes the result independent of
thread count and scheduling.

Fixed-effect group sums, deviance and residual sums of squares stay on one
thread when splitting them would change the order of addition. Preserve this
rule in new code and compare `e()` results bit for bit before and after the change.

Declare every index and accumulator of a parallel loop inside the loop. A
variable declared at function scope is shared by all threads: an inner
`for (k = ...)` over such a `k` races, and once the body calls a function the
index can be reloaded from memory and run past the end of an array.

`cbinscatter` and `cqreg` follow the same rule: `cbinscatter` demeans one
variable per thread and builds its normal equations with
`cbinscatter_normal_equations()` (`cbinscatter_resid.h`); `cqreg`'s `X'DX`
functions preserve the sequential grouping of arithmetic operations and assign
one row of the triangular matrix to each thread. `cqreg` solves its two auxiliary quantiles side by
side only for small samples, because a `parallel sections` region turns the
loops inside each solve serial.

On builds without the NEON kernels and Accelerate (Windows and Linux x86-64),
the Frisch-Newton iteration runs as six fused passes over the rows (`fuse_*` in
`cqreg_fn.c`); the QR retry and the NEON builds keep one loop per formula.
After changing a pass, build with `CQREG_FUSE_ONE_CHUNK` (or use N below
8,192) and compare the result bit for bit with the loop-by-loop code: with one
chunk every sum is formed as the loops form it.

The solver is memory-bound. Each pass covers everything between two
whole-sample results (the normal equations, a step length, the centering sum)
for one cache-sized block of rows, and recomputes short-lived values (`r`,
`ds`, `q*r`, `X*dy`, `1/x`, `1/s`) from the arrays it already reads. This cuts
the N-vector reads and writes per iteration from about 150 to about 70 at
K = 4. Rows are split into chunks that depend only on N and K; each chunk adds
its terms in row order from zero and the chunk sums are added in chunk order,
so the result does not depend on the thread count.

### HDFE Estimation Sample (`hdfe/hdfe_sample.h`)

`creghdfe`, `civreghdfe` and `cppmlhdfe` build their `HDFE_State` factors
through the same two functions; row selection (singletons, PPML separation)
stays with each estimator.

```c
// Raw FE columns -> 1-based levels with counts, one factor per thread
ST_retcode hdfe_load_factors(HDFE_LoadedFactor *factors, ST_int G,
                             const ST_double *const *values, ST_int N);

// S->factors on the kept rows: surviving levels renumbered 1..num_levels in
// order of first appearance, counts, and weighted counts in row order
ST_retcode hdfe_build_factors(HDFE_State *S, ST_int G, ST_int *const *levels,
                              const ST_int *level_max, ST_int N_in, const ST_int *keep,
                              ST_int N, const ST_double *weights, ST_int weighted);

// Copy the kept rows of K columns (column-major, row order preserved)
void hdfe_compact_columns(const ST_double *src, ST_int N_in, ST_int K, const ST_int *keep,
                          ST_double *dst, ST_int N);
```

**Missing-value screening.** In plain numeric, unweighted models the ado
leaves missing-value screening to the plugin. OLS and PPML scan the loaded
inputs before remapping the fixed effects, in 4,096-row blocks: an all-valid
sample needs one flag per block and no compaction. Rows with a missing value
(numeric or extended missing, or NaN) lose their private sample marker before
singleton and separation decisions, and the columns and observation map are
compacted in row order, in parallel across columns only (parallel in-place
writes across row blocks could overwrite another worker's input). OLS reports
this as `Missing screening` in its timing table. Large samples use the
command's default thread budget even when the model has fewer variables than
threads; `threads(1)` runs it serially. IV keeps its own parallel screening.

Weighted and factor-variable models screen in an earlier native streaming pass,
after Stata has evaluated and checked the weights and excluded zero or missing
ones, so invalid-weight errors, weight expressions that use previous estimates,
and the observations that choose factor levels and base categories do not
change. That pass uses bounded per-thread buffers, updates only the private
sample marker (no second copy of the data, no full row mask), also screens
base and omitted factor inputs, and counts toward the Stata setup time. String,
interacted and sloped absorbed effects and PPML offsets and exposures keep
their own checks after it. IV keeps its original preparation and its explicit
row count for weighted `e(N_full)`. Time-series terms, the bootstraps,
`individual()`/`group()` models and IV options that need earlier sample
preparation keep the ado's screening. Separate plugin capabilities keep older
plugins working, including those that support only the scan after loading.

The wrappers create constant byte outputs with `mark`, and selected
missing-valued outputs with Mata's `st_addvar()`, whose missing fill must stay:
skipping it would leave excluded rows undefined. Clock laps reuse the
registered clock plugin; estimator loading still checks the plugin's identity
and protocol.

---

## Binary outcomes: clogistic and cprobit

`clogistic` and `cprobit` share one engine, `src/binary/binary_model.{h,c}`
(no SPI; `tests/c/estimators/binary_engine.c` runs it alone), and one adapter,
`src/binary/binary_impl.c`. The ado side is `src/ado/_ctools_binary.ado`,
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

---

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
| `src/ado/_ctools_hdfe_boot.ado` | Shared ado helper: `parse`, `seed`, `uniforms`, `run`, `savefinish`, `wildparse`, `wilddraw`, `wildweights`, `wildclear` |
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
  for the draws and then U for the tie-breaks, and packs them into double
  variables `__ctools_bsu1, ...`. Value q is in variable `floor(q/_N)+1`,
  observation `mod(q,_N)+1`. `boot_chunk ... stata` maps them in C
  (`hdfe_boot_map_stata`).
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
    (512 MB) of uniforms, but always at least one replicate; when one
    replicate needs more than 1,000 variables, the command stops with
    r(900).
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
   fweights, creghdfe counts copies × fw). cppmlhdfe refits after a separation
   check removes rows, at most 10 passes.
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
- Retain saves P as `__<cmd>_bs_par`. The helper sizes chunks as the multiple
  of P nearest 50, at most 400, and at most `c(matsize)` with `saving()`.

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
  `wildweights` packs 50 replicates per chunk into `__ctools_wbv#`, and
  `wildclear` drops the draws.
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
`validate_setup.do` puts `build/` and `$CTOOLS_TEST_PLUGIN_DIR` on the adopath.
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
