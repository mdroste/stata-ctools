# Adding and maintaining commands

[Developer guide](README.md) · [Style](STYLE.md)

- [Adding a New Command](#adding-a-new-command)
- [Quick Reference](#quick-reference)
- [Shared ado helpers and error handling](#shared-ado-helpers-and-error-handling)
- [Maintaining shared code](#maintaining-shared-code)

## Adding a New Command

### 1. Create Implementation Files

```
src/newcmd/
  newcmd_impl.c
  newcmd_impl.h
```

### 2. Implement Main Entry Point

```c
// newcmd_impl.h
#ifndef NEWCMD_IMPL_H
#define NEWCMD_IMPL_H
#include "stplugin.h"
ST_retcode newcmd_main(const char *args);
#endif

// newcmd_impl.c
#include "newcmd_impl.h"
#include "ctools_types.h"
#include "ctools_config.h"
#include "ctools_runtime.h"
#include "ctools_parse.h"

ST_retcode newcmd_main(const char *args)
{
    ctools_timer_init();
    CTOOLS_TIMER_START(total);

    int verbose = ctools_parse_bool_option(args, "verbose");

    // Parse arguments
    const char *cursor = args;
    int var_indices[10];
    size_t nvars = 3;
    if (ctools_parse_int_array(var_indices, nvars, &cursor) != 0) {
        ctools_error("newcmd", "Failed to parse variable indices");
        return 198;
    }

    // Load data with if/in filtering
    ctools_filtered_data fd;
    ctools_filtered_data_init(&fd);

    stata_retcode rc = ctools_data_load(&fd, var_indices, nvars, 0, 0,
                                         CTOOLS_LOAD_CHECK_IF);
    if (rc != STATA_OK) {
        ctools_error("newcmd", "Failed to load data");
        ctools_filtered_data_free(&fd);
        return ctools_stata_rc(rc);
    }

    // This example accepts numeric columns only.
    for (size_t k = 0; k < nvars; ++k) {
        if (fd.data.vars[k].type != STATA_TYPE_DOUBLE) {
            ctools_filtered_data_free(&fd);
            return 109;
        }
    }

    // Process... (fd.data.vars[k].data.dbl[i])

    // Store results
    // Map selected rows back to their original Stata observations.
    // This example handles numeric columns; use ctools_store_filtered_str for strings.
    for (size_t k = 0; k < nvars && rc == STATA_OK; ++k) {
        rc = ctools_store_filtered(fd.data.vars[k].data.dbl, fd.data.nobs,
                                   var_indices[k], fd.obs_map);
    }
    ctools_filtered_data_free(&fd);

    if (verbose) {
        CTOOLS_TIMER_END(total);
        ctools_verbose("newcmd", verbose, "Total time: %.3f sec",
                       _timer_total_elapsed);
    }

    return ctools_stata_rc(rc);
}
```

### 3. Connect the command to the plugin

Include the implementation header in `src/ctools_plugin.c` and add a
`CTOOLS_COMMAND` entry to `src/ctools_commands.def`. If the command keeps data
between calls, give it a unique owner value in `ctools_runtime.h` and a cleanup
function that is safe to call more than once. In `ctools_command_begin()`,
define which steps may follow each other. Test invalid sequences and switching
to another command while data are retained.

### 4. Build the new sources

The Makefile uses `scripts/build.mk` to find ctools' C files recursively.
Compiled objects go in `build/obj`, separated by platform, compiler and flags.
The compiler records header and `.inc` dependencies so edits rebuild the affected
objects. Adding or removing a source file relinks the plugin. When nothing has
changed, the build checks the existing plugin's checksum.

A failed compile or link leaves the previous plugin in place.
`scripts/build_plugin.py` applies library-specific flags and include paths only
to the relevant bundled sources. See [build requirements](PLATFORMS.md) before
changing platform flags.

### 5. Add Stata files

Create `build/newcmd.ado` and `build/newcmd.sthlp`, and list every ado, prediction
helper and help file in `build/ctools.pkg`. Set the version in
`config/release.json` and copy it into the package files with
`scripts/sync_release.py`.


---

## Quick Reference

### Common Includes

```c
#include "stplugin.h"        // Stata plugin interface
#include "ctools_types.h"    // Data structures, I/O, sorting
#include "ctools_config.h"   // Aligned alloc, prefetch, constants, thread count
#include "ctools_runtime.h"  // Error reporting, timing, lifecycle cleanup
#include "ctools_parse.h"    // Argument parsing
#include "ctools_threads.h"  // Persistent thread pool
#include "ctools_arena.h"    // Arena allocators
#include "ctools_hash.h"     // Hash tables and label utilities
#include "ctools_ols.h"      // Cholesky, dot products, collinearity
#include "ctools_matrix.h"   // Matrix multiplication, sandwich VCE
#include "ctools_hdfe_utils.h" // FE factors, singletons, DOF
```

### Typical Command Structure

```c
ST_retcode mycmd_main(const char *args)
{
    ctools_timer_init();
    int verbose = ctools_parse_bool_option(args, "verbose");

    // 1. Parse arguments (ctools_parse.h)
    // 2. Load data: ctools_data_load()
    // 3. Process data
    // 4. Store results: ctools_data_store() or ctools_store_filtered()
    // 5. Cleanup: ctools_filtered_data_free()
    // 6. Report timing if verbose

    return 0;
}
```

## Shared ado helpers and error handling

The helpers that several ado files share (`_ctools_load`, `_ctools_group`,
`_ctools_hdfe_vce`, ...) live in `src/ado/`, not in the package: Stata's
`net install` stops with r(640) "package file too long" above 100 files.
`scripts/sync_release.py` (through `scripts/ado_helpers.py`) appends to each ado
file in `build/` the helpers it calls, directly or through another helper,
between `ctools-helpers:begin` and `ctools-helpers:end` markers. There they are
the file's own subprograms, which Stata finds before any other program of the
same name, including a copy an older ctools left in PLUS. Edit the helper in
`src/ado/` and run `scripts/sync_release.py`. In CI, `sync_release.py --check`
rejects a stale copy and `scripts/package_contract.py` rejects a package of
more than 100 files. A helper that only one ado file calls is written in that file.

The three HDFE estimators each carry `_ctools_hdfe_boot`. Mata functions share
a namespace across ado files, so the helper drops its functions before defining
them. Tests that call a helper directly find it in `src/ado`, which
`tests/stata/lib/validate_setup.do` puts on the adopath.

Keep the HDFE programs named in `e(predict)`, `e(estat_cmd)` and `e(footnote)`
in individual ado files. Stata saves their names with the estimates and can
call them in a new session before the estimator has run. A local subprogram
is visible only inside its own ado file.

An ado wrapper prepares a Stata command's arguments, calls the plugin and
returns its results. `_ctools_load` selects the platform's plugin and checks
its identity. Each wrapper registers that plugin itself because Stata keeps
registration local to the calling ado. If the platform file is missing, the
helper may use `ctools.plugin`. If the plugin fails to load, the helper prints
the plugin name, `c(os)`, `c(machine_type)` and the path `findfile` found, then
stops with Stata's return code and message for the failed load. The plugin's `version` call
returns its protocol, an integer that `scripts/sync_release.py` stamps from
`config/release.json` into `src/ctools_version.h` and `src/ado/_ctools_load.ado`,
and so into every ado file's copy of the loader. When
the plugin reports another protocol, or none, the loader stops with r(9) before
the caller changes data or files, and asks the user to reinstall ctools and
restart Stata. Change the protocol in `config/release.json` whenever an ado-to-plugin
argument or result format changes. The `loader` case in
`tests/stata/commands/ctools/loader.do` covers mismatched, missing and damaged plugins.
The loader is not rclass and leaves the caller's `r()` in place; it returns the
plugin file and identity in the caller's locals `__ctools_plugin`,
`__ctools_plugin_version`, `__ctools_plugin_revision` and
`__ctools_plugin_protocol`. A wrapper marks its
`if` straight after `syntax`, before any helper can replace the `r()` or `e()`
results the condition names, and passes that marker to the plugin.

`_ctools_newvars.ado` checks all proposed output names before creating variables.
`_ctools_weight.ado` evaluates weight expressions into temporary variables; each
command chooses its own estimation sample. `cqreg` uses Stata's `qreg_p` for
predictions.

The estimation wrappers (`creghdfe`, `civreghdfe`, `cppmlhdfe`, `cqreg`,
`cbinscatter`) share these private helpers:

| Helper | Purpose |
|--------|---------|
| `_ctools_fvsplit` | Splits an `fvexpand` list into the terms sent to the plugin and the base/omitted placeholders. A term is a placeholder only when every `#`-component carries a `b.` or `o.` marker (`1b.a#2.b` and `0b.foreign#c.weight` are estimated). |
| `_ctools_fvpost` | `ereturn post ..., buildfvinfo` for `cqreg`, `cppmlhdfe` and `creghdfe` without the whole-sample pass `buildfvinfo` makes (about 2 s at 10M rows with a 50-level factor). `_ctools_fvpost_setup` asks the plugin (`ctools_fv_hrows` in `src/ctools_fvinfo.c`) for 2,000 spaced rows and the first two rows of every cell of every factor-variable term; `_ctools_fvpost` posts on those rows in a frame, reposts `e(sample)`, and keeps that post only when H has a zero row exactly for each base or omitted column, the identity on the kept columns and integers elsewhere, which makes it the whole sample's H. Otherwise it posts on the whole sample. |
| `_ctools_fvcross` | The names and columns of terms with interactions for `creghdfe` and `civreghdfe`, without `fvexpand` and `fvrevar` on the data (about 2 s at 5M rows for `i.g##c.x` with six levels). The names depend only on which combinations of the factor variables' values the sample has, so Stata's own `fvexpand` runs in a frame of the rows that `ctools_fv_hrows` picks, and the plugin (`fvlevels make`) fills the products into temporary variables of the caller's. Forms it does not take (`ib(freq).`, time-series operators, an `fvset` base, more than about 5,000 combinations, Stata before 16) and every error leave the caller on Stata's path. |
| `_ctools_ebv` | Builds `e(b)` and `e(V)` in Mata from the plugin's compact results: zeros for placeholders and dropped columns, `o.` names for dropped columns, optional `_cons`. The constant is read from its scalar, never through a local. |
| `_ctools_cleanup` | Drops every scalar and matrix named `__<command>_*` or `_<command>_*`. Each wrapper calls it on entry, after a plugin error and on exit. |
| `_ctools_home` | Sets a caller's local to a file name with a leading `~` read as the home directory (HOME, or USERPROFILE on Windows), as Stata's file commands read it. The import and export wrappers call it before the plugin opens the file. |
| `_ctools_lap` | Measures time since the preceding `_ctools_lap` call or the initial `_ctools_clock` call, then restarts the clock. |
| `_ctools_vce` | Classifies a `vce()` string (cluster, robust, unadjusted, ols, iid, bootstrap); which kinds a command accepts stays with the command. |
| `_ctools_hdfe_absorb` | `absorb()` terms of `creghdfe` and `civreghdfe` as reghdfe accepts them (variables, string variables, `i.`, `a#b`): marks out the sample and returns each effect's name, variables and whether `_ctools_group` must number it. With the `slopes` option, also accepts heterogeneous slopes, `##`, and `newvar=` targets; returns slope variables, intercept flags, and targets. `cppmlhdfe` uses its own parser. |
| `_ctools_hdfe_vce` | `vce()` of the three HDFE wrappers: the `_ctools_vce` kind and, for clusters, each dimension's name, variables and grouping flag (`i.`, `a#b`, strings), with the sample marked out. Call it before factor variables are expanded. Accepted kinds, dimension limits and messages stay with each command. |
| `_ctools_hdfe_dof` | `dofadjustments()` with reghdfe's abbreviations: `s(flags)`, `s(methods)` (as `e(dofmethod)`), `creghdfe`'s `s(type)` and `s(clusters)`. |
| `_ctools_hdfe_post` | The reghdfe `e()` fields `creghdfe` and `cppmlhdfe` share: `e(absvars)`, `e(extended_absvars)`, `e(N_hdfe*)`, `e(dof_table)` from the plugin's per-effect scalars, `e(df_a_initial)`, `e(df_a_redundant)`, `e(dofmethod)`, `e(vce)`/`e(vcetype)` and the cluster fields. `civreghdfe` follows ivreghdfe's conventions and posts its own. |
| `_ctools_group` | Group identifiers in place of `egen group()`: the `group` plugin command numbers a varlist's distinct values in sort order (missing keys stay missing), and `label` rebuilds `egen group(, label)`'s value label in Mata from one observation per group. `count` only counts groups. Do not call `egen` from ctools ado files. |

A wrapper that keeps a statistic between plugin calls holds it in a `tempname`
scalar, not a global name.

`partial_out_columns()` returns an error status, convergence status and iteration
count. It has three solvers behind it:

- **Coefficient space** (`src/hdfe/hdfe_coef*.c`, interface in `hdfe_coef.h`):
  two to eight categorical effects without slopes, when `S->maxiter` is at
  least `HDFE_COEF_MIN_MAXITER` (1,000). The effect with the most levels is
  eliminated from its level means; the coefficients of the others solve
  `S b = Dk' W M_B x` by dense Cholesky (1,000 kept levels or fewer, when
  assembling and factoring `S` costs less than the iteration is expected to),
  or by conjugate gradients on the distinct cells for up to 16 columns at
  once. For three or more effects that cost is counted from the distinct kept
  levels that each level of the eliminated effect meets (`hcm_choose()`):
  about 3.5 sweeps' worth is the budget, so firms of 200 rows and 120 kept
  levels are solved directly, and firms of 5 to 200 rows and 620 kept levels
  iterate.
  The diagonal of `S` is the preconditioner (for three or more effects, with
  the constant that the eliminated effect absorbs filled in for each kept
  effect of at most 4,096 levels). Two effects are judged after 20
  iterations, again at 60 and then every time the iterations since have
  doubled: when the rate over the last steps says a column needs more than 60
  more, they go on with an approximate Cholesky factor of the graph
  Laplacian, provided the factor fits what those iterations would cost (at
  most 0.008 entries per cell and iteration saved, and 4 per row). Workers
  who rarely change firm fit and need half the iterations; a sparse graph
  crossed at random fills in to five entries per edge, is declined and
  iterates on (with weights, 6.7 s against 14.7 s with the factor at 10M
  rows). Three or more switch to such a factor of each large kept effect's
  block of `S` (block Jacobi) when the rate over the last of 20 iterations
  says more than 60 are left and a factor fits in what those iterations would
  cost (an effect crossed at random fills in, so it keeps the diagonal);
  otherwise they go on as the diagonal alone would, to the same result.
  With 1,000 kept levels or fewer the same 20 iterations decide whether the
  dense factor of `S` costs less than what is left of the iteration, and it
  is then made after all (firms that meet 3 of 500 occupations took 313
  iterations on the diagonal).
  Three or more sweep the rows grouped by the eliminated effect. When no
  kept effect is binned and the cell tables have at most 65,536 cells in
  all, a row's kept levels are 16-bit cells kept side by side: a table is
  one effect's levels, or the combinations of the levels of several small
  effects (at most 4,096 cells: group by year), so a row reads and adds to
  one entry for all the effects of a table while the unknowns stay the
  effects' coefficients. A kept
  effect with 2^17 levels or more (and the largest others once the rest pass
  2^18 levels) adds its terms through bins by block of levels rather than
  through private copies per chunk, so the additions stay within the cache
  however many levels there are. A column that reaches the rounding of its
  own size before the tolerance is solved
  again from its residuals (at most three rounds).
- **Coefficient space with slopes** (`hdfe_coef_slope.inc`, included by
  `hdfe_coef.c`): at least one heterogeneous slope and one categorical effect
  on 50,000 rows or more, under the same iteration-limit and weight rules. The
  categorical effect with the most levels is eliminated, together with a
  centred slope on its own levels; conjugate gradients with the diagonal of
  `S` solve for the other intercepts and slopes, up to 16 columns at once.
  Each chunk of rows has its own level sums; when those would pass 256 MB with
  fewer than six chunks, the row iteration takes over.
- **Row space** (`hdfe_solver.c`): conjugate gradients on the symmetric
  Kaczmarz sweep, reghdfe's default. It handles slopes on fewer rows or
  through a kept plan (`cppmlhdfe`), more than eight effects, small iteration limits, every call of
  `partial_out_columns_options()`, and weights whose positive values span more
  than `HDFE_COEF_WEIGHT_SPAN` (1e8). Small limits stay on the rows because
  reghdfe's `iterate()` counts its sweeps; tests pin `iterate(1)` as r(430)
  and the result after `iterate(2) abort(0)`.

The wrappers send `technique()`, `transform()`, `acceleration()` and
`preconditioner()` to the row-space iteration even at their default values
(`__creghdfe_map`, `__civreghdfe_map`, `chdfe`'s `rowspace` argument).
`cppmlhdfe` projects through `partial_out_columns()` too (`ppml_partial()`).
Its IRLS weights fall without bound for zero outcomes whose mean tends to
zero. An effect linked to the others only through such rows then has a pivot
below rounding that a coefficient solve cannot place, so the weight-span rule
sends those iterations to the row iteration. Related rules in `cppmlhdfe`,
tested on low-mobility panels in `tests/stata/commands/cppmlhdfe/`:

- The refit of eta after the loop (`ppml_refit_fixed_effects()`) projects its
  residual a second time when the weights span more than 1e4. One projection
  is accurate only relative to the whole column, so a row a million times
  lighter than the others can be left anywhere. With exact projections in the
  loop such rows end further out than with the row iteration, and a single
  refit projection moves them by several units.
- A row that `separation(mu)` flags gets weight zero for the rest of the pass,
  not the 2^-46 marker of its mean: the projection can neither use nor certify
  a positive weight that far below the others.
- The row iteration's breakdown rule (`cg_breakdown_result()`) treats a
  residual at the rounding floor as r(498) when the positive weights span more
  than 1/(128 eps), about 3.5e13, because rows that light can hide an
  unresolved effect (`support/creghdfe_numerics.do`, `native/hdfe_numerics.c`).
  Zero outcomes push the IRLS weights past that span after enough iterations,
  so a floor that ppmlhdfe accepts, reached one iteration earlier at a
  narrower span, would become r(498) (seen on the low standardized outcome of
  PPML-17, the `slopes4` panel). `cppmlhdfe` therefore sets
  `HDFE_State.floor_any_weight_span`: the floor counts as convergence at any
  span unless the user's weights alone span that range
  (`hdfe_weight_span_too_wide()`). Every other caller keeps the rule.
- The separation checks keep the row iteration where its result depends on
  it. Each first asks the coefficient solve whether there is anything to do,
  on rows of positive weight where the projection is unique, and only then
  runs the row iteration. The simplex check has a suspect only when a
  regressor, on the rows with a positive outcome, comes near the span of the
  effects and the regressors before it (`ppml_simplex_clear()`); the tableau
  that follows reads residuals on the zero rows, which depend on the
  solution the row iteration picks. The ReLU check ends at its first step
  when every fitted value of the zero-outcome rows is inside the band that
  counts as zero: `ppml_relu_screen()` takes that step from one solve of the
  regressors and the indicator together and their weighted cross products,
  and accepts it only with a margin (`PPML_RELU_SCREEN_MARGIN`); where the
  cross products cannot tell which regressors count (collinear ones), the
  same step is taken with the basis. Each later step's residual comes from
  `ppml_reference_partial()`, the row iteration: on
  quasi-separated panels the check's result depends on how inexact that
  iteration is on rows a million times lighter, and an exact solve flags one
  more observation.
  With few columns that routine runs its loops over the rows in parallel
  instead of one column per thread, with the same sums in the same order.

Before the loop, the sample is not copied when no row was dropped, each
column's scale comes from sums over fixed blocks of rows
(`ppml_column_scale()`), and the regressors projected for the collinearity
check are kept for the first iteration, which has the same weights and then
projects the working variable alone (`x_partialled_tol`).

From that pre-pass to the end of the fit the factors stay as they are and only
the IRLS weights change, so the projections share a plan (`hdfe_coef_plan` in
`hdfe_coef.h`, reached through `partial_out_columns_plan()` and
`ppml_partial_kept()`). Which rows share a level, the cells of the effects
and the layout of the sweeps depend on the levels alone: the first projection
finds them, and every later one only sums the new weights into the cells
(`hdfe_crossplan_values()`), in the order a call without a plan adds them. The
residuals are those of `partial_out_columns()` to the last bit, which
`tests/c/hdfe/hdfe_coef.c` checks call by call for every method, with
changing weights and batches, failed allocations and Break. Do not change a
plan's level arrays in place while the plan is kept: it describes the arrays it
was built from. The factors' weighted level counts, which only the row iteration
reads, are summed when a projection on the rows is about to run or the loop
ends (`ppml_projection.counts_stale`), not after every weight update.

The update of an iteration is three passes over the rows
(`ppml_irls_step_eta()`, `ppml_irls_step_means()`,
`ppml_irls_step_weights()`): the step's linear predictor; eta, the means, the
largest change of eta, the floor flag and the deviance together; the weights
and their sum. Each pass keeps the per-row arithmetic and summation order of a
separate loop per quantity, and the deviance reuses the mean computed for mu
instead of calling `exp()` again. After changing these passes, compare `e(b)`,
`e(V)`, `e(ll)` and the iteration counts with the previous build to 15 digits,
not within a tolerance.

`cppmlhdfe, verbose` reports the plugin's time by step
(`_cppmlhdfe_time_*`): load, remap, singletons, degrees of freedom, the two
separation checks (with the ReLU check's steps), starting values, the IRLS
loop split into working variable, projections, weighted least squares and
update, the final solve, the covariance and the stored results.

Both solvers are deterministic across thread counts: sums run over fixed
blocks that are combined in a fixed order. The coefficient-space module keeps
no static data and allocates with `malloc`/`calloc`/`free` only, so bootstrap
replicates may call it concurrently and the native harnesses can fail each of
its allocations (`tests/c/hdfe/hdfe_coef.c`, `tests/c/hdfe/hdfe_slopes.c`).
`benchmarks/benchmark_hdfe_coef.c` times every method on
synthetic designs without Stata and backs the thresholds in the source.

The cross products of the estimators follow the same rule. Each kernel makes
one cache-blocked pass over the rows for all pairs of columns, in parallel
over row ranges that depend only on N, and adds the ranges in order, so an
element is the same sum at every thread count and depends only on its two
columns, the weights and N:

- `ctools_matmul_ata()`, `ctools_matmul_atb()`, `ctools_matmul_atdb()`
  (`ctools_matrix.c`): ordinary double sums. The three agree bit for bit on
  the same columns, and a product of a matrix with itself is exactly
  symmetric.
- `ctools_kahan_cross()` and `ctools_kahan_cross_weighted()` (`ctools_ols.c`):
  compensated sums with exact product errors, for `creghdfe`'s X'X and X'y,
  `civreghdfe`'s X'PzX and X'Pzy, and the meat of the robust covariance. Up to
  `CTOOLS_KAHAN_BLOCK` rows an element is exactly `kahan_dot()` of its
  columns; beyond that the blocks are summed that way and added in
  double-double.

The moment covariances of `civreghdfe` (`civreghdfe_omega.c`) follow the rule
as well; two-way clusters are summed over the rows once, into the intersection
clusters, whose sums give those of either variable. The robust first-stage F
and the sandwich reuse the covariances that the Kleibergen-Paap and J
statistics need, and fall back to a pass over the rows when a block is rank
deficient or the sandwich would cancel more than four digits
(`tests/c/estimators/iv_moments.c`).

These functions return nothing: when their scratch allocation fails they
compute the same sums column by column instead, without it. Kernels of
error-free products (`kahan_dot()`, the `dd_*` sums, `ppml_quad_dot()`) are
compiled twice on baseline x86-64, with Dekker's split product and for the FMA
instruction, and pick at run time (`CTOOLS_FMA_VARIANTS` in `ctools_ols.h`).
Both forms give the exact error of every product, so the choice changes no
result; this relies on `-ffp-contract=off`, as the rest of the numerical code
does. `tests/c/estimators/cross_products.c` holds all of this to sequential
references bit for bit.

A failed projection must return an error to Stata. The shared robust and
clustered covariance functions return 920 when an allocation or the cluster
sort fails, and 498 for invalid covariance settings; unlike the cross products,
they do not switch to another path when an allocation fails. Return matrices
only after success. The clustered meat sums each cluster's e'X in row order. It
makes one pass per regressor over the rows when there are at most a quarter as
many clusters as rows and the sums fit `CTOOLS_VCE_CLUSTER_SUMS`, and otherwise
works from observations sorted by cluster; both give the same result. Zero
residual variance produces a valid zero covariance matrix.

Sorting uses the number of workers available to OpenMP, which can differ from
the pthread count or CPU count. OpenMP loops must cover every row even when the
runtime supplies fewer threads than requested. Sorting runs with one worker
when OpenMP is disabled.

`tests/stata/commands/ctools/threads.do` and
`tests/c/sort/test_sort.py` check these behaviors. The C test
accepts `CTOOLS_TEST_OPENMP_PREFIX` to test a limited number of OpenMP workers
and `CTOOLS_SANITIZERS` (see [Testing data transfers](RUNTIME.md#testing-data-transfers)).
The Stata tests are included in the full correctness run.

## Maintaining shared code

The estimator `*_input` files read ado scalars into C configuration structures.
The `*_result` files write the completed matrices and other results back to
Stata; they use the estimator's memory without freeing it or recomputing estimates.
PPML functions receive read-only options as explicit arguments.

When moving numerical code, preserve the order of arithmetic, thresholds,
precision and covariance formulas. The OLS and quantile-regression headers
specify matrix layouts and which functions modify their inputs. Share a
triangular solve through `ctools_linalg.h` only when the callers' substitutions
are identical.

`_ctools_clock` returns a timestamp in a caller's local macro and preserves
`r()`. It uses a clock that cannot jump backward. Ado wrappers store their timing
totals in local macros, leaving Stata's numbered timers available to users.
Use this helper for new ado timing. Keep `_ctools_load`, `_ctools_newvars` and
`_ctools_weight` consistent with each caller's variable scope and sample selection.

C column indices, group positions and permutations start at zero. SPI variable
indices and observation numbers start at one. Numeric indices refer to positions
in the plugin varlist. Use shared data-transfer functions or `SD_SAFEMODE` for
direct SPI calls: `SD_FASTMODE` writes can use different indices and overwrite
other inputs. Keep these behaviors when changing the shared helpers:
`ctools_group_ranges` uses exact numeric equality, distinguishes extended
missing values and treats a NULL string as empty, and `ctools_rng` keeps the
seeded sequence and the order of draws.

See [C tests](../../tests/README.md) for shared helpers and tests that
include source files directly to simulate allocation failures. See
[generated import tables](../../tools/generation/README.md) for updating generated
files, and [code style](STYLE.md) for formatting conventions.
