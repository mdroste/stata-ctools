"""High-dimensional fixed effects: sample, projections, bootstrap engines (C, no Stata)."""

import platform
import tempfile
from pathlib import Path

import pytest

from tests.harness.native import (allocation_build, allocation_run, harness, memory_build, memory_run,
                                  program_text, run_program, run_test)

PARALLEL = pytest.mark.parametrize("parallel", [False, True], ids=["serial", "openmp"])
# The OpenMP builds of the bootstrap engines, where OpenMP is available
ENGINE = pytest.mark.parametrize("parallel", [False, pytest.param(True, marks=pytest.mark.skipif(
    platform.system() == "Windows", reason="no OpenMP build on Windows"))], ids=["serial", "openmp"])


def test_count_hdfe_native():
    """Distinct counting and standalone fixed-effect projection."""
    with tempfile.TemporaryDirectory(prefix="ctools-count-hdfe-") as tmp:
        run_test(Path(tmp), "count_hdfe", harness("count_hdfe"))


@PARALLEL
def test_creghdfe_columns_native(parallel):
    """creghdfe's column preparation, bit for bit against the passes it replaces.

    Checks creghdfe's column preparation (means, total sums of squares, standard deviations,
    norms and the standardized matrix, written once from the loaded variables) bit for bit
    against the copy, sum, standardize and dot-product passes it replaces: dropped rows, factor-
    variable indicators, each weight type, the double-double sums, the uncentered total, and
    matrices on either side of the size from which the stores bypass the cache, at both
    alignments.
    """
    run_program('ctools-creghdfe-columns-', 'creghdfe_columns', parallel)


@PARALLEL
def test_hdfe_cancel_native(parallel):
    """Cancellation tests, including OpenMP host-finished-first and nested teams.

    Runs deterministic host-poll cancellation tests with and without OpenMP. It checks weighted
    and unweighted solver families, nested teams, a host that finishes before its workers,
    bootstrap abort/cleanup, and successful reuse after cancellation. Only the calling thread
    may invoke the simulated host callback.
    """
    run_program('ctools-hdfe-cancel-', 'hdfe_cancel', parallel)


@PARALLEL
def test_hdfe_coef_native(parallel):
    """Coefficient-space fixed-effect projection against an independent reference.

    Holds every method of the coefficient-space projection (dense, conjugate gradients,
    Laplacian preconditioner; two to four effects) to a Gram-Schmidt orthogonalization of the
    dummies on small designs: repeated cells, disconnected and nested effects, zero weights,
    more columns than one batch, and level means a million times the noise. It also checks the
    dispatch of partial_out_columns(), the iteration limit, Break at every poll, every
    allocation failure, and, with OpenMP, that 300,000-row designs give the same bits on one
    thread and on four.
    """
    # about a minute on the four cores of a hosted Linux runner
    run_program('ctools-hdfe-coef-', 'hdfe_coef', parallel, timeout=240)


@PARALLEL
def test_hdfe_coef_merged_native(parallel):
    """Two effects whose Schur complement is written out, against the sweep over the cells.

    Worker-firm designs of one to four cells per worker (repeated cells, rows in any order,
    zero weights): the stored entries are symmetric to the bit, sum to the diagonal and give
    the sweep of the cells; the residuals agree with the dense factor; a plan over changing
    weights and the two-step call give the bits of the one-shot call; every allocation fails
    in turn without a leak; and, with OpenMP, designs large enough for every parallel loop
    give the same bits on one thread and on four.
    """
    run_program('ctools-hdfe-coef-merged-', 'hdfe_coef_merged', parallel, timeout=240)


@PARALLEL
def test_hdfe_coef_wide_native(parallel):
    """Two effects whose weights span any range, against exact residuals.

    Columns made of level effects plus four-row cycles that no effect explains have known
    residuals whatever the weights. Firms tied to the others only by rows 1e-13, 1e-25 and
    1e-40 as heavy as their own are solved to the tolerance at every row; weights spread over
    fourteen orders of magnitude are solved in the weighted norm, with S written out by the
    kept system, by the path itself, or swept through the cells. Weights the other entries
    take, and three effects, give those entries' bits; a plan over changing weights gives the
    bits of a call without one; every allocation fails in turn without a leak; Break at every
    poll returns 1; and, with OpenMP, large designs give the same bits on one thread and four.
    """
    run_program('ctools-hdfe-coef-wide-', 'hdfe_coef_wide', parallel, timeout=240)


@PARALLEL
def test_hdfe_coef_composed_native(parallel):
    """Three and four effects whose weights span any range, against exact residuals.

    The two effects with the most levels are solved together and the others through their
    indicators (hdfe_coef.c). Columns made of level effects plus four-row cycles that no effect
    explains have known residuals whatever the weights: designs whose heavier rows tie every
    firm are solved at every row, with years that some firms hold among themselves, years
    without weight and years that are all some firms'; firms that few rows tie are solved in
    the weighted norm. A year that the firms explain but for rows 5e-7 as heavy as it is solved
    at every row, through its own projected indicator, while one of two years that add up to
    some firms' is held. More levels than the composition takes, a slope, and workers who move
    between any two firms are left to the iteration on the rows, to its bits, and a plan
    remembers the last of these for weights with a number. A caller's own limit on the levels
    sends a state to the rows at once or lets one above the module's limit be composed, with
    the same bits with a plan and without. A plan over changing weights gives the bits of a
    call without one; every allocation fails in turn without a leak; Break at every poll
    returns 1; and, with OpenMP, large designs give the same bits on one thread and four.
    """
    run_program('ctools-hdfe-coef-composed-', 'hdfe_coef_composed', parallel, timeout=240)


@PARALLEL
def test_hdfe_slopes_native(parallel):
    """The projection on effects with heterogeneous slopes, against its definition.

    The residuals are orthogonal to every effect and do not change when a combination of the
    effects is added to the column: weights, rows grouped or not, slopes with and without
    their intercept or variation, the same bits on one thread and four, every allocation
    refused, and the iteration limit.
    """
    run_program('ctools-hdfe-slopes-', 'hdfe_slopes', parallel)


@PARALLEL
def test_hdfe_grouped_native(parallel):
    """One-pass projections on rows grouped by a fixed effect, bit for bit against the general
    passes.

    Checks, bit for
    bit, the one-pass projections for rows grouped by a fixed effect against the
    general passes written out in the test:

    - one effect with nondecreasing levels, against the scatter and gather: short
      runs, runs longer than a block, more columns than are walked together,
      weights, and a single decrease after the probed rows;
    - the fused right-hand side of the coefficient-space solve, against the two
      separate passes: levels without rows, a level of 30,000 rows, one to three
      kept effects, and every arrangement of the row plan.
    """
    run_program('ctools-hdfe-grouped-', 'hdfe_grouped', parallel)


@PARALLEL
def test_hdfe_missing_native(parallel):
    """Parallel missing screening and stable in-place compaction contracts.

    Also checks columns whose load recorded their missing values (stata_variable.missing_state):
    the result must not change, and a column recorded as free of missing values must need no
    allocation.
    """
    run_program("ctools-hdfe-missing-", "hdfe_missing", parallel)


@PARALLEL
def test_hdfe_numerics_native(parallel):
    """Weak FE connections must not be certified as converged by a zero CG step.

    Checks weak-connection breakdown, healthy small CG steps, fully absorbed columns, and
    invariance to column/weight units. The creghdfe suite also runs
    tests/stata/lib/creghdfe_numerics.do: six-row weak-FE and eight-row near-
    collinearity/scaling regressions with analytical coefficient oracles, and explicit rejection
    of unsupported solver requests. Performance comparisons for the affected paths are in
    benchmarks/creghdfe_numerics.do; select each build with CTOOLS_TEST_PLUGIN_DIR in a fresh
    Stata process.
    """
    run_program('ctools-hdfe-numerics-', 'hdfe_numerics', parallel)


@PARALLEL
def test_hdfe_paths_native(parallel):
    """Analytic HDFE slope projections and detailed metadata contracts.

    Checks analytically constructed weighted/unweighted slope residuals, orthogonality,
    idempotence, complete native metadata, nesting, disconnected groups, singleton removal,
    extreme scaling, and pool/thread counts.
    """
    run_program('ctools-hdfe-paths-', 'hdfe_paths', parallel)


@PARALLEL
def test_hdfe_rounding_native(parallel):
    """Row-space conjugate gradient at the rounding of a column far from zero.

    Checks the row-space conjugate gradient at the rounding of its input: columns with a level
    of 40, 2000 and 1e6 against their centered copy at tolerances from 1e-12 to 1e-16, a column
    the effects explain, a column that is already projected, a random and a balanced design,
    with and without weights. It also requires results identical to the plain Hestenes-Stiefel
    iteration where the rounding is not reached, the same bits on one and four threads, and
    r(430) when one iteration is not enough.
    """
    run_program('ctools-hdfe-rounding-', 'hdfe_rounding', parallel)


@PARALLEL
def test_hdfe_sample_parallel_native(parallel):
    """Parallel FE remap, factor renumbering, components and nesting contracts.

    Runs the HDFE sample construction in parallel row blocks and serially, on dense, negative,
    signed-zero, non-integer, sparse, wide-range, single-level and unique codes: the loaded
    levels must define the same partition, singleton removal (with and without fweights) must
    keep the rows a round-by-round recount keeps, PPML sample selection must remove and classify
    the rows a recount every round does, the renumbered factors (levels, counts and weighted
    counts) must match bit for bit with and without dropped rows, connected components must
    match a rank-based union-find on disconnected designs, and the nesting check must agree.
    Pairwise degrees of freedom are checked before and after adding a last-row bridge.
    It also checks that every path runs serially inside a parallel region.
    """
    run_program("ctools-hdfe-sample-", "hdfe_sample_parallel", parallel)


# The second set of thresholds takes the paths the first (the file's own)
# keeps short: whole-data probes, serial ranges of levels, tables per block,
# and singleton removal that counts rather than lists from a few single rows
# on, with a table per block for every factor it or the PPML selection counts.
OTHER = (
    "#define CTOOLS_HDFE_BLOCK_ROWS 64\n"
    "#define HDFE_SINGLETON_PROBE_ROWS 100\n"
    "#define HDFE_LISTED_MIN_DROPPED 3\n"
    "#define HDFE_LISTED_MIN_SEEDS 2\n"
    "#define HDFE_ORDER_RANGE_LEVELS 1000000\n"
    "#define REMAP_SCATTER_CODES 32\n"
    "#define REMAP_WIDE_ROWS 256\n"
    "#define REMAP_SPEC_CODES 128\n"
    "#define HDFE_COUNT_FAR_SLOTS 64\n"
    "#define HDFE_COUNT_BLOCK_ENTRIES 4096\n"
    "#define HDFE_SEEDED_TABLE_ENTRIES 1048576\n"
    "#define PPML_COUNT_TABLE_LEVELS 1048576\n"
)


@pytest.mark.parametrize("variant, parallel, thresholds", [("False", False, ""), ("True", True, ""),
                                                          ("other", True, OTHER)],
                         ids=["serial", "openmp", "other"])
def test_hdfe_sample_ordered_native(variant, parallel, thresholds):
    """HDFE sample construction that shares its steps' work, against a reference.

    Runs the sample construction whose steps share their work (hdfe_load_factors_ordered,
    hdfe_drop_singletons, hdfe_build_factors_ordered, and the per-level counts all at once or
    job by job) on one, three and eight threads. It compares the result bit for bit with an
    independent reference and with the separate steps: the kept rows, the levels in order of
    first appearance among them, and the rows and weights per level summed in row order. It also
    checks the load's first rows and single-row levels. Small thresholds let a few hundred rows
    reach the row blocks, the singleton step's counting pass and its fallback to counting every
    level, the in-place shift of levels over dropped rows, and both parallel counts; the
    "other" build uses other thresholds. It also drops arbitrary rows through keep flags
    (hdfe_singletons_from_keep, listed and not), compares the factors with hdfe_build_factors on
    the same flags, and checks that ppml_fe_sample_is_whole returns true exactly when PPML
    sample selection removes no row. Batched columns include sparse fractional labels,
    both signs of zero and a new singleton after the prefix.
    """
    with tempfile.TemporaryDirectory(prefix="ctools-hdfe-ordered-") as tmp:
        run_test(Path(tmp), "hdfe_sample_ordered_" + variant, thresholds + harness("hdfe_sample_ordered"),
                 openmp=parallel)


@ENGINE
def test_bootstrap_engine_native(parallel):
    """Bootstrap draws (bsample fixtures from Stata), scheduling and summaries."""
    with tempfile.TemporaryDirectory(prefix="ctools-boot-") as tmp:
        run_test(Path(tmp), "boot_engine" + ("_omp" if parallel else ""), harness("boot_engine"),
                 ["hdfe/hdfe_boot.c"], openmp=parallel)


@ENGINE
def test_wild_engine_native(parallel):
    """Wild-bootstrap statistics against a direct computation, enumeration, inversion."""
    with tempfile.TemporaryDirectory(prefix="ctools-wild-") as tmp:
        run_test(Path(tmp), "wild_engine" + ("_omp" if parallel else ""), harness("wild_engine"),
                 ["hdfe/hdfe_wild.c"], openmp=parallel)


def test_bins_hdfe_failures_native():
    """Batch HDFE (memory_bins_hdfe.c): dummy-OLS parity, weighted orthogonality, column order,
    iteration limits, Break, and every allocation failure."""
    with tempfile.TemporaryDirectory(prefix="ctools-hdfe-failures-") as tmp:
        bins = allocation_build(tmp, "bins_hdfe")
        cases = 0
        for weighted in (0, 1):
            for first in (0, 1, 2):
                allocation_run(bins, 0, weighted, first)
            count = allocation_run(bins, 0, weighted)
            # about half the 47 and 51 allocations counted on Windows (MinGW)
            assert count >= 23, f"batch HDFE weighted={weighted}: {count} allocations, expected at least 23"
            for failure in range(1, count + 1):
                # the run reached the allocation that failed
                assert allocation_run(bins, failure, weighted) >= failure, (weighted, failure)
                cases += 1
            for maxiter in (0, 1):
                allocation_run(bins, 0, weighted, 0, maxiter)
            allocation_run(bins, 0, weighted, 0, 10000, 1)  # Break
        assert cases >= 46, f"{cases} fault injections"
        print(
            f"PASS batch HDFE: dummy-OLS parity, weighted orthogonality, column order, iteration limits; {cases} fault injections",
            flush=True,
        )


def test_hdfe_state_buffers_native():
    """HDFE state cleanup frees every per-thread buffer slot it allocated.

    Allocates the per-thread solver buffers for four threads, lowers the active thread count
    as cppmlhdfe's wild-bootstrap evaluators do, and checks that cleanup still frees every
    slot, with eager and lazy solver vectors, under the column cap, and after every
    allocation failure.
    """
    with tempfile.TemporaryDirectory(prefix="ctools-hdfe-state-buffers-") as tmp:
        # The program's text, not an #include: the compile stays the one it was.
        run_test(Path(tmp), "state_buffers", program_text("state_buffers"))


def test_memory_remap_native():
    with tempfile.TemporaryDirectory(prefix="ctools-memory-safety-") as tmp:
        memory_run(memory_build(tmp, "remap"))
        print("remap: passed", flush=True)
