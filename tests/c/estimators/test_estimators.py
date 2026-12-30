"""Estimator numerics: covariances, cppmlhdfe, cqreg and civreghdfe (C, no Stata)."""

import os
import tempfile
from pathlib import Path

import pytest

from tests import ROOT
from tests.harness.native import (allocation_build, allocation_run, build, build_and_run, compiler,
                                  darwin, harness, memory_sweep, run, run_cleanup, run_o3,
                                  run_test, system, team_openmp, unit)

PARALLEL = pytest.mark.parametrize("parallel", [False, True], ids=["serial", "openmp"])


@PARALLEL
def test_cross_products_native(parallel):
    """Cross products, compensated sums and sandwich meats against sequential references.

    Holds the estimators' cross products (ctools_matmul_ata/atb/atdb), the compensated ones
    (ctools_kahan_cross, kahan_dot, the double-double sums) and the robust and clustered meats
    to sequential references: bit for bit wherever the definition is the sequential sum, within
    rounding of a double-double sum otherwise. It runs each kernel again with its scratch
    allocation refused (the other loop arrangement must give the same bits), on one thread
    against four, across block, chunk and wave edges, with every weight type and with clusters
    random, sorted and empty, and builds the clustered meat every way (CTOOLS_VCE_CLUSTER_SUMS
    and the block, bucket and pass sizes).
    """
    source = harness("cross_products")
    # The clustered meat has three paths. The default takes rows grouped by
    # cluster in blocks of clusters, and of the others the designs with few
    # clusters in one pass per regressor; a budget of a few sums deals all the
    # others to buckets of clusters instead. Small blocks, buckets and passes
    # then reach the seams between them. All must give the bits of the definition.
    sorted_path = '#define CTOOLS_VCE_CLUSTER_SUMS 8\n' + source
    small = ''.join('#define CTOOLS_VCE_' + size + '\n'
                    for size in ('BLOCK_SUMS 700', 'BUCKET_BYTES 2000', 'PASS_BYTES 5000')) + sorted_path
    with tempfile.TemporaryDirectory(prefix='ctools-cross-') as tmp:
        run_test(Path(tmp), 'cross_products_' + str(parallel), source, openmp=parallel)
        run_test(Path(tmp), 'cross_products_sorted_' + str(parallel), sorted_path, openmp=parallel)
        run_test(Path(tmp), 'cross_products_small_' + str(parallel), small, openmp=parallel)


@PARALLEL
def test_binary_engine_native(parallel):
    """clogistic and cprobit's engine (binary_model.c) without Stata.

    The per-row logit and probit terms against their definitions and derivatives in both
    tails (completely determined rows zero, the probit series beyond -37), the gradient and
    Hessian against differences of the log likelihood with dense and structured (by-level)
    designs that must agree, the Newton iteration against an independent plain Newton,
    iterate(0) and a tighter stopping rule, the perfect-prediction rules (a term that predicts
    one outcome, a subsample kept, separation, a constant term skipped, indicators by level),
    the collinearity rule (the later term omitted, the constant, the gray zone) and the
    Cholesky inverse, serially and with OpenMP. Then what the engine leaves out or vectorizes,
    against the plain computation: the kernels against 60-digit values and a hash of their
    bits, the evaluation at the start from the collinearity check's sums, 606 fits of ml's
    step search with every trial point evaluated, the screen against its definition on 1,500
    designs, the blocked factorization across its block edges, and the same bits at 1 to 8
    threads.
    """
    with tempfile.TemporaryDirectory(prefix='ctools-binary-') as tmp:
        run_test(Path(tmp), 'binary_engine_' + str(parallel), harness('binary_engine'), openmp=parallel)


@PARALLEL
def test_cregress_cluster_native(parallel):
    """cregress's clustered middle matrix (cregress_cluster.c) without Stata.

    One to four cluster variables against the definition (every combination grouped by
    sorting, in long double) for few, nested, identical, constant, single-row and very many
    clusters, with dense designs and indicators by level: the matrix, the number of groups
    of every combination, and the same bits at one, three and eight threads. Also the shared
    symmetric eigenproblem and the positive semidefinite part of a covariance.
    """
    with tempfile.TemporaryDirectory(prefix='ctools-cluster-') as tmp:
        # about fifteen seconds on an M4 Pro; continuous integration's runners are
        # several times slower
        run_test(Path(tmp), 'cregress_cluster_' + str(parallel), harness('cregress_cluster'),
                 openmp=parallel, timeout=300)


def run_asan(prefix, program, **tail):
    """-O1 -g under ASan and UBSan, with -lm on every platform."""
    flags = ["-std=c11", "-O1", "-g", "-fno-fast-math", "-fno-omit-frame-pointer",
             "-fsanitize=address,undefined", "-I", str(ROOT / "src"), *system(gnu=False, **tail)]
    with tempfile.TemporaryDirectory(prefix=prefix) as tmp:
        build_and_run(tmp, "test", harness(program), flags=flags, libs=["-lm"],
                      cc=compiler("/usr/bin/clang" if darwin() else "clang"))


def test_cppmlhdfe_separation_solvers_native():
    run_asan("ctools-ppml-native-", "cppmlhdfe_separation_solvers.c", lookup=False)
    print(
        "PASS: native regressor/FE separation, overlap, tiny positive outcomes, heterogeneous slopes, simplex, LSMR (ASan/UBSan)"
    )


@pytest.mark.parametrize("name, fallback", [("current", False), ("fallback", True)],
                         ids=["current", "fallback"])
def test_cqreg_native(name, fallback):
    directory = ROOT / "src/cqreg"

    def build_cqreg(output, *, fallback=False):
        flags = ["-O3", "-fno-fast-math", "-ffp-contract=off", "-funroll-loops",
                 "-Wno-deprecated-declarations", "-I" + str(directory), "-I" + str(ROOT / "src"),
                 "-I" + str(ROOT / "src/cqreg"), "-DSYSTEM=" + ("APPLEMAC" if darwin() else "STUNIX")]
        link = ["-lm", *(["-framework", "Accelerate"] if darwin() else [])]
        if fallback:
            flags += ["-DUSE_BLAS=0"]
        if os.environ.get("CTOOLS_SANITIZERS"):
            flags += ["-fsanitize=" + os.environ["CTOOLS_SANITIZERS"], "-fno-sanitize-recover=all", "-g"]
        omp = team_openmp(joined=True)
        runtime = [part for part in omp if part.endswith(".a")]  # LLVM's static runtime follows the sources
        flags += [part for part in omp if part not in runtime]
        link += runtime
        counted_types = output.with_suffix(".c")
        counted_types.write_text(
            f"""#include <stdlib.h>\nextern int cqreg_record_alloc(void **, size_t, size_t);\n#define posix_memalign cqreg_record_alloc\n#include "{(directory / 'cqreg_types.c').as_posix()}"\n"""
        )
        modules = [counted_types, *(directory / ("cqreg_" + s + ".c") for s in ("linalg", "blas", "sparsity"))]
        return build(output.parent, output.name, unit(output.parent, "cqreg_bounded"), modules,
                     flags=flags, cc=compiler("cc"), libs=link, timeout=60)

    with tempfile.TemporaryDirectory(prefix="cqreg-native-") as tmp:
        result = run(build_cqreg(Path(tmp) / name, fallback=fallback), env={"OMP_NUM_THREADS": "4"},
                     capture_output=True, text=True, timeout=30)
        print(result.stdout, end="", flush=True)


def test_cqreg_publication_native():
    """Required cqreg result writes must propagate the original host error."""
    with tempfile.TemporaryDirectory(prefix="cqreg-publication-") as directory:
        build_and_run(directory, "publication", ROOT / "tests/c/estimators/cqreg_publication.c",
                      flags=["-std=gnu11", "-O2", "-flto", "-DSD_FASTMODE", "-I" + str(ROOT / "src"),
                             *system(gnu=False, windows=True)], cc=compiler("cc"), libs=())


def test_cue_convergence_native():
    """CUE iteration-limit reporting and singular final covariance rejection."""
    with tempfile.TemporaryDirectory(prefix='ctools-cue-') as tmp:
        run_test(Path(tmp), 'cue_convergence', harness('cue_convergence'))


def test_cluster_ids_ppml_selection_native():
    """Full-double cluster ids and PPML sample selection, with allocation failures."""
    run_asan("ctools-ppml-selection-", "cluster_ids_ppml_selection.c")
    print(
        "PASS: full-double clusters; original-row selection; singleton chains; every selection allocation failure (ASan/UBSan)"
    )


def test_ppml_pair_separation_native():
    """Rows that two fixed effects separate (ppml_pair_separated, ppml_pairs_separated).

    Compares the rows found on 4,000 small random designs with a reference that passes labels
    along the positive rows and closes the reachability of the zero rows, checks that the
    returned certificate is a + b for some numbers per level, that asking writes nothing, that
    rows outside the mask and levels without a positive outcome are left alone, and that what
    is left has no such row. Checks ppml_effects_settled on designs where the effects can and
    cannot separate more (three effects that separate a row no two of them do, years tied by
    stayers, a nested effect, an effect that moves with the year), and fails every allocation.
    """
    run_asan("ctools-ppml-pairs-", "ppml_pair_separation.c")


@PARALLEL
def test_iv_moments_native(parallel):
    """Cluster ids (intersections, numbers, strings) and civreghdfe's moment covariances against
    plain references.

    Numeric ids by every route: compact, sparse, fractional and wide-ranging values, in order or
    not, with missing values and refused allocations. Rows sorted by either cluster variable or in no order, few and many clusters, weights and
    centring: the ids are the reference's integers and the covariances the direct sums to
    rounding, with the same bits on one thread and four and with every allocation refused.
    """
    with tempfile.TemporaryDirectory(prefix="ctools-iv-moments-") as tmp:
        run_test(Path(tmp), "iv_moments_" + str(parallel), harness("iv_moments"), openmp=parallel)


def test_compensated_sum_native():
    """Compensated summation (the sort allocation programs' -O3 recipe)."""
    with tempfile.TemporaryDirectory(prefix="ctools-sort-oom-") as tmp:
        run_o3(Path(tmp), "compensated_sum", harness("compensated_sum.c"))


def test_vce_alloc_faults_native():
    """Failed allocations in the covariance code clean up."""
    with tempfile.TemporaryDirectory(prefix="ctools-failure-cleanup-") as directory:
        run_cleanup(Path(directory), "vce_faults", harness("fault_alloc.c") + harness("vce_alloc_faults.c"))


def test_memory_regress_native():
    """creghdfe under every allocation, store, scalar and matrix failure (memory_regress.c)."""
    # minimum: about half the 56-89 allocations per variant counted on Windows (MinGW)
    memory_sweep("regress", variants=[(0, 0, 0), (1, 1, 0), (1, 2, 0), (1, 1, 2), (0, 0, 1), (1, 1, 3)],
                 scalars=(1, 8, 20), matrices=(1, 2, 4), minimum=28)


def test_memory_ppml_native():
    """cppmlhdfe under every allocation, scalar and matrix failure (memory_ppml.c)."""
    # minimum: about half the 92 and 106 allocations counted on Windows (MinGW)
    memory_sweep("ppml", variants=[(0, 0, 0), (1, 1, 0)], stores=(), scalars=(1, 2), matrices=(1, 2),
                 minimum=46)


def test_iv_failures_native():
    """civreghdfe under every allocation failure, failed scalar saves and unset configuration
    scalars (memory_iv.c)."""
    with tempfile.TemporaryDirectory(prefix="ctools-hdfe-failures-") as tmp:
        iv = allocation_build(tmp, "iv")
        for variant in [(0, 0, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]:
            count = allocation_run(iv, 0, *variant)
            # about half the 114-160 allocations per variant counted on Windows (MinGW)
            assert count >= 57, f"IV {variant}: {count} allocations, expected at least 57"
            for failure in range(1, count + 1):
                allocation_run(iv, failure, *variant)
            print(f"PASS IV {variant}: {count} allocation failures, estimates and recovery", flush=True)
        for save in (1, 2):
            allocation_run(iv, 0, 0, 0, 0, save)
        for missing in ("__civreghdfe_has_cluster2", "__civreghdfe_tolerance", "__civreghdfe_center"):
            allocation_run(iv, 0, 0, 0, 0, 0, missing)
        print("PASS IV: failed scalar saves and unset configuration scalars are errors", flush=True)
