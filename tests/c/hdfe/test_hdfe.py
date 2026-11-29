"""High-dimensional fixed effects: sample, projections, bootstrap engines (C, no Stata)."""

import os
import platform
import re
import subprocess
import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.native import compile_native, harness, run_test, unit


def test_count_hdfe_native():
    """Distinct counting and standalone fixed-effect projection."""
    source = (ROOT / "tests/c/hdfe/count_hdfe.c").read_text()
    source = source.replace('#include "../support/alloc.h"', f'#include "{ROOT.as_posix()}/tests/c/support/alloc.h"')
    with tempfile.TemporaryDirectory(prefix="ctools-count-hdfe-") as tmp:
        run_test(Path(tmp), "count_hdfe", source)


def test_creghdfe_columns_native():
    """creghdfe's column preparation, bit for bit against the passes it replaces."""
    source = (ROOT / 'tests/c/hdfe/creghdfe_columns.c').read_text(encoding='utf-8')
    source = source.replace(
        '#include "../support/newcommands_mock.h"',
        '#include "' + (ROOT / 'tests/c/support/newcommands_mock.h').as_posix() + '"',
    )
    with tempfile.TemporaryDirectory(prefix='ctools-creghdfe-columns-') as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), 'creghdfe_columns_' + str(parallel), source, openmp=parallel)


def test_hdfe_cancel_native():
    """Cancellation tests, including OpenMP host-finished-first and nested teams."""
    source = (ROOT / 'tests/c/hdfe/hdfe_cancel.c').read_text()
    with tempfile.TemporaryDirectory(prefix='ctools-hdfe-cancel-') as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), 'hdfe_cancel_' + str(parallel), source, openmp=parallel)


def test_hdfe_coef_native():
    """Coefficient-space fixed-effect projection against an independent reference."""
    source = (ROOT / 'tests/c/hdfe/hdfe_coef.c').read_text(encoding='utf-8')
    source = source.replace(
        '#include "../support/newcommands_mock.h"',
        '#include "' + (ROOT / 'tests/c/support/newcommands_mock.h').as_posix() + '"',
    )
    with tempfile.TemporaryDirectory(prefix='ctools-hdfe-coef-') as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), 'hdfe_coef_' + str(parallel), source, openmp=parallel)


def test_hdfe_grouped_native():
    """One-pass projections on rows grouped by a fixed effect, bit for bit against
    the general passes."""
    source = (ROOT / 'tests/c/hdfe/hdfe_grouped.c').read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory(prefix='ctools-hdfe-grouped-') as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), 'hdfe_grouped_' + str(parallel), source, openmp=parallel)


def test_hdfe_missing_native():
    """Parallel missing screening and stable in-place compaction contracts."""
    source = (ROOT / "tests/c/hdfe/hdfe_missing.c").read_text(encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="ctools-hdfe-missing-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), "hdfe_missing_" + str(parallel), source, openmp=parallel)


def test_hdfe_numerics_native():
    """Weak FE connections must not be certified as converged by a zero CG step."""
    source = (ROOT / 'tests/c/hdfe/hdfe_numerics.c').read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory(prefix='ctools-hdfe-numerics-') as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), 'hdfe_numerics_' + str(parallel), source, openmp=parallel)


def test_hdfe_paths_native():
    """Analytic HDFE slope projections and detailed metadata contracts."""
    source=(ROOT/'tests/c/hdfe/hdfe_paths.c').read_text(encoding='utf-8')
    source=source.replace('#include "../support/newcommands_mock.h"',
        '#include "'+(ROOT/'tests/c/support/newcommands_mock.h').as_posix()+'"')
    with tempfile.TemporaryDirectory(prefix='ctools-hdfe-paths-') as tmp:
        for parallel in (False,True):
            run_test(Path(tmp),'hdfe_paths_'+str(parallel),source,openmp=parallel)


def test_hdfe_rounding_native():
    """Row-space conjugate gradient at the rounding of a column far from zero."""
    source = (ROOT / 'tests/c/hdfe/hdfe_rounding.c').read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory(prefix='ctools-hdfe-rounding-') as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), 'hdfe_rounding_' + str(parallel), source, openmp=parallel)


def test_hdfe_sample_parallel_native():
    """Parallel FE remap, factor renumbering, components and nesting contracts."""
    source = (ROOT / "tests/c/hdfe/hdfe_sample_parallel.c").read_text(encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="ctools-hdfe-sample-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), "hdfe_sample_parallel_" + str(parallel), source, openmp=parallel)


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
    "#define HDFE_COUNT_FAR_SLOTS 64\n"
    "#define HDFE_COUNT_BLOCK_ENTRIES 4096\n"
    "#define HDFE_SEEDED_TABLE_ENTRIES 1048576\n"
    "#define PPML_COUNT_TABLE_LEVELS 1048576\n"
)


def test_hdfe_sample_ordered_native():
    """HDFE sample construction that shares its steps' work, against a reference."""
    source = (ROOT / "tests/c/hdfe/hdfe_sample_ordered.c").read_text(encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="ctools-hdfe-ordered-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), "hdfe_sample_ordered_" + str(parallel), source, openmp=parallel)
        run_test(Path(tmp), "hdfe_sample_ordered_other", OTHER + source, openmp=True)


def test_bootstrap_engine_native():
    """Bootstrap draws (bsample fixtures from Stata), scheduling and summaries."""
    with tempfile.TemporaryDirectory(prefix="ctools-boot-") as tmp:
        run_test(Path(tmp), "boot_engine", harness("boot_engine"), ["hdfe/hdfe_boot.c"])
        # The scheduler's parallel path, where OpenMP is available
        if platform.system() != "Windows":
            run_test(
                Path(tmp), "boot_engine_omp", harness("boot_engine"), ["hdfe/hdfe_boot.c"],
                openmp=True,
            )


def test_wild_engine_native():
    """Wild-bootstrap statistics against a direct computation, enumeration, inversion."""
    with tempfile.TemporaryDirectory(prefix="ctools-wild-") as tmp:
        run_test(Path(tmp), "wild_engine", harness("wild_engine"), ["hdfe/hdfe_wild.c"])
        # The replicate loops' parallel paths, where OpenMP is available
        if platform.system() != "Windows":
            run_test(
                Path(tmp), "wild_engine_omp", harness("wild_engine"), ["hdfe/hdfe_wild.c"],
                openmp=True,
            )


def test_hdfe_failures_native():
    FIXTURES = ROOT / "tests/c/support"
    apple = platform.system() == "Darwin"
    env = dict(os.environ, ASAN_OPTIONS="detect_leaks=0", UBSAN_OPTIONS="halt_on_error=1")
    with tempfile.TemporaryDirectory(prefix="ctools-hdfe-failures-") as tmp:

        def build(name):
            binary = Path(tmp) / name
            flags = (
                ["-DSYSTEM=APPLEMAC", "-Wl,-dead_strip"]
                if apple
                else [
                    "-DSYSTEM=OPUNIX",
                    "-ffunction-sections",
                    "-fdata-sections",
                    "-Wl,--gc-sections",
                ]
            )
            compile_native(
                [
                    os.environ.get("CC", "/usr/bin/clang" if apple else "cc"),
                    "-std=gnu11",
                    "-O1",
                    "-g",
                    "-fno-fast-math",
                    "-ffp-contract=off",
                    "-fsanitize=" + os.environ.get("CTOOLS_SANITIZERS", "address,undefined"),
                    "-I",
                    str(ROOT / "src"),
                    "-I",
                    str(FIXTURES),
                    *flags,
                    str(unit(Path(tmp), "memory_" + name)),
                    "-lm",
                    "-pthread",
                    "-o",
                    str(binary),
                ],
                check=True,
                capture_output=True,
                text=True,
                cwd=ROOT,
            )
            return binary

        def run(binary, *args):
            result = subprocess.run(
                [str(binary), *map(str, args)],
                stdout=subprocess.PIPE,
                text=True,
                env=env,
                timeout=30,
            )
            if result.returncode:
                print(result.stdout, flush=True)
                result.check_returncode()
            return int(re.search("allocations=(\\d+)", result.stdout)[1])

        iv = build("iv")
        cases = 0
        for variant in [(0, 0, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]:
            count = run(iv, 0, *variant)
            for failure in range(1, count + 1):
                run(iv, failure, *variant)
                cases += 1
            print(
                f"PASS IV {variant}: {count} allocation failures, estimates and recovery",
                flush=True,
            )
        for save in (1, 2):
            run(iv, 0, 0, 0, 0, save)
            cases += 1
        for missing in (
            "__civreghdfe_has_cluster2",
            "__civreghdfe_tolerance",
            "__civreghdfe_center",
        ):
            run(iv, 0, 0, 0, 0, 0, missing)
            cases += 1
        print("PASS IV: failed scalar saves and unset configuration scalars are errors", flush=True)
        bins = build("bins_hdfe")
        for weighted in (0, 1):
            for first in (0, 1, 2):
                run(bins, 0, weighted, first)
            count = run(bins, 0, weighted)
            for failure in range(1, count + 1):
                run(bins, failure, weighted)
                cases += 1
            for maxiter in (0, 1):
                run(bins, 0, weighted, 0, maxiter)
        print(
            f"PASS batch HDFE: dummy-OLS parity, weighted orthogonality, column order, iteration limits; {cases} fault injections",
            flush=True,
        )
