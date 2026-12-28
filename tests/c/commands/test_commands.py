"""Command kernels and failure paths (C, no Stata)."""

import os
import platform
import tempfile
from pathlib import Path

import pytest

from tests import ROOT
from tests.harness.native import (SPI, UBSAN_HALT, build_and_run, compiler, harness, memory_sweep,
                                  release_ldflags, release_run, release_system, run, run_cleanup,
                                  run_program, run_test, sanitizer, system, unit, xlsx_flags)

ALLOC = (ROOT / "tests/c/support/alloc.h").read_text()
PARALLEL = pytest.mark.parametrize("parallel", [False, True], ids=["serial", "openmp"])


@pytest.mark.parametrize("name, parallel", [
    ("cmerge_keepusing_failures", False),
    ("encode_scalar_failures", False),
    ("sample_compact_failures", False),
    pytest.param("sample_compact_failures", True, marks=pytest.mark.skipif(
        platform.system() not in ("Windows", "Linux"), reason="the OpenMP build runs on Windows and Linux")),
    ("selection_snapshot", False),
], ids=["cmerge_keepusing", "encode_scalar", "sample_compact", "sample_compact-openmp", "selection_snapshot"])
def test_command_failure_paths_native(name, parallel):
    """Host errors and allocation failures propagate from cmerge, cencode, the samplers'
    compaction and the selection snapshot (no Stata license needed)."""
    with tempfile.TemporaryDirectory(prefix='ctools-command-failures-') as tmp:
        source = unit(Path(tmp), name)
        if parallel:
            release_run(tmp, name, source, extra=['-fopenmp'])
        else:
            release_run(tmp, name, source, libs=release_ldflags())
        print('PASS ' + name + (' OpenMP' if parallel else ''), flush=True)


def test_cpsmatch_publication_native():
    """cpsmatch's allocation and publication failures under the release flags."""
    # This fixture uses only ordinary allocation. The shared POSIX fault
    # allocator's aligned entry point must never run on Windows.
    preamble = ''
    if os.name == 'nt':
        preamble = '#include <stdlib.h>\n#include <malloc.h>\nstatic int posix_memalign(void **p,size_t a,size_t n){abort();}\n'
    with tempfile.TemporaryDirectory(prefix='ctools-command-failures-') as tmp:
        release_run(tmp, 'publication', preamble + ALLOC + '\n' + harness('cpsmatch_paths_oom'), ['ctools_cancel.c'])
        print('PASS matching allocation and publication failures', flush=True)


def test_interpolate_split_rangejoin_failures_native():
    """The interpolate, split and range-join commands under the release flags."""
    with tempfile.TemporaryDirectory(prefix='ctools-command-failures-') as tmp:
        release_run(tmp, 'publication', harness('interpolate_split_rangejoin'), ['ctools_parse.c'])


@pytest.mark.parametrize("bootstrap", [False, True], ids=["csample", "cbsample"])
def test_memory_sampling_native(bootstrap):
    """csample and cbsample (memory_sampling.c) under every allocation failure, three store
    failures, and each result publication failing in turn (r(459); none failing: 0)."""
    publications = 11 if bootstrap else 10
    # minimum: the five allocations counted on Windows (MinGW), less two for other platforms
    memory_sweep("bootstrap" if bootstrap else "sampling", "sampling", ["-DBOOTSTRAP"] if bootstrap else [],
                 runs=[((0, 0, failure), 459 if failure else 0) for failure in range(publications + 1)],
                 minimum=3)


def test_memory_rangestat_native():
    """crangestat (memory_rangestat.c) under every allocation failure and three store failures.

    Each run also checks malformed range-bound source indices and every range-statistic
    scalar publication.
    """
    # minimum: about half the 169 allocations counted on Windows (MinGW)
    memory_sweep("rangestat", minimum=84)


@PARALLEL
def test_cbsample_idpass_native(parallel):
    """cbsample's id pass under failed allocations, reads, stores and Break, serial and OpenMP.

    The cbsample, cdecode, cdestring, cencode, crangestat and csample parity cases also check
    quoted ignore characters, scalar-name collisions,
    excluded outliers, exact and overflowing interval bounds, cluster-sorted size expressions,
    and bootstrap rollback after a real maxvar failure or injected drop/expand/id-pass/Break
    errors. The destring native fixture additionally checks long-decimal allocation failure and
    aggregate counts above INT_MAX without allocating billion-row datasets.
    """
    with tempfile.TemporaryDirectory(prefix="ctools-cbsample-rangestat-") as tmp:
        run_test(Path(tmp), "bootstrap_idpass_" + str(parallel), harness("cbsample_idpass"),
                 modules=("ctools_parse.c",), openmp=parallel)


@PARALLEL
def test_bins_paths_native(parallel):
    """Binscatter transformation, prediction and allocation sanitizer coverage.

    Covers external bin labels beyond the signed-int range, weighted median ties, sampled
    quantiles, few-value polynomials, collinear controls, absorbed effects, allocation failures,
    and parallel block reductions.
    """
    run_program('ctools-bins-paths-', 'bins_paths', parallel)


def test_cbinscatter_matrix_failures_native():
    """cbinscatter's matrix stores fail cleanly."""
    with tempfile.TemporaryDirectory(prefix="ctools-host-errors-") as tmp:
        run_test(Path(tmp), "matrix_store_failures", SPI + harness("cbinscatter_matrix_failures.c"))


def test_cbinscatter_discrete_capacity_native():
    """cbinscatter's capacity limit for discrete bins."""
    with tempfile.TemporaryDirectory(prefix="ctools-host-errors-") as tmp:
        run_test(Path(tmp), "discrete_capacity", SPI + ALLOC + "\n" + harness("cbinscatter_discrete_capacity.c"))


def test_cbinscatter_rank_solve_native():
    """Failed allocations in the collinear solve clean up."""
    with tempfile.TemporaryDirectory(prefix="ctools-failure-cleanup-") as directory:
        run_cleanup(Path(directory), "rank_solve", harness("fault_alloc.c") + harness("cbinscatter_rank_solve.c"))


def test_cmerge_key_type_guard_native():
    """Failed allocations around cmerge's key types clean up."""
    with tempfile.TemporaryDirectory(prefix="ctools-failure-cleanup-") as directory:
        run_cleanup(Path(directory), "key_type_guard",
                    harness("fault_alloc.c") + harness("cmerge_key_type_guard.c"))


@PARALLEL
def test_cmerge_rows_native(parallel):
    """cmerge's planned rows equal those of the plain sorted join."""
    with tempfile.TemporaryDirectory(prefix="ctools-cmerge-rows-") as directory:
        run_test(Path(directory), "cmerge_rows", harness("cmerge_rows.c"),
                 ["ctools_sort_pairs.c"], openmp=parallel)


@PARALLEL
def test_cfuzzyjoin_kernels_native(parallel):
    """cfuzzyjoin's string kernels (Levenshtein, soundex, grams, profiles)
    against references."""
    run_program("ctools-cfuzzyjoin-kernels-", "cfuzzyjoin_kernels", parallel)


@PARALLEL
def test_cgeonear_paths_native(parallel):
    """cgeonear's k-d tree search against brute force, and its distance kernels."""
    run_program("ctools-cgeonear-paths-", "cgeonear_paths", parallel)


def test_cineq_kernels_native():
    """cineq's kernels: parser, sort, statistics, sources and bootstrap."""
    with tempfile.TemporaryDirectory(prefix='ctools-cineq-kernels-') as tmp:
        run_test(Path(tmp), 'cineq_kernels', harness('cineq_kernels'), openmp=True)


@PARALLEL
def test_cjoinby_paths_native(parallel):
    """cjoinby key index and output plan against a brute-force join."""
    run_program("ctools-cjoinby-paths-", "cjoinby_paths", parallel)


@PARALLEL
def test_cpsmatch_paths_native(parallel):
    with tempfile.TemporaryDirectory(prefix="ctools-cpsmatch-paths-") as tmp:
        run_test(Path(tmp), "cpsmatch_paths_" + str(parallel), ALLOC + "\n" + harness("cpsmatch_paths.c"),
                 openmp=parallel)


def test_cpsmatch_paths_oom_native():
    with tempfile.TemporaryDirectory(prefix="ctools-cpsmatch-paths-") as tmp:
        run_test(Path(tmp), "cpsmatch_paths_oom", ALLOC + "\n" + harness("cpsmatch_paths_oom.c"), openmp=True)


def test_cpsmatch_kdirect_growth_native():
    """cpsmatch's workspace growth under failed allocations (the XLSX programs' ASan recipe)."""
    with tempfile.TemporaryDirectory(prefix="ctools-xlsx-match-range-") as tmp:
        build_and_run(Path(tmp), "match_oom", unit(Path(tmp), "cpsmatch_kdirect_growth"), [],
                      flags=xlsx_flags(), cc=compiler("cc"), env=UBSAN_HALT, timeout=600)


def test_crangestat_prefix_cancellation_native():
    """crangestat's prefix sums (the XLSX programs' ASan recipe)."""
    with tempfile.TemporaryDirectory(prefix="ctools-xlsx-match-range-") as tmp:
        build_and_run(Path(tmp), "range", unit(Path(tmp), "crangestat_prefix_cancellation"), [],
                      flags=xlsx_flags(), cc=compiler("cc"), env=UBSAN_HALT, timeout=600)


@PARALLEL
def test_creplace_paths_native(parallel):
    """creplace's recognizer and checked stores, serial and parallel."""
    # An #include, not the program's text: creplace_paths.c names no own includes.
    source = '#include "' + (ROOT / "tests/c/commands/creplace_paths.c").as_posix() + '"\n'
    with tempfile.TemporaryDirectory(prefix="ctools-creplace-") as tmp:
        run_test(Path(tmp), f"creplace_{parallel}", source, openmp=parallel)


def test_cgenerate_kernels_native():
    """The expression engine of cgenerate and creplace: Stata's definition of each operator and
    function bit for bit, precedence, refusals, by-groups, subscripts and strings."""
    with tempfile.TemporaryDirectory(prefix="ctools-cgenerate-") as tmp:
        run_test(Path(tmp), "cgenerate_kernels", harness("cgenerate_kernels"))


def test_expression_imports_native():
    """The check before exact math where Stata imports no C library function (Windows, Linux)."""
    with tempfile.TemporaryDirectory(prefix="ctools-expression-imports-") as tmp:
        run_test(Path(tmp), "expression_imports", harness("expression_imports"))


@PARALLEL
def test_csummarize_engine_native(parallel):
    """csummarize against a one-value-at-a-time reference, bit for bit: weights, markers, if
    conditions, products, by-groups, refused weights and Break; the same bits from every
    number of threads and vector width."""
    with tempfile.TemporaryDirectory(prefix="ctools-csummarize-") as tmp:
        run_test(Path(tmp), "csummarize_engine", harness("csummarize_engine"), openmp=parallel)
        if platform.machine().lower() in ("x86_64", "amd64"):
            run(Path(tmp) / "csummarize_engine", env={"CTOOLS_FASTMATH_ISA": "sse2"})


def test_csummarize_memory_native():
    """csummarize returns 920 and frees everything when any one allocation fails."""
    with tempfile.TemporaryDirectory(prefix="ctools-csummarize-") as tmp:
        run_test(Path(tmp), "csummarize_faults", "#define CSE_FAULTS\n" + harness("csummarize_engine"))


def test_csql_paths_native():
    """csql without DuckDB: SQL scanning, COPY, names, JSON, dates, distributions,
    Parquet metadata, a table scan after a Break."""
    with tempfile.TemporaryDirectory(prefix='ctools-csql-paths-') as tmp:
        run_test(Path(tmp), 'csql_paths', harness('csql_paths'))


@PARALLEL
def test_destring_paths_native(parallel):
    """Destring production conversion and failure-path sanitizer coverage.

    Exercises the production converter and numeric parser with independent expected values,
    serial/OpenMP execution, and allocation/store/result-publication failures.
    """
    modules = ["ctools_parse.c"]
    if platform.system() == "Windows":
        # MinGW resolves the unused sort and arena references in ctools_types.c,
        # which this fixture includes for the numeric parser.
        modules.append("ctools_arena.c")
        modules.extend(p for p in sorted((ROOT / "src").glob("ctools_sort_*.c"))
                       if p.name != "ctools_sort_pairs.c")
    run_program("ctools-destring-paths-", "destring_paths", parallel, modules=modules)


def test_encode_label_file_native():
    with tempfile.TemporaryDirectory(prefix="ctools-encode-labels-") as tmp:
        run_test(Path(tmp), "encode_label_file", harness("encode_label_file.c"), ["ctools_arena.c"])


def test_encode_signed_labels_native():
    """Signed value labels through the encoder's store."""
    with tempfile.TemporaryDirectory(prefix="ctools-host-errors-") as tmp:
        run_test(Path(tmp), "signed_labels", harness("encode_signed_labels.c"), ["ctools_arena.c"])


def test_group_moments_native():
    with tempfile.TemporaryDirectory(prefix="ctools-group-moments-") as tmp:
        run_test(
            Path(tmp),
            "group_moments",
            harness("group_moments.c"),
            ["crangestat/crangestat_kernels.c"],
        )


@PARALLEL
def test_cstatsby_kernels_native(parallel):
    """cstatsby's grouped kernels: summarize's moments (weighted and not), regress's
    coefficients and fit against long double references, mean and count, the samples
    left to Stata or failed, and regress's block sums, the same on one thread and four."""
    with tempfile.TemporaryDirectory(prefix="ctools-cstatsby-kernels-") as tmp:
        run_test(Path(tmp), "cstatsby_kernels_" + str(parallel), harness("cstatsby_kernels.c"),
                 ["cstatsby/cstatsby_stats.c", "ctools_ols.c"], openmp=parallel)


@pytest.mark.parametrize("case", ["COLLAPSE", "RANGE", "WINSOR", "EGEN"])
def test_percentile_boundaries_native(case):
    """Distinct collapse/_pctile/gstats rules and rare cegen overflow repair.

    Use the release floating-point contract, assertions on all platforms,
    and fatal undefined-behavior diagnostics where the toolchain supports it.
    """
    flags = ["-std=c11", "-O2", "-flto", "-UNDEBUG", "-fno-sanitize-recover=all",
             "-fno-fast-math", "-ffp-contract=off",
             "-ffunction-sections", "-fdata-sections", "-I" + str(ROOT / "src"), *release_system("undefined")]
    with tempfile.TemporaryDirectory(prefix="ctools-percentile-boundaries-") as tmp:
        source = unit(Path(tmp), "percentile_boundaries")
        build_and_run(tmp, case + (".exe" if os.name == "nt" else ""), source, flags=[*flags, "-DTEST_" + case],
                      cc=compiler("cc", split=True, test_cc=True), libs=["-lm"])
        print("PASS percentile boundaries " + case, flush=True)


@PARALLEL
def test_labels_paths_native(parallel):
    """Full encoder/decoder protocol and failure-path native coverage.

    Exercises the production encoder and decoder, including 200,001-row worker paths, existing-
    label mappings, malformed protocols and allocation/transfer/publication failures. The label-
    file writer has its own framing tests; this one checks what the encoder passes to the writer
    and how it handles a writer failure. For licensed wrapper checks, include
    publication_fault.h in cencode_impl.c and cdecode_impl.c in a separate serial plugin and run
    tests/stata/lib/manual/labels_publication.do with the fault-plugin environment variables
    above. It checks encoding rollback and decoding's complete Stata fallback after each
    result-save failure.
    """
    run_program('ctools-labels-paths-', 'labels_paths', parallel)


@PARALLEL
def test_match_winsor_optimizations_native(parallel):
    with tempfile.TemporaryDirectory(prefix="ctools-match-winsor-") as tmp:
        run_test(
            Path(tmp),
            "match_winsor_" + str(parallel),
            harness("match_winsor_optimizations.c"),
            openmp=parallel,
        )


def split_recipe(tmp, source):
    """-O1 -g under UBSan (CTOOLS_SANITIZERS) with ctools_parse.c, for the split programs."""
    flags = ["-std=c11", "-O1", "-g", *sanitizer(), "-fno-omit-frame-pointer", "-fno-fast-math", "-ffp-contract=off", "-Wno-unknown-pragmas",
             "-I", str(ROOT / "src"), *system(gc=False, dead_strip=False, lookup=False)]
    build_and_run(tmp, "test", source, ["ctools_parse.c"], flags=flags, libs=["-lm"])


@PARALLEL
def test_newcommands_paths_native(parallel):
    """Grouped/parallel correctness and publication/allocator failure coverage.

    Checks grouped linear/cubic interpolation, split token bytes, ordered range joins,
    allocation and publication failures, and the join output-size boundary. It runs serial and
    OpenMP variants with independent expected results. For the corresponding licensed rollback
    fixture, build a separate **serial** plugin with tests/c/support/publication_fault.h
    included after the normal headers in cinterpolate_impl.c, csplit_impl.c and
    crangejoin_impl.c; set CTOOLS_TEST_PUBLICATION_PLUGIN=1 and point CTOOLS_TEST_PLUGIN_DIR at
    that plugin before running tests/stata/lib/manual/newcommands_publication.do.
    """
    run_program('ctools-newcommands-paths-', 'newcommands_paths', parallel, modules=('ctools_parse.c',))


def test_split_tokens_native():
    """csplit's in-place token storage, after the whole interpolate/split/range-join program
    (interpolate_split_rangejoin.c), whose main() it runs first."""
    with tempfile.TemporaryDirectory(prefix="ctools-split-tokens-") as tmp:
        split_recipe(tmp, "#define CTOOLS_HARNESS_MAIN original_main\n" + harness("interpolate_split_rangejoin.c")
                     + "\n#undef CTOOLS_HARNESS_MAIN\n" + harness("split_tokens.c"))


def test_winsor_transport_native():
    with tempfile.TemporaryDirectory(prefix="ctools-winsor-transport-") as tmp:
        run_test(Path(tmp), "winsor_transport", ALLOC + "\n" + harness("winsor_transport.c"), openmp=True)
