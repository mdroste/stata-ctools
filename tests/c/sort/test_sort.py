"""Sorting engines, csort's recovery paths and the shared stable order (C, no Stata)."""

import os
import platform
import tempfile
from pathlib import Path

import pytest

from tests import ROOT
from tests.harness.native import (build, build_and_run, compiler, darwin, harness, libm, memory_build,
                                  memory_run, openmp_flags, release_ldflags, release_run, run,
                                  run_cleanup, run_o3, sanitizer, sort_source, source_root, system,
                                  team_openmp, unit)

ENV = {"ASAN_OPTIONS": "detect_leaks=0:abort_on_error=1",
       "UBSAN_OPTIONS": "halt_on_error=1:print_stacktrace=1"}
PARALLEL = pytest.mark.parametrize("omp", [False, True], ids=["serial", "openmp"])


def engine_flags(omp, src, *extra, optional=True, **tail):
    """-O1 -g with the sanitizers, for the engines' own programs."""
    return ["-std=c11", "-O1", "-g", "-fno-fast-math", "-fno-omit-frame-pointer", *extra,
            "-pthread", "-I", str(src), *sanitizer(optional=optional), *system(**tail),
            *openmp_flags(omp)]


@PARALLEL
def test_counting_sort_native(omp):
    src = source_root()
    with tempfile.TemporaryDirectory(prefix="ctools-counting-sort-") as tmp:
        build_and_run(tmp, "test-omp" if omp else "test-serial", harness("counting_sort.c"),
                      ["ctools_arena.c"], cc=compiler(split=True), src=src,
                      flags=engine_flags(omp, src, lookup=False, gc=False), env=ENV, timeout=300)
        print(f"PASS counting_sort openmp={omp}", flush=True)


@PARALLEL
def test_csort_ordered_native(omp):
    _run_csort_native("csort_ordered.c", omp)


@PARALLEL
def test_csort_recovery_native(omp):
    _run_csort_native("csort_recovery", omp, ("ctools_arena.c", "ctools_platform.c", "ctools_threads.c"))


@PARALLEL
def test_csort_stream_recovery_native(omp):
    _run_csort_native("csort_stream_recovery", omp, ("ctools_arena.c", "ctools_platform.c", "ctools_threads.c"))


def _run_csort_native(case, omp, modules=()):
    src = source_root()
    with tempfile.TemporaryDirectory(prefix="ctools-csort-ordered-") as tmp:
        flags = engine_flags(omp, src, "-ffunction-sections", "-fdata-sections", sections=False)
        binary = build(tmp, "test-" + str(omp), harness(case), modules, flags=flags,
                       cc=compiler(split=True), src=src)
        for runtime_limit in (8, 2) if omp else (1,):
            run(binary, env={**ENV, "OMP_THREAD_LIMIT": str(runtime_limit)}, timeout=120)
            print(f"PASS {case} openmp={omp} limit={runtime_limit}", flush=True)


@PARALLEL
def test_msd_sort_native(omp):
    src = source_root()
    implementation = Path(os.environ.get("CTOOLS_MSD_SOURCE", src / "ctools_sort_radix_msd.c"))
    with tempfile.TemporaryDirectory(prefix="ctools-msd-sort-") as tmp:
        binary = build(tmp, "test-omp" if omp else "test-serial", harness("msd_sort.c"),
                       [implementation], cc=compiler(split=True), src=src,
                       flags=engine_flags(omp, src, lookup=False, gc=False))
        environments = ({}, {"OMP_THREAD_LIMIT": "2", "OMP_DYNAMIC": "TRUE"}) if omp else ({},)
        for constrained in environments:
            run(binary, env={**ENV, **constrained}, timeout=300)
            print(f"PASS msd_sort openmp={omp} constrained={bool(constrained)}", flush=True)


def test_order_parallel_native():
    omp = openmp_flags()
    runtime = omp[-1:] if darwin() else []  # libomp.a follows the sources
    flags = ["-std=c11", "-O2", "-g", "-fsanitize=undefined", "-fno-fast-math", "-ffp-contract=off",
             "-Wall", "-Wextra", "-Werror", "-I", str(ROOT / "src"),
             *system(gc=False, dead_strip=False, lookup=False), *omp[: len(omp) - len(runtime)]]
    with tempfile.TemporaryDirectory(prefix="ctools-order-") as tmp:
        build_and_run(tmp, "test", harness("order_parallel.c"), ["ctools_order.c"], flags=flags,
                      libs=[*runtime, "-lm"], envs=[None, {"OMP_THREAD_LIMIT": "2"}], timeout=120)


def test_sort_oom_native():
    """Radix and permutation allocation failures."""
    COMMON = harness("sort_alloc.c")
    allocator_types = {"radix_context": "radix_sort_context_t",
                       "string_context": "string_sort_context_t", "msd_context": "msd_sort_context_t"}
    with tempfile.TemporaryDirectory(prefix="ctools-sort-oom-") as tmp:
        directory = Path(tmp)
        for module, allocators in [
            ("ctools_sort_radix_lsd.c", ["radix_context", "string_context"]),
            ("ctools_sort_radix_msd.c", ["msd_context"]),
        ]:
            body = COMMON + f'\n#include "{module}"\nint main(void) {{\n'
            for allocator in allocators:
                kind = allocator_types[allocator]
                body += (
                    f"\n    calls = 0; fail_at = 0;\n    {kind} *ctx_{allocator} = {allocator}_alloc(4);\n"
                    f"    assert(ctx_{allocator});\n    int count_{allocator} = calls;\n"
                    f"    assert(count_{allocator} > 0);\n"
                    f"    {allocator}_free(ctx_{allocator});\n    assert(live == 0);\n"
                    f"    for (int failure = 1; failure <= count_{allocator}; failure++) {{\n"
                    f"        calls = 0; fail_at = failure;\n        ctx_{allocator} = {allocator}_alloc(4);\n"
                    f"        assert(!ctx_{allocator});\n        assert(live == 0);\n    }}\n"
                )
            run_o3(directory, "test_" + module[:-2], body + "return 0; }\n")
        run_o3(directory, "permutation_allocations", COMMON + harness("permutation_apply_oom.c"), openmp=True)


@PARALLEL
def test_sort_keys_native(omp):
    with tempfile.TemporaryDirectory(prefix="ctools-sort-keys-native-") as tmp:
        flags = ["-std=c11", "-O1", "-g", "-fno-fast-math", "-fno-omit-frame-pointer", *sanitizer(),
                 "-pthread", "-I", str(ROOT / "src"), *system(), *libm(), *openmp_flags(omp)]
        build_and_run(tmp, "test-" + str(omp), harness("sort_keys_native.c"),
                      ["ctools_sort_radix_lsd.c"], flags=flags, libs=(), env=ENV, timeout=300)
        print(f"PASS sort_keys openmp={omp}", flush=True)


@PARALLEL
def test_sort_records_wide_native(omp):
    """The record sort on strings wider than 16 bytes, and the shared ordered-input screen."""
    with tempfile.TemporaryDirectory(prefix="ctools-sort-records-wide-") as tmp:
        flags = ["-std=c11", "-O1", "-g", "-fno-fast-math", "-fno-omit-frame-pointer", *sanitizer(),
                 "-pthread", "-I", str(ROOT / "src"), *system(), *libm(), *openmp_flags(omp)]
        build_and_run(tmp, "test-" + str(omp), harness("sort_records_wide.c"),
                      ["ctools_sort_radix_lsd.c"], flags=flags, libs=(), env=ENV, timeout=300)
        print(f"PASS sort_records_wide openmp={omp}", flush=True)


@PARALLEL
@pytest.mark.parametrize("engine", ["merge", "ips4o", "sample"])
def test_sort_engine_work_native(engine, omp):
    """Merge-engine strlen work, IPS4o progress on equal keys, parallel scratch."""
    src = source_root()
    with tempfile.TemporaryDirectory(prefix="ctools-sort-work-") as tmp:
        build_and_run(tmp, f"{engine}-{'omp' if omp else 'serial'}", harness(f"sort_work_{engine}"),
                      cc=compiler(split=True), src=src, env=ENV, timeout=300,
                      flags=engine_flags(omp, src, gc=False, dead_strip=False, lookup=False))
        print(f"PASS sort engine work {engine} openmp={omp}", flush=True)


def test_sort_fault_cleanup_and_teams_native():
    """Failed allocations in the sample and merge sorts clean up, and every sort covers
    every row under limited OpenMP teams."""
    with tempfile.TemporaryDirectory(prefix="ctools-failure-cleanup-") as directory:
        tmp = Path(directory)
        for alg, num, string in [
            ("sample", "sample_sort_numeric_impl(order,keys,128,4)",
             "sample_sort_string_impl(order,strings,128,4,2)"),
            ("merge", "parallel_merge_sort_numeric(order,keys,128,4)",
             "parallel_merge_sort_string(order,strings,128,4,2)"),
        ]:
            run_cleanup(tmp, alg + "_faults", sort_source(alg, numeric=num, string=string))
        for alg in ["sample", "merge", "radix_lsd", "counting", "ips4o"]:
            source = sort_source(alg)
            extra = [ROOT / "src/ctools_arena.c"] if alg in ("counting", "ips4o") else []
            run_cleanup(tmp, alg + "_noomp", source, extra)
            for limit in ["1", "2"]:
                run_cleanup(tmp, alg + "_team" + limit, source, team_openmp() + extra,
                            {"OMP_THREAD_LIMIT": limit, "OMP_DYNAMIC": "TRUE"})


@pytest.mark.parametrize("omp", [False, pytest.param(True, marks=pytest.mark.skipif(
    platform.system() != "Linux", reason="the OpenMP build runs on Linux"))], ids=["serial", "openmp"])
def test_csort_stream_faults_native(omp):
    """Host errors and allocation failures propagate from csort's stream (release flags)."""
    with tempfile.TemporaryDirectory(prefix="ctools-command-failures-") as tmp:
        source = unit(Path(tmp), "csort_stream_faults")
        if omp:
            release_run(tmp, "csort_stream_faults", source, extra=["-fopenmp"])
        else:
            release_run(tmp, "csort_stream_faults", source, libs=release_ldflags())
        print("PASS csort_stream_faults" + (" OpenMP" if omp else ""), flush=True)


def test_memory_timsort_native():
    with tempfile.TemporaryDirectory(prefix="ctools-memory-safety-") as tmp:
        memory_run(memory_build(tmp, "timsort"))
        print("timsort: passed", flush=True)
