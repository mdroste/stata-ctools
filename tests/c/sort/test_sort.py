"""Sorting engines, csort's recovery paths and the shared stable order (C, no Stata)."""

import argparse
import os
import platform
import shlex
import subprocess
import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.native import compile_native, harness, openmp_prefix, sort_source


def test_counting_sort_native():
    with tempfile.TemporaryDirectory(prefix="ctools-counting-sort-") as temporary:
        directory = Path(temporary)
        source = directory / "test.c"
        source.write_text(harness("counting_sort.c"))
        source_root = Path(os.environ.get("CTOOLS_TEST_SOURCE", ROOT / "src"))
        for omp in (False, True):
            binary = directory / ("test-omp" if omp else "test-serial")
            flags = [
                "-std=c11",
                "-O1",
                "-g",
                "-fno-fast-math",
                "-fno-omit-frame-pointer",
                "-pthread",
                "-I",
                str(source_root),
            ]
            sanitizers = os.environ.get("CTOOLS_SANITIZERS", "undefined")
            if sanitizers:
                flags += ["-fsanitize=" + sanitizers]
            if platform.system() == "Darwin":
                flags += ["-DSYSTEM=APPLEMAC", "-D_DARWIN_C_SOURCE", "-Wl,-dead_strip"]
                if omp:
                    prefix = str(openmp_prefix())
                    flags += [
                        "-Xpreprocessor",
                        "-fopenmp",
                        "-I",
                        prefix + "/include",
                        prefix + "/lib/libomp.a",
                    ]
            else:
                flags += ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE"]
                if omp:
                    flags += ["-fopenmp"]
            compiler = shlex.split(os.environ.get("CC", "clang"))
            libraries = [] if platform.system() == "Darwin" else ["-lm"]
            compile_native(
                [
                    *compiler,
                    *flags,
                    str(source),
                    str(source_root / "ctools_arena.c"),
                    *libraries,
                    "-o",
                    str(binary),
                ],
                check=True,
            )
            subprocess.run(
                [str(binary)],
                check=True,
                timeout=300,
                env=dict(
                    os.environ,
                    ASAN_OPTIONS="detect_leaks=0:abort_on_error=1",
                    UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1",
                ),
            )
            print(f"PASS counting_sort openmp={omp}", flush=True)


def test_csort_ordered_native():
    _run_csort_native("csort_ordered.c")


def test_csort_recovery_native():
    _run_csort_native("csort_recovery", ("ctools_arena.c", "ctools_platform.c", "ctools_threads.c"))


def test_csort_stream_recovery_native():
    _run_csort_native("csort_stream_recovery", ("ctools_arena.c", "ctools_platform.c", "ctools_threads.c"))


def _run_csort_native(case, modules=()):
    source_dir = Path(os.environ.get("CTOOLS_TEST_SOURCE", ROOT / "src"))
    with tempfile.TemporaryDirectory(prefix="ctools-csort-ordered-") as tmp:
        directory = Path(tmp)
        source = directory / "test.c"
        source.write_text(harness(case))
        for omp in (False, True):
            binary = directory / ("test-" + str(omp))
            flags = [
                "-std=c11",
                "-O1",
                "-g",
                "-fno-fast-math",
                "-fno-omit-frame-pointer",
                "-ffunction-sections",
                "-fdata-sections",
                "-pthread",
                "-I",
                str(source_dir),
            ]
            sanitizers = os.environ.get("CTOOLS_SANITIZERS", "undefined")
            if sanitizers:
                flags += ["-fsanitize=" + sanitizers]
            if platform.system() == "Darwin":
                flags += [
                    "-DSYSTEM=APPLEMAC",
                    "-D_DARWIN_C_SOURCE",
                    "-Wl,-dead_strip",
                    "-Wl,-undefined,dynamic_lookup",
                ]
                if omp:
                    prefix = str(openmp_prefix())
                    flags += [
                        "-Xpreprocessor",
                        "-fopenmp",
                        "-I",
                        prefix + "/include",
                        prefix + "/lib/libomp.a",
                    ]
            else:
                flags += ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE", "-Wl,--gc-sections"]
                if omp:
                    flags += ["-fopenmp"]
            compiler = shlex.split(os.environ.get("CC", "clang"))
            libraries = [] if platform.system() == "Darwin" else ["-lm"]
            compile_native(
                [*compiler, *flags, str(source), *[str(source_dir / m) for m in modules],
                 *libraries, "-o", str(binary)], check=True
            )
            for runtime_limit in (8, 2) if omp else (1,):
                subprocess.run(
                    [str(binary)],
                    check=True,
                    timeout=120,
                    env=dict(
                        os.environ,
                        ASAN_OPTIONS="detect_leaks=0:abort_on_error=1",
                        UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1",
                        OMP_THREAD_LIMIT=str(runtime_limit),
                    ),
                )
                print(f"PASS {case} openmp={omp} limit={runtime_limit}", flush=True)


def test_msd_sort_native():
    with tempfile.TemporaryDirectory(prefix="ctools-msd-sort-") as temporary:
        directory = Path(temporary)
        source = directory / "test.c"
        source.write_text(harness("msd_sort.c"))
        (directory / "sort_keys_native.c").write_text(harness("sort_keys_native.c"))
        source_root = Path(os.environ.get("CTOOLS_TEST_SOURCE", ROOT / "src"))
        implementation = Path(
            os.environ.get("CTOOLS_MSD_SOURCE", source_root / "ctools_sort_radix_msd.c")
        )
        for omp in (False, True):
            binary = directory / ("test-omp" if omp else "test-serial")
            flags = [
                "-std=c11",
                "-O1",
                "-g",
                "-fno-fast-math",
                "-fno-omit-frame-pointer",
                "-pthread",
                "-I",
                str(source_root),
            ]
            sanitizers = os.environ.get("CTOOLS_SANITIZERS", "undefined")
            if sanitizers:
                flags += ["-fsanitize=" + sanitizers]
            if platform.system() == "Darwin":
                flags += ["-DSYSTEM=APPLEMAC", "-D_DARWIN_C_SOURCE", "-Wl,-dead_strip"]
                if omp:
                    prefix = str(openmp_prefix())
                    flags += [
                        "-Xpreprocessor",
                        "-fopenmp",
                        "-I",
                        prefix + "/include",
                        prefix + "/lib/libomp.a",
                    ]
            else:
                flags += ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE"]
                if omp:
                    flags += ["-fopenmp"]
            compiler = shlex.split(os.environ.get("CC", "clang"))
            libraries = [] if platform.system() == "Darwin" else ["-lm"]
            compile_native(
                [
                    *compiler,
                    *flags,
                    str(source),
                    str(implementation),
                    *libraries,
                    "-o",
                    str(binary),
                ],
                check=True,
            )
            environments = ({}, {"OMP_THREAD_LIMIT": "2", "OMP_DYNAMIC": "TRUE"}) if omp else ({},)
            for constrained in environments:
                subprocess.run(
                    [str(binary)],
                    check=True,
                    timeout=300,
                    env=dict(
                        os.environ,
                        ASAN_OPTIONS="detect_leaks=0:abort_on_error=1",
                        UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1",
                        **constrained,
                    ),
                )
                print(f"PASS msd_sort openmp={omp} constrained={bool(constrained)}", flush=True)


def test_order_parallel(argv=()):
    SOURCE = harness("order_parallel.c")
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-root", type=Path, default=ROOT)
    args = parser.parse_args(argv)
    with tempfile.TemporaryDirectory(prefix="ctools-order-") as tmp:
        cfile = Path(tmp) / "test.c"
        binary = Path(tmp) / "test"
        cfile.write_text(SOURCE)
        flags = [
            "-std=c11",
            "-O2",
            "-g",
            "-fsanitize=undefined",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-I",
            str(args.source_root / "src"),
        ]
        if platform.system() == "Darwin":
            prefix = openmp_prefix()
            flags += [
                "-DSYSTEM=APPLEMAC",
                "-D_DARWIN_C_SOURCE",
                "-Xpreprocessor",
                "-fopenmp",
                "-I",
                str(prefix / "include"),
            ]
            libs = [str(prefix / "lib/libomp.a")]
        else:
            flags += ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE", "-fopenmp"]
            libs = []
        compile_native(
            [
                os.environ.get("CC", "clang"),
                *flags,
                str(cfile),
                str(args.source_root / "src/ctools_order.c"),
                *libs,
                "-lm",
                "-o",
                str(binary),
            ],
            check=True,
        )
        subprocess.run([str(binary)], check=True, timeout=120)
        subprocess.run(
            [str(binary)], env={**os.environ, "OMP_THREAD_LIMIT": "2"}, check=True, timeout=120
        )


def test_sort_oom_compensated_sum_native():
    """Radix and permutation allocation failures, and compensated summation."""
    CC = os.environ.get("CC", "clang")
    COMMON = harness("sort_alloc.c")

    def run_test(directory, name, source, *, openmp=False, sanitize=True):
        cfile = directory / f"{name}.c"
        binary = directory / name
        cfile.write_text(source)
        flags = ["-std=c11", "-O3", "-fno-fast-math", "-ffp-contract=off", "-I", str(ROOT / "src")]
        if sanitize:
            flags += [
                "-fsanitize=" + os.environ.get("CTOOLS_SANITIZERS", "undefined"),
                "-fno-omit-frame-pointer",
            ]
        libraries = []
        if platform.system() == "Darwin":
            flags += [
                "-DSYSTEM=APPLEMAC",
                "-D_DARWIN_C_SOURCE",
                "-Wl,-dead_strip",
                "-Wl,-undefined,dynamic_lookup",
            ]
            if openmp:
                prefix = os.environ.get("LIBOMP_PREFIX")
                if not prefix:
                    prefix = subprocess.check_output(
                        ["brew", "--prefix", "libomp"], text=True
                    ).strip()
                flags += [
                    "-Xpreprocessor",
                    "-fopenmp",
                    "-I",
                    prefix + "/include",
                    "-L",
                    prefix + "/lib",
                    "-lomp",
                ]
        else:
            flags += [
                "-DSYSTEM=STUNIX",
                "-ffunction-sections",
                "-fdata-sections",
                "-Wl,--gc-sections",
            ]
            libraries = ["-lm"]
            if openmp:
                flags += ["-fopenmp"]
        compile_native([CC, *flags, str(cfile), *libraries, "-o", str(binary)], check=True)
        subprocess.run([str(binary)], check=True, timeout=60)
        print(f"PASS {name}", flush=True)

    with tempfile.TemporaryDirectory(prefix="ctools-sort-oom-") as tmp:
        directory = Path(tmp)
        run_test(directory, "compensated_sum", harness("compensated_sum.c"))
        for module, allocators in [
            ("ctools_sort_radix_lsd.c", ["radix_context", "string_context"]),
            ("ctools_sort_radix_msd.c", ["msd_context"]),
        ]:
            body = COMMON + f'\n#include "{module}"\nint main(void) {{\n'
            for allocator in allocators:
                body += f"\n    calls = 0; fail_at = 0;\n    {allocator}_t *ctx_{allocator} = {allocator}_alloc(4);\n    assert(ctx_{allocator});\n    int count_{allocator} = calls;\n    {allocator}_free(ctx_{allocator});\n    assert(live == 0);\n    for (int failure = 1; failure <= count_{allocator}; failure++) {{\n        calls = 0; fail_at = failure;\n        ctx_{allocator} = {allocator}_alloc(4);\n        assert(!ctx_{allocator});\n        assert(live == 0);\n    }}\n".replace(
                    f"{allocator}_t",
                    {
                        "radix_context": "radix_sort_context_t",
                        "string_context": "string_sort_context_t",
                        "msd_context": "msd_sort_context_t",
                    }[allocator],
                )
            run_test(directory, "test_" + module[:-2], body + "return 0; }\n")
        run_test(
            directory, "permutation_allocations", COMMON + harness("permutation_apply_oom.c"), openmp=True
        )


def test_sort_keys_native():
    with tempfile.TemporaryDirectory(prefix="ctools-sort-keys-native-") as tmp:
        directory = Path(tmp)
        source = directory / "test.c"
        source.write_text(harness("sort_keys_native.c"))
        for omp in (False, True):
            binary = directory / ("test-" + str(omp))
            flags = [
                "-std=c11",
                "-O1",
                "-g",
                "-fno-fast-math",
                "-fno-omit-frame-pointer",
                "-fsanitize=" + os.environ.get("CTOOLS_SANITIZERS", "undefined"),
                "-pthread",
                "-I",
                str(ROOT / "src"),
            ]
            if platform.system() == "Darwin":
                flags += [
                    "-DSYSTEM=APPLEMAC",
                    "-D_DARWIN_C_SOURCE",
                    "-Wl,-dead_strip",
                    "-Wl,-undefined,dynamic_lookup",
                ]
                if omp:
                    prefix = str(openmp_prefix())
                    flags += [
                        "-Xpreprocessor",
                        "-fopenmp",
                        "-I",
                        prefix + "/include",
                        prefix + "/lib/libomp.a",
                    ]
            else:
                flags += [
                    "-DSYSTEM=STUNIX",
                    "-D_GNU_SOURCE",
                    "-ffunction-sections",
                    "-fdata-sections",
                    "-Wl,--gc-sections",
                    "-lm",
                ]
                if omp:
                    flags += ["-fopenmp"]
            compile_native(
                [
                    os.environ.get("CC", "clang"),
                    *flags,
                    str(source),
                    str(ROOT / "src/ctools_sort_radix_lsd.c"),
                    "-o",
                    str(binary),
                ],
                check=True,
            )
            subprocess.run(
                [str(binary)],
                check=True,
                timeout=300,
                env=dict(
                    os.environ,
                    ASAN_OPTIONS="detect_leaks=0:abort_on_error=1",
                    UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1",
                ),
            )
            print(f"PASS sort_keys openmp={omp}", flush=True)


def test_sort_engine_work_native():
    """Merge-engine strlen work, IPS4o progress on equal keys, parallel scratch."""
    source_root = Path(os.environ.get("CTOOLS_TEST_SOURCE", ROOT / "src"))
    with tempfile.TemporaryDirectory(prefix="ctools-sort-work-") as temporary:
        directory = Path(temporary)
        for engine in ("merge", "ips4o", "sample"):
            source = directory / f"{engine}.c"
            source.write_text(harness(f"sort_work_{engine}"))
            for omp in (False, True):
                binary = directory / f"{engine}-{'omp' if omp else 'serial'}"
                flags = [
                    "-std=c11",
                    "-O1",
                    "-g",
                    "-fno-fast-math",
                    "-fno-omit-frame-pointer",
                    "-pthread",
                    "-I",
                    str(source_root),
                ]
                sanitizers = os.environ.get("CTOOLS_SANITIZERS", "undefined")
                if sanitizers:
                    flags += ["-fsanitize=" + sanitizers]
                if platform.system() == "Darwin":
                    flags += ["-DSYSTEM=APPLEMAC", "-D_DARWIN_C_SOURCE"]
                    if omp:
                        prefix = str(openmp_prefix())
                        flags += [
                            "-Xpreprocessor",
                            "-fopenmp",
                            "-I",
                            prefix + "/include",
                            prefix + "/lib/libomp.a",
                        ]
                else:
                    flags += ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE"]
                    if omp:
                        flags += ["-fopenmp"]
                compiler = shlex.split(os.environ.get("CC", "clang"))
                libraries = [] if platform.system() == "Darwin" else ["-lm"]
                compile_native(
                    [*compiler, *flags, str(source), *libraries, "-o", str(binary)], check=True
                )
                subprocess.run(
                    [str(binary)],
                    check=True,
                    timeout=300,
                    env=dict(
                        os.environ,
                        ASAN_OPTIONS="detect_leaks=0:abort_on_error=1",
                        UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1",
                    ),
                )
                print(f"PASS sort engine work {engine} openmp={omp}", flush=True)


def test_failure_cleanup_and_sort_teams_native():
    """Failed allocations and thread creation clean up (merge keys, collinear solve,
    covariances, arena, pool, atomic output, sorts) and sorts cover every row
    under limited OpenMP teams."""
    ALLOC = harness("fault_alloc.c")
    VCE = ALLOC + harness("vce_alloc_faults.c")
    ARENA = ALLOC + harness("arena_reset.c")
    POOL = harness("thread_pool_create_failure.c")
    ATOMIC = harness("atomic_output.c")
    KEY_GUARD = ALLOC + harness("cmerge_key_type_guard.c")
    RANK_SOLVE = ALLOC + harness("cbinscatter_rank_solve.c")

    def compile_run(tmp, name, source, flags=(), env=None, args=()):
        cfile = tmp / (name + ".c")
        binary = tmp / name
        cfile.write_text(source)
        base = [
            "-std=c11",
            "-O1",
            "-g",
            "-fno-fast-math",
            "-fno-omit-frame-pointer",
            "-fsanitize=" + os.environ.get("CTOOLS_SANITIZERS", "undefined"),
            "-I",
            str(ROOT / "src"),
        ]
        if platform.system() == "Darwin":
            base += [
                "-DSYSTEM=APPLEMAC",
                "-D_DARWIN_C_SOURCE",
                "-Wl,-dead_strip",
                "-Wl,-undefined,dynamic_lookup",
            ]
        else:
            base += [
                "-DSYSTEM=STUNIX",
                "-D_POSIX_C_SOURCE=200809L",
                "-ffunction-sections",
                "-Wl,--gc-sections",
            ]
        compile_native(
            [
                os.environ.get(
                    "CC", "/usr/bin/clang" if platform.system() == "Darwin" else "clang"
                ),
                *base,
                str(cfile),
                *flags,
                "-pthread",
                "-lm",
                "-o",
                str(binary),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        run_env = dict(
            os.environ,
            ASAN_OPTIONS="detect_leaks=0:symbolize=0:abort_on_error=1",
            UBSAN_OPTIONS="halt_on_error=1:symbolize=0",
            **env or {},
        )
        subprocess.run(
            [str(binary), *map(str, args)],
            check=True,
            env=run_env,
            timeout=45,
            capture_output=True,
            text=True,
        )
        print("PASS", name, flush=True)

    with tempfile.TemporaryDirectory(prefix="ctools-failure-cleanup-") as directory:
        tmp = Path(directory)
        for name, source in [
            ("key_type_guard", KEY_GUARD),
            ("rank_solve", RANK_SOLVE),
            ("vce_faults", VCE),
            ("arena_reset", ARENA),
            ("pool_create_failure", POOL),
            ("atomic_output", ATOMIC),
        ]:
            compile_run(
                tmp,
                name,
                source,
                args=[tmp / "literal threads(2) path"] if name == "atomic_output" else [],
            )
        for alg, num, string in [
            (
                "sample",
                "sample_sort_numeric_impl(order,keys,128,4)",
                "sample_sort_string_impl(order,strings,128,4,2)",
            ),
            (
                "merge",
                "parallel_merge_sort_numeric(order,keys,128,4)",
                "parallel_merge_sort_string(order,strings,128,4,2)",
            ),
        ]:
            compile_run(tmp, alg + "_faults", sort_source(alg, numeric=num, string=string))
        for alg in ["sample", "merge", "radix_lsd", "counting", "ips4o"]:
            source = sort_source(alg)
            extra = [str(ROOT / "src/ctools_arena.c")] if alg in ("counting", "ips4o") else []
            compile_run(tmp, alg + "_noomp", source, extra)
            prefix = os.environ.get("CTOOLS_TEST_OPENMP_PREFIX")
            if prefix:
                flags = [
                    "-Xpreprocessor",
                    "-fopenmp",
                    "-I",
                    str(Path(prefix) / "include"),
                    str(Path(prefix) / "lib/libomp.a"),
                ]
                for limit in ["1", "2"]:
                    compile_run(
                        tmp,
                        alg + "_team" + limit,
                        source,
                        flags + extra,
                        {"OMP_THREAD_LIMIT": limit, "OMP_DYNAMIC": "TRUE"},
                    )
