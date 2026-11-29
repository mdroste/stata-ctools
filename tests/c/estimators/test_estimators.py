"""Estimator numerics: covariances, cppmlhdfe, cqreg and civreghdfe (C, no Stata)."""

import argparse
import os
import platform
import statistics
import subprocess
import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.native import compile_native, harness, run_test, unit


def test_cross_products_native():
    """Cross products, compensated sums and sandwich meats against sequential references.

    Holds the estimators' cross products (ctools_matmul_ata/atb/atdb), the compensated ones
    (ctools_kahan_cross, kahan_dot, the double-double sums) and the robust and clustered meats
    to sequential references: bit for bit wherever the definition is the sequential sum, within
    rounding of a double-double sum otherwise. It runs each kernel again with its scratch
    allocation refused (the other loop arrangement must give the same bits), on one thread
    against four, across block, chunk and wave edges, with every weight type and with clusters
    random, sorted and empty, and builds the clustered meat both ways (CTOOLS_VCE_CLUSTER_SUMS).
    """
    source = (ROOT / 'tests/c/estimators/cross_products.c').read_text(encoding='utf-8')
    source = source.replace(
        '#include "../support/newcommands_mock.h"',
        '#include "' + (ROOT / 'tests/c/support/newcommands_mock.h').as_posix() + '"',
    )
    # The clustered meat has two paths, chosen by how many cluster sums there
    # are: the default takes the designs with few clusters in one pass per
    # regressor, a budget of a few sums sends them all through the sorted
    # blocks. Both must give the bits of the definition.
    sorted_path = '#define CTOOLS_VCE_CLUSTER_SUMS 8\n' + source
    with tempfile.TemporaryDirectory(prefix='ctools-cross-') as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), 'cross_products_' + str(parallel), source, openmp=parallel)
            run_test(Path(tmp), 'cross_products_sorted_' + str(parallel), sorted_path, openmp=parallel)


def test_cppmlhdfe_native():
    SOURCE = harness("cppmlhdfe_separation_solvers.c")
    with tempfile.TemporaryDirectory(prefix="ctools-ppml-native-") as tmp:
        src = Path(tmp) / "test.c"
        binary = Path(tmp) / "test"
        src.write_text(SOURCE)
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-fno-fast-math",
            "-fno-omit-frame-pointer",
            "-fsanitize=address,undefined",
            "-I",
            str(ROOT / "src"),
        ]
        if platform.system() == "Darwin":
            flags += ["-DSYSTEM=APPLEMAC", "-Wl,-dead_strip"]
        else:
            flags += [
                "-DSYSTEM=STUNIX",
                "-ffunction-sections",
                "-fdata-sections",
                "-Wl,--gc-sections",
            ]
        compile_native(
            [
                os.environ.get(
                    "CC", "/usr/bin/clang" if platform.system() == "Darwin" else "clang"
                ),
                *flags,
                str(src),
                "-lm",
                "-o",
                str(binary),
            ],
            check=True,
        )
        subprocess.run([str(binary)], check=True, timeout=60)
        print(
            "PASS: native regressor/FE separation, overlap, tiny positive outcomes, heterogeneous slopes, simplex, LSMR (ASan/UBSan)"
        )


def test_cqreg_native(argv=()):

    def build(directory, output, *, baseline=False, fallback=False):
        flags = [
            "-O3",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-funroll-loops",
            "-Wno-deprecated-declarations",
            "-I" + str(directory),
            "-I" + str(ROOT / "src"),
            "-I" + str(ROOT / "src/cqreg"),
        ]
        link = ["-lm"]
        if platform.system() == "Darwin":
            flags += ["-DSYSTEM=APPLEMAC"]
            link += ["-framework", "Accelerate"]
        else:
            flags += ["-DSYSTEM=STUNIX"]
        if fallback:
            flags += ["-DUSE_BLAS=0"]
        if baseline:
            flags += ["-DCQREG_BASELINE"]
        if os.environ.get("CTOOLS_SANITIZERS"):
            flags += [
                "-fsanitize=" + os.environ["CTOOLS_SANITIZERS"],
                "-fno-sanitize-recover=all",
                "-g",
            ]
        prefix = os.environ.get("CTOOLS_TEST_OPENMP_PREFIX")
        if prefix:
            flags += ["-Xpreprocessor", "-fopenmp", "-I" + prefix + "/include"]
            link += [prefix + "/lib/libomp.a"]
        elif platform.system() != "Darwin":
            flags += ["-fopenmp"]
        sources = [unit(output.parent, "cqreg_bounded")]
        counted_types = output.with_suffix(".c")
        counted_types.write_text(
            f"""#include <stdlib.h>\nextern int cqreg_record_alloc(void **, size_t, size_t);\n#define posix_memalign cqreg_record_alloc\n#include "{(directory / 'cqreg_types.c').as_posix()}"\n"""
        )
        sources += [counted_types]
        sources += [directory / ("cqreg_" + s + ".c") for s in ("linalg", "blas", "sparsity")]
        compile_native(
            [os.environ.get("CC", "cc"), *flags, *map(str, sources), *link, "-o", str(output)],
            check=True,
            timeout=60,
        )

    def run(binary, args=()):
        env = dict(os.environ, OMP_NUM_THREADS="4")
        result = subprocess.run(
            [str(binary), *map(str, args)],
            env=env,
            check=True,
            capture_output=True,
            text=True,
            timeout=30,
        )
        print(result.stdout, end="", flush=True)
        return [line.split(",") for line in result.stdout.splitlines()]

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", action="store_true")
    parser.add_argument("--rows", type=int, default=20000)
    parser.add_argument("--columns", type=int, default=6)
    parser.add_argument("--baseline-dir", type=Path)
    parser.add_argument("--repetitions", type=int, default=3)
    args = parser.parse_args(argv)
    if not 100 <= args.rows <= 200000 or not 2 <= args.columns <= 32:
        parser.error("use 100..200000 rows and 2..32 columns to keep runs bounded")
    if not 1 <= args.repetitions <= 5:
        parser.error("use 1..5 repetitions")
    with tempfile.TemporaryDirectory(prefix="cqreg-native-") as tmp:
        tmp = Path(tmp)
        current = tmp / "current"
        build(ROOT / "src/cqreg", current)
        run(current)
        fallback = tmp / "fallback"
        build(ROOT / "src/cqreg", fallback, fallback=True)
        run(fallback)
        if args.benchmark:
            if args.baseline_dir:
                baseline = tmp / "baseline"
                build(args.baseline_dir.resolve(), baseline, baseline=True)
            new_times, old_times = ({}, {})
            for _ in range(args.repetitions):
                current_results = run(current, (args.rows, args.columns))
                if args.baseline_dir:
                    old_results = run(baseline, (args.rows, args.columns))
                    assert len(current_results) == len(old_results)
                    for new, old in zip(current_results, old_results):
                        assert new[:3] == old[:3]
                        if new[0] == "workspace":
                            assert int(new[4]) < int(old[4])
                            print(
                                f"workspace allocation saved: {int(old[4]) - int(new[4]):,} bytes"
                            )
                            continue
                        assert new[4:] == old[4:], (new, old)
                        new_times.setdefault(new[0], []).append(float(new[3]))
                        old_times.setdefault(old[0], []).append(float(old[3]))
            for name in new_times:
                before = statistics.median(old_times[name])
                after = statistics.median(new_times[name])
                print(f"{name}: {before:.6f}s -> {after:.6f}s ({before / after:.2f}x)")


def test_cqreg_publication_native():
    """Required cqreg result writes must propagate the original host error."""
    with tempfile.TemporaryDirectory(prefix="cqreg-publication-") as directory:
        output = Path(directory) / "publication"
        system = platform.system()
        flags = ["-std=gnu11", "-O2", "-flto", "-DSD_FASTMODE", "-I" + str(ROOT / "src")]
        if system == "Darwin":
            flags += ["-DSYSTEM=APPLEMAC", "-Wl,-dead_strip", "-Wl,-undefined,dynamic_lookup"]
        else:
            flags += ["-DSYSTEM=" + ("STWIN32" if system == "Windows" else "STUNIX"),
                      "-ffunction-sections", "-fdata-sections", "-Wl,--gc-sections"]
        compile_native([os.environ.get("CC", "cc"), *flags,
                        str(ROOT / "tests/c/estimators/cqreg_publication.c"), "-o", str(output)], check=True)
        subprocess.run([str(output)], check=True, timeout=60)


def test_cue_convergence_native():
    """CUE iteration-limit reporting and singular final covariance rejection."""
    source=(ROOT/'tests/c/estimators/cue_convergence.c').read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory(prefix='ctools-cue-') as tmp:
        run_test(Path(tmp),'cue_convergence',source)


def test_cluster_ids_ppml_selection_native():
    """Full-double cluster ids and PPML sample selection, with allocation failures."""
    SOURCE = harness("cluster_ids_ppml_selection.c")
    with tempfile.TemporaryDirectory(prefix="ctools-ppml-selection-") as tmp:
        cfile = Path(tmp) / "test.c"
        binary = Path(tmp) / "test"
        cfile.write_text(SOURCE)
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-fno-fast-math",
            "-fno-omit-frame-pointer",
            "-fsanitize=address,undefined",
            "-I",
            str(ROOT / "src"),
        ]
        if platform.system() == "Darwin":
            flags += ["-DSYSTEM=APPLEMAC", "-Wl,-dead_strip", "-Wl,-undefined,dynamic_lookup"]
        else:
            flags += [
                "-DSYSTEM=STUNIX",
                "-ffunction-sections",
                "-fdata-sections",
                "-Wl,--gc-sections",
            ]
        compile_native(
            [
                os.environ.get(
                    "CC", "/usr/bin/clang" if platform.system() == "Darwin" else "clang"
                ),
                *flags,
                str(cfile),
                "-lm",
                "-o",
                str(binary),
            ],
            check=True,
        )
        subprocess.run([str(binary)], check=True, timeout=60)
        print(
            "PASS: full-double clusters; original-row selection; singleton chains; every selection allocation failure (ASan/UBSan)"
        )
