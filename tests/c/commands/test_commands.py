"""Command kernels and failure paths (C, no Stata)."""

import os
import platform
import shlex
import subprocess
import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.native import compile_native, harness, run_test, unit


def test_command_failure_paths_native():
    """Host errors and allocation failures propagate from the Parquet page decoder,
    cmerge, csort's stream, cencode, the samplers, cpsmatch and the interpolate,
    split and range-join commands (no Stata license needed)."""
    compiler = shlex.split(os.environ.get('CTOOLS_TEST_CC', os.environ.get('CC', 'cc')))
    with tempfile.TemporaryDirectory(prefix='ctools-command-failures-') as tmp:
        folder = Path(tmp)
        flags = ['-std=gnu11', '-O1', '-UNDEBUG', '-fno-sanitize-recover=all', '-fno-fast-math', '-ffp-contract=off',
                 '-ffunction-sections', '-fdata-sections', '-I' + str(ROOT / 'src')]
        if platform.system() == 'Windows':
            flags += ['-DSYSTEM=STWIN32', '-Wl,--gc-sections']
        elif platform.system() == 'Darwin':
            flags += ['-DSYSTEM=APPLEMAC', '-Wl,-dead_strip', '-fsanitize=undefined']
        else:
            flags += ['-DSYSTEM=STUNIX', '-D_GNU_SOURCE', '-Wl,--gc-sections',
                      '-fsanitize=' + os.environ.get('CTOOLS_SANITIZERS', 'address,undefined,float-cast-overflow')]
        for name in ('parquet_page_bounds', 'cmerge_keepusing_failures', 'csort_stream_faults',
                     'encode_scalar_failures', 'sample_compact_failures', 'selection_snapshot'):
            binary = folder / (name + ('.exe' if os.name == 'nt' else ''))
            subprocess.run([*compiler, *flags, str(unit(folder, name)), *shlex.split(os.environ.get('CTOOLS_TEST_LDFLAGS', '')), '-lm', '-o', str(binary)], check=True)
            subprocess.run([str(binary)], check=True, timeout=60)
            print('PASS ' + name, flush=True)
            if (name == 'csort_stream_faults' and platform.system() == 'Linux') or (
                    name == 'sample_compact_failures' and platform.system() in ('Windows', 'Linux')):
                subprocess.run([*compiler, *flags, '-fopenmp', str(unit(folder, name)), '-lm', '-o', str(binary)], check=True)
                subprocess.run([str(binary)], check=True, timeout=60)
                print('PASS ' + name + ' OpenMP', flush=True)
        # These two fixtures use only ordinary allocation. The shared POSIX
        # fault allocator's aligned entry point must never run on Windows.
        preamble = ''
        if os.name == 'nt':
            preamble = '#include <stdlib.h>\n#include <malloc.h>\nstatic int posix_memalign(void **p,size_t a,size_t n){abort();}\n'
        for bootstrap in (False, True):
            source = folder / 'publication.c'
            source.write_text(preamble + ('#define BOOTSTRAP\n' if bootstrap else '') + harness('memory_sampling'))
            binary = folder / ('publication.exe' if os.name == 'nt' else 'publication')
            subprocess.run([*compiler, *flags, str(source), '-lm', '-o', str(binary)], check=True)
            for failure in range(0, 12 if bootstrap else 11):
                subprocess.run([str(binary), '0', '0', str(failure)], check=True, timeout=60, stdout=subprocess.DEVNULL)
            print('PASS sampler publications bootstrap=' + str(bootstrap), flush=True)
        source.write_text(preamble + (ROOT / 'tests/c/support/alloc.h').read_text() + '\n' + harness('cpsmatch_paths_oom'))
        subprocess.run([*compiler, *flags, str(source), '-lm', '-o', str(binary)], check=True)
        subprocess.run([str(binary)], check=True, timeout=60)
        print('PASS matching allocation and publication failures', flush=True)
        source.write_text(harness('interpolate_split_rangejoin'))
        subprocess.run([*compiler, *flags, str(source), str(ROOT / 'src/ctools_parse.c'), '-lm', '-o', str(binary)], check=True)
        subprocess.run([str(binary)], check=True, timeout=60)


def test_cbsample_rangestat_failures_native():
    """cbsample's id pass and crangestat under failed allocations, reads, stores and publications,
    serial and OpenMP.

    Checks malformed range-bound source indices, every range-statistic scalar publication, and
    bootstrap id-pass allocation/read/store/Break failures in serial and OpenMP builds. The
    cbsample, cdecode, cdestring, cencode, crangestat and csample suites also run
    tests/stata/lib/command_edge_cases.do: quoted ignore characters, scalar-name collisions,
    excluded outliers, exact and overflowing interval bounds, cluster-sorted size expressions,
    and bootstrap rollback after a real maxvar failure or injected drop/expand/id-pass/Break
    errors. The destring native fixture additionally checks long-decimal allocation failure and
    aggregate counts above INT_MAX without allocating billion-row datasets.
    """
    source = (ROOT / "tests/c/commands/cbsample_idpass.c").read_text(encoding="utf-8")
    source = source.replace(
        '#include "../support/newcommands_mock.h"',
        '#include "' + (ROOT / "tests/c/support/newcommands_mock.h").as_posix() + '"',
    )
    with tempfile.TemporaryDirectory(prefix="ctools-cbsample-rangestat-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), "bootstrap_idpass_" + str(parallel), source,
                     modules=("ctools_parse.c",), openmp=parallel)
            run_test(Path(tmp), "rangestat_faults_" + str(parallel),
                     harness("memory_rangestat"), openmp=parallel)


def test_bins_paths_native():
    """Binscatter transformation, prediction and allocation sanitizer coverage.

    Covers external bin labels beyond the signed-int range, weighted median ties, sampled
    quantiles, few-value polynomials, collinear controls, absorbed effects, allocation failures,
    and parallel block reductions.
    """
    source=(ROOT/'tests/c/commands/bins_paths.c').read_text(encoding='utf-8')
    source=source.replace('#include "../support/newcommands_mock.h"',
        '#include "'+(ROOT/'tests/c/support/newcommands_mock.h').as_posix()+'"')
    with tempfile.TemporaryDirectory(prefix='ctools-bins-paths-') as tmp:
        for parallel in (False,True):
            run_test(Path(tmp),'bins_paths_'+str(parallel),source,openmp=parallel)


def test_cfuzzyjoin_kernels_native():
    """cfuzzyjoin's string kernels (Levenshtein, soundex, grams, profiles)
    against references."""
    source = (ROOT / "tests/c/commands/cfuzzyjoin_kernels.c").read_text(encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="ctools-cfuzzyjoin-kernels-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), "cfuzzyjoin_kernels_" + str(parallel), source, openmp=parallel)


def test_cgeonear_paths_native():
    """cgeonear's k-d tree search against brute force, and its distance kernels."""
    source = (ROOT / "tests/c/commands/cgeonear_paths.c").read_text(encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="ctools-cgeonear-paths-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), "cgeonear_paths_" + str(parallel), source, openmp=parallel)


def test_cineq_kernels_native():
    """cineq's kernels: parser, sort, statistics, sources and bootstrap."""
    body = (ROOT / 'tests/c/commands/cineq_kernels.c').read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory(prefix='ctools-cineq-kernels-') as tmp:
        run_test(Path(tmp), 'cineq_kernels', body, openmp=True)


def test_cjoinby_paths_native():
    """cjoinby key index and output plan against a brute-force join."""
    source = (ROOT / "tests/c/commands/cjoinby_paths.c").read_text(encoding="utf-8")
    with tempfile.TemporaryDirectory(prefix="ctools-cjoinby-paths-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), "cjoinby_paths_" + str(parallel), source, openmp=parallel)


def test_cpsmatch_paths_native():
    source = (ROOT / "tests/c/support/alloc.h").read_text()
    source += "\n" + harness("cpsmatch_paths.c")
    with tempfile.TemporaryDirectory(prefix="ctools-cpsmatch-paths-") as tmp:
        for omp in (False, True):
            run_test(Path(tmp), "cpsmatch_paths_" + str(omp), source, openmp=omp)
        oom = (ROOT / "tests/c/support/alloc.h").read_text()
        oom += "\n" + harness("cpsmatch_paths_oom.c")
        run_test(Path(tmp), "cpsmatch_paths_oom", oom, openmp=True)


def test_creplace_paths_native():
    """creplace's recognizer and checked stores, serial and parallel."""
    source = '#include "' + (ROOT / "tests/c/commands/creplace_paths.c").as_posix() + '"\n'
    with tempfile.TemporaryDirectory(prefix="ctools-creplace-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), f"creplace_{parallel}", source, openmp=parallel)


def test_csql_paths_native():
    """csql without DuckDB: SQL scanning, COPY, names, JSON, dates, distributions,
    Parquet metadata."""
    body = (ROOT / 'tests/c/commands/csql_paths.c').read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory(prefix='ctools-csql-paths-') as tmp:
        run_test(Path(tmp), 'csql_paths', body)


def test_destring_paths_native():
    """Destring production conversion and failure-path sanitizer coverage.

    Exercises the production converter and numeric parser with independent expected values,
    serial/OpenMP execution, and allocation/store/result-publication failures.
    """
    source=(ROOT/'tests/c/commands/destring_paths.c').read_text(encoding='utf-8')
    source=source.replace('#include "../support/newcommands_mock.h"',
        '#include "'+(ROOT/'tests/c/support/newcommands_mock.h').as_posix()+'"')
    with tempfile.TemporaryDirectory(prefix='ctools-destring-paths-') as tmp:
        for parallel in (False,True):
            run_test(Path(tmp),'destring_paths_'+str(parallel),source,
                     modules=('ctools_parse.c',),openmp=parallel)


def test_encode_labels_native():
    with tempfile.TemporaryDirectory(prefix="ctools-encode-labels-") as tmp:
        run_test(Path(tmp), "encode_label_file", harness("encode_label_file.c"), ["ctools_arena.c"])


def test_group_windows_native():
    with tempfile.TemporaryDirectory(prefix="ctools-group-moments-") as tmp:
        run_test(
            Path(tmp),
            "group_moments",
            harness("group_moments.c"),
            ["crangestat/crangestat_kernels.c"],
        )


def test_percentile_boundaries_native():
    """Distinct collapse/_pctile/gstats rules and rare cegen overflow repair.

    Use the release floating-point contract, assertions on all platforms,
    and fatal undefined-behavior diagnostics where the toolchain supports it.
    """
    compiler = shlex.split(os.environ.get("CTOOLS_TEST_CC", os.environ.get("CC", "cc")))
    flags = ["-std=c11", "-O2", "-flto", "-UNDEBUG", "-fno-sanitize-recover=all",
             "-fno-fast-math", "-ffp-contract=off",
             "-ffunction-sections", "-fdata-sections", "-I" + str(ROOT / "src")]
    if platform.system() == "Windows":
        flags += ["-DSYSTEM=STWIN32", "-Wl,--gc-sections"]
    elif platform.system() == "Darwin":
        flags += ["-DSYSTEM=APPLEMAC", "-Wl,-dead_strip", "-fsanitize=undefined"]
    else:
        flags += ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE", "-Wl,--gc-sections",
                  "-fsanitize=" + os.environ.get("CTOOLS_SANITIZERS", "undefined")]
    with tempfile.TemporaryDirectory(prefix="ctools-percentile-boundaries-") as tmp:
        source = unit(Path(tmp), "percentile_boundaries")
        for case in ("COLLAPSE", "RANGE", "WINSOR", "EGEN"):
            binary = Path(tmp) / (case + (".exe" if os.name == "nt" else ""))
            compile_native([*compiler, *flags, "-DTEST_" + case, str(source), "-lm", "-o", str(binary)], check=True)
            subprocess.run([str(binary)], check=True, timeout=60)
            print("PASS percentile boundaries " + case, flush=True)


def test_labels_paths_native():
    """Full encoder/decoder protocol and failure-path native coverage.

    Exercises the production encoder and decoder, including 200,001-row worker paths, existing-
    label mappings, malformed protocols and allocation/transfer/publication failures. The label-
    file writer has its own framing tests; this one checks what the encoder passes to the writer
    and how it handles a writer failure. For licensed wrapper checks, include
    publication_fault.h in cencode_impl.c and cdecode_impl.c in a separate serial plugin and run
    tests/stata/lib/labels_publication.do with the fault-plugin environment variables above. It
    checks encoding rollback and decoding's complete Stata fallback after each result-save
    failure.
    """
    source=(ROOT/'tests/c/commands/labels_paths.c').read_text(encoding='utf-8')
    source=source.replace('#include "../support/newcommands_mock.h"',
        '#include "'+(ROOT/'tests/c/support/newcommands_mock.h').as_posix()+'"')
    with tempfile.TemporaryDirectory(prefix='ctools-labels-paths-') as tmp:
        for parallel in (False,True):
            run_test(Path(tmp),'labels_paths_'+str(parallel),source,openmp=parallel)


def test_match_winsor_optimizations_native():
    with tempfile.TemporaryDirectory(prefix="ctools-match-winsor-") as tmp:
        for omp in (False, True):
            run_test(
                Path(tmp),
                "match_winsor_" + str(omp),
                harness("match_winsor_optimizations.c"),
                openmp=omp,
            )


def test_newcommands_native():
    SOURCE = harness("interpolate_split_rangejoin.c")
    with tempfile.TemporaryDirectory(prefix="ctools-new-native-") as tmp:
        cfile = Path(tmp) / "test.c"
        binary = Path(tmp) / "test"
        cfile.write_text(SOURCE)
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-fsanitize=" + os.environ.get("CTOOLS_SANITIZERS", "undefined"),
            "-fno-omit-frame-pointer",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-Wno-unknown-pragmas",
            "-I",
            str(ROOT / "src"),
        ]
        flags += (
            ["-DSYSTEM=APPLEMAC", "-D_DARWIN_C_SOURCE"]
            if platform.system() == "Darwin"
            else ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE"]
        )
        compile_native(
            [
                os.environ.get("CC", "clang"),
                *flags,
                str(cfile),
                str(ROOT / "src/ctools_parse.c"),
                "-lm",
                "-o",
                str(binary),
            ],
            check=True,
        )
        subprocess.run([str(binary)], check=True, timeout=60)


def test_newcommands_paths_native():
    """Grouped/parallel correctness and publication/allocator failure coverage.

    Checks grouped linear/cubic interpolation, split token bytes, ordered range joins,
    allocation and publication failures, and the join output-size boundary. It runs serial and
    OpenMP variants with independent expected results. For the corresponding licensed rollback
    fixture, build a separate **serial** plugin with tests/c/support/publication_fault.h
    included after the normal headers in cinterpolate_impl.c, csplit_impl.c and
    crangejoin_impl.c; set CTOOLS_TEST_PUBLICATION_PLUGIN=1 and point CTOOLS_TEST_PLUGIN_DIR at
    that plugin before running tests/stata/lib/newcommands_publication.do.
    """
    source=(ROOT/'tests/c/commands/newcommands_paths.c').read_text(encoding='utf-8')
    source=source.replace('#include "../support/newcommands_mock.h"',
        '#include "'+(ROOT/'tests/c/support/newcommands_mock.h').as_posix()+'"')
    with tempfile.TemporaryDirectory(prefix='ctools-newcommands-paths-') as tmp:
        for parallel in (False,True):
            run_test(Path(tmp),'newcommands_paths_'+str(parallel),source,
                     modules=('ctools_parse.c',),openmp=parallel)


def test_split_tokens_native():
    SOURCE = harness("interpolate_split_rangejoin.c")
    EXTRA = harness("split_tokens.c")
    with tempfile.TemporaryDirectory(prefix="ctools-split-tokens-") as tmp:
        cfile = Path(tmp) / "test.c"
        binary = Path(tmp) / "test"
        cfile.write_text(
            "#define CTOOLS_HARNESS_MAIN original_main\n"
            + SOURCE
            + "\n#undef CTOOLS_HARNESS_MAIN\n"
            + EXTRA
        )
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-fsanitize=" + os.environ.get("CTOOLS_SANITIZERS", "undefined"),
            "-fno-omit-frame-pointer",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-Wno-unknown-pragmas",
            "-I",
            str(ROOT / "src"),
        ]
        flags += (
            ["-DSYSTEM=APPLEMAC", "-D_DARWIN_C_SOURCE"]
            if platform.system() == "Darwin"
            else ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE"]
        )
        compile_native(
            [
                os.environ.get("CC", "clang"),
                *flags,
                str(cfile),
                str(ROOT / "src/ctools_parse.c"),
                "-lm",
                "-o",
                str(binary),
            ],
            check=True,
        )
        subprocess.run([str(binary)], check=True, timeout=60)


def test_winsor_transport_native():
    allocator = ROOT / "tests/c/support/alloc.h"
    source = allocator.read_text() + "\n" + harness("winsor_transport.c")
    with tempfile.TemporaryDirectory(prefix="ctools-winsor-transport-") as tmp:
        run_test(Path(tmp), "winsor_transport", source, openmp=True)
