"""Data transport between Stata and the plugin (C, no Stata)."""

import os
import platform
import shutil
import tempfile
from pathlib import Path

import pytest

from tests import ROOT
from tests.harness.native import (SPI, build_and_run, harness, libm, openmp_flags, run_test,
                                  sanitizer, source_root, system)

PARALLEL = pytest.mark.parametrize("omp", [False, True], ids=["serial", "openmp"])


def run_transfer(name, omp, *, passive=False):
    """The SPI transport programs; only adaptive scheduling needs passive waits."""
    src = source_root()
    modules = ["ctools_types.c", "ctools_arena.c", "ctools_threads.c"]
    if platform.system() == "Windows":
        modules += sorted(src.glob("ctools_sort_*.c"))
    env = {"UBSAN_OPTIONS": "halt_on_error=1:print_stacktrace=1"}
    if passive:
        env.update(KMP_BLOCKTIME="0", OMP_WAIT_POLICY="PASSIVE")
    prefix = os.environ.get("LIBOMP_PREFIX", "/opt/homebrew/opt/libomp")
    with tempfile.TemporaryDirectory(prefix="ctools-transfer-") as tmp:
        flags = ["-std=c11", "-O2", "-DSD_FASTMODE", "-fno-fast-math", *sanitizer(),
                 "-fno-omit-frame-pointer", "-pthread", "-I" + str(src),
                 *system(windows=True), *libm(),
                 *openmp_flags(omp, prefix if platform.system() == "Darwin" else None, joined=True)]
        build_and_run(tmp, "test-" + str(omp), SPI + harness(name), modules, flags=flags,
                      libs=(), src=src, env=env, timeout=120)
        sanitizers = os.environ.get("CTOOLS_SANITIZERS", "undefined")
        print(f"PASS {name} sanitizers={sanitizers} openmp={omp} source={src}", flush=True)


@PARALLEL
def test_sorted_store_native(omp):
    with tempfile.TemporaryDirectory(prefix="ctools-bigdata-native-") as tmp:
        run_test(Path(tmp), "sorted_store_" + str(omp), SPI + harness("sorted_store.c"),
                 ["ctools_types.c", "ctools_arena.c", "ctools_threads.c"], openmp=omp)


@PARALLEL
def test_rowstage_native(omp):
    run_transfer("rowstage", omp)


@PARALLEL
def test_transport_adaptive_native(omp):
    run_transfer("transport_adaptive", omp, passive=True)


@PARALLEL
def test_transport_values_native(omp):
    run_transfer("transport_values", omp)


@PARALLEL
def test_transport_scheduling_native(omp):
    run_transfer("transport_scheduling", omp)


@PARALLEL
def test_transport_store_native(omp):
    run_transfer("transport_store", omp)


def test_transport_spi_failures_native():
    """SPI loads and stores fail cleanly (the common recipe, with OpenMP)."""
    with tempfile.TemporaryDirectory(prefix="ctools-host-errors-") as tmp:
        run_test(Path(tmp), "spi_failures", SPI + harness("transport_spi_failures.c"),
                 ["ctools_types.c", "ctools_arena.c", "ctools_threads.c"], openmp=True)


def test_store_safety_native():
    """Numeric stores go through the checked SPI and map non-finite values."""
    cc = os.environ.get("CC") or shutil.which("gcc") or shutil.which("clang")
    if not cc and platform.system() == "Windows":
        cc = "C:/msys64/mingw64/bin/gcc.exe"
    assert cc, "A C compiler is required"
    with tempfile.TemporaryDirectory(prefix="ctools-store-safety-") as tmp:
        build_and_run(tmp, "store.exe", ROOT / "tests/c/transport/store_safety.c", cc=[cc], libs=(),
                      flags=["-std=c11", "-O2", "-DSD_FASTMODE", "-fno-fast-math",
                             "-DSYSTEM=" + ("STWIN32" if platform.system() == "Windows" else "STUNIX"),
                             "-I", str(ROOT / "src")],
                      timeout=30)


def test_strl_check_host_thread():
    """strL readability checks stay on the calling thread."""
    source = (ROOT / "src/cgroup/cgroup_impl.c").read_text()
    begin = source.index("static int cgroup_strl_readable(")
    end = source.index("ST_retcode cgroup_strlcheck_main", begin)
    body = source[begin:end]
    assert "ctools_io_strl_readable" in body
    assert "#pragma omp" not in body, "strL SPI checks must run on the calling thread"
