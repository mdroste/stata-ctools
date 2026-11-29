"""Data transport between Stata and the plugin (C, no Stata)."""

import os
import platform
import shutil
import subprocess
import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.native import SPI, compile_native, harness, run_test, run_transfer


def test_bigdata_native():
    SOURCE = SPI + harness("sorted_store.c")
    with tempfile.TemporaryDirectory(prefix="ctools-bigdata-native-") as tmp:
        for omp in (False, True):
            run_test(
                Path(tmp),
                "sorted_store_" + str(omp),
                SOURCE,
                ["ctools_types.c", "ctools_arena.c", "ctools_threads.c"],
                openmp=omp,
            )


def test_rowstage_native():
    run_transfer("rowstage")


def test_transport_adaptive_native():
    run_transfer("transport_adaptive", passive=True)


def test_transport_native():
    run_transfer("transport_values")


def test_transport_scheduling():
    run_transfer("transport_scheduling")


def test_transport_store_native():
    run_transfer("transport_store")


def test_store_safety_native():
    """Numeric stores go through the checked SPI and map non-finite values."""
    compiler = os.environ.get("CC") or shutil.which("gcc") or shutil.which("clang")
    if not compiler and platform.system() == "Windows":
        compiler = "C:/msys64/mingw64/bin/gcc.exe"
    assert compiler, "A C compiler is required"
    with tempfile.TemporaryDirectory(prefix="ctools-store-safety-") as tmp:
        binary = Path(tmp) / "store.exe"
        compile_native([
            compiler, "-std=c11", "-O2", "-DSD_FASTMODE", "-fno-fast-math",
            "-DSYSTEM=" + ("STWIN32" if platform.system() == "Windows" else "STUNIX"),
            "-I", str(ROOT / "src"),
            str(ROOT / "tests/c/transport/store_safety.c"),
            "-o", str(binary),
        ], check=True)
        subprocess.run([str(binary)], check=True, timeout=30)


def test_strl_check_host_thread():
    """strL readability checks stay on the calling thread."""
    source = (ROOT / "src/cgroup/cgroup_impl.c").read_text()
    begin = source.index("static int cgroup_strl_readable(")
    end = source.index("ST_retcode cgroup_strlcheck_main", begin)
    body = source[begin:end]
    assert "ctools_io_strl_readable" in body
    assert "#pragma omp" not in body, "strL SPI checks must run on the calling thread"
