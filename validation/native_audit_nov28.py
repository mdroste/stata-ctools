"""Audit contracts for safe numeric stores and host-thread-only strL checks."""
import os
import platform
import shutil
import subprocess
import tempfile
from pathlib import Path

from validation import ROOT
from validation.native import compile_native


def test_audit_nov28_store_native():
    compiler = os.environ.get("CC") or shutil.which("gcc") or shutil.which("clang")
    if not compiler and platform.system() == "Windows":
        compiler = "C:/msys64/mingw64/bin/gcc.exe"
    assert compiler, "A C compiler is required"
    with tempfile.TemporaryDirectory(prefix="ctools-store-audit-") as tmp:
        binary = Path(tmp) / "store.exe"
        compile_native([
            compiler, "-std=c11", "-O2", "-DSD_FASTMODE", "-fno-fast-math",
            "-DSYSTEM=" + ("STWIN32" if platform.system() == "Windows" else "STUNIX"),
            "-I", str(ROOT / "src"),
            str(ROOT / "validation/native/audit_nov28_store.c"),
            "-o", str(binary),
        ], check=True)
        subprocess.run([str(binary)], check=True, timeout=30)


def test_audit_nov28_strl_host_thread():
    source = (ROOT / "src/cgroup/cgroup_impl.c").read_text()
    begin = source.index("static int cgroup_strl_readable(")
    end = source.index("ST_retcode cgroup_strlcheck_main", begin)
    body = source[begin:end]
    assert "ctools_io_strl_readable" in body
    assert "#pragma omp" not in body, "strL SPI checks must run on the calling thread"
