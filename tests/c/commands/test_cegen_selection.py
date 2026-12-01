"""Independent sorted references and allocation fallbacks for cut/xtile."""
import os
import platform
import shlex
import subprocess
import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.native import compile_native, openmp_prefix


def test_cegen_selection_native():
    compiler = shlex.split(os.environ.get("CTOOLS_TEST_CC", os.environ.get("CC", "cc")))
    source = Path(os.environ.get("CTOOLS_TEST_SOURCE", ROOT / "src"))
    with tempfile.TemporaryDirectory(prefix="ctools-cegen-selection-") as tmp:
        for parallel in (False, True):
            binary = Path(tmp) / ("selection.exe" if os.name == "nt" else "selection")
            flags = ["-std=c11", "-O2", "-flto", "-fno-fast-math", "-ffp-contract=off",
                     "-ffunction-sections", "-fdata-sections", "-I" + str(source)]
            if platform.system() == "Windows":
                flags += ["-DSYSTEM=STWIN32", "-Wl,--gc-sections"]
            elif platform.system() == "Darwin":
                flags += ["-DSYSTEM=APPLEMAC", "-Wl,-dead_strip", "-fsanitize=undefined"]
            else:
                flags += ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE", "-Wl,--gc-sections",
                          "-fsanitize=" + os.environ.get("CTOOLS_SANITIZERS", "address,undefined")]
            if parallel:
                if platform.system() == "Darwin":
                    prefix = openmp_prefix()
                    flags += ["-Xpreprocessor", "-fopenmp", "-I" + str(prefix / "include"),
                              str(prefix / "lib/libomp.a")]
                else:
                    flags += ["-fopenmp"]
            compile_native([*compiler, *flags, str(ROOT / "tests/c/commands/cegen_selection.c"),
                            "-lm", "-o", str(binary)], check=True)
            subprocess.run([str(binary)], check=True, timeout=120)
            print(f"PASS cegen selection OpenMP={parallel}", flush=True)
