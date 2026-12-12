"""Independent sorted references and allocation fallbacks for cut/xtile."""
import os
import tempfile

import pytest

from tests import ROOT
from tests.harness.native import build_and_run, compiler, openmp_flags, release_system, source_root


@pytest.mark.parametrize("parallel", [False, True], ids=["serial", "openmp"])
def test_cegen_selection_native(parallel):
    source = source_root()
    with tempfile.TemporaryDirectory(prefix="ctools-cegen-selection-") as tmp:
        flags = ["-std=c11", "-O2", "-flto", "-fno-fast-math", "-ffp-contract=off",
                 "-ffunction-sections", "-fdata-sections", "-I" + str(source),
                 *release_system("address,undefined"), *openmp_flags(parallel, joined=True)]
        build_and_run(tmp, "selection.exe" if os.name == "nt" else "selection",
                      ROOT / "tests/c/commands/cegen_selection.c", flags=flags,
                      cc=compiler("cc", split=True, test_cc=True), libs=["-lm"], timeout=120)
        print(f"PASS cegen selection OpenMP={parallel}", flush=True)
