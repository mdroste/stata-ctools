"""Exercise creplace's recognizer and checked stores, serial and parallel."""
import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.native import run_test


def test_creplace_paths_native():
    source = '#include "' + (ROOT / "tests/c/creplace_paths.c").as_posix() + '"\n'
    with tempfile.TemporaryDirectory(prefix="ctools-creplace-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), f"creplace_{parallel}", source, openmp=parallel)
