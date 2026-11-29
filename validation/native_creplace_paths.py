"""Exercise creplace's recognizer and checked stores, serial and parallel."""
import tempfile
from pathlib import Path

from validation import ROOT
from validation.native import run_test


def test_creplace_paths_native():
    source = '#include "' + (ROOT / "validation/native/creplace_paths.c").as_posix() + '"\n'
    with tempfile.TemporaryDirectory(prefix="ctools-creplace-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), f"creplace_{parallel}", source, openmp=parallel)
