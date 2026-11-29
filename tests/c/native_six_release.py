"""Native failure regressions complementing the six-command Stata suite."""
import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.native import harness, run_test


def test_six_release_native():
    source = (ROOT / "tests/c/cbsample_idpass.c").read_text(encoding="utf-8")
    source = source.replace(
        '#include "newcommands_mock.h"',
        '#include "' + (ROOT / "tests/c/newcommands_mock.h").as_posix() + '"',
    )
    with tempfile.TemporaryDirectory(prefix="ctools-six-release-") as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), "bootstrap_idpass_" + str(parallel), source,
                     modules=("ctools_parse.c",), openmp=parallel)
            run_test(Path(tmp), "range_release_" + str(parallel),
                     harness("memory_rangestat"), openmp=parallel)
