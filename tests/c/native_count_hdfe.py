"""Native tests for distinct counting and standalone fixed-effect projection."""

import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.native import run_test


def test_count_hdfe_native():
    source = (ROOT / "tests/c/count_hdfe.c").read_text()
    source = source.replace('#include "alloc.h"', f'#include "{ROOT.as_posix()}/tests/c/alloc.h"')
    with tempfile.TemporaryDirectory(prefix="ctools-count-hdfe-") as tmp:
        run_test(Path(tmp), "count_hdfe", source)
