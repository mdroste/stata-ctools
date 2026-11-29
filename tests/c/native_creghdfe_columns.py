"""creghdfe's column preparation, bit for bit against the passes it replaces."""
import tempfile
from pathlib import Path
from tests import ROOT
from tests.harness.native import run_test


def test_creghdfe_columns_native():
    source = (ROOT / 'tests/c/creghdfe_columns.c').read_text(encoding='utf-8')
    source = source.replace(
        '#include "newcommands_mock.h"',
        '#include "' + (ROOT / 'tests/c/newcommands_mock.h').as_posix() + '"',
    )
    with tempfile.TemporaryDirectory(prefix='ctools-creghdfe-columns-') as tmp:
        for parallel in (False, True):
            run_test(Path(tmp), 'creghdfe_columns_' + str(parallel), source, openmp=parallel)
