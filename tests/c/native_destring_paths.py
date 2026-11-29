"""Destring production conversion and failure-path sanitizer coverage."""
import tempfile
from pathlib import Path
from tests import ROOT
from tests.harness.native import run_test


def test_destring_paths_native():
    source=(ROOT/'tests/c/destring_paths.c').read_text(encoding='utf-8')
    source=source.replace('#include "newcommands_mock.h"',
        '#include "'+(ROOT/'tests/c/newcommands_mock.h').as_posix()+'"')
    with tempfile.TemporaryDirectory(prefix='ctools-destring-paths-') as tmp:
        for parallel in (False,True):
            run_test(Path(tmp),'destring_paths_'+str(parallel),source,
                     modules=('ctools_parse.c',),openmp=parallel)
