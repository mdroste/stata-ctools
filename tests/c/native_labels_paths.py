"""Full encoder/decoder protocol and failure-path native coverage."""
import tempfile
from pathlib import Path
from tests import ROOT
from tests.harness.native import run_test


def test_labels_paths_native():
    source=(ROOT/'tests/c/labels_paths.c').read_text(encoding='utf-8')
    source=source.replace('#include "newcommands_mock.h"',
        '#include "'+(ROOT/'tests/c/newcommands_mock.h').as_posix()+'"')
    with tempfile.TemporaryDirectory(prefix='ctools-labels-paths-') as tmp:
        for parallel in (False,True):
            run_test(Path(tmp),'labels_paths_'+str(parallel),source,openmp=parallel)
