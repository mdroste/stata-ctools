"""cineq's kernels: parser, sort, statistics, sources and bootstrap."""
import tempfile
from pathlib import Path
from tests import ROOT
from tests.harness.native import run_test


def test_cineq_kernels_native():
    body = (ROOT / 'tests/c/cineq_kernels.c').read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory(prefix='ctools-cineq-kernels-') as tmp:
        run_test(Path(tmp), 'cineq_kernels', body, openmp=True)
