"""CUE iteration-limit reporting and singular final covariance rejection."""
import tempfile
from pathlib import Path
from tests import ROOT
from tests.harness.native import run_test

def test_audit_cue_native():
    source=(ROOT/'tests/c/audit_cue.c').read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory(prefix='ctools-audit-cue-') as tmp:
        run_test(Path(tmp),'audit_cue',source)
