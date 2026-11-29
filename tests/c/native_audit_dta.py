"""The dataset writer preserves an existing target after a producer fails."""
import tempfile
from pathlib import Path
from tests import ROOT
from tests.harness.native import run_test


def test_audit_dta_transaction_native():
    with tempfile.TemporaryDirectory(prefix="ctools-dta-transaction-") as tmp:
        run_test(Path(tmp), "audit_dta_transaction",
                 (ROOT / "tests/c/audit_dta_transaction.c").read_text())
