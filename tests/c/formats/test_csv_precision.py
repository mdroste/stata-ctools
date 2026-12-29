"""Check the decimal shortcuts independently of the Stata round trips."""

import tempfile
from pathlib import Path

from tests.harness.native import harness, run_test


def test_csv_precision_native():
    with tempfile.TemporaryDirectory(prefix="ctools-csv-precision-") as directory:
        run_test(Path(directory), "csv_precision", harness("csv_precision.c"), modules=("ctools_types.c",))
