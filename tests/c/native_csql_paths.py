"""csql without DuckDB: SQL scanning, COPY, names, JSON, dates, distributions, Parquet metadata."""
import tempfile
from pathlib import Path
from tests import ROOT
from tests.harness.native import run_test


def test_csql_paths_native():
    body = (ROOT / 'tests/c/csql_paths.c').read_text(encoding='utf-8')
    with tempfile.TemporaryDirectory(prefix='ctools-csql-paths-') as tmp:
        run_test(Path(tmp), 'csql_paths', body)
