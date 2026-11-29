"""Repository checks, each in its own process so that its mocks stay there."""

import subprocess
import sys

import pytest

from tests import ROOT
from tests.repo.checks import CHECKS


@pytest.mark.parametrize("module,function", [c[1:] for c in CHECKS], ids=[c[0] for c in CHECKS])
def test_repository(module, function):
    result = subprocess.run(
        [sys.executable, "-c", f"from {module} import {function}; {function}()"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        errors="replace",
    )
    assert result.returncode == 0, (result.stdout + result.stderr)[-6000:]
