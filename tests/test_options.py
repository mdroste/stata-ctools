"""Option-by-option comparisons with the original commands (tests/options.py)."""

import pytest

from tests.options import CASES, run

COMMANDS = sorted({case["command"] for case in CASES})


@pytest.mark.stata
@pytest.mark.parametrize("command", COMMANDS)
def test_options(command, tmp_path):
    run(tmp_path, {command})
