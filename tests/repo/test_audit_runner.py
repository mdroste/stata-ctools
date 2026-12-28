"""Negative controls for the test harness and the published examples."""

import re
import subprocess
from pathlib import Path

import pytest

from scripts.stage_package import native_platform
from tests import test_examples as examples
from tests.harness import stata


def test_simultaneous_log_directories(tmp_path, monkeypatch):
    monkeypatch.setattr(stata.time, "strftime", lambda _: "stata-same-second-")
    first, second = (stata.log_directory(tmp_path) for _ in range(2))
    assert first.is_dir() and second.is_dir() and first != second


@pytest.fixture
def candidate(tmp_path, monkeypatch):
    monkeypatch.setattr(stata, "ROOT", tmp_path)
    monkeypatch.setenv("CTOOLS_TEST_PLUGIN_DIR", "selected build")
    monkeypatch.delenv("CTOOLS_EXPECTED_PLATFORM", raising=False)
    monkeypatch.setenv("CTOOLS_EXPECTED_REVISION", "a" * 40)
    plugin = tmp_path / "selected build" / f"ctools_{native_platform()}.plugin"
    plugin.parent.mkdir()
    plugin.touch()
    return plugin.resolve()


@pytest.mark.parametrize("end", ["success", "exit", "missing", "duplicate", "stale", "failed"])
def test_results_need_successful_driver(candidate, tmp_path, monkeypatch, end):
    name = "commands/csort/identity"
    monkeypatch.setattr(stata, "cases", lambda: {name: (tmp_path / "case.do", True)})
    monkeypatch.setattr(stata, "stata_command", lambda path: ["fake", path])
    seen = []

    def run(argv, **kwargs):
        if "--check-only" in argv:
            return
        seen.append(Path(argv[1]).read_text())
        nonce = re.search(r"CTOOLS_LAUNCH=(\w+)", seen[0])[1]
        if end == "stale":
            nonce = "old"
        marker = f"CTOOLS_LAUNCH={nonce} RC={9 if end == 'failed' else 0}\n"
        (tmp_path / "commands_csort_identity.log").write_text(
            f"TEST_RESULT {name} PASSED=1 FAILED=0 SKIPPED=0 RC=0 COMPLETE=checks\n"
            + marker * {"missing": 0, "duplicate": 2}.get(end, 1)
        )
        if end == "exit":
            raise subprocess.CalledProcessError(1, argv)

    monkeypatch.setattr(stata.subprocess, "run", run)
    result = stata.run_session([name], tmp_path)
    source, = seen
    assert source.index(str(candidate.parent)) < source.index("findfile " + candidate.name)
    assert source.index(candidate.as_posix()) < source.index("ctools, version")
    assert source.index("plugin_revision") < source.index("case.do")
    assert (result[name] is None) == (end == "success")


def test_missing_override_rejected(candidate):
    candidate.unlink()
    with pytest.raises(ValueError, match="Missing candidate"):
        stata.setup_paths()


def test_examples_check_actual_commands(tmp_path):
    guide = tmp_path / "guide.md"
    guide.write_text('```stata\n* permanently\ndisplay "permanently"\nerror 198\n```\n')
    source = examples.page_source(guide.name, guide, tmp_path)
    assert "@@DONE guide.md 1" in source and "error 198" in (tmp_path / "line1.do").read_text()
    for bad in ("* comment\n```", "ctools, threads(3) permanently\n```", "error 198",
                "ctools, update\nerror 198\n```"):
        guide.write_text("```stata\n" + bad)
        with pytest.raises(ValueError):
            examples.page_source(guide.name, guide, tmp_path)


def test_example_failures_are_local():
    page = "docs/commands/csql.md"
    with pytest.raises(AssertionError):
        examples.test_examples_run(page, f"\n@@DUCKDB 0\n@@FAIL {page}:1 r(601)\n@@DONE {page} 1")
    with pytest.raises(AssertionError):
        examples.test_examples_run(page, f"\n@@DUCKDB 601\n@@FAIL {page}:2 r(198)\n")
    with pytest.raises(AssertionError):
        examples.test_examples_run(page, f"\n@@DUCKDB 0\n@@DONE {page} 0")
    with pytest.raises(pytest.skip.Exception):
        examples.test_examples_run(page, "\n@@DUCKDB 601\n")


def test_examples_offline(tmp_path, monkeypatch):
    monkeypatch.setattr(examples, "CACHE", tmp_path)
    with pytest.raises(ValueError, match="Missing example fixture"):
        examples.cached("webuse example, clear")
    data = tmp_path / "example.dta"
    data.touch()
    assert examples.cached("webuse example, clear") == f"use {stata.quote(data)}, clear"
