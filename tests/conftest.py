"""pytest setup for the ctools tests.

Stata: every case in tests/stata/*.do is a test item. The selected items run
together the first time one of them is needed (tests/harness/stata.py), then
each reports its own result. C tests are the test_* functions in tests/c, and
repository checks the tests in tests/repo.
"""

import functools
import os
import platform
import random
import time

import pytest

from tests import ROOT
from tests.harness import stata

# C tests that run under AddressSanitizer as well as UBSan on Linux.
ASAN = {
    "test_parquet_paths_native",
    "test_parquet_write_native",
    "test_cineq_kernels_native",
    "test_csql_paths_native",
    "test_newcommands_native",
    "test_cjoinby_paths_native",
    "test_cfuzzyjoin_kernels_native",
    "test_cgeonear_paths_native",
    "test_sep24_native",
    "test_counting_sort_native",
    "test_csort_ordered_native",
    "test_csort_stream_recovery_native",
    "test_csort_recovery_native",
    "test_msd_sort_native",
    "test_sort_keys_native",
    "test_split_tokens_native",
    "test_transport_native",
    "test_transport_scheduling",
    "test_contracts_native",
    "test_thread_policy_native",
}
EXTRA_SANITIZERS = {"test_memory_safety_native": "address,undefined,float-cast-overflow"}


def pytest_addoption(parser):
    parser.addoption(
        "--stata-shuffle",
        type=int,
        metavar="SEED",
        help="run the selected Stata cases in a seeded random order",
    )


@functools.lru_cache(maxsize=None)
def stata_cases():
    return stata.cases()


def pytest_collect_file(file_path, parent):
    if file_path.suffix == ".do" and file_path.parent == ROOT / "tests" / "stata":
        return StataFile.from_parent(parent, path=file_path)
    return None


class StataFile(pytest.File):
    def collect(self):
        available, called = stata_cases()
        # Cases that other cases run are not run again on their own.
        for name, (path, _) in available.items():
            if path == self.path and name not in called:
                yield StataCase.from_parent(self, name=name)


class StataFailure(Exception):
    pass


class StataCase(pytest.Item):
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.add_marker(pytest.mark.stata)

    def runtest(self):
        problem = session_results(self.session)[self.name]
        if problem:
            raise StataFailure(problem)

    def repr_failure(self, excinfo, style=None):
        if isinstance(excinfo.value, StataFailure):
            return str(excinfo.value)
        return super().repr_failure(excinfo, style)

    def reportinfo(self):
        return self.path, None, "stata: " + self.name


RESULTS = pytest.StashKey()


def session_results(session):
    """Run every selected Stata case once, the first time one is reported."""
    if RESULTS not in session.config.stash:
        names = [item.name for item in session.items if isinstance(item, StataCase)]
        out = ROOT / "temp" / "tests" / time.strftime("stata-%Y%m%d-%H%M%S")
        print(f"\nStata logs: {out}", flush=True)
        try:
            session.config.stash[RESULTS] = stata.run_session(names, out)
        except Exception as error:  # noqa: BLE001 - every case reports the same cause
            session.config.stash[RESULTS] = {n: f"{type(error).__name__}: {error}" for n in names}
    return session.config.stash[RESULTS]


def pytest_collection_modifyitems(config, items):
    for item in items:
        parts = item.path.relative_to(ROOT).parts
        if parts[:2] == ("tests", "c"):
            item.add_marker(pytest.mark.native)
        elif parts[:2] == ("tests", "repo"):
            item.add_marker(pytest.mark.repo)
    seed = config.getoption("--stata-shuffle")
    if seed is not None:
        places = [i for i, item in enumerate(items) if isinstance(item, StataCase)]
        cases = [items[i] for i in places]
        random.Random(seed).shuffle(cases)
        for place, case in zip(places, cases):
            items[place] = case


@pytest.fixture(autouse=True)
def native_sanitizers(request, monkeypatch):
    """On Linux, give the C tests their sanitizers unless the caller chose."""
    if platform.system() != "Linux" or "CTOOLS_SANITIZERS" in os.environ:
        return
    name = getattr(request.node, "originalname", request.node.name)
    if name in ASAN:
        monkeypatch.setenv("CTOOLS_SANITIZERS", "address,undefined")
    elif name in EXTRA_SANITIZERS:
        monkeypatch.setenv("CTOOLS_SANITIZERS", EXTRA_SANITIZERS[name])
