"""pytest setup for the ctools tests.

Stata: every .do file under tests/stata (outside lib/) is a test. The selected items run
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
    "test_cjoinby_paths_native",
    "test_cfuzzyjoin_kernels_native",
    "test_cgeonear_paths_native",
    # the programs whose failed allocations and thread creation must clean up
    "test_sort_fault_cleanup_and_teams_native",
    "test_vce_alloc_faults_native",
    "test_arena_reset_native",
    "test_thread_pool_create_failure_native",
    "test_cbinscatter_rank_solve_native",
    "test_cmerge_key_type_guard_native",
    "test_atomic_output_native",
    "test_counting_sort_native",
    "test_csort_ordered_native",
    "test_csort_stream_recovery_native",
    "test_csort_recovery_native",
    "test_msd_sort_native",
    "test_sort_keys_native",
    "test_split_tokens_native",
    "test_transport_values_native",
    "test_transport_scheduling_native",
    "test_contracts_native",
    "test_thread_policy_native",
}
# The memory programs (memory_build() in tests/harness/native.py) add float-cast-overflow.
EXTRA_SANITIZERS = dict.fromkeys(
    ["test_memory_regress_native", "test_memory_ppml_native", "test_memory_sampling_native",
     "test_memory_rangestat_native", "test_memory_remap_native", "test_memory_timsort_native",
     "test_memory_threads_native", "test_memory_styles_native"],
    "address,undefined,float-cast-overflow")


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
    folder = ROOT / "tests" / "stata"
    if file_path.suffix == ".do" and folder in file_path.parents:
        if file_path.relative_to(folder).parts[0] != "lib":
            return StataFile.from_parent(parent, path=file_path)
    return None


class StataFile(pytest.File):
    def collect(self):
        stata_cases()  # every file must declare how it completes
        yield StataCase.from_parent(self, name=self.path.stem)


class StataFailure(Exception):
    pass


class StataCase(pytest.Item):
    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.case = self.path.relative_to(ROOT / "tests" / "stata").with_suffix("").as_posix()
        self.add_marker(pytest.mark.stata)

    def runtest(self):
        problem = session_results(self.session)[self.case]
        if problem:
            raise StataFailure(problem)

    def repr_failure(self, excinfo, style=None):
        if isinstance(excinfo.value, StataFailure):
            return str(excinfo.value)
        return super().repr_failure(excinfo, style)

    def reportinfo(self):
        return self.path, None, "stata: " + self.case


RESULTS = pytest.StashKey()


def session_results(session):
    """Run every selected Stata case once, the first time one is reported."""
    if RESULTS not in session.config.stash:
        names = [item.case for item in session.items if isinstance(item, StataCase)]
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
