"""The single Stata launch boundary: configured executable or local zsh alias.

Stata batch exit status alone does not report do-file failure. Each driver must
save _rc before logging/cleanup; a nonce rejects stale or interrupted output.
"""

import os
import re
import shlex
import subprocess
import sys
import tempfile
import time
import uuid
from contextlib import contextmanager
from pathlib import Path

from tests import ROOT


@contextmanager
def benchmark_data(out, *, keep=False):
    """Share generated data across benchmark sessions, then remove it even on failure."""
    if keep:
        yield Path(out)
    else:
        with tempfile.TemporaryDirectory(prefix="data-", dir=out) as tmp:
            yield Path(tmp)


def link_directory(link, target):
    """Symlink a directory; on Windows without the symlink privilege, a junction.

    Removing a junction (as TemporaryDirectory's cleanup does) leaves the target alone.
    """
    try:
        Path(link).symlink_to(target, target_is_directory=True)
    except OSError:
        if os.name != "nt":
            raise
        import _winapi

        _winapi.CreateJunction(str(Path(target).resolve()), str(link))


@contextmanager
def io_workspace():
    """Give legacy relative-path I/O tests disposable data, retaining external logs."""
    with tempfile.TemporaryDirectory(prefix="ctools-io-") as tmp:
        workspace = Path(tmp)
        for name in ("build", "tests", "benchmarks"):
            link_directory(workspace / name, ROOT / name)
        # cio_export_test shares these output paths across the option suites.
        for name in ("native", "result"):
            (workspace / "temp/io_allformats" / name).mkdir(parents=True)
        yield workspace


def stata_command(driver):
    executable = os.environ.get("CTOOLS_STATA_EXECUTABLE")
    driver = str(Path(driver).resolve())
    if executable:
        # A path, not a shell command: spaces need no shell quoting.
        batch = ["/e", "do"] if os.name == "nt" else ["-q", "-b", "do"]
        return [executable, *batch, driver]
    if os.name == "nt":
        raise ValueError("Set CTOOLS_STATA_EXECUTABLE to the licensed Stata executable")
    # Retain the existing local alias workflow; CI configures an executable.
    return ["/bin/zsh", "-lic", "stata -q -b do " + shlex.quote(driver)]


class CaseFailure(ValueError):
    """The driver finished with its documented case-failure code."""


def validate_completion(text, nonce):
    markers = [line for line in text.splitlines() if line.startswith("CTOOLS_LAUNCH=")]
    if markers == [f"CTOOLS_LAUNCH={nonce} RC=9"]:
        raise CaseFailure("Stata reported failed checks")
    if markers != [f"CTOOLS_LAUNCH={nonce} RC=0"]:
        raise ValueError(f"Stata failed or did not finish this driver: {markers}")


def candidate_path():
    """Resolve before a fixture changes cwd. The override can contain just the plugin."""
    from scripts.stage_package import native_platform

    folder = (ROOT / (os.getenv("CTOOLS_TEST_PLUGIN_DIR") or "build")).resolve()
    plugin = folder / f"ctools_{native_platform()}.plugin"
    if not plugin.is_file():
        raise ValueError(f"Missing candidate plugin: {plugin}")
    return plugin


def setup_paths():
    plugin = candidate_path()
    lines = [f"adopath ++ {quote(ROOT / 'src/ado')}", f"adopath ++ {quote(ROOT / 'build')}"]
    if plugin.parent != ROOT / "build":
        lines.append(f"adopath ++ {quote(plugin.parent)}")
    lines += [
        "quietly mata: mata mlib index",
        f"findfile {plugin.name}",
        f"""assert subinstr(`"`r(fn)'"', char(92), "/", .) == {quote(plugin.as_posix())}""",
    ]
    revision = os.environ.get("CTOOLS_EXPECTED_REVISION", "")
    expected_platform = os.environ.get("CTOOLS_EXPECTED_PLATFORM", "")
    if expected_platform:
        from scripts.stage_package import native_platform

        if native_platform() != expected_platform or not os.environ.get("CTOOLS_STATA_EXECUTABLE"):
            raise ValueError(
                "Licensed runner platform/executable does not match the candidate artifact"
            )
    if revision:
        if not re.fullmatch("[0-9a-f]{40}", revision):
            raise ValueError("Expected revision must be a full commit SHA")
        lines += [
            "ctools, version",
            f'assert "`r(plugin_revision)\'" == "{revision}"',
        ]
    return lines


def quote(value):
    """Quote a Stata argument, including paths with spaces or ordinary quotes."""
    value = str(value)
    if "\n" in value or "\r" in value or "`" in value:
        raise ValueError("unsupported Stata path characters")
    return '`"' + value + "\"'"


def launch_driver(driver, log, *, rc_local="rc", cwd=ROOT, settings_home=None):
    source = Path(driver).read_text()
    if not re.fullmatch(r"[A-Za-z_][A-Za-z_0-9]*", rc_local):
        raise ValueError("invalid return-code local")
    if not source.rstrip().endswith("exit, clear"):
        raise ValueError("batch driver must end with exit, clear")
    if "\nlog close\n" not in source:
        raise ValueError("batch driver must close its log after reporting _rc")
    nonce = uuid.uuid4().hex
    source = source.replace(
        "\nlog close\n", f'\ndi "CTOOLS_LAUNCH={nonce} RC=`{rc_local}\'"\nlog close\n'
    )
    log = Path(log)
    log.unlink(missing_ok=True)
    with tempfile.TemporaryDirectory(prefix="ctools-stata-") as tmp:
        executable = Path(tmp) / "driver.do"
        # Stata opens driver.log before reading the do-file. Start in scratch
        # space, then restore the requested working directory for suite paths.
        executable.write_text(f"cd {quote(Path(cwd).resolve())}\n" + source)
        cmd = stata_command(executable)
        env = os.environ.copy()
        if env.get("CTOOLS_TEST_PLUGIN_DIR"):
            env["CTOOLS_TEST_PLUGIN_DIR"] = str(candidate_path().parent)
        if env.get("CSQL_DUCKDB"):
            env["CSQL_DUCKDB"] = str((ROOT / env["CSQL_DUCKDB"]).resolve())
        if settings_home is not None:
            # Keep the real login profile for the alias. Change HOME only after
            # shell initialization, before Stata loads its first plugin.
            home = str(settings_home.resolve())
            overrides = dict(HOME=home, APPDATA=home, XDG_CONFIG_HOME=home,
                             CTOOLS_TEST_SETTINGS_HOME=home, CTOOLS_NUM_THREADS="")
            if cmd[:2] == ["/bin/zsh", "-lic"]:
                cmd[-1] = "export " + " ".join(
                    f"{key}={shlex.quote(value)}" for key, value in overrides.items()
                ) + "; " + cmd[-1]
            else:
                env.update(overrides)
        subprocess.run(cmd, cwd=tmp, check=True, env=env)
    text = log.read_text(errors="replace") if log.exists() else ""
    try:
        validate_completion(text, nonce)
    except ValueError:
        print(text[-20000:])
        raise
    return text


def run_do(path, log, args=(), markers=(), *, cwd=ROOT):
    source = f"""clear all
set more off
set linesize 255
capture log close _all
log using {quote(log)}, text replace
capture noisily do {quote(Path(path).resolve())} {' '.join(quote(a) for a in args)}
local rc = _rc
log close
exit, clear
"""
    with tempfile.TemporaryDirectory(prefix="ctools-do-") as tmp:
        driver = Path(tmp) / "driver.do"
        driver.write_text(source)
        text = launch_driver(driver, log, cwd=cwd)
    for marker in markers:
        if marker not in text.splitlines():
            raise ValueError(f"missing completion marker: {marker}")
    return text


def workload_source(name):
    """Freeze ordinary Stata source with the selected workload as its first argument."""
    matches = [
        p
        for p in (ROOT / "benchmarks").glob("*.do")
        if f'if "`__workload\'" == "{name}" {{' in p.read_text()
    ]
    if len(matches) != 1:
        raise ValueError(f"Expected one benchmark workload {name}, found {matches}")
    return 'local __workload "' + name + '"\n' + matches[0].read_text()


def write_workload(name, destination):
    destination.write_text(workload_source(name))
    return destination


def cases():
    """{name: (path, counted)} for every test file under tests/stata.

    A test's name is its path there without .do. It reports every check
    through test_pass/test_fail and ends by setting CTOOLS_TEST_COMPLETE to
    "checks"; at least one check must pass. (counted is always True: the
    bare-assert kind "asserts" is no longer accepted.)
    """
    found = {}
    folder = ROOT / "tests/stata"
    for path in sorted(folder.rglob("*.do")):
        relative = path.relative_to(folder)
        if relative.parts[0] == "lib":
            continue
        kinds = set(
            re.findall(r'^[ \t]*global CTOOLS_TEST_COMPLETE "(\w*)"', path.read_text(encoding="utf-8"), re.M)
        )
        if kinds != {"checks"}:
            raise ValueError(f'{relative}: end with global CTOOLS_TEST_COMPLETE "checks", not {sorted(kinds)}')
        found[relative.with_suffix("").as_posix()] = (path, kinds == {"checks"})
    public = {p.stem for p in (ROOT / "build").glob("*.sthlp")} - {"ctools"}
    missing = public - {name.split("/")[1] for name in found if name.startswith("commands/")}
    if missing:
        raise ValueError(f"Missing public-command tests: {sorted(missing)}")
    return found


RESULT = re.compile(
    r"^TEST_RESULT ([\w/.-]+) PASSED=(\d+) FAILED=(\d+) SKIPPED=(\d+) RC=(\d+) COMPLETE=(\w*)$", re.M
)


def parse_results(text):
    found = {}
    for name, passed, failed, skipped, rc, complete in RESULT.findall(text):
        if name in found:
            raise ValueError("Duplicate result: " + name)
        found[name] = (int(passed), int(failed), int(skipped), int(rc), complete)
    return found


def case_failed(record, counted):
    """A case fails on a bad rc, an unfinished body, any failed or skipped
    check, or, when it counts its checks, none that passed."""
    passed, failed, skipped, rc, complete = record
    kind = "checks" if counted else "asserts"
    return bool(rc or complete != kind or failed or skipped or (counted and not passed))


def validate_results(text, expected):
    found = parse_results(text)
    if found.keys() != set(expected):
        raise ValueError(
            f"Incomplete results: missing={set(expected)-found.keys()}, extra={found.keys()-set(expected)}"
        )
    for name, counted in expected.items():
        if case_failed(found[name], counted):
            raise ValueError(f"Failed or incomplete {name}: {found[name]}")
    return found


def case_problems(text, expected):
    """{name: None or what went wrong, with the end of that case's output}."""
    found = parse_results(text)
    lines = text.splitlines()
    problems = {}
    for name, counted in expected.items():
        if name in found and not case_failed(found[name], counted):
            problems[name] = None
            continue
        if name not in found:
            problems[name] = "did not run: the Stata session ended before this case\n" + "\n".join(
                lines[-40:]
            )
            continue
        passed, failed, skipped, rc, complete = found[name]
        end = next(i for i, line in enumerate(lines) if line.startswith(f"TEST_RESULT {name} "))
        begin = max(
            (i for i in range(end) if lines[i].startswith(". capture noisily do ")), default=0
        )
        segment = [x for x in lines[begin:end] if x.strip() and not x.startswith("r; t=")]
        problems[name] = (
            f"passed={passed} failed={failed} skipped={skipped} rc={rc} "
            f"completed={complete or 'no'}\n" + "\n".join(segment[-60:])
        )
    return problems


def run_groups(names, out, *, fixture_args=None, cwd=ROOT, check=True):
    available = cases()
    expected = {name: available[name][1] for name in names}
    fixture_args = fixture_args or {}
    if "shared/io/encoding" in names and "shared/io/encoding" not in fixture_args:
        from tests.harness.io_encoding_fixtures import make

        fixture_args = {**fixture_args, "shared/io/encoding": [make(out / "io_encoding_fixtures")]}
    log = out / ("stata.log" if len(names) > 1 else names[0].replace("/", "_") + ".log")
    lines = [
        "clear all",
        "set more off",
        "set linesize 255",
        "capture log close _all",
        f"log using {quote(log)}, text replace",
        "local rc = 0",
    ]
    lines += setup_paths()
    # Every case starts from this search path and working directory, and they
    # are put back after it, so one case cannot change what the next one runs.
    lines += [
        "local __plus : sysdir PLUS",
        "local __personal : sysdir PERSONAL",
        "local __path : copy global S_ADO",
        "local __pwd `\"`c(pwd)'\"'",
    ]
    if any(expected.values()):
        lines += [
            "foreach cmd in reghdfe ivreghdfe ppmlhdfe psmatch2 binscatter rangestat rangejoin winsor2 gstats {",
            "    capture which `cmd'",
            "    if _rc {",
            '        di as error "Required validation reference missing: `cmd\'"',
            "        local rc = 9",
            "    }",
            "}",
        ]
    # CTOOLS_TEST_FINGERPRINT names a file that receives every check's name
    # (tests/stata/lib/fingerprint.do), to compare two runs check by check.
    fingerprint = os.environ.get("CTOOLS_TEST_FINGERPRINT", "")
    target = quote(Path(fingerprint).resolve()) if fingerprint else '""'
    lines += ["global CTOOLS_TEST_FINGERPRINT " + target]
    lines += ["if !`rc' {"]
    for name in names:
        path, counted = available[name]
        args = list(fixture_args.get(name, ()))
        lines += [
            f'global CTOOLS_TEST_CASE "{name}"',
            "global TESTS_PASSED = 0",
            "global TESTS_FAILED = 0",
            "global TESTS_SKIPPED = 0",
            'global CTOOLS_TEST_COMPLETE ""',
            f"capture noisily do {quote(path)} " + " ".join(map(quote, args)),
            "local case_rc = _rc",
            "sysdir set PLUS `\"`__plus'\"'",
            "sysdir set PERSONAL `\"`__personal'\"'",
            "global S_ADO : copy local __path",
            "quietly cd `\"`__pwd'\"'",
            f'di "TEST_RESULT {name} PASSED=$TESTS_PASSED FAILED=$TESTS_FAILED SKIPPED=$TESTS_SKIPPED RC=`case_rc\' COMPLETE=$CTOOLS_TEST_COMPLETE"',
            f'if `case_rc\' | "$CTOOLS_TEST_COMPLETE" != "{"checks" if counted else "asserts"}" local rc = 9',
        ]
        lines += ["if $TESTS_FAILED | $TESTS_SKIPPED local rc = 9"]
        if counted:
            lines += ["if $TESTS_PASSED == 0 local rc = 9"]
    lines += ["}", "log close", "exit, clear"]
    with tempfile.TemporaryDirectory(prefix="driver-", dir=out) as temporary:
        driver = Path(temporary) / "run.do"
        driver.write_text("\n".join(lines) + "\n")
        try:
            if names == ["commands/ctools/threads"]:
                home = Path(temporary) / "settings home"
                home.mkdir()
                # Read in the test session what a separate process saved.
                seed = Path(temporary) / "save.do"
                seed_log = out.resolve() / "save_threads.log"
                seed.write_text("\n".join([
                    "clear all", "set linesize 255", "capture log close _all",
                    f"log using {quote(seed_log)}, text replace", *setup_paths(),
                    "quietly ctools, environment_check",
                    f"""assert strpos(subinstr(`"`r(threads_file)'"', char(92), "/", .), {quote(home.resolve().as_posix() + "/")}) == 1""",
                    "capture noisily ctools, threads(4) permanently",
                    "local rc = _rc", "log close", "exit, clear", "",
                ]))
                launch_driver(seed, seed_log, cwd=cwd, settings_home=home)
                text = launch_driver(driver, log, cwd=cwd, settings_home=home)
            else:
                text = launch_driver(driver, log, cwd=cwd)
        except (ValueError, subprocess.CalledProcessError) as error:
            if check:
                raise
            text = log.read_text(errors="replace") if log.exists() else str(error)
            problems = case_problems(text, expected)
            if isinstance(error, CaseFailure) and any(problems.values()):
                return problems
            return {name: f"Stata launch failed: {error}\n{detail or ''}"
                    for name, detail in problems.items()}
    if not check:
        return case_problems(text, expected)
    results = validate_results(text, expected)
    for name, values in results.items():
        print(f"PASS {name}" + (f": {values[0]} checks" if expected[name] else ""), flush=True)
    return results


# Tests that read files built for them, in a disposable working directory, and
# which set of files each needs.
FIXTURE_CASES = {
    "commands/cimport/malformed_files": "office_files",
    "shared/io/delimited_options": "io_delimited_options",
    "shared/io/excel_options": "io_excel_options",
    "shared/io/formats": "io_formats",
    "shared/io/integrity": "integrity_files",
    "shared/io/parity": "io_parity",
    "shared/io/xlsx_text_nodes": "office_files",
}


def run_fixture(name, out, *, check=True):
    from tests.harness import fixtures

    kind = FIXTURE_CASES[name]
    with io_workspace() as workspace:
        folder = workspace / "temp" / {"io_formats": "io_allformats"}.get(kind, kind)
        folder.mkdir(parents=True, exist_ok=True)
        plugin = str(candidate_path().parent) if os.getenv("CTOOLS_TEST_PLUGIN_DIR") else ""
        if kind == "io_parity":
            fixtures.parity_fixtures(folder)
            args = [plugin]
        elif kind == "io_formats":
            for sub in ("native", "result"):
                (folder / sub).mkdir(exist_ok=True)
            fixtures.shapefiles(folder)
            fixtures.codec_fixtures(folder)
            fixtures.failure_fixtures(folder)
            fixtures.injection_fixtures(folder)
            args = [plugin]
        elif kind == "io_delimited_options":
            fixtures.delimited_fixtures(folder)
            fixtures.delimited_parity_fixtures(folder)
            args = [folder]
        elif kind == "io_excel_options":
            fixtures.excel_fixtures(folder)
            fixtures.formula_fixtures(folder)
            fixtures.excel_import_fixtures(folder)
            for ext in ("xls", "xlsx"):
                (folder / f"{ext}_invalid.{ext}").write_bytes(b"invalid file header\n")
                (folder / f"{ext}_truncated.{ext}").write_bytes(
                    (folder / f"display_formats.{ext}").read_bytes()[:16]
                )
            args = [folder]
        elif kind == "integrity_files":
            fixtures.integrity_fixtures(folder)
            args = [folder, plugin]
        elif kind == "office_files":
            fixtures.regression_fixtures(folder)
            args = [folder]
        else:
            raise ValueError("Unknown fixture case: " + name)
        result = run_groups([name], out, fixture_args={name: args}, cwd=workspace, check=check)
        if kind == "io_excel_options" and (check or result[name] is None):
            print(
                f"PASS {fixtures.compare_formula_outputs(folder)} formula/calculation-chain comparisons"
            )
        return result


def log_directory(root):
    """Keep logs separate even when parallel pytest sessions start in the same second."""
    root.mkdir(parents=True, exist_ok=True)
    return Path(tempfile.mkdtemp(prefix=time.strftime("stata-%Y%m%d-%H%M%S-"), dir=root))


def run_session(names, out):
    """Run the selected cases and return {name: None or what went wrong}.

    Cases that count their checks share one Stata session; the others, and the
    ones that need files made for them, get their own. A problem in one case,
    including in preparing its files, does not stop the rest.
    """
    available = cases()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    # Check offline inputs before launching anything.
    subprocess.run(
        [sys.executable, "scripts/fetch_test_data.py", "--check-only"], cwd=ROOT, check=True
    )
    # strl_transfer takes its transport fixture as an argument, so it runs alone
    isolated = {"shared/strl_transfer", "commands/ctools/threads", "commands/cfuzzyjoin/options",
                "shared/io/frame_native", "shared/io/frame_ccollapse", "shared/io/frame_cgeonear"}
    # The forced-kernel tests assume the normal generator of a fresh
    # session. A versioned set seed in another case can change it.
    isolated.update(n for n in names if n.startswith("commands/cgenerate/"))
    shared = [n for n in names if available[n][1] and n not in FIXTURE_CASES and n not in isolated]
    groups = ([shared] if shared else []) + [[n] for n in names if n not in shared]
    problems = {}
    for group in groups:
        first = group[0]
        try:
            if first in FIXTURE_CASES:
                problems.update(run_fixture(first, out, check=False))
                continue
            fixture_args = {}
            if first.startswith("shared/io/frame_"):
                from tests.harness.io_encoding_fixtures import make

                fixture_args = {first: [make(out / first.split("/")[-1])]}
            if first == "commands/cfuzzyjoin/options":
                children = out.resolve() / "empty inputs"
                children.mkdir(exist_ok=True)
                for mode in ("group", "columns", "match_master", "match_using", "link_master", "link_using"):
                    result = children / (mode + ".txt")
                    result.unlink(missing_ok=True)
                    run_do(available[first][0], children / (mode + ".log"), ("child", mode, result))
                fixture_args = {first: [children]}
            if first == "shared/strl_transfer":
                from benchmarks.bench import transport_fixture

                fixture_args = {first: [transport_fixture(out)]}
            problems.update(run_groups(group, out, fixture_args=fixture_args, check=False))
        except Exception as error:  # noqa: BLE001 - reported against the cases it stopped
            for name in group:
                problems[name] = f"{type(error).__name__}: {error}"
    return problems
