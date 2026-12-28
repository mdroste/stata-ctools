"""Check runner: executable checks and their negative controls."""

import contextlib
import csv
import io
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest
from functools import partial
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from benchmarks import bench as benchmark
from tests import options as coverage
from tests.harness import stata as launcher
from benchmarks import bench_profiles
from tests.harness import native as native_harness
from benchmarks.bench import timing_summarize as summarize
from tests.options import CASES, source, validate_cases


class performance_ProfileEvidence(unittest.TestCase):
    def test_every_public_command_has_a_readme_benchmark(self):
        root = bench_profiles.ROOT
        commands = {path.stem for path in (root / "build").glob("*.sthlp")} - {"ctools"}
        self.assertEqual(bench_profiles.profile_select(["all"]), list(bench_profiles.profile_PAIRS))
        readme = (root / "README.md").read_text(encoding="utf-8")
        guide = (root / "docs/performance/README.md").read_text(encoding="utf-8")
        chart = {name: refs for _, group in bench_profiles.profile_CHART for name, refs in group}
        self.assertEqual(commands, set(chart))
        results = (bench_profiles.profile_PUBLISHED / "results.md").read_text(encoding="utf-8")
        speedups = bench_profiles.profile_speedups(bench_profiles.profile_PUBLISHED / "timings.csv")
        self.assertEqual(
            bench_profiles.profile_CHART_FILE.read_text(encoding="utf-8"),
            bench_profiles.profile_chart_svg(speedups),
        )
        with bench_profiles.profile_OTHER.open(encoding="utf-8", newline="") as source:
            workloads = {(row["ctools"], row["reference"]) for row in csv.DictReader(source)}
        workloads.update(
            (bench_profiles.profile_CTOOLS[pair].split(",")[0], ref)
            for pair, ref in bench_profiles.profile_COMMANDS.items()
        )
        for name, refs in chart.items():
            self.assertIn(f"[`{name}`](docs/commands/{name}.md)", readme)
            self.assertIn(f"| `{name}`", guide)
            self.assertRegex(results, rf"\| `{name}(?:`|,| )")
            self.assertTrue(set(refs).intersection(speedups), name)
            for ref in refs:
                self.assertIn((name, ref), workloads)
        for name, aliases in bench_profiles.profile_ALIASES.items():
            for alias in aliases:
                self.assertIn(f"`{alias}`", readme)
                self.assertEqual(
                    bench_profiles.profile_select([alias]), bench_profiles.profile_select([name])
                )

    def test_selected_pair_and_incomplete_results(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "timings.csv"
            header = "command,observations,method,seconds,rc,check_rc\n"
            ref = "distinct,1000000,ref,1,0,0\n"
            candidate = "distinct,1000000,c,0.1,0,0\n"
            path.write_text(header + ref + candidate)
            _, ranges = bench_profiles.profile_summarize(path, [1000000], ["distinct"])
            self.assertEqual(ranges, {"distinct": "10×"})
            for rows in [ref, ref + candidate + candidate]:
                path.write_text(header + rows)
                with self.assertRaises(ValueError):
                    bench_profiles.profile_summarize(path, [1000000], ["distinct"])
            path.write_text(header + ref + candidate.replace(",0,0\n", ",0,9\n"))
            _, ranges = bench_profiles.profile_summarize(path, [1000000], ["distinct"])
            self.assertEqual(ranges, {"distinct": "—"})

    def test_selected_publish_keeps_other_pairs_and_draws_chart(self):
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory) / "run"
            published = Path(directory) / "published"
            out.mkdir()
            published.mkdir()
            (out / "profile.log").write_text("PROFILE_COMPLETE\nPROFILE_EXIT rc=0\n")
            header = "command,observations,method,seconds,rc,check_rc\n"
            sort_rows = "".join(
                f"sort,{n},ref,2,0,0\nsort,{n},c,1,0,0\n" for n in bench_profiles.profile_SIZES
            )
            (published / "timings.csv").write_text(
                header + sort_rows + "".join(
                    f"distinct,{n},ref,1,0,0\ndistinct,{n},c,0.5,0,0\n" for n in bench_profiles.profile_SIZES
                )
            )
            (out / "timings.csv").write_text(
                header + "".join(
                    f"distinct,{n},ref,1,0,0\ndistinct,{n},c,0.1,0,0\n" for n in bench_profiles.profile_SIZES
                )
            )
            (published / "other_workloads.csv").write_text(
                "ctools,reference,low,high,page\nccollapse,collapse,1.1,21,x\n"
            )
            with patch.multiple(
                bench_profiles,
                profile_PUBLISHED=published,
                profile_OTHER=published / "other_workloads.csv",
                profile_CHART_FILE=published / "speedups.svg",
            ), contextlib.redirect_stdout(io.StringIO()):
                bench_profiles.profile_main([str(out), "--pairs", "distinct", "--publish"])
            timings = (published / "timings.csv").read_text()
            self.assertIn("distinct,1000000,c,0.1,0,0", timings)
            self.assertNotIn("distinct,1000000,c,0.5,0,0", timings)
            self.assertIn(sort_rows, timings)
            chart = (published / "speedups.svg").read_text(encoding="utf-8")
            self.assertTrue(chart.startswith("<svg"))
            self.assertNotIn("<rect width", chart)  # no background fill
            # Each ctools command is named once; collapse comes from other_workloads.csv.
            for name, label in (("cdistinct", "10×"), ("csort", "2×"), ("ccollapse", "1.1–30×")):
                self.assertEqual(chart.count(f">{name}<"), 1)
                self.assertIn(f">{label}<", chart)

    def test_limited_pair_runs_at_fewer_sizes(self):
        sizes = list(bench_profiles.profile_SIZES)
        limit = bench_profiles.profile_LIMITS["qreg"]
        self.assertGreater(max(sizes), limit)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "timings.csv"
            header = "command,observations,method,seconds,rc,check_rc\n"
            rows = "".join(f"qreg,{n},ref,3,0,0\nqreg,{n},c,1,0,0\n" for n in sizes if n <= limit)
            path.write_text(header + rows)
            details, ranges = bench_profiles.profile_summarize(path, sizes, ["qreg"])
            self.assertEqual(ranges, {"qreg": "3×"})
            self.assertNotIn(f"{max(sizes):,}", details)
            # A timing above the limit is as wrong as a missing one below it.
            above = f"qreg,{max(sizes)},ref,3,0,0\nqreg,{max(sizes)},c,1,0,0\n"
            for wrong in (rows + above, rows.replace(f"qreg,{limit},c,1,0,0\n", "")):
                path.write_text(header + wrong)
                with self.assertRaises(ValueError):
                    bench_profiles.profile_summarize(path, sizes, ["qreg"])

    def test_chart_places_every_benchmarked_command(self):
        charted = [ref for _, commands in bench_profiles.profile_CHART for _, refs in commands for ref in refs]
        self.assertEqual(len(charted), len(set(charted)))
        with bench_profiles.profile_OTHER.open(encoding="utf-8", newline="") as source:
            other = [row["reference"] for row in csv.DictReader(source)]
        self.assertFalse(set(charted) & bench_profiles.profile_CHART_HIDDEN)
        self.assertEqual(
            set(charted) | bench_profiles.profile_CHART_HIDDEN,
            {*bench_profiles.profile_COMMANDS.values(), *other},
        )
        # Above the cap, the label says so rather than giving the ratio.
        self.assertEqual(bench_profiles.profile_range_text(2825, 16193), ">1,000×")
        self.assertEqual(bench_profiles.profile_range_text(470, 1500), "470–>1,000×")
        self.assertEqual(bench_profiles.profile_range_text(9.6, 9.9), "9–10×")

    def test_refresh_names_and_best_of_passes(self):
        select = bench_profiles.profile_select
        self.assertEqual(select(["sort"]), ["sort", "sort_str"])
        self.assertEqual(select(["csort"]), ["sort", "sort_str"])
        self.assertEqual(select(["cmerge"]), ["merge", "merge_11"])  # join is not charted
        self.assertEqual(select(["join", "reghdfe_3fe"]), ["join", "reghdfe_3fe"])
        self.assertIn("fereg_5fe", select(["creghdfe"]))
        for wrong in ("cfuzzyjoin", "reclink", "nosuchcommand"):
            with self.assertRaises(ValueError):
                select([wrong])
        sizes = bench_profiles.profile_SIZES
        header = "command,observations,method,seconds,rc,check_rc\n"
        with tempfile.TemporaryDirectory() as directory:
            files = []
            for i, seconds in enumerate(("2", "1.5")):
                files.append(Path(directory) / f"{i}.csv")
                files[-1].write_text(header + "".join(
                    f"distinct,{n},{m},{seconds},0,0\n" for n in sizes for m in ("ref", "c")
                ))
            best = bench_profiles.profile_best(files, ["distinct"], sizes)
            self.assertEqual(best.count(",1.5,0,0"), 2 * len(sizes))
            with self.assertRaises(ValueError):
                bench_profiles.profile_best(files, ["distinct", "sort"], sizes)

    def test_cases_of_one_command_share_a_bar(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "timings.csv"
            rows = "command,observations,method,seconds,rc,check_rc\n"
            for n in bench_profiles.profile_SIZES:
                rows += f"reghdfe,{n},ref,4,0,0\nreghdfe,{n},c,1,0,0\n"
                rows += f"reghdfe_cluster,{n},ref,9,0,0\nreghdfe_cluster,{n},c,1,0,0\n"
                # A failed case is left out rather than shrinking the range.
                rows += f"reghdfe_3fe,{n},ref,1,0,0\nreghdfe_3fe,{n},c,1,9,0\n"
            path.write_text(rows)
            with patch.object(bench_profiles, "profile_OTHER", Path(directory) / "none.csv"):
                found = bench_profiles.profile_speedups(path)
            self.assertEqual(found["reghdfe"][:2], (4.0, 9.0))

    def test_pair_names_match_profiles_do(self):
        text = (bench_profiles.ROOT / "benchmarks/profiles.do").read_text(encoding="utf-8")
        for pair, name in (("winsor", "gstats winsor"), ("export_pq", "pq save"), ("import_pq", "pq use")):
            self.assertIn(f'local stata_{pair} "{name}"', text)
            self.assertEqual(bench_profiles.profile_COMMANDS[pair], name)

    def test_pairs_and_limits_match_the_stata_workload(self):
        folder = bench_profiles.ROOT / "benchmarks"
        for name in ("profiles.do", "readme_benchmarks.do"):
            text = (folder / name).read_text(encoding="utf-8")
            pairs = re.search(r'local allpairs "([^"]+)"', text)[1].split()
            self.assertEqual(sorted(pairs), sorted(bench_profiles.profile_COMMANDS), name)
            limits = {m[1]: int(m[2]) for m in re.finditer(r"local limit_(\w+) (\d+)", text)}
            self.assertEqual(limits, bench_profiles.profile_LIMITS, name)
        # Each pair times the ctools command the summary names for it.
        workload = (folder / "profiles.do").read_text(encoding="utf-8")
        timed = dict(re.findall(r'local c_(\w+) `?"(.+?)"\'?\s*$', workload, re.M))
        for pair in bench_profiles.profile_COMMANDS:
            command = timed[pair]
            shared = re.fullmatch(r"`c_(\w+)'", command)
            if shared:
                command = timed[shared[1]]
            ctools = bench_profiles.profile_CTOOLS.get(pair, "c" + pair).split(",")[0]
            # A command too quick to time once is repeated by profile_repeat,
            # the same number of times as its Stata command.
            words = command.split()
            if words[0] == "profile_repeat":
                times = words[1]
                self.assertIn(f"local ref_{pair} ", workload)
                self.assertRegex(workload, rf'local ref_{pair} `?"profile_repeat {times} ')
                words = words[2:]
            self.assertEqual(words[0].rstrip(","), ctools, pair)


class performance_CommandTimingEvidence(unittest.TestCase):
    def fixture(self, directory, label="b1", *, seconds="0.2", signature="sig"):
        out = Path(directory)
        (out / f"{label}.manifest.json").write_text(
            json.dumps(dict(label=label, sizes=[2000], threads=1, reps=1, cases=["split"]))
        )
        log = (
            f"TIMING,{label},2000,split,1,0,0.3,0,2000,43\n"
            f"TIMING,{label},2000,split,1,1,{seconds},0,2000,43\n"
            f"TIMING_CHECK,{label},2000,split,1,{signature},.\n"
            f"TIMING_COMPLETE label={label}\nCTOOLS_LAUNCH=abcd RC=0\n"
        )
        (out / f"{label}.log").write_text(log)
        return out, log

    def reject(self, transform):
        with tempfile.TemporaryDirectory() as directory:
            out, log = self.fixture(directory)
            (out / "b1.log").write_text(transform(log))
            with self.assertRaises(ValueError):
                summarize(out)
            self.assertFalse((out / "summary.csv").exists())

    def test_complete(self):
        with tempfile.TemporaryDirectory() as directory:
            out, _ = self.fixture(directory)
            self.fixture(directory, "c1")
            with contextlib.redirect_stdout(io.StringIO()):
                summarize(out)
            self.assertIn("b,2000,split,1,1,0.2", (out / "summary.csv").read_text())
            self.assertEqual(len((out / "raw.csv").read_text().splitlines()), 5)

    def test_missing_trial(self):
        self.reject(lambda log: log.replace("TIMING,b1,2000,split,1,1,0.2,0,2000,43\n", ""))

    def test_missing_check(self):
        self.reject(lambda log: log.replace("TIMING_CHECK,b1,2000,split,1,sig,.\n", ""))

    def test_duplicate_trial(self):
        self.reject(lambda log: log + "TIMING,b1,2000,split,1,1,0.2,0,2000,43\n")

    def test_duplicate_check(self):
        self.reject(lambda log: log + "TIMING_CHECK,b1,2000,split,1,sig,.\n")

    def test_missing_completion(self):
        self.reject(lambda log: log.replace("CTOOLS_LAUNCH=abcd RC=0", "CTOOLS_LAUNCH=abcd RC=1"))

    def test_nonfinite_or_nonpositive(self):
        for value in ["nan", "inf", "0", "-1"]:
            with self.subTest(value=value):
                self.reject(lambda log: log.replace(",1,0.2,", f",1,{value},"))

    def test_different_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            out, _ = self.fixture(directory)
            self.fixture(directory, "c1", signature="different")
            with self.assertRaisesRegex(ValueError, "output mismatch"):
                summarize(out)
            self.assertFalse((out / "summary.csv").exists())


def options_main(argv=None):
    import pytest  # only the test run has pytest; CI build jobs do not
    rows = coverage.records()
    gaps = [f"{r['command']}.{r['option']}" for r in rows if r["status"] == "gap"]
    assert rows and not gaps, "Options without coverage: " + ", ".join(gaps)
    # Transaction wrappers must not hide their implementation's public syntax.
    assert {"cencode", "cdecode", "cmerge", "cwinsor", "crangestat", "creghdfe"} <= {
        r["command"] for r in rows
    }
    assert any(r["command"] == "cencode" and r["option"] == "replace" for r in rows)
    assert (coverage.ROOT / "docs/OPTION_COVERAGE.md").read_text() == coverage.report(rows), (
        "Option inventory is stale; run python -m tests.repo.checks options --write")
    cases = [(0, CASES[0]), (1, CASES[1])]
    complete = "\n".join(
        f"OPTION_CASE={i} VARIANT={v} FAILED=0 RC=0" for i, _ in cases for v in (1, 2, 3)
    )
    assert len(validate_cases(complete, cases)) == 6
    with pytest.raises(ValueError):
        validate_cases(complete.split("\n", 1)[1], cases)
    with pytest.raises(ValueError):
        validate_cases(complete + "\n" + complete, cases)
    with pytest.raises(ValueError):
        validate_cases(complete + "\nOPTION_CASE=99 VARIANT=1 FAILED=0 RC=0", cases)
    with pytest.raises(ValueError):
        validate_cases(complete.replace("FAILED=0", "FAILED=2", 1), cases)
    failed = validate_cases(complete.replace("FAILED=0 RC=0", "FAILED=1 RC=198", 1), cases)
    assert failed[(0, 1)] == dict(failed=1, rc=198)
    driver = source(cases, Path("/tmp/option coverage.log"))
    assert driver.rstrip().endswith("exit, clear") and "OPTION_COVERAGE_COMPLETE" in driver
    assert coverage.exercised(
        dict(options=["generate"], candidate="cencode s, gen(out)"), "generate", "GENerate"
    )
    assert not coverage.exercised(
        dict(options=["generate"], candidate="cencode s, agent(out)"), "generate", "GENerate"
    )
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "build").mkdir()
        for ado in (coverage.ROOT / "build").glob("*.ado"):
            shutil.copy2(ado, root / "build" / ado.name)
        shutil.copytree(
            coverage.ROOT / "tests",
            root / "tests",
            ignore=shutil.ignore_patterns("*.log", "__pycache__"),
        )
        path = root / "build/csort.ado"
        path.write_text(path.read_text() + "\nprogram define csort\nsyntax, NEWcoverageoption\nend\n")
        with patch.object(coverage, "ROOT", root):
            gaps = [r for r in coverage.records() if r["status"] == "gap"]
            assert [(r["command"], r["option"]) for r in gaps] == [("csort", "newcoverageoption")]
            evidence = root / "tests/option_evidence.json"
            data = json.loads(evidence.read_text())
            data["ctools"]["version"]["evidence"][0]["anchor"] = "ABSENT_TEST_ASSERTION_1234"
            evidence.write_text(json.dumps(data))
            with pytest.raises(ValueError):
                coverage.records()
    print(
        "PASS option inventory mutations, stale evidence, incomplete/duplicate results, and failed-case retention"
    )


def check_io_cleanup(root):
    import pytest  # only the test run has pytest; CI build jobs do not
    for fail in (False, True):
        try:
            with launcher.io_workspace() as workspace:
                assert (workspace / "tests/stata/lib/io_test_helpers.do").is_file()
                assert (workspace / "build").is_dir()
                (workspace / "temp/io_allformats/native/output.csv").write_text("fixture")
                if fail:
                    raise ValueError("injected test failure")
        except ValueError:
            assert fail
        assert not workspace.exists()

    build = root / "build"
    build.mkdir()
    plugin = (
        ("ctools_mac_arm.plugin" if platform.machine() == "arm64" else "ctools_mac_x86.plugin")
        if platform.system() == "Darwin"
        else "ctools_linux.plugin"
    )
    (build / plugin).write_bytes(b"fake frozen build")
    for mode in ("success", "launch_failure", "mismatch", "keep"):
        out = root / mode
        out.mkdir()
        (out / "unrelated.csv").write_text("preserve me")
        (out / "comparisons.txt").write_text("stale pass")
        workspaces = []

        def fake_launch(driver, log):
            command = next(
                line
                for line in driver.read_text().splitlines()
                if line.startswith("capture noisily do ")
            )
            data = Path(shlex.split(command)[-1])
            workspaces.append(data)
            label = driver.stem
            log.write_text(f"IO_BENCHMARK_RC=0\nPERF,{label},small,export_csv,1,1,0.1\n")
            (data / f"{label}_small_1.csv").write_text(
                "different" if mode == "mismatch" and label == "c1" else "same bytes"
            )
            if mode == "launch_failure":
                raise ValueError("injected Stata failure")

        argv = [
            "prepare_io_performance.py",
            "--baseline",
            str(build),
            "--candidate",
            str(build),
            "--output",
            str(out),
            "--cases",
            "small",
            "--reps",
            "1",
            "--run",
        ]
        if mode == "keep":
            argv.append("--keep-data")
        with patch("sys.argv", argv), patch.object(benchmark.subprocess, "run"), patch.object(
            benchmark, "launch_driver", fake_launch
        ):
            if mode in ("launch_failure", "mismatch"):
                with pytest.raises(ValueError):
                    benchmark.io_main()
                assert not (out / "comparisons.txt").exists()
            else:
                benchmark.io_main()
                assert (out / "comparisons.txt").read_text().startswith("PASS 3 ")
                assert (out / "timings.csv").is_file() and (out / "summary.csv").is_file()
        assert (out / "unrelated.csv").read_text() == "preserve me"
        assert (out / "b1.log").is_file()
        assert workspaces
        if mode == "keep":
            assert (out / "c1_small_1.csv").is_file()
            benchmark.io_summarize(out)
        else:
            assert all(not path.exists() for path in workspaces)


def check_dataset_cleanup(root):
    import pytest  # only the test run has pytest; CI build jobs do not
    build = root / "build"
    for command in ("cinterpolate", "csplit", "crangejoin"):
        (build / (command + ".ado")).write_text("fake frozen ado")
    for name in ("command", "encode", "group"):
        runner = benchmark
        run = (
            benchmark.commands_main
            if name == "command"
            else partial(benchmark.abba_main, kind=name)
        )
        summary_name = "command_summarize" if name == "command" else "abba_summarize"
        for mode in ("success", "launch_failure", "summary_failure", "keep", "prepare"):
            if mode == "prepare" and name != "command":
                continue
            out = root / f"{name}_{mode}"
            out.mkdir()
            (out / "unrelated.dta").write_bytes(b"preserve me")
            workspaces = []

            def fake_launch(driver, log):
                command = next(
                    line
                    for line in driver.read_text().splitlines()
                    if line.startswith("capture noisily do ")
                )
                data = Path(shlex.split(command)[-1])
                workspaces.append(data)
                (data / "expected_fixture.dta").write_bytes(b"generated comparison data")
                label = driver.stem
                if name == "command":
                    lines = [f"PERFORMANCE_COMPLETE label={label}", "PERFORMANCE_DRIVER_RC=0"]
                    lines += [
                        f"PERF,{label},ip_sorted,{threads},{rep},0.1,1000"
                        for threads in (1, 4, 12)
                        for rep in range(1, 7)
                    ]
                else:
                    lines = [
                        f"{name.upper()}_BENCHMARK_RC=0",
                        f"PERF,{label},fixture,ctools,1000,1,1,0.1",
                        f"PERF,{label},fixture,reference,1000,0,1,0.2",
                    ]
                log.write_text("\n" + "\n".join(lines) + "\n")
                if mode == "launch_failure":
                    raise ValueError("injected Stata failure")

            argv = [
                runner.__file__,
                "--baseline",
                str(build),
                "--candidate",
                str(build),
                "--output",
                str(out),
            ]
            if name == "command":
                argv += ["--cases", "ip_sorted"]
                if mode != "prepare":
                    argv.append("--run")
            if mode == "keep":
                argv.append("--keep-data")
            with patch("sys.argv", argv), patch.object(runner.subprocess, "run"), patch.object(
                runner, "launch_driver", fake_launch
            ), patch.dict(os.environ, {"CTOOLS_STATA_EXECUTABLE": "mock-stata"}):
                if mode == "summary_failure":
                    with patch.object(runner, summary_name, side_effect=ValueError("bad summary")):
                        with pytest.raises(ValueError):
                            run()
                elif mode == "launch_failure":
                    with pytest.raises(ValueError):
                        run()
                else:
                    run()
            assert (out / "unrelated.dta").read_bytes() == b"preserve me"
            if mode == "prepare":
                assert not workspaces and (out / "b1.do").is_file()
                assert not list(out.glob("data-*"))
                continue
            assert workspaces and (out / "b1.log").is_file()
            if mode == "keep":
                assert (out / "expected_fixture.dta").is_file()
            else:
                assert all(not path.exists() for path in workspaces)
            if mode in ("success", "keep"):
                assert (out / "timings.csv").is_file()
                if name != "command":
                    assert (out / "summary.csv").is_file()


def test_performance():
    suite = unittest.TestSuite(
        unittest.defaultTestLoader.loadTestsFromTestCase(case)
        for case in (performance_CommandTimingEvidence, performance_ProfileEvidence)
    )
    result = unittest.TextTestRunner().run(suite)
    if not result.wasSuccessful():
        raise AssertionError("Benchmark evidence checks failed")


def test_runner():
    import pytest  # only the test run has pytest; CI build jobs do not
    optimized = subprocess.run(
        [sys.executable, "-O", "-c", "import tests"],
        cwd=launcher.ROOT, capture_output=True, text=True,
    )
    assert optimized.returncode != 0 and "requires Python assertions" in optimized.stderr
    # MSYS2 Python may default to cp1252, which cannot decode UTF-8 source comments.
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        folder = root / "tests/c/host"
        folder.mkdir(parents=True)
        (folder / "._encoding_program.c").write_bytes(b"\x00\x05\x16\x07\xff")
        # one file found by its name, one holding a selected program
        (folder / "encoding_program.c").write_text(
            f'// UTF-8 closing quote: \u201d\n/* {native_harness.OWN_INCLUDES} */\n',
            encoding="utf-8",
        )
        (folder / "selectors.c").write_text(
            '// UTF-8 closing quote: ”\n#if defined(CTOOLS_CASE_encoding)\n#endif\n',
            encoding="utf-8",
        )
        original_open = Path.open

        def legacy_open(path, mode="r", *args, **kwargs):
            if "b" not in mode and kwargs.get("encoding") is None:
                kwargs["encoding"] = "cp1252"
            return original_open(path, mode, *args, **kwargs)

        with patch.object(native_harness, "ROOT", root), patch.object(Path, "open", legacy_open):
            source = native_harness.unit(root, "encoding")
            assert "CTOOLS_CASE_encoding" in source.read_text(encoding="utf-8")
            source = native_harness.unit(root, "encoding_program")
            assert "host/encoding_program.c" in source.read_text(encoding="utf-8")
    available = launcher.cases()
    # The Linux ASan selection must reach the shared native compiler recipe.
    with tempfile.TemporaryDirectory() as tmp:
        for sanitizers in ("undefined", "address,undefined"):
            with patch.dict(os.environ, {"CTOOLS_SANITIZERS": sanitizers}), patch.object(
                native_harness, "compile_native"
            ) as compile_call, patch.object(native_harness.subprocess, "run"), patch.object(
                native_harness.platform, "system", return_value="Linux"
            ), contextlib.redirect_stdout(io.StringIO()):
                native_harness.run_test(Path(tmp), "sanitizer_recipe", "int main(void) { return 0; }")
            assert "-fsanitize=" + sanitizers in compile_call.call_args.args[0]
            assert "-fsanitize-undefined-trap-on-error" not in compile_call.call_args.args[0]
    # Exercise the actual MinGW recipe even on hosts without a Windows compiler.
    from tests.c.commands.test_commands import test_destring_paths_native
    for parallel in (False, True):
        with patch.dict(os.environ, {"CTOOLS_SANITIZERS": "undefined"}), patch.object(
            native_harness.platform, "system", return_value="Windows"
        ), patch.object(native_harness, "compile_native") as compile_call, patch.object(
            native_harness, "run"
        ), contextlib.redirect_stdout(io.StringIO()):
            test_destring_paths_native(parallel)
        args = compile_call.call_args.args[0]
        assert "-DSYSTEM=STWIN32" in args and "-DSYSTEM=STUNIX" not in args
        assert "-fsanitize=undefined" in args and "-fsanitize-undefined-trap-on-error" in args
        assert ("-fopenmp" in args) == parallel
        sources = {Path(arg).name for arg in args if arg.endswith(".c")}
        assert {"ctools_parse.c", "ctools_arena.c", "ctools_sort_merge.c"} <= sources
    assert "shared/strl_across_commands" in available
    for marker in (
        "",
        "\nCTOOLS_LAUNCH=stale RC=0\n",
        "\nCTOOLS_LAUNCH=now RC=198\n",
        "\nCTOOLS_LAUNCH=now RC=0\nCTOOLS_LAUNCH=now RC=0\n",
    ):
        with pytest.raises(ValueError):
            launcher.validate_completion(marker, "now")
    launcher.validate_completion("\nCTOOLS_LAUNCH=now RC=0\n", "now")
    expected = {"csort": True, "cmerge": True}
    log = "\n".join(
        f"TEST_RESULT {n} PASSED=100 FAILED=0 SKIPPED=0 RC=0 COMPLETE=checks" for n in expected
    )
    assert len(launcher.validate_results(log, expected)) == 2
    for bad in (
        log.replace("COMPLETE=checks", "COMPLETE=", 1),
        log.replace("COMPLETE=checks", "COMPLETE=asserts", 1),
        log.replace("RC=0", "RC=679"),
        log.replace("FAILED=0", "FAILED=1"),
        log.replace("SKIPPED=0", "SKIPPED=1"),
        log.replace("PASSED=100", "PASSED=0"),
        log.replace("TEST_RESULT", "MISSING_RESULT"),
        log.split("\n", 1)[0],
        log + "\n" + log,
    ):
        with pytest.raises(ValueError):
            launcher.validate_results(bad, expected)
    # Assertion-only cases need no test_pass counter, but any recorded failure
    # or skip is still a failure. Previously counted=False ignored both.
    assertion_only = "TEST_RESULT raw PASSED=0 FAILED=0 SKIPPED=0 RC=0 COMPLETE=asserts"
    launcher.validate_results(assertion_only, {"raw": False})
    for bad in (
        assertion_only.replace("FAILED=0", "FAILED=1"),
        assertion_only.replace("SKIPPED=0", "SKIPPED=1"),
    ):
        with pytest.raises(ValueError):
            launcher.validate_results(bad, {"raw": False})
    with tempfile.TemporaryDirectory(prefix="ctools runner spaces ") as tmp:
        root = Path(tmp)
        folder = root / "tests/stata/commands/csort"
        folder.mkdir(parents=True)
        (root / "tests/stata/lib").mkdir()
        (root / "build").mkdir()
        (root / "build/csort.sthlp").touch()
        with patch.object(launcher, "ROOT", root):
            with pytest.raises(ValueError):  # A public command without any tests.
                launcher.cases()
            path = folder / "parity.do"
            path.write_text("clear\n")
            with pytest.raises(ValueError):  # A test that can never finish.
                launcher.cases()
            path.write_text('global CTOOLS_TEST_COMPLETE "nonsense"\n')
            with pytest.raises(ValueError):  # An unknown kind of completion.
                launcher.cases()
            path.write_text('global CTOOLS_TEST_COMPLETE "asserts"\n')
            with pytest.raises(ValueError):  # Bare asserts report no checks.
                launcher.cases()
            path.write_text('global CTOOLS_TEST_COMPLETE "checks"\nglobal CTOOLS_TEST_COMPLETE "asserts"\n')
            with pytest.raises(ValueError):  # Two kinds in one test.
                launcher.cases()
            path.write_text('global CTOOLS_TEST_COMPLETE "checks"\n')
            (root / "tests/stata/lib/helper.do").write_text("clear\n")
            assert set(launcher.cases()) == {"commands/csort/parity"}
        driver = root / "driver with spaces.do"
        logpath = root / "out.log"
        driver.write_text(
            f'log using "{logpath}", text replace\nlocal rc = 0\nlog close\nexit, clear\n'
        )
        # A configured executable runs the driver directly, in batch mode;
        # otherwise the local shell alias, which Windows does not have.
        resolved = str(Path("driver.do").resolve())
        for name, batch in (("nt", ["/e", "do"]), ("posix", ["-q", "-b", "do"])):
            configured = {"CTOOLS_STATA_EXECUTABLE": "/test path/Stata"}
            with patch.object(launcher, "os", SimpleNamespace(name=name, environ=configured)):
                assert launcher.stata_command("driver.do") == ["/test path/Stata", *batch, resolved]
            with patch.object(launcher, "os", SimpleNamespace(name=name, environ={})):
                if name == "nt":
                    with pytest.raises(ValueError):
                        launcher.stata_command("driver.do")
                else:
                    alias = ["/bin/zsh", "-lic", "stata -q -b do " + shlex.quote(resolved)]
                    assert launcher.stata_command("driver.do") == alias
        launched = []
        executable = "C:/Program Files/Stata/StataMP-64.exe" if os.name == "nt" else "/opt/stata/stata-mp"

        def fake_run(argv, **kwargs):
            path = Path(argv[-1] if argv[0] == executable else shlex.split(argv[2])[4])
            assert argv == launcher.stata_command(path), argv
            launched.append(path)
            text = path.read_text()
            assert text.rstrip().endswith("exit, clear")
            assert Path(kwargs["cwd"]).resolve() == path.parent.resolve()
            assert text.startswith("cd " + launcher.quote(root.resolve()) + "\n")
            nonce = re.search("CTOOLS_LAUNCH=([a-f0-9]+)", text)[1]
            logpath.write_text(f"\nCTOOLS_LAUNCH={nonce} RC=0\n")

        unset = {k: v for k, v in os.environ.items() if k != "CTOOLS_STATA_EXECUTABLE"}
        with patch.object(launcher.subprocess, "run", fake_run):
            with patch.dict(os.environ, {"CTOOLS_STATA_EXECUTABLE": executable}):
                launcher.launch_driver(driver, logpath, cwd=root)
            with patch.dict(os.environ, unset, clear=True):
                if os.name == "nt":
                    with pytest.raises(ValueError):
                        launcher.launch_driver(driver, logpath, cwd=root)
                else:
                    launcher.launch_driver(driver, logpath, cwd=root)
        assert launched and not any(path.exists() for path in launched)
        driver.write_text("local rc = 0\n")
        with pytest.raises(ValueError):
            launcher.launch_driver(driver, logpath)
        # The cleanup checks create their own build fixture.
        (root / "build/csort.sthlp").unlink()
        (root / "build").rmdir()
        check_io_cleanup(root)
        check_dataset_cleanup(root)
    print(
        "PASS discovery, stale/missing/duplicate/error/empty/skipped results, path quoting, driver cleanup"
    )
    print(
        "PASS I/O and benchmark cleanup on success/failure, retained logs, keep-data, and preparation"
    )
