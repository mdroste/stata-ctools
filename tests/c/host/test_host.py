"""The test harness itself, the plugin runtime, SPI and threads (C, no Stata)."""

import os
import platform
import re
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path

from tests import ROOT
from tests.harness.native import CC, SPI, compile_native, harness, run_test, unit


def test_harness_guards_native():
    """C assertions and recoverable UBSan findings must make tests fail."""
    with tempfile.TemporaryDirectory(prefix="ctools-harness-guards-") as tmp:
        folder = Path(tmp)
        source = folder / "guard.c"
        source.write_text(
            '#include <assert.h>\n#include <limits.h>\n#include <stdio.h>\n'
            'int main(int argc, char **argv) {\n'
            '  if (argc > 1 && argv[1][0] == \'a\') assert(0);\n'
            '  if (argc > 1 && argv[1][0] == \'u\') {\n'
            '    volatile int top = INT_MAX, one = 1;\n'
            '    volatile int overflow = top + one; (void)overflow;\n'
            '  }\n  puts("REACHED_END"); return 0;\n}\n',
            encoding="utf-8",
        )
        binary = folder / ("guard.exe" if os.name == "nt" else "guard")
        compile_native(
            [CC, "-std=c11", "-O1", "-DNDEBUG", "-fsanitize=undefined",
             str(source), "-o", str(binary)],
            check=True,
        )
        env = dict(os.environ, UBSAN_OPTIONS="halt_on_error=0")
        good = subprocess.run([str(binary)], capture_output=True, text=True, env=env, timeout=30)
        assert good.returncode == 0 and "REACHED_END" in good.stdout, good
        for mutation in ("assert", "undefined"):
            bad = subprocess.run(
                [str(binary), mutation], capture_output=True, text=True, env=env, timeout=30
            )
            assert bad.returncode != 0 and "REACHED_END" not in bad.stdout, (mutation, bad)
    print("PASS native assertion and sanitizer negative controls")


def test_contracts_native():
    SOURCE = harness("contracts.c")
    with tempfile.TemporaryDirectory(prefix="ctools-contracts-") as tmp:
        c = Path(tmp) / "test.c"
        exe = Path(tmp) / "test"
        c.write_text(SOURCE)
        flags = [
            "-std=c11",
            "-O1",
            "-g",
            "-I" + str(ROOT / "src"),
            "-pthread",
            "-ffunction-sections",
            "-fdata-sections",
        ]
        if platform.system() == "Windows":
            flags += ["-DSYSTEM=STWIN32", "-flto"]
        else:
            flags += ["-fsanitize=" + os.environ.get("CTOOLS_SANITIZERS", "undefined")]
            flags += (["-DSYSTEM=APPLEMAC", "-D_DARWIN_C_SOURCE"]
                      if platform.system() == "Darwin" else ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE"])
        flags += ["-Wl,-dead_strip"] if platform.system() == "Darwin" else ["-Wl,--gc-sections"]
        compile_native(
            [
                os.environ.get("CC", "clang"),
                *flags,
                str(c),
                *[
                    str(ROOT / "src" / p)
                    for p in [
                        "ctools_parse.c",
                        "ctools_ols.c",
                        "ctools_runtime.c",
                        "ctools_threads.c",
                        "ctools_arena.c",
                    ]
                ],
                "-lm",
                "-o",
                str(exe),
            ],
            check=True,
        )
        subprocess.run([str(exe)], check=True)


def test_memory_safety_native():
    FIXTURES = ROOT / "tests/c/support"
    SYSTEM = "APPLEMAC" if platform.system() == "Darwin" else "OPUNIX"
    CC = os.environ.get("CC", "/usr/bin/clang" if SYSTEM == "APPLEMAC" else "cc")
    SAN = os.environ.get("CTOOLS_SANITIZERS", "address,undefined,float-cast-overflow")
    ENV = dict(
        os.environ,
        UBSAN_OPTIONS="halt_on_error=1",
        ASAN_OPTIONS="detect_leaks=0",
        OMP_NUM_THREADS="4",
        OMP_THREAD_LIMIT="4",
    )
    with tempfile.TemporaryDirectory(prefix="ctools-memory-safety-") as tmp:

        def build(name, source=None, flags=()):
            exe = Path(tmp) / name
            omp = os.environ.get("CTOOLS_TEST_OPENMP_PREFIX")
            parallel = (
                ["-Xpreprocessor", "-fopenmp", "-I" + omp + "/include", omp + "/lib/libomp.a"]
                if omp
                else ["-fopenmp"] if SYSTEM != "APPLEMAC" else []
            )
            command = [
                CC,
                "-std=gnu11",
                "-O1",
                "-g",
                f"-DSYSTEM={SYSTEM}",
                "-I",
                str(ROOT / "src"),
                "-I",
                str(FIXTURES),
                f"-fsanitize={SAN}",
                "-ffunction-sections",
                "-fdata-sections",
                *flags,
                *parallel,
                str(unit(Path(tmp), "memory_" + (source or name))),
                "-o",
                str(exe),
                "-Wl,-dead_strip" if SYSTEM == "APPLEMAC" else "-Wl,--gc-sections",
                "-lm",
                "-pthread",
            ]
            compile_native(command, check=True, cwd=ROOT, capture_output=True, text=True)
            return exe

        def run(exe, *args):
            result = subprocess.run(
                [str(exe), *map(str, args)],
                cwd=ROOT,
                env=ENV,
                check=True,
                capture_output=True,
                text=True,
                timeout=30,
            )
            m = re.search("rc=(\\d+) (?:allocations|calls)=(\\d+) alive=(\\d+)", result.stdout)
            if m:
                rc, calls, alive = map(int, m.groups())
                assert alive == 0, result.stdout
                return (rc, calls)
            return None

        cases = 0
        for name in ("regress", "ppml", "sampling", "bootstrap", "rangestat"):
            exe = build(
                name,
                "sampling" if name == "bootstrap" else name,
                ["-DBOOTSTRAP"] if name == "bootstrap" else [],
            )
            variants = (
                [(0, 0, 0), (1, 1, 0), (1, 2, 0), (1, 1, 2), (0, 0, 1), (1, 1, 3)]
                if name == "regress"
                else [(0, 0, 0), (1, 1, 0)] if name == "ppml" else [()]
            )
            for variant in variants:
                rc, count = run(exe, 0, *variant)
                assert rc == 0, (name, variant, rc)
                for failure in range(1, count + 1):
                    rc, _ = run(exe, failure, *variant)
                    assert rc in (0, 920, 430), (name, variant, failure, rc)
                    cases += 1
                if name != "ppml":
                    for store in (1, 6, 12):
                        rc, _ = run(exe, 0, *variant, store)
                        assert rc == 459, (name, variant, store, rc)
                        cases += 1
            if name in ("regress", "ppml"):
                for scalar in (1, 8, 20) if name == "regress" else (1, 2):
                    assert run(exe, 0, 1, 1, 0, 0, scalar)[0] == 459
                    cases += 1
                for matrix in (1, 2, 4) if name == "regress" else (1, 2):
                    assert run(exe, 0, 1, 1, 0, 0, 0, matrix)[0] == 459
                    cases += 1
            print(f"{name}: allocation and output failures passed", flush=True)
        for name in ("remap", "timsort", "threads"):
            run(build(name))
            print(f"{name}: passed", flush=True)
        exe = build("styles")
        for failure in range(5):
            run(exe, failure)
        print(f"styles: all parser/growth failures passed; {cases} command injections", flush=True)


def test_refactor_boundaries_native():
    subprocess.run(["python3", str(ROOT / "scripts/sync_architecture.py"), "--check"], check=True)
    headers = [
        "ctools_data.h",
        "ctools_data_io.h",
        "ctools_sort.h",
        "ctools_convert.h",
        "ctools_alloc.h",
        "ctools_platform.h",
        "ctools_rng.h",
        "ctools_group.h",
        "ctools_linalg.h",
        "ctools_text.h",
        "formats/ctools_output.h",
        "formats/excel_address.h",
        "hdfe/hdfe_types.h",
        "hdfe/hdfe_solver.h",
        "hdfe/hdfe_coef.h",
        "hdfe/hdfe_remap.h",
    ]
    with tempfile.TemporaryDirectory(prefix="ctools-boundaries-") as tmp:
        directory = Path(tmp)
        for header in headers:
            source = directory / "header.c"
            source.write_text(f'#include "{Path(header).as_posix()}"\nint main(void) {{ return 0; }}\n')
            system = "APPLEMAC" if platform.system() == "Darwin" else "STUNIX"
            subprocess.run(
                [
                    CC,
                    "-std=c11",
                    "-fsyntax-only",
                    "-DSYSTEM=" + system,
                    "-I",
                    str(ROOT / "src"),
                    str(source),
                ],
                check=True,
            )
        print("PASS standalone public headers", flush=True)
        for name in ("creghdfe/creghdfe_regress.c", "cppmlhdfe/cppmlhdfe_irls.c"):
            macros = subprocess.check_output(
                [
                    CC,
                    "-std=c11",
                    "-E",
                    "-dM",
                    "-DSD_FASTMODE",
                    "-DSYSTEM=" + system,
                    "-I",
                    str(ROOT / "src"),
                    str(ROOT / "src" / name),
                ],
                text=True,
            )
            for macro, callback in (("SF_vdata", "safevdata"), ("SF_vstore", "safestore")):
                definition = next(
                    (
                        line
                        for line in macros.splitlines()
                        if line.startswith("#define " + macro + "(")
                    )
                )
                assert callback in definition, (name, definition)
        print("PASS estimator checked-SPI include order", flush=True)
        run_test(
            directory,
            "refactor_boundaries",
            harness("refactor_boundaries.c"),
            ["ctools_group.c", "ctools_platform.c", "ctools_runtime.c", "formats/excel_address.c"],
        )


def test_spi_matrix_native():
    SOURCE = harness("spi_matrix_writes.c")
    PUBLICATION = harness("spi_matrix_publication.c")
    system = "APPLEMAC" if platform.system() == "Darwin" else "OPUNIX"
    cc = os.environ.get("CC", "/usr/bin/clang" if system == "APPLEMAC" else "cc")
    with tempfile.TemporaryDirectory(prefix="ctools-spi-matrix-") as tmp:
        source = Path(tmp) / "matrix.c"
        source.write_text(SOURCE)
        for mode in ("SD_FASTMODE", "SD_SAFEMODE"):
            binary = Path(tmp) / mode
            compile_native(
                [
                    cc,
                    "-std=c11",
                    "-g",
                    "-O1",
                    "-fsanitize=address,undefined",
                    "-fno-omit-frame-pointer",
                    *(["-DSD_FASTMODE"] if mode == "SD_FASTMODE" else []),
                    f"-DSYSTEM={system}",
                    "-I",
                    str(ROOT / "src"),
                    str(source),
                    str(ROOT / "src/ctools_spi.c"),
                    "-o",
                    str(binary),
                ],
                check=True,
            )
            subprocess.run([str(binary)], check=True, timeout=30)
            print(f"PASS {mode}: invalid matrix writes, injected error, and recovery")
        source.write_text(PUBLICATION)
        binary = Path(tmp) / "publication"
        link = (
            ["-Wl,-dead_strip", "-Wl,-undefined,dynamic_lookup"]
            if system == "APPLEMAC"
            else ["-Wl,--gc-sections", "-lm"]
        )
        compile_native(
            [
                cc,
                "-std=gnu11",
                "-g",
                "-O1",
                "-fsanitize=address,undefined",
                "-ffunction-sections",
                "-fdata-sections",
                "-DSD_FASTMODE",
                f"-DSYSTEM={system}",
                "-I",
                str(ROOT / "src"),
                str(source),
                str(ROOT / "src/ctools_spi.c"),
                *link,
                "-o",
                str(binary),
            ],
            check=True,
        )
        subprocess.run([str(binary)], check=True, timeout=30)
        print(
            "PASS IV/quantile publication: allocation failure, 16 write failures, shapes, recovery"
        )


def test_thread_policy_native():
    SYSTEM = platform.system()
    CAP = 16
    SCRUB = ("CTOOLS_NUM_THREADS", "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "XDG_CONFIG_HOME")

    def build(tmp):
        source = tmp / "thread_policy.c"
        source.write_text(harness("thread_policy.c"))
        binary = tmp / ("thread_policy.exe" if SYSTEM == "Windows" else "thread_policy")
        default = "/usr/bin/clang" if SYSTEM == "Darwin" else "cc"
        command = [
            *[part.strip('"') for part in shlex.split(os.environ.get("CC", default), posix=SYSTEM != "Windows")],
            "-std=gnu11",
            "-O1",
            "-g",
            "-I",
            str(ROOT / "src"),
        ]
        sanitizers = os.environ.get("CTOOLS_SANITIZERS", "undefined")
        if sanitizers:
            command += ["-fno-omit-frame-pointer", "-fsanitize=" + sanitizers]
        command += {"Darwin": ["-DSYSTEM=APPLEMAC"], "Windows": ["-DSYSTEM=STWIN32"]}.get(
            SYSTEM, ["-DSYSTEM=STUNIX"]
        )
        command += [str(source), "-o", str(binary)]
        if SYSTEM != "Windows":
            command += ["-pthread", "-lm"]
        compile_native(command, check=True, capture_output=True, text=True)
        return binary

    def environment(home, **values):
        env = {k: v for k, v in os.environ.items() if k not in SCRUB}
        env.update(
            HOME=str(home),
            APPDATA=str(home / "AppData"),
            ASAN_OPTIONS="detect_leaks=0:abort_on_error=1",
            UBSAN_OPTIONS="halt_on_error=1",
        )
        env.update(values)
        return env

    def settings_path(home, env):
        if SYSTEM == "Windows":
            return str(home / "AppData" / "ctools" / "ctools.conf")
        if SYSTEM == "Darwin":
            return f"{home}/Library/Application Support/ctools/ctools.conf"
        base = env.get("XDG_CONFIG_HOME") or f"{home}/.config"
        return f"{base}/ctools/ctools.conf"

    def report(binary, env, prefix=()):
        out = subprocess.run(
            [*prefix, str(binary), "report"],
            env=env,
            check=True,
            capture_output=True,
            text=True,
            timeout=30,
        ).stdout
        fields = dict(re.findall("(\\w+)=(.*?)(?=\\s+\\w+=|\\s*$)", out))
        return {k: v if k == "source" else int(v) for k, v in fields.items()}

    def check(name, got, **expected):
        wrong = {k: (got[k], v) for k, v in expected.items() if got[k] != v}
        assert not wrong, f"{name}: {wrong} in {got}"
        assert got["max"] == got["threads"] and got["clamp"] == got["limit"], (name, got)
        print("PASS", name, flush=True)

    with tempfile.TemporaryDirectory(prefix="ctools-thread-policy-") as directory:
        tmp = Path(directory)
        binary = build(tmp)
        homes = [tmp / "home"]
        if SYSTEM == "Linux":
            homes.append(tmp / "xdg-home")
        for home in homes:
            home.mkdir()
            (home / "AppData").mkdir()
            env = environment(home)
            if home.name == "xdg-home":
                env["XDG_CONFIG_HOME"] = str(home / "xdg")
            work = home / "work"
            work.mkdir()
            subprocess.run(
                [str(binary), "unit", str(work), settings_path(home, env)],
                env=env,
                check=True,
                capture_output=True,
                text=True,
                timeout=60,
            )
            print("PASS unit", home.name, flush=True)
        home = tmp / "cases"
        home.mkdir()
        (home / "AppData").mkdir()
        base = report(binary, environment(home))
        usable = base["available"]
        limit = base["limit"]
        assert 1 <= usable <= base["detected"] and limit == min(usable, 256), base
        check("automatic", base, threads=min(usable, CAP), source="automatic", saved=0)
        check(
            "omp list",
            report(binary, environment(home, OMP_NUM_THREADS="3,2")),
            threads=min(3, limit),
            source="OMP_NUM_THREADS",
            omp=3,
        )
        check(
            "ctools over omp",
            report(binary, environment(home, OMP_NUM_THREADS="3", CTOOLS_NUM_THREADS="2")),
            threads=min(2, limit),
            source="CTOOLS_NUM_THREADS",
        )
        check(
            "explicit above usable",
            report(binary, environment(home, CTOOLS_NUM_THREADS="100000")),
            threads=limit,
            source="CTOOLS_NUM_THREADS",
        )
        check(
            "thread limit",
            report(binary, environment(home, OMP_THREAD_LIMIT="1", CTOOLS_NUM_THREADS="8")),
            threads=1,
            limit=1,
            omp_limit=1,
        )
        check(
            "invalid ignored",
            report(binary, environment(home, CTOOLS_NUM_THREADS="abc", OMP_NUM_THREADS="0")),
            threads=min(usable, CAP),
            source="automatic",
            env=-1,
            omp=-1,
        )
        conf = Path(settings_path(home, environment(home)))
        conf.parent.mkdir(parents=True)
        conf.write_text("threads=5\n")
        check(
            "saved over omp",
            report(binary, environment(home, OMP_NUM_THREADS="3")),
            threads=min(5, limit),
            source="saved setting",
            saved=5,
        )
        check(
            "ctools over saved",
            report(binary, environment(home, CTOOLS_NUM_THREADS="2")),
            threads=min(2, limit),
            source="CTOOLS_NUM_THREADS",
            saved=5,
        )
        conf.write_text("threads=lots\n")
        check(
            "invalid saved ignored",
            report(binary, environment(home)),
            threads=min(usable, CAP),
            source="automatic",
            saved=-1,
        )
        conf.unlink()
        taskset = shutil.which("taskset") if SYSTEM == "Linux" else None
        if taskset:
            check(
                "affinity",
                report(binary, environment(home), [taskset, "-c", "0"]),
                available=1,
                limit=1,
                threads=1,
            )
            check(
                "affinity explicit",
                report(binary, environment(home, CTOOLS_NUM_THREADS="8"), [taskset, "-c", "0"]),
                available=1,
                threads=1,
                source="CTOOLS_NUM_THREADS",
            )


def test_host_error_paths_native():
    """Store and host failures: signed labels, encoding marks, SPI loads and stores,
    CSV, XLSX and matrix stores, and cbinscatter's capacity limit."""
    with tempfile.TemporaryDirectory(prefix="ctools-host-errors-") as tmp:
        directory = Path(tmp)
        run_test(directory, "signed_labels", harness("encode_signed_labels.c"), ["ctools_arena.c"])
        run_test(directory, "encoding_bom", harness("encoding_bom.c"))
        run_test(
            directory,
            "spi_failures",
            SPI + harness("transport_spi_failures.c"),
            ["ctools_types.c", "ctools_arena.c", "ctools_threads.c"],
            openmp=True,
        )
        run_test(
            directory,
            "csv_store_failures",
            SPI + harness("csv_store_failures.c"),
            ["ctools_types.c", "cimport/cimport_parse.c"],
        )
        run_test(directory, "xlsx_store_failures", SPI + harness("xlsx_store_failures.c"))
        run_test(directory, "matrix_store_failures", SPI + harness("cbinscatter_matrix_failures.c"))
        alloc = (ROOT / "tests/c/support/alloc.h").read_text()
        run_test(directory, "discrete_capacity", SPI + alloc + "\n" + harness("cbinscatter_discrete_capacity.c"))
