"""The test harness itself, the plugin runtime, SPI and threads (C, no Stata)."""

import os
import platform
import re
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from tests import ROOT
from tests.harness.native import (SRC, build, build_and_run, compiler, darwin, harness, memory_build,
                                  memory_run, replace_once, run_cleanup, run_test, sanitizer, system)


def test_harness_guards_native(monkeypatch):
    """C assertions and recoverable UBSan findings must make tests fail."""
    monkeypatch.setenv("CTOOLS_SANITIZERS", "undefined")
    with tempfile.TemporaryDirectory(prefix="ctools-harness-guards-") as tmp:
        folder = Path(tmp)
        source = (
            '#include <assert.h>\n#include <limits.h>\n#include <stdio.h>\n'
            'int main(int argc, char **argv) {\n'
            '  if (argc > 1 && argv[1][0] == \'a\') assert(0);\n'
            '  if (argc > 1 && argv[1][0] == \'u\') {\n'
            '    volatile int top = INT_MAX, one = 1;\n'
            '    volatile int overflow = top + one; (void)overflow;\n'
            '  }\n  puts("REACHED_END"); return 0;\n}\n'
        )
        binary = build(folder, "guard.exe" if os.name == "nt" else "guard", source,
                       flags=["-std=c11", "-O1", "-DNDEBUG", *sanitizer()], libs=["-pthread"])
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
    flags = ["-std=c11", "-O1", "-g", "-I" + str(ROOT / "src"), "-pthread", "-ffunction-sections",
             "-fdata-sections",
             *(["-DSYSTEM=STWIN32", "-flto", "-Wl,--gc-sections"] if platform.system() == "Windows"
               else [*sanitizer(), *system(sections=False, lookup=False)])]
    with tempfile.TemporaryDirectory(prefix="ctools-contracts-") as tmp:
        build_and_run(tmp, "test", harness("contracts.c"),
                      ["ctools_parse.c", "ctools_ols.c", "ctools_runtime.c", "ctools_threads.c",
                       "ctools_arena.c"], flags=flags, libs=["-lm"], timeout=600)


def test_refactor_boundaries_native():
    CC = compiler()[0]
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


def spi_recipe():
    """The SPI programs' -DSYSTEM flag (the plugin build's: APPLEMAC, else STUNIX) and compiler."""
    return ("-DSYSTEM=" + ("APPLEMAC" if darwin() else "STUNIX"),
            compiler("/usr/bin/clang" if darwin() else "cc"))


@pytest.mark.parametrize("mode", ["SD_FASTMODE", "SD_SAFEMODE"])
def test_spi_matrix_writes_native(mode):
    system_flag, cc = spi_recipe()
    with tempfile.TemporaryDirectory(prefix="ctools-spi-matrix-") as tmp:
        build_and_run(tmp, mode, harness("spi_matrix_writes.c"), ["ctools_spi.c"], cc=cc, libs=(),
                      flags=["-std=c11", "-g", "-O1", "-fsanitize=address,undefined",
                             "-fno-omit-frame-pointer", *["-DSD_FASTMODE"][: mode == "SD_FASTMODE"],
                             system_flag, "-I", str(ROOT / "src")], timeout=30)
        print(f"PASS {mode}: invalid matrix writes, injected error, and recovery")


def test_spi_matrix_publication_native():
    system_flag, cc = spi_recipe()
    with tempfile.TemporaryDirectory(prefix="ctools-spi-matrix-") as tmp:
        build_and_run(tmp, "publication", harness("spi_matrix_publication.c"), ["ctools_spi.c"], cc=cc,
                      flags=["-std=gnu11", "-g", "-O1", "-fsanitize=address,undefined",
                             "-ffunction-sections", "-fdata-sections", "-DSD_FASTMODE", system_flag,
                             "-I", str(ROOT / "src")],
                      libs=["-Wl,-dead_strip", "-Wl,-undefined,dynamic_lookup"] if darwin()
                      else ["-Wl,--gc-sections", "-lm"], timeout=30)
        print(
            "PASS IV/quantile publication: allocation failure, 16 write failures, shapes, recovery"
        )


def test_thread_policy_native():
    SYSTEM = platform.system()
    CAP = 16
    SCRUB = ("CTOOLS_NUM_THREADS", "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "XDG_CONFIG_HOME")

    def build_policy(tmp):
        default = "/usr/bin/clang" if SYSTEM == "Darwin" else "cc"
        cc = [part.strip('"') for part in shlex.split(os.environ.get("CC", default), posix=SYSTEM != "Windows")]
        san = sanitizer(optional=True)
        flags = ["-std=gnu11", "-O1", "-g", "-I", str(ROOT / "src"),
                 *(["-fno-omit-frame-pointer", *san] if san else []),
                 {"Darwin": "-DSYSTEM=APPLEMAC", "Windows": "-DSYSTEM=STWIN32"}.get(SYSTEM, "-DSYSTEM=STUNIX")]
        return build(tmp, "thread_policy.exe" if SYSTEM == "Windows" else "thread_policy",
                     harness("thread_policy.c"), flags=flags, cc=cc, libs=(),
                     tail=[] if SYSTEM == "Windows" else ["-pthread", "-lm"], capture_output=True, text=True)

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
        binary = build_policy(tmp)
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


def test_memory_threads_native():
    with tempfile.TemporaryDirectory(prefix="ctools-memory-safety-") as tmp:
        memory_run(memory_build(tmp, "threads"))
        print("threads: passed", flush=True)


def test_arena_reset_native():
    """A failed allocation while the arena resets cleans up."""
    with tempfile.TemporaryDirectory(prefix="ctools-failure-cleanup-") as directory:
        run_cleanup(Path(directory), "arena_reset", harness("fault_alloc.c") + harness("arena_reset.c"))


def test_dispatch_native():
    """The dispatcher needs no allocation for a short command string, and keeps the state an
    earlier call holds when it cannot copy a long one."""
    plugin = replace_once((SRC / "ctools_plugin.c").read_text(encoding="utf-8"),
                          '#include "ctools_commands.def"',
                          'CTOOLS_COMMAND("csort", CTOOLS_CMD_CSORT, test_handler, test_cleanup)')
    plugin = ("#define malloc test_malloc\n#undef strdup\n#define strdup test_strdup\n" + plugin
              + "\n#undef malloc\n#undef strdup\n")
    source = replace_once(harness("dispatch.c"), "/* DISPATCHER */", plugin)
    with tempfile.TemporaryDirectory(prefix="ctools-dispatch-") as directory:
        run_test(Path(directory), "dispatch", source,
                 [name for name in ("stplugin.c", "ctools_runtime.c", "ctools_threads.c",
                                    "ctools_parse.c", "ctools_release.c", "ctools_async.c",
                                    "ctools_cancel.c") if (SRC / name).is_file()])


def test_thread_pool_create_failure_native():
    """A failed thread creation leaves the pool clean."""
    with tempfile.TemporaryDirectory(prefix="ctools-failure-cleanup-") as directory:
        run_cleanup(Path(directory), "pool_create_failure", harness("thread_pool_create_failure.c"))


def test_async_job_native():
    """A job left running after its plugin call (ctools_async.h): its calls to Stata before
    the detach answered on Stata's thread, its writes after it kept until the finish and
    written in order, a read after it waiting for the finish, and a dropped job stopped."""
    with tempfile.TemporaryDirectory(prefix="ctools-async-") as directory:
        run_cleanup(Path(directory), "async_job", harness("async_job.c"),
                    extra=[ROOT / "src" / name for name in
                           ("ctools_async.c", "ctools_release.c", "ctools_cancel.c", "ctools_threads.c")])


def test_available_memory_native():
    """Available memory: the Linux /proc and cgroup reader on fixture trees, and the host's answer."""
    with tempfile.TemporaryDirectory(prefix="ctools-available-memory-") as tmp:
        flags = ["-std=c11", "-O1", "-g", "-fno-omit-frame-pointer", *sanitizer(), "-I", str(ROOT / "src"),
                 *system()]
        build_and_run(tmp, "available_memory", harness("available_memory.c"), ["ctools_platform.c"],
                      flags=flags, libs=(), env={"ASAN_OPTIONS": "detect_leaks=0:abort_on_error=1"},
                      timeout=120)
        print("available memory: passed", flush=True)
