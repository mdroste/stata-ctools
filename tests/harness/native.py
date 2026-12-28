"""Compile and run the C test programs in tests/c.

White-box harnesses deliberately include implementation files to interpose SPI
and allocation failures. Keep extracted companion modules in that same test
translation unit so every allocation remains covered by fault injection.
Ordinary plugin builds compile these modules separately.

build_and_run() is the one driver. Each test passes its own flags, built from
system(), openmp_flags(), sanitizer() and libm(). On Linux every program is built
with -DSYSTEM=STUNIX, as the plugin is (scripts/build.mk); libraries follow the
sources.
"""

import os
import platform
import re
import shlex
import subprocess
import tempfile
from pathlib import Path

from tests import ROOT

SRC = ROOT / "src"
COMPANIONS = {
    "cimport/cimport_impl.c": ["cimport/cimport_cache.c"],
    "civreghdfe/civreghdfe_impl.c": [
        "civreghdfe/civreghdfe_result.c",
        "civreghdfe/civreghdfe_input.c",
    ],
    "creghdfe/creghdfe_regress.c": [
        "creghdfe/creghdfe_result.c",
        "creghdfe/creghdfe_input.c",
        "creghdfe/creghdfe_core.c",
        "hdfe/hdfe_fe_recover.c",
        "hdfe/hdfe_indiv.c",
        "hdfe/hdfe_missing.c",
        "ctools_conley.c",
        "cgeonear/cgeo_math.c",
    ],
    "crangestat/crangestat_impl.c": [
        "crangestat/crangestat_kernels.c",
        "crangestat/crangestat_reg.c",
        "crangestat/crangestat_general.c",
    ],
    "hdfe/hdfe_solver.c": [
        "hdfe/hdfe_coef_core.c",
        "hdfe/hdfe_coef.c",
        "hdfe/hdfe_coef_multi.c",
        "hdfe/hdfe_coef_lap.c",
    ],
    "cpsmatch/cpsmatch_impl.c": [
        "cpsmatch/cpsmatch_kernels.c",
        "cpsmatch/cpsmatch_options.c",
        "cpsmatch/cpsmatch_stats.c",
        "cpsmatch/cpsmatch_radius.c",
    ],
    "ctools_data_io.c": ["ctools_transport.c", "ctools_data_plan.c", "ctools_data_store.c"],
    "ctools_types.c": ["ctools_platform.c"],
    "csort/csort_stream.c": ["ctools_platform.c"],
    "csample/csample_impl.c": ["ctools_group.c"],
    "creplace/creplace_impl.c": ["ctools_expr.c", "ctools_stata_math.c", "ctools_fastmath.c"],
    "cbsample/cbsample_impl.c": ["ctools_group.c"],
    "cexport/cexport_parse.c": ["formats/ctools_output.c"],
    "formats/ctools_dta.c": ["formats/ctools_output.c"],
    "cexport/cexport_xlsx.c": ["ctools_text.c", "formats/excel_address.c"],
    "formats/xlsx_xml.c": ["formats/excel_address.c"],
    "cppmlhdfe/cppmlhdfe_irls.c": [
        "cppmlhdfe/cppmlhdfe_result.c",
        "cppmlhdfe/cppmlhdfe_input.c",
        "cppmlhdfe/cppmlhdfe_options.c",
        "cppmlhdfe/cppmlhdfe_solvers.c",
        "cppmlhdfe/cppmlhdfe_simplex.c",
        "cppmlhdfe/cppmlhdfe_relu.c",
        "cppmlhdfe/cppmlhdfe_moments.c",
        "hdfe/hdfe_missing.c",
        "ctools_conley.c",
        "cgeonear/cgeo_math.c",
        "ctools_fvinfo.c",
    ],
    "cqreg/cqreg_regress.c": ["ctools_fvinfo.c"],
    "io/cio.c": [
        "io/cio_context.c",
        "io/cio_readstat.c",
        "io/cio_dbf.c",
        "io/cio_metadata.c",
        "io/cio_excel.c",
        "io/cio_xls.c",
        "io/cio_xlsx.c",
        "io/cio_xport.c",
        "io/cio_xpf.c",
        "io/cio_shp.c",
        "formats/excel_address.c",
    ],
}


# compile_native() does not follow the #includes of a program in tests/c that
# carries this text, so it adds no companion sources for them.
OWN_INCLUDES = "ctools-test: own-includes"


def included_sources(path, includes, seen=None):
    seen = set() if seen is None else seen
    path = path.resolve()
    if path in seen or not path.is_file():
        return seen
    seen.add(path)
    text = path.read_text(encoding="utf-8")
    if OWN_INCLUDES in text:
        return seen  # The program declares its own companion includes.
    for name in re.findall(r'^\s*#include\s+"([^"\n]+\.c)"', text, re.M):
        for folder in [path.parent, *includes]:
            candidate = folder / name
            if candidate.is_file():
                included_sources(candidate, includes, seen)
                break
    return seen


def replace_once(text, old, new):
    """text with its one occurrence of old replaced by new; a patch that no longer
    applies (the source changed) is an error, not a silently unpatched program."""
    count = text.count(old)
    assert count == 1, f"patch target found {count} times, expected once: {old[:80]!r}"
    return text.replace(old, new)


def libraries_last(command):
    """The command with every library (-l<name>, a static archive, -framework <name>) moved
    after the sources, in its order: GNU ld (Linux, MinGW) skips a library that comes
    before the objects that need it."""
    head, libraries, i = [], [], 0
    while i < len(command):
        part = str(command[i])
        if part == "-framework":
            libraries += map(str, command[i:i + 2])
            i += 2
            continue
        is_library = (part.startswith("-l") and len(part) > 2) or part.endswith(".a")
        (libraries if is_library else head).append(part)
        i += 1
    return head + libraries


def compile_native(command, **kwargs):
    provided = kwargs.pop("provided", ())
    command = list(map(str, command))
    # A sanitizer diagnostic must fail the executable, not merely print to a
    # log while subprocess.run(check=True) reports success. Keep C assertions
    # active even when a caller supplies release-build flags.
    command += ["-UNDEBUG", "-fno-sanitize-recover=all"]
    source_root = Path(os.environ.get("CTOOLS_TEST_SOURCE", SRC)).resolve()
    includes = []
    for i, part in enumerate(command):
        if part == "-I":
            includes.append(Path(command[i + 1]))
        elif part.startswith("-I"):
            includes.append(Path(part[2:]))
    includes.append(source_root)
    sources = [
        (i, Path(p)) for i, p in enumerate(command) if p.endswith(".c") and Path(p).is_file()
    ]
    all_present = set().union(*(included_sources(p, includes) for _, p in sources))
    all_present.update((source_root / p).resolve() for p in provided)
    # Cancellation is an SPI-free command service used by all HDFE consumers.
    # Link it separately so allocator-interposition harnesses do not duplicate
    # its command-local state when they include several solver modules.
    cancel = (source_root / "ctools_cancel.c").resolve()
    if cancel not in all_present and cancel.is_file():
        command.append(str(cancel))
    # The release queue of command cleanups (ctools_release.h) is likewise
    # SPI-free command state; outside stata_call() it frees at once.
    release = (source_root / "ctools_release.c").resolve()
    if release not in all_present and release.is_file():
        command.append(str(release))
    with tempfile.TemporaryDirectory(prefix="ctools-native-modules-") as tmp:
        for index, path in sources:
            present = included_sources(path, includes)
            additions = {}
            for primary, companions in COMPANIONS.items():
                if (source_root / primary).resolve() in present:
                    for companion in companions:
                        candidate = (source_root / companion).resolve()
                        if candidate.is_file() and candidate not in all_present:
                            additions.setdefault((source_root / primary).resolve(), []).append(
                                candidate
                            )
                            all_present.add(candidate)
            if additions:
                wrapper = Path(tmp) / f"unit-{index}.c"

                def include(match):
                    for folder in [path.parent, *includes]:
                        candidate = (folder / match[1]).resolve()
                        if candidate.is_file():
                            # Inject companions before the harness undefines its
                            # allocator/SPI macros, not at the end of the file.
                            return "\n".join(
                                f'#include "{Path(p).as_posix()}"'
                                for p in [candidate, *additions.pop(candidate, [])]
                            )
                    return match[0]

                source = re.sub(
                    r'^\s*#include\s+"([^"\n]+)"', include, path.read_text(encoding="utf-8"), flags=re.M
                )
                tail = [p for group in additions.values() for p in group]
                wrapper.write_text(
                    f'#line 1 "{path.resolve().as_posix()}"\n'
                    + source
                    + "\n"
                    + "\n".join(f'#include "{Path(p).as_posix()}"' for p in tail)
                    + "\n",
                    encoding="utf-8",
                )
                command[index] = str(wrapper)
        return subprocess.run(libraries_last(command), **kwargs)


def darwin():
    return platform.system() == "Darwin"


def source_root():
    """CTOOLS_TEST_SOURCE, for the tests that can run against another source tree."""
    return Path(os.environ.get("CTOOLS_TEST_SOURCE", SRC))


def compiler(default="clang", *, split=False, test_cc=False):
    """$CC (after $CTOOLS_TEST_CC with test_cc), else default; split=True splits it like a shell.

    On Windows the split keeps backslashes (a path such as C:\\msys64\\...\\gcc.exe) and
    drops the quotes around a part.
    """
    value = os.environ.get("CC", default)
    if test_cc:
        value = os.environ.get("CTOOLS_TEST_CC", value)
    if not split:
        return [value]
    if os.name == "nt":
        return [part.strip('"') for part in shlex.split(value, posix=False)]
    return shlex.split(value)


def sanitizer(default="undefined", *, optional=False):
    """-fsanitize=$CTOOLS_SANITIZERS (default when unset); none for an empty value if optional."""
    value = os.environ.get("CTOOLS_SANITIZERS", default)
    flags = ["-fsanitize=" + value] if value or not optional else []
    if platform.system() == "Windows" and "undefined" in value.split(","):
        # MinGW GCC lacks libubsan. Keep the checks and trap on violations.
        flags.append("-fsanitize-undefined-trap-on-error")
    return flags


def system(unix="STUNIX", *, gnu=True, gc=True, sections=None, dead_strip=True, lookup=True,
           windows=False):
    """-DSYSTEM with the platform's feature macro and dead-code flags.

    macOS: APPLEMAC, _DARWIN_C_SOURCE (gnu), -dead_strip, -undefined dynamic_lookup.
    Elsewhere: unix (or STWIN32 on Windows if windows=True), _GNU_SOURCE (gnu),
    -ffunction-sections -fdata-sections (sections, default gc), --gc-sections (gc).
    """
    if darwin():
        return ["-DSYSTEM=APPLEMAC", *["-D_DARWIN_C_SOURCE"][: int(gnu)],
                *["-Wl,-dead_strip"][: int(dead_strip)],
                *["-Wl,-undefined,dynamic_lookup"][: int(lookup)]]
    target = "STWIN32" if windows and platform.system() == "Windows" else unix
    return [f"-DSYSTEM={target}", *["-D_GNU_SOURCE"][: int(gnu)],
            *["-ffunction-sections", "-fdata-sections"][: 2 * int(gc if sections is None else sections)],
            *["-Wl,--gc-sections"][: int(gc)]]


def libm(darwin_library=()):
    """-lm, or on macOS (where libm is part of libSystem) the given libraries."""
    return list(darwin_library) if darwin() else ["-lm"]


def openmp_prefix():
    """Configured static runtime, otherwise the host's Homebrew installation."""
    prefix = os.environ.get("CTOOLS_LIBOMP_PREFIX") or os.environ.get("LIBOMP_PREFIX")
    if not prefix:
        prefix = subprocess.check_output(["brew", "--prefix", "libomp"], text=True).strip()
    return Path(prefix)


def team_openmp(*, joined=False):
    """OpenMP for the programs whose runs limit the team: $CTOOLS_TEST_OPENMP_PREFIX's
    static runtime if set, else openmp_flags() (-fopenmp; on macOS LLVM's runtime)."""
    prefix = os.environ.get("CTOOLS_TEST_OPENMP_PREFIX")
    return openmp_flags(prefix=Path(prefix) if prefix else None, joined=joined)


def openmp_flags(enabled=True, prefix=None, *, joined=False):
    """-fopenmp; on macOS, or for a given prefix, LLVM's static runtime (openmp_prefix()).

    The runtime library comes last. A Path prefix is joined as a path, a string
    one as text; joined=True writes -I<dir> as one argument.
    """
    if not enabled:
        return []
    if prefix is None:
        if not darwin():
            return ["-fopenmp"]
        prefix = openmp_prefix()
    if isinstance(prefix, Path):
        include, library = str(prefix / "include"), str(prefix / "lib/libomp.a")
    else:
        include, library = prefix + "/include", prefix + "/lib/libomp.a"
    return ["-Xpreprocessor", "-fopenmp", *(["-I" + include] if joined else ["-I", include]), library]


def build(directory, name, source, modules=(), *, flags, cc=None, libs=None, src=SRC,
          tail=(), plain=False, **kwargs):
    """Compile a program into directory/name and return the binary's path.

    source is program text (written to directory/<name without suffix>.c) or the
    path of a file; modules are names under src or Paths; libs (default libm())
    follow the sources, tail follows -o. plain=True skips compile_native()'s additions.
    """
    directory = Path(directory)
    if isinstance(source, str):
        cfile = directory / (Path(name).stem + ".c")
        cfile.write_text(source, encoding="utf-8")
        source = cfile
    binary = directory / name
    modules = [m if isinstance(m, Path) else src / m for m in modules]
    command = [*(cc or compiler()), *flags, str(source), *map(str, modules),
               *(libm() if libs is None else libs), "-o", str(binary), *tail]
    (subprocess.run if plain else compile_native)(libraries_last(command), check=True, **kwargs)
    return binary


def run(binary, *args, env=None, timeout=60, **kwargs):
    """Run a program; env holds the variables it changes from os.environ."""
    return subprocess.run([str(binary), *map(str, args)], check=True, timeout=timeout,
                          env=None if env is None else {**os.environ, **env}, **kwargs)


def build_and_run(directory, name, source, modules=(), *, flags, cc=None, libs=None, src=SRC,
                  compile_kw=None, args=(), env=None, envs=None, timeout=60, **kwargs):
    """build(), then run() once per entry of envs (default [env])."""
    binary = build(directory, name, source, modules, flags=flags, cc=cc, libs=libs, src=src,
                   **(compile_kw or {}))
    for overlay in envs or [env]:
        run(binary, *args, env=overlay, timeout=timeout, **kwargs)
    return binary


def run_test(directory, name, source, modules=(), openmp=False, timeout=60):
    """The common recipe: -O2, UBSan (CTOOLS_SANITIZERS), src and src/cimport on the path."""
    flags = ["-std=c11", "-O2", "-DSD_FASTMODE", "-fno-fast-math", "-ffp-contract=off",
             *sanitizer(), "-fno-omit-frame-pointer", "-pthread",
             "-I", str(SRC), "-I", str(SRC / "cimport"), *system(windows=True), *openmp_flags(openmp)]
    build_and_run(directory, name, source, modules, flags=flags, timeout=timeout)
    print(f"PASS {name}", flush=True)


def run_program(prefix, program, parallel, source=None, modules=(), timeout=60):
    """run_test() of a program in its own folder, serial or with OpenMP, as <program>_<parallel>."""
    with tempfile.TemporaryDirectory(prefix=prefix) as tmp:
        run_test(Path(tmp), program + "_" + str(parallel), source or harness(program), modules,
                 openmp=parallel, timeout=timeout)


def release_system(sanitizers):
    """The release-flag recipes' platform part: UBSan on macOS, CTOOLS_SANITIZERS
    (default sanitizers) on Linux, none on Windows."""
    if platform.system() == "Windows":
        return ["-DSYSTEM=STWIN32", "-Wl,--gc-sections"]
    if darwin():
        return ["-DSYSTEM=APPLEMAC", "-Wl,-dead_strip", "-fsanitize=undefined"]
    return ["-DSYSTEM=STUNIX", "-D_GNU_SOURCE", "-Wl,--gc-sections", *sanitizer(sanitizers)]


# Recipes that programs in several area folders share. Each test file runs the
# programs of its own folder; the recipe a program had stays with it.

UBSAN_HALT = {"UBSAN_OPTIONS": "halt_on_error=1"}


def release_run(directory, name, source, modules=(), *, extra=(), libs=("-lm",)):
    """The release flags with assertions and the sanitizers of release_system(): failure paths
    of commands, csort's stream and the Parquet page decoder. CC is $CTOOLS_TEST_CC or $CC."""
    flags = ["-std=gnu11", "-O1", "-UNDEBUG", "-fno-sanitize-recover=all", "-fno-fast-math",
             "-ffp-contract=off", "-ffunction-sections", "-fdata-sections", "-I" + str(ROOT / "src"),
             *release_system("address,undefined,float-cast-overflow"), *extra]
    exe = ".exe" if os.name == "nt" else ""
    return build_and_run(directory, name + exe, source, modules, flags=flags, libs=list(libs),
                         cc=compiler("cc", split=True, test_cc=True), compile_kw=dict(plain=True))


def release_ldflags():
    """$CTOOLS_TEST_LDFLAGS and -lm, the libraries of a release_run() program's first build."""
    return [*shlex.split(os.environ.get("CTOOLS_TEST_LDFLAGS", "")), "-lm"]


def run_o3(directory, name, source, *, openmp=False):
    """-O3 under UBSan (CTOOLS_SANITIZERS): the sort allocation and compensated-sum programs.
    OpenMP on macOS links Homebrew's libomp dynamically."""
    flags = ["-std=c11", "-O3", "-fno-fast-math", "-ffp-contract=off", "-I", str(ROOT / "src"),
             *sanitizer(), "-fno-omit-frame-pointer", *(system() if darwin() else system(gnu=False))]
    if openmp and darwin():
        prefix = os.environ.get("LIBOMP_PREFIX") or subprocess.check_output(
            ["brew", "--prefix", "libomp"], text=True).strip()
        flags += ["-Xpreprocessor", "-fopenmp", "-I", prefix + "/include", "-L", prefix + "/lib", "-lomp"]
    elif openmp:
        flags += ["-fopenmp"]
    build_and_run(directory, name, source, flags=flags)
    print(f"PASS {name}", flush=True)


def run_cleanup(directory, name, source, extra=(), limits=None, args=()):
    """-O1 -g under UBSan (CTOOLS_SANITIZERS), built with clang: programs whose failed
    allocations and thread creation must clean up. extra goes after the program, before
    -pthread -lm; limits are OpenMP variables for the run."""
    flags = ["-std=c11", "-O1", "-g", "-fno-fast-math", "-fno-omit-frame-pointer", *sanitizer(),
             "-I", str(ROOT / "src"),
             *(system() if darwin() else ["-DSYSTEM=STUNIX", "-D_POSIX_C_SOURCE=200809L",
                                          "-ffunction-sections", "-Wl,--gc-sections"])]
    env = {"ASAN_OPTIONS": "detect_leaks=0:symbolize=0:abort_on_error=1",
           "UBSAN_OPTIONS": "halt_on_error=1:symbolize=0", **(limits or {})}
    build_and_run(directory, name, source, flags=flags, libs=[*map(str, extra), "-pthread", "-lm"],
                  cc=compiler("/usr/bin/clang" if darwin() else "clang"),
                  compile_kw=dict(capture_output=True, text=True), args=args, env=env, timeout=45,
                  capture_output=True, text=True)
    print("PASS", name, flush=True)


def xlsx_flags():
    """The XLSX programs' ASan recipe (no floating-point flags, no -liconv)."""
    return ["-std=c11", "-O1", "-g", "-DSD_FASTMODE", "-D_GNU_SOURCE", "-D_DARWIN_C_SOURCE", "-pthread",
            "-fsanitize=address,undefined", "-fno-omit-frame-pointer", "-I", str(SRC),
            *system(gnu=False, lookup=False)]


def memory_build(directory, name, source=None, flags=()):
    """tests/c/<area>/memory_<source>.c under CTOOLS_SANITIZERS (default ASan, UBSan and
    float-cast-overflow) with OpenMP (team_openmp()), as directory/name."""
    system_ = "APPLEMAC" if darwin() else "STUNIX"
    cc = os.environ.get("CC", "/usr/bin/clang" if darwin() else "cc")
    sanitizers = os.environ.get("CTOOLS_SANITIZERS", "address,undefined,float-cast-overflow")
    return build(directory, name, unit(Path(directory), "memory_" + (source or name)), cc=[cc], libs=(),
                 flags=["-std=gnu11", "-O1", "-g", f"-DSYSTEM={system_}", "-I", str(ROOT / "src"),
                        "-I", str(ROOT / "tests/c/support"), f"-fsanitize={sanitizers}",
                        "-ffunction-sections", "-fdata-sections", *flags, *team_openmp(joined=True)],
                 tail=["-Wl,-dead_strip" if darwin() else "-Wl,--gc-sections", "-lm", "-pthread"],
                 cwd=ROOT, capture_output=True, text=True)


def memory_run(binary, *args):
    """Run a memory program on four threads; (rc, calls, digest) from its report line, if it
    has one, which must leave no allocation alive. The digest (None if the program prints
    none) folds together everything the run published."""
    env = dict(os.environ, UBSAN_OPTIONS="halt_on_error=1", ASAN_OPTIONS="detect_leaks=0",
               OMP_NUM_THREADS="4", OMP_THREAD_LIMIT="4")
    result = subprocess.run([str(binary), *map(str, args)], cwd=ROOT, env=env, check=True,
                            capture_output=True, text=True, timeout=60)
    m = re.search("rc=(\\d+) (?:allocations|calls)=(\\d+) alive=(\\d+)(?: digest=(\\w+))?",
                  result.stdout)
    if m:
        rc, calls, alive = map(int, m.groups()[:3])
        assert alive == 0, result.stdout
        return (rc, calls, m[4])
    return None


def memory_sweep(name, source=None, flags=(), variants=((),), stores=(1, 6, 12), scalars=(),
                 matrices=(), runs=(), minimum=1):
    """A whole command under memory_build(): each variant without failures, with every
    allocation failing in turn, and with each store in stores failing (rc 459); then failed
    scalar and matrix saves, then the extra (arguments, rc) runs.

    Each variant must make at least minimum allocations (so the interposition works). An
    allocation that fails ends the command with r(920), unless the command has a way
    around it, and then it must publish exactly what the undisturbed run published.
    """
    with tempfile.TemporaryDirectory(prefix="ctools-memory-safety-") as tmp:
        exe = memory_build(tmp, name, source, flags)
        failures = recovered = 0
        for variant in variants:
            rc, count, digest = memory_run(exe, 0, *variant)
            assert rc == 0, (name, variant, rc)
            assert count >= minimum, f"{name} {variant}: {count} allocations, expected at least {minimum}"
            for failure in range(1, count + 1):
                rc, _, published = memory_run(exe, failure, *variant)
                if rc == 0:
                    assert published is not None and published == digest, (
                        f"{name} {variant}: allocation {failure} failed, rc 0, but the outputs differ")
                    recovered += 1
                else:
                    assert rc == 920, (name, variant, failure, rc)
                failures += 1
            for store in stores:
                rc, _, _ = memory_run(exe, 0, *variant, store)
                assert rc == 459, (name, variant, store, rc)
        for scalar in scalars:
            assert memory_run(exe, 0, 1, 1, 0, 0, scalar)[0] == 459
        for matrix in matrices:
            assert memory_run(exe, 0, 1, 1, 0, 0, 0, matrix)[0] == 459
        for args, expected in runs:
            rc = memory_run(exe, *args)[0]
            assert rc == expected, (name, args, rc, expected)
        print(f"{name}: {failures} allocation failures ({recovered} recovered with the same outputs), "
              f"{len(stores) * len(variants)} store, {len(scalars)} scalar, {len(matrices)} matrix "
              f"and {len(runs)} other runs passed", flush=True)


def allocation_build(directory, name):
    """tests/c/<area>/memory_<name>.c under CTOOLS_SANITIZERS (default ASan and UBSan),
    without OpenMP: the HDFE and IV allocation sweeps."""
    flags = ["-std=gnu11", "-O1", "-g", "-fno-fast-math", "-ffp-contract=off",
             "-fsanitize=" + os.environ.get("CTOOLS_SANITIZERS", "address,undefined"),
             "-I", str(ROOT / "src"), "-I", str(ROOT / "tests/c/support"),
             *system(gnu=False, lookup=False)]
    return build(directory, name, unit(Path(directory), "memory_" + name), flags=flags,
                 cc=compiler("/usr/bin/clang" if darwin() else "cc"), libs=["-lm", "-pthread"],
                 capture_output=True, text=True, cwd=ROOT)


def allocation_run(binary, *args):
    """Run an allocation_build() program; the number of allocations it reports."""
    env = dict(os.environ, ASAN_OPTIONS="detect_leaks=0", UBSAN_OPTIONS="halt_on_error=1")
    result = subprocess.run([str(binary), *map(str, args)], stdout=subprocess.PIPE, text=True,
                            env=env, timeout=30)
    if result.returncode:
        print(result.stdout, flush=True)
        result.check_returncode()
    return int(re.search("allocations=(\\d+)", result.stdout)[1])


def harness(name):
    """The text that brings a C program in tests/c into a test translation unit.

    A program that names its own includes (OWN_INCLUDES) is #included; a file that
    holds several programs is found by its CTOOLS_CASE_<name> selector. Any other
    program is returned as text, its includes of ../support made absolute, so
    compile_native() still sees the modules it includes and adds their companions
    where it includes them.
    """
    name = name.removesuffix(".c")
    shared = {
        "sort_alloc": "sort_alloc.h",
        "fault_alloc": "fault_alloc.h",
        "sort_keys_native": "sort_reference.h",
    }
    if name in shared:
        return f'#include "{(ROOT / "tests/c/support" / shared[name]).as_posix()}"\n'
    # Copying a source tree from macOS can leave binary AppleDouble metadata
    # beside each C file. It shares the extension but contains no source.
    programs = {
        p: p.read_text(encoding="utf-8")
        for p in sorted((ROOT / "tests/c").rglob("*.c"))
        if not p.name.startswith("._")
    }
    named = [p for p in programs if p.stem == name]
    own = [p for p in named if OWN_INCLUDES in programs[p]]
    if len(own) == 1:
        return f'#include "{own[0].as_posix()}"\n'
    selected = [p for p, text in programs.items() if f"#if defined(CTOOLS_CASE_{name})" in text]
    if not own and len(selected) == 1:
        return f'#define CTOOLS_CASE_{name}\n#include "{selected[0].as_posix()}"\n#undef CTOOLS_CASE_{name}\n'
    if not own and not selected and len(named) == 1:
        return program_text(named[0])
    raise ValueError(f"Native case {name}: expected one source, found {own or selected or named}")


def program_text(path):
    """A program's text with its includes of ../support made absolute."""
    path = path if isinstance(path, Path) else next((ROOT / "tests/c").rglob(path + ".c"))
    support = (ROOT / "tests/c/support").as_posix()
    return re.sub(r'(#include ")\.\./support(/[^"]+")', lambda m: m[1] + support + m[2],
                  path.read_text(encoding="utf-8"))


def unit(directory, name):
    path = directory / (name + ".c")
    path.write_text(harness(name), encoding="utf-8")
    return path


def sort_source(algorithm, numeric=None, string=None):
    definitions = f'#define SORT_IMPLEMENTATION "ctools_sort_{algorithm}.c"\n'
    if numeric is not None:
        definitions += f"#define NUMERIC_CALL {numeric}\n#define STRING_CALL {string}\n"
        return harness("fault_alloc") + definitions + harness("merge_sample_alloc_faults")
    definitions += f"#define SORT_ORDER ctools_sort_{algorithm}_order_only\n"
    definitions += f'#define STRING_VARIANTS {1 if algorithm == "counting" else 2}\n'
    return definitions + harness("sort_engine_teams")


SPI = f'#include "{(ROOT / "tests/c/support/spi_mock.h").as_posix()}"\n'
