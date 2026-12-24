"""Names in the developer pages and source comments refer to files and functions that exist."""

import re
import subprocess
from pathlib import Path

from tests import ROOT

SOURCE = ("src/", "tests/", "benchmarks/", "scripts/", "tools/", "build/", "config/", ".github/")
CODE = {".c", ".h", ".inc", ".def", ".ado", ".do", ".py", ".mk", ".yml", ".toml", ".json"}
FILE = re.compile(
    r"(?<![\w./*<>-])((?:[\w.-]+/)*[\w-]+\.(?:c|h|inc|def|ado|sthlp|do|py|mk))\b(?![*<])"
)
CALL = re.compile(r"(?<![\w.])([a-z]\w*_\w+)\(\)")
# Named on purpose: templates, generated or temporary files, system and vendor headers,
# and the routines and files of the original commands
TEMPLATE = re.compile(r"newcmd|<|\*")
FOREIGN_FILES = {
    "string.h",
    "math.h",
    "omp.h",
    "mm_malloc.h",
    "stdatomic.h",
    "profile.do",
    "driver.do",
    "name.ado",
    "e_log.c",
    "s_atan.c",
    "e_atan2.c",  # fdlibm
    "_gxtile.ado",
    "freqindex.ado",
    "matchit.ado",
    "rename.ado",
    "operator.sthlp",
    "windows.h",
    "benchmark.do",
}
FOREIGN_CALLS = {
    "m_calckw",  # ivreg2
    "estimate_dof",
    "dof_update_individual_fe",
    "reghdfe_fix_psd",  # reghdfe
    "qreg_coef",  # QuantileRegressions.jl
}


def tracked():
    names = subprocess.run(
        ["git", "ls-files", "--cached", "--others", "--exclude-standard"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    ).stdout.splitlines()
    return [n for n in names if (ROOT / n).is_file()]


def comments(text, suffix):
    """(line, comment) pairs of C, ado and Python source."""
    if suffix in {".py", ".mk", ".yml", ".toml"}:
        pattern = r"#[^\n]*|\"\"\".*?\"\"\""
    elif suffix in {".ado", ".do"}:
        pattern = r"/\*.*?\*/|^[ \t]*\*[^\n]*|//[^\n]*"
    else:
        pattern = r"/\*.*?\*/|//[^\n]*"
    for match in re.finditer(pattern, text, re.S | re.M):
        yield text.count("\n", 0, match.start()) + 1, match[0]


def reference_files():
    """The ado files of the original commands (config/attribution.json)."""
    return set(
        re.findall(r"[\w-]+\.ado", (ROOT / "config/attribution.json").read_text(encoding="utf-8"))
    )


def names_main():
    files = tracked()
    paths, bases = set(files), {Path(n).name for n in files}
    foreign = FOREIGN_FILES | reference_files()
    sources = {
        n: (ROOT / n).read_text(encoding="utf-8", errors="replace")
        for n in files
        if (n.startswith(SOURCE) and Path(n).suffix in CODE and "vendor/" not in n)
        or n == "Makefile"
    }
    vendor = " ".join(
        (ROOT / n).read_text(encoding="utf-8", errors="replace")
        for n in files
        if n.startswith("src/vendor/") and n.endswith((".c", ".h"))
    )
    known = set(re.findall(r"[A-Za-z_]\w*", vendor))
    for name, text in sources.items():
        bare = (
            re.sub(r"/\*.*?\*/|//[^\n]*", "", text, flags=re.S)
            if name.endswith((".c", ".h", ".inc"))
            else text
        )
        known.update(re.findall(r"[A-Za-z_]\w*", bare))

    def missing(text):
        for match in FILE.finditer(text):
            name = re.sub(r"^(?:\.\./)+", "", match[1])
            if (
                TEMPLATE.search(name)
                or name.startswith(("_", "temp/"))
                or Path(name).name in foreign
            ):
                continue
            if "/" in name:
                if name not in paths and not any(p.endswith("/" + name) for p in paths):
                    yield name
            elif name not in bases:
                yield name
        for match in CALL.finditer(text):
            if match[1] not in known and match[1] not in FOREIGN_CALLS and "newcmd" not in match[1]:
                yield match[1] + "()"

    errors = []
    for name, text in sources.items():
        if name.startswith(("src/", "benchmarks/")) or name.endswith(".ado"):
            for line, comment in comments(text, Path(name).suffix):
                errors += [
                    f"{name}:{line}: {gone} does not exist"
                    for gone in sorted(set(missing(comment)))
                ]
    pages = [
        n
        for n in files
        if n.endswith(".md") and n.startswith(("docs/development/", "docs/performance/"))
    ]
    for name in pages + ["tests/README.md", "src/vendor/README.md"]:
        for line, text in enumerate((ROOT / name).read_text(encoding="utf-8").splitlines(), 1):
            errors += [
                f"{name}:{line}: {gone} does not exist" for gone in sorted(set(missing(text)))
            ]
    if errors:
        raise SystemExit("\n".join(errors))
    print(f"names checked in {len(sources)} sources and {len(pages) + 2} pages")
