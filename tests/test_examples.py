"""The examples in the help files and guides run as written.

In a help file an example is a command shown after a period, {cmd:. ...}. In a
guide it is a block fenced as ```stata. Not run: commands that install, update
or save settings, and templates, which name files or variables only the reader
has. A template is fenced as ```stata template in a guide and follows a line
{* template} in a help file (up to the next blank line). Syntax diagrams are
fenced as ```text.

All selected pages run in one Stata session, each in a scratch folder. Example
datasets come from the checksum-verified cache prepared by scripts/fetch_test_data.py.
"""

import os
import re

import pytest

from tests import ROOT
from tests.harness.stata import launch_driver, quote, setup_paths

CACHE = ROOT / "tests/data/cache"
# Commands that change the reader's installation, settings or windows
SKIP = re.compile(
    r"\bctools, *(update|threads\(\d+\) *permanently)|, *install\b|\b(ssc|net) install\b"
    r"|^\s*(help|browse|edit)\b|\bpermanently\b"
)
MULTILINE = re.compile(r"^(input\b|program (define )?\w|mata:?$)")


def pages():
    found = sorted((ROOT / "build").glob("*.sthlp"))
    found += sorted((ROOT / "docs/commands").glob("*.md")) + [ROOT / "docs/USAGE.md"]
    return {p.relative_to(ROOT).as_posix(): p for p in found}


def plain(smcl):
    """The text a line of SMCL displays."""
    previous = None
    while previous != smcl:
        previous = smcl
        smcl = re.sub(
            r"\{(?:cmd|bf|it|hi|txt|res|inp(?:ut)?|ul|sf|err|opt)[a-z]*:([^{}]*)\}", r"\1", smcl
        )
        smcl = re.sub(
            r"\{(?:helpb?|opt|cmdab|browse|stata) ([^{}:]*?)(?::([^{}]*))?\}",
            lambda m: (m[2] or m[1]).strip('"'),
            smcl,
        )
    for code, text in {"{c S|}": "$", "{c -(}": "{", "{c )-}": "}", "{c 'g}": "`"}.items():
        smcl = smcl.replace(code, text)
    return re.sub(r"\{[^{}]*\}", "", smcl)


def help_examples(path):
    """[(line, command)] shown after a period, joined where a directive spans lines."""
    lines = path.read_text(encoding="utf-8").split("\n")
    found, template, i = [], False, 0
    while i < len(lines):
        line, start = lines[i], i + 1
        if line.startswith("{* template}"):
            template = True
        elif not line.strip():
            template = False
        if "{title:Licenses}" in line:
            break
        match = re.search(r"\{(?:cmd|stata|bf|inp(?:ut)?)[a-z]*[: ]\. (?=[a-z_`'{])", line)
        if match:
            text = line[match.start() :]
            while text.count("{") != text.count("}") and i + 1 < len(lines):
                i += 1
                text += " " + lines[i]
            command = re.sub(r"^\s*\.\s?", "", plain(text)).strip()
            if command and not template:
                found.append((start, command))
        i += 1
    return found


def guide_examples(path):
    """[(line, block)] fenced as ```stata."""
    found, fence, block, start = [], None, [], 0
    for number, line in enumerate(path.read_text(encoding="utf-8").split("\n"), 1):
        if line.startswith("```"):
            if fence is None:
                fence, block, start = line[3:].strip(), [], number
            else:
                if fence == "stata" and "".join(block).strip():
                    found.append((start, "\n".join(block)))
                fence = None
        elif fence is not None:
            block.append(line)
    if fence == "stata":
        raise ValueError(f"Unterminated Stata block in {path} at line {start}")
    return found


def cached(text):
    """webuse read from the cache; the first line of defence against a slow or missing network."""

    def local(match):
        file = CACHE / f"{match[1]}.dta"
        if not file.is_file():
            raise ValueError(f"Missing example fixture {file}")
        return f"use {quote(file)}"

    text = text.replace("https://www.stata-press.com/data/r19/parent", quote(CACHE / "parent.dta"))
    return re.sub(r"\bwebuse (\w+)(?=\s*(?:,|$))", local, text, flags=re.M)


def executable(text):
    """Exclude comments and quoted strings before matching mutating commands."""
    commands = []
    for line in re.sub(r"/\*.*?\*/", "", text, flags=re.S).splitlines():
        if not line.strip() or line.lstrip().startswith(("*", "//")):
            continue
        commands.append(re.sub(r'"[^"]*"', '""', line).split("//")[0])
    return commands


def page_source(name, path, folder):
    """A do-file that runs one page's examples and reports each one that fails."""
    guide = path.suffix == ".md"
    out, closing = [], None
    count = 0
    for line, text in guide_examples(path) if guide else help_examples(path):
        text = cached(text)
        mark = f'di "@@FAIL {name}:{line} r(" _rc ")"'
        if closing:
            out.append(text)
            if text.strip() == closing:
                closing = None
                out.append("if _rc " + mark)
            continue
        commands = executable(text)
        if not commands:
            continue
        if any(SKIP.search(cmd) for cmd in commands):
            if len(commands) > 1:
                raise ValueError(f"Separate installation/settings commands in {name}:{line}")
            continue
        count += 1
        if guide:
            block = folder / f"line{line}.do"
            block.write_text(text + "\n", encoding="utf-8")
            out += [f"capture noisily do {quote(block)}", "if _rc " + mark]
        elif MULTILINE.match(text) or text.endswith("{"):
            closing = "}" if text.endswith("{") else "end"
            out.append(text)
        elif re.match(r"(temp(file|var|name)|local|global)\b", text):
            out.append(text)
        else:
            out += ["capture noisily " + text, "if _rc " + mark]
    if closing or not count:
        raise ValueError(f"Incomplete or empty examples in {name}")
    return "\n".join(out + [f'di "@@DONE {name} {count}"', ""])


@pytest.fixture(scope="module")
def session(request, tmp_path_factory):
    """The log of one Stata session that ran every selected page."""
    selected = sorted(
        {
            item.callspec.params["page"]
            for item in request.session.items
            if getattr(item, "originalname", "") == "test_examples_run"
        }
    )
    folder = tmp_path_factory.mktemp("examples")
    import subprocess
    import sys

    subprocess.run([sys.executable, "scripts/fetch_test_data.py", "--check-only"], cwd=ROOT, check=True)
    log = folder / "examples.log"
    driver = [
        "clear all",
        "set more off",
        "set linesize 255",
        "capture log close _all",
        f"log using {quote(log)}, text replace",
        *setup_paths(),
        "which ctools",
        "ctools, version",
    ]
    if os.environ.get("CSQL_DUCKDB"):
        library = (ROOT / os.environ["CSQL_DUCKDB"]).resolve()
        if not library.is_file():
            raise ValueError(f"Missing configured DuckDB library {library}")
        driver.append(f"global CSQL_DUCKDB {quote(library)}")
    if any("csql" in name for name in selected):
        driver += ["capture noisily csql, version", "local sqlrc = _rc"]
        if os.environ.get("CSQL_DUCKDB"):
            driver.append("assert `sqlrc' == 0")
        driver.append("""di "@@DUCKDB `sqlrc'" """)
    for number, name in enumerate(selected):
        work = folder / f"page{number}"
        work.mkdir()
        page = folder / f"page{number}.do"
        page.write_text(page_source(name, pages()[name], work), encoding="utf-8")
        if "csql" in name:
            driver.append("if `sqlrc' != 601 {")
        driver += [
            "clear all",
            "set graphics off",
            "set seed 1",
            f"quietly cd {quote(work)}",
            f"capture noisily do {quote(page)}",
            f'if _rc di "@@FAIL {name} r(" _rc ")"',
        ]
        if "csql" in name:
            driver.append("}")
    driver += ["local rc = 0", "log close", "exit, clear", ""]
    source = folder / "driver.do"
    source.write_text("\n".join(driver), encoding="utf-8")
    return launch_driver(source, log)


@pytest.mark.stata
@pytest.mark.parametrize("page", pages())
def test_examples_run(page, session):
    failed = re.findall(rf"^@@FAIL ({re.escape(page)}\S* r\(\d+\))", session, re.M)
    assert not failed, "\n".join(failed)
    if "csql" in page and "\n@@DUCKDB 601\n" in session:
        pytest.skip("DuckDB unavailable during preflight")
    assert re.search(rf"^@@DONE {re.escape(page)} [1-9]\d*$", session, re.M), "no complete examples"
