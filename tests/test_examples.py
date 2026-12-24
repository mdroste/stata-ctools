"""The examples in the help files and guides run as written.

In a help file an example is a command shown after a period, {cmd:. ...}. In a
guide it is a block fenced as ```stata. Not run: commands that install, update
or save settings, and templates, which name files or variables only the reader
has. A template is fenced as ```stata template in a guide and follows a line
{* template} in a help file (up to the next blank line). Syntax diagrams are
fenced as ```text.

All selected pages run in one Stata session, each in a scratch folder. Example
datasets come from tests/data/cache where they are cached
(scripts/fetch_test_data.py), otherwise webuse downloads them.
"""

import os
import re

import pytest

from tests import ROOT
from tests.harness.stata import launch_driver, quote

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
    return found


def cached(text):
    """webuse read from the cache; the first line of defence against a slow or missing network."""

    def local(match):
        file = CACHE / f"{match[1]}.dta"
        return f"use {quote(file)}" if file.is_file() else match[0]

    return re.sub(r"\bwebuse (\w+)(?=\s*(?:,|$))", local, text, flags=re.M)


def page_source(name, path, folder):
    """A do-file that runs one page's examples and reports each one that fails."""
    guide = path.suffix == ".md"
    out, closing = [], None
    for line, text in guide_examples(path) if guide else help_examples(path):
        text = cached(text)
        mark = f'di "@@FAIL {name}:{line} r(" _rc ")"'
        if closing:
            out.append(text)
            if text.strip() == closing:
                closing = None
                out.append("if _rc " + mark)
        elif SKIP.search(text):
            continue
        elif guide:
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
    return "\n".join(out + [f'di "@@DONE {name}"', ""])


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
    build = os.environ.get("CTOOLS_TEST_PLUGIN_DIR") or ROOT / "build"
    log = folder / "examples.log"
    driver = [
        "clear all",
        "set more off",
        "set linesize 255",
        "capture log close _all",
        f"log using {quote(log)}, text replace",
        f"adopath ++ {quote(build)}",
    ]
    if os.environ.get("CSQL_DUCKDB"):
        driver.append(f"global CSQL_DUCKDB {quote(os.environ['CSQL_DUCKDB'])}")
    for number, name in enumerate(selected):
        work = folder / f"page{number}"
        work.mkdir()
        page = folder / f"page{number}.do"
        page.write_text(page_source(name, pages()[name], work), encoding="utf-8")
        driver += [
            "clear all",
            "set graphics off",
            "set seed 1",
            f"quietly cd {quote(work)}",
            f"capture noisily do {quote(page)}",
            f'if _rc di "@@FAIL {name} r(" _rc ")"',
        ]
    driver += ["local rc = 0", "log close", "exit, clear", ""]
    source = folder / "driver.do"
    source.write_text("\n".join(driver), encoding="utf-8")
    return launch_driver(source, log)


@pytest.mark.stata
@pytest.mark.parametrize("page", pages())
def test_examples_run(page, session):
    if "csql" in page and "no DuckDB" in session:
        pytest.skip("no DuckDB library: type csql, install, or set CSQL_DUCKDB to its file")
    failed = re.findall(rf"^@@FAIL ({re.escape(page)}\S* r\(\d+\))", session, re.M)
    assert not failed, "\n".join(failed)
    assert f"\n@@DONE {page}\n" in session, "the page's examples did not run to the end"
