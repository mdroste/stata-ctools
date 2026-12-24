"""Check documentation links, command discovery, tables, and local help jumps."""

import re
import subprocess
from urllib.parse import unquote

from tests import ROOT


def markdown_lines(text):
    """Ignore fenced examples when checking headings, links, and tables."""
    fence = None
    for number, line in enumerate(text.splitlines(), 1):
        match = re.match(r"\s*(`{3,}|~{3,})", line)
        if match:
            if fence is None:
                fence = match[1][0]
            elif match[1][0] == fence:
                fence = None
            continue
        if fence is None:
            yield number, line


def heading_slug(text):
    text = re.sub(r"<[^>]*>", "", text).lower().strip()
    return re.sub(r"[^\w\- ]", "", text).replace(" ", "-")


def markdown_anchors(text):
    found, counts = set(), {}
    for _, line in markdown_lines(text):
        match = re.match(r"^#{1,6}\s+(.+?)\s*#*\s*$", line)
        if match:
            key = heading_slug(match[1])
            count = counts.get(key, 0)
            counts[key] = count + 1
            found.add(key + (f"-{count}" if count else ""))
        found.update(re.findall(r'<a\s+(?:id|name)=["\']([^"\']+)', line))
    return found


def documentation_errors():
    names = subprocess.run(
        ["git", "ls-files", "--cached", "--others", "--exclude-standard"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    ).stdout.splitlines()
    markdown = [ROOT / n for n in names if n.endswith(".md") and (ROOT / n).is_file()]
    errors, anchors = [], {}
    for path in markdown:
        text = path.read_text(encoding="utf-8")
        table_width = None
        for number, line in markdown_lines(text):
            location = f"{path.relative_to(ROOT).as_posix()}:{number}"
            for match in re.finditer(r"\]\(([^\s)]+)(?:\s+\"[^\"]*\")?\)", line):
                target = unquote(match[1].strip("<>"))
                if re.match(r"[a-zA-Z][\w+.-]*:", target) or target.startswith("//"):
                    continue
                relative, _, anchor = target.partition("#")
                destination = (path.parent / relative).resolve() if relative else path
                if not destination.exists():
                    errors.append(f"{location}: missing link target {target}")
                elif anchor and destination.suffix == ".md":
                    if destination not in anchors:
                        anchors[destination] = markdown_anchors(
                            destination.read_text(encoding="utf-8")
                        )
                    if anchor not in anchors[destination]:
                        errors.append(f"{location}: missing heading {target}")
            if line.startswith("|") and line.rstrip().endswith("|"):
                width = len(re.split(r"(?<!\\)\|", line)) - 2
                if table_width is not None and width != table_width:
                    errors.append(f"{location}: table has {width} cells; expected {table_width}")
                table_width = width
            else:
                table_width = None

    helps = {p.stem: p.read_text(encoding="utf-8") for p in (ROOT / "build").glob("*.sthlp")}
    markers = {name: set(re.findall(r"\{marker ([^}]+)\}", text)) for name, text in helps.items()}
    public = set(helps) - {"ctools"}
    index = (ROOT / "docs/README.md").read_text(encoding="utf-8")
    for command in sorted(public):
        if f"(commands/{command}.md)" not in index:
            errors.append(f"docs/README.md: missing command guide {command}")
    for name, text in helps.items():
        for number, line in enumerate(text.splitlines(), 1):
            if "{marker " in line and not re.fullmatch(r"\{marker [^}]+\}\{\.\.\.\}", line):
                errors.append(f"build/{name}.sthlp:{number}: marker must be on its own line")
            if "{viewerjumpto " in line and not re.fullmatch(
                r'\{viewerjumpto "[^"]+" "[^"]+"\}\{\.\.\.\}', line
            ):
                errors.append(f"build/{name}.sthlp:{number}: malformed navigation entry")
        # Stata prints these directives as typed, or drops the colon
        for match in re.finditer(r"\{opt(?:h|a|o)? ([^{}]*)\}", text):
            place = f"build/{name}.sthlp:{text.count(chr(10), 0, match.start()) + 1}"
            if match[1].count("(") != match[1].count(")"):
                errors.append(f"{place}: unbalanced parentheses in {match[0]}; use {{cmd:...}}")
            elif re.fullmatch(r"[1mn_]:[1mn_].*", match[1]):
                errors.append(f"{place}: {match[0]} loses its colon; use {{cmd:...}}")
        if text.count("{") != text.count("}"):
            errors.append(f"build/{name}.sthlp: unbalanced SMCL braces")
        declared = re.findall(r"\{marker ([^}]+)\}", text)
        if len(declared) != len(set(declared)):
            errors.append(f"build/{name}.sthlp: duplicate markers")
        jumps = re.findall(r'(?:\{helpb?\s+|\{viewerjumpto\s+"[^"]+"\s+")(\w+)##([^}:\s"]+)', text)
        for target, anchor in jumps:
            if target in helps and anchor not in markers[target]:
                errors.append(f"build/{name}.sthlp: missing help target {target}##{anchor}")
        if name in public:
            for required in ("syntax", "description", "examples"):
                if required not in markers[name]:
                    errors.append(f"build/{name}.sthlp: missing {required} marker")
                if f'"{name}##{required}"' not in text:
                    errors.append(f"build/{name}.sthlp: missing {required} navigation")
    return errors + guide_errors() + option_errors(helps)


# Results on one machine go stale; the published ones are in docs/benchmarks.
# cfuzzyjoin's table is itself the published copy (docs/performance/README.md).
MACHINE = re.compile(
    r"\b(Ryzen|9950X|Threadripper|Xeon|(?:Apple )?M\d (?:Pro|Max|Ultra)|Core i\d)\b"
)
SPEEDUPS = re.compile(r"^\|.*\|\s*(?:Speedup|Times as fast)\b", re.I)
FENCES = {"stata", "stata template", "text", "sh", "sql", "", "mata", "python", "powershell"}


def guide_errors():
    errors = []
    for path in sorted((ROOT / "docs/commands").glob("*.md")):
        lines = path.read_text(encoding="utf-8").splitlines()
        fenced = False
        for number, line in enumerate(lines, 1):
            place = f"docs/commands/{path.name}:{number}"
            if line.startswith("```"):
                if not fenced and line[3:].strip() not in FENCES:
                    errors.append(f"{place}: unknown fence {line}; see docs/development/STYLE.md")
                fenced = not fenced
            if path.stem != "cfuzzyjoin" and (MACHINE.search(line) or SPEEDUPS.search(line)):
                errors.append(f"{place}: link to the published timings instead of copying them")
    return errors


# Options that a help file leaves out on purpose: internal (the wrapper passes them to itself),
# accepted only to be refused, or a spelling Stata's own command accepts without documenting it
HIDDEN = {
    "cdistinct": {"sort2"},
    "cfuzzyjoin": {"byvars"},
    "cimport": {"allstringfmt", "firsttab"},
    "civreghdfe": {
        "civrerun",
        "civcollin",
        "civecollin",
        "civdups",
        "civnofv",
        "civinstd",
        "civinexog",
        "civexexog",
        "civaux",
    },
    "clogistic": {"grouped"},
    "cprobit": {"grouped"},
    "cppmlhdfe_p": {"cooksd", "hat"},
    "creghdfe": {"group_id", "individual_id"},
    "cregress": {"bstrap", "jacknife", "jknife"},
    "cregress_p": {"leverage", "nooffset"},
}
# Two subcommands spell the option differently; the help shows the shorter form where it applies
SHORTER = {("cbsample", "weight"), ("cexport", "vallabfile"), ("cimport", "sheet")}


def option_errors(helps):
    """Every option an ado file parses is in its help, with no abbreviation the parser rejects."""
    from tests import options

    errors = []
    for command, declared in options.inventory().items():
        page = command.removesuffix("_p")
        text = helps.get(page, "")
        shown = re.sub(
            r"\{[a-z]+[ :]([^{}]*)\}", lambda m: f" {m[1].replace(':', '')} ", text
        ).lower()
        words = set(re.findall(r"\w+", shown))
        for option, spelling in declared.items():
            if option not in words and option not in HIDDEN.get(command, ()):
                errors.append(f"build/{page}.sthlp: option {spelling} is not documented")
            capitals = [i for i, c in enumerate(spelling) if c.isupper()]
            shortest = capitals[-1] + 1 if capitals else len(spelling)
            for match in re.finditer(r"\{(?:opth?|cmdab)[ :]+([A-Za-z_]\w*):(\w+)", text):
                if (match[1] + match[2]).lower() == option and len(match[1]) < shortest:
                    if (command, option) not in SHORTER:
                        errors.append(
                            f"build/{page}.sthlp: {match[1]} is not accepted for {option}"
                            f" (minimum {spelling[:shortest].lower()})"
                        )
    return errors
