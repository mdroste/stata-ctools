"""Bench profiles: shared execution with explicit workload-specific checks."""

import argparse
import csv
import datetime
import hashlib
import json
import math
import os
import platform
import re
import shlex
import shutil
import statistics
import subprocess
import sys
from pathlib import Path

from tests import ROOT
from tests.harness.stata import run_do, stata_command, write_workload


def readme_main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--snapshot", required=True, type=Path)
    p.add_argument("--reference", required=True, type=Path)
    p.add_argument(
        "--reference-dependency",
        action="append",
        type=Path,
        default=[],
        help="Additional reference source to hash, e.g. rangestat.ado (repeatable)",
    )
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--sizes", nargs="+", type=int, default=[1000000, 5000000, 20000000])
    p.add_argument("--threads", type=int, default=12)
    p.add_argument("--reps", type=int, default=4)
    a = p.parse_args(argv)
    if a.threads < 1 or a.reps < 2 or a.reps % 2 or any(n < 1000 or n % 1000 for n in a.sizes):
        p.error("Use positive threads, an even repeat count >=2, and sizes divisible by 1000.")
    out = a.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    snapshot = a.snapshot.resolve()
    build = snapshot / "build"
    refs = a.reference.resolve()
    mac = platform.system() == "Darwin"
    plugin = (
        ("ctools_mac_arm.plugin" if platform.machine() == "arm64" else "ctools_mac_x86.plugin")
        if mac
        else "ctools_linux.plugin"
    )
    if not (build / plugin).is_file():
        p.error("Build the frozen snapshot first.")
    flags = ["-std=c11", "-O2", "-I", str(snapshot / "src")]
    flags += (
        ["-bundle", "-DSYSTEM=APPLEMAC", "-D_DARWIN_C_SOURCE", "-mmacosx-version-min=11.0"]
        if mac
        else ["-shared", "-fPIC", "-DSYSTEM=STUNIX", "-D_POSIX_C_SOURCE=200809L"]
    )
    subprocess.run(
        [
            "cc",
            *flags,
            str(ROOT / "benchmarks/benchmark_clock.c"),
            str(snapshot / "src/stplugin.c"),
            "-o",
            str(out / "clock.plugin"),
        ],
        check=True,
    )
    write_workload("readme_commands", out / "benchmark.do")
    files = sorted(f for f in (snapshot / "src").rglob("*") if f.is_file())
    files += sorted(build.glob("*.ado")) + [
        build / plugin,
        snapshot / "Makefile",
        snapshot / "scripts/build.mk",
    ]
    files += sorted(refs.glob("*.ado")) + [out / "clock.plugin", out / "benchmark.do"]
    files += [f.resolve() for f in a.reference_dependency]
    files += [
        ROOT / "benchmarks/benchmark_clock.c",
        ROOT / "benchmarks/bench_profiles.py",
    ]
    for path in [
        "/Applications/Stata/ado/base/i/ipolate.ado",
        "/Applications/Stata/ado/base/s/split.ado",
    ]:
        if Path(path).exists():
            files.append(Path(path))
    hashes = {str(f): hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    source_identity = "\n".join(
        f"{f.relative_to(snapshot)} {hashes[str(f)]}"
        for f in sorted((snapshot / "src").rglob("*"))
        if f.is_file()
    )
    manifest = dict(
        platform=platform.platform(),
        machine=platform.machine(),
        sizes=a.sizes,
        threads=a.threads,
        reps=a.reps,
        seed=95183,
        source_tree_sha256=hashlib.sha256(source_identity.encode()).hexdigest(),
        files=hashes,
    )
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    for n in a.sizes:
        driver = out / f"run_{n}.do"
        driver.write_text(
            f"""clear all
set more off
log using "{out}/run_{n}.log", text replace
capture noisily do "{out}/benchmark.do" "{build}" "{refs}" "{out}" {n} {a.threads} {a.reps}
local rc=_rc
di "README_DRIVER_RC=`rc'"
log close
exit, clear
"""
        )
        print(shlex.join(stata_command(driver)))


def readme_summary_main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--csv", required=True, type=Path)
    p.add_argument(
        "--evidence", type=Path, help="Compact checks and timings, without license details"
    )
    a = p.parse_args(argv)
    manifest = json.loads((a.directory / "manifest.json").read_text())
    cases = ["ipolate", "split", "rangejoin"]
    rows, evidence = [], []
    pattern = re.compile(
        r"^README_BENCH,(\w+),(\d+),(reference|ctools),(\d+),(\d+),\s*([\d.]+),(\d+)$", re.M
    )
    for n in manifest["sizes"]:
        log = (a.directory / f"run_{n}.log").read_text()
        assert re.search(r"^README_DRIVER_RC=0$", log, re.M), f"{n}: driver failed or unfinished"
        assert re.search(rf"^README_BENCHMARK_COMPLETE N={n}$", log, re.M), f"{n}: incomplete run"
        checks = re.findall(r"^README_CHECK,(\w+),(\d+),PASS,(\d+)$", log, re.M)
        outputs = {case: 2 * n - n // 500 if case == "rangejoin" else n for case in cases}
        assert sorted(checks) == sorted(
            (case, str(n), str(outputs[case])) for case in cases
        ), f"{n}: missing exact comparisons"
        seen = set()
        for case, size, method, threads, rep, seconds, output in pattern.findall(log):
            size, threads, rep, output = map(int, (size, threads, rep, output))
            seconds = float(seconds)
            assert case in cases and size == n and threads == manifest["threads"]
            assert 1 <= rep <= manifest["reps"] and output == outputs[case]
            assert math.isfinite(seconds) and seconds > 0
            key = (case, method, rep)
            assert key not in seen, f"duplicate {n}: {key}"
            seen.add(key)
            rows.append((case, n, method, threads, rep, seconds, output))
        expected = {
            (case, method, rep)
            for case in cases
            for method in ["reference", "ctools"]
            for rep in range(1, manifest["reps"] + 1)
        }
        assert seen == expected, f"{n}: missing timing records"
        evidence.extend(
            line
            for line in log.splitlines()
            if line.startswith(
                (
                    "README_CHECK,",
                    "README_BENCH,",
                    "README_BENCHMARK_COMPLETE ",
                    "README_DRIVER_RC=",
                )
            )
        )
    with a.csv.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            [
                "command",
                "input_rows_per_dataset",
                "implementation",
                "threads",
                "repetition",
                "seconds",
                "output_rows",
            ]
        )
        writer.writerows(rows)
    if a.evidence:
        a.evidence.write_text("\n".join(evidence) + "\n")
    print("| Command | Input rows per dataset | Reference (s) | ctools (s) | Speedup |")
    print("|---|---:|---:|---:|---:|")
    for case in cases:
        for n in manifest["sizes"]:
            times = {
                method: statistics.median(row[5] for row in rows if row[:3] == (case, n, method))
                for method in ["reference", "ctools"]
            }
            print(
                f"| `{case}` | {n:,} | {times['reference']:.3f} | {times['ctools']:.3f} | {times['reference'] / times['ctools']:.1f}× |"
            )
    print(
        f'Validated {len(rows)} timings and {len(cases) * len(manifest["sizes"])} exact full-output comparisons.'
    )


# Pairs, in the order profiles.do runs them. A pair is named by the Stata command;
# <command>_<case> is another workload (options, format, data shape) for the
# same two commands. A ctools command with several Stata counterparts has a
# pair for each.
profile_PAIRS = (
    "export", "export_excel", "export_spss", "export_sasxport8", "export_dbase", "export_pq",
    "import", "import_excel", "import_spss", "import_sas", "import_sasxport8", "import_dbase",
    "import_parquet", "import_pq", "sql_count", "sort", "sort_str", "merge",
    "merge_11", "join", "joinby", "append", "append_many", "append_wide", "append_str",
    "reshape_wide", "reshape_long",
    "greshape_wide", "greshape_long", "fastreshape_wide", "fastreshape_long", "collapse_mean", "collapse_stats",
    "collapse_str", "collapse_w", "gcollapse_mean", "gcollapse_stats", "gcollapse_str", "gcollapse_w",
    "fcollapse_mean", "fcollapse_stats", "fcollapse_str", "fcollapse_w", "egen_mean", "egen_tag",
    "egen_group", "egen_median", "gegen_mean", "gegen_tag", "gegen_group", "gegen_median",
    "sample", "bsample", "encode", "decode", "destring", "replace", "replace_if", "replace_float", "replace_int", "replace_str",
    "generate", "generate_if", "generate_float", "generate_fn", "generate_lag", "generate_str",
    "generate_random",
    "summarize", "summarize_detail", "distinct", "gdistinct", "ineqdeco", "ineqdec0", "ipolate", "cipolate",
    "tsfill", "tsfill_full", "tsfill_ts", "split", "rangejoin", "rangejoin_wide", "geonear", "geodist", "winsor",
    "winsor2", "rangestat", "rangestat_stats", "rangestat_x", "binscatter", "binscatter_controls",
    "binscatter2", "binscatter2_controls", "binscatter2_absorb", "binscatter2_3fe", "binscatter2_4fe",
    "binscatter2_5fe", "binsreg", "binsreg_absorb", "binsreg_controls", "binsreg_3fe", "binsreg_4fe",
    "binsreg_5fe", "reghdfe", "reghdfe_1fe", "reghdfe_3fe", "reghdfe_4fe", "reghdfe_5fe",
    "reghdfe_cluster", "reghdfe_aw", "fereg", "fereg_1fe", "fereg_3fe", "fereg_4fe", "fereg_5fe",
    "fereg_cluster", "fereg_aw", "xhdfe", "xhdfe_1fe", "xhdfe_3fe", "xhdfe_4fe", "xhdfe_5fe",
    "xhdfe_cluster", "xhdfe_aw", "ivreghdfe", "ivreghdfe_3fe", "ivreghdfe_4fe", "ivreghdfe_5fe",
    "ivreghdfe_cluster", "ppmlhdfe", "ppmlhdfe_1fe", "ppmlhdfe_3fe", "ppmlhdfe_4fe", "ppmlhdfe_5fe",
    "ppmlhdfe_cluster", "feppml", "feppml_1fe", "feppml_3fe", "feppml_4fe", "feppml_5fe",
    "feppml_cluster", "hdfe", "hdfe_1fe", "hdfe_3fe",
    "hdfe_many", "psmatch2", "psmatch2_nn5", "psmatch2_probit", "psmatch2_ate", "qreg",
    "statsby", "statsby_sum", "statsby_many", "statsby_generic",
    "regress", "regress_robust", "regress_cluster", "regress_fe", "areg", "areg_cluster",
    "logit", "logit_robust", "logit_cluster", "logit_fe", "probit", "probit_cluster",
)


def profile_stata_name(pair):
    """The Stata command of a pair, as the README chart labels it."""
    special = {"winsor": "gstats winsor", "export_pq": "pq save", "import_pq": "pq use",
               "summarize_detail": "summarize, detail", "sql_count": "collapse (count)"}
    return special.get(pair, pair.split("_")[0])


def profile_ctools_name(pair):
    """The ctools command of a pair (profiles.do writes the same names to pairs.csv)."""
    base = pair.split("_")[0]
    special = {
        "export": "cexport", "import": "cimport", "pq": "cimport",
        "sort": "csort",
        "merge": "cmerge", "join": "cmerge",
        "reshape": "creshape", "greshape": "creshape", "fastreshape": "creshape",
        "collapse": "ccollapse", "gcollapse": "ccollapse", "fcollapse": "ccollapse",
        "egen": "cegen", "gegen": "cegen",
        "gdistinct": "cdistinct", "winsor2": "cwinsor", "ipolate": "cinterpolate",
        "cipolate": "cinterpolate, cubic", "ineqdeco": "cineq", "ineqdec0": "cineq, nonpositive",
        "geodist": "cgeonear", "binscatter2": "cbinscatter", "binsreg": "cbinscatter",
        "fereg": "creghdfe", "xhdfe": "creghdfe", "feppml": "cppmlhdfe", "psmatch2": "cpsmatch",
        "areg": "cregress, absorb()", "logit": "clogistic", "probit": "cprobit",
    }
    if pair == "export_pq":
        return "cexport"
    return special.get(base, "c" + base)


# Pair -> the Stata command as the README chart labels it; several pairs can
# share a label, and the chart's bar for that label spans all of them.
profile_COMMANDS = {pair: profile_stata_name(pair) for pair in profile_PAIRS}
profile_CTOOLS = {pair: profile_ctools_name(pair) for pair in profile_PAIRS}
profile_ALIASES = {
    "cregress": ("creg",),
    "csummarize": ("csu", "csum", "csumm"),
    "cgenerate": ("cgen",),
}
profile_SIZES = (1_000_000, 10_000_000, 25_000_000)
# Pairs not run above these sizes (profiles.do and readme_benchmarks.do hold the
# same limits): the slowest Stata commands, the extra file formats, and Excel,
# whose sheets hold at most 1,048,576 rows.
profile_LIMITS = {
    "qreg": 10_000_000,
    "ppmlhdfe": 10_000_000,
    "ppmlhdfe_1fe": 10_000_000,
    "ppmlhdfe_3fe": 10_000_000,
    "ppmlhdfe_4fe": 10_000_000,
    "ppmlhdfe_5fe": 10_000_000,
    "ppmlhdfe_cluster": 10_000_000,
    "geonear": 10_000_000,
    "export_excel": 1_000_000,
    "import_excel": 1_000_000,
    "export_spss": 10_000_000,
    "export_sasxport8": 10_000_000,
    "export_dbase": 10_000_000,
    "import_spss": 10_000_000,
    "import_sas": 10_000_000,
    "import_sasxport8": 10_000_000,
    "import_dbase": 10_000_000,
    "rangejoin_wide": 10_000_000,
    "append_wide": 10_000_000,
    "append_str": 10_000_000,
    "rangestat_x": 10_000_000,
    "psmatch2_nn5": 10_000_000,
    "psmatch2_probit": 10_000_000,
    "psmatch2_ate": 10_000_000,
    "statsby_many": 1_000_000,
}


def profile_sizes(command, sizes):
    """The sizes at which a pair runs."""
    limit = profile_LIMITS.get(command)
    return [n for n in sizes if limit is None or n <= limit]


def profile_rounded(ratio, *, upper):
    """Round range endpoints outward: tenths below 2x, units below 10x, then tens."""
    rounding = math.ceil if upper else math.floor
    if ratio < 2:
        return f"{rounding(ratio * 10) / 10:.1f}"
    step = 1 if ratio < 10 else 10
    return str(rounding(ratio / step) * step)


def profile_summarize(path, sizes, pairs=None):
    commands = profile_COMMANDS if pairs is None else {key: profile_COMMANDS[key] for key in pairs}
    if not commands or (pairs is not None and len(commands) != len(pairs)):
        raise ValueError("Select at least one command, without duplicates")
    rows = {}
    with path.open(newline="") as source:
        for row in csv.DictReader(source):
            key = (row["command"], int(row["observations"]), row["method"])
            if key in rows:
                raise ValueError(f"duplicate timing: {key}")
            rows[key] = row
    expected = {
        (cmd, n, method)
        for cmd in commands
        for n in profile_sizes(cmd, sizes)
        for method in ("ref", "c")
    }
    if rows.keys() != expected:
        raise ValueError(f"unexpected/missing timings: {rows.keys() ^ expected}")
    output = []
    for name, aliases in profile_ALIASES.items():
        if any(profile_CTOOLS[pair].split(",")[0] == name for pair in commands):
            short = ", ".join(f"`{alias}`" for alias in aliases)
            output.append(f"- `{name}` also runs as {short}.")
    if output:
        output.append("")
    output += [
        "| Stata command | ctools command | Case | Observations | Stata (s) | ctools (s) | Speedup |",
        "|---|---|---|---:|---:|---:|---:|",
    ]
    ranges = {}
    for cmd, label in commands.items():
        ctools = profile_CTOOLS.get(cmd, "c" + cmd)
        case = cmd.split("_", 1)[1] if "_" in cmd else ""
        ratios = []
        run_at = profile_sizes(cmd, sizes)
        for n in run_at:
            pair = [rows[cmd, n, method] for method in ("ref", "c")]
            times = [float(row["seconds"]) for row in pair]
            valid = all(
                row["rc"] == "0" and row["check_rc"] == "0" and math.isfinite(t) and t > 0
                for row, t in zip(pair, times)
            )
            if valid:
                ratio = times[0] / times[1]
                ratios.append(ratio)
                result = f"{ratio:.2f}×"
            else:
                result = "— (failed check/command or timer resolution)"
            output.append(
                f"| `{label}` | `{ctools}` | {case} | {n:,} | {times[0]:.3f} | {times[1]:.3f} | {result} |"
            )
        if run_at and len(ratios) == len(run_at):
            low = profile_rounded(min(ratios), upper=False)
            high = profile_rounded(max(ratios), upper=True)
            ranges[cmd] = f"{low}×" if low == high else f"{low}–{high}×"
        else:
            ranges[cmd] = "—"
    return "\n".join(output) + "\n", ranges


profile_PUBLISHED = ROOT / "docs/benchmarks/readme_profile"
# Comparisons timed by their own workloads (documented on the command pages),
# not by profiles.do: ctools,reference,low,high,page, with the smallest and
# largest speedup measured there.
profile_OTHER = profile_PUBLISHED / "other_workloads.csv"
profile_CHART_FILE = profile_PUBLISHED / "speedups.svg"
# The README chart: groups of ctools commands, each with the commands it was
# timed against (as profile_COMMANDS names them, or as other_workloads.csv does).
profile_CHART = [
    ("Data I/O and SQL", [
        ("cimport", ["import", "pq use"]), ("cexport", ["export", "pq save"]),
        ("csql", ["collapse (count)"]),
    ]),
    (
        "Data management",
        [
            ("csort", ["sort"]),
            ("cmerge", ["merge"]),
            ("cappend", ["append"]),
            ("cjoinby", ["joinby"]),
            ("crangejoin", ["rangejoin"]),
            ("creshape", ["reshape", "greshape"]),
            ("ccollapse", ["collapse", "gcollapse"]),
            ("cstatsby", ["statsby"]),
            ("cegen", ["egen", "gegen"]),
            ("cgenerate", ["generate"]),
            ("creplace", ["replace"]),
            ("crangestat", ["rangestat"]),
            ("cdistinct", ["distinct", "gdistinct"]),
            ("cencode", ["encode"]),
            ("cdecode", ["decode"]),
            ("cdestring", ["destring"]),
            ("csplit", ["split"]),
            ("cinterpolate", ["ipolate", "cipolate"]),
            ("ctsfill", ["tsfill"]),
            ("cwinsor", ["winsor2", "gstats winsor"]),
            ("csample", ["sample"]),
            ("cbsample", ["bsample"]),
        ],
    ),
    (
        "Statistics and estimation",
        [
            ("csummarize", ["summarize", "summarize, detail"]),
            ("cineq", ["ineqdeco", "ineqdec0"]),
            ("cbinscatter", ["binscatter", "binscatter2", "binsreg"]),
            ("cqreg", ["qreg"]),
            ("cregress", ["regress", "areg"]),
            ("clogistic", ["logit"]),
            ("cprobit", ["probit"]),
            ("creghdfe", ["reghdfe", "fereg", "xhdfe"]),
            ("civreghdfe", ["ivreghdfe"]),
            ("cppmlhdfe", ["ppmlhdfe", "feppml"]),
            ("chdfe", ["hdfe"]),
            ("cpsmatch", ["psmatch2"]),
        ],
    ),
    (
        "Linkage and geography",
        [
            ("cgeonear", ["geonear", "geodist"]),
            ("cfuzzyjoin", ["reclink", "matchit", "strgroup"]),
        ],
    ),
]

# Comparisons still timed and published but not drawn in the chart.
profile_CHART_HIDDEN = {"join", "fcollapse", "fastreshape"}


def profile_speedups(path, sizes=profile_SIZES):
    """Smallest and largest speedup of each reference command, by README name.

    Pairs from profiles.do come from timings.csv (a pair whose timings are
    missing or failed is left out); the others from other_workloads.csv.
    """
    rows = {}
    with path.open(newline="") as source:
        for row in csv.DictReader(source):
            rows[row["command"], int(row["observations"]), row["method"]] = row
    found = {}
    for pair, label in profile_COMMANDS.items():
        ratios = []
        for n in profile_sizes(pair, sizes):
            timed = [rows.get((pair, n, method)) for method in ("ref", "c")]
            if None in timed or any(r["rc"] != "0" or r["check_rc"] != "0" for r in timed):
                ratios = None
                break
            seconds = [float(r["seconds"]) for r in timed]
            if not all(math.isfinite(t) and t > 0 for t in seconds):
                ratios = None
                break
            ratios.append(seconds[0] / seconds[1])
        if ratios:
            # The cases of one Stata command share its bar.
            if label in found:
                ratios += found[label][:2]
            found[label] = (min(ratios), max(ratios), False)
    if profile_OTHER.exists():
        with profile_OTHER.open(newline="", encoding="utf-8") as source:
            for row in csv.DictReader(source):
                # A comparison the profile has timed takes its timings instead.
                if row["reference"] not in found:
                    found[row["reference"]] = (float(row["low"]), float(row["high"]), True)
    return found


# Speedups above this are drawn to the edge of the chart and labeled ">1,000×",
# so one very large ratio does not squeeze every other bar.
profile_CHART_CAP = 1000


def profile_range_text(low, high):
    if low >= profile_CHART_CAP:
        return f">{profile_CHART_CAP:,}×"
    low = profile_rounded(low, upper=False)
    if high > profile_CHART_CAP:
        return f"{low}–>{profile_CHART_CAP:,}×"
    high = profile_rounded(high, upper=True)
    if float(high) >= 1000:
        high = f"{int(high):,}"
    return f"{low}×" if low == high else f"{low}–{high}×"


def profile_chart_svg(speedups):
    """The README speedup chart as SVG text, on a transparent background.

    The colors are mid-tones that read on both GitHub's light and dark pages.
    There is no prefers-color-scheme rule: an image follows the viewer's
    system setting, not GitHub's theme, so such a rule can draw light text on
    a light page. Each ctools command is named once, beside its block of bars (one
    per command it was timed against); blocks are spaced apart.
    """
    width, name_x, ref_x, left, right = 760, 8, 228, 238, 640
    bar_gap, block_gap, group_gap, top, bottom = 17, 9, 30, 44, 34
    # Keep ratios below parity on the left of the 1× gridline.
    lo = min([1.0] + [low for low, _, _ in speedups.values()])
    hi = profile_CHART_CAP
    decades = range(math.floor(math.log10(lo)), int(math.log10(hi)) + 1)
    ticks = [10**e for e in decades if 10**e >= lo]
    minor = [m * 10**e for e in decades for m in (2, 5) if lo < m * 10**e < hi]

    def x(value):
        return left + (right - left) * math.log10(max(value, lo) / lo) / math.log10(hi / lo)

    body, y = [], top
    for group, commands in profile_CHART:
        y += group_gap - 12
        body.append(f'<text class="group" x="{name_x}" y="{y:.0f}">{group.upper()}</text>')
        y += 6
        for name, references in commands:
            timed = [ref for ref in references if ref in speedups]
            if not timed:
                continue
            block_top = y
            for ref in timed:
                low, high, _ = speedups[ref]
                cy = y + bar_gap / 2
                x0, x1 = x(min(low, hi)), x(min(high, hi))
                if low >= hi:
                    x0 = x1 - 10
                body.append(
                    f'<text class="ref" x="{ref_x}" y="{cy + 3.8:.1f}" text-anchor="end">{ref}</text>'
                    f'<rect class="bar" x="{x0:.1f}" y="{cy - 5:.1f}" width="{max(x1 - x0, 8):.1f}" '
                    f'height="10" rx="5"/>'
                )
                end = max(x1, x0 + 8)
                if high > hi:
                    # Past the cap: an arrowhead at the edge of the chart.
                    body.append(
                        f'<path class="bar" d="M{end + 2:.1f} {cy - 5:.1f}l6 5l-6 5z"/>'
                    )
                    end += 8
                label = profile_range_text(low, high)
                body.append(f'<text class="value" x="{end + 7:.1f}" y="{cy + 3.8:.1f}">{label}</text>')
                y += bar_gap
            middle = (block_top + y) / 2
            body.append(f'<text class="name" x="{name_x}" y="{middle + 4.3:.1f}">{name}</text>')
            if name in profile_ALIASES:
                alias = profile_ALIASES[name][0]
                body.append(f'<text class="alias" x="{name_x + 8 * len(name) + 5}" y="{middle + 4.3:.1f}">({alias})</text>')
            y += block_gap
    height = y - block_gap + bottom
    grid = []
    for value in minor:
        grid.append(f'<line class="minor" x1="{x(value):.1f}" y1="{top}" x2="{x(value):.1f}" y2="{height - bottom + 6}"/>')
    for value in ticks:
        grid.append(f'<line class="grid" x1="{x(value):.1f}" y1="{top}" x2="{x(value):.1f}" y2="{height - bottom + 6}"/>')
        grid.append(
            f'<text class="axis" x="{x(value):.1f}" y="{height - 10}" text-anchor="middle">{value:,}×</text>'
        )
    style = (
        "text{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI','Noto Sans',Helvetica,Arial,sans-serif;"
        "font-size:12px;fill:#848d97}"
        ".name{font-family:ui-monospace,SFMono-Regular,'SF Mono',Menlo,Consolas,monospace;font-size:13px;"
        "font-weight:600;fill:#4493f8}"
        ".group{font-size:11px;font-weight:700;letter-spacing:.08em}"
        ".alias{font-size:11px}.ref{font-size:11.5px}.value{font-size:11px;font-weight:600}.axis{font-size:11px}"
        ".bar{fill:#2ea043}"
        ".grid{stroke:#8b949e;stroke-opacity:.35}.minor{stroke:#8b949e;stroke-opacity:.14}"
        ".title{font-size:12.5px}"
    )
    legend = (
        f'<text class="title" x="{name_x}" y="22">Speedup over the original command '
        "(log scale; each bar spans the benchmarks of that comparison)</text>"
    )
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height:.0f}" '
        f'viewBox="0 0 {width} {height:.0f}" role="img" aria-label="Speedup of each ctools command">'
        f"<style>{style}</style>{legend}{''.join(grid)}{''.join(body)}</svg>\n"
    )


def profile_write_chart(timings=None, out=None):
    """Regenerate the README chart from the published timings."""
    timings = timings or profile_PUBLISHED / "timings.csv"
    out = out or profile_CHART_FILE
    out.write_text(profile_chart_svg(profile_speedups(timings)), encoding="utf-8", newline="\n")
    return out


def profile_fuzzy_results():
    """Include the separate small-sample comparisons in the published speedup table."""
    manifest = profile_PUBLISHED / "manifest.json"
    if not manifest.exists():
        return ""
    fuzzy = json.loads(manifest.read_text(encoding="utf-8")).get("fuzzy_join")
    if not fuzzy:
        return ""
    seconds = {
        (row["task"], row["observations"], row["method"]): row["seconds"]
        for row in fuzzy["seconds"]
    }
    lines = [
        "", "## Fuzzy joins", "",
        "Observations are per dataset. See [timing details](../../commands/cfuzzyjoin.md#performance).",
        "",
        "| Stata command | ctools command | Observations | Stata (s) | ctools (s) | Speedup |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for task, ref in (("link", "reclink"), ("match", "matchit"), ("group", "strgroup")):
        for n in fuzzy["observations"]:
            original, candidate = (seconds[task, n, method] for method in ("ref", "c"))
            elapsed = f"{candidate:.3f}" if candidate else "< 0.001"
            ratio = f"{original / candidate:,.2f}×" if candidate else f"> {original * 1000:,.0f}×"
            lines.append(
                f"| `{ref}` | `cfuzzyjoin {task}` | {n:,} | {original:.3f} | {elapsed} | {ratio} |"
            )
    return "\n".join(lines) + "\n"


def profile_publish(directory, pairs):
    """Replace the selected pairs in the published timings; rewrite results.md and the chart."""
    published = profile_PUBLISHED / "timings.csv"
    header = "command,observations,method,seconds,rc,check_rc\n"
    keep = []
    if published.exists():
        with published.open(newline="") as source:
            # Rows of pairs no longer in the profile are dropped with the others replaced.
            keep = [
                line for line in source.read().splitlines()[1:]
                if line.split(",")[0] not in pairs and line.split(",")[0] in profile_COMMANDS
            ]
    with (directory / "timings.csv").open(newline="") as source:
        new = [line for line in source.read().splitlines()[1:] if line.split(",")[0] in pairs]
    order = list(profile_COMMANDS)
    lines = sorted(keep + new, key=lambda line: order.index(line.split(",")[0]))
    published.write_text(header + "\n".join(lines) + "\n", newline="\n")
    present = [pair for pair in profile_COMMANDS if any(line.split(",")[0] == pair for line in lines)]
    details, _ = profile_summarize(published, profile_SIZES, present)
    details = (
        "# Timings and speedups\n\n"
        "Speedup is the reference time divided by the ctools time. "
        "See the [workloads](../../performance/README.md) and [run settings](manifest.json).\n\n"
        + details + profile_fuzzy_results()
    )
    (profile_PUBLISHED / "results.md").write_text(details, encoding="utf-8", newline="\n")
    return profile_write_chart(published)

def profile_select(names):
    """The pairs that the given names stand for, in run order.

    A name is a ctools command (every comparison it is charted against), a
    Stata command as the chart labels it (all its cases) or one pair.
    """
    charted = {command: refs for _, commands in profile_CHART for command, refs in commands}
    for command, aliases in profile_ALIASES.items():
        for alias in aliases:
            charted[alias] = charted[command]
    selected, unknown, separate = set(), [], []
    for name in names:
        if name == "all":
            selected.update(profile_PAIRS)
            continue
        labels = charted.get(name, [name])
        found = {pair for pair, label in profile_COMMANDS.items() if label in labels}
        if not found and name in profile_COMMANDS:
            found = {name}
        if found:
            selected |= found
        elif name in charted or any(name in refs for refs in charted.values()):
            separate.append(name)
        else:
            unknown.append(name)
    if separate:
        raise ValueError(
            f"not timed by profiles.do: {', '.join(separate)}. Run benchmarks/cfuzzyjoin.do, "
            f"update {profile_OTHER.name}, then run chart-profile"
        )
    if unknown:
        raise ValueError(
            f"unknown name: {', '.join(unknown)}. Use a ctools command, a Stata command or a pair "
            f"({', '.join(profile_PAIRS)})"
        )
    return [pair for pair in profile_PAIRS if pair in selected]


def profile_best(files, pairs, sizes):
    """Smallest time per pair, size and method over the passes; every call must have passed."""
    best = {}
    for path in files:
        with path.open(newline="") as source:
            for row in csv.DictReader(source):
                if row["rc"] != "0" or row["check_rc"] != "0":
                    raise ValueError(f"failed command or check in {path}: {row}")
                key = (row["command"], int(row["observations"]), row["method"])
                if key not in best or float(row["seconds"]) < float(best[key]["seconds"]):
                    best[key] = row
    expected = {
        (pair, n, method) for pair in pairs for n in profile_sizes(pair, sizes) for method in ("ref", "c")
    }
    if best.keys() != expected:
        raise ValueError(f"unexpected/missing timings: {best.keys() ^ expected}")
    fields = ["command", "observations", "method", "seconds", "rc", "check_rc"]
    lines = [",".join(fields)]
    for pair in pairs:
        for n in profile_sizes(pair, sizes):
            for method in ("ref", "c"):
                lines.append(",".join(best[pair, n, method][k] for k in fields))
    return "\n".join(lines) + "\n"


# What profiles.do does before the timed sizes
profile_WARMUP = "each ctools command once on 10,000 observations, untimed"

# Fields that once described a whole run. Every comparison now records its own
# build and date in command_runs, so these would only mislead.
profile_SHARED = (
    "date", "warmups", "repetitions", "release", "plugin_protocol", "git_head_context",
    "source_identity", "source_tree_sha256", "files", "sessions",
)


def profile_build(build):
    """The release and ado/plugin protocol a build folder's ado-files state."""
    text = (build / "ctools.ado").read_text(encoding="utf-8")
    release = re.search(r"^\*! version (\S+)", text)
    protocol = re.search(r'local __ado_protocol "(\d+)"', text)
    return {
        "release": release[1] if release else "unknown",
        "plugin_protocol": int(protocol[1]) if protocol else None,
    }


def profile_revision(log):
    """The source commit the measured plugin names, or None for a plain `make`."""
    found = re.search(r"^ctools ado \S+; plugin \S+ \((\w+)\); protocol", log.read_text(errors="replace"), re.M)
    return found[1] if found and found[1] != "local" else None


def profile_record(pairs, passes, plugin, revision=None):
    """Note in the manifest when and with what these pairs were last measured."""
    path = profile_PUBLISHED / "manifest.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))

    def git(*arguments):
        return subprocess.run(
            ["git", *arguments], cwd=ROOT, capture_output=True, text=True, check=True
        ).stdout.strip()

    entry = {
        "date": datetime.date.today().isoformat(),
        **profile_build(plugin.parent),
        "repetitions": passes,
        "warmup": profile_WARMUP,
        # a build made with BUILD_REVISION names its commit; for any other, only
        # the state of the checkout is known
        **(
            {"source_revision": revision}
            if revision
            else {
                "git_head_context": git("rev-parse", "HEAD"),
                "uncommitted_changes": bool(git("status", "--porcelain", "--", "build", "src")),
            }
        ),
        "plugin": {"name": plugin.name, "sha256": hashlib.sha256(plugin.read_bytes()).hexdigest()},
        "platform": platform.platform(),
    }
    runs = manifest.setdefault("command_runs", {})
    # Comparisons no longer in the profile have no published rows left.
    for pair in [pair for pair in runs if pair not in profile_COMMANDS]:
        del runs[pair]
    for name in profile_SHARED:
        manifest.pop(name, None)
    manifest["observation_limits"] = dict(profile_LIMITS)
    for pair in pairs:
        manifest.get("comparisons_not_measured", {}).pop(pair, None)
        runs[pair] = {
            **entry,
            "observations": profile_sizes(pair, profile_SIZES),
        }
    manifest["result_files"] = {
        name: {"sha256": hashlib.sha256((profile_PUBLISHED / name).read_bytes()).hexdigest()}
        for name in ("timings.csv", "results.md")
    }
    path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n")


def profile_refresh_main(argv=None):
    """Time some comparisons again and update only their entries in the published results and chart."""
    parser = argparse.ArgumentParser(prog="bench.py refresh-profile", description=profile_refresh_main.__doc__)
    parser.add_argument("names", nargs="+", help="ctools commands, Stata commands, pairs or all profile cases (all)")
    parser.add_argument("--passes", type=int, default=2, help="sessions per size; the smallest time is kept")
    parser.add_argument("--build", type=Path, help="folder with the plugin and ado files to measure (default: build/)")
    parser.add_argument("--processors", type=int, default=4, help="Stata/MP processors")
    parser.add_argument("--sizes", type=int, nargs="+", help="smoke test at other sizes; publishes nothing")
    parser.add_argument("--output", type=Path, help="run folder (default: temp/benchmarks/<time>)")
    parser.add_argument("--dry-run", action="store_true", help="list what would run")
    args = parser.parse_args(argv)
    if args.passes < 1:
        parser.error("--passes must be at least 1")
    try:
        pairs = profile_select(args.names)
    except ValueError as error:
        parser.error(str(error))
    sizes = tuple(args.sizes or profile_SIZES)
    publish = sizes == profile_SIZES
    build = (args.build or ROOT / "build").resolve()
    system = {"Windows": "windows", "Linux": "linux"}.get(platform.system())
    if system is None:
        system = "mac_arm" if platform.machine() == "arm64" else "mac_x86"
    plugin = build / f"ctools_{system}.plugin"
    print("comparisons:", " ".join(pairs))
    print("sizes:", " ".join(f"{n:,}" for n in sizes), f"x {args.passes} passes")
    print("plugin:", plugin)
    if args.dry_run:
        return
    if not plugin.is_file():
        parser.error(f"missing {plugin}; build it first")
    built = plugin.stat().st_mtime
    newer = [f for f in (ROOT / "src").rglob("*.[ch]") if f.stat().st_mtime > built]
    if args.build is None and newer:
        print(f"WARNING: {len(newer)} files in src/ are newer than the plugin; rebuild it to measure them")
    if os.name == "nt" and not os.environ.get("CTOOLS_STATA_EXECUTABLE"):
        parser.error("set CTOOLS_STATA_EXECUTABLE to the Stata executable")
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    out = (args.output or ROOT / "temp/benchmarks" / stamp).resolve()
    if args.build:
        os.environ["CTOOLS_TEST_PLUGIN_DIR"] = build.as_posix()
    out.mkdir(parents=True, exist_ok=True)
    workload = write_workload("profile_readme", out / "workload.do")
    files = []
    for number in range(1, args.passes + 1):
        for size in sizes:
            run = [pair for pair in pairs if profile_sizes(pair, [size])]
            if not run:
                continue
            folder = out / f"pass{number}_{size}"
            folder.mkdir(exist_ok=True)
            print(f"{datetime.datetime.now():%H:%M:%S} pass {number}, {size:,} observations", flush=True)
            run_do(
                workload,
                folder / "workload.log",
                args=(folder.as_posix(), size, args.processors, " ".join(run)),
                markers=("PROFILE_COMPLETE",),
            )
            files.append(folder / "timings.csv")
    (out / "timings.csv").write_text(profile_best(files, pairs, sizes), newline="\n")
    details, ranges = profile_summarize(out / "timings.csv", sizes, pairs)
    (out / "results.md").write_text(details, encoding="utf-8")
    sys.stdout.buffer.write(details.encode("utf-8"))
    sys.stdout.flush()
    if not publish:
        print(f"other sizes than the README's: nothing published; results in {out}")
        return
    if "—" in ranges.values():
        parser.error("a comparison has an unusable timing; nothing published")
    published = profile_PUBLISHED / "timings.csv"
    before = profile_speedups(published)
    profile_publish(out, pairs)
    profile_record(pairs, args.passes, plugin, profile_revision(files[0].parent / "workload.log"))
    after = profile_speedups(published)

    def text(found, label):
        value = profile_range_text(*found[label][:2]) if label in found else "new"
        return value.replace("×", "x").replace("–", "-")

    for label in dict.fromkeys(profile_COMMANDS[pair] for pair in pairs):
        hidden = " (not charted)" if label in profile_CHART_HIDDEN else ""
        print(f"{label:16} {text(before, label):>12} -> {text(after, label)}{hidden}")
    print(f"updated {profile_PUBLISHED}; run logs in {out}")


def profile_chart_main(argv=None):
    parser = argparse.ArgumentParser(description="Regenerate the README speedup chart")
    parser.add_argument("--timings", type=Path, help="timings.csv (default: the published one)")
    parser.add_argument("--output", type=Path, help="SVG file (default: the published chart)")
    args = parser.parse_args(argv)
    print(f"wrote {profile_write_chart(args.timings, args.output)}")


def profile_main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", type=Path, help="directory containing profile.log and timings.csv"
    )
    parser.add_argument(
        "--sizes", nargs="+", type=int, default=profile_SIZES, help="override only for smoke tests"
    )
    parser.add_argument(
        "--publish",
        action="store_true",
        help="replace these pairs in docs/benchmarks/readme_profile and regenerate the README chart",
    )
    parser.add_argument(
        "--pairs",
        nargs="+",
        choices=profile_COMMANDS,
        help="Summarize only the specified profiler pairs",
    )
    args = parser.parse_args(argv)
    log = (args.directory / "profile.log").read_text()
    if not re.search(r"^PROFILE_COMPLETE$", log, re.MULTILINE) or not re.search(
        r"^PROFILE_EXIT rc=0$", log, re.MULTILINE
    ):
        parser.error("profile did not finish successfully; see profile.log")
    if args.publish and tuple(args.sizes) != profile_SIZES:
        parser.error("README publication requires the full 1M/10M/25M run")
    try:
        details, ranges = profile_summarize(args.directory / "timings.csv", args.sizes, args.pairs)
    except (ValueError, KeyError) as error:
        parser.error(str(error))
    (args.directory / "results.md").write_text(details)
    for command, speedup in ranges.items():
        print(f"{command:14} {speedup}")
    if args.publish:
        if "—" in ranges.values():
            parser.error("a selected pair failed; nothing published")
        print(f"wrote {profile_publish(args.directory, list(ranges))}")


hdfe_OUT = ROOT / "temp/hdfe_datasets"
hdfe_DOC = ROOT / "docs/performance/HDFE_DATASETS.md"
hdfe_EVIDENCE = ROOT / "docs/benchmarks"
hdfe_MARKER = "HDFE_DATASETS_COMPLETE"
# Order of https://www.scorreia.com/data/hdfe/index.html.
hdfe_DATASETS = [
    "credit2",
    "credit",
    "soccer",
    "synthetic-complete",
    "synthetic-uniform-easy",
    "synthetic-uniform-hard",
    "synthetic-uniform-harder",
    "synthetic-assortative",
    "synthetic-zigzag",
    "enron",
    "github",
    "patents",
    "workers",
    "schools",
    "directors",
]
hdfe_LABELS = {
    "specification": "Specification",
    "settings": "Tested settings",
    "n_full": "Rows",
    "n": "N used",
    "singletons": "Singletons dropped",
    "groups": "Mobility groups",
    "df_a": "Absorbed df",
    "df_a_reghdfe": "Absorbed df, reghdfe",
    "df_a_creghdfe": "Absorbed df, creghdfe",
    "iterations": "reghdfe iterations",
    "sf_b": "Digits, b",
    "sf_v": "Digits, V",
    "sf_stats": "Digits, fit",
    "sf_v_default": "Digits, V (default settings)",
    "t_reghdfe": "reghdfe (s)",
    "t_creghdfe": "creghdfe (s)",
    "result": "Result",
}
hdfe_TEXT = ("specification", "settings", "result")


def hdfe_read(name):
    with open(hdfe_OUT / (name + ".csv"), newline="") as handle:
        rows = list(csv.DictReader(handle))
    return sorted(
        rows, key=lambda row: hdfe_DATASETS.index(row["dataset"])
    )  # stable: keeps run order


def hdfe_cases(results):
    """One entry per specification: its default-settings run and the run the test asserts."""
    found = {}
    for row in results:
        key = (row["section"], row["dataset"], row["varlist"], row["absorb"], row["vce"])
        case = found.setdefault(key, {"default": row})
        case["tested"] = row  # the converged run, when there is one, follows the default run
    return list(found.values())


def hdfe_number(value, decimals=None):
    if value in ("", "."):
        return ""
    return f"{round(float(value)):,}" if decimals is None else f"{float(value):.{decimals}f}"


def hdfe_result(row):
    if row["status"] != "fail":
        return row["status"]
    return "fail: absorbed df" if "df_a:" in row["differences"] else "fail"


def hdfe_cell(case, column):
    default, tested = case["default"], case["tested"]
    if column == "specification":
        regressors = "" if tested["varlist"] == "y x1 x2" else tested["varlist"] + ", "
        vce = f" vce({tested['vce']})" if tested["vce"] else ""
        return f"`{regressors}absorb({tested['absorb']}){vce}`"
    if column == "settings":
        return tested["settings"]
    if column == "result":
        return hdfe_result(tested)
    if column == "sf_v_default":
        return hdfe_number(default["sf_v"], 1)
    if column.startswith("sf_"):
        return hdfe_number(tested[column], 1)
    if column.startswith("t_"):  # timings always describe the default-settings run
        return hdfe_number(default[column], 2) or "—"
    return hdfe_number(tested["df_a" if column == "df_a_reghdfe" else column])


def hdfe_table(header, rows, text=()):
    align = ["---" if index == 0 or index in text else "---:" for index in range(len(header))]
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join(align) + "|"]
    return "\n".join(lines + ["| " + " | ".join(row) + " |" for row in rows])


def hdfe_section(found, name, columns):
    rows = [
        [case["tested"]["dataset"]] + [hdfe_cell(case, column) for column in columns]
        for case in found
        if case["tested"]["section"] == name
    ]
    text = [index + 1 for index, column in enumerate(columns) if column in hdfe_TEXT]
    return hdfe_table(["Dataset"] + [hdfe_LABELS[column] for column in columns], rows, text)


def hdfe_environment(log):
    stata = dict(re.findall(r"^HDFE_ENV (\w+)=\s*(.*)$", log, re.MULTILINE))
    mac = platform.system() == "Darwin"
    # The plugin Stata actually loaded, as the suite reported it.
    plugin = ROOT / stata.get("plugin", "build/missing")
    published = plugin.resolve().parent == (ROOT / "build").resolve()
    source = f"`build/{plugin.name}`" if published else f"`{plugin.name}` built outside `build/`"

    def shell(*command):
        try:
            return subprocess.run(
                command, cwd=ROOT, capture_output=True, text=True, check=True
            ).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return "unknown"

    cpu = shell("sysctl", "-n", "machdep.cpu.brand_string") if mac else platform.processor()
    # A build made with BUILD_REVISION names its source; a plain `make` says
    # "local", and then only the checkout's state can be recorded.
    revision = stata.get("revision", "unknown")[:8]
    if revision in ("unknown", "local"):
        revision = shell("git", "rev-parse", "--short", "HEAD")
        if revision != "unknown" and shell("git", "status", "--porcelain", "--untracked-files=no"):
            revision += " with uncommitted changes"
    digest = hashlib.sha256(plugin.read_bytes()).hexdigest() if plugin.exists() else "unknown"
    version = lambda name: stata.get(name, "unknown").removeprefix("*! ")
    return "\n".join(
        [
            f"- Run date: {stata.get('date', 'unknown')}",
            (
                f"- Machine: {cpu}, {os.cpu_count()} logical cores, {platform.system()} {platform.release()} "
                f"({platform.machine()})"
            ),
            f"- Stata: {stata.get('stata', 'unknown')}, licensed for {stata.get('processors', '?')} processors",
            f"- Reference: reghdfe `{version('reghdfe')}`, ftools `{version('ftools')}`",
            f"- ctools: creghdfe `{version('creghdfe')}`, source revision {revision}",
            f"- Plugin: {source}, SHA-256 `{digest}`, default thread count",
        ]
    )


def hdfe_blocks(log):
    results, oracle = hdfe_read("results"), hdfe_read("oracle")
    found = hdfe_cases(results)
    tested = [case["tested"] for case in found]
    summary = re.search(r"^\s+Passed: (\d+)\n\s+Failed: (\d+)", log, re.MULTILINE)
    passed, failed = summary.groups() if summary else ("?", "?")
    by_status = lambda status: sum(row["status"] == status for row in tested)
    absorbed = sum(hdfe_result(row) == "fail: absorbed df" for row in tested)
    default = [case["default"] for case in found]
    seconds = lambda column: sum(
        float(row[column]) for row in default if row[column] not in ("", ".")
    )
    least = lambda rows, column: min(
        float(row[column]) for row in rows if row[column] not in ("", ".")
    )
    passes = re.findall(r"^HDFE_ENV passes= (\d+)$", log, re.MULTILINE)
    timing = f"the smallest of {passes[-1]} runs" if passes and passes[-1] != "1" else "one run each"
    passing = [row for row in tested if row["status"] == "pass"]
    on_absorbed = f" ({absorbed} of them on absorbed degrees of freedom)" if absorbed else ""
    exact = hdfe_table(
        [
            "Dataset",
            "Specification",
            "Run",
            "Residual df",
            "Exact residual df",
            "Digits, b",
            "Digits, V",
            "Digits, RSS",
            "Result",
        ],
        [
            [
                row["dataset"],
                f"`{row['varlist']}, absorb({row['absorb']})`",
                f"`{row['run'].strip()}`",
                hdfe_number(row["df_r"]),
                hdfe_number(row["df_r_exact"]),
                hdfe_number(row["sf_b"], 1),
                hdfe_number(row["sf_v"], 1),
                hdfe_number(row["sf_rss"], 1),
                row["status"],
            ]
            for row in oracle
        ],
        text=(1, 2, 8),
    )
    return {
        "environment": hdfe_environment(log),
        "totals": "\n".join(
            [
                f"- Checks: {passed} passed, {failed} failed.",
                (
                    f"- Regression comparisons: {len(tested)} specifications, {by_status('pass')} pass, "
                    f"{by_status('fail')} fail{on_absorbed}, {by_status('error')} errors."
                ),
                (
                    f"- Smallest agreement: coefficients {least(default, 'sf_b'):.1f} digits over every "
                    f"default-settings run; among the passing comparisons, covariance "
                    f"{least(passing, 'sf_v'):.1f} digits and fit statistics {least(passing, 'sf_stats'):.1f} digits."
                ),
                (
                    f"- Default-settings wall clock over those {len(default)} specifications, {timing}: "
                    f"reghdfe {seconds('t_reghdfe'):.1f} s, creghdfe {seconds('t_creghdfe'):.1f} s."
                    if seconds("t_reghdfe")
                    else "- Times: left out, because the run shared the machine with other work."
                ),
            ]
        ),
        "oneway": hdfe_section(
            found,
            "oneway",
            [
                "specification",
                "n",
                "singletons",
                "df_a",
                "sf_b",
                "sf_v",
                "sf_stats",
                "t_reghdfe",
                "t_creghdfe",
                "result",
            ],
        ),
        "twoway": hdfe_section(
            found,
            "twoway",
            [
                "n_full",
                "singletons",
                "n",
                "df_a",
                "groups",
                "iterations",
                "sf_b",
                "sf_v",
                "sf_stats",
                "t_reghdfe",
                "t_creghdfe",
                "result",
            ],
        ),
        "vce": hdfe_section(
            found,
            "vce",
            [
                "specification",
                "df_a_reghdfe",
                "df_a_creghdfe",
                "sf_v_default",
                "sf_b",
                "sf_v",
                "t_reghdfe",
                "t_creghdfe",
                "result",
            ],
        ),
        "regroup": hdfe_section(
            found,
            "regroup",
            [
                "specification",
                "n",
                "singletons",
                "df_a",
                "groups",
                "sf_b",
                "sf_v",
                "sf_stats",
                "t_reghdfe",
                "t_creghdfe",
                "result",
            ],
        ),
        "multiway": hdfe_section(
            found,
            "multiway",
            [
                "specification",
                "settings",
                "n",
                "df_a_reghdfe",
                "df_a_creghdfe",
                "sf_b",
                "sf_v",
                "t_reghdfe",
                "t_creghdfe",
                "result",
            ],
        ),
        "oracle": exact,
    }


def hdfe_keep_smallest(earlier):
    """Give each regression of the last run its smallest seconds over the passes so far."""
    path = hdfe_OUT / "results.csv"
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
    seconds = [column for column in reader.fieldnames if column.startswith("t_")]
    if earlier:
        same = lambda a, b: all(a[k] == b[k] for k in ("section", "dataset", "absorb", "vce", "settings"))
        if len(earlier) != len(rows) or not all(map(same, earlier, rows)):
            raise SystemExit("The passes ran different regressions; their times cannot be combined")
        for row, before in zip(rows, earlier):
            for column in seconds:
                times = [float(r[column]) for r in (row, before) if r[column] not in ("", ".")]
                row[column] = f"{min(times):g}" if times else row[column]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, reader.fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return rows


def hdfe_drop_timings():
    """Blank the seconds of the last run: it did not have the machine to itself."""
    path = hdfe_OUT / "results.csv"
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        rows = [{k: "" if k.startswith("t_") else v for k, v in row.items()} for row in reader]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, reader.fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def hdfe_write_doc(log):
    text = hdfe_DOC.read_text()
    for name, body in hdfe_blocks(log).items():
        begin, end = f"<!-- BEGIN GENERATED: {name} -->\n", f"<!-- END GENERATED: {name} -->"
        if text.count(begin) != 1 or text.count(end) != 1:
            raise ValueError(f"{hdfe_DOC.name}: missing generated block {name}")
        head, rest = text.split(begin)
        text = head + begin + body + "\n" + end + rest.split(end)[1]
    hdfe_DOC.write_text(text)
    for name in ("results", "oracle"):
        shutil.copyfile(hdfe_OUT / (name + ".csv"), hdfe_EVIDENCE / f"hdfe_datasets_{name}.csv")


def hdfe_main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write-doc", action="store_true", help="regenerate the tables in " + hdfe_DOC.name
    )
    parser.add_argument(
        "--render-only",
        action="store_true",
        help="regenerate the tables from the last run without starting Stata",
    )
    parser.add_argument(
        "--no-timings",
        action="store_true",
        help="with --write-doc or --render-only, leave out the seconds (other work was running)",
    )
    parser.add_argument(
        "--build-dir",
        type=Path,
        help="test the plugin and ado files in this directory instead of build/",
    )
    parser.add_argument(
        "--passes",
        type=int,
        default=1,
        help="run everything this many times and keep each regression's smallest time",
    )
    args = parser.parse_args(argv)
    log = hdfe_OUT / "validation.log"
    if args.render_only:
        if args.no_timings:
            hdfe_drop_timings()
        hdfe_write_doc(log.read_text(errors="replace"))
        return
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/fetch_test_data.py"),
            "--collection",
            "hdfe",
            "--check-only",
        ],
        cwd=ROOT,
        check=True,
    )
    hdfe_OUT.mkdir(parents=True, exist_ok=True)
    failure, timed = None, []
    build = [args.build_dir.resolve()] if args.build_dir else []
    for number in range(1, args.passes + 1):
        for name in ("results", "oracle"):  # tables are written only by a run that reaches the end
            (hdfe_OUT / (name + ".csv")).unlink(missing_ok=True)
        try:
            run_do(
                write_workload("hdfe_datasets", hdfe_OUT / "workload.do"),
                log,
                [hdfe_OUT, *build],
                [hdfe_MARKER],
            )
        except (ValueError, subprocess.CalledProcessError) as error:
            failure = error
            break
        timed = hdfe_keep_smallest(timed)
        with open(log, "a") as handle:
            handle.write(f"HDFE_ENV passes= {number}\n")
        print(f"pass {number} of {args.passes} finished", flush=True)
    # Failed comparisons still leave complete tables, and those are what the document must show.
    if args.write_doc and (hdfe_OUT / "results.csv").exists():
        if args.no_timings:
            hdfe_drop_timings()
        hdfe_write_doc(log.read_text(errors="replace"))
    if failure:
        raise SystemExit(f"HDFE dataset validation failed: {failure}; see {log}")
    print(f"HDFE dataset validation passed. Log: {log}")
