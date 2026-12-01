"""Compare frozen builds on numerical command paths without publishing charts.

By default each build gets a fresh Stata process in balanced AB/BA rounds.
The paired-session mode alternates isolated ado entry points in one process
and verifies the expected old/new boundary differences before timing.
Identical data, one warm-up per case, and complete-command timings exclude
input generation, frame copies, sorting for the sorted case, and cleanup.
Existing README benchmark artifacts are never changed.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import platform
import random
import re
import statistics
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tests.harness.stata import quote, run_do  # noqa: E402


CASES = {
    "collapse_mean": "ccollapse (mean) x, by(gs)",
    "collapse_median": "ccollapse (median) x, by(gs)",
    "collapse_weighted_groups": "ccollapse (p25) q1=x (median) q2=x (p75) q3=x [aw=w], by(gs)",
    "collapse_weighted_large": "ccollapse (p25) q1=x (median) q2=x (p75) q3=x [aw=w]",
    "rangestat_mean": "crangestat (mean) y=x, interval(t -10 10)",
    "rangestat_weighted_groups": "crangestat (p25) q1=x (median) q2=x (p75) q3=x [aw=w], interval(k 0 0) by(gs)",
    "rangestat_weighted_rolling": "crangestat (median) y=x [aw=w], interval(t -10 10)",
    "winsor_unweighted": "cwinsor x, cuts(1 99) generate(y)",
    "winsor_weighted_groups": "cwinsor x [aw=w], cuts(1 99) by(gs) generate(y)",
    "winsor_weighted_large": "cwinsor x [aw=w], cuts(1 99) generate(y)",
    "egen_mean": "cegen double y = mean(x)",
    "egen_median_groups": "cegen double y = median(x), by(gs)",
    "egen_mdev_single": "cegen double y = mdev(x)",
    "egen_mdev_sorted": "cegen double y = mdev(x), by(gs)",
    "egen_mdev_interleaved": "cegen double y = mdev(x), by(g)",
    "egen_result_qualifier": "cegen double y = mean(x) if x < r(mean)",
}


def source(build, rows, reps, threads, selected, round_number):
    helpers = build.parent / "src/ado"
    if not helpers.is_dir():
        helpers = ROOT / "src/ado"
    lines = ["clear all", "set more off", "set linesize 255", "set processors 4",
             "adopath ++ " + quote(helpers.as_posix()),
             "adopath ++ " + quote(build.as_posix()), "set seed 20261201",
             f"set obs {rows}", "generate double x = rnormal()",
             "generate double w = .5 + runiform()", "generate long t = _n",
             "generate byte k = 0", "generate long gs = ceil(_n/20)",
             "generate long g = 1 + floor(runiform()*(_N/20))",
             "frame rename default base", "quietly _ctools_clock warm"]
    order = list(selected)
    random.Random(20261201 + round_number).shuffle(order)
    for name in order:
        command = CASES[name]
        command += (" " if "," in command else ", ") + f"threads({threads})"
        lines += [f"forvalues rep=0/{reps} {{", "    frame copy base __timed",
                  "    frame change __timed"]
        if name == "egen_mdev_sorted":
            lines.append("    quietly sort gs")
        if name == "egen_result_qualifier":
            lines.append("    quietly summarize x, meanonly")
        lines += ["    quietly _ctools_clock t0", "    quietly " + command,
                  "    quietly _ctools_clock t1",
                  f'    if `rep\' > 0 di "TIMING {name} `rep\' " %16.9f (`t1\'-`t0\')',
                  "    frame change base", "    frame drop __timed", "}"]
    lines += ['di "NUMERIC_PATHS_COMPLETE"']
    return "\n".join(lines) + "\n"


def paired_source(builds, out, rows, reps, threads, selected, round_number):
    """Separate ado namespaces let both frozen plugins coexist. Only the
    public program name changes; each ado's private helpers keep their scope.
    Verify the known numerical differences before trusting any timings.
    """
    aliases = out / "aliases"
    aliases.mkdir(exist_ok=True)
    for engine, build in builds.items():
        for command in ("ccollapse", "crangestat", "cwinsor", "cegen"):
            alias = f"numeric_{engine}_{command}"
            text = (build / (command + ".ado")).read_text(encoding="utf-8")
            text, count = re.subn(r"(program define )" + command + r"\b",
                                  r"\g<1>" + alias, text, count=1)
            if count != 1:
                raise ValueError("Cannot isolate ado entry point: " + command)
            (aliases / (alias + ".ado")).write_text(text, encoding="utf-8")
    lines = source(builds["before"], rows, 0, threads, [], round_number).splitlines()[:-1]
    lines += ["adopath ++ " + quote(aliases.as_posix()), "frame create __verify",
              "frame change __verify"]
    for engine in ("before", "after", "before", "after"):
        lines += ["adopath ++ " + quote(builds[engine].as_posix())]
        for command in ("ccollapse", "crangestat", "cwinsor", "cegen"):
            alias = f"numeric_{engine}_{command}"
            lines += ["clear", "set obs 4", "generate double x = 8e307"] if command == "cegen" else [
                "clear", "set obs 2", "generate double x = 10*(_n-1)",
                "generate float w = 1 + (_n==2)*2^(-23)", "generate byte k = 0"]
            call = {"ccollapse": "(median) x [aw=w]", "crangestat": "(median) y=x [aw=w], interval(k 0 0)",
                    "cwinsor": "x [aw=w], cuts(50 50) generate(y)", "cegen": "double y = mdev(x)"}[command]
            lines.append("quietly " + alias + " " + call)
            if command == "cegen":
                lines.append("assert missing(y)" if engine == "before" else "assert y==0")
            else:
                target = "x" if command == "ccollapse" else "y"
                lines.append(f"assert {target}==" + ("10" if engine == "before" else "5"))
    lines += ["frame change base", "frame drop __verify", 'di "PAIRED_PLUGINS_VERIFIED"']
    order = list(selected)
    random.Random(20261201 + round_number).shuffle(order)
    for case in order:
        command, tail = CASES[case].split(" ", 1)
        tail += (" " if "," in tail else ", ") + f"threads({threads})"
        lines += [f"forvalues rep=0/{reps} {{", '    local engines "before after"',
                  f'    if mod(`rep\'+{round_number},2) local engines "after before"',
                  "    foreach engine of local engines {",
                  '        if "`engine\'"=="before" quietly adopath ++ ' + quote(builds["before"].as_posix()),
                  "        else quietly adopath ++ " + quote(builds["after"].as_posix()),
                  "        frame copy base __timed", "        frame change __timed"]
        if case == "egen_mdev_sorted":
            lines.append("        quietly sort gs")
        if case == "egen_result_qualifier":
            lines.append("        quietly summarize x, meanonly")
        lines += ["        quietly _ctools_clock t0",
                  f"        quietly numeric_`engine'_{command} {tail}",
                  "        quietly _ctools_clock t1",
                  f'        if `rep\' > 0 di "TIMING {case} `engine\' `rep\' " %16.9f (`t1\'-`t0\')',
                  "        frame change base", "        frame drop __timed", "    }", "}"]
    lines.append('di "NUMERIC_PATHS_COMPLETE"')
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--after", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--rows", type=int, default=1000000)
    parser.add_argument("--reps", type=int, default=7)
    parser.add_argument("--rounds", type=int, default=2)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--case-pairs", action="store_true",
                        help="run each case in its own balanced build pairs to limit contention drift")
    parser.add_argument("--paired-session", action="store_true",
                        help="alternate isolated before/after ado entry points within each Stata session")
    parser.add_argument("--only", nargs="+", choices=sorted(CASES))
    args = parser.parse_args()
    if min(args.rows, args.reps, args.rounds, args.threads) < 1:
        parser.error("rows, reps, rounds, and threads must be positive")
    selected = args.only or list(CASES)
    builds = {name: getattr(args, name).resolve() for name in ("before", "after")}
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    mac = "arm" if platform.machine().lower() in ("arm64", "aarch64") else "x86"
    plugin_names = {"win32": "ctools_windows.plugin", "darwin": f"ctools_mac_{mac}.plugin"}
    plugin = plugin_names.get(sys.platform, "ctools_linux.plugin")
    metadata = {"rows": args.rows, "reps": args.reps, "rounds": args.rounds,
                "threads": args.threads, "case_pairs": args.case_pairs, "paired_session": args.paired_session,
                "cases": {k: CASES[k] for k in selected},
                "builds": {k: str(v) for k, v in builds.items()},
                "plugin_sha256": {k: hashlib.sha256((v / plugin).read_bytes()).hexdigest()
                                  for k, v in builds.items()}}
    (out / "manifest.json").write_text(json.dumps(metadata, indent=2))
    records = []
    batches = [[case] for case in selected] if args.case_pairs else [selected]
    jobs = [(batch, round_number) for batch in batches for round_number in range(args.rounds)]
    for batch, round_number in jobs:
        order = ("before", "after") if round_number % 2 == 0 else ("after", "before")
        if args.paired_session:
            order = ("paired",)
        for name in order:
            prefix = batch[0] + "_" if args.case_pairs else ""
            stem = prefix + f"round_{round_number + 1}_{name}"
            driver = out / (stem + ".do")
            code = paired_source(builds, out, args.rows, args.reps, args.threads, batch, round_number) if args.paired_session else source(
                builds[name], args.rows, args.reps, args.threads, batch, round_number)
            driver.write_text(code)
            log = run_do(driver, out / (stem + ".log"), markers=("NUMERIC_PATHS_COMPLETE",))
            if args.paired_session:
                if "PAIRED_PLUGINS_VERIFIED" not in log.splitlines():
                    raise ValueError("Unverified plugin pair")
                matches = re.findall(r"^TIMING (\S+) (before|after) (\d+)\s+([\d.]+)$", log, re.M)
            else:
                matches = [(case, name, rep, seconds) for case, rep, seconds in
                           re.findall(r"^TIMING (\S+) (\d+)\s+([\d.]+)$", log, re.M)]
            if len(matches) != len(batch) * args.reps * (2 if args.paired_session else 1):
                raise ValueError("Incomplete timing records: " + stem)
            records += [(case, engine, round_number + 1, int(rep), float(seconds))
                        for case, engine, rep, seconds in matches]
            with (out / "raw.csv").open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["case", "build", "round", "rep", "seconds"])
                writer.writerows(records)
            print("Completed " + stem, flush=True)
    with (out / "summary.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["case", "before_median_s", "after_median_s", "change_percent",
                         "before_min_s", "before_max_s", "after_min_s", "after_max_s"])
        for case in selected:
            a, b = ([r[4] for r in records if r[0] == case and r[1] == build]
                    for build in ("before", "after"))
            before, after = statistics.median(a), statistics.median(b)
            change = 100 * (after / before - 1)
            writer.writerow([case, before, after, change, min(a), max(a), min(b), max(b)])
            print(f"{case}: {before:.6f}s -> {after:.6f}s ({change:+.1f}%)", flush=True)


if __name__ == "__main__":
    main()
