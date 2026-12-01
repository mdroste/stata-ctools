"""Before/after cegen experiments against two frozen builds; never publishes charts.

Runs each scenario in baseline/candidate/candidate/baseline order, with identical
seeded inputs and reversed build order in the second round. Each case is warmed,
then timed five times normally and profiled separately twice by default.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys
import threading
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from benchmarks.cegen_investigation import PROGRAM, quoted, summarize
from tests.harness.stata import run_do


def scenarios():
    result = {}

    def row(name, n, widths, functions, controls=()):
        jobs = []
        for width in widths:
            for fn in functions:
                opt = "p(90)" if fn == "rowpctile" else ""
                jobs.append((f"{fn}_{width}", f"{fn}(y1-y{width})", opt, "", 16))
        for width in controls:
            jobs.append((f"rowmedian_{width}", f"rowmedian(y1-y{width})", "", "", 1))
        result[name] = dict(n=n, width=max(widths), jobs=jobs)

    row("short_rows", 4096, (4, 32, 128, 512), ("rowmedian", "rowmean", "rowsd"))
    row("rows_100k", 100000, (4, 32, 128, 512),
        ("rowmedian", "rowpctile", "rowmean", "rowsd", "rowtotal", "rowfirst"), (128, 512))
    row("rows_1m", 1000000, (4,), ("rowmedian", "rowmean", "rowsd"))
    result["threshold"] = dict(n=200000, width=512, jobs=[
        (f"rowmedian_{w}_{n}", f"rowmedian(y1-y{w})", "", f"in 1/{n}", 16)
        for w in (128, 512) for n in (199999, 200000)])
    for name, n in (("cut_100k", 100000), ("cut_1m", 1000000), ("cut_10m", 10000000)):
        jobs = [(f"cut{q}", "cut(x)", f"group({q})", "", 16) for q in (2, 10, 100, 1000)]
        jobs += [("cut1000", "cut(x)", "group(1000)", "", 1)]
        if n == 1000000:
            jobs += [("cut1000_ties", "cut(tied)", "group(1000)", "", 16),
                     ("cut1000_uniform", "cut(uniform)", "group(1000)", "", 16),
                     ("cut_at", "cut(x)", "at(-10 -1 0 1 10)", "", 16),
                     ("xtile1000", "xtile(x)", "nquantiles(1000)", "", 16)]
        result[name] = dict(n=n, width=0, jobs=jobs)
    return result


def other_workers():
    """Windows batch Stata/compilers, excluding this runner's Stata child."""
    query = ("Get-CimInstance Win32_Process | Where-Object { "
             "($_.Name -eq 'StataMP-64.exe' -and $_.CommandLine -match '/e do') "
             "-or $_.Name -in @('cc1.exe','lto1.exe','gcc.exe','make.exe') } | "
             "Select-Object ProcessId,ParentProcessId,Name | ConvertTo-Json -Compress")
    text = subprocess.check_output(["powershell", "-NoProfile", "-Command", query],
                                   text=True, creationflags=subprocess.CREATE_NO_WINDOW)
    rows = json.loads(text) if text.strip() else []
    if isinstance(rows, dict):
        rows = [rows]
    return [r for r in rows if r["ParentProcessId"] != os.getpid()]


def run(args, name, spec, version, round_no, attempt=1):
    build = getattr(args, version).resolve()
    suffix = f"_attempt{attempt}" if args.wait_idle else ""
    out = args.output / name / f"{version}_{round_no}{suffix}"
    out.mkdir(parents=True, exist_ok=True)
    manifest = dict(scenario=name, version=version, round=round_no, **spec,
                    build=str(build), reps=args.reps, profiles=args.profiles,
                    sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                            for p in sorted(build.iterdir()) if p.suffix in (".ado", ".plugin")})
    if args.resume and (out / "summary.csv").exists():
        previous = json.loads((out / "manifest.json").read_text())
        expected = json.loads(json.dumps(manifest))
        for key in expected.keys() - {"build"}:
            if previous.get(key) != expected[key]:
                raise ValueError(f"Cannot resume {out}: changed {key}")
        if previous.get("interference"):
            return run(args, name, spec, version, round_no, attempt + 1)
        return
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
    lines = ["clear all", "set more off", "set linesize 255", "set processors 4",
             f"adopath ++ {quoted(build.as_posix())}", "set seed 20261201",
             'di "ENV version=`c(stata_version)\' processors=`c(processors)\' maxprocessors=`c(processors_max)\'"',
             "which cegen", "which egen", f"set obs {spec['n']}"]
    if spec["width"]:
        lines += [f"forvalues j=1/{spec['width']} {{",
                  "gen double y`j' = cond(runiform()<.05, ., rnormal())", "}"]
    else:
        lines += ["gen double x = cond(runiform()<.05, ., rnormal())",
                  "gen double tied = cond(mod(_n,20)==0, ., mod(_n,3))",
                  "gen double uniform = cond(mod(_n,20)==0, ., runiform())"]
    lines += [PROGRAM, "quietly _ctools_clock warm"]
    jobs = list(spec["jobs"])
    random.Random(20261201 + round_no).shuffle(jobs)
    for case, expr, options, qualifier, threads in jobs:
        fields = (case, "cegen", expr, options, qualifier, "float", threads,
                  args.reps, args.profiles, 0)
        lines += ["_investigate " + " ".join(quoted(f) for f in fields)]
    lines += ['di "CEGEN_INVESTIGATION_COMPLETE"']
    workload = out / "workload.do"
    workload.write_text("\n".join(lines) + "\n")
    interference, stopped = [], threading.Event()
    def monitor():
        while not stopped.is_set():
            try:
                workers = other_workers()
                if workers:
                    interference.append(dict(time=time.time(), workers=workers))
            except Exception as error:
                interference.append(dict(time=time.time(), error=str(error)))
            stopped.wait(2)
    watcher = None
    if args.wait_idle:
        while other_workers():
            print(f"Waiting for other Stata/compiler jobs before {name} {version}", flush=True)
            time.sleep(5)
        watcher = threading.Thread(target=monitor, daemon=True)
        watcher.start()
    print(f"Running {name} {version} round {round_no}{suffix}", flush=True)
    try:
        run_do(workload, out / "run.log", markers=["CEGEN_INVESTIGATION_COMPLETE"])
    finally:
        stopped.set()
        if watcher:
            watcher.join()
        manifest["interference"] = interference
        (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
    summarize(out)
    if interference:
        print(f"Excluding interfered attempt; repeating {name} {version}", flush=True)
        run(args, name, spec, version, round_no, attempt + 1)


def combine(output):
    records, phases = [], []
    for manifest in sorted(output.glob("*/*/manifest.json")):
        meta = json.loads(manifest.read_text())
        if meta.get("interference"):
            continue
        prefix = {k: meta[k] for k in ("scenario", "version", "round")}
        for filename, rows in (("timings.csv", records), ("stages.csv", phases)):
            path = manifest.parent / filename
            if path.exists():
                rows.extend(dict(prefix, **r) for r in csv.DictReader(path.open()))
    for filename, rows in (("timings.csv", records), ("phases.csv", phases)):
        if rows:
            with (output / filename).open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
    groups = {}
    for r in records:
        groups.setdefault((r["scenario"], r["case"], r["threads"]), {}).setdefault(r["version"], []).append(float(r["seconds"]))
    with (output / "comparison.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["scenario", "case", "threads", "baseline_reps", "baseline_median_s",
                         "baseline_min_s", "baseline_max_s", "candidate_reps", "candidate_median_s",
                         "candidate_min_s", "candidate_max_s", "speedup"])
        for key, versions in sorted(groups.items()):
            if set(versions) != {"baseline", "candidate"}:
                continue
            old, new = (versions[v] for v in ("baseline", "candidate"))
            writer.writerow([*key, len(old), statistics.median(old), min(old), max(old),
                             len(new), statistics.median(new), min(new), max(new),
                             statistics.median(old) / statistics.median(new)])
    lines = ["# cegen before and after timings", "",
             "Seconds: median [minimum, maximum]. Speedup is baseline median / candidate median.",
             "Thread counts are limits. See manifests for inputs and process-interference exclusions.", ""]
    previous = None
    for r in csv.DictReader((output / "comparison.csv").open()):
        if r["scenario"] != previous:
            previous = r["scenario"]
            lines += ["", f"## {previous}", "",
                      "| Case | Thread limit | Runs per build | Before seconds | After seconds | Speedup |",
                      "|---|---:|---|---:|---:|---:|"]
        def cell(version):
            return (f"{float(r[version + '_median_s']):.4f} "
                    f"[{float(r[version + '_min_s']):.4f}, {float(r[version + '_max_s']):.4f}]")
        lines.append(f"| `{r['case']}` | {r['threads']} | {r['baseline_reps']} / {r['candidate_reps']} "
                     f"| {cell('baseline')} | {cell('candidate')} | {float(r['speedup']):.2f}x |")
    (output / "comparison.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--suites", nargs="+", choices=list(scenarios()))
    parser.add_argument("--only", nargs="+", help="Restrict scenarios to these case names")
    parser.add_argument("--threads", type=int, nargs="+", choices=[1, 16],
                        help="Restrict the existing thread-limit cases")
    parser.add_argument("--wait-idle", action="store_true",
                        help="Windows: wait for other Stata/compiler jobs; repeat any interfered runs")
    parser.add_argument("--reps", type=int, default=5)
    parser.add_argument("--profiles", type=int, default=2)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--summarize", action="store_true")
    args = parser.parse_args()
    if args.reps < 1 or args.profiles < 0:
        parser.error("reps must be positive and profiles nonnegative")
    if args.wait_idle and os.name != "nt":
        parser.error("--wait-idle requires Windows process monitoring")
    known = {job[0] for spec in scenarios().values() for job in spec["jobs"]}
    if args.only and set(args.only) - known:
        parser.error("Unknown cases: " + ", ".join(sorted(set(args.only) - known)))
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    if not args.summarize:
        for name, spec in scenarios().items():
            if args.suites and name not in args.suites:
                continue
            if args.only:
                spec = dict(spec, jobs=[j for j in spec["jobs"] if j[0] in args.only])
            if args.threads:
                spec = dict(spec, jobs=[j for j in spec["jobs"] if j[4] in args.threads])
            if not spec["jobs"]:
                continue
            for version, round_no in (("baseline", 1), ("candidate", 1), ("candidate", 2), ("baseline", 2)):
                run(args, name, spec, version, round_no)
            combine(args.output)
    combine(args.output)


if __name__ == "__main__":
    main()
