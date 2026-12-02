"""Compare frozen import builds, interleaving builds by workload.

python benchmarks/io_import_steps.py OUTPUT --build baseline=FOLDER candidate=FOLDER
Uses the varied fixtures from io_investigation.py; native Stata checks are
outside the timer. Each build/workload gets a fresh Stata session.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tests.harness.stata import quote, run_do


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--build", nargs="+", required=True)
    p.add_argument("--fixtures", type=Path, default=ROOT / "temp/io-isolated-final")
    p.add_argument("--cases", nargs="+", default=["numbers", "strings", "quoted"])
    p.add_argument("--threads", nargs="+", type=int, default=[1, 12])
    p.add_argument("--reps", type=int, default=5)
    a = p.parse_args()
    out = a.output.resolve(); out.mkdir(parents=True, exist_ok=True)
    builds = []
    manifest = {"cases": a.cases, "threads": a.threads, "reps": a.reps, "builds": {}}
    for spec in a.build:
        name, source = spec.split("=", 1)
        source = Path(source).resolve(); target = out / name / "build"
        target.mkdir(parents=True, exist_ok=True)
        for f in source.iterdir():
            if f.suffix == ".ado" or f.name == "ctools_windows.plugin":
                shutil.copy2(f, target / f.name)
        builds.append((name, target))
        manifest["builds"][name] = {"source": str(source), "plugin_sha256": hashlib.sha256((target / "ctools_windows.plugin").read_bytes()).hexdigest()}
    records = []
    for ci, case in enumerate(a.cases):
        fixture = (a.fixtures / case / (case + ".csv")).resolve()
        for name, build in builds if ci % 2 == 0 else list(reversed(builds)):
            folder = out / name / case; folder.mkdir(exist_ok=True)
            lines = ["clear all", "set more off", "set processors 4", "adopath ++ " + quote(build),
                     "import delimited using " + quote(fixture) + ", clear varnames(1)",
                     "quietly datasignature", "local signature `r(datasignature)'", "unab vars : _all",
                     "foreach v of local vars {", "local type_`v' : type `v'", "}"]
            for rep in range(a.reps + 1):
                for th in a.threads if rep % 2 == 0 else list(reversed(a.threads)):
                    lines += ["clear", "timer clear 1", "timer on 1",
                              "cimport delimited using " + quote(fixture) + f", clear varnames(1) threads({th})",
                              "timer off 1", "quietly timer list 1",
                              f'di "STEP_TIME,{th},{rep}," %12.6f r(t1)',
                              "quietly datasignature", '''assert "`r(datasignature)'" == "`signature'"''',
                              "foreach v of local vars {", "local actual : type `v'",
                              '''assert "`actual'" == "`type_`v''"''', "}"]
            lines.append('di "IMPORT_STEP_COMPLETE"')
            driver = folder / "workload.do"; driver.write_text("\n".join(lines) + "\n")
            log = run_do(driver, folder / "stata.log", markers=["IMPORT_STEP_COMPLETE"])
            found = re.findall(r"^STEP_TIME,(\d+),(\d+),\s*([\d.]+)$", log, re.M)
            assert len(found) == len(a.threads) * (a.reps + 1)
            records.extend((name, case, *r) for r in found)
            import statistics
            print(name, case, {th: statistics.median(float(t) for h,r,t in found if int(h)==th and int(r)>0) for th in a.threads}, flush=True)
            with (out / "timings.csv").open("w", newline="") as f:
                w = csv.writer(f); w.writerow(["build", "case", "threads", "rep", "seconds"]); w.writerows(records)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
