"""Compare frozen builds for the release numerical fixes; publish no charts.

Each case runs in fresh Stata sessions in balanced before/after, after/before
rounds. Identical input, one warm-up, and complete-command timings exclude
data generation, frame copies and cleanup. Raw samples and plugin hashes are
retained. The near-equality case measures the cost of repairing wrong results.
"""

import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path
import re
import statistics
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tests.harness.stata import quote, run_do  # noqa: E402

CASES = {
    "ineq_point": "cineq income, noprint",
    "ineq_weighted": "cineq income [aw=w], noprint",
    "ineq_subgroups": "cineq income [aw=w], bygroup(g) noprint",
    "ineq_sources": "cineq income [aw=w], sources(a b) noprint",
    "ineq_bootstrap": "cineq income, reps(200) seed(42) noprint",
    "ineq_bootstrap_weighted": "cineq income [aw=w], reps(200) seed(42) noprint",
    "ineq_bootstrap_groups": "cineq income [aw=w], bygroup(g) reps(200) seed(42) noprint",
    "ineq_near_bootstrap": "cineq near, reps(200) seed(42) noprint",
    "bins_means": "cbinscatter y x [aw=w], nquantiles(100) linetype(none) nograph",
    "bins_medians": "cbinscatter y x [aw=w], nquantiles(100) medians linetype(none) nograph",
    "fuzzy_link": "cfuzzyjoin link name using `usingdata', idmaster(id) idusing(uid) gen(score)",
    "fuzzy_debug": "cfuzzyjoin link name using `usingdata', idmaster(id) idusing(uid) gen(score) debug(`debugdata')",
}


def source(build, case, rows, reps, threads):
    n = min(rows, 100000) if "bootstrap" in case else min(rows, 5000) if case.startswith("fuzzy") else rows
    lines = ["clear all", "set more off", "set linesize 255", "set processors 4",
             "adopath ++ " + quote(build), "set seed 20261201", f"set obs {n}",
             "generate double x=rnormal()", "generate double income=exp(x)",
             "generate double a=.3*income", "generate double b=income-a",
             "generate double near=1+1e-6*x", "generate double y=2*x+rnormal()",
             "generate double w=.5+runiform()", "generate byte g=1+mod(_n,20)",
             "generate long id=_n", 'generate str24 name="record "+string(_n,"%09.0f")']
    if case.startswith("fuzzy"):
        lines += ["tempfile usingdata debugdata", "preserve", "keep id name",
                  "rename id uid", "quietly save `usingdata'", "restore"]
    lines += ["frame rename default base", "quietly _ctools_clock warm",
              f"forvalues rep=0/{reps} {{", "    frame copy base __timed",
              "    frame change __timed", "    quietly _ctools_clock t0",
              "    quietly " + CASES[case] + f" threads({threads})",
              "    quietly _ctools_clock t1",
              f'    if `rep\' > 0 di "TIMING {case} `rep\' " %16.9f (`t1\'-`t0\')']
    if case.startswith("ineq"):
        lines += ["    assert r(gini)>=0 & r(gini)<1 & r(ge2)>0 & r(ge2)<.",
                  '    if `rep\' == 0 di "ESTIMATE " %24.17g r(gini) " " %24.17g r(ge2)']
        if "bootstrap" in case:
            lines += ["    assert r(se_ge2)>0 & r(se_ge2)<.",
                      '    if `rep\' == 0 di "BOOTSTRAP " %24.17g r(se_ge2)']
    elif case.startswith("bins"):
        lines += ["    assert e(N)==_N", "    matrix bins=e(bindata)",
                  "    assert rowsof(bins)>90 & colsof(bins)==5"]
    else:
        lines += ["    assert _N==" + str(n), "    assert score==1 & id==uid"]
    if case == "fuzzy_debug":
        lines += ["    erase `debugdata'"]
    lines += ["    frame change base", "    frame drop __timed", "}",
              'di "RELEASE_NUMERICS_COMPLETE"']
    return "\n".join(lines) + "\n"


def paired_source(builds, out, case, rows, reps, threads, rnd):
    """Alternate private ado/plugin namespaces in the same Stata process.
    Verify the known old/new numerical differences before trusting timings.
    """
    aliases = out / "aliases"
    aliases.mkdir(exist_ok=True)
    for engine, build in builds.items():
        for command in ("cineq", "cbinscatter", "cfuzzyjoin"):
            alias = f"release_{engine}_{command}"
            code = (build / (command + ".ado")).read_text(encoding="utf-8")
            code, count = re.subn(r"(program define )" + command + r"\b",
                                  r"\g<1>" + alias, code, count=1)
            if count != 1:
                raise ValueError("Cannot isolate entry point: " + command)
            (aliases / (alias + ".ado")).write_text(code, encoding="utf-8")
    ordinary = source(builds["before"], case, rows, reps, threads)
    setup, loop = ordinary.split(f"forvalues rep=0/{reps} {{\n", 1)
    lines = setup.splitlines() + ["adopath ++ " + quote(aliases),
                                 "frame create __verify", "frame change __verify"]
    for engine in ("before", "after", "before", "after"):
        lines += ["adopath ++ " + quote(builds[engine]), "clear", "set obs 4",
                  "generate double income=1+mod(_n-1,2)", "generate double w=1e160",
                  f"quietly release_{engine}_cineq income [aw=w], stats(gini) noprint",
                  "assert missing(r(gini))" if engine == "before" else "assert abs(r(gini)-1/6)<1e-12",
                  "generate byte x=ceil(_n/2)", "generate double y=10*mod(_n-1,2)",
                  "replace w=1+mod(_n-1,2)*2^(-23)",
                  f"quietly release_{engine}_cbinscatter y x [aw=w], discrete medians linetype(none) nograph",
                  "matrix check=e(bindata)",
                  "assert check[1,4]==" + ("10" if engine == "before" else "5")]
    lines += ["frame change base", "frame drop __verify", 'di "PAIRED_PLUGINS_VERIFIED"',
              f"forvalues rep=0/{reps} {{", '    local engines "before after"',
              f'    if mod(`rep\'+{rnd},2) local engines "after before"',
              "    foreach engine of local engines {",
              '        if "`engine\'"=="before" quietly adopath ++ ' + quote(builds["before"]),
              "        else quietly adopath ++ " + quote(builds["after"])]
    # Reuse the complete-command timing, assertions, and cleanup of the
    # independent-process mode. Only the public ado entry point changes.
    body = loop.split('\n}\ndi "RELEASE_NUMERICS_COMPLETE"', 1)[0]
    command = CASES[case].split(" ", 1)[0]
    body = body.replace("quietly " + command + " ", "quietly release_`engine'_" + command + " ")
    body = body.replace(f'TIMING {case} ', f"TIMING {case} `engine' ")
    lines += ["    " + line for line in body.splitlines()]
    lines += ["    }", "}", 'di "RELEASE_NUMERICS_COMPLETE"']
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--rows", type=int, default=1000000)
    parser.add_argument("--reps", type=int, default=7)
    parser.add_argument("--rounds", type=int, default=2)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--paired-session", action="store_true",
                        help="alternate verified before/after plugin namespaces within each session")
    parser.add_argument("--only", nargs="+", choices=sorted(CASES))
    args = parser.parse_args()
    if min(args.rows, args.reps, args.rounds, args.threads) < 1:
        parser.error("rows, reps, rounds and threads must be positive")
    selected = args.only or list(CASES)
    builds = {name: getattr(args, name).resolve() for name in ("before", "after")}
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    mac = "arm" if platform.machine().lower() in ("arm64", "aarch64") else "x86"
    plugin = {"win32": "ctools_windows.plugin", "darwin": f"ctools_mac_{mac}.plugin"}.get(sys.platform, "ctools_linux.plugin")
    metadata = {**{k: v for k, v in vars(args).items() if k not in ("before", "after", "output")},
                "cases": {k: CASES[k] for k in selected}, "builds": {k: str(v) for k, v in builds.items()},
                "plugin_sha256": {k: hashlib.sha256((v / plugin).read_bytes()).hexdigest() for k, v in builds.items()}}
    (out / "manifest.json").write_text(json.dumps(metadata, indent=2))
    records = []
    for case in selected:
        for rnd in range(args.rounds):
            order = ("paired",) if args.paired_session else (("before", "after") if rnd % 2 == 0 else ("after", "before"))
            for engine in order:
                stem = f"{case}_{rnd+1}_{engine}"
                driver = out / (stem + ".do")
                driver.write_text(paired_source(builds, out, case, args.rows, args.reps, args.threads, rnd)
                                  if args.paired_session else source(builds[engine], case, args.rows, args.reps, args.threads))
                log = run_do(driver, out / (stem + ".log"), markers=("RELEASE_NUMERICS_COMPLETE",))
                if args.paired_session:
                    if "PAIRED_PLUGINS_VERIFIED" not in log.splitlines():
                        raise ValueError("Unverified plugin pair")
                    matches = re.findall(r"^TIMING (\S+) (before|after) (\d+)\s+([\d.]+)$", log, re.M)
                else:
                    matches = [(case, engine, rep, seconds) for case, rep, seconds in
                               re.findall(r"^TIMING (\S+) (\d+)\s+([\d.]+)$", log, re.M)]
                if len(matches) != args.reps * (2 if args.paired_session else 1):
                    raise ValueError("Incomplete timing records: " + stem)
                records += [(case, build, rnd+1, int(rep), float(seconds)) for _, build, rep, seconds in matches]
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
            a, b = ([r[4] for r in records if r[0] == case and r[1] == engine] for engine in ("before", "after"))
            before, after = statistics.median(a), statistics.median(b)
            change = 100*(after/before-1)
            writer.writerow([case, before, after, change, min(a), max(a), min(b), max(b)])
            print(f"{case}: {before:.6f}s -> {after:.6f}s ({change:+.1f}%)", flush=True)


if __name__ == "__main__":
    main()
