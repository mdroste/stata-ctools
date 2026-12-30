"""Reproducible, non-publishing cegen performance investigation.

Uses a frozen build directory; writes do-files, raw logs, timings and a manifest.
No implementation changes and no README benchmark publication.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import re
import statistics
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tests.harness.stata import run_do


def cases(suite):
    out = []
    def add(name, expression, options="", qualifier="", reference=True, dtype=""):
        out.append(dict(name=name, expression=expression, options=options,
                        qualifier=qualifier, reference=reference, dtype=dtype))
    if suite == "survey":
        for fn in "count mean total sd min max mdev skew kurt std pc median pctile iqr mad".split():
            add(fn, f"{fn}(x)", "p(90)" if fn == "pctile" else "")
        for fn in "count mean total sd min max mdev skew kurt std pc median pctile iqr mad rank mode seq".split():
            src = "k" if fn == "mode" else "" if fn == "seq" else "x"
            opt = "minmode" if fn == "mode" else "p(90)" if fn == "pctile" else ""
            add(fn+"_by", f"{fn}({src})", opt+" by(g)", reference=fn != "seq")
        add("rank", "rank(x)")
        add("mode", "mode(k)", "minmode")
        add("seq", "seq()", "to(10)")
        for fn in "rowtotal rowmean rowsd rowmin rowmax rowfirst rowlast rowmiss rownonmiss rowmedian rowpctile".split():
            add(fn, f"{fn}(y1-y4)", "p(90)" if fn == "rowpctile" else "")
        for fn in ("anycount", "anymatch"):
            add(fn, f"{fn}(k h)", "values(1 2 3 4)")
        add("anyvalue", "anyvalue(k)", "values(1 2 3 4)")
        add("diff", "diff(y1-y4)")
        add("group", "group(g h)")
        add("tag", "tag(g)")
        add("cut", "cut(x)", "group(10)")
        add("cut_at", "cut(x)", "at(-10 -1 0 1 10)")
        add("fill", "fill(1 2 1 2)")
        add("ma", "ma(x0)", "t(3)")
        add("concat_int", "concat(k h)", 'punct("-")')
        add("concat_decimal", "concat(x0 y1)", 'punct("-")')
        add("concat_str", "concat(s1 s2)", 'punct("-")')
        add("ends", "ends(s1)", "last")
        add("xtile", "xtile(x)", "nquantiles(10)", reference=False)
        add("xtile_by", "xtile(x)", "nquantiles(10) by(g)", reference=False)
        add("xtile_weight", "xtile(x)", "nquantiles(10) weights(w)", reference=False)
        add("pctile_alt", "pctile(x)", "p(50) altdef", reference=False)
        add("pctile_weight", "pctile(x)", "p(50) weights(w)", reference=False)
    elif suite in ("scaling", "large"):
        for fn in "mean sd median iqr rank mode".split():
            src = "k" if fn == "mode" else "x"
            opt = "minmode" if fn == "mode" else ""
            add(fn, f"{fn}({src})", opt, reference=False)
            for group in ("g", "gs", "gfew", "gskew", "sg"):
                add(fn+"_"+group, f"{fn}({src})", opt+f" by({group})", reference=False)
        for name, values in (("short", "1/4"), ("repeated", "1/8 2 2"), ("long", "1/25")):
            add("anycount_"+name, "anycount(k h x)", f"values({values})")
        for expression, opt, name in [
            ("group(g)", "", "group_one"), ("group(g h)", "", "group_two"),
            ("group(sg h)", "", "group_string"), ("tag(g)", "", "tag"),
            ("tag(sg)", "", "tag_string"), ("cut(x)", "group(10)", "cut10"),
            ("cut(x)", "group(1000)", "cut1000"),
            ("xtile(x)", "nquantiles(10)", "xtile10"),
            ("xtile(x)", "nquantiles(1000)", "xtile1000"),
            ("xtile(x)", "nquantiles(10) weights(w)", "xtile_weight"),
            ("pctile(x)", "p(50) altdef", "pctile_alt"),
            ("ma(x0)", "t(3)", "ma3"), ("ma(x0)", "t(101)", "ma101"),
            ("ma(x0)", "t(1001)", "ma1001"),
            ("concat(k h)", 'punct("-")', "concat_int"),
            ("concat(x0 y1)", 'punct("-")', "concat_decimal"),
            ("concat(s1 s2)", 'punct("-")', "concat_str"),
            ("ends(s1)", "last", "ends")]:
            add(name, expression, opt, reference=False)
        for qual, suffix in [("", "all"), ("if keep1", "onepct"), ("in 1/10000", "in10k")]:
            add("mean_"+suffix, "mean(x)", qualifier=qual, reference=False)
        add("mean_expression", "mean(x+1)", reference=False)
        for fn in "rowtotal rowmedian".split():
            for dt in ("float", "double"):
                add(fn+"_"+dt, f"{fn}(y1-y4)", reference=False, dtype=dt)
        if suite == "large":
            wanted = {"mean", "sd", "median", "mean_g", "sd_g", "median_g", "rank_g", "mode_g",
                      "mean_gs", "median_gs", "mean_sg", "group_two", "tag", "cut10", "cut1000",
                      "xtile10", "xtile1000", "pctile_alt", "concat_int", "concat_decimal",
                      "ends", "ma3", "ma101", "mean_onepct", "mean_expression", "rowmedian_float"}
            out = [c for c in out if c["name"] in wanted]
    elif suite == "focused":
        for name, expr, opt, qual, dtype in [
            ("median", "median(x)", "", "", ""),
            ("pctile50", "pctile(x)", "p(50)", "", ""),
            ("pctile_alt50", "pctile(x)", "p(50) altdef", "", ""),
            ("cut10", "cut(x)", "group(10)", "", ""),
            ("cut100", "cut(x)", "group(100)", "", ""),
            ("cut1000", "cut(x)", "group(1000)", "", ""),
            ("xtile10", "xtile(x)", "nquantiles(10)", "", ""),
            ("xtile100", "xtile(x)", "nquantiles(100)", "", ""),
            ("xtile1000", "xtile(x)", "nquantiles(1000)", "", ""),
            ("concat_decimal", "concat(x0 y1)", 'punct("-")', "", ""),
            ("concat_format", "concat(x0 y1)", 'punct("-") format(%9.0g)', "", ""),
            ("group_one", "group(g)", "", "", ""),
            ("group_two", "group(g h)", "", "", ""),
            ("group_label", "group(gfew)", "label(cegen_investigation_label, replace)", "", ""),
            ("group_auto", "group(g h)", "autotype", "", ""),
            ("mean", "mean(x)", "", "", ""),
            ("mean_onepct", "mean(x)", "", "if keep1", ""),
            ("mean_ifexp", "mean(x)", "", "if mod(_n,100)==0", ""),
            ("mean_in10k", "mean(x)", "", "in 1/10000", ""),
            ("ma101_float", "ma(x0)", "t(101)", "", "float"),
            ("ma101_double", "ma(x0)", "t(101)", "", "double"),
            ("fill", "fill(1 2 1 2)", "", "", ""),
            ("rowtotal_byte", "rowtotal(y1-y4)", "", "", "byte"),
            ("rowtotal_float", "rowtotal(y1-y4)", "", "", "float"),
            ("rowtotal_double", "rowtotal(y1-y4)", "", "", "double"),
            ("rowmiss_str", "rowmiss(s1 s2)", "", "", ""),
            ("mode_str", "mode(s2)", "minmode by(g)", "", ""),
            ("xtile_cutpoints", "xtile(x)", "cutpoints(cuts)", "", "")]:
            add(name, expr, opt, qual, reference=False, dtype=dtype)
    elif suite == "threshold":
        for width in (128, 512):
            add(f"rowmedian_{width}_below", f"rowmedian(y1-y{width})", qualifier="in 1/199999", reference=False)
            add(f"rowmedian_{width}_at", f"rowmedian(y1-y{width})", qualifier="in 1/200000", reference=False)
    elif suite == "width":
        for width in (4, 32, 128, 512):
            for fn in ("rowtotal", "rowmean", "rowsd", "rowmedian", "rowpctile", "rowfirst", "anymatch"):
                opt = "p(90)" if fn == "rowpctile" else "values(1 2 3 4)" if fn == "anymatch" else ""
                add(f"{fn}_{width}", f"{fn}(y1-y{width})", opt)
    return out


PROGRAM = r'''
capture program drop _investigate
program define _investigate
    args id engine expression options qualifier dtype threads reps profiles reference
    local opts `"`options'"'
    if "`engine'" == "cegen" local opts `"`opts' threads(`threads')"'
    local timed_threads = cond("`engine'" == "cegen", `threads', c(processors))
    quietly `engine' `dtype' __result = `expression' `qualifier', `opts'
    drop __result
    forvalues rep=1/`reps' {
        quietly _ctools_clock t0
        quietly `engine' `dtype' __result = `expression' `qualifier', `opts'
        quietly _ctools_clock t1
        di "BENCH id=`id' engine=`engine' threads=`timed_threads' rep=`rep' seconds=" %12.9f (`t1'-`t0')
        drop __result
    }
    if "`engine'" == "cegen" & `profiles' > 0 {
        forvalues rep=1/`profiles' {
            di "PROFILE_BEGIN id=`id' threads=`threads' rep=`rep'"
            cegen `dtype' __result = `expression' `qualifier', `opts' verbose
            di "PROFILE_END id=`id' threads=`threads' rep=`rep'"
            drop __result
        }
    }
    if `reference' {
        quietly cegen `dtype' __check = `expression' `qualifier', `options' threads(`threads')
        quietly egen `dtype' __result = `expression' `qualifier', `options'
        capture confirm string variable __check
        if !_rc assert __check == __result
        else assert (__check == __result) | (abs(__check-__result) <= 1e-5*max(1,abs(__result)) & !missing(__check,__result))
        di "PARITY id=`id' PASS"
        drop __check __result
    }
end
'''


def quoted(value):
    return '`"' + str(value) + '"\''


def generate(args, out, build):
    catalog = cases(args.suite)
    if args.only:
        catalog = [c for c in catalog if c["name"] in args.only.split(",")]
    (out / "cases.json").write_text(json.dumps(catalog, indent=2))
    # The standalone clock helper must be visible before the first cegen call.
    lines = ["clear all", "set more off", "set linesize 255", "set processors 4",
             f"adopath ++ {quoted((ROOT / 'src' / 'ado').as_posix())}",
             f"adopath ++ {quoted(build.as_posix())}", "set seed 20261201",
             'di "ENV version=`c(stata_version)\' processors=`c(processors)\' maxprocessors=`c(processors_max)\'"',
             "which cegen", "which egen", "capture which gegen", f"set obs {args.rows}",
             "gen double x0 = rnormal()", "gen double x = cond(runiform()<.05, ., x0)",
             "gen long g = 1+floor(runiform()*(_N/20))", "gen long gs = ceil(_n/20)",
             "gen long gfew = 1+floor(runiform()*10)",
             "gen long gskew = cond(_n <= .9*_N, 1, 2+floor(runiform()*1000))",
             "gen int k = 1+floor(runiform()*20)", "gen int h = 1+floor(runiform()*100)",
             "gen double w = .5+runiform()", 'gen str8 sg = string(g,"%08.0f")',
             'gen str32 s1 = "Alpha " + string(k) + " tail"', 'gen str16 s2 = "Beta"+string(h)',
             "gen byte keep1 = mod(_n,100)==0",
             "gen double cuts = cond(_n<=9, -2+_n*.4, .)"]
    width = 512 if args.suite in ("width", "threshold") else 4
    lines += [f"forvalues j=1/{width} {{", "    gen double y`j' = cond(runiform()<.05, ., rnormal())", "}"]
    if args.sort_by:
        lines.append(f"sort {args.sort_by}")
    lines += [PROGRAM, "quietly _ctools_clock warm"]
    jobs = [(c, t) for c in catalog for t in args.threads]
    random.Random(20261201 + args.order).shuffle(jobs)
    for c, t in jobs:
        fields = [c["name"], "cegen", c["expression"], c["options"], c["qualifier"], c["dtype"], t,
                  args.reps, args.profiles, int(c["reference"] and args.references and t == args.threads[0])]
        lines.append("_investigate " + " ".join(quoted(v) for v in fields))
        if args.references and c["reference"] and t == args.threads[0]:
            fields[1], fields[8], fields[9] = "egen", 0, 0
            lines.append("_investigate " + " ".join(quoted(v) for v in fields))
    if args.suite == "focused":
        lines += [
            "quietly cegen __a = median(x)",
            "quietly cegen __b = pctile(x), p(50) altdef",
            "assert __a == __b", "drop __a __b",
            'di "SPECIAL_CHECK median_altdef PASS"',
            "foreach wt in none weighted {",
            '    local aw ""', '    local cw ""',
            '    if "`wt\'" == "weighted" local aw "[aw=w]"',
            '    if "`wt\'" == "weighted" local cw "weights(w)"',
            "    quietly xtile __a = x `aw', nquantiles(10)",
            "    quietly cegen __b = xtile(x), nquantiles(10) `cw'",
            "    assert __a == __b", "    drop __a __b",
            '    di "SPECIAL_CHECK xtile_`wt\' PASS"',
            "}",
            "quietly _pctile x [aw=w], p(50)", "local reference50 = r(r1)",
            "quietly cegen __a = pctile(x), p(50) weights(w)",
            "assert __a == float(`reference50')", "drop __a",
            'di "SPECIAL_CHECK weighted_pctile PASS"',
            'quietly cegen __a = concat(x0 y1), punct("-")',
            'quietly cegen __b = concat(x0 y1), punct("-") format(%9.0g)',
            "assert __a == __b", "drop __a __b",
            'di "SPECIAL_CHECK concat_format PASS"',
        ]
    lines.append('di "CEGEN_INVESTIGATION_COMPLETE"')
    path = out / "workload.do"
    path.write_text("\n".join(lines)+"\n", encoding="utf-8")
    return path


def summarize(out):
    log = (out / "run.log").read_text(errors="replace")
    matches = re.findall(r"^BENCH id=(\S+) engine=(\S+) threads=(\d+) rep=(\d+) seconds=\s*([\d.]+)", log, re.M)
    # Early raw logs printed the shared wrapper's cegen limit for egen too.
    # Every generated workload sets Stata's processor limit to four.
    matches = [(name, engine, "4" if engine == "egen" else th, rep, sec)
               for name, engine, th, rep, sec in matches]
    with (out / "timings.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "engine", "threads", "rep", "seconds"])
        w.writerows(matches)
    grouped = {}
    for name, engine, th, rep, sec in matches:
        grouped.setdefault((name, engine, th), []).append(float(sec))
    with (out / "summary.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "engine", "threads", "reps", "median_s", "min_s", "max_s"])
        for key, vals in sorted(grouped.items()):
            w.writerow([*key, len(vals), statistics.median(vals), min(vals), max(vals)])
    blocks = re.findall(r"^PROFILE_BEGIN id=(\S+) threads=(\d+) rep=(\d+)\s*\n(.*?)^PROFILE_END", log, re.M | re.S)
    stages = []
    for name, th, rep, body in blocks:
        for line in body.splitlines():
            m = re.search(r"(Data load|Compute .*?\(\)|Result summary|Data store|Pre-plugin setup|Plugin call overhead|Post-plugin cleanup|Wall clock total):\s+([\d.]+)", line)
            if m:
                stages.append([name, th, rep, m[1], m[2]])
    with (out / "stages.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "threads", "rep", "stage", "seconds"])
        w.writerows(stages)
    print(f"{out.name}: {len(matches)} timings, {len(blocks)} profiles, {len(stages)} stage timings, "
          f"{len(re.findall(r'^PARITY .* PASS$', log, re.M))} parity checks", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--suite", choices=["survey", "scaling", "large", "width", "focused", "threshold"], default="survey")
    parser.add_argument("--rows", type=int, default=1000000)
    parser.add_argument("--threads", type=int, nargs="+", default=[16])
    parser.add_argument("--reps", type=int, default=5)
    parser.add_argument("--profiles", type=int, default=3)
    parser.add_argument("--references", action="store_true")
    parser.add_argument("--only")
    parser.add_argument("--order", type=int, default=0)
    parser.add_argument("--sort-by", choices=["g", "gs", "x"])
    parser.add_argument("--summarize", action="store_true")
    args = parser.parse_args()
    if args.suite == "threshold" and args.rows != 200000:
        parser.error("threshold suite requires --rows 200000")
    out, build = args.output.resolve(), args.build.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if args.summarize:
        summarize(out)
        return
    manifest = dict(vars(args), build=str(build), output=str(out))
    manifest["sha256"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                          for p in sorted(build.iterdir()) if p.is_file() and p.suffix in (".ado", ".plugin")}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
    workload = generate(args, out, build)
    run_do(workload, out / "run.log", markers=["CEGEN_INVESTIGATION_COMPLETE"])
    summarize(out)


if __name__ == "__main__":
    main()
