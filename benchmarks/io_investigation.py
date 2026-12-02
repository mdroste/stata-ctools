"""Focused, unpublished CSV/XLSX timings using a frozen copy of the current build.

Run from the repository root with CTOOLS_STATA_EXECUTABLE set. Each case has
one warm-up and alternating thread order. Fixture creation and value checks
are outside timing; verbose logs retain the command's phase breakdowns.
"""

import argparse
import csv
import hashlib
import json
import io
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tests.harness.stata import quote, run_do  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--rows", type=int, default=1_000_000)
    parser.add_argument("--columns", type=int, default=12)
    parser.add_argument("--reps", type=int, default=3)
    parser.add_argument("--constant", action="store_true", help="Use the original constant-value fixtures")
    parser.add_argument("--isolate", action="store_true", help="Run each workload in a fresh Stata session")
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 4, 12])
    parser.add_argument("--cases", nargs="+", choices=["numbers", "quoted", "strings", "formatted", "strl", "mixed_strl", "excel", "excel_strings"],
                        default=["numbers", "quoted", "strings", "excel", "excel_strings"])
    args = parser.parse_args()
    if args.rows < 1 or args.columns < 1 or args.reps < 1 or any(t < 1 for t in args.threads):
        parser.error("rows, columns, reps and threads must be positive")
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if args.isolate:
        rows, hashes, children = [], {}, []
        for case in args.cases:
            command = [sys.executable, str(Path(__file__).resolve()), str(out / case),
                       "--build", str(args.build.resolve()), "--rows", str(args.rows),
                       "--columns", str(args.columns), "--reps", str(args.reps),
                       "--threads", *map(str, args.threads), "--cases", case]
            if args.constant:
                command.append("--constant")
            subprocess.run(command, check=True)
            children.append(json.loads((out / case / "manifest.json").read_text()))
            hashes.update(json.loads((out / case / "output_hashes.json").read_text()))
            with (out / case / "timings.csv").open(newline="") as f:
                rows.extend(csv.DictReader(f))
        assert len({child["plugin_sha256"] for child in children}) == 1, "Build changed during run"
        manifest = {**vars(args), "output": str(out), "build": str(args.build.resolve()),
                    "plugin_sha256": children[0]["plugin_sha256"]}
        (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
        (out / "output_hashes.json").write_text(json.dumps(hashes, indent=2))
        with (out / "timings.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=["direction", "case", "threads", "rep", "seconds"])
            writer.writeheader(); writer.writerows(rows)
        return
    build = out / "build"
    build.mkdir(exist_ok=True)
    for source in args.build.iterdir():
        if source.suffix == ".ado" or source.name == "ctools_windows.plugin":
            shutil.copy2(source, build / source.name)
    # Capture the existing counters before the public ado cleans them up.
    ado = build / "cimport.ado"
    code = ado.read_text(encoding="utf-8")
    needle = "    capture scalar drop _cimport_time_mmap _cimport_time_encoding _cimport_time_parse _cimport_time_infer"
    at = code.rfind(needle)
    assert at >= 0
    phases = ["mmap", "encoding", "parse", "infer", "cache", "store", "total"]
    record = '    di "IO_IMPORT_STAGE"'
    record += "".join(f' "," %12.6f scalar(_cimport_time_{p})' for p in phases)
    if "IO_IMPORT_STAGE" not in code:
        code = code[:at] + record + "\n" + code[at:]
    ado.write_text(code, encoding="utf-8")
    manifest = vars(args).copy()
    manifest["output"] = str(out)
    manifest["build"] = str(args.build.resolve())
    manifest["plugin_sha256"] = hashlib.sha256((build / "ctools_windows.plugin").read_bytes()).hexdigest()
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2))
    lines = ["clear all", "set more off", "set linesize 255", "set processors 4",
             "adopath ++ " + quote(build)]
    n, k = args.rows, args.columns
    for case in args.cases:
        excel = case.startswith("excel")
        fixture = out / (case + ".csv")
        if not excel:
            block_rows = min(n, 10_000)
            text = io.StringIO(newline="")
            writer = csv.writer(text, lineterminator="\n", quoting=csv.QUOTE_ALL if case == "quoted" else csv.QUOTE_MINIMAL)
            for row in range(block_rows):
                fields = []
                for j in range(k):
                    if case in ("strings", "strl") or (case == "mixed_strl" and j == k - 1):
                        value = j if args.constant else (j + row) % 997
                        field = f"category_{value:03d}"
                        if not args.constant and value % 13 == 0:
                            field += ',"quoted"'
                    else:
                        field = f"{1000+j+.125:.3f}" if args.constant else f"{1000+j+row/8:.3f}"
                    fields.append(field)
                writer.writerow(fields)
            rows = text.getvalue().splitlines(keepends=True)
            block = text.getvalue().encode()
            with fixture.open("wb") as f:
                f.write((",".join(f"v{j+1}" for j in range(k)) + "\n").encode())
                for start in range(0, n, block_rows):
                    count = min(n-start, block_rows)
                    f.write(block if count == block_rows else "".join(rows[:count]).encode())
            command = "cimport delimited using " + quote(fixture) + ", clear varnames(1) verbose"
        else:
            excel_n = min(n, 200_000)
            fixture = out / "fixture.xlsx"
            lines += ["clear", f"set obs {excel_n}"]
            for j in range(k):
                lines.append(f'generate str12 v{j+1} = "category_{j:03d}"' if case == "excel_strings"
                             else f"generate double v{j+1} = _n + {j}/8")
            lines += ["cexport excel using " + quote(fixture) + ", replace firstrow(variables) nolabel threads(4)"]
            command = "cimport excel using " + quote(fixture) + ", clear firstrow verbose"
        want_n = min(n, 200_000) if excel else n
        expected_lines = []
        for j in range(k):
            string_cell = case in ("strings", "strl") or (case == "mixed_strl" and j == k - 1)
            if string_cell and not args.constant:
                value = f"mod({j}+mod(_n-1,{block_rows}),997)"
                expected = f'"category_"+string({value},"%03.0f")+cond(mod({value},13)==0,","+char(34)+"quoted"+char(34),"")'
            elif string_cell or case == "excel_strings":
                expected = f'"category_{j:03d}"'
            else:
                expected = f"_n+{j}/8" if excel else (f"{1000+j}.125" if args.constant else f"{1000+j}+mod(_n-1,{block_rows})/8")
            expected_lines.append(f"assert v{j+1} == {expected}")
        # Establish the native dataset once, checking every generated value.
        # Repeated runs check the complete native data signature without
        # spending seconds rebuilding string expressions for each repetition.
        native_import = command.replace("cimport ", "import ", 1).replace(" verbose", "")
        lines += ["clear", native_import, *expected_lines, "quietly datasignature",
                  f"local signature_{case} `r(datasignature)'"]
        for rep in range(args.reps+1):
            order = args.threads if rep % 2 == 0 else list(reversed(args.threads))
            for threads in order:
                thread_option = "" if excel else f" threads({threads})"
                lines += ["clear", f"global CTOOLS_THREADS {threads}", f'di "IO_BEGIN,import,{case},{threads},{rep}"',
                          "timer clear 1", "timer on 1", command + thread_option,
                          "timer off 1", "quietly timer list 1",
                          f'di "IO_TIME,import,{case},{threads},{rep}," %12.6f r(t1)',
                          f"assert _N == {want_n}", f"assert c(k) == {k}"]
                lines += ["quietly datasignature", f'''assert "`r(datasignature)'" == "`signature_{case}'"''']
                if case == "strl":
                    lines.append("recast strL v*")
                if case == "mixed_strl":
                    lines.append(f"recast strL v{k}")
                if case == "formatted":
                    lines.append("format v* %12.3f")
                export = out / (case + ("_export.xlsx" if excel else "_export.csv"))
                export_command = "cexport " + ("excel" if excel else "delimited") + " using " + quote(export) + ", replace verbose nolabel"
                if excel:
                    export_command += " firstrow(variables)"
                if case == "formatted":
                    export_command += " datafmt"
                if not excel and os.name == "nt":
                    export_command += " crlf"
                lines += [f'di "IO_BEGIN,export,{case},{threads},{rep}"', "timer clear 1", "timer on 1",
                          export_command + f" threads({threads})", "timer off 1", "quietly timer list 1",
                          f'di "IO_TIME,export,{case},{threads},{rep}," %12.6f r(t1)']
        if not excel:
            reference = out / (case + "_native.csv")
            lines.append("export delimited using " + quote(reference) + ", replace nolabel" + (" datafmt" if case == "formatted" else ""))
        else:
            lines.append("import excel using " + quote(export) + ", clear firstrow")
            lines += [f"assert _N == {want_n}", f"assert c(k) == {k}"]
            for j in range(k):
                expected = f'"category_{j:03d}"' if case == "excel_strings" else f"_n+{j}/8"
                lines.append(f"assert v{j+1} == {expected}")
    lines += ['di "IO_INVESTIGATION_COMPLETE"']
    workload = ROOT / "benchmarks" / "io_investigation_generated.do"
    if workload.exists():
        raise FileExistsError(workload)
    workload.write_text("\n".join(lines) + "\n", encoding="utf-8")
    try:
        log = run_do(workload, out / "run.log", markers=["IO_INVESTIGATION_COMPLETE"])
    finally:
        shutil.move(str(workload), str(out / "workload.do"))
    records = re.findall(r"^IO_TIME,(\w+),(\w+),(\d+),(\d+),\s*([0-9.]+)$", log, re.M)
    expected = len(args.cases) * len(args.threads) * (args.reps+1) * 2
    if len(records) != expected:
        raise ValueError(f"Expected {expected} timing records, found {len(records)}")
    hashes = {case: hashlib.sha256((out / (case + "_export.csv")).read_bytes()).hexdigest()
              for case in args.cases if not case.startswith("excel")}
    for case, digest in hashes.items():
        assert digest == hashlib.sha256((out / (case + "_native.csv")).read_bytes()).hexdigest(), f"CSV output differs from Stata: {case}"
    pairs = [("numbers", "quoted"), ("strings", "strl")]
    if args.constant:
        pairs.append(("numbers", "formatted"))
    for left, right in pairs:
        if left in hashes and right in hashes:
            assert hashes[left] == hashes[right], f"Different CSV output: {left} versus {right}"
    (out / "output_hashes.json").write_text(json.dumps(hashes, indent=2))
    with (out / "timings.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["direction", "case", "threads", "rep", "seconds"])
        writer.writerows(records)
    for direction in ("import", "export"):
        for case in args.cases:
            values = []
            for threads in args.threads:
                samples = [float(t) for d,c,th,r,t in records if d == direction and c == case and int(th) == threads and int(r) > 0]
                values.append(f"{threads}t={statistics.median(samples):.3f}s")
            print(direction, case, " ".join(values))


if __name__ == "__main__":
    main()
