"""Summarize frozen-build I/O runs; verify matching workloads and CSV output.

python benchmarks/compare_io.py OUTPUT --before RUN [RUN ...] --after RUN [RUN ...]
Warm-ups (rep 0) are excluded. Timings include the ado and plugin command.
"""
import argparse
import csv
import json
from pathlib import Path
import statistics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--before", nargs="+", type=Path, required=True)
    parser.add_argument("--after", nargs="+", type=Path, required=True)
    args = parser.parse_args()
    records = {"before": {}, "after": {}}
    manifests = {}
    workload = None
    expected_hashes = None
    for label in records:
        manifests[label] = []
        for folder in getattr(args, label):
            manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
            shape = {key: manifest[key] for key in ("rows", "columns", "threads", "cases", "constant")}
            shape["isolate"] = bool(manifest.get("isolate"))
            if workload is None:
                workload = shape
            if shape != workload:
                raise ValueError(f"Different workloads: {folder}")
            hashes = json.loads((folder / "output_hashes.json").read_text())
            if expected_hashes is None:
                expected_hashes = hashes
            if hashes != expected_hashes:
                raise ValueError(f"CSV output changed: {folder}")
            rows = list(csv.DictReader((folder / "timings.csv").open(newline="")))
            expected = len(shape["cases"]) * len(shape["threads"]) * (manifest["reps"] + 1) * 2
            if len(rows) != expected:
                raise ValueError(f"Incomplete timings: {folder}")
            seen = set()
            for row in rows:
                key = (row["direction"], row["case"], int(row["threads"]))
                unique = (*key, int(row["rep"]))
                if unique in seen:
                    raise ValueError(f"Duplicate timing: {folder}: {unique}")
                seen.add(unique)
                if int(row["rep"]) > 0:
                    records[label].setdefault(key, []).append(float(row["seconds"]))
            manifests[label].append({"folder": str(folder), **manifest})
    if records["before"].keys() != records["after"].keys():
        raise ValueError("Different comparisons")
    args.output.mkdir(parents=True, exist_ok=True)
    table = []
    for key, before in sorted(records["before"].items()):
        after = records["after"][key]
        b, a = statistics.median(before), statistics.median(after)
        table.append((*key, len(before), len(after), b, a, b / a,
                      min(before), max(before), min(after), max(after)))
    with (args.output / "comparison.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["direction", "case", "threads", "before_samples", "after_samples",
                         "before_seconds", "after_seconds", "speedup", "before_min", "before_max", "after_min", "after_max"])
        writer.writerows(table)
    (args.output / "manifest.json").write_text(json.dumps(manifests, indent=2), encoding="utf-8")
    (args.output / "output_hashes.json").write_text(json.dumps(expected_hashes, indent=2))
    for direction, case, threads, nb, na, before, after, speedup, *_ in table:
        print(f"{direction:6} {case:14} {threads:2}t {before:.3f}s -> {after:.3f}s  {speedup:.2f}x  ({nb}/{na} samples)")


if __name__ == "__main__":
    main()
