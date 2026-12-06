"""A8: compare mHapSuite stat reruns with the submitted CCLE output, column by column.

Usage (from scripts/): python code/A8/compare_stat.py <submitted.txt> <rerun.tsv> [<rerun.tsv> ...]
Prints, for each rerun, the number of promoters at which each column agrees with the
submitted file (numbers equal within 1e-6, NaN equal to NaN) and writes the same table
as TSV next to the first rerun (compare_<sample>.tsv).
"""
import csv
import math
import os
import sys

COLS = ["nReads", "mBase", "cBase", "tBase", "K4plus", "nDR", "nMR", "nCPG", "nPairs",
        "MM", "MCR", "CHALM"]


def read(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows


def num(x):
    try:
        return float(x)
    except ValueError:
        return math.nan


def same(a, b):
    a, b = num(a), num(b)
    if math.isnan(a) and math.isnan(b):
        return True
    return abs(a - b) <= 1e-6


def main():
    sub = read(sys.argv[1])
    out_rows = []
    for path in sys.argv[2:]:
        run = read(path)
        name = os.path.basename(path)
        if len(run) != len(sub):
            print(f"{name}: {len(run)} rows, submitted {len(sub)}; skipped")
            continue
        pos_ok = sum(r["chr"] == s["chr"] and r["start"] == s["start"] and r["end"] == s["end"]
                     for r, s in zip(run, sub))
        row = {"rerun": name, "rows": len(sub), "coordinates": pos_ok}
        for c in COLS:
            if c not in run[0]:
                row[c] = "absent"
                continue
            row[c] = sum(same(r[c], s[c]) for r, s in zip(run, sub))
        # where the metric columns disagree, is it only a missing versus reported difference?
        for c in ("MM", "MCR", "CHALM"):
            if c in run[0]:
                row[f"{c}_reported_rerun_only"] = sum(not math.isnan(num(r[c])) and math.isnan(num(s[c]))
                                                      for r, s in zip(run, sub))
                row[f"{c}_reported_submitted_only"] = sum(math.isnan(num(r[c])) and not math.isnan(num(s[c]))
                                                          for r, s in zip(run, sub))
        out_rows.append(row)
        print(row)
    if out_rows:
        sample = os.path.basename(sys.argv[1]).split(".")[0]
        dest = os.path.join(os.path.dirname(sys.argv[2]), f"compare_{sample}.tsv")
        keys = list(out_rows[0].keys())
        with open(dest, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
            w.writeheader()
            w.writerows(out_rows)
        print(f"-> {dest}")


if __name__ == "__main__":
    main()
