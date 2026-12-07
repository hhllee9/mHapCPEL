"""Compare two CSV tables written by the same script (old runs vs recomputed runs).

Rows are matched by their non-numeric columns plus the numeric columns named with --key; for every
other numeric column the script reports how many cells differ and the largest absolute difference,
and prints the rows with the largest differences.

Usage: python compare_tables.py old.csv new.csv [--key col ...] [--top 8]
"""
import argparse
import csv
import math


def num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("old")
    ap.add_argument("new")
    ap.add_argument("--key", nargs="*", default=[])
    ap.add_argument("--top", type=int, default=8)
    ap.add_argument("--tol", type=float, default=0.0)
    a = ap.parse_args()
    old = list(csv.DictReader(open(a.old)))
    new = list(csv.DictReader(open(a.new)))
    cols = list(old[0].keys())
    textcols = [c for c in cols if num(old[0][c]) is None and c not in a.key]
    keycols = textcols + a.key
    valcols = [c for c in cols if c not in keycols]
    key = lambda r: tuple(r[c] for c in keycols)
    om, nm = {key(r): r for r in old}, {key(r): r for r in new}
    print(f"{a.old.split('/')[-1]}: {len(old)} rows old, {len(new)} new, {len(set(om) & set(nm))} matched; "
          f"keys {keycols}")
    diffs = []
    for c in valcols:
        n_diff, mx = 0, 0.0
        for k in set(om) & set(nm):
            x, y = num(om[k][c]), num(nm[k][c])
            if x is None or y is None or (math.isnan(x) and math.isnan(y)):
                if (om[k][c] or "") != (nm[k][c] or ""):
                    n_diff += 1
                continue
            d = abs(x - y)
            if d > a.tol:
                n_diff += 1
                mx = max(mx, d)
                diffs.append((d, c, k, x, y))
        if n_diff:
            print(f"  {c}: {n_diff} cells differ, max |diff| {mx:.4g}")
    for d, c, k, x, y in sorted(diffs, key=lambda t: -t[0])[:a.top]:
        print(f"    {c} {dict(zip(keycols, k))}: {x:.6g} -> {y:.6g}")
    if not diffs:
        print("  no numeric differences")


if __name__ == "__main__":
    main()
