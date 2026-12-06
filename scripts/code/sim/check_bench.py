"""Check that the full A1 runs reproduce the benchmark runs replicate by replicate.

The benchmark (results/A1_simulations/bench) ran 8 replicates of 4 settings on 4 workers;
the full runs used 1,000 replicates on 64 workers. Because every replicate draws from its own
seeded stream, replicates 0-7 of a full run must equal the benchmark exactly.

Usage (from scripts/):  python code/sim/check_bench.py [bench_dir] [runs_dir]
Writes results/A1_simulations/tables/A1_bench_check.csv and exits 1 on any mismatch.
"""
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
ARRAYS = ["n_reads", "xobs", "theta_hat", "model_values", "obs_values",
          "model_stat", "model_p", "obs_stat", "obs_p"]


def same(a, b):
    """Exact equality, NaN equal to NaN."""
    if a.shape != b.shape:
        return False
    if np.issubdtype(a.dtype, np.floating):
        return bool(np.array_equal(a, b, equal_nan=True))
    return bool(np.array_equal(a, b))


def main():
    bench = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results" / "A1_simulations" / "bench"
    runs = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "A1_simulations" / "runs"
    rows, bad = [], 0
    for b in sorted(bench.iterdir()):
        r = runs / b.name
        if not (r / "results.npz").exists():
            rows.append(dict(setting=b.name, status="no full run yet"))
            continue
        zb, zr = np.load(b / "results.npz"), np.load(r / "results.npz")
        k = zb["obs_p"].shape[0]
        diff = [a for a in ARRAYS if not same(zb[a], zr[a][:k])]
        bad += bool(diff)
        rows.append(dict(setting=b.name, status="identical" if not diff else "MISMATCH",
                         replicates=k, arrays_checked=len(ARRAYS), mismatched=";".join(diff)))
    out = ROOT / "results" / "A1_simulations" / "tables" / "A1_bench_check.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    keys = ["setting", "status", "replicates", "arrays_checked", "mismatched"]
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows([{k: x.get(k, "") for k in keys} for x in rows])
    for x in rows:
        print(x)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
