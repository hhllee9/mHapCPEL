"""How much the final local search of est_theta_sa changed the stored fits (the numbers in the response
letter and in the estimator note): per block of A1 (S1 complete reads; S2 by missingness level) and for
scenario M of A4, the number of fits, of fits changed, of fits whose log-likelihood rose by more than
1e-3 and 0.1, of fits whose model-based metrics moved by more than 0.01, and of test decisions at
P <= 0.05 that flipped.

Reads the updated runs of polish_runs.py (results.npz with theta_hat, theta_hat_sa, polish_gap,
polish_dmetric, model_p and model_p_sa).

Usage (from scripts/, env cpel):
  python code/fix/polish_summary.py results/A1_simulations_fix/runs results/A4_readpair_fix/runs
"""
import sys
from pathlib import Path

import numpy as np

COLS = ["fits", "changed", "gap_gt_1e-3", "gap_gt_0.1", "dmetric_gt_0.01", "flips", "tests"]


def counts(z, sl):
    g, m = z["polish_gap"][sl], z["polish_dmetric"][sl]
    changed = np.any(z["theta_hat"][sl] != z["theta_hat_sa"][sl], axis=-1)
    flips = (z["model_p"][sl] <= 0.05) != (z["model_p_sa"][sl] <= 0.05)
    return np.array([g.size, changed.sum(), (g > 1e-3).sum(), (g > 0.1).sum(),
                     (np.nan_to_num(m) > 0.01).sum(), flips.sum(), flips.size])


def main():
    a1, a4 = Path(sys.argv[1]), Path(sys.argv[2])
    rows = {}
    for d in sorted(a1.iterdir()):
        if not (d / "results.npz").exists():
            continue
        z = np.load(d / "results.npz")
        if "miss" in d.name:                         # block S2: axis 1 is the missingness level
            for li, lev in enumerate(z["missing"]):
                key = f"A1 S2 {int(lev)}% missing"
                rows[key] = rows.get(key, 0) + counts(z, (slice(None), li))
        else:
            rows["A1 S1 complete reads"] = rows.get("A1 S1 complete reads", 0) + counts(z, (slice(None),))
    for d in sorted(a4.iterdir()):
        if not (d / "results.npz").exists():
            continue
        z = np.load(d / "results.npz")
        for li, lev in enumerate(z["missing"]):
            key = f"A4 M {int(lev)}% missing"
            rows[key] = rows.get(key, 0) + counts(z, (slice(None), li))
    print("setting," + ",".join(COLS) + ",pct_gap_gt_1e-3")
    for k in sorted(rows, key=lambda s: (s.split()[0], s.split()[1], int(s.split()[2].rstrip("%")) if "%" in s else -1)):
        v = rows[k]
        print(k + "," + ",".join(str(int(x)) for x in v) + f",{100 * v[2] / v[0]:.2f}")


if __name__ == "__main__":
    main()
