"""Try extra refinements on the replicates where the default Powell polish stays off the optimum.

Usage (from scripts/, env cpel): python code/A3/check_residual.py results/A3_readplacement
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_optimum as C  # noqa: E402
import check_polish as P  # noqa: E402
import run_a3 as A  # noqa: E402

root = Path(sys.argv[1])
for k, v in json.load(open(root / "windows.json"))["windows"].items():
    C.WINDOWS[int(k)] = v
metas = {}
for d in sorted((root / "runs").iterdir()):
    if (d / "metadata.json").exists():
        m = json.loads((d / "metadata.json").read_text())
        metas[(m["N"], m["layout"])] = m
rows = [r for r in csv.DictReader(open(root / "tables" / "polish_check.csv")) if float(r["gap_d"]) > 1e-3
        and float(r["gap_sa"]) < 100]
bounds = [(-5.0, 5.0)] * 2
for r in rows:
    cfg = metas[(int(r["N"]), r["layout"])]
    ti = [tuple(t) for t in cfg["thetas"]].index((float(r["alpha"]), float(r["beta"])))
    di = cfg["depths"].index(int(r["depth"]))
    x = C.regenerate(cfg, ti, di, int(r["rep"]))
    n = np.array([cfg["N"]])
    f = A.create_Llkhd_weighted(n, x)
    sa = np.array([float(r["a_sa"]), float(r["b_sa"])])
    fr = float(r["f_ref"])
    print(f"N={r['N']} {r['layout']} theta=({r['alpha']}, {r['beta']}) d={r['depth']} reads={x.shape[0]}: "
          f"f_sa - f_ref {f(sa) - fr:.4g}, ref ({float(r['a_ref']):.3f}, {float(r['b_ref']):.3f})")
    xd, fd = P.polish(f, sa, bounds, None)
    res = minimize(f, xd, bounds=bounds, method="L-BFGS-B")
    print(f"  Powell polish ({xd[0]:.3f}, {xd[1]:.3f}) gap {fd - fr:.3g}; then L-BFGS-B ({res.x[0]:.3f}, {res.x[1]:.3f}) "
          f"gap {res.fun - fr:.3g}")
    for s in [(0, 0), (0, 4.5), (3, 3), (-3, 3), (3, -3), (-3, -3), (-2, 2), (2, 2)]:
        xp, vp = P.powell(f, s, bounds, None)
        print(f"  Powell from {s}: ({xp[0]:.3f}, {xp[1]:.3f}) gap {vp - fr:.3g}")
    # profile of the objective along beta at the best alpha for each beta
    for b in (1.0, 1.7, 2.0, 3.0, 4.0, 5.0):
        rb = minimize(lambda a: f(np.array([a[0], b])), [0.0], bounds=[(-5, 5)], method="L-BFGS-B")
        print(f"    beta {b}: min over alpha {rb.fun - fr:.4g} at alpha {rb.x[0]:.3f}")
