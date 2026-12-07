"""How often does est_theta_sa stop short of the maximum likelihood? (A3 diagnostics)

For a random sample of replicates of every A3 run, the reads are regenerated (same seeds),
the objective (minus log marginal likelihood) is evaluated at the stored estimate and at a
reference optimum found by Powell searches from six starting points (the stored estimate
included), and the metrics are recomputed at the reference optimum.

Usage (from scripts/, env cpel):
  python code/A3/check_optimum.py results/A3_readplacement/runs results/A3_readplacement/tables \
      --per-run 600 --workers 32
"""
import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import csv  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_a3 as A  # noqa: E402

STARTS = [(0, 0), (3, 3), (-3, 3), (3, -3), (-3, -3)]
WINDOWS = {}


def regenerate(cfg, ti, di, r):
    keys = (cfg["N"], A.LAYOUTS.index(cfg["layout"]), ti, cfg["depths"][di], r)
    rng = np.random.default_rng(A.seed_stream(cfg["seed"], *keys, 0))
    ws = WINDOWS[cfg["N"]]
    w = ws[int(rng.integers(len(ws)))]
    sampler, p = A.placement_model(w, cfg["layout"])
    K = max(1, int(round(cfg["depths"][di] / p.mean())))
    cover = sampler(rng, K)
    cover = cover[cover.any(axis=1)]
    A.seed_globals(A.seed_stream(cfg["seed"], *keys, 1))
    x = A.gen_xobs(np.array([cfg["N"]]), np.array(cfg["thetas"][ti], float), reads=cover.shape[0])
    return np.where(cover, x, 0).astype(float)


def check(task):
    cfg, ti, di, r, th_sa = task
    n = np.array([cfg["N"]])
    xobs = regenerate(cfg, ti, di, r)
    f = A.create_Llkhd_weighted(n, xobs)
    bounds = [(-A.I.ETA_MAX_ABS, A.I.ETA_MAX_ABS)] * 2
    best_x, best_f = np.array(th_sa, float), f(np.array(th_sa, float))
    f_sa = best_f
    for s in [tuple(th_sa)] + STARTS:
        res = minimize(f, np.array(s, float), bounds=bounds, method="Powell")
        if np.isfinite(res.fun) and res.fun < best_f:
            best_x, best_f = res.x.copy(), float(res.fun)
    return dict(N=cfg["N"], layout=cfg["layout"], alpha=cfg["thetas"][ti][0], beta=cfg["thetas"][ti][1],
                depth=cfg["depths"][di], rep=r, reads=xobs.shape[0], f_sa=f_sa, f_ref=best_f,
                gap=f_sa - best_f, a_sa=th_sa[0], b_sa=th_sa[1], a_ref=best_x[0], b_ref=best_x[1],
                **{f"{m}_sa": v for m, v in zip(A.METRICS, A.model_values(n, np.array(th_sa, float)))},
                **{f"{m}_ref": v for m, v in zip(A.METRICS, A.model_values(n, best_x))})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("rundir")
    ap.add_argument("outdir")
    ap.add_argument("--per-run", type=int, default=600)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    root = Path(a.rundir).parents[0]
    allw = json.load(open(root / "windows.json"))["windows"]
    for k, v in allw.items():
        WINDOWS[int(k)] = v
    rng = np.random.default_rng(a.seed)
    tasks = []
    for d in sorted(Path(a.rundir).iterdir()):
        if not (d / "results.npz").exists():
            continue
        meta = json.loads((d / "metadata.json").read_text())
        res = np.load(d / "results.npz")
        cfg = dict(N=meta["N"], layout=meta["layout"], thetas=[tuple(t) for t in meta["thetas"]],
                   depths=meta["depths"], seed=meta["seed"])
        T, D, R = res["n_reads"].shape
        for flat in rng.choice(T * D * R, size=a.per_run, replace=False):
            ti, di, r = np.unravel_index(flat, (T, D, R))
            tasks.append((cfg, int(ti), int(di), int(r), res["theta_hat"][ti, di, r].tolist()))
    with mp.get_context("fork").Pool(a.workers) as pool:
        rows = pool.map(check, tasks, chunksize=4)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "optimum_check.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    gap = np.array([r["gap"] for r in rows])
    print(f"{len(rows)} replicates; objective gap (stored - reference): median {np.median(gap):.2e}, "
          f"> 1e-3: {(gap > 1e-3).sum()}, > 0.1: {(gap > 0.1).sum()}, > 1: {(gap > 1).sum()}")
    for m in A.METRICS:
        dm = np.array([abs(r[f"{m}_sa"] - r[f"{m}_ref"]) for r in rows])
        print(f"  {m}: |stored - reference| median {np.median(dm):.1e}, 99th pct {np.percentile(dm, 99):.1e}, "
              f"max {dm.max():.3f}, > 0.01 in {(dm > 0.01).sum()}")
    for r in sorted(rows, key=lambda r: -r["gap"])[:8]:
        print(f"  gap {r['gap']:.3g}: N={r['N']} {r['layout']} theta=({r['alpha']}, {r['beta']}) d={r['depth']} "
              f"reads={r['reads']} sa=({r['a_sa']:.2f}, {r['b_sa']:.2f}) ref=({r['a_ref']:.2f}, {r['b_ref']:.2f})")


if __name__ == "__main__":
    main()
