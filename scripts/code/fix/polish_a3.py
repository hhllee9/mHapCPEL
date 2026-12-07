"""Recompute the A3 runs with the fixed est_theta_sa (final local search).

A3 fitted CPEL with hybrid_simulated_annealing on the collapsed objective (run_a3.est_theta). The fix
adds Inference.polish_estimate after the unchanged annealing run, so the fixed estimate of every
replicate is polish_estimate(stored estimate) on the regenerated reads (same seeds as run_a3.py). The
CPEL-based metrics are recomputed from it; reads, empirical metrics and truth are copied unchanged.
--verify K reruns the full fixed estimator with its original seed for K random replicates per run.

Usage (from scripts/, env cpel):
  python code/fix/polish_a3.py results/A3_readplacement results/A3_readplacement_fix --workers 32
"""
import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "mHapCPEL_fix" / "src"))
import Inference as I  # noqa: E402  (fixed module; run_a3 picks up this copy)

sys.path.insert(0, str(ROOT / "code" / "A3"))
import check_optimum as C  # noqa: E402
import run_a3 as A  # noqa: E402

assert A.I is I and hasattr(I, "polish_estimate"), "run_a3.py did not pick up the fixed Inference module"
CFG, RES = {}, {}
BOUNDS = [(-I.ETA_MAX_ABS, I.ETA_MAX_ABS)] * 2


def fixed_est_theta(n, xobs):
    """run_a3.est_theta followed by the final local search of the fixed est_theta_sa."""
    L = A.create_Llkhd_weighted(n, xobs)
    th = I.hybrid_simulated_annealing(L, BOUNDS, max_iter=1000, initial_temp=10, cooling_rate=0.98,
                                      local_search_interval=50, f_tol=1e-6)
    return I.polish_estimate(L, th, BOUNDS)


def task(key):
    ti, di, r = key
    n = np.array([CFG["N"]])
    th_old = RES["theta_hat"][ti, di, r]
    if not np.all(np.isfinite(th_old)):
        return key, th_old, RES["cpel"][ti, di, r], 0.0
    x = C.regenerate(CFG, ti, di, r)
    L = A.create_Llkhd_weighted(n, x)
    th = I.polish_estimate(L, th_old, BOUNDS)
    if np.array_equal(th, th_old):
        return key, th_old, RES["cpel"][ti, di, r], 0.0
    return key, th, np.array(A.model_values(n, th)), float(L(th_old) - L(th))


def verify(key):
    """The stored estimate is reproduced by the annealing run, and the full fixed estimator equals its polish."""
    ti, di, r = key
    n = np.array([CFG["N"]])
    x = C.regenerate(CFG, ti, di, r)
    L = A.create_Llkhd_weighted(n, x)
    seed = A.seed_stream(CFG["seed"], CFG["N"], A.LAYOUTS.index(CFG["layout"]), ti, CFG["depths"][di], r, 2)
    A.seed_globals(seed)
    sa = np.asarray(I.hybrid_simulated_annealing(L, BOUNDS, max_iter=1000, initial_temp=10, cooling_rate=0.98,
                                                 local_search_interval=50, f_tol=1e-6), float)
    A.seed_globals(seed)
    full = np.asarray(fixed_est_theta(n, x), float)
    pol = I.polish_estimate(L, RES["theta_hat"][ti, di, r], BOUNDS)
    return bool(np.array_equal(sa, RES["theta_hat"][ti, di, r]) and np.array_equal(full, pol))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root_in")
    ap.add_argument("root_out")
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--verify", type=int, default=4)
    a = ap.parse_args()
    rin, rout = Path(a.root_in), Path(a.root_out)
    for k, v in json.load(open(rin / "windows.json"))["windows"].items():
        C.WINDOWS[int(k)] = v
    (rout / "runs").mkdir(parents=True, exist_ok=True)
    rows = []
    for d in sorted((rin / "runs").iterdir()):
        if not (d / "results.npz").exists():
            continue
        od = rout / "runs" / d.name
        if (od / "results.npz").exists():
            print(f"skip {d.name} (done)")
            continue
        t0 = time.time()
        meta = json.loads((d / "metadata.json").read_text())
        CFG.clear()
        CFG.update(N=meta["N"], layout=meta["layout"], thetas=meta["thetas"], depths=meta["depths"], seed=meta["seed"])
        RES.clear()
        RES.update(dict(np.load(d / "results.npz")))
        T, D, R = RES["n_reads"].shape
        keys = [(ti, di, r) for ti in range(T) for di in range(D) for r in range(R)]
        rng = np.random.default_rng(20261207)
        vkeys = [keys[i] for i in rng.choice(len(keys), size=a.verify, replace=False)]
        with mp.get_context("fork").Pool(a.workers) as pool:
            ver = pool.map(verify, vkeys)
            out = pool.map(task, keys, chunksize=16)
        new = dict(RES)
        new["theta_hat_sa"], new["cpel_sa"] = RES["theta_hat"], RES["cpel"]
        th, cp, gap = RES["theta_hat"].copy(), RES["cpel"].copy(), np.zeros((T, D, R))
        for (ti, di, r), t, c, g in out:
            th[ti, di, r], cp[ti, di, r], gap[ti, di, r] = t, c, g
        new["theta_hat"], new["cpel"], new["polish_gap"] = th, cp, gap
        od.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(od / "results.npz", **new)
        dm = np.nanmax(np.abs(cp - RES["cpel"]), axis=-1)
        info = dict(fits=len(keys), changed=int(np.sum(np.any(th != RES["theta_hat"], axis=-1))),
                    gap_gt_1e3=int(np.sum(gap > 1e-3)), gap_gt_01=int(np.sum(gap > 0.1)), gap_max=float(gap.max()),
                    dmetric_gt_1e3=int(np.sum(dm > 1e-3)), dmetric_gt_001=int(np.sum(dm > 0.01)),
                    dmetric_max=float(np.nanmax(dm)), verify_identical=f"{sum(ver)}/{len(ver)}",
                    seconds=round(time.time() - t0, 1))
        (od / "metadata.json").write_text(json.dumps(dict(meta, polish=dict(
            info, fix="Inference.polish_estimate applied to the stored estimates (code/fix/polish_a3.py)")), indent=2))
        rows.append(dict(run=d.name, **info))
        print(json.dumps(rows[-1]), flush=True)
    if rows:
        with open(rout / "polish_report.csv", "a") as fh:
            if fh.tell() == 0:
                fh.write(",".join(rows[0].keys()) + "\n")
            for row in rows:
                fh.write(",".join(str(v) for v in row.values()) + "\n")


if __name__ == "__main__":
    main()
