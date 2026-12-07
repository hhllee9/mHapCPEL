"""Recompute stored A1-format runs with the fixed est_theta_sa (final local search).

The fix in mHapCPEL leaves hybrid_simulated_annealing and its random numbers unchanged and adds a
deterministic final local search (Inference.polish_estimate). The fixed estimate of every sample is
therefore polish_estimate(stored estimate), which this script computes from the stored reads, and the
model-based tests are rerun with their original seeds (stage 3 of run_sim.py). Empirical metrics and
tests do not involve the fit and are copied unchanged, as are qfdrp_pair.npz/json.

--verify K reruns the full fixed est_theta_sa with its original seed for K random samples per run and
checks that it returns exactly the polished stored estimate, and reruns the tests of one replicate
with the stored estimates to check that they reproduce the stored P values.

Usage (from scripts/, env cpel):
  python code/fix/polish_runs.py results/A1_simulations/runs results/A1_simulations_fix/runs --workers 32
"""
import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import shutil  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "code" / "mHapCPEL_fix" / "src"
sys.path.insert(0, str(SRC))
# import the fixed modules first so that run_sim.py picks up these copies
import Inference as I  # noqa: E402
import HypothesisTesting as H  # noqa: E402
import ObservedMetrics  # noqa: E402,F401
import Simulations  # noqa: E402,F401
import Simulations_missing  # noqa: E402,F401

sys.path.insert(0, str(ROOT / "code" / "sim"))
import run_sim as R  # noqa: E402

assert R.I is I and hasattr(I, "polish_estimate"), "run_sim.py did not pick up the fixed Inference module"

CFG, Z = {}, {}


def tests(n, th1, th2, r, li):
    R.seed_globals(R.seed_stream(CFG["seed"], r, 3, li))
    if CFG["mode"] == "unmat":
        res = H.unmat_tests(n, th1, th2, Lmax=CFG["perms"], test_types=[k.lower() for k in R.MODEL_METRICS])
    else:
        res = H.mat_tests(n, th1, th2, Lmax=CFG["perms"],
                          test_types=[k.lower() for k in R.MODEL_METRICS if k != "PDM"])
    stat = np.full(len(R.MODEL_METRICS), np.nan)
    p = np.full(len(R.MODEL_METRICS), np.nan)
    for j, k in enumerate(R.MODEL_METRICS):
        if k.lower() in res:
            stat[j], p[j] = res[k.lower()]
    return stat, p


def reads(r, li, g, s):
    k = int(Z["n_reads"][r, g, s])
    return Z["xobs"][r, li, g, s, :k].astype(float)


def polish_rep(r):
    n = np.asarray(CFG["n"], int)
    bounds = [(-I.ETA_MAX_ABS, I.ETA_MAX_ABS)] * (len(n) + 1)
    th_old = Z["theta_hat"][r]
    Lv, _, m, _ = th_old.shape
    th_new, mv = th_old.copy(), Z["model_values"][r].copy()
    gap = np.zeros((Lv, 2, m))
    dmet = np.zeros((Lv, 2, m))
    for li in range(Lv):
        for g in range(2):
            for s in range(m):
                if n.sum() == 1:
                    continue
                f = I.create_Llkhd(n, reads(r, li, g, s))
                t = I.polish_estimate(f, th_old[li, g, s], bounds)
                th_new[li, g, s] = t
                gap[li, g, s] = f(th_old[li, g, s]) - f(t)
                mv[li, g, s] = R.model_values(n, t)
                dmet[li, g, s] = np.max(np.abs(mv[li, g, s] - Z["model_values"][r, li, g, s]))
    stat, p = Z["model_stat"][r].copy(), Z["model_p"][r].copy()
    for li in range(Lv):
        if not np.array_equal(th_new[li], th_old[li]):
            stat[li], p[li] = tests(n, th_new[li, 0], th_new[li, 1], r, li)
    return r, th_new, mv, stat, p, gap, dmet


def verify_fit(task):
    r, li, g, s = task
    n = np.asarray(CFG["n"], int)
    bounds = [(-I.ETA_MAX_ABS, I.ETA_MAX_ABS)] * (len(n) + 1)
    x = reads(r, li, g, s)
    R.seed_globals(R.seed_stream(CFG["seed"], r, 2, li, g, s))
    full = np.asarray(I.est_theta_sa(n, x), float)
    pol = I.polish_estimate(I.create_Llkhd(n, x), Z["theta_hat"][r, li, g, s], bounds)
    return bool(np.array_equal(full, pol))


def verify_tests(r):
    n = np.asarray(CFG["n"], int)
    ok = True
    for li in range(Z["theta_hat"].shape[1]):
        _, p = tests(n, Z["theta_hat"][r, li, 0], Z["theta_hat"][r, li, 1], r, li)
        ok &= bool(np.array_equal(np.nan_to_num(p, nan=-1), np.nan_to_num(Z["model_p"][r, li], nan=-1)))
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs_in")
    ap.add_argument("runs_out")
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--verify", type=int, default=3)
    ap.add_argument("--only", default="", help="substring of the run names to process")
    a = ap.parse_args()
    out_root = Path(a.runs_out)
    out_root.mkdir(parents=True, exist_ok=True)
    report = []
    for d in sorted(Path(a.runs_in).iterdir()):
        if not (d / "results.npz").exists() or a.only not in d.name:
            continue
        od = out_root / d.name
        if (od / "results.npz").exists():
            print(f"skip {d.name} (done)")
            continue
        t0 = time.time()
        meta = json.loads((d / "metadata.json").read_text())
        CFG.clear()
        CFG.update(meta)
        Z.clear()
        Z.update(dict(np.load(d / "results.npz")))
        reps = Z["theta_hat"].shape[0]
        rng = np.random.default_rng(20261207)
        Lv, m = Z["theta_hat"].shape[1], Z["theta_hat"].shape[3]
        vt = [(int(rng.integers(reps)), int(rng.integers(Lv)), int(rng.integers(2)), int(rng.integers(m)))
              for _ in range(a.verify)]
        with mp.get_context("fork").Pool(a.workers) as pool:
            ver_fit = pool.map(verify_fit, vt) if vt else []
            ver_test = pool.map(verify_tests, [vt[0][0]]) if vt else []
            res = pool.map(polish_rep, range(reps), chunksize=4)
        res.sort(key=lambda t: t[0])
        new = dict(Z)
        new["theta_hat_sa"] = Z["theta_hat"]
        new["model_values_sa"] = Z["model_values"]
        new["model_stat_sa"] = Z["model_stat"]
        new["model_p_sa"] = Z["model_p"]
        new["theta_hat"] = np.stack([t[1] for t in res])
        new["model_values"] = np.stack([t[2] for t in res])
        new["model_stat"] = np.stack([t[3] for t in res])
        new["model_p"] = np.stack([t[4] for t in res])
        new["polish_gap"] = np.stack([t[5] for t in res])
        new["polish_dmetric"] = np.stack([t[6] for t in res])
        od.mkdir(parents=True, exist_ok=True)
        tmp = od / "results.tmp.npz"
        np.savez_compressed(tmp, **new)
        for f in ("qfdrp_pair.npz", "qfdrp_pair.json"):
            if (d / f).exists():
                shutil.copy2(d / f, od / f)
        gap, dm = new["polish_gap"], new["polish_dmetric"]
        p_old, p_new = Z["model_p"], new["model_p"]
        flips = int(np.sum((p_old <= 0.05) != (p_new <= 0.05)))
        info = dict(source=str(d), fix="Inference.polish_estimate applied to the stored est_theta_sa estimates; "
                    "model-based tests rerun with their original seeds",
                    fits=int(gap.size), gap_gt_1e6=int(np.sum(gap > 1e-6)), gap_gt_1e3=int(np.sum(gap > 1e-3)),
                    gap_gt_01=int(np.sum(gap > 0.1)), gap_max=float(gap.max()),
                    dmetric_gt_1e3=int(np.sum(dm > 1e-3)), dmetric_gt_001=int(np.sum(dm > 0.01)),
                    dmetric_max=float(dm.max()), rejection_flips=flips, tests=int(np.isfinite(p_new).sum()),
                    verify_fit_identical=f"{sum(ver_fit)}/{len(ver_fit)}",
                    verify_tests_identical=f"{sum(ver_test)}/{len(ver_test)}",
                    seconds=round(time.time() - t0, 1))
        meta_out = dict(meta, polish=info)
        (od / "metadata.json").write_text(json.dumps(meta_out, indent=2))
        tmp.replace(od / "results.npz")
        report.append(dict(run=d.name, **{k: v for k, v in info.items() if k not in ("source", "fix")}))
        print(json.dumps(report[-1]), flush=True)
    if report:
        keys = list(report[0].keys())
        with open(out_root.parent / "polish_report.csv", "a") as fh:
            if fh.tell() == 0:
                fh.write(",".join(keys) + "\n")
            for row in report:
                fh.write(",".join(str(row[k]) for k in keys) + "\n")


if __name__ == "__main__":
    main()
