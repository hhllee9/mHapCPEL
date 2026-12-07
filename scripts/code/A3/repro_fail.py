"""Reproduce the A3 replicate whose CPEL fit went to (-5, 5) and evaluate the objective."""
import json
import sys

import numpy as np

sys.path.insert(0, "code/A3")
import run_a3 as A  # noqa: E402

d = np.load("results/A3_readplacement/runs/N10_rrbs_se100_reps200_seed20261207/results.npz")
err = np.abs(d["cpel"][..., 0] - d["truth"][:, None, None, 0])
erre = np.abs(d["emp"][..., 0] - d["truth"][:, None, None, 0])
ti, di, r = [int(v) for v in np.argwhere((err > 0.3) & (erre < 0.1))[0]]
windows = json.load(open("results/A3_readplacement/windows.json"))["windows"]["10"]
cfg = dict(N=10, layout="rrbs_se100", thetas=[tuple(t) for t in d["thetas"].tolist()],
           depths=d["depths"].tolist(), seed=20261207, windows=windows)
keys = (10, A.LAYOUTS.index("rrbs_se100"), ti, cfg["depths"][di], r)
rng = np.random.default_rng(A.seed_stream(cfg["seed"], *keys, 0))
w = windows[int(rng.integers(len(windows)))]
sampler, p = A.placement_model(w, "rrbs_se100")
K = max(1, int(round(cfg["depths"][di] / p.mean())))
cover = sampler(rng, K)
cover = cover[cover.any(axis=1)]
A.seed_globals(A.seed_stream(cfg["seed"], *keys, 1))
x = A.gen_xobs(np.array([10]), np.array(cfg["thetas"][ti]), reads=cover.shape[0])
xobs = np.where(cover, x, 0).astype(float)
print("theta", cfg["thetas"][ti], "depth", cfg["depths"][di], "rep", r, "reads", xobs.shape[0])
print("distinct read patterns:\n", np.unique(xobs, axis=0, return_counts=True))
n = np.array([10])
f0 = A.I.create_Llkhd(n, xobs)
f1 = A.create_Llkhd_weighted(n, xobs)
for t in ([-5, 5], [5, 5], [1, 1], [5, 0], [-5, 4.9], [-4, 5]):
    t = np.array(t, float)
    print(t, "original", f0(t), "collapsed", f1(t))
A.seed_globals(A.seed_stream(cfg["seed"], *keys, 2))
print("refit (same seed):", A.est_theta(n, xobs))
print("est_theta_sa (original objective, same seed):", end=" ")
A.seed_globals(A.seed_stream(cfg["seed"], *keys, 2))
print(A.I.est_theta_sa(n, xobs))

# trace: wrap the objective and record every evaluation of the original estimator
calls = []
f_orig = A.I.create_Llkhd(n, xobs)


def traced(t):
    v = f_orig(t)
    calls.append((np.array(t, float).copy(), v))
    return v


A.seed_globals(A.seed_stream(cfg["seed"], *keys, 2))
bounds = [(-5.0, 5.0)] * 2
out = A.I.hybrid_simulated_annealing(traced, bounds, max_iter=1000, initial_temp=10, cooling_rate=0.98,
                                     local_search_interval=50, f_tol=1e-6)
print("result", out, "evaluations", len(calls))
for k, (t, v) in enumerate(calls[:8]):
    print(k, np.round(t, 4), v)
vals = np.array([v for _, v in calls])
print("best value seen", vals.min(), "at", calls[int(vals.argmin())][0])
