"""CPEL fits of the CCLE promoter windows (analysis A6, step 2).

For every window of extract_windows.py and every cell line in which the window has at least --min-k4
reads covering >= 4 of its CpG sites (the lines that enter the association tests), the CPEL model with
one alpha and one beta (K = 1) is fitted to the observed reads by maximum marginal likelihood, with the
optimizer of est_theta_sa in mHapCPEL 6d8e3eb: hybrid simulated annealing (same settings) followed by
polish_estimate, over [-5, 5] for each parameter. The objective is the marginal likelihood of
create_Llkhd, computed by enumerating the 2^N states with identical reads collapsed (a6lib.Window.nll);
--check compares it with create_Llkhd, the population metrics with the closed forms of mHapCPEL, and the
empirical metrics with ObservedMetrics.compute_region_metrics.

Each fit has its own random number stream, seeded by (--seed, window, line).

Output (npz): theta (windows x lines x 2; NaN where the line is not fitted), nll, the empirical metrics
of the real reads (MML, MCR, S = MML + MCR, CHALM from reads with >= 4 CpG sites), n_reads and n_reads4
(reads covering >= 1 and >= 4 window CpG sites), and the window genes.

Usage (from ~/CPEL, env cpel; MHAPCPEL_SRC = the src folder of mHapCPEL 6d8e3eb):
  python code/A6/fit_windows.py --check results/A6_expression/windows_N10.pkl
  python code/A6/fit_windows.py results/A6_expression/windows_N10.pkl results/A6_expression/fits_N10.npz \
      --workers 64 --seed 2026120706
"""
import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import pickle  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SRC = Path(os.environ.get("MHAPCPEL_SRC", ROOT / "code" / "mHapCPEL_fix" / "src")).resolve()
sys.path.insert(0, str(SRC))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import Inference as I  # noqa: E402
import a6lib as A  # noqa: E402

assert hasattr(I, "polish_estimate"), f"{SRC} is not mHapCPEL 6d8e3eb or later (no polish_estimate)"
BOUNDS = [(-I.ETA_MAX_ABS, I.ETA_MAX_ABS)] * 2
EMP = ["MML", "MCR", "S", "CHALM"]

_W = None
_REC = None
_ARGS = None


def fit(win, reads, seed):
    A.seed_globals(seed)
    L = win.nll(reads)
    th = I.hybrid_simulated_annealing(L, BOUNDS, max_iter=1000, initial_temp=10, cooling_rate=0.98,
                                      local_search_interval=50, f_tol=1e-6)
    th = I.polish_estimate(L, th, BOUNDS)
    return np.asarray(th, float), L(th)


def init(windows, N, args):
    global _W, _REC, _ARGS
    _W, _REC, _ARGS = A.Window(N), windows, args


def task(g):
    rec = _REC[g]
    S = len(rec["n4"])
    th = np.full((S, 2), np.nan)
    nll = np.full(S, np.nan)
    emp = np.full((S, 4), np.nan)
    nr = np.zeros((S, 2), int)
    for s in range(S):
        reads = rec["reads"].get(s, [])
        if not reads:
            continue
        mml, mcr, ssum, chalm, n_all, n4 = A.empirical(reads)
        emp[s] = (mml, mcr, ssum, chalm)
        nr[s] = (n_all, n4)
        if n4 >= _ARGS.min_k4:
            th[s], nll[s] = fit(_W, reads, A.seed_stream(_ARGS.seed, g, s))
    return g, th, nll, emp, nr


def to_xobs(reads, N):
    rows = []
    for first, st, cnt in reads:
        x = np.zeros(N)
        x[first:first + len(st)] = 2 * np.asarray(st) - 1
        rows += [x] * int(cnt)
    return np.array(rows)


def check(windows, N, n_pairs=200, seed=1):
    import ObservedMetrics as O
    rng = np.random.default_rng(seed)
    win = A.Window(N)
    n = np.array([N])
    pairs = [(g, s) for g, r in enumerate(windows) for s in r["reads"]]
    d_nll = d_emp = 0.0
    for k in rng.choice(len(pairs), size=min(n_pairs, len(pairs)), replace=False):
        g, s = pairs[k]
        reads = windows[g]["reads"][s]
        if sum(c for _, _, c in reads) > 400:          # create_Llkhd loops over reads: keep the check short
            continue
        xobs = to_xobs(reads, N)
        theta = rng.uniform(-3, 3, size=2)
        a, b = win.nll(reads)(theta), I.create_Llkhd(n, xobs)(theta)
        d_nll = max(d_nll, abs(a - b) / max(1.0, abs(b)))
        mml, mcr, _, chalm, _, _ = A.empirical(reads)
        ref = O.compute_region_metrics(xobs)
        ref4 = O.compute_region_metrics(xobs[(xobs != 0).sum(1) >= A.K_MIN]) if ((xobs != 0).sum(1) >= A.K_MIN).any() \
            else {"CHALM": np.nan}
        for u, v in ((mml, ref["MML"]), (mcr, ref["MCR"]), (chalm, ref4["CHALM"])):
            if not (np.isnan(u) and np.isnan(v)):
                d_emp = max(d_emp, abs(u - v))
    d_tr = 0.0
    for _ in range(200):
        theta = rng.uniform(-5, 5, size=2)
        t = win.truth(theta[None, :])
        g = I.get_grad_logZ(n, theta)
        for k, v in (("MML", I.comp_mml(n, g)), ("CHALM", I.comp_chalm(n, theta)), ("MCR", I.comp_mcr(n, theta, g))):
            d_tr = max(d_tr, abs(t[k][0] - v))
    print(f"check: max relative difference of the objective {d_nll:.2e}; empirical metrics {d_emp:.2e}; "
          f"population metrics against mHapCPEL closed forms {d_tr:.2e}")
    assert d_nll < 1e-9 and d_emp < 1e-12 and d_tr < 1e-6


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("windows")
    ap.add_argument("out", nargs="?")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=2026120706)
    ap.add_argument("--min-k4", type=int, default=None, help="default: the value used by extract_windows.py")
    ap.add_argument("--limit", type=int, help="fit only the first windows (benchmark)")
    args = ap.parse_args()
    with open(args.windows, "rb") as fh:
        d = pickle.load(fh)
    meta, windows = d["meta"], d["windows"]
    N = meta["N"]
    if args.min_k4 is None:
        args.min_k4 = meta["min_k4"]
    if args.check:
        check(windows, N)
        return
    if args.limit:
        windows = windows[:args.limit]
    G, S = len(windows), len(meta["samples"])
    theta = np.full((G, S, 2), np.nan)
    nll = np.full((G, S), np.nan)
    emp = np.full((G, S, 4), np.nan)
    nr = np.zeros((G, S, 2), int)
    t0 = time.time()
    with mp.get_context("fork").Pool(args.workers, initializer=init, initargs=(windows, N, args)) as pool:
        for i, (g, th, ll, em, n_) in enumerate(pool.imap_unordered(task, range(G))):
            theta[g], nll[g], emp[g], nr[g] = th, ll, em, n_
            if (i + 1) % max(1, G // 20) == 0:
                print(f"  {i + 1}/{G} windows, {time.time() - t0:.0f} s", flush=True)
    n_fit = int(np.isfinite(theta[..., 0]).sum())
    print(f"{n_fit} fits in {time.time() - t0:.0f} s; at a bound: alpha {np.mean(np.abs(theta[..., 0][np.isfinite(theta[..., 0])]) > 4.999):.3f}, "
          f"beta {np.mean(np.abs(theta[..., 1][np.isfinite(theta[..., 1])]) > 4.999):.3f}")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, theta=theta, nll=nll, emp=emp, emp_names=np.array(EMP), n_reads=nr,
                        genes=np.array([w["gene"] for w in windows]), samples=np.array(meta["samples"]),
                        N=N, min_k4=args.min_k4, seed=args.seed,
                        info=json.dumps(dict(argv=sys.argv, src=str(SRC), seconds=time.time() - t0)))
    print(f"-> {args.out}")


if __name__ == "__main__":
    main()
