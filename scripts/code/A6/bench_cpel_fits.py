"""Timing benchmark for CPEL fits on simulated reads (analysis A6, item 4 of the plan: CPEL-based tests).

CPEL-based tests need, in every replicate and scenario, one CPEL fit per window and line (about 314,000
fits). For a random sample of windows, this script draws reads from CPEL(theta) of each scenario with the
real CCLE coverage of each line, as simulate.py does, fits them with the estimator of fit_windows.py, and
times every fit. The real CCLE reads of the same windows are fitted again as a control: their fits must
equal the stored ones, and their timing, set against the full fit_windows.py run, shows the effect of the
number of workers. The cost of one evaluation of the likelihood grows with the number of distinct read
patterns, which is recorded for every fit.

Output: <outdir>/fit_times.csv (one row per fit) and <outdir>/summary.txt (per set of reads: fits, seconds
per fit, distinct patterns, and the projected time of the full run for --reps replicates).

Usage (from ~/CPEL, env cpel; MHAPCPEL_SRC = the src folder of mHapCPEL 6d8e3eb):
  python code/A6/bench_cpel_fits.py results/A6_expression/windows_N10.pkl results/A6_expression/fits_N10.npz \
      results/A6_expression/bench_cpel --windows 100 --workers 64
"""
import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import multiprocessing as mp  # noqa: E402
import pickle  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a6lib as A  # noqa: E402
import fit_windows as FW  # noqa: E402  (puts mHapCPEL on sys.path)
import simulate as SIM  # noqa: E402

SETS = ["real", "both", "alpha", "beta"]
_D = {}


def init(d):
    _D.update(d)


def simulated_reads(win, theta, coverage, rng):
    """Reads with the given coverage [(first, length, count)], states drawn from CPEL(theta), collapsed."""
    cdf = np.cumsum(win.probs(np.asarray(theta, float)[None, :])[0])
    cdf[-1] = 1.0
    reads = {}
    for first, L, cnt in coverage:
        states = np.searchsorted(cdf, rng.random(cnt), side="right")
        for st in win.X[states, first:first + L]:
            k = (first, st.tobytes())
            reads[k] = reads.get(k, 0) + 1
    return [(f, np.frombuffer(b, np.int8), c) for (f, b), c in reads.items()]


def task(job):
    si, g = job
    label = SETS[si]
    win, rec, seed = _D["W"], _D["windows"][g], _D["seed"]
    th_all = _D["theta"][label][g]
    rows = []
    for s in np.flatnonzero(np.isfinite(th_all[:, 0])):
        real = rec["reads"][s]
        if label == "real":
            reads, fit_seed = real, A.seed_stream(seed, g, s)          # as in fit_windows.py
        else:
            cov = [(int(f), len(st), int(c)) for f, st, c in real]
            rng = np.random.default_rng(A.seed_stream(seed, si, 0, 9, g, s))
            reads, fit_seed = simulated_reads(win, th_all[s], cov, rng), A.seed_stream(seed, si, 0, 4, g, s)
        t0 = time.perf_counter()
        th, nll = FW.fit(win, reads, fit_seed)
        sec = time.perf_counter() - t0
        rows.append(dict(set=label, window=g, line=int(s), seconds=sec, patterns=len(win.masks(reads)[1]),
                         reads=int(sum(c for _, _, c in reads)), alpha_hat=th[0], beta_hat=th[1], nll=nll,
                         theta_alpha=th_all[s, 0], theta_beta=th_all[s, 1]))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("windows")
    ap.add_argument("fits")
    ap.add_argument("outdir")
    ap.add_argument("--windows", dest="n_windows", type=int, default=100)
    ap.add_argument("--workers", type=int, default=64)
    ap.add_argument("--reps", type=int, default=20, help="replicates of the projected full run")
    ap.add_argument("--seed", type=int, default=2026120706)
    args = ap.parse_args()
    with open(args.windows, "rb") as fh:
        d = pickle.load(fh)
    meta, windows = d["meta"], d["windows"]
    f = np.load(args.fits)
    theta_fit = f["theta"]
    G = theta_fit.shape[0]
    assert list(f["genes"]) == [w["gene"] for w in windows[:G]], "fits and windows differ"
    mml_real = f["emp"][:, :, list(f["emp_names"]).index("MML")]
    theta = {"real": theta_fit}
    for v in ("both", "alpha", "beta"):
        theta[v] = SIM.params(theta_fit, mml_real, v)[0]
    rng = np.random.default_rng(A.seed_stream(args.seed, 99))
    sel = np.sort(rng.choice(G, size=min(args.n_windows, G), replace=False))
    n_full = int(np.isfinite(theta_fit[..., 0]).sum())
    n_sel = int(np.isfinite(theta_fit[sel, :, 0]).sum())
    print(f"{len(sel)} of {G} windows, {n_sel} fits per set ({n_full} in the full run); {args.workers} workers",
          flush=True)
    data = dict(W=A.Window(meta["N"]), windows={int(g): windows[g] for g in sel}, theta=theta, seed=args.seed)
    jobs = [(si, int(g)) for si in (2, 3, 1, 0) for g in sel]        # the slower sets first
    rows, t0 = [], time.time()
    with mp.get_context("fork").Pool(args.workers, initializer=init, initargs=(data,)) as pool:
        for i, r in enumerate(pool.imap_unordered(task, jobs)):
            rows += r
            if (i + 1) % max(1, len(jobs) // 10) == 0:
                print(f"  {i + 1}/{len(jobs)} window tasks, {time.time() - t0:.0f} s", flush=True)
    wall = time.time() - t0
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(out / "fit_times.csv", index=False)

    real = df[df["set"] == "real"]
    same = np.isclose(real["alpha_hat"], real["theta_alpha"], atol=1e-6) & \
        np.isclose(real["beta_hat"], real["theta_beta"], atol=1e-6)
    lines = [f"benchmark: {len(sel)} random windows of {G}, {n_sel} window and line pairs per set, "
             f"{args.workers} workers, {wall:.0f} s wall, {df['seconds'].sum():.0f} worker-seconds of fitting",
             f"control: refits of the real reads equal the stored fits in {same.mean():.4f} of the pairs",
             f"full run of fit_windows.py on the real reads: 313,935 fits in 1,688 s on 32 workers "
             f"(0.172 worker-seconds per fit)", "",
             f"{'set':6s} {'fits':>6s} {'s/fit':>7s} {'median':>7s} {'p99':>6s} {'max':>6s} {'patterns':>8s} "
             f"{'per rep, h on {0}'.format(args.workers):>16s} {'{0} reps, h'.format(args.reps):>10s}"]
    tot = 0.0
    for label in SETS:
        x = df[df["set"] == label]
        per_fit = x["seconds"].mean()
        h_rep = n_full * per_fit / args.workers / 3600
        if label != "real":
            tot += h_rep * args.reps
        lines.append(f"{label:6s} {len(x):6d} {per_fit:7.3f} {x['seconds'].median():7.3f} "
                     f"{x['seconds'].quantile(0.99):6.2f} {x['seconds'].max():6.2f} {x['patterns'].mean():8.1f} "
                     f"{h_rep:16.2f} {h_rep * args.reps:10.1f}")
    lines += ["", f"projected fitting time, three scenarios x {args.reps} replicates on {args.workers} workers: "
              f"{tot:.1f} h (simulating reads and the tests add minutes)"]
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
