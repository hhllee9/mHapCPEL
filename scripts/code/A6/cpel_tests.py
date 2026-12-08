"""CPEL-based tests in the A6 simulation (item 4 of the plan).

The tests of simulate.py use the empirical metrics of the simulated reads. Here the same reads are also
fitted with CPEL, one fit per window and line, and the CPEL-based MML, MCR and CHALM (population values
under the fitted parameters) are tested against the same expression values. Stages, run in this order;
each skips the tasks (scenario, replicate) whose output exists, so an interrupted run can be restarted:

  reads    regenerate the simulated reads of every task exactly as simulate.py draws them (same random
           stream), collapsed per window and line, and check their empirical metrics against the ones
           simulate.py saved;
  fit      CPEL fit per window and line (fit_windows.fit: mHapCPEL 6d8e3eb, simulated annealing and
           polish_estimate), on --workers processes, one task at a time;
  tests    the tests of simulate.py on the same expression values, plus Pearson tests on the CPEL-based
           MML, MCR and CHALM and the F test of the CPEL-based MML and MCR jointly; checks that the rows of
           the empirical tests equal those that simulate.py wrote;
  summary  power table of all tests (summarize_a6.power_table) -> <out>/A6_power_cpel.csv.

In the rows of the CPEL tests, the columns mml_missed_joint_found and mml_found_joint_missed count the
associated genes missed by the CPEL-based MML and detected by the joint CPEL test, and the reverse.

Random numbers: reads as in simulate.py (seed, scenario, replicate, 1); fit of window g in line s from
(seed, scenario, replicate, 4, g, s); expression as in simulate.py.

Usage (from ~/CPEL, env cpel; MHAPCPEL_SRC = the src folder of mHapCPEL 6d8e3eb):
  R=results/A6_expression
  for st in reads fit tests summary; do
    python code/A6/cpel_tests.py $st $R/windows_N10.pkl $R/fits_N10.npz $R/sim $R/cpel --reps 20 --workers 64
  done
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
import summarize_a6 as SUM  # noqa: E402

CPEL = ["MML_cpel", "MCR_cpel", "CHALM_cpel", "MML+MCR_cpel"]
ALL_TESTS = SIM.TESTS + CPEL
SCEN_ORDER = ["both", "alpha", "beta"]
_D = {}


def init(d):
    _D.update(d)


def tasks(reps, first_rep=0):
    return [(SIM.VARIATIONS.index(v), r) for r in range(first_rep, first_rep + reps) for v in SCEN_ORDER]


def name(vi, rep):
    return f"{SIM.VARIATIONS[vi]}_rep{rep:02d}"


def save_npz(path, **arrays):
    tmp = path.with_name(path.stem + ".tmp.npz")
    np.savez_compressed(tmp, **arrays)
    tmp.rename(path)


def load_setup(args):
    with open(args.windows, "rb") as fh:
        d = pickle.load(fh)
    meta, windows = d["meta"], d["windows"]
    f = np.load(args.fits)
    theta_fit = f["theta"]
    G = theta_fit.shape[0]
    assert list(f["genes"]) == [w["gene"] for w in windows[:G]], "fits and windows differ"
    windows = windows[:G]
    N = meta["N"]
    W = A.Window(N)
    combos, cov = SIM.coverage_groups(windows, N)
    T = np.stack([W.X[:, a:b].sum(1) for a, b in combos]).astype(np.int16)
    Lc = np.array([b - a for a, b in combos])
    mml_real = f["emp"][:G, :, list(f["emp_names"]).index("MML")]
    theta = {v: SIM.params(theta_fit, mml_real, v)[0] for v in SIM.VARIATIONS}
    tr = np.load(Path(args.sim) / "truth.npz")
    for v in SIM.VARIATIONS:          # the scenarios must be those of simulate.py
        assert np.array_equal(theta[v], tr[f"{v}_theta"], equal_nan=True), v
    truth = {v: {k: tr[f"{v}_{k}"] for k in ("MML", "CHALM", "MCR")} for v in SIM.VARIATIONS}
    return dict(W=W, N=N, combos=combos, cov=cov, T=T, Lc=Lc, theta=theta, truth=truth, G=G,
                S=theta_fit.shape[1], seed=args.seed, sim=str(args.sim), out=str(args.out))


# ------------------------------------------------------------------ stage reads
def reads_task(job):
    """The loop of simulate.simulate_reads, keeping the reads."""
    vi, rep = job
    v = SIM.VARIATIONS[vi]
    W, cov, T, Lc, N = _D["W"], _D["cov"], _D["T"], _D["Lc"], _D["N"]
    first = np.array([a for a, b in _D["combos"]])
    theta = _D["theta"][v]
    G, S = theta.shape[:2]
    rng = np.random.default_rng(A.seed_stream(_D["seed"], vi, rep, 1))
    emp = np.full((G, S, 4), np.nan)
    gs, ss, keys, cnts = [], [], [], []
    for g in range(G):
        lines = np.flatnonzero(np.isfinite(theta[g, :, 0]))
        if lines.size == 0:
            continue
        cdf = np.cumsum(W.probs(theta[g, lines]), axis=1)
        cdf[:, -1] = 1.0
        for i, s in enumerate(lines):
            k, c = cov[g][s]
            kk = np.repeat(k, c)
            states = np.searchsorted(cdf[i], rng.random(kk.size), side="right")
            m = T[kk, states]
            L = Lc[kk]
            calls = L.sum()
            mml = m.sum() / calls
            mcr = (L - m)[m > 0].sum() / calls
            long_ = L >= A.K_MIN
            chalm = np.mean(m[long_] > 0) if long_.any() else np.nan
            emp[g, s] = (mml, mcr, mml + mcr, chalm)
            # observed sub-pattern: bits of sites first .. first + L - 1 (state bit of site n is N - 1 - n)
            obs = (states >> (N - first[kk] - L)) & ((1 << L) - 1)
            key, cnt = np.unique(kk.astype(np.int64) * (1 << N) + obs, return_counts=True)
            gs.append(np.full(key.size, g, np.int16))
            ss.append(np.full(key.size, s, np.int16))
            keys.append(key.astype(np.int32))
            cnts.append(cnt.astype(np.int32))
    saved = Path(_D["sim"]) / f"{name(vi, rep)}_emp.npz"
    check = "not saved by simulate.py"
    if saved.exists():
        ok = np.array_equal(emp.astype(np.float32), np.load(saved)["emp"], equal_nan=True)
        assert ok, f"{name(vi, rep)}: empirical metrics differ from simulate.py"
        check = "equal to simulate.py"
    save_npz(Path(_D["out"]) / "reads" / f"{name(vi, rep)}.npz", g=np.concatenate(gs), s=np.concatenate(ss),
             key=np.concatenate(keys), count=np.concatenate(cnts), emp=emp)
    return name(vi, rep), check


# ------------------------------------------------------------------ stage fit
def fit_task(job):
    vi, rep, g, items = job
    W, N, combos = _D["W"], _D["N"], _D["combos"]
    out = []
    for s, keys, cnts in items:
        reads = []
        for key, c in zip(keys, cnts):
            k, obs = divmod(int(key), 1 << N)
            a, b = combos[k]
            st = ((obs >> np.arange(b - a - 1, -1, -1)) & 1).astype(np.int8)
            reads.append((a, st, int(c)))
        th, nll = FW.fit(W, reads, A.seed_stream(_D["seed"], vi, rep, 4, g, int(s)))
        out.append((int(s), th[0], th[1], nll))
    return g, out


def run_fit(args, D):
    out = Path(args.out) / "fits"
    out.mkdir(parents=True, exist_ok=True)
    todo = [t for t in tasks(args.reps, args.first_rep) if not (out / f"{name(*t)}.npz").exists()]
    G, S = D["G"], D["S"]
    print(f"fit: {len(todo)} tasks to do, {args.workers} workers", flush=True)
    t_all = time.time()
    small = {k: D[k] for k in ("W", "N", "combos", "seed")}
    with mp.get_context("fork").Pool(args.workers, initializer=init, initargs=(small,)) as pool:
        for n_done, (vi, rep) in enumerate(todo):
            t0 = time.time()
            r = np.load(Path(args.out) / "reads" / f"{name(vi, rep)}.npz")
            g_, s_, key, cnt = r["g"].astype(int), r["s"].astype(int), r["key"], r["count"]
            cut = np.flatnonzero(np.diff(g_ * S + s_)) + 1
            per_g = {}
            for a, b in zip(np.r_[0, cut], np.r_[cut, g_.size]):
                per_g.setdefault(int(g_[a]), []).append((int(s_[a]), key[a:b], cnt[a:b]))
            gl = sorted(per_g)
            if args.limit:
                gl = gl[:args.limit]
            gl.sort(key=lambda g: -len(per_g[g]))       # longest first, to shorten the tail
            theta = np.full((G, S, 2), np.nan)
            nll = np.full((G, S), np.nan)
            for g, res in pool.imap_unordered(fit_task, [(vi, rep, g, per_g[g]) for g in gl]):
                for s, a, b, ll in res:
                    theta[g, s] = (a, b)
                    nll[g, s] = ll
            save_npz(out / f"{name(vi, rep)}.npz", theta=theta, nll=nll)
            el = time.time() - t_all
            left = (len(todo) - n_done - 1) * el / (n_done + 1)
            print(f"  {name(vi, rep)}: {int(np.isfinite(theta[..., 0]).sum())} fits in {time.time() - t0:.0f} s; "
                  f"{n_done + 1}/{len(todo)} tasks, {el / 3600:.2f} h, about {left / 3600:.1f} h left", flush=True)


# ------------------------------------------------------------------ stage tests
def tests_task(job):
    vi, rep = job
    v = SIM.VARIATIONS[vi]
    seed, W = _D["seed"], _D["W"]
    theta, truth = _D["theta"][v], _D["truth"][v]
    G, S = theta.shape[:2]
    out = Path(_D["out"])
    emp = np.load(out / "reads" / f"{name(vi, rep)}.npz")["emp"]
    th_hat = np.load(out / "fits" / f"{name(vi, rep)}.npz")["theta"]
    fitted = np.isfinite(th_hat[..., 0])
    cp = np.full((G, S, 3), np.nan)                       # CPEL-based MML, MCR, CHALM
    tv = W.truth(th_hat[fitted])
    for j, k in enumerate(("MML", "MCR", "CHALM")):
        cp[..., j][fitted] = tv[k]
    rng2 = np.random.default_rng(A.seed_stream(seed, vi, rep, 2))
    assoc = np.zeros(G, bool)
    assoc[rng2.choice(G, size=int(round(SIM.FRAC_ASSOC * G)), replace=False)] = True
    subsets = {nl: (np.arange(S) if nl >= S else np.sort(rng2.choice(S, size=nl, replace=False))) for nl in SIM.LINES}
    rows = []
    nt = len(SIM.TESTS)
    for mi, (model, driver) in enumerate(SIM.MODELS.items()):
        for ri, r2 in enumerate(SIM.R2S):
            for li, nl in enumerate(SIM.LINES):
                rng3 = np.random.default_rng(A.seed_stream(seed, vi, rep, 3, mi, ri, li))
                P = np.ones((G, len(ALL_TESTS)))
                usable = np.zeros(G, bool)
                n_lines = np.zeros(G, int)
                for g in range(G):
                    lines = subsets[nl][np.isfinite(theta[g, subsets[nl], 0])]
                    n_lines[g] = lines.size
                    d = truth[driver][g, lines]
                    e = rng3.standard_normal(lines.size)
                    sd = d.std()
                    usable[g] = sd > 1e-8 and lines.size >= 10
                    if assoc[g] and usable[g]:
                        y = -np.sqrt(r2) * (d - d.mean()) / sd + np.sqrt(1 - r2) * e
                    else:
                        y = e
                    x = emp[g, lines]
                    ok = np.all(np.isfinite(x), axis=1)
                    xs, ys = x[ok], y[ok]
                    for ti, t in enumerate(SIM.TESTS[:4]):
                        P[g, ti] = SIM.pearson_p(xs[:, SIM.EMP.index(t)], ys)
                    P[g, 4] = SIM.joint_p(xs[:, 0], xs[:, 1], ys)
                    P[g, 5] = SIM.pearson_p(d, y)
                    c = cp[g, lines][ok]
                    if c.shape[0] and np.all(np.isfinite(c)):          # windows without fits (pilot) keep P = 1
                        for j in range(3):
                            P[g, nt + j] = SIM.pearson_p(c[:, j], ys)
                        P[g, nt + 3] = SIM.joint_p(c[:, 0], c[:, 1], ys)
                keep = usable
                rej = {t: SIM.bh(P[keep, ti]) for ti, t in enumerate(ALL_TESTS)}
                a = assoc[keep]
                for ti, t in enumerate(ALL_TESTS):
                    m_, j_ = ("MML", "MML+MCR") if t in SIM.TESTS else ("MML_cpel", "MML+MCR_cpel")
                    rows.append(dict(variation=v, rep=rep, model=model, driver=driver, R2=r2, lines=nl,
                                     test=t, n_genes=int(keep.sum()), n_assoc=int(a.sum()),
                                     detected=int((rej[t] & a).sum()), null_rejected=int((rej[t] & ~a).sum()),
                                     null_nominal=int(((P[keep, ti] <= 0.05) & ~a).sum()),
                                     rejected=int(rej[t].sum()),
                                     mml_missed_joint_found=int((~rej[m_] & rej[j_] & a).sum()),
                                     mml_found_joint_missed=int((rej[m_] & ~rej[j_] & a).sum()),
                                     unusable_assoc=int((assoc & ~usable).sum()),
                                     median_lines=float(np.median(n_lines[keep]))))
    df = pd.DataFrame(rows)
    ref = pd.read_csv(Path(_D["sim"]) / f"{name(vi, rep)}.csv")
    mine = df[df["test"].isin(SIM.TESTS)].reset_index(drop=True)
    pd.testing.assert_frame_equal(mine[ref.columns], ref, check_dtype=False)
    (out / "tests").mkdir(exist_ok=True)
    df.to_csv(out / "tests" / f"{name(vi, rep)}.csv", index=False)
    return name(vi, rep)


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["reads", "fit", "tests", "summary"])
    ap.add_argument("windows")
    ap.add_argument("fits")
    ap.add_argument("sim", help="output folder of simulate.py")
    ap.add_argument("out")
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--first-rep", type=int, default=0)
    ap.add_argument("--workers", type=int, default=64)
    ap.add_argument("--seed", type=int, default=2026120706)
    ap.add_argument("--limit", type=int, help="fit only this many windows per task (pilot)")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if args.stage == "summary":
        p = SUM.power_table(out / "tests")
        p.to_csv(out / "A6_power_cpel.csv", index=False)
        pd.set_option("display.width", 220)
        view = p[(p["R2"] == 0.1) & (p["lines"] == 171)].pivot_table(index=["variation", "model"], columns="test",
                                                                      values="power")
        print("power, R2 = 0.1, 171 lines\n", view.round(3).to_string())
        print("FDR (max over settings) per test:", p.groupby("test")["fdr"].max().round(3).to_dict())
        print("pooled FDR per test:", (p.groupby("test")["null_rejected"].sum() /
                                       p.groupby("test")["rejected"].sum()).round(3).to_dict())
        print(f"-> {out / 'A6_power_cpel.csv'}")
        return
    D = load_setup(args)
    t0 = time.time()
    if args.stage == "reads":
        (out / "reads").mkdir(exist_ok=True)
        todo = [t for t in tasks(args.reps, args.first_rep) if not (out / "reads" / f"{name(*t)}.npz").exists()]
        with mp.get_context("fork").Pool(min(args.workers, max(1, len(todo))), initializer=init,
                                          initargs=(D,)) as pool:
            for nm, check in pool.imap_unordered(reads_task, todo):
                print(f"  reads {nm}: empirical metrics {check} ({time.time() - t0:.0f} s)", flush=True)
    elif args.stage == "fit":
        run_fit(args, D)
    elif args.stage == "tests":
        todo = [t for t in tasks(args.reps, args.first_rep)
                if (out / "fits" / f"{name(*t)}.npz").exists() and not (out / "tests" / f"{name(*t)}.csv").exists()]
        with mp.get_context("fork").Pool(min(args.workers, max(1, len(todo))), initializer=init,
                                          initargs=(D,)) as pool:
            for nm in pool.imap_unordered(tests_task, todo):
                print(f"  tests {nm}: empirical rows equal to simulate.py ({time.time() - t0:.0f} s)", flush=True)
    print(f"{args.stage} done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
