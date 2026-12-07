"""Simulation of promoter methylation and gene expression across cell lines (analysis A6, step 3).

Question (Reviewer 2, Comment 6): when expression truly depends on promoter methylation, how often do
tests based on MML alone miss the association, and do MCR, MML + MCR or CHALM find it?

Input: the windows of extract_windows.py (N = 10 consecutive CpG sites of a CCLE promoter, with the
reads of every lung cancer cell line) and their CPEL fits (fit_windows.py): theta_gs = (alpha_gs,
beta_gs) for window g in line s, for the lines with >= 10 reads covering >= 4 window CpG sites.

One task = one variation scenario and one replicate:
  1. Parameters. 'both': the fitted (alpha_gs, beta_gs). 'alpha': alpha_gs with beta fixed; 'beta': beta_gs
     with alpha fixed. The fixed value is the median over the informative lines of window g, those whose
     reads have both methylated and unmethylated calls and whose fit lies inside the box (|alpha|, |beta|
     < 5); with fewer than 5 such lines, the median over all its fitted lines. (In about 40% of the
     window-line pairs no read has a methylated call and the fit sits at (-5, 5), so a median over all
     lines would mostly fix alpha at -5, where beta has no effect.)
  2. Methylation reads. Each line keeps its real coverage of the window: the same number of reads, each
     covering the same CpG sites as in the CCLE data. The states of each read are those of a molecule
     drawn from CPEL(theta_gs) over the N sites, restricted to the sites the read covers.
  3. Empirical metrics per window and line, as in the paper: MML and MCR from all reads (CpG-weighted,
     Eq. 11b), S = MML + MCR, CHALM from the reads covering >= 4 CpG sites (mHapSuite -k4Plus 4).
  4. Expression, for each expression model, R^2 and number of lines: 10% of the windows (drawn per
     replicate) are associated genes, with expression y = -sqrt(R^2) z(d) + sqrt(1 - R^2) e over the
     lines, where d is the population value under theta_gs of the driver of the model, z standardizes
     it over the lines and e ~ N(0, 1); the other windows are null genes (y = e). Models: M1, d = MML;
     M2, d = CHALM (molecules with any methylated CpG site are silent, Xu et al. 2021); M3, d = MCR.
     Lines: all 171, or random subsets of 100 or 50 (drawn per replicate).
  5. Tests per gene over its lines: Pearson correlation of y with MML, MCR, S and CHALM; F test of MML
     and MCR jointly (y ~ MML + MCR); the correlation with the true driver d (oracle). Two-sided P values,
     Benjamini-Hochberg over all genes at 5% per test.

Output per task: one CSV with, for each model, R^2, number of lines and test, the numbers of associated
genes detected, of null genes rejected (BH 5% and nominal P <= 0.05), and of associated genes that MML
misses but the joint test detects (and the reverse); plus the empirical metrics of the simulated reads
(npz) for the realism checks.

Random numbers: methylation from the stream (seed, scenario, replicate, 1); gene and line draws from
(seed, scenario, replicate, 2); expression noise from (seed, scenario, replicate, 3, model, R^2, lines).

Usage (from ~/CPEL, env cpel):
  python code/A6/simulate.py results/A6_expression/windows_N10.pkl results/A6_expression/fits_N10.npz \
      results/A6_expression/sim --variations alpha beta both --reps 20 --workers 32 --seed 2026120706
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
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a6lib as A  # noqa: E402

VARIATIONS = ["alpha", "beta", "both"]
MODELS = {"M1": "MML", "M2": "CHALM", "M3": "MCR"}
R2S = [0.05, 0.1, 0.2]
LINES = [50, 100, 171]
FRAC_ASSOC = 0.10
EMP = ["MML", "MCR", "S", "CHALM"]
TESTS = ["MML", "MCR", "S", "CHALM", "MML+MCR", "oracle"]
ALPHA_FDR = 0.05
I_BOUND = 4.999                               # fits at |theta| = 5 lie on the bound of the box

_D = {}


def coverage_groups(windows, N):
    """Per window and line: (combo index, count) of the reads, where a combo is the range of window CpG
    sites a read covers; the methylation states of the CCLE reads are not used."""
    combos = [(a, b) for a in range(N) for b in range(a + 1, N + 1)]
    cid = {c: i for i, c in enumerate(combos)}
    cov = []
    for rec in windows:
        per = {}
        for s, reads in rec["reads"].items():
            acc = {}
            for first, st, cnt in reads:
                k = cid[(first, first + len(st))]
                acc[k] = acc.get(k, 0) + int(cnt)
            per[s] = (np.array(list(acc.keys()), int), np.array(list(acc.values()), int))
        cov.append(per)
    return combos, cov


def params(theta, mml_real, variation, min_informative=5):
    """Parameters of one scenario, and the number of windows whose fixed value fell back to all lines."""
    th = theta.copy()
    ok = np.isfinite(th[..., 0])
    if variation == "both":
        return th, 0
    j = 1 if variation == "alpha" else 0          # the parameter held fixed
    inside = ok & np.all(np.abs(np.nan_to_num(th, nan=9.0)) < I_BOUND, axis=-1) & (mml_real > 0) & (mml_real < 1)
    med_inf = np.nanmedian(np.where(inside, th[..., j], np.nan), axis=1) if inside.any() else None
    med_all = np.nanmedian(np.where(ok, th[..., j], np.nan), axis=1)
    use_inf = inside.sum(1) >= min_informative
    med = np.where(use_inf, med_inf, med_all)
    th[..., j] = np.where(ok, med[:, None], np.nan)
    return th, int((~use_inf & ok.any(1)).sum())


def init(d):
    _D.update(d)


def simulate_reads(theta, rng):
    """Empirical metrics (G x S x 4) of reads drawn from CPEL(theta) with the CCLE coverage."""
    W, cov, T, Lc = _D["W"], _D["cov"], _D["T"], _D["Lc"]
    G, S = theta.shape[:2]
    emp = np.full((G, S, 4), np.nan)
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
    return emp


def pearson_p(x, y):
    n = x.size
    if n < 4 or np.std(x) == 0 or np.std(y) == 0:
        return 1.0
    r = np.corrcoef(x, y)[0, 1]
    r = min(max(r, -1.0), 1.0)
    if abs(r) >= 1.0:
        return 0.0
    t = r * np.sqrt((n - 2) / (1 - r * r))
    return float(2 * stats.t.sf(abs(t), n - 2))


def joint_p(x1, x2, y):
    n = y.size
    X = np.column_stack([np.ones(n), x1, x2])
    beta, _, rank, _ = np.linalg.lstsq(X, y, rcond=None)
    q = rank - 1
    if q < 1 or n - rank < 2:
        return 1.0
    rss = float(np.sum((y - X @ beta) ** 2))
    tss = float(np.sum((y - y.mean()) ** 2))
    F = ((tss - rss) / q) / (rss / (n - rank))
    return float(stats.f.sf(F, q, n - rank))


def bh(p, alpha=ALPHA_FDR):
    p = np.asarray(p)
    m = p.size
    order = np.argsort(p)
    thr = alpha * np.arange(1, m + 1) / m
    passed = p[order] <= thr
    rej = np.zeros(m, bool)
    if passed.any():
        rej[order[:np.max(np.flatnonzero(passed)) + 1]] = True
    return rej


def task(job):
    vi, rep = job
    variation = VARIATIONS[vi]
    seed = _D["seed"]
    theta = _D["theta"][variation]
    truth = _D["truth"][variation]
    G, S = theta.shape[:2]
    t0 = time.time()
    emp = simulate_reads(theta, np.random.default_rng(A.seed_stream(seed, vi, rep, 1)))
    rng2 = np.random.default_rng(A.seed_stream(seed, vi, rep, 2))
    assoc = np.zeros(G, bool)
    assoc[rng2.choice(G, size=int(round(FRAC_ASSOC * G)), replace=False)] = True
    subsets = {nl: (np.arange(S) if nl >= S else np.sort(rng2.choice(S, size=nl, replace=False))) for nl in LINES}
    rows = []
    for mi, (model, driver) in enumerate(MODELS.items()):
        for ri, r2 in enumerate(R2S):
            for li, nl in enumerate(LINES):
                rng3 = np.random.default_rng(A.seed_stream(seed, vi, rep, 3, mi, ri, li))
                P = np.ones((G, len(TESTS)))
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
                    for ti, t in enumerate(TESTS[:4]):
                        P[g, ti] = pearson_p(xs[:, EMP.index(t)], ys)
                    P[g, 4] = joint_p(xs[:, 0], xs[:, 1], ys)
                    P[g, 5] = pearson_p(d, y)
                keep = usable
                rej = {t: bh(P[keep, ti]) for ti, t in enumerate(TESTS)}
                a = assoc[keep]
                for ti, t in enumerate(TESTS):
                    rows.append(dict(variation=variation, rep=rep, model=model, driver=driver, R2=r2, lines=nl,
                                     test=t, n_genes=int(keep.sum()), n_assoc=int(a.sum()),
                                     detected=int((rej[t] & a).sum()), null_rejected=int((rej[t] & ~a).sum()),
                                     null_nominal=int(((P[keep, ti] <= 0.05) & ~a).sum()),
                                     rejected=int(rej[t].sum()),
                                     mml_missed_joint_found=int((~rej["MML"] & rej["MML+MCR"] & a).sum()),
                                     mml_found_joint_missed=int((rej["MML"] & ~rej["MML+MCR"] & a).sum()),
                                     unusable_assoc=int((assoc & ~usable).sum()),
                                     median_lines=float(np.median(n_lines[keep]))))
    out = Path(_D["outdir"])
    pd.DataFrame(rows).to_csv(out / f"{variation}_rep{rep:02d}.csv", index=False)
    if rep < _D["save_emp"]:
        np.savez_compressed(out / f"{variation}_rep{rep:02d}_emp.npz", emp=emp.astype(np.float32))
    return variation, rep, time.time() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("windows")
    ap.add_argument("fits")
    ap.add_argument("outdir")
    ap.add_argument("--variations", nargs="+", default=VARIATIONS, choices=VARIATIONS)
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--first-rep", type=int, default=0)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--seed", type=int, default=2026120706)
    ap.add_argument("--save-emp", type=int, default=2, help="save the simulated empirical metrics of the first replicates")
    ap.add_argument("--limit", type=int, help="use only the first windows (pilot)")
    args = ap.parse_args()
    with open(args.windows, "rb") as fh:
        d = pickle.load(fh)
    meta, windows = d["meta"], d["windows"]
    f = np.load(args.fits)
    theta_fit = f["theta"]
    assert list(f["genes"]) == [w["gene"] for w in windows[:len(f["genes"])]], "fits and windows differ"
    G = theta_fit.shape[0]
    if args.limit:
        G = min(G, args.limit)
    windows, theta_fit = windows[:G], theta_fit[:G]
    N = meta["N"]
    W = A.Window(N)
    combos, cov = coverage_groups(windows, N)
    T = np.stack([W.X[:, a:b].sum(1) for a, b in combos]).astype(np.int16)
    Lc = np.array([b - a for a, b in combos])
    mml_real = f["emp"][:G, :, list(f["emp_names"]).index("MML")]
    theta, fallback = {}, {}
    for v in args.variations:
        theta[v], fallback[v] = params(theta_fit, mml_real, v)
    print("windows whose fixed parameter is the median over all lines (< 5 informative lines):", fallback, flush=True)
    truth = {}
    for v in args.variations:
        th = theta[v].reshape(-1, 2)
        ok = np.isfinite(th[:, 0])
        tv = W.truth(th[ok])
        truth[v] = {}
        for k in tv:
            full = np.full(th.shape[0], np.nan)
            full[ok] = tv[k]
            truth[v][k] = full.reshape(theta[v].shape[:2])
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / "truth.npz", **{f"{v}_{k}": truth[v][k] for v in truth for k in truth[v]},
                        **{f"{v}_theta": theta[v] for v in theta})
    (out / "run_info.json").write_text(json.dumps(dict(argv=sys.argv, G=G, N=N, models=MODELS, R2=R2S, lines=LINES,
                                                       frac_assoc=FRAC_ASSOC, tests=TESTS, seed=args.seed,
                                                       fixed_value_fallback=fallback), indent=1))
    data = dict(W=W, cov=cov, T=T, Lc=Lc, theta=theta, truth=truth, seed=args.seed, outdir=str(out),
                save_emp=args.save_emp)
    jobs = [(VARIATIONS.index(v), r) for r in range(args.first_rep, args.first_rep + args.reps) for v in args.variations]
    t0 = time.time()
    with mp.get_context("fork").Pool(args.workers, initializer=init, initargs=(data,)) as pool:
        for i, (v, r, sec) in enumerate(pool.imap_unordered(task, jobs)):
            print(f"  {v} rep {r}: {sec:.0f} s ({i + 1}/{len(jobs)}, {time.time() - t0:.0f} s)", flush=True)
    print("done")


if __name__ == "__main__":
    main()
