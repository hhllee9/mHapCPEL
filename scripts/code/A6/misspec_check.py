"""Misspecification check for the CPEL-based metrics of analysis A6 (Supplementary Section S.7).

In the A6 simulation the reads are drawn from the CPEL model itself, so the CPEL-based MCR and CHALM are
estimated under a correctly specified model. This script asks whether they still track the region-level
values better than the empirical metrics when the reads come from distributions outside the CPEL family
(one alpha and one beta per window, nearest-neighbour coupling).

For a random sample of windows, every fitted line keeps its real coverage (the CpG sites each read covers
and the number of reads), and the states of each read are drawn from one of three distributions over the
2^N molecules of the window:
  cpel     CPEL with the alpha and beta fitted to the line's CCLE reads (control: the model is correct);
  markov   first-order Markov chain with site-specific methylation levels and adjacent coupling, taken from
           the line's CCLE reads: the level of each CpG site is its methylated fraction in the line,
           shrunk towards the line's MML with 2 pseudo-reads and kept within [0.001, 0.999]; the coupling
           is a correlation r between adjacent sites (P(1,1) = q_n q_n+1 + r sqrt(q_n (1-q_n) q_n+1 (1-q_n+1))),
           one per window: its moment estimate from the adjacent pairs of the CCLE reads, pooled over the
           informative lines (MML of the CCLE reads within [0.05, 0.95] and >= 20 adjacent pairs), kept
           within [0, 0.95] (0.5 if no line is informative). CPEL has one level and one coupling for all
           sites;
  mixture  two cell populations with independent CpG sites, a methylated one (every site methylated
           with probability 0.95) and an unmethylated one (0.002), mixed in each line in the proportion that
           gives the line's CCLE MML (clipped to [0, 1]). The mixture couples all sites of the window
           alike, which nearest-neighbour coupling cannot reproduce.
The region-level MML, MCR and CHALM of each line are computed exactly from the generating distribution
(a6lib.Window.q). The reads are fitted with the estimator of fit_windows.py, and the CPEL-based metrics
are those of the fitted distribution; the empirical metrics are computed as in the paper (a6lib.empirical).

Output in <outdir>: pairs.csv.gz (one row per generator, window and line: truth, empirical and CPEL-based
metrics, fitted alpha and beta, total variation distance between the generating and the fitted
distribution, empirical metrics of the CCLE reads), windows.csv (window parameters of the generators) and
summary.txt (bias, mean absolute error, correlation with the truth over all pairs and across lines within
windows, per generator and metric, over all pairs and over the pairs with a region-level MML within
[0.05, 0.95]).

Random numbers: reads of generator i, window g and line s from (--seed, 77, i, g, s); fits from
(--seed, 77, i, 4, g, s); windows from (--seed, 77).

Usage (from ~/CPEL, env cpel; MHAPCPEL_SRC = the src folder of mHapCPEL 6d8e3eb):
  python code/A6/misspec_check.py results/A6_expression/windows_N10.pkl results/A6_expression/fits_N10.npz \
      results/A6_expression/misspec --windows 200 --workers 32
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

GENS = ["cpel", "markov", "mixture"]
METRICS = ["MML", "MCR", "CHALM"]
HI, LO = 0.95, 0.002          # site methylation levels of the two populations of the mixture
PSEUDO = 2.0                  # pseudo-reads shrinking the site levels of the Markov chain to the line MML
Q_MIN, Q_MAX = 0.001, 0.999
R_MAX, R_DEFAULT, MIN_PAIRS = 0.95, 0.5, 20
INFORMATIVE = (0.05, 0.95)    # line MML range of the lines that inform the adjacent correlation
_D = {}


def init(d):
    _D.update(d)


def site_levels(reads, N):
    """Methylated fraction of each CpG site in the reads, shrunk to the overall fraction."""
    m, c = np.zeros(N), np.zeros(N)
    for first, st, cnt in reads:
        L = len(st)
        m[first:first + L] += cnt * np.asarray(st, float)
        c[first:first + L] += cnt
    prior = m.sum() / c.sum()
    return np.clip((m + PSEUDO * prior) / (c + PSEUDO), Q_MIN, Q_MAX)


def adjacent_r(reads, q):
    """Moment estimate of the adjacent-site correlation r of the Markov chain, and the number of pairs."""
    num, den, pairs = adjacent_moments(reads, q)
    return (num / den if den > 0 else np.nan), pairs


def adjacent_moments(reads, q):
    """Sums over adjacent pairs of (x_n - q_n)(x_n+1 - q_n+1) and of sqrt(q_n (1-q_n) q_n+1 (1-q_n+1))."""
    num = den = 0.0
    pairs = 0
    for first, st, cnt in reads:
        L = len(st)
        if L < 2:
            continue
        qq = q[first:first + L]
        d = np.asarray(st, float) - qq
        num += cnt * float(np.sum(d[:-1] * d[1:]))
        den += cnt * float(np.sum(np.sqrt(qq[:-1] * (1 - qq[:-1]) * qq[1:] * (1 - qq[1:]))))
        pairs += cnt * (L - 1)
    return num, den, pairs


def markov_probs(X, q, r):
    """Probabilities of the 2^N states under the Markov chain with site levels q and adjacent correlation r."""
    p = np.where(X[:, 0] == 1, q[0], 1 - q[0]).astype(float)
    for n in range(X.shape[1] - 1):
        a, b = q[n], q[n + 1]
        p11 = a * b + r * np.sqrt(a * (1 - a) * b * (1 - b))
        p11 = min(max(p11, max(0.0, a + b - 1)), min(a, b))
        t = np.where(X[:, n] == 1, p11 / a, (b - p11) / (1 - a))     # P(x_n+1 = 1 | x_n)
        p *= np.where(X[:, n + 1] == 1, t, 1 - t)
    return p / p.sum()


def mixture_probs(X, w):
    k = X.sum(1)
    N = X.shape[1]
    return w * HI ** k * (1 - HI) ** (N - k) + (1 - w) * LO ** k * (1 - LO) ** (N - k)


def draw_reads(p, coverage, rng):
    """Reads with the given coverage [(first, length, count)], states drawn from p, collapsed."""
    W = _D["W"]
    cdf = np.cumsum(p)
    cdf[-1] = 1.0
    reads = {}
    for first, L, cnt in coverage:
        states = np.searchsorted(cdf, rng.random(cnt), side="right")
        for st in W.X[states, first:first + L]:
            k = (first, st.tobytes())
            reads[k] = reads.get(k, 0) + 1
    return [(f, np.frombuffer(b, np.int8), c) for (f, b), c in reads.items()]


def window_params(rec, lines, N):
    """Site levels per line and the adjacent correlation of the window for the Markov generator, pooled
    over the informative lines; also the number of those lines."""
    q, num, den, n = {}, 0.0, 0.0, 0
    for s in lines:
        reads = rec["reads"][s]
        q[s] = site_levels(reads, N)
        mml = A.empirical(reads)[0]
        if not INFORMATIVE[0] <= mml <= INFORMATIVE[1]:
            continue
        nu, de, pairs = adjacent_moments(reads, q[s])
        if pairs >= MIN_PAIRS and de > 0:
            num, den, n = num + nu, den + de, n + 1
    r_raw = num / den if n else np.nan
    r_w = float(np.clip(r_raw, 0.0, R_MAX)) if n else R_DEFAULT
    return q, r_raw, r_w, n


def task(job):
    gi, g = job
    gen = GENS[gi]
    W, rec, seed = _D["W"], _D["windows"][g], _D["seed"]
    theta, mml_real, emp_real = _D["theta"][g], _D["mml_real"][g], _D["emp_real"][g]
    lines = np.flatnonzero(np.isfinite(theta[:, 0]))
    q, r_raw, r_w, n_r = window_params(rec, lines, W.N)
    rows = []
    for s in lines:
        if gen == "cpel":
            p, w = W.probs(theta[s][None, :])[0], np.nan
        elif gen == "markov":
            p, w = markov_probs(W.X, q[s], r_w), np.nan
        else:
            w = float(np.clip((mml_real[s] - LO) / (HI - LO), 0.0, 1.0))
            p = mixture_probs(W.X, w)
        cov = [(int(f), len(st), int(c)) for f, st, c in rec["reads"][s]]
        rng = np.random.default_rng(A.seed_stream(seed, 77, gi, g, s))
        reads = draw_reads(p, cov, rng)
        mml, mcr, _, chalm, n_all, n4 = A.empirical(reads)
        th, nll = FW.fit(W, reads, A.seed_stream(seed, 77, gi, 4, g, s))
        p_fit = W.probs(th[None, :])[0]
        row = dict(gen=gen, window=int(g), line=int(s), reads=int(n_all), reads4=int(n4),
                   alpha_hat=th[0], beta_hat=th[1], nll=nll, tv=0.5 * float(np.abs(p - p_fit).sum()),
                   mix_w=w, r_window=r_w, r_raw=r_raw, r_lines=n_r,
                   emp_MML=mml, emp_MCR=mcr, emp_CHALM=chalm,
                   real_MML=emp_real[s, 0], real_MCR=emp_real[s, 1], real_CHALM=emp_real[s, 2])
        for k in METRICS:
            row[f"true_{k}"] = float(p @ W.q[k])
            row[f"cpel_{k}"] = float(p_fit @ W.q[k])
        rows.append(row)
    return rows


def within_r(df, est, truth, min_lines=10, min_sd=1e-3):
    """Median over windows of the across-line correlation of est with truth, and windows used."""
    rs = []
    for _, x in df.groupby("window"):
        if len(x) < min_lines or x[truth].std() < min_sd or x[est].std() == 0:
            continue
        rs.append(np.corrcoef(x[est], x[truth])[0, 1])
    return (float(np.median(rs)) if rs else np.nan), len(rs)


def summarize(df):
    out = []
    mid = df["true_MML"].between(*INFORMATIVE)
    for gen, subset in [(g, s) for g in GENS for s in ("all", "intermediate")]:
        d = df[(df["gen"] == gen) & (mid if subset == "intermediate" else True)]
        if d.empty:
            continue
        for k in METRICS:
            t = d[f"true_{k}"]
            sd_t = d.groupby("window")[f"true_{k}"].std().median()
            for est in ("emp", "cpel"):
                e = d[f"{est}_{k}"]
                ok = np.isfinite(e) & np.isfinite(t)
                err = (e - t)[ok]
                r_in, n_win = within_r(d[ok], f"{est}_{k}", f"true_{k}")
                sd_err = (d[ok].assign(err=err).groupby("window")["err"].std().median())
                out.append(dict(gen=gen, subset=subset, metric=k, estimator=est, pairs=int(ok.sum()),
                                truth_mean=t[ok].mean(),
                                truth_sd_within=sd_t, bias=err.mean(), mae=err.abs().mean(),
                                r_all=np.corrcoef(e[ok], t[ok])[0, 1], r_within_median=r_in,
                                windows_r=n_win, err_sd_within=sd_err))
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("windows")
    ap.add_argument("fits")
    ap.add_argument("outdir")
    ap.add_argument("--windows", dest="n_windows", type=int, default=200)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--seed", type=int, default=2026120706)
    ap.add_argument("--gens", default=",".join(GENS))
    args = ap.parse_args()
    with open(args.windows, "rb") as fh:
        d = pickle.load(fh)
    meta, windows = d["meta"], d["windows"]
    f = np.load(args.fits)
    theta = f["theta"]
    G = theta.shape[0]
    assert list(f["genes"]) == [w["gene"] for w in windows[:G]], "fits and windows differ"
    names = list(f["emp_names"])
    emp_real = f["emp"][:, :, [names.index(k) for k in METRICS]]
    rng = np.random.default_rng(A.seed_stream(args.seed, 77))
    sel = np.sort(rng.choice(G, size=min(args.n_windows, G), replace=False))
    gens = [GENS.index(x) for x in args.gens.split(",")]
    n_pairs = int(np.isfinite(theta[sel, :, 0]).sum())
    print(f"{len(sel)} of {G} windows, {n_pairs} window and line pairs per generator, generators "
          f"{[GENS[i] for i in gens]}, {args.workers} workers", flush=True)
    data = dict(W=A.Window(meta["N"]), windows={int(g): windows[g] for g in sel},
                theta={int(g): theta[g] for g in sel}, mml_real={int(g): emp_real[g, :, 0] for g in sel},
                emp_real={int(g): emp_real[g] for g in sel}, seed=args.seed)
    jobs = [(gi, int(g)) for gi in gens for g in sel]
    rows, t0 = [], time.time()
    with mp.get_context("fork").Pool(args.workers, initializer=init, initargs=(data,)) as pool:
        for i, r in enumerate(pool.imap_unordered(task, jobs)):
            rows += r
            if (i + 1) % max(1, len(jobs) // 20) == 0:
                print(f"  {i + 1}/{len(jobs)} window tasks, {time.time() - t0:.0f} s", flush=True)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows).sort_values(["gen", "window", "line"]).reset_index(drop=True)
    df.to_csv(out / "pairs.csv.gz", index=False)
    df.groupby("window")[["r_window", "r_raw", "r_lines"]].first().to_csv(out / "windows.csv")
    summ = summarize(df)
    summ.to_csv(out / "summary.csv", index=False)

    lines = [f"misspecification check: {len(sel)} windows, {len(df)} fits, {args.workers} workers, "
             f"{time.time() - t0:.0f} s", ""]
    w = df[df["gen"] == "mixture"]["mix_w"]
    rw = df.groupby("window")[["r_window", "r_lines"]].first()
    lines.append(f"markov: adjacent correlation per window (windows with informative lines) median "
                 f"{rw.loc[rw['r_lines'] > 0, 'r_window'].median():.2f} "
                 f"(IQR {rw.loc[rw['r_lines'] > 0, 'r_window'].quantile(0.25):.2f} to "
                 f"{rw.loc[rw['r_lines'] > 0, 'r_window'].quantile(0.75):.2f}); "
                 f"default 0.5 used in {int((rw['r_lines'] == 0).sum())} windows")
    if len(w):
        lines.append(f"mixture: share of lines with 0 < w < 1: {((w > 0) & (w < 1)).mean():.3f}")
    lines.append("total variation distance between generating and fitted distribution, median (90th pct): " +
                 ", ".join(f"{g} {df[df.gen == g]['tv'].median():.3f} ({df[df.gen == g]['tv'].quantile(0.9):.3f})"
                           for g in GENS if (df.gen == g).any()))
    lines.append("")
    lines.append("realism: correlation of the empirical metrics of simulated and CCLE reads over all pairs")
    for g in GENS:
        x = df[df.gen == g]
        if len(x):
            lines.append(f"  {g:8s} " + ", ".join(
                f"{k} r {np.corrcoef(x[f'emp_{k}'], x[f'real_{k}'])[0, 1]:.3f} "
                f"(mean sim {x[f'emp_{k}'].mean():.3f}, CCLE {x[f'real_{k}'].mean():.3f})" for k in METRICS))
    lines.append("")
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        lines.append(summ.round(4).to_string(index=False))
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
