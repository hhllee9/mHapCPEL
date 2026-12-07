"""A4: bias of CPEL-based metrics when the data come from a mixture of two populations.

With complete reads and many reads per sample, the CPEL maximum-likelihood estimate converges to
the parameter that minimizes the Kullback-Leibler divergence from the true distribution p to the
model, i.e. maximizes sum_x p(x) log p_theta(x). Because CPEL is an exponential family with
sufficient statistics sum_n x_n (per subregion) and sum_n x_n x_{n+1}, this projection matches
the mean methylation level and the mean nearest-neighbour product of p exactly; MML is therefore
unbiased, and the other metrics differ from their mixture values by an amount that depends on
the higher-order structure of p.

Grid: one subregion of N = 4 or 6 CpG sites; two components (alpha, beta) from
alpha in {-2, -1, 0, 1, 2} x beta in {-0.5, 0, 0.5, 1}, every unordered pair of distinct
components, weight of the first component 0.1, 0.3 or 0.5. Writes
results/A4_readpair/misspecification.csv and prints a summary, including scenario M.

Usage (from scripts/, env cpel): python code/A4/misspecification.py
"""
import itertools
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "A4"))
import population_values as P  # noqa: E402

A = P.A
FIVE = ["MML", "NME", "PDR", "CHALM", "MCR"]


def project(X, p, N):
    """KL projection of p onto CPEL with one subregion; returns (alpha, beta)."""
    s1 = X.sum(axis=1).astype(float)
    s2 = (X[:, :-1] * X[:, 1:]).sum(axis=1).astype(float)
    target = np.array([p @ s1, p @ s2])

    def f(t):
        lw = t[0] * s1 + t[1] * s2
        m = lw.max()
        logz = m + np.log(np.exp(lw - m).sum())
        q = np.exp(lw - logz)
        return logz - t @ target, np.array([q @ s1, q @ s2]) - target

    res = minimize(f, x0=np.zeros(2), jac=True, method="BFGS", options=dict(gtol=1e-10, maxiter=1000))
    return res.x, res


def main():
    comps = [(a, b) for a in (-2, -1, 0, 1, 2) for b in (-0.5, 0, 0.5, 1)]
    rows = ["N,w,alpha1,beta1,alpha2,beta2,alpha_star,beta_star," + ",".join(f"{k}_mix,{k}_cpel,{k}_bias" for k in FIVE)]
    bias = {k: [] for k in FIVE}
    for N in (4, 6):
        for (c1, c2), w in itertools.product(itertools.combinations(comps, 2), (0.1, 0.3, 0.5)):
            X, p = P.mixture_pmf([N], [(w, *c1), (1 - w, *c2)])
            th, res = project(X, p, N)
            assert res.success or np.max(np.abs(res.jac)) < 1e-7, res
            Xc, pc, _ = A.exact_pmf([N], [th[0]], th[1])
            mix, fit = P.metrics_from_pmf(X, p), P.metrics_from_pmf(Xc, pc)
            for k in FIVE:
                bias[k].append((N, fit[k] - mix[k]))
            rows.append(f"{N},{w},{c1[0]},{c1[1]},{c2[0]},{c2[1]},{th[0]:.6f},{th[1]:.6f}," +
                        ",".join(f"{mix[k]:.6f},{fit[k]:.6f},{fit[k] - mix[k]:.6f}" for k in FIVE))
    out = ROOT / "results" / "A4_readpair" / "misspecification.csv"
    out.write_text("\n".join(rows) + "\n")
    print(f"{len(rows) - 1} mixtures -> {out}")
    for N in (4, 6):
        print(f"N = {N}: |bias| median / 90th percentile / max")
        for k in FIVE:
            v = np.abs([b for n, b in bias[k] if n == N])
            print(f"  {k:6s} {np.median(v):.4f} {np.quantile(v, 0.9):.4f} {v.max():.4f}")
    X, p = P.mixture_pmf([4], P.SCENARIOS["M"][0])
    th, _ = project(X, p, 4)
    Xc, pc, _ = A.exact_pmf([4], [th[0]], th[1])
    mix, fit = P.metrics_from_pmf(X, p), P.metrics_from_pmf(Xc, pc)
    print("scenario M group 1: projection alpha, beta =", th.round(3),
          {k: round(fit[k] - mix[k], 4) for k in FIVE})


if __name__ == "__main__":
    main()
