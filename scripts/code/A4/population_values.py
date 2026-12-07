"""Population values of the five model metrics and the six read-pair metrics (analysis A4).

For complete reads drawn independently from a distribution p(x) on {-1, +1}^N, the expected
values of the empirical metrics of Supplementary Table S2 and Section S.3 are
  MML   = mean_n q_n, with q_n = Pr[X_n = 1]
  NME   = -sum_x p(x) log2 p(x) / N
  PDR   = 1 - p(all unmethylated) - p(all methylated)
  CHALM = 1 - p(all unmethylated);  MCR = CHALM - MML
  FDRP  = Pr[two reads differ at >= 1 site] = 1 - sum_x p(x)^2
  qFDRP = mean_n 2 q_n (1 - q_n);   RC = 1 - qFDRP
  CC    = mean over CpG pairs m < n of Pr[X_m = X_n]
  NRC   = RC - (MML^2 + (1 - MML)^2);  NCC = CC - (MML^2 + (1 - MML)^2)
(FDRP, qFDRP, RC and NRC are limits for many reads; the others are exact expectations.)
qFDRP, RC and NRC depend on p(x) only through the per-CpG levels q_n.

A population is a list of (weight, alpha..., beta) components; one component is a CPEL
distribution, two or more a mixture. Writes results/A4_readpair/population_values.csv.

Usage (from scripts/, env cpel): python code/A4/population_values.py [--check]
"""
import argparse
import os
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
os.environ.setdefault("MHAPCPEL_SRC", str(ROOT / "code" / "mHapCPEL_qfdrp" / "src"))
sys.path.insert(0, str(ROOT / "code" / "tests"))
import cpel_audit_lib as A  # noqa: E402

METRICS = ["MML", "NME", "PDR", "CHALM", "MCR", "FDRP", "qFDRP", "RC", "CC", "NRC", "NCC"]

# scenario: (group 1, group 2); every group is a list of (weight, alpha, beta) with N = 4
SCENARIOS = {
    "A": ([(1.0, 0.5, 0.5)], [(1.0, 0.5, 0.5)]),
    "B": ([(1.0, 0.5, 0.5)], [(1.0, -0.5, 0.5)]),
    "C": ([(1.0, 0.0, 0.5)], [(1.0, 0.0, 0.0)]),
    "D": ([(1.0, -1.0, 1.0)], [(1.0, 0.0, -1.0)]),
    "M": ([(0.5, 2.0, 1.0), (0.5, -2.0, 1.0)], [(1.0, 0.0, 0.0)]),
}


def mixture_pmf(n, comps):
    X, p = None, 0.0
    for w, *theta in comps:
        X, pk, _ = A.exact_pmf(n, theta[:-1], theta[-1])
        p = p + w * pk
    return X, p


def population_metrics(n, comps):
    return metrics_from_pmf(*mixture_pmf(n, comps))


def metrics_from_pmf(X, p):
    N = X.shape[1]
    meth = X == 1
    k = meth.sum(axis=1)
    q = p @ meth
    mml = float(q.mean())
    base = mml ** 2 + (1 - mml) ** 2
    nz = p > 0
    out = dict(MML=mml,
               NME=float(-np.sum(p[nz] * np.log2(p[nz])) / N),
               PDR=float(np.sum(p * ((k >= 1) & (k < N)))),
               CHALM=float(np.sum(p * (k >= 1))))
    out["MCR"] = out["CHALM"] - mml
    out["FDRP"] = float(1 - np.sum(p ** 2))
    out["qFDRP"] = float(np.mean(2 * q * (1 - q)))
    out["RC"] = 1 - out["qFDRP"]
    out["CC"] = float(np.mean([np.sum(p * (X[:, a] == X[:, b])) for a, b in combinations(range(N), 2)]))
    out["NRC"] = out["RC"] - base
    out["NCC"] = out["CC"] - base
    return out


def check(n, comps, reads, seed):
    """Compare with ObservedMetrics on many simulated complete reads."""
    import ObservedMetrics as O
    rng = np.random.default_rng(seed)
    X, p = mixture_pmf(n, comps)
    x = X[rng.choice(len(p), size=reads, p=p)]
    obs = O.compute_region_metrics(x)
    pop = population_metrics(n, comps)
    return {k: obs[k] - pop[k] for k in METRICS}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="also compare with 4,000 simulated reads")
    a = ap.parse_args()
    out = ROOT / "results" / "A4_readpair"
    out.mkdir(parents=True, exist_ok=True)
    n = [4]
    rows = ["scenario,group,population," + ",".join(METRICS)]
    for sc, groups in SCENARIOS.items():
        for g, comps in enumerate(groups, 1):
            v = population_metrics(n, comps)
            label = "+".join(f"{w:g}x({a:g} {b:g})" for w, a, b in comps)
            rows.append(f"{sc},{g},{label}," + ",".join(f"{v[k]:.6f}" for k in METRICS))
            if a.check:
                d = check(n, comps, 4000, 7 + g)
                print(sc, g, "max |simulated - population| =", f"{max(abs(x) for x in d.values()):.4f}",
                      {k: round(x, 4) for k, x in d.items() if abs(x) > 0.01})
    (out / "population_values.csv").write_text("\n".join(rows) + "\n")
    print("\n".join(rows))


if __name__ == "__main__":
    main()
