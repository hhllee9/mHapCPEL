"""Figure 1: exact metrics of the CPEL model for one region of N CpG sites (K = 1), by enumeration of
the 2^N methylation states, and the empirical metrics of a set of complete reads.

CPEL with one subregion: p(x) = exp(alpha * sum_n s_n + beta * sum_n s_n s_{n+1}) / Z with s_n = 2 x_n - 1.
MML = E[mean x], CHALM = Pr[any x = 1], PDR = Pr[x not all equal], MCR = CHALM - MML,
NME = -sum p log2 p / N.
"""
import itertools
from collections import Counter

import numpy as np

NAMES = ["MML", "PDR", "CHALM", "MCR", "NME"]


def states(N):
    """All 2^N methylation states (rows), 0 = unmethylated, 1 = methylated."""
    return np.array(list(itertools.product([0, 1], repeat=N)), dtype=np.int8)


def exact_metrics(alpha, beta, N=4):
    """Exact MML, PDR, CHALM, MCR, NME for arrays alpha and beta of the same shape (float64)."""
    alpha, beta = np.broadcast_arrays(np.asarray(alpha, float), np.asarray(beta, float))
    X = states(N)
    s = 2.0 * X - 1.0
    m1 = s.sum(1)                                   # sum of spins
    m2 = (s[:, :-1] * s[:, 1:]).sum(1)              # sum of neighbour products
    E = alpha[..., None] * m1 + beta[..., None] * m2
    E = E - E.max(-1, keepdims=True)
    w = np.exp(E)
    Z = w.sum(-1, keepdims=True)
    p = w / Z
    logp = E - np.log(Z)
    nmeth = X.sum(1)
    mml = p @ (nmeth / N)
    chalm = p @ (nmeth > 0).astype(float)
    pdr = p @ ((nmeth > 0) & (nmeth < N)).astype(float)
    nme = -(p * logp).sum(-1) / (N * np.log(2.0))
    return {"MML": mml, "PDR": pdr, "CHALM": chalm, "MCR": chalm - mml, "NME": nme}


def log_z(alpha, beta, N=4):
    X = states(N)
    s = 2.0 * X - 1.0
    E = (np.asarray(alpha, float)[..., None] * s.sum(1)
         + np.asarray(beta, float)[..., None] * (s[:, :-1] * s[:, 1:]).sum(1))
    mx = E.max(-1)
    return mx + np.log(np.exp(E - mx[..., None]).sum(-1))


def closed_form_pdr_chalm(alpha, beta, N=4):
    """Eqs. 21 and 22 of the manuscript (K = 1): PDR = 1 - 2/Z exp((N-1) beta) cosh(N alpha),
    CHALM = 1 - exp(-N alpha + (N-1) beta) / Z, evaluated in log space."""
    lz = log_z(alpha, beta, N)
    a, b = np.asarray(alpha, float), np.asarray(beta, float)
    log_cosh = np.logaddexp(N * a, -N * a) - np.log(2.0)
    pdr = -np.expm1(np.log(2.0) + (N - 1) * b + log_cosh - lz)
    chalm = -np.expm1(-N * a + (N - 1) * b - lz)
    return pdr, chalm


def empirical_metrics(reads):
    """Empirical metrics of complete reads given as strings of 0/1 of equal length N."""
    X = np.array([[int(c) for c in r] for r in reads])
    N = X.shape[1]
    k = X.sum(1)
    mml = X.mean()
    chalm = (k > 0).mean()
    pdr = ((k > 0) & (k < N)).mean()
    f = np.array(list(Counter(reads).values()), float) / len(reads)
    nme = float(-(f * np.log2(f)).sum() / N)
    return {"MML": mml, "PDR": pdr, "CHALM": chalm, "MCR": chalm - mml, "NME": nme}


def simulate_reads(alpha, beta, n_reads, rng, N=4):
    """n_reads complete reads drawn from the exact CPEL distribution."""
    X = states(N)
    s = 2.0 * X - 1.0
    E = alpha * s.sum(1) + beta * (s[:, :-1] * s[:, 1:]).sum(1)
    p = np.exp(E - E.max())
    p /= p.sum()
    idx = rng.choice(len(X), size=n_reads, p=p)
    return ["".join(map(str, X[i])) for i in idx]
