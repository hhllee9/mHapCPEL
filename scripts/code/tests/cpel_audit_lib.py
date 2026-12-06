"""Reference implementations used to audit the CPELmHap code (analysis A7).

Everything here is computed by brute-force enumeration of all 2^N methylation
states, so it does not share any code path with CPELmHap. States are coded
-1 (unmethylated) / +1 (methylated), as in CPELmHap.
"""
from __future__ import annotations

import itertools
import os
import sys
from math import comb

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# CPELMHAP_SRC selects another CPELmHap checkout (for example a patched branch)
CPEL_SRC = os.environ.get("CPELMHAP_SRC") or os.path.normpath(os.path.join(HERE, "..", "CPELmHap", "src"))
if CPEL_SRC not in sys.path:
    sys.path.insert(0, CPEL_SRC)


# ----------------------------------------------------------------------------
# Exact distribution by enumeration
# ----------------------------------------------------------------------------
def site_alpha(n, alpha):
    """Expand subregion alphas to one value per CpG site."""
    return np.repeat(np.asarray(alpha, float), np.asarray(n, int))


def all_states(N):
    return np.array(list(itertools.product([-1, 1], repeat=N)), dtype=int)


def energy(x, a_site, beta):
    """U(x) = -sum_n a_n x_n - beta sum_n x_n x_{n+1} (paper Eq. 15 with x in {-1,1})."""
    return -(np.dot(a_site, x) + beta * np.sum(x[:-1] * x[1:]))


def exact_pmf(n, alpha, beta):
    """Return (states, probabilities, logZ) by enumeration."""
    a_site = site_alpha(n, alpha)
    X = all_states(len(a_site))
    log_w = np.array([-energy(x, a_site, beta) for x in X])
    m = log_w.max()
    logZ = m + np.log(np.exp(log_w - m).sum())
    return X, np.exp(log_w - logZ), logZ


def exact_metrics(n, alpha, beta):
    """Population metrics as functionals of p(x) (paper Eqs. 3, 5, 7, 9, 13)."""
    X, p, logZ = exact_pmf(n, alpha, beta)
    N = X.shape[1]
    meth = (X == 1)
    n_meth = meth.sum(axis=1)
    mml = float(np.sum(p * n_meth / N))
    any_meth = n_meth >= 1
    all_meth = n_meth == N
    chalm = float(np.sum(p * any_meth))
    pdr = float(np.sum(p * (any_meth & ~all_meth)))
    # MCR as an explicit functional: expected fraction of unmethylated CpGs
    # carried by reads that contain at least one methylated CpG.
    mcr = float(np.sum(p * any_meth * (N - n_meth) / N))
    nme = float(-np.sum(p * np.log2(p)) / N)
    return dict(MML=mml, PDR=pdr, CHALM=chalm, MCR=mcr, NME=nme, logZ=float(logZ))


def code_metrics(n, alpha, beta):
    """The same metrics computed with the CPELmHap closed-form functions."""
    import Inference as I
    n = np.asarray(n, int)
    theta = np.r_[np.asarray(alpha, float), float(beta)]
    g = I.get_grad_logZ(n, theta)
    mml = I.comp_mml(n, g)
    return dict(MML=mml,
                PDR=I.comp_pdr(n, theta),
                CHALM=I.comp_chalm(n, theta),
                MCR=I.comp_mcr(n, theta, g),
                NME=I.comp_nme(n, theta, g),
                logZ=I.comp_logZ(n, theta[:-1], theta[-1]))


def random_settings(k, seed, max_sub=3, max_ncpg=4, lim=3.0):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(k):
        K = int(rng.integers(1, max_sub + 1))
        n = rng.integers(1, max_ncpg + 1, size=K)
        if n.sum() < 2:
            n[0] = 2
        alpha = rng.uniform(-lim, lim, size=K)
        beta = float(rng.uniform(-lim, lim))
        out.append((n, alpha, beta))
    return out


# ----------------------------------------------------------------------------
# Marginal likelihood of partially observed reads (paper Eq. 17)
# ----------------------------------------------------------------------------
def exact_marginal(x_obs, n, alpha, beta):
    """Sum of p(x) over all complete x compatible with the observed entries (0 = missing)."""
    X, p, _ = exact_pmf(n, alpha, beta)
    obs = x_obs != 0
    keep = np.all(X[:, obs] == x_obs[obs], axis=1)
    return float(p[keep].sum())


def code_marginal(x_obs, n, alpha, beta):
    """exp(-minus-log-likelihood) for one read, from CPELmHap create_Llkhd."""
    import Inference as I
    L = I.create_Llkhd(np.asarray(n, int), np.asarray(x_obs, float).reshape(1, -1))
    return float(np.exp(-L(np.r_[np.asarray(alpha, float), float(beta)])))


def random_partial_read(N, rng, p_missing=0.4):
    while True:
        x = rng.choice([-1, 1], size=N)
        x[rng.random(N) < p_missing] = 0
        if np.any(x != 0):
            return x


# ----------------------------------------------------------------------------
# Empirical (read-level) metrics, written directly from Supplementary Table S2
# ----------------------------------------------------------------------------
def table_s2_metrics(xobs):
    """MML, MCR, PDR, CHALM, CpG-weighted CHALM from a reads x CpGs matrix (-1/0/1)."""
    x = np.asarray(xobs)
    Nt = (x != 0).sum(axis=1)
    Mt = (x == 1).sum(axis=1)
    It = (Mt >= 1).astype(float)
    nonempty = Nt > 0
    mml = Mt.sum() / Nt.sum()
    mcr = np.sum(It * (Nt - Mt)) / Nt.sum()
    pdr = np.sum((Mt >= 1) & (Mt <= Nt - 1) & (Nt >= 2)) / len(x)
    chalm = It[nonempty].sum() / nonempty.sum()
    chalm_w = np.sum(Nt * It) / Nt.sum()
    Nbar = Nt[nonempty].mean()
    cov = np.mean((Nt[nonempty] - Nbar) * (It[nonempty] - It[nonempty].mean()))
    return dict(MML=mml, MCR=mcr, PDR=pdr, CHALM=chalm, CHALM_w=chalm_w,
                cov_term=cov / Nbar)


def pairwise_s3_metrics(xobs):
    """FDRP and qFDRP exactly as written in Supplementary S.3 (denominator C(T,2),
    qFDRP gives each read pair the weight 1 and uses its fraction of discordant
    shared CpGs). Pairs without shared CpGs contribute 0 to the numerators."""
    x = np.asarray(xobs)
    T = len(x)
    fd = 0.0
    qf = 0.0
    for s in range(T):
        for t in range(s + 1, T):
            shared = (x[s] != 0) & (x[t] != 0)
            if not shared.any():
                continue
            disc = np.sum(x[s][shared] != x[t][shared])
            fd += disc > 0
            qf += disc / shared.sum()
    return dict(FDRP=fd / comb(T, 2), qFDRP=qf / comb(T, 2))


def pairwise_region_metrics(xobs):
    """Region-level FDRP and qFDRP over read pairs that share at least one CpG
    (revised Supplementary S.3): FDRP = fraction of discordant pairs; qFDRP_pair =
    equal-weight mean of each pair's fraction of discordant shared CpGs (Scherer
    et al. 2020); qFDRP_pooled = all discordant shared CpGs / all shared CpGs."""
    x = np.asarray(xobs)
    T = len(x)
    n_pairs = n_disc = 0
    frac_sum = d_sum = h_sum = 0.0
    for s in range(T):
        for t in range(s + 1, T):
            shared = (x[s] != 0) & (x[t] != 0)
            h = int(shared.sum())
            if h == 0:
                continue
            d = int(np.sum(x[s][shared] != x[t][shared]))
            n_pairs += 1
            n_disc += d > 0
            frac_sum += d / h
            d_sum += d
            h_sum += h
    nan = float("nan")
    return dict(FDRP=n_disc / n_pairs if n_pairs else nan,
                qFDRP_pair=frac_sum / n_pairs if n_pairs else nan,
                qFDRP_pooled=d_sum / h_sum if h_sum else nan)


def simulate_partial_reads(n, alpha, beta, T, rng, p_missing_end=0.3):
    """Draw complete reads from the exact pmf, then trim random ends (WGBS-like)."""
    X, p, _ = exact_pmf(n, alpha, beta)
    idx = rng.choice(len(X), size=T, p=p)
    reads = X[idx].copy()
    N = reads.shape[1]
    for r in reads:
        if rng.random() < p_missing_end:
            left = int(rng.integers(0, N - 1))
            right = int(rng.integers(left + 1, N + 1))
            r[:left] = 0
            r[right:] = 0
    return reads


# ----------------------------------------------------------------------------
# Sampler check
# ----------------------------------------------------------------------------
def sampler_check(n, alpha, beta, draws, seed):
    """Total variation distance and chi-square P between gen_x_mc draws and exact pmf."""
    import random
    from scipy.stats import chisquare
    import Simulations as S
    np.random.seed(seed)
    random.seed(seed)
    X, p, _ = exact_pmf(n, alpha, beta)
    index = {tuple(row): i for i, row in enumerate(X)}
    theta = np.r_[np.asarray(alpha, float), float(beta)]
    counts = np.zeros(len(X))
    for _ in range(draws):
        counts[index[tuple(S.gen_x_mc(np.asarray(n, int), theta))]] += 1
    tv = 0.5 * np.abs(counts / draws - p).sum()
    expected = p * draws
    ok = expected >= 5
    # pool sparse cells
    obs_c = np.r_[counts[ok], counts[~ok].sum()] if (~ok).any() else counts[ok]
    exp_c = np.r_[expected[ok], expected[~ok].sum()] if (~ok).any() else expected[ok]
    pval = float(chisquare(obs_c, exp_c).pvalue)
    return float(tv), pval
