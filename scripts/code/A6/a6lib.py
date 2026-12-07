"""Shared functions of analysis A6: exact CPEL computations for one window of N CpG sites with a single
alpha and beta (K = 1), by enumeration of the 2^N methylation states, and the empirical metrics.

State x has CpG states x_n in {0, 1} (1 = methylated); with s_n = 2 x_n - 1 the CPEL distribution is
p(x) proportional to exp(alpha * sum_n s_n + beta * sum_n s_n s_{n+1}), as in mHapCPEL
(Inference.create_Ux with n = [N]).

A read is (first, states, count): it covers the CpG sites first, ..., first + len(states) - 1 of the
window, with the given 0/1 states, and stands for `count` identical reads (mHap collapses them).
"""
import random

import numpy as np
from scipy.special import logsumexp

K_MIN = 4          # CHALM uses reads covering at least 4 CpG sites (mHapSuite -k4Plus 4)


def seed_stream(seed, *keys):
    return int(np.random.SeedSequence([seed, *keys]).generate_state(1)[0])


def seed_globals(s):
    """The optimizer of mHapCPEL draws from both random and np.random."""
    np.random.seed(s)
    random.seed(s)


class Window:
    """Enumeration of the 2^N states of an N-CpG window."""

    def __init__(self, N):
        self.N = N
        idx = np.arange(2 ** N)
        self.X = ((idx[:, None] >> np.arange(N)[::-1]) & 1).astype(np.int8)   # column n = CpG site n
        s = 2.0 * self.X - 1.0
        self.f1 = s.sum(1)
        self.f2 = (s[:, 1:] * s[:, :-1]).sum(1)
        meth = self.X.mean(1)
        anym = self.X.any(1)
        # population values are expectations of these per-molecule quantities
        self.q = {"MML": meth, "CHALM": anym.astype(float), "MCR": np.where(anym, 1.0 - meth, 0.0)}

    def logp(self, alpha, beta):
        e = alpha * self.f1 + beta * self.f2
        return e - logsumexp(e)

    def probs(self, theta):
        """theta: (M, 2) array -> (M, 2^N) state probabilities."""
        e = theta[:, :1] * self.f1[None, :] + theta[:, 1:2] * self.f2[None, :]
        e -= e.max(1, keepdims=True)
        p = np.exp(e)
        return p / p.sum(1, keepdims=True)

    def truth(self, theta, chunk=20000):
        """Population MML, CHALM and MCR of the window under each row of theta (M, 2)."""
        theta = np.asarray(theta, float)
        out = {k: np.empty(len(theta)) for k in self.q}
        for i in range(0, len(theta), chunk):
            p = self.probs(theta[i:i + chunk])
            for k, v in self.q.items():
                out[k][i:i + chunk] = p @ v
        return out

    def masks(self, reads):
        """Unique read patterns: (P, 2^N) 0/1 matrix of the states consistent with each, and counts."""
        keys = {}
        for first, st, cnt in reads:
            k = (int(first), np.asarray(st, np.int8).tobytes())
            keys[k] = keys.get(k, 0) + int(cnt)
        M = np.empty((len(keys), len(self.X)))
        counts = np.empty(len(keys))
        for i, ((first, b), c) in enumerate(keys.items()):
            st = np.frombuffer(b, np.int8)
            M[i] = np.all(self.X[:, first:first + len(st)] == st[None, :], axis=1)
            counts[i] = c
        return M, counts

    def nll(self, reads):
        """Minus the marginal log-likelihood of the reads as a function of theta = (alpha, beta)."""
        M, counts = self.masks(reads)

        def f(theta):
            lp = self.logp(float(theta[0]), float(theta[1]))
            return -float(counts @ np.log(M @ np.exp(lp)))

        return f


def empirical(reads):
    """Empirical metrics of one window in one sample, as in the paper (Section 2.2, Eq. 11b):
    MML and MCR from all reads, CpG-weighted; S = MML + MCR; CHALM from the reads covering at least
    K_MIN CpG sites (mHapSuite). Returns MML, MCR, S, CHALM, number of reads, reads with >= K_MIN sites."""
    calls = meth = mcr_num = 0
    n_all = n4 = n4_meth = 0
    for first, st, cnt in reads:
        L = len(st)
        m = int(np.sum(st))
        calls += cnt * L
        meth += cnt * m
        if m > 0:
            mcr_num += cnt * (L - m)
        n_all += cnt
        if L >= K_MIN:
            n4 += cnt
            n4_meth += cnt * (m > 0)
    mml = meth / calls if calls else np.nan
    mcr = mcr_num / calls if calls else np.nan
    chalm = n4_meth / n4 if n4 else np.nan
    return mml, mcr, mml + mcr, chalm, n_all, n4
