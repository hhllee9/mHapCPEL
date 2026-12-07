"""Rejection rate of the two-sided permutation test of the mean difference when the two groups have
the same mean but differently shaped per-sample distributions (simplified scenario M, qFDRP).
Group 1: 20 reads, each fully methylated or unmethylated with prob 0.5 (mixture of two pure cell types).
Group 2: 20 reads, 4 independent CpG sites with level 0.5. qFDRP = mean over CpG of 2k(T-k)/(T(T-1))."""
import itertools
import numpy as np

rng = np.random.default_rng(20261207)
T, N = 20, 4


def qf(k):
    return 2 * k * (T - k) / (T * (T - 1))


def g1(m):
    return qf(rng.binomial(T, 0.5, size=m))


def g2(m):
    return qf(rng.binomial(T, 0.5, size=(m, N))).mean(axis=1)


def test(a, b, plans):
    pooled = np.concatenate([a, b]); m = len(a)
    s = abs(a.mean() - b.mean())
    tot = pooled.sum()
    perm = np.array([abs(2 * pooled[list(p)].sum() / m - tot / m) for p in plans])
    return (perm >= s - 1e-12).mean()


for m in (5, 8, 12):
    allc = list(itertools.combinations(range(2 * m), m))
    plans = allc if len(allc) <= 2000 else [allc[i] for i in rng.choice(len(allc), 1000, replace=False)]
    rej = np.mean([test(g1(m), g2(m), plans) <= 0.05 for _ in range(3000)])
    a, b = g1(100000), g2(100000)
    print(f"m={m}: rejection {rej:.3f} (MCSE {np.sqrt(rej*(1-rej)/3000):.3f}); "
          f"means {a.mean():.4f} {b.mean():.4f}; sd {a.std():.4f} {b.std():.4f}")
