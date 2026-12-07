"""Every number of analysis A3 quoted in Supplementary S.6, the Discussion and the response letter,
recomputed from one tables folder (summary_long.csv, identity.csv, strata.csv).

Pooled over the 15 parameter vectors: bias = root mean square of the 15 biases; RMSE = root mean
squared error over all their replicates (weighted by the replicates with a defined value).

Usage: python a3_numbers.py <tables dir>
"""
import csv
import math
import sys
from collections import defaultdict

T = sys.argv[1]
rows = list(csv.DictReader(open(f"{T}/summary_long.csv")))
WGBS = ["wgbs_se100", "wgbs_se150", "wgbs_pe150"]
LAYOUTS = WGBS + ["rrbs_se100"]
f = lambda v: float(v)

S = defaultdict(list)          # (N, layout, depth, metric, estimator) -> rows of the 15 vectors
for r in rows:
    S[(int(r["N"]), r["layout"], int(r["depth"]), r["metric"], r["estimator"])].append(r)


def pooled(key):
    g = S[key]
    if not g:
        return None, None
    b = math.sqrt(sum(f(r["bias"]) ** 2 for r in g) / len(g))
    w = [int(r["n_defined"]) for r in g]
    rm = math.sqrt(sum(f(r["rmse"]) ** 2 * k for r, k in zip(g, w)) / sum(w)) if sum(w) else None
    return b, rm


def rng(vals):
    vals = [v for v in vals if v is not None]
    return f"{min(vals):.3f} to {max(vals):.3f}"


out = []
p = out.append
# MML
p("MML pooled bias max (both estimators, all settings): "
  f"{max(pooled(k)[0] for k in S if k[3] == 'MML'):.4f}")
# empirical, WGBS d = 20
for m in ("PDR", "CHALM", "MCR"):
    p(f"empirical all reads, WGBS d=20, {m}: pooled bias {rng([pooled((N, l, 20, m, 'empirical'))[0] for N in (6, 10) for l in WGBS])}; "
      f"single-vector max |bias| {max(abs(f(r['bias'])) for N in (6, 10) for l in WGBS for r in S[(N, l, 20, m, 'empirical')]):.3f}")
for m in ("PDR", "CHALM"):
    p(f"empirical >= 4 CpG, WGBS d=20, {m}: pooled bias {rng([pooled((N, l, 20, m, 'empirical_k4'))[0] for N in (6, 10) for l in WGBS])}")
p("empirical PDR, RRBS d=20, pooled bias N=6, N=10: "
  + ", ".join(f"{pooled((N, 'rrbs_se100', 20, 'PDR', 'empirical'))[0]:.3f}" for N in (6, 10)))
# CPEL bias
four = ("PDR", "CHALM", "MCR", "NME")
p(f"CPEL pooled bias max at d=20 ({', '.join(four)}; all N and layouts): "
  f"{max(pooled((N, l, 20, m, 'cpel'))[0] for N in (6, 10) for l in LAYOUTS for m in four):.4f}")
p(f"CPEL single-vector max |bias| at d=20 (same): "
  f"{max(abs(f(r['bias'])) for N in (6, 10) for l in LAYOUTS for m in four for r in S[(N, l, 20, m, 'cpel')]):.4f}")
p(f"CPEL pooled bias max at d=5 (same): "
  f"{max(pooled((N, l, 5, m, 'cpel'))[0] for N in (6, 10) for l in LAYOUTS for m in four):.4f}")
p(f"CPEL pooled bias max at d=20, WGBS, PDR/CHALM/MCR (Editor 1): "
  f"{max(pooled((N, l, 20, m, 'cpel'))[0] for N in (6, 10) for l in WGBS for m in ('PDR', 'CHALM', 'MCR')):.4f}")
p(f"empirical pooled bias range at d=20, WGBS, PDR/CHALM/MCR (Editor 1): "
  f"{rng([pooled((N, l, 20, m, 'empirical'))[0] for N in (6, 10) for l in WGBS for m in ('PDR', 'CHALM', 'MCR')])}")
# RMSE comparisons
lower, total, lower4, total4 = 0, 0, 0, 0
for N in (6, 10):
    for l in LAYOUTS:
        for d in (5, 10, 20, 40):
            for m in four:
                c, e = pooled((N, l, d, m, "cpel"))[1], pooled((N, l, d, m, "empirical"))[1]
                total += 1
                lower += c < e
                if m in ("PDR", "CHALM"):
                    e4 = pooled((N, l, d, m, "empirical_k4"))[1]
                    total4 += 1
                    lower4 += c < e4
p(f"pooled RMSE: CPEL lower than empirical (all reads) in {lower}/{total}; lower than empirical >= 4 CpG in {lower4}/{total4}")
ratios = [pooled((N, l, 20, m, "empirical"))[1] / pooled((N, l, 20, m, "cpel"))[1]
          for N in (6, 10) for l in WGBS for m in ("PDR", "CHALM", "MCR")]
ratios4 = [pooled((N, l, 20, m, "empirical_k4"))[1] / pooled((N, l, 20, m, "cpel"))[1]
           for N in (6, 10) for l in WGBS for m in ("PDR", "CHALM")]
bratios = [pooled((N, l, 20, m, "empirical"))[0] / pooled((N, l, 20, m, "cpel"))[0]
           for N in (6, 10) for l in WGBS for m in ("PDR", "CHALM", "MCR")]
p(f"WGBS d=20 RMSE ratio empirical/CPEL (PDR, CHALM, MCR): {min(ratios):.2f} to {max(ratios):.2f}; "
  f">= 4 CpG (PDR, CHALM): {min(ratios4):.2f} to {max(ratios4):.2f}; pooled bias ratio {min(bratios):.1f} to {max(bratios):.1f}")
# per-vector comparisons
wins, comp, out_of = 0, 0, []
for (N, l, d, m, est), g in S.items():
    if est not in ("empirical", "empirical_k4") or m not in ("PDR", "CHALM", "MCR"):
        continue
    cg = {(r["alpha"], r["beta"]): r for r in S[(N, l, d, m, "cpel")]}
    for r in g:
        if r["rmse"] in ("", "nan"):
            continue
        comp += 1
        if f(r["rmse"]) < f(cg[(r["alpha"], r["beta"])]["rmse"]):
            wins += 1
            out_of.append(f(r["truth"]))
p(f"single vectors: empirical RMSE lower in {wins}/{comp} ({100 * wins / comp:.0f}%); truth of these: "
  f"{sum(t < 0.3 for t in out_of)} below 0.3, {sum(t > 0.99 for t in out_of)} above 0.99, "
  f"{sum(0.3 <= t <= 0.99 for t in out_of)} in between")
# identity
ident = list(csv.DictReader(open(f"{T}/identity.csv")))
cp = [r for r in ident if r["estimator"] == "cpel"]
em = [r for r in ident if r["estimator"] == "empirical"]
p(f"identity: CPEL largest |CHALM - (MML + MCR)| {max(f(r['max_abs_dev']) for r in cp):.3g}; empirical mean "
  f"{min(f(r['mean_dev']) for r in em):.4f} to {max(f(r['mean_dev']) for r in em):.4f}, largest |.| "
  f"{max(f(r['max_abs_dev']) for r in em):.3f}")
# strata
st = list(csv.DictReader(open(f"{T}/strata.csv")))
for est in ("empirical", "cpel"):
    vals = [(r["N"], r["bias_rms_all_complete"], r["bias_rms_partial"]) for r in st
            if r["layout"] == "rrbs_se100" and r["metric"] == "PDR" and r["depth"] == "20" and r["estimator"] == est]
    p(f"strata RRBS PDR d=20 {est}: " + "; ".join(f"N={a}: every read complete {float(b):.3f}, other {float(c):.3f}"
                                                   for a, b, c in vals))
print("\n".join(out))
