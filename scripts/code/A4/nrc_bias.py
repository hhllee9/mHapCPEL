"""A4: finite-sample bias of the empirical NRC (and RC, qFDRP) with complete reads.

Population NRC, RC and qFDRP are equal in the two groups of scenarios C and M, but the
baseline term of NRC, p^2 + (1 - p)^2, is computed from an estimated p and is biased upward by
2 Var(p_hat). Var(p_hat) depends on how strongly the CpG sites of one read are correlated, so
the expected empirical NRC differs between groups at finite depth and the difference shrinks
with the number of reads. Writes results/A4_readpair/nrc_bias.csv.

Usage (from scripts/, env cpel): python code/A4/nrc_bias.py
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "A4"))
import population_values as P  # noqa: E402
import ObservedMetrics as O  # noqa: E402  (mHapCPEL_qfdrp, set up by population_values)

rng = np.random.default_rng(20261207)
rows = ["scenario,group,reads,samples,mean_NRC,se_NRC,mean_RC,mean_qFDRP,population_NRC"]
for sc in ("C", "M"):
    for g, comps in enumerate(P.SCENARIOS[sc], 1):
        X, p = P.mixture_pmf([4], comps)
        pop = P.population_metrics([4], comps)
        for reads in (20, 50, 200):
            vals = []
            for _ in range(2000):
                x = X[rng.choice(len(p), size=reads, p=p)]
                m = O.compute_region_metrics(x)
                vals.append((m["NRC"], m["RC"], m["qFDRP"]))
            v = np.array(vals)
            rows.append(f"{sc},{g},{reads},{len(v)},{v[:, 0].mean():.5f},{v[:, 0].std(ddof=1) / np.sqrt(len(v)):.5f},"
                        f"{v[:, 1].mean():.5f},{v[:, 2].mean():.5f},{pop['NRC']:.5f}")
out = ROOT / "results" / "A4_readpair" / "nrc_bias.csv"
out.write_text("\n".join(rows) + "\n")
print("\n".join(rows))
