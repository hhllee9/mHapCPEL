"""Population values of all eleven metrics for every setting of Supplementary Table S3 (analysis A4).

Covers the CPEL scenarios of S.1 (N = 4, 6 and [5,5]) and S.2 (N = 4) and the mixture scenario M of
S.3. Values are computed by enumerating the 2^N methylation states (population_values.py).
Writes results/A4_readpair/population_values_all.csv.

Usage (from scripts/, env cpel): python code/A4/population_values_all.py
"""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "A4"))
import population_values as P  # noqa: E402

# (N label, n, scenario, theta1 label, theta2 label, group 1, group 2); components are (w, alpha..., beta)
SETTINGS = []
for nlab, n in (("4", [4]), ("6", [6])):
    for sc in "ABCD":
        g1, g2 = P.SCENARIOS[sc]
        SETTINGS.append((nlab, n, sc, g1, g2))
SETTINGS += [
    ("[5,5]", [5, 5], "A", [(1.0, 0.5, 0.5, 0.5)], [(1.0, 0.5, 0.5, 0.5)]),
    ("[5,5]", [5, 5], "E", [(1.0, -1.0, -0.5, 1.0)], [(1.0, 0.0, -0.5, -1.0)]),
    ("[5,5]", [5, 5], "F", [(1.0, -1.0, -1.0, 1.0)], [(1.0, 0.0, 0.0, -1.0)]),
    ("4", [4], "M", *P.SCENARIOS["M"]),
]


def main():
    out = ROOT / "results" / "A4_readpair" / "population_values_all.csv"
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["N", "scenario", "group"] + P.METRICS)
        for nlab, n, sc, g1, g2 in SETTINGS:
            for gi, comps in ((1, g1), (2, g2)):
                m = P.population_metrics(n, comps)
                w.writerow([nlab, sc, gi] + [f"{m[k]:.6f}" for k in P.METRICS])
    print("wrote", out)


if __name__ == "__main__":
    main()
