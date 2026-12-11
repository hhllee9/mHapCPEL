"""Figure 1F: reads at five (alpha, beta) points and their metrics (N = 4).

For each point: the metrics of the 16 reads drawn in the published panel (transcribed from
Figure-1.pdf into panelF_reads_published.json), the exact values (f1lib.exact_metrics), the values
printed in the published table (observed/theoretical), a new draw of 16 reads (seed 20261208), and the
distribution of the observed metrics over NREP draws of 16 reads (mean, 2.5% and 97.5% quantiles).

Outputs in <out>: panel_f_table.tsv, panel_f_reads_new.json.
Usage (from scripts/, env cpel): python code/F1/panel_f.py [out_dir]
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import f1lib  # noqa: E402

N, NREADS, NREP, SEED = 4, 16, 10000, 20261208
POINTS = [(5.0, 5.0), (-5.0, 5.0), (0.0, 0.0), (5.0, -5.0), (-5.0, -5.0)]
# published table of Figure 1F, observed/theoretical, in the order MML, PDR, CHALM, MCR, NME
PUBLISHED = {(5.0, 5.0): [(1.0, 1.0), (0.0, 0.0), (1.0, 1.0), (0.0, 0.0), (0.0, 0.0)],
             (-5.0, 5.0): [(0.0, 0.0)] * 5,
             (0.0, 0.0): [(0.55, 0.50), (0.88, 0.88), (0.94, 0.94), (0.39, 0.44), (0.84, 1.0)],
             (5.0, -5.0): [(0.63, 0.63), (1.0, 1.0), (1.0, 1.0), (0.38, 0.38), (0.42, 0.50)],
             (-5.0, -5.0): [(0.41, 0.38), (1.0, 1.0), (1.0, 1.0), (0.59, 0.63), (0.48, 0.50)]}


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "results/F1_landscape"
    os.makedirs(out, exist_ok=True)
    here = os.path.dirname(os.path.abspath(__file__))
    pub_reads = json.load(open(os.path.join(here, "panelF_reads_published.json")))
    rng = np.random.default_rng(SEED)
    new_reads = {}
    lines = ["alpha\tbeta\tmetric\tpublished_observed\tpublished_theoretical\tpublished_reads\texact\t"
             "new_reads\tsampling_mean\tsampling_q025\tsampling_q975"]
    for a, b in POINTS:
        key = f"({a}, {b})"
        ex = f1lib.exact_metrics(a, b, N)
        obs_pub = f1lib.empirical_metrics(pub_reads[key])
        reads = f1lib.simulate_reads(a, b, NREADS, rng, N)
        new_reads[key] = reads
        obs_new = f1lib.empirical_metrics(reads)
        reps = np.array([[f1lib.empirical_metrics(f1lib.simulate_reads(a, b, NREADS, rng, N))[k]
                          for k in f1lib.NAMES] for _ in range(NREP)])
        for q, k in enumerate(f1lib.NAMES):
            po, pt = PUBLISHED[(a, b)][q]
            lines.append(f"{a}\t{b}\t{k}\t{po:.2f}\t{pt:.2f}\t{obs_pub[k]:.4f}\t{float(ex[k]):.4f}\t"
                         f"{obs_new[k]:.4f}\t{reps[:, q].mean():.4f}\t{np.quantile(reps[:, q], 0.025):.4f}\t"
                         f"{np.quantile(reps[:, q], 0.975):.4f}")
    open(os.path.join(out, "panel_f_table.tsv"), "w").write("\n".join(lines) + "\n")
    json.dump(new_reads, open(os.path.join(out, "panel_f_reads_new.json"), "w"), indent=1)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
