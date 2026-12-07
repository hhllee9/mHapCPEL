"""Read coverage per layout and bias by whether every read covers the whole window (analysis A3).

Writes <outdir>/read_stats.csv (per N, layout, depth: CpG sites per read relative to N,
fraction of complete reads and of reads with >= 4 CpG sites, fraction of replicates in
which every read is complete) and <outdir>/strata.csv (per N, layout, depth, metric and
estimator: bias pooled over the parameter grid as the root mean square of the per-vector
bias, separately for replicates with all reads complete and the others).

Usage (from scripts/, env cpel):
  python code/A3/strata_a3.py results/A3_readplacement/runs results/A3_readplacement/tables
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

METRICS = ["MML", "NME", "PDR", "CHALM", "MCR"]


def main():
    rundir, outdir = Path(sys.argv[1]), Path(sys.argv[2])
    outdir.mkdir(parents=True, exist_ok=True)
    stats, strata = [], []
    for d in sorted(rundir.iterdir()):
        if not (d / "results.npz").exists():
            continue
        meta = json.loads((d / "metadata.json").read_text())
        res = np.load(d / "results.npz")
        N = meta["N"]
        nr, nc, n4 = res["n_reads"], res["n_complete"], res["n_reads4"]
        allc = (nr > 0) & (nc == nr)                                   # (T, D, R)
        for di, dep in enumerate(meta["depths"]):
            sl = (slice(None), di)
            stats.append(dict(N=N, layout=meta["layout"], depth=dep,
                              cpg_per_read_frac=float(np.nanmean(res["mean_cpg_per_read"][sl]) / N),
                              complete_read_frac=float(nc[sl].sum() / nr[sl].sum()),
                              k4_read_frac=float(n4[sl].sum() / nr[sl].sum()),
                              all_complete_rep_frac=float(allc[sl].mean()),
                              reads=float(nr[sl].mean())))
            for m in ("PDR", "CHALM", "MCR"):
                j = METRICS.index(m)
                for est, arr in (("empirical", res["emp"][..., j]), ("cpel", res["cpel"][..., j])):
                    row = dict(N=N, layout=meta["layout"], depth=dep, metric=m, estimator=est)
                    for name, mask in (("all_complete", allc), ("partial", ~allc)):
                        b, n = [], 0
                        for ti in range(arr.shape[0]):
                            sel = mask[ti, di] & np.isfinite(arr[ti, di])
                            if sel.sum() >= 10:
                                b.append(arr[ti, di][sel].mean() - res["truth"][ti, j])
                                n += int(sel.sum())
                        row[f"bias_rms_{name}"] = float(np.sqrt(np.mean(np.square(b)))) if b else np.nan
                        row[f"n_{name}"] = n
                    strata.append(row)
    for name, tab in (("read_stats.csv", stats), ("strata.csv", strata)):
        with open(outdir / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(tab[0].keys()))
            w.writeheader()
            w.writerows(tab)
    for r in stats:
        print(f"N={r['N']} {r['layout']} d={r['depth']}: CpG/read {r['cpg_per_read_frac']:.2f} of N, "
              f"complete reads {r['complete_read_frac']:.2f}, >=4 CpG {r['k4_read_frac']:.2f}, "
              f"replicates with all reads complete {r['all_complete_rep_frac']:.2f}")
    for r in strata:
        if r["metric"] == "PDR":
            print(f"PDR N={r['N']} {r['layout']} d={r['depth']} {r['estimator']}: bias rms all-complete "
                  f"{r['bias_rms_all_complete']:.3f} (n={r['n_all_complete']}), partial {r['bias_rms_partial']:.3f} "
                  f"(n={r['n_partial']})")


if __name__ == "__main__":
    main()
