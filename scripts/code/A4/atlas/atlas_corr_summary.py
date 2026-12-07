"""A4: correlations among the empirical metrics across the WGBS promoters of Figure 3.

Reads <metrics_dir>/<group>.tsv.gz (atlas_metric_table.py) for every merged atlas group and, per
group, computes Spearman correlations among the metrics over
  all           promoters with at least 10 reads (10 metrics; NME needs complete reads)
  intermediate  the same promoters with 0.2 <= MML <= 0.8, where the methylation level varies less
  window        4-CpG windows covered completely by at least 10 reads (all 11 metrics)
and summarizes them by the median over groups. Also reports, per group, how closely qFDRP
follows quantities that depend only on the per-CpG methylation levels (1 - RC, computed from
per-CpG counts, and 2 MML (1 - MML)).

Usage: python atlas_corr_summary.py <metrics_dir> <out_dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROM = ["MML", "PDR", "CHALM", "MCR", "FDRP", "qFDRP", "RC", "CC", "NRC", "NCC"]
WIN = ["MML", "NME", "PDR", "CHALM", "MCR", "FDRP", "qFDRP", "RC", "CC", "NRC", "NCC"]


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=True)
    long, per_group = [], []
    files = sorted(f for f in src.glob("*.tsv.gz") if ".tmp." not in f.name)
    for f in files:
        g = f.name[:-7]
        d = pd.read_csv(f, sep="\t", na_values="NA")
        a = d[d.nReads >= 10]
        sets = {"all": a[PROM], "intermediate": a[(a.MML >= 0.2) & (a.MML <= 0.8)][PROM],
                "window": d[d.W_nReads >= 10][["W_" + k for k in WIN]].rename(columns=lambda c: c[2:])}
        for name, x in sets.items():
            c = x.corr(method="spearman")
            for i in c.index:
                for j in c.columns:
                    long.append(dict(group=g, set=name, n=len(x), row=i, col=j, rho=c.loc[i, j]))
        het = 2 * a.MML * (1 - a.MML)
        per_group.append(dict(group=g, promoters=len(a), median_reads=float(a.nReads.median()),
                              intermediate=int(((a.MML >= 0.2) & (a.MML <= 0.8)).sum()),
                              windows=int((d.W_nReads >= 10).sum()),
                              rho_qFDRP_1mRC=a.qFDRP.corr(1 - a.RC, method="spearman"),
                              r_qFDRP_1mRC=a.qFDRP.corr(1 - a.RC),
                              mean_abs_qFDRP_1mRC=float(np.mean(np.abs(a.qFDRP - (1 - a.RC)))),
                              rho_qFDRP_het=a.qFDRP.corr(het, method="spearman"),
                              rho_qFDRP_MML=a.qFDRP.corr(a.MML, method="spearman")))
    L = pd.DataFrame(long)
    L.to_csv(out / "atlas_spearman_long.csv", index=False)
    med = L.groupby(["set", "row", "col"]).rho.median().reset_index()
    med.to_csv(out / "atlas_spearman_median.csv", index=False)
    pg = pd.DataFrame(per_group)
    pg.to_csv(out / "atlas_groups.csv", index=False)
    print(f"{len(files)} groups")
    print(pg.describe().round(3).to_string())
    for name, cols in (("all", PROM), ("intermediate", PROM), ("window", WIN)):
        m = med[med.set == name].pivot(index="row", columns="col", values="rho").loc[cols, cols]
        print(f"\nmedian Spearman, {name}"); print(m.round(2).to_string())


if __name__ == "__main__":
    main()
