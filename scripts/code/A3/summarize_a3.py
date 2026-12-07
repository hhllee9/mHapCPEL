"""Summaries of the A3 read placement runs: bias and RMSE against the region-level truth.

Writes, to <outdir>:
  summary_long.csv   one row per N, layout, (alpha, beta), depth, metric and estimator
                     (empirical, empirical_k4 for PDR and CHALM, cpel): mean estimate, truth,
                     bias, RMSE, replicates with a defined value; read statistics.
  identity.csv       mean of CHALM - (MML + MCR) per setting, empirical and CPEL.
  headline.txt       pooled numbers quoted in the text.

Usage (from scripts/, env cpel):
  python code/A3/summarize_a3.py results/A3_readplacement/runs results/A3_readplacement/tables
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

METRICS = ["MML", "NME", "PDR", "CHALM", "MCR"]
EST = ["empirical", "empirical_k4", "cpel"]


def load_runs(rundir):
    runs = []
    for d in sorted(Path(rundir).iterdir()):
        if not (d / "results.npz").exists():
            continue
        meta = json.loads((d / "metadata.json").read_text())
        res = dict(np.load(d / "results.npz"))
        runs.append((meta, res))
    return runs


def estimates(res, metric, est):
    """Array (T, D, R) of one estimator, NaN where undefined."""
    j = METRICS.index(metric)
    if est == "empirical":
        return res["emp"][..., j]
    if est == "cpel":
        return res["cpel"][..., j]
    if metric in ("PDR", "CHALM"):
        return res["emp4"][..., ["PDR", "CHALM"].index(metric)]
    return None


def main():
    rundir, outdir = Path(sys.argv[1]), Path(sys.argv[2])
    outdir.mkdir(parents=True, exist_ok=True)
    runs = load_runs(rundir)
    rows, ident = [], []
    for meta, res in runs:
        T, D, R = res["n_reads"].shape
        for ti, (al, be) in enumerate(meta["thetas"]):
            for di, dep in enumerate(meta["depths"]):
                base = dict(N=meta["N"], layout=meta["layout"], alpha=al, beta=be, depth=dep,
                            reads=float(res["n_reads"][ti, di].mean()),
                            reads_k4=float(res["n_reads4"][ti, di].mean()),
                            complete_reads=float(res["n_complete"][ti, di].mean()),
                            cpg_per_read=float(np.nanmean(res["mean_cpg_per_read"][ti, di])),
                            coverage=float(np.nanmean(res["coverage_mean"][ti, di])),
                            fit_seconds=float(np.nanmean(res["fit_seconds"][ti, di])))
                for m in METRICS:
                    truth = float(res["truth"][ti, METRICS.index(m)])
                    for e in EST:
                        x = estimates(res, m, e)
                        if x is None:
                            continue
                        v = x[ti, di]
                        ok = np.isfinite(v)
                        k = int(ok.sum())
                        rows.append(dict(base, metric=m, estimator=e, truth=truth, n_defined=k, reps=R,
                                         mean=float(v[ok].mean()) if k else np.nan,
                                         bias=float(v[ok].mean() - truth) if k else np.nan,
                                         sd=float(v[ok].std(ddof=1)) if k > 1 else np.nan,
                                         rmse=float(np.sqrt(np.mean((v[ok] - truth) ** 2))) if k else np.nan))
                for e, key in (("empirical", "emp"), ("cpel", "cpel")):
                    a = res[key][ti, di]
                    dev = a[:, 3] - (a[:, 0] + a[:, 4])
                    ok = np.isfinite(dev)
                    ident.append(dict(N=meta["N"], layout=meta["layout"], alpha=al, beta=be, depth=dep,
                                      estimator=e, mean_dev=float(dev[ok].mean()) if ok.any() else np.nan,
                                      max_abs_dev=float(np.abs(dev[ok]).max()) if ok.any() else np.nan,
                                      n_defined=int(ok.sum())))
    for name, tab in (("summary_long.csv", rows), ("identity.csv", ident)):
        with open(outdir / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(tab[0].keys()))
            w.writeheader()
            w.writerows(tab)

    # headline numbers: pooled over (alpha, beta) by root mean square of bias and RMSE
    lines = []
    for N in sorted({r["N"] for r in rows}):
        for lay in ["wgbs_se100", "wgbs_se150", "wgbs_pe150", "rrbs_se100"]:
            for m in ["MML", "PDR", "CHALM", "MCR", "NME"]:
                for dep in sorted({r["depth"] for r in rows}):
                    sel = {e: [r for r in rows if r["N"] == N and r["layout"] == lay and r["metric"] == m
                               and r["depth"] == dep and r["estimator"] == e] for e in EST}
                    parts = []
                    for e in EST:
                        if not sel[e]:
                            continue
                        b = np.array([r["bias"] for r in sel[e]])
                        s = np.array([r["rmse"] for r in sel[e]])
                        mx = b[np.nanargmax(np.abs(b))] if np.isfinite(b).any() else np.nan
                        parts.append(f"{e}: |bias| rms {np.sqrt(np.nanmean(b ** 2)):.3f} (extreme {mx:+.3f}), "
                                     f"RMSE rms {np.sqrt(np.nanmean(s ** 2)):.3f}")
                    if parts:
                        lines.append(f"N={N} {lay} {m} depth {dep}: " + "; ".join(parts))
    for N in sorted({r["N"] for r in ident}):
        for lay in ["wgbs_se100", "wgbs_se150", "wgbs_pe150", "rrbs_se100"]:
            for e in ("empirical", "cpel"):
                sel = [r for r in ident if r["N"] == N and r["layout"] == lay and r["estimator"] == e]
                if sel:
                    md = np.array([r["mean_dev"] for r in sel])
                    mx = np.nanmax([r["max_abs_dev"] for r in sel])
                    lines.append(f"identity N={N} {lay} {e}: mean CHALM-(MML+MCR) from {np.nanmin(md):+.4f} "
                                 f"to {np.nanmax(md):+.4f}; largest |dev| in one replicate {mx:.2e}")
    (outdir / "headline.txt").write_text("\n".join(lines) + "\n")
    print(f"{len(runs)} runs; {len(rows)} summary rows -> {outdir}")


if __name__ == "__main__":
    main()
