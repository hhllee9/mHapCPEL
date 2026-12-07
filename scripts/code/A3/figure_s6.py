"""Supplementary Figures S6.1 and S6.2 (analysis A3) from summary_long.csv.

S6.1: mean estimate of PDR, CHALM and MCR against the region-level value, one point per
      CPEL parameter vector (alpha, beta), for each read layout (N CpG sites, depth d).
S6.2: RMSE of PDR and CHALM against depth for each layout and window size, pooled over
      the parameter grid as the root mean squared error over all its replicates.

Usage (from scripts/, env cpel):
  python code/A3/figure_s6.py results/A3_readplacement/tables/summary_long.csv \
      results/A3_readplacement/figures --N 10 --depth 20
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

LAYOUTS = [("wgbs_se100", "WGBS-like, 100 bp reads"), ("wgbs_se150", "WGBS-like, 150 bp reads"),
           ("wgbs_pe150", "WGBS-like, 2 × 150 bp pairs"), ("rrbs_se100", "RRBS-like, 100 bp reads")]
# categorical slots 1-3 of the reference palette (validated all-pairs), plus marker shape
EST = [("cpel", "CPEL (marginal likelihood)", "#257de0", "o"),
       ("empirical", "Empirical, all reads", "#f47230", "^"),
       ("empirical_k4", "Empirical, reads with ≥ 4 CpG sites", "#00b894", "s")]
INK, INK2, GRID = "#191919", "#666666", "#d9d9d9"


def load(path):
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh):
            for k in ("N", "depth", "n_defined", "reps"):
                r[k] = int(r[k])
            for k in ("alpha", "beta", "truth", "mean", "bias", "rmse", "sd"):
                r[k] = float(r[k]) if r[k] not in ("", "nan") else np.nan
            rows.append(r)
    return rows


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
        ax.spines[s].set_linewidth(0.6)
    ax.tick_params(colors=INK2, labelcolor=INK, labelsize=6, width=0.6, length=2.5)
    ax.grid(color=GRID, linewidth=0.4)
    ax.set_axisbelow(True)


def fig_scatter(rows, N, depth, out):
    metrics = ["PDR", "CHALM", "MCR"]
    fig, axes = plt.subplots(len(metrics), 4, figsize=(7.2, 5.75), constrained_layout=True)
    for i, metric in enumerate(metrics):
        for j, (lay, title) in enumerate(LAYOUTS):
            ax = axes[i, j]
            style(ax)
            ax.plot([0, 1], [0, 1], color=INK2, linewidth=0.6, linestyle=(0, (3, 2)), zorder=1)
            for e, lab, col, mk in EST:
                sel = [r for r in rows if r["N"] == N and r["depth"] == depth and r["layout"] == lay
                       and r["metric"] == metric and r["estimator"] == e]
                if not sel:
                    continue
                ax.scatter([r["truth"] for r in sel], [r["mean"] for r in sel], s=14, marker=mk,
                           facecolor=col, edgecolor="white", linewidth=0.5, zorder=3, label=lab)
            ax.set_xlim(-0.03, 1.03)
            ax.set_ylim(-0.03, 1.03)
            ax.set_xticks([0, 0.5, 1])
            ax.set_yticks([0, 0.5, 1])
            ax.set_aspect("equal")
            if i == 0:
                ax.set_title(title, fontsize=6.5, color=INK, pad=3)
            ax.set_xlabel(f"Region-level {metric}", fontsize=6.5, color=INK)
            if j == 0:
                ax.set_ylabel(f"Mean estimate of {metric}", fontsize=6.5, color=INK)
    h, lab = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=6.5,
               handletextpad=0.3, columnspacing=1.5)
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def pooled_rmse(rows, N, lay, metric, e):
    """Root mean squared error over all replicates of the parameter grid, per depth."""
    acc = defaultdict(list)
    for r in rows:
        if r["N"] == N and r["layout"] == lay and r["metric"] == metric and r["estimator"] == e \
                and np.isfinite(r["rmse"]):
            acc[r["depth"]].append(r["rmse"] ** 2)
    d = sorted(acc)
    return np.array(d), np.array([np.sqrt(np.mean(acc[k])) for k in d])


def fig_rmse(rows, out):
    Ns = sorted({r["N"] for r in rows})
    fig, axes = plt.subplots(2 * len(Ns), 4, figsize=(7.2, 1.75 * 2 * len(Ns) + 0.4),
                             constrained_layout=True, sharex=True)
    ymax = {}
    for metric in ("PDR", "CHALM"):
        ymax[metric] = max(np.nanmax(pooled_rmse(rows, N, lay, metric, e)[1])
                           for N in Ns for lay, _ in LAYOUTS for e, *_ in EST
                           if pooled_rmse(rows, N, lay, metric, e)[0].size)
    for a, metric in enumerate(["PDR", "CHALM"]):
        for b, N in enumerate(Ns):
            i = a * len(Ns) + b
            for j, (lay, title) in enumerate(LAYOUTS):
                ax = axes[i, j]
                style(ax)
                for e, lab, col, mk in EST:
                    d, y = pooled_rmse(rows, N, lay, metric, e)
                    if d.size:
                        ax.plot(d, y, color=col, linewidth=1.2, marker=mk, markersize=3.5,
                                markeredgecolor="white", markeredgewidth=0.5, label=lab)
                ax.set_xscale("log", base=2)
                ax.set_xticks([5, 10, 20, 40])
                ax.set_xticklabels(["5", "10", "20", "40"])
                ax.minorticks_off()
                ax.set_ylim(0, ymax[metric] * 1.08)
                if i == 0:
                    ax.set_title(title, fontsize=6.5, color=INK, pad=3)
                if j == 0:
                    ax.set_ylabel(f"RMSE of {metric}\n(N = {N} CpG sites)", fontsize=6.5, color=INK)
                if i == 2 * len(Ns) - 1:
                    ax.set_xlabel("Reads per CpG site", fontsize=6.5, color=INK)
    h, lab = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=6.5,
               handletextpad=0.3, columnspacing=1.5)
    fig.savefig(f"{out}.pdf", bbox_inches="tight")
    fig.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("summary")
    ap.add_argument("outdir")
    ap.add_argument("--N", type=int, default=10)
    ap.add_argument("--depth", type=int, default=20)
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    rows = load(a.summary)
    fig_scatter(rows, a.N, a.depth, out / "FigureS6.1_A3")
    fig_rmse(rows, out / "FigureS6.2_A3")
    print(f"figures written to {out}")


if __name__ == "__main__":
    main()
