"""Supplementary Figure S4.1 (A5, item 4): per-gene correlation between promoter methylation and expression
across the 171 CCLE lung cancer lines.

A: distribution of the per-gene Pearson correlation (PCC) of MML + MCR with expression (bars) and its mean
   distribution under 200 permutations of the lines (line).
B: per-gene PCC of MML + MCR by the standard deviation of MML + MCR across lines; boxes show quartiles,
   whiskers the 5th and 95th percentiles; above each box the share of genes with a significant negative
   (BH < 0.05) correlation.
C: median per-gene PCC of each metric in the same bins.

Inputs: results/A5_ccle/per_gene_cor/{per_gene_cor,null_hist,summary}.tsv (per_gene_expression_cor.R)
Usage (from scripts/): python code/A5/figure_s4_1.py <per_gene_cor_dir> <out_prefix>
"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "pdf.fonttype": 42})
INK, INK2, GRID, BAR = "#191919", "#666666", "#e6e6e6", "#b3b3b3"
C_MML, C_MCR = "#257de0", "#f47230"          # Figure 4
METRICS = [("MML_MCR", "MML + MCR", INK, "o"), ("CHALM", "CHALM", "#8c8c8c", "D"),
           ("MCR", "MCR", C_MCR, "^"), ("MML", "MML", C_MML, "s")]
BINS = [0, 0.02, 0.05, 0.1, 0.2, np.inf]
BIN_LAB = ["<0.02", "0.02–0.05", "0.05–0.1", "0.1–0.2", "≥0.2"]
TICK_LAB = ["< 0.02", "0.02–\n0.05", "0.05–\n0.1", "0.1–\n0.2", "≥ 0.2"]


def style(ax, grid_axis="y"):
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=INK2, labelcolor=INK, length=2)


def main(d, prefix):
    g = pd.read_csv(f"{d}/per_gene_cor.tsv", sep="\t")
    g = g[g["analysed"]].copy()
    nh = pd.read_csv(f"{d}/null_hist.tsv", sep="\t")
    sm = pd.read_csv(f"{d}/summary.tsv", sep="\t")
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.8), gridspec_kw=dict(width_ratios=[1.1, 1.0, 1.0], wspace=0.38))
    fig.subplots_adjust(left=0.07, right=0.985, top=0.87, bottom=0.21)
    # A
    ax = axs[0]
    h = nh[nh["metric"] == "MML_MCR"]
    ax.bar(h["lo"], h["observed"], width=0.05, align="edge", color=BAR, edgecolor="white", linewidth=0.4,
           label="observed")
    ax.step(np.r_[h["lo"], h["hi"].iloc[-1]], np.r_[h["null_mean"], h["null_mean"].iloc[-1]], where="post",
            color=INK, lw=0.9, label="lines permuted")
    ax.axvline(0, color=INK2, lw=0.5)
    ax.set_xlim(-1, 1)
    ax.set_xlabel("Per-gene PCC with expression across lines")
    ax.set_ylabel("Genes")
    o = sm[(sm["metric"] == "MML_MCR") & (sm["set"] == "observed")].iloc[0]
    p = sm[(sm["metric"] == "MML_MCR") & (sm["set"] == "permutation mean")].iloc[0]
    ax.text(0.66, 0.62, f"{int(o.n):,} genes\nPCC < 0: {o.frac_neg:.0%}\nBH < 0.05:\n"
            f"  {int(o.n_sig_neg):,} negative\n  {int(o.n_sig_pos):,} positive\n"
            f"permuted lines:\n  {p.n_sig_neg + p.n_sig_pos:.1f} in all",
            transform=ax.transAxes, ha="left", va="top", fontsize=6, color=INK, linespacing=1.3)
    ax.legend(loc="upper left", frameon=False, fontsize=6, handlelength=1.2)
    style(ax)
    # B
    ax = axs[1]
    g["bin"] = pd.cut(g["sd_MML_MCR"], BINS, right=False, labels=BIN_LAB)
    for i, lab in enumerate(BIN_LAB):
        x = g.loc[g["bin"] == lab, "r_MML_MCR"].to_numpy()
        q5, q25, q50, q75, q95 = np.quantile(x, [0.05, 0.25, 0.5, 0.75, 0.95])
        ax.plot([i, i], [q5, q25], color=INK2, lw=0.6)
        ax.plot([i, i], [q75, q95], color=INK2, lw=0.6)
        ax.add_patch(plt.Rectangle((i - 0.3, q25), 0.6, q75 - q25, facecolor="white", edgecolor=INK, lw=0.6))
        ax.plot([i - 0.3, i + 0.3], [q50, q50], color=INK, lw=1)
        sel = g["bin"] == lab
        fs = np.mean((g.loc[sel, "padj_MML_MCR"] < 0.05) & (g.loc[sel, "r_MML_MCR"] < 0))
        ax.text(i, 0.42, f"{fs:.0%}", ha="center", va="top", fontsize=6, color=INK)
        ax.text(i, -0.88, f"{sel.sum():,}", ha="center", va="bottom", fontsize=5.5, color=INK2)
    ax.axhline(0, color=INK2, lw=0.5)
    ax.set_xticks(range(len(BIN_LAB)), TICK_LAB)
    ax.set_ylim(-0.9, 0.45)
    ax.set_xlabel("SD of MML + MCR across lines")
    ax.set_ylabel("Per-gene PCC (MML + MCR)")
    ax.set_title("Share with PCC < 0 at BH < 0.05 above each box;\nnumber of genes below", fontsize=6, color=INK2)
    style(ax)
    # C
    ax = axs[2]
    for k, lab, col, mk in METRICS:
        med = [g.loc[g["bin"] == b, f"r_{k}"].median() for b in BIN_LAB]
        ax.plot(range(len(BIN_LAB)), med, color=col, lw=0.9, marker=mk, ms=3.5, label=lab,
                mfc=col if k != "MML" else "white")
    ax.axhline(0, color=INK2, lw=0.5)
    ax.set_xticks(range(len(BIN_LAB)), TICK_LAB)
    ax.set_xlabel("SD of MML + MCR across lines")
    ax.set_ylabel("Median per-gene PCC")
    ax.legend(loc="lower left", frameon=False, fontsize=6, handlelength=1.5)
    style(ax)
    for ax, tag in zip(axs, "ABC"):
        ax.text(-0.2, 1.12, tag, transform=ax.transAxes, fontsize=9, fontweight="bold", color=INK, va="top")
    fig.savefig(f"{prefix}.pdf")
    fig.savefig(f"{prefix}.png", dpi=300)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
