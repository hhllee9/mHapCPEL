"""A4: Supplementary Figure S3.2, median Spearman correlations among the empirical metrics across
the promoters of the WGBS atlas (82 cell-type groups), from atlas_corr_summary.py.

A  all promoters with at least 10 reads (10 metrics)
B  promoters with intermediate methylation, 0.2 <= MML <= 0.8
C  4-CpG windows covered completely by at least 10 reads (11 metrics, NME included)

Usage (from scripts/, env cpel): python code/A4/figure_S3_2.py <summary_dir> <out.pdf>
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ORDER = ["MML", "CHALM", "MCR", "PDR", "NME", "FDRP", "qFDRP", "RC", "CC", "NRC", "NCC"]
TITLES = {"all": "All promoters", "intermediate": "Promoters with 0.2 ≤ MML ≤ 0.8",
          "window": "4-CpG windows, complete reads"}


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    med = pd.read_csv(src / "atlas_spearman_median.csv")
    groups = pd.read_csv(src / "atlas_groups.csv")
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "div", ["#0e3d7e", "#338ced", "#cce3fd", "#f5f5f5", "#fcd9c4", "#f47230", "#a33a0b"])
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.9))
    for ax, (name, letter) in zip(axes, (("all", "A"), ("intermediate", "B"), ("window", "C"))):
        m = med[med.set == name].pivot(index="row", columns="col", values="rho")
        cols = [k for k in ORDER if k in m.index]
        M = m.loc[cols, cols].to_numpy()
        ax.pcolormesh(np.arange(len(cols) + 1) - 0.5, np.arange(len(cols) + 1) - 0.5, M, cmap=cmap,
                      vmin=-1, vmax=1, edgecolors="white", linewidth=0.5)
        for (i, j), v in np.ndenumerate(M):
            if i != j:
                txt = ("1" if v > 0 else "−1") if abs(v) >= 0.995 else f"{v:.2f}".replace("0.", ".").replace("-.", "−.")
                ax.text(j, i, txt, ha="center", va="center",
                        fontsize=3.9, color="white" if abs(v) > 0.65 else "#191919")
        ax.set_xlim(-0.5, len(cols) - 0.5)
        ax.set_ylim(len(cols) - 0.5, -0.5)
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels(cols, rotation=90, fontsize=5.5)
        ax.set_yticks(range(len(cols)))
        ax.set_yticklabels(cols, fontsize=5.5)
        ax.tick_params(length=0)
        ax.set_aspect("equal")
        for sp in ax.spines.values():
            sp.set_visible(False)
        n = {"all": groups.promoters, "intermediate": groups.intermediate, "window": groups.windows}[name]
        ax.set_title(f"{TITLES[name]}\n(median {int(np.median(n)):,} per group)", fontsize=6.3, pad=4)
        ax.text(-0.2, 1.13, letter, transform=ax.transAxes, fontsize=10, fontweight="bold")
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-1, 1))
    cb = fig.colorbar(sm, ax=axes, fraction=0.015, pad=0.015)
    cb.set_label("Median Spearman correlation", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    fig.savefig(out, bbox_inches="tight")
    fig.savefig(str(out)[:-4] + ".png", dpi=300, bbox_inches="tight")
    print(f"{len(groups)} groups -> {out}")


if __name__ == "__main__":
    main()
