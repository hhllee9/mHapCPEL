"""Supplementary Figure S4.2 (A5, item 5): CpG content and gene sets of the classes of differentially
methylated promoters (Both, MML only, MCR only) between NSCLC and SCLC lines.

A: share of promoters overlapping a CpG island, with 95% binomial intervals; dashed line: promoters
   significant for neither MML nor MCR.
B: median over promoters of the mean MML across the 171 lines.
C, D: odds ratio (two-sided Fisher test, 95% CI) of pre-specified gene sets among the genes of each
   class, against all other genes of the 15,009 tested promoters; hypermethylated (C) and
   hypomethylated (D) in NSCLC. An odds ratio of 0 (no gene of the set in the class) is drawn at the
   left edge as an open marker.

Inputs: results/A5_ccle/mcr_only_enrichment/{cpg_by_class,prespecified_sets}.tsv (mcr_only_enrichment.R)
Usage (from scripts/): python code/A5/figure_s4_2.py <enrichment_dir> <out_prefix>
"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "pdf.fonttype": 42})
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
C_MML, C_MCR = "#257de0", "#f47230"          # Figure 4
CLASSES = [("Both", "o", INK), ("MML only", "s", C_MML), ("MCR only", "^", C_MCR)]
DIRS = [("Hyper", "Hypermethylated in NSCLC"), ("Hypo", "Hypomethylated in NSCLC")]
SETS = [("BENPORATH_PRC2_TARGETS", "PRC2 targets in ES cells"),
        ("HATADA_METHYLATED_IN_LUNG_CANCER_UP", "Methylated in lung cancer"),
        ("DESCARTES_FETAL_LUNG_NEUROENDOCRINE_CELLS", "Fetal lung neuroendocrine cells"),
        ("NOURUZI_NEPC_ASCL1_TARGETS", "ASCL1 targets (NEPC)"),
        ("CHIPATLAS_ASCL1_SCLC_LINES", "ASCL1 bound in SCLC lines"),
        ("CHIPATLAS_NEUROD1_SCLC_LINES", "NEUROD1 bound in SCLC lines"),
        ("DESCARTES_FETAL_LUNG_SQUAMOUS_EPITHELIAL_CELLS", "Fetal lung squamous epithelium"),
        ("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "Epithelial-mesenchymal transition")]
XMIN, XMAX = 1 / 32, 64


def style(ax, grid_axis="x"):
    ax.grid(axis=grid_axis, color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(colors=INK2, labelcolor=INK)


def main(edir, prefix):
    cp = pd.read_csv(f"{edir}/cpg_by_class.tsv", sep="\t").set_index("class")
    ps = pd.read_csv(f"{edir}/prespecified_sets.tsv", sep="\t")
    fig = plt.figure(figsize=(7.2, 5.4))
    L = 0.33                                       # left edge of the plots (labels to the left)
    axA = fig.add_axes([L, 0.63, 0.30, 0.31])
    axB = fig.add_axes([L + 0.34, 0.63, 0.28, 0.31])
    axC = fig.add_axes([L, 0.12, 0.30, 0.37])
    axD = fig.add_axes([L + 0.34, 0.12, 0.30, 0.37])
    # A and B: rows = direction x class
    rows = [(d, c) for d, _ in DIRS for c, _, _ in CLASSES]
    y = np.arange(len(rows))[::-1].astype(float)
    y[:3] += 1.0
    labels = []
    for yi, (d, c) in zip(y, rows):
        r = cp.loc[f"{d}: {c}"]
        mk, col = {cl: (m, k) for cl, m, k in CLASSES}[c]
        axA.plot([r.cgi_lo, r.cgi_hi], [yi, yi], color=col, lw=1)
        axA.plot(r.cgi_share, yi, mk, color=col, ms=4.5, mec=col)
        axB.plot(r.median_base_MML, yi, mk, color=col, ms=4.5, mec=col)
        labels.append(f"{c} ({int(r.n):,})")
    ref = cp.loc["Reference (neither)"]
    for ax, v in ((axA, ref.cgi_share), (axB, ref.median_base_MML)):
        ax.axvline(v, color=INK2, lw=0.6, ls=(0, (3, 2)))
    axA.set_yticks(y, labels)
    for (d, title), yy in zip(DIRS, (y[0], y[3])):
        axA.text(-0.04, yy + 0.85, title, transform=axA.get_yaxis_transform(), ha="right", va="center",
                 fontsize=7, color=INK, fontweight="bold")
    axA.set_xlim(0.6, 1.0)
    axA.set_xticks([0.6, 0.7, 0.8, 0.9, 1.0])
    axA.set_xlabel("Promoters overlapping a CpG island")
    axA.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
    axB.set_yticks(y, [])
    axB.set_xlim(0, 0.45)
    axB.set_xticks([0, 0.1, 0.2, 0.3, 0.4])
    axB.set_xlabel("Median over promoters of the mean MML")
    for ax, v, lab in ((axA, ref.cgi_share, f"neither ({ref.cgi_share:.0%})"), (axB, ref.median_base_MML, "neither")):
        ax.text(v, y.max() + 0.75, lab, ha="center", va="bottom", fontsize=6, color=INK2)
        style(ax)
        ax.set_ylim(-0.6, y.max() + 1.1)
    # C and D: odds ratios
    ys = np.arange(len(SETS))[::-1]
    off = {"Both": 0.22, "MML only": 0.0, "MCR only": -0.22}
    for ax, (d, title) in zip((axC, axD), DIRS):
        for (sid, _), yi in zip(SETS, ys):
            for c, mk, col in CLASSES:
                r = ps[(ps["class"] == f"{d}: {c}") & (ps["set"] == sid)].iloc[0]
                yy = yi + off[c]
                lo, hi = max(r.lo, XMIN), min(r.hi, XMAX)
                ax.plot([lo, hi], [yy, yy], color=col, lw=0.8)
                if r.OR > 0:
                    ax.plot(r.OR, yy, mk, color=col, ms=4, mec=col)
                else:
                    ax.plot(XMIN, yy, mk, color="white", ms=4, mec=col, mew=0.8, clip_on=False)
        ax.axvline(1, color=INK2, lw=0.6)
        ax.set_xscale("log", base=2)
        ax.set_xlim(XMIN, XMAX)
        ax.set_xticks([1 / 16, 1 / 4, 1, 4, 16, 64], ["1/16", "1/4", "1", "4", "16", "64"])
        ax.minorticks_off()
        ax.set_ylim(-0.6, len(SETS) - 0.4)
        ax.set_title(title, fontsize=7, color=INK, pad=4)
        ax.set_xlabel("Odds ratio (95% CI)")
        style(ax)
    axC.set_yticks(ys, [lab for _, lab in SETS])
    axD.set_yticks(ys, [])
    for ax, tag in ((axA, "A"), (axB, "B"), (axC, "C"), (axD, "D")):
        p = ax.get_position()
        x0 = 0.02 if tag in "AC" else p.x0 - 0.02
        fig.text(x0, 0.985 if tag in "AB" else 0.535, tag, fontsize=9, fontweight="bold", color=INK, va="top")
    handles = [plt.Line2D([], [], marker=mk, color=col, lw=0, ms=4.5, label=c) for c, mk, col in CLASSES]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=7,
               bbox_to_anchor=(0.5, 0.0), handletextpad=0.3, columnspacing=1.5)
    fig.savefig(f"{prefix}.pdf")
    fig.savefig(f"{prefix}.png", dpi=300)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
