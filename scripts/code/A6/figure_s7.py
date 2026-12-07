"""Supplementary Figure S7.1 (analysis A6): power to detect a promoter methylation and expression
association at 5% FDR, by test, expression model (rows) and variation scenario (columns), against the
number of cell lines, at one R^2.

Usage (from ~/CPEL, env cpel):
  python code/A6/figure_s7.py results/A6_expression/tables/A6_power.csv results/A6_expression/figures --R2 0.1
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
# fixed categorical order (reference palette slots 1-5); marker shapes carry identity too
TESTS = [("MML", "MML", "#257de0", "o"),
         ("MCR", "MCR", "#f47230", "^"),
         ("S", "MML + MCR", "#00b894", "s"),
         ("CHALM", "CHALM (reads with ≥ 4 CpG sites)", "#f2a600", "D"),
         ("MML+MCR", "MML and MCR jointly (F test)", "#ee7fac", "v")]
ORACLE = ("oracle", "True driver (oracle)", "#9c9c9c")
ROWS = [("M1", "Expression driven by MML"), ("M2", "Expression driven by CHALM"), ("M3", "Expression driven by MCR")]
COLS = [("both", "α and β as fitted"), ("alpha", "α varies, β fixed"), ("beta", "β varies, α fixed")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("power")
    ap.add_argument("outdir")
    ap.add_argument("--R2", type=float, default=0.1)
    args = ap.parse_args()
    d = pd.read_csv(args.power)
    d = d[d["R2"] == args.R2]
    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.edgecolor": INK2, "axes.linewidth": 0.6,
                         "xtick.color": INK2, "ytick.color": INK2, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
                         "pdf.fonttype": 42})
    fig, axes = plt.subplots(3, 3, figsize=(7.0, 6.6), sharex=True, sharey=True)
    for i, (model, rlab) in enumerate(ROWS):
        for j, (var, clab) in enumerate(COLS):
            ax = axes[i, j]
            sub = d[(d["model"] == model) & (d["variation"] == var)]
            ax.grid(color=GRID, linewidth=0.5)
            ax.set_axisbelow(True)
            o = sub[sub["test"] == ORACLE[0]].sort_values("lines")
            ax.plot(o["lines"], o["power"], color=ORACLE[2], linewidth=1.0, linestyle=(0, (3, 2)), zorder=2)
            for key, _, col, mk in TESTS:
                t = sub[sub["test"] == key].sort_values("lines")
                ax.plot(t["lines"], t["power"], color=col, linewidth=1.0, marker=mk, markersize=3.6,
                        markeredgecolor="white", markeredgewidth=0.5, zorder=3)
            ax.set_ylim(-0.02, 1.02)
            ax.set_xticks([50, 100, 171])
            ax.text(0.03, 0.97, "ABCDEFGHI"[3 * i + j], transform=ax.transAxes, fontweight="bold", va="top",
                    fontsize=8, color=INK)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            if i == 0:
                ax.set_title(clab, fontsize=7.5, color=INK, pad=4)
            if j == 0:
                ax.set_ylabel(f"{rlab}\n\nPower at 5% FDR", color=INK)
            if i == 2:
                ax.set_xlabel("Number of cell lines", color=INK)
    handles = [plt.Line2D([], [], color=c, marker=m, linewidth=1.0, markersize=3.6, markeredgecolor="white",
                          markeredgewidth=0.5, label=lab) for _, lab, c, m in TESTS]
    handles.append(plt.Line2D([], [], color=ORACLE[2], linewidth=1.0, linestyle=(0, (3, 2)), label=ORACLE[1]))
    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=7, bbox_to_anchor=(0.5, 1.0),
               labelcolor=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    tag = str(args.R2).replace(".", "")
    for ext in ("pdf", "png"):
        fig.savefig(out / f"FigureS7.1_R2_{tag}.{ext}", dpi=300)
    print(f"-> {out}/FigureS7.1_R2_{tag}.pdf")


if __name__ == "__main__":
    main()
