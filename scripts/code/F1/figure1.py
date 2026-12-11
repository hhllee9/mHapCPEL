"""Figure 1 redrawn from exact values (N = 4 CpG sites).

A to E: MML, PDR, CHALM, NME and MCR over alpha, beta in [-8, 8] (exact_grid.npz of landscape.py),
all on one colour scale from 0 to 1, so that the colour bars are correct for every panel (MCR reaches
at most 0.75 with four CpG sites). F: the 16 reads of the published panel at each of the five points,
and the table of observed (from those reads) and theoretical (exact) values, rounded as in the published
table (two decimals, half up after rounding to four).

Inputs: <res>/exact_grid.npz, <code>/panelF_reads_published.json
Usage (from scripts/, env cpel): python code/F1/figure1.py results/F1_landscape <out_prefix>
"""
import json
import os
import sys
from decimal import ROUND_HALF_UP, Decimal

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import f1lib  # noqa: E402

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "pdf.fonttype": 42})
INK = "#222222"
POINTS = [(5.0, 5.0), (-5.0, 5.0), (0.0, 0.0), (5.0, -5.0), (-5.0, -5.0)]
ORDER_TABLE = ["MML", "PDR", "CHALM", "MCR", "NME"]


def r2(x):
    """Two decimals, half up after rounding to four (0.37499998 -> 0.38, as in the published table)."""
    x = round(float(x), 4) + 0.0
    return str(Decimal(repr(x)).quantize(Decimal("0.01"), rounding=ROUND_HALF_UP))


def heat(fig, ss, Z, title, tag):
    ax = fig.add_subplot(ss)
    im = ax.imshow(Z, origin="lower", extent=(-8, 8, -8, 8), cmap="viridis", vmin=0, vmax=1,
                   interpolation="nearest", aspect="equal", rasterized=True)
    ax.set_title(title, fontsize=8, color=INK, pad=3)
    ax.set_xticks(range(-8, 9, 4))
    ax.set_yticks(range(-8, 9, 4))
    ax.set_xlabel(r"$\alpha$", labelpad=1)
    ax.set_ylabel(r"$\beta$", labelpad=1)
    ax.tick_params(length=2, pad=1.5)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, ticks=np.linspace(0, 1, 6))
    cb.ax.tick_params(length=2, pad=1.5, labelsize=6)
    cb.outline.set_linewidth(0.5)
    ax.text(-0.32, 1.1, tag, transform=ax.transAxes, fontsize=10, fontweight="bold", color=INK, va="top")
    return ax


def reads_panel(ax, reads):
    ax.set_xlim(-0.5, 5 * 5.2 - 1)
    ax.set_ylim(-1.2, 16.6)
    ax.axis("off")
    for c, (pt, rs) in enumerate(zip(POINTS, reads)):
        x0 = c * 5.2
        ax.text(x0 + 1.5, 16.5, f"({pt[0]:.1f}, {pt[1]:.1f})", ha="center", va="bottom", fontsize=6.5, color=INK)
        for r, read in enumerate(rs):
            y = 15.5 - r
            ax.plot([x0, x0 + 3], [y, y], color=INK, lw=0.6, zorder=1)
            for k, ch in enumerate(read):
                ax.scatter(x0 + k, y, s=16, marker="o", linewidths=0.6, edgecolors=INK,
                           facecolors=INK if ch == "1" else "white", zorder=2)


def table_panel(ax, obs, th):
    ax.axis("off")
    cells = [[f"{r2(obs[c][m])}/{r2(th[c][m])}" for c in range(5)] for m in ORDER_TABLE]
    t = ax.table(cellText=cells, rowLabels=ORDER_TABLE,
                 colLabels=[f"({a:.1f}, {b:.1f})" for a, b in POINTS], loc="center", cellLoc="center")
    t.auto_set_font_size(False)
    t.set_fontsize(6.5)
    t.scale(1, 1.35)
    for (i, j), cell in t.get_celld().items():
        cell.set_linewidth(0.4)
        if i == 0 or j == -1:
            cell.set_text_props(fontweight="bold")
            cell.set_facecolor("#e8ecf4")


def main(res, prefix):
    here = os.path.dirname(os.path.abspath(__file__))
    d = np.load(os.path.join(res, "exact_grid.npz"))
    reads_pub = json.load(open(os.path.join(here, "panelF_reads_published.json")))
    reads = [reads_pub[f"({a}, {b})"] for a, b in POINTS]
    obs = [f1lib.empirical_metrics(rs) for rs in reads]
    th = [{k: float(v) for k, v in f1lib.exact_metrics(a, b).items()} for a, b in POINTS]

    fig = plt.figure(figsize=(7.0, 6.3))
    gs = GridSpec(3, 3, figure=fig, left=0.07, right=0.97, top=0.955, bottom=0.06, wspace=0.55, hspace=0.42)
    heat(fig, gs[0, 0], d["MML"], "MML", "A")
    heat(fig, gs[0, 1], d["PDR"], "PDR", "B")
    heat(fig, gs[0, 2], d["CHALM"], "CHALM", "C")
    heat(fig, gs[1, 0], d["NME"], "NME", "D")
    heat(fig, gs[2, 0], d["MCR"], "MCR", "E")
    axr = fig.add_subplot(gs[1, 1:])
    reads_panel(axr, reads)
    axr.text(-0.08, 1.02, "F", transform=axr.transAxes, fontsize=10, fontweight="bold", color=INK, va="top")
    axt = fig.add_subplot(gs[2, 1:])
    table_panel(axt, obs, th)
    fig.savefig(f"{prefix}.pdf", dpi=300)
    fig.savefig(f"{prefix}.png", dpi=300)
    print("observed/theoretical:")
    for m in ORDER_TABLE:
        print(f"  {m:5s}", "  ".join(f"{r2(o[m])}/{r2(t[m])}" for o, t in zip(obs, th)))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
