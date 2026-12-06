"""Main-text Figure 2 from the seeded A1 runs (unpaired 5 vs 5, 4 CpG sites, scenarios A to D).

Layout of the submitted figure: columns are scenarios A to D, rows the five test statistics,
single-column width (3.3 in). Writes figures/Figure2_A1.pdf and a 600-dpi PNG.

Usage (from scripts/):  python code/sim/figure2_A1.py [runs_dir] [out_dir]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import summarize_A1 as S  # noqa: E402

FIVE = S.FIVE
SCEN = ["A", "B", "C", "D"]
GROUPS = {"A": ("G1: $\\alpha$ = 0.5, $\\beta$ = 0.5", "G2: $\\alpha$ = 0.5, $\\beta$ = 0.5"),
          "B": ("G1: $\\alpha$ = 0.5, $\\beta$ = 0.5", "G2: $\\alpha$ = −0.5, $\\beta$ = 0.5"),
          "C": ("G1: $\\alpha$ = 0, $\\beta$ = 0.5", "G2: $\\alpha$ = 0, $\\beta$ = 0"),
          "D": ("G1: $\\alpha$ = −1, $\\beta$ = 1", "G2: $\\alpha$ = 0, $\\beta$ = −1")}


def main():
    root = S.ROOT
    runs_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "results" / "A1_simulations" / "runs"
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "results" / "A1_simulations" / "figures"
    runs = S.load_runs(runs_dir, S.load_settings(root / "code" / "sim" / "settings_A1.tsv"))
    by = {}
    for r in runs:
        if r["block"] == "S1" and r["mode"] == "unmat" and r["m"] == 5 and r["n"] == [4]:
            by[r["scenario"]] = r
    assert sorted(by) == SCEN, sorted(by)

    plt.rcParams.update({"font.size": 5.5, "axes.linewidth": 0.5})
    fig, axes = plt.subplots(5, 4, figsize=(3.3, 3.75), sharex=True, sharey=True)
    for j, sc in enumerate(SCEN):
        r = by[sc]
        for i, name in enumerate(FIVE):
            ax = axes[i, j]
            ax.grid(color="#e6e6e6", linewidth=0.4)
            ax.plot([0, 1], [0, 1], color="#9c9c9c", linewidth=0.45, linestyle=(0, (3, 2)))
            p = r["model_p"][:, 0, r["model_names"].index(name)]
            p = np.sort(p[np.isfinite(p)])
            ax.step(np.r_[0, p, 1], np.r_[0, np.arange(1, len(p) + 1) / len(p), 1], where="post",
                    color=S.BLUE, linewidth=0.9)
            pw = float(np.mean(p <= 0.05))
            # rejection rate at the 0.05 level; the legend explains the number
            ax.text(0.95, 0.06, f"{pw:.3f}", ha="right", va="bottom", fontsize=5.2, color="#191919")
            if pw >= 0.95:
                ax.plot(0.5, 0.55, marker="*", markersize=5.5, color=S.STAR, markeredgewidth=0)
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1.04)
            ax.set_xticks([0, 0.5, 1])
            ax.set_xticklabels(["0", "0.5", "1"])
            ax.set_yticks([0, 0.5, 1])
            ax.set_yticklabels(["0", "0.5", "1"])
            ax.tick_params(labelsize=4.5, length=1.5, width=0.4, pad=1)
            if i == 0:
                ax.set_title(sc, fontsize=7, fontweight="bold", pad=3)
            if j == 3:
                ax.text(1.06, 0.5, f"$T_{{\\mathrm{{{name}}}}}$", transform=ax.transAxes, fontsize=6,
                        va="center", ha="left")
            if j == 0:
                ax.set_ylabel("Cumulative\nprobability", fontsize=4.8, labelpad=1.5)
            if i == 4:
                ax.set_xlabel("$P$-value", fontsize=5, labelpad=1)
                g1, g2 = GROUPS[sc]
                ax.text(0.5, -0.48, g1 + "\n" + g2, transform=ax.transAxes, ha="center", va="top",
                        fontsize=4.3, linespacing=1.3)
    fig.subplots_adjust(left=0.12, right=0.89, top=0.95, bottom=0.13, wspace=0.16, hspace=0.2)
    fig.savefig(out / "Figure2_A1.pdf")
    fig.savefig(out / "Figure2_A1.png", dpi=600)
    plt.close(fig)
    print("Figure 2 ->", out / "Figure2_A1.pdf")


if __name__ == "__main__":
    main()
