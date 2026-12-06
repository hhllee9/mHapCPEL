"""Supplementary Figures S1.1, S1.2, S1.3 and S2.1 from the seeded A1 runs.

S1.1  P-value ECDFs, identical group parameters (scenario A), unpaired 5 vs 5, N = 4, 6, [5,5]
S1.2  P-value ECDFs, scenario D (N = 4, 6) and scenario F (N = [5,5]), unpaired 5 vs 5
S1.3  power of the model-based statistics for every complete-read setting (heat map)
S2.1  rejection rate against missingness, 4-CpG regions, scenarios A to D (columns) and designs (rows)

Usage (from scripts/):  python code/sim/supp_figures_A1.py [runs_dir] [out_dir]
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
DESIGNS = S.DESIGNS
BLUE, STAR = S.BLUE, S.STAR
SERIES = S.SERIES
MARKERS = S.MARKERS
LINESTYLES = ["-", (0, (4, 1.5)), (0, (4, 1.5, 1, 1.5)), (0, (1, 1.2)), (0, (6, 1.5, 1, 1.5, 1, 1.5))]


def tex(name):
    return f"$T_{{\\mathrm{{{name}}}}}$"


def ecdf_rows(rows, path):
    """rows: list of (panel letter, run). One row of five ECDFs per run."""
    fig, axes = plt.subplots(len(rows), 5, figsize=(7.2, 1.45 * len(rows) + 0.45),
                             sharex=True, sharey=True, squeeze=False)
    for i, (letter, r) in enumerate(rows):
        for j, name in enumerate(FIVE):
            ax = axes[i, j]
            ax.grid(color="#e6e6e6", linewidth=0.5)
            ax.plot([0, 1], [0, 1], color="#9c9c9c", linewidth=0.6, linestyle=(0, (3, 2)))
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1.05)
            ax.set_xticks([0, 0.5, 1])
            ax.set_yticks([0, 0.5, 1])
            ax.tick_params(labelsize=6.5, length=2)
            ax.text(0.04, 0.96, tex(name), transform=ax.transAxes, ha="left", va="top", fontsize=8.5)
            if j == 0:
                ax.text(-0.38, 1.04, letter, transform=ax.transAxes, fontsize=10, fontweight="bold")
            p = r["model_p"][:, 0, r["model_names"].index(name)]
            p = np.sort(p[np.isfinite(p)])
            ax.step(np.r_[0, p, 1], np.r_[0, np.arange(1, len(p) + 1) / len(p), 1], where="post",
                    color=BLUE, linewidth=1.2)
            pw = float(np.mean(p <= 0.05))
            ax.text(0.97, 0.04, f"Pr[P ≤ 0.05] = {pw:.3f}", ha="right", va="bottom", fontsize=5.8,
                    color="#191919")
            if pw >= 0.95:
                ax.plot(0.5, 0.5, marker="*", markersize=9, color=STAR, markeredgewidth=0)
    fig.supxlabel("$P$-value", fontsize=8)
    fig.supylabel("Cumulative probability", fontsize=8)
    fig.tight_layout(rect=(0.01, 0.0, 1, 1))
    fig.savefig(path)
    fig.savefig(str(path)[:-4] + ".png", dpi=300)
    plt.close(fig)


def heatmap_by_design(lt, path):
    sel = [x for x in lt if x["family"] == "model" and x["block"] == "S1" and x["metric"] in FIVE]
    rows = [("4", "A"), ("4", "B"), ("4", "C"), ("4", "D"),
            ("6", "A"), ("6", "B"), ("6", "C"), ("6", "D"),
            ("5+5", "A"), ("5+5", "E"), ("5+5", "F")]
    designs = [S.design_label(*d) for d in DESIGNS]
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "blue", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#0f4a96", "#0e3d7e"])
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 3.3), sharey=True)
    for k, (ax, des) in enumerate(zip(axes, designs)):
        M = np.full((len(rows), 5), np.nan)
        for x in sel:
            if x["design"] == des:
                M[rows.index((str(x["N"]), x["scenario"])), FIVE.index(x["metric"])] = x["rejection_rate"]
        im = ax.pcolormesh(np.arange(6) - 0.5, np.arange(len(rows) + 1) - 0.5, np.ma.masked_invalid(M),
                           cmap=cmap, vmin=0, vmax=1, edgecolors="white", linewidth=0.8)
        for (i, j), v in np.ndenumerate(M):
            col = "white" if v > 0.6 else "#191919"
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5.6, color=col)
        ax.set_xlim(-0.5, 4.5)
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_xticks(range(5))
        ax.set_xticklabels(FIVE, fontsize=6.3, rotation=90)
        ax.xaxis.tick_top()
        ax.tick_params(length=0)
        ax.set_title(des, fontsize=7.5, pad=30)
        for sp in ax.spines.values():
            sp.set_visible(False)
        for b in (3.5, 7.5):
            ax.axhline(b, color="#191919", linewidth=0.7)
    axes[0].set_yticks(range(len(rows)))
    axes[0].set_yticklabels([f"N = {n}, {sc}" if n != "5+5" else f"N = [5,5], {sc}" for n, sc in rows],
                            fontsize=6.5)
    cb = fig.colorbar(im, ax=axes, fraction=0.02, pad=0.02)
    cb.set_label("Pr[P ≤ 0.05]", fontsize=7)
    cb.ax.tick_params(labelsize=6)
    fig.savefig(path, bbox_inches="tight")
    fig.savefig(str(path)[:-4] + ".png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def missingness(lt, path):
    sel = [x for x in lt if x["block"] == "S2" and x["family"] == "model"]
    scen = ["A", "B", "C", "D"]
    designs = [S.design_label(*d) for d in DESIGNS]
    fig, axes = plt.subplots(len(designs), 4, figsize=(7.2, 7.4), sharex=True, squeeze=False)
    for i, des in enumerate(designs):
        for j, sc in enumerate(scen):
            ax = axes[i, j]
            ax.grid(color="#e6e6e6", linewidth=0.5)
            if sc == "A":
                ax.axhline(0.05, color="#666666", linestyle="--", linewidth=0.7, label="Nominal 0.05")
            for k, name in enumerate(FIVE):
                pts = sorted((x["missing_percent"], x["rejection_rate"], x["mcse"]) for x in sel
                             if x["design"] == des and x["scenario"] == sc and x["metric"] == name)
                xs, ys, es = map(np.array, zip(*pts))
                ax.errorbar(xs + (k - 2) * 1.2, ys, yerr=es, color=SERIES[k], marker=MARKERS[k],
                            markersize=3.2, linewidth=1.1, linestyle=LINESTYLES[k], capsize=1.5,
                            label=tex(name))
            ax.set_ylim((0, 0.10) if sc == "A" else (-0.03, 1.03))
            ax.set_xticks([0, 25, 50, 75])
            ax.tick_params(labelsize=6.5, length=2)
            if i == 0:
                ax.set_title(f"Scenario {sc}", fontsize=8.5)
            if j == 0:
                ax.set_ylabel(f"{des}\nPr[P ≤ 0.05]", fontsize=7)
            if i == len(designs) - 1:
                ax.set_xlabel("Missing CpG\nobservations (%)", fontsize=7)
    h, lab = axes[0, 0].get_legend_handles_labels()
    order = list(range(1, len(h))) + [0]
    fig.legend([h[o] for o in order], [lab[o] for o in order], loc="lower center", ncol=6,
               frameon=False, fontsize=7.5)
    fig.tight_layout(rect=(0, 0.035, 1, 1))
    fig.savefig(path)
    fig.savefig(str(path)[:-4] + ".png", dpi=300)
    plt.close(fig)


def main():
    root = S.ROOT
    runs_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "results" / "A1_simulations" / "runs"
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "results" / "A1_simulations" / "figures" / "supp"
    out.mkdir(parents=True, exist_ok=True)
    runs = S.load_runs(runs_dir, S.load_settings(root / "code" / "sim" / "settings_A1.tsv"))
    lt = S.long_table(runs)

    def run(n, sc, mode="unmat", m=5):
        hit = [r for r in runs if r["block"] == "S1" and r["mode"] == mode and r["m"] == m
               and r["n"] == n and r["scenario"] == sc]
        assert len(hit) == 1, (n, sc, mode, m)
        return hit[0]

    ecdf_rows([("A", run([4], "A")), ("B", run([6], "A")), ("C", run([5, 5], "A"))], out / "FigS1.1.pdf")
    ecdf_rows([("A", run([4], "D")), ("B", run([6], "D")), ("C", run([5, 5], "F"))], out / "FigS1.2.pdf")
    heatmap_by_design(lt, out / "FigS1.3.pdf")
    missingness(lt, out / "FigS2.1.pdf")
    print(f"figures -> {out}")


if __name__ == "__main__":
    main()
