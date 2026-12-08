"""Supplementary Figure S7.2 (analysis A6): tests on CPEL-based metrics and the misspecification check.

A: difference in power at 5% FDR between the test on the CPEL-based metric and the test on the empirical one
   (same reads, same expression), at one R^2 and number of lines, with 95% intervals from the paired
   differences over the replicates; per expression model, test and scenario.
B, C: misspecification check (misspec_check.py): median over windows of the across-line correlation of the
   empirical and the CPEL-based MML, MCR and CHALM with their region-level values (B), and their bias (C), for
   reads drawn from CPEL, from a Markov chain with site-specific levels, and from a two-population mixture.

Also writes <cpel>/A6_power_diff.csv: for every setting and metric, the pooled power of the empirical and
the CPEL-based test, their difference and its SE over replicates (paired).

Usage (from ~/CPEL, env cpel):
  python code/A6/figure_s7_2.py results/A6_expression/cpel results/A6_expression/misspec \
      results/A6_expression/figures --R2 0.1 --lines 171
"""
import argparse
import glob
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
PAIRS = [("MML", "MML_cpel", "MML"), ("MCR", "MCR_cpel", "MCR"), ("CHALM", "CHALM_cpel", "CHALM"),
         ("MML+MCR", "MML+MCR_cpel", "MML and MCR jointly")]
MODELS = [("M1", "Expression driven by MML"), ("M2", "Expression driven by CHALM"),
          ("M3", "Expression driven by MCR")]
SCEN = [("both", "α and β as fitted", "o", INK), ("alpha", "α varies, β fixed", "^", "white"),
        ("beta", "β varies, α fixed", "s", "white")]
GENS = [("cpel", "CPEL"), ("markov", "Markov chain"), ("mixture", "Two-population mixture")]
METRICS = ["MML", "MCR", "CHALM"]


def power_diff(cpel_dir):
    t = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(Path(cpel_dir) / "tests" / "*.csv")))])
    k = ["variation", "model", "R2", "lines"]
    rows = []
    for key, g in t.groupby(k):
        for emp, cp, lab in PAIRS:
            a = g[g["test"] == emp].set_index("rep")
            b = g[g["test"] == cp].set_index("rep").loc[a.index]
            per = b["detected"] / b["n_assoc"] - a["detected"] / a["n_assoc"]
            pe, pc = a["detected"].sum() / a["n_assoc"].sum(), b["detected"].sum() / b["n_assoc"].sum()
            rows.append(dict(zip(k, key), metric=emp, power_empirical=pe, power_cpel=pc, diff=pc - pe,
                             diff_se=per.std(ddof=1) / np.sqrt(len(per)), reps=len(per)))
    return pd.DataFrame(rows)


def style(ax):
    ax.grid(axis="x", color=GRID, linewidth=0.5)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cpel")
    ap.add_argument("misspec")
    ap.add_argument("outdir")
    ap.add_argument("--R2", type=float, default=0.1)
    ap.add_argument("--lines", type=int, default=171)
    args = ap.parse_args()
    diff = power_diff(args.cpel)
    diff.to_csv(Path(args.cpel) / "A6_power_diff.csv", index=False)
    d = diff[(diff["R2"] == args.R2) & (diff["lines"] == args.lines)]
    ms = pd.read_csv(Path(args.misspec) / "summary.csv")
    ms = ms[ms["subset"] == "all"]

    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.edgecolor": INK2, "axes.linewidth": 0.6,
                         "xtick.color": INK2, "ytick.color": INK2, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
                         "pdf.fonttype": 42})
    fig = plt.figure(figsize=(7.0, 4.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.1, 1.0], hspace=0.55, wspace=0.75)
    axA, axB, axC = fig.add_subplot(gs[:, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])

    # A: power differences
    ypos, ylab, y = {}, [], 0.0
    heads = []
    for model, mlab in MODELS:
        heads.append((y - 0.25, mlab))
        y += 0.9
        for emp, _, lab in PAIRS:
            ypos[(model, emp)] = y
            ylab.append((y, lab))
            y += 1.0
        y += 0.4
    style(axA)
    axA.axvline(0, color=INK2, linewidth=0.7, zorder=1)
    off = {"both": -0.22, "alpha": 0.0, "beta": 0.22}
    for var, slab, mk, fc in SCEN:
        s = d[d["variation"] == var]
        for _, r in s.iterrows():
            yy = ypos[(r["model"], r["metric"])] + off[var]
            x, e = 100 * r["diff"], 100 * 1.96 * r["diff_se"]
            axA.plot([x - e, x + e], [yy, yy], color=INK2, linewidth=0.8, zorder=2)
            axA.plot(x, yy, marker=mk, markersize=3.8, markerfacecolor=fc, markeredgecolor=INK,
                     markeredgewidth=0.7, linestyle="none", zorder=3)
    axA.set_yticks([p for p, _ in ylab])
    axA.set_yticklabels([lab for _, lab in ylab])
    for yy, lab in heads:
        axA.text(-0.02, yy, lab, transform=axA.get_yaxis_transform(), ha="right", va="center", fontweight="bold",
                 fontsize=7, color=INK)
    axA.set_ylim(y - 0.2, -1.0)
    axA.set_xlabel("Power of the CPEL-based test minus the empirical test\n(percentage points, 95% interval)",
                   color=INK)
    r2 = f"{args.R2:g}"
    axA.set_title(f"A   Power at 5% FDR, R² = {r2}, {args.lines} lines", loc="left", fontsize=7.5, color=INK,
                  fontweight="bold", pad=6, x=-0.62)
    handles = [plt.Line2D([], [], marker=mk, markersize=3.8, markerfacecolor=fc, markeredgecolor=INK,
                          markeredgewidth=0.7, linestyle="none", label=slab) for _, slab, mk, fc in SCEN]
    axA.legend(handles=handles, loc="upper right", frameon=False, fontsize=6.5, handletextpad=0.3,
               borderaxespad=0.2)

    # B and C: misspecification check
    rows, y = [], 0.0
    ghead = []
    for gen, glab in GENS:
        ghead.append((y - 0.2, glab))
        y += 0.8
        for m in METRICS:
            rows.append((gen, m, y))
            y += 0.85
        y += 0.35
    for ax, col, xlab, title, zero in [
            (axB, "r_within_median", "Across-line correlation with the true value\n(median over windows)",
             "B   Reads from three distributions", False),
            (axC, "bias", "Bias (estimate minus true value)", "C", True)]:
        style(ax)
        if zero:
            ax.axvline(0, color=INK2, linewidth=0.7, zorder=1)
        for gen, m, yy in rows:
            v = ms[(ms["gen"] == gen) & (ms["metric"] == m)].set_index("estimator")[col]
            ax.plot([v["emp"], v["cpel"]], [yy, yy], color="#b4b4b4", linewidth=1.0, zorder=2)
            ax.plot(v["emp"], yy, marker="o", markersize=3.8, markerfacecolor="white", markeredgecolor=INK,
                    markeredgewidth=0.7, linestyle="none", zorder=3)
            ax.plot(v["cpel"], yy, marker="o", markersize=3.8, markerfacecolor=INK, markeredgecolor=INK,
                    markeredgewidth=0.7, linestyle="none", zorder=3)
        ax.set_yticks([yy for _, _, yy in rows])
        ax.set_yticklabels([m for _, m, _ in rows])
        for yy, lab in ghead:
            ax.text(-0.02, yy, lab, transform=ax.get_yaxis_transform(), ha="right", va="center",
                    fontweight="bold", fontsize=7, color=INK)
        ax.set_ylim(y - 0.2, -0.8)
        ax.set_xlabel(xlab, color=INK)
        ax.set_title(title, loc="left", fontsize=7.5, color=INK, fontweight="bold", pad=6, x=-0.42)
    axB.set_xlim(0.45, 1.0)
    handles = [plt.Line2D([], [], marker="o", markersize=3.8, markerfacecolor=fc, markeredgecolor=INK,
                          markeredgewidth=0.7, linestyle="none", label=lab)
               for fc, lab in [("white", "Empirical"), (INK, "CPEL-based")]]
    axB.legend(handles=handles, loc="upper left", frameon=False, fontsize=6.5, handletextpad=0.3,
               borderaxespad=0.2)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    fig.subplots_adjust(left=0.24, right=0.98, top=0.93, bottom=0.12)
    for ext in ("pdf", "png"):
        fig.savefig(out / f"FigureS7.2.{ext}", dpi=300)
    print(f"-> {out}/FigureS7.2.pdf; {Path(args.cpel) / 'A6_power_diff.csv'}")


if __name__ == "__main__":
    main()
