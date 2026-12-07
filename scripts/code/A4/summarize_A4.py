"""A4: rejection rates of the model-based and empirical metrics in scenarios A to D and M,
bias of the CPEL-based estimates under a mixture, and the revised Supplementary Figure S3.1.

Inputs
  results/A1_simulations/runs   block S2 of A1 (4 CpG sites, 20 reads, 0/25/50/75% missing;
                                per-pair qFDRP from qfdrp_pair.npz, see code/sim/recompute_qfdrp.py)
  results/A4_readpair/runs      scenario M (code/A4/run_sim_mixture.py; per-pair qFDRP natively)
Outputs (results/A4_readpair)
  tables/A4_rejection_long.csv  one row per scenario, design, missingness, family and metric
  tables/A4_estimates.csv       mean model-based (CPEL fit) and empirical estimates per group
                                against the population values (population_values.py)
  figures/FigS3.1.pdf/.png      heat map of rejection rates

Usage (from scripts/, env cpel): python code/A4/summarize_A4.py [A1 runs dir] [A4 dir]
  defaults results/A1_simulations/runs and results/A4_readpair (runs/ inside, tables/ and figures/ written);
  the reported results: python code/A4/summarize_A4.py results/A1_simulations_fix/runs results/A4_readpair_fix
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "sim"))
sys.path.insert(0, str(ROOT / "code" / "A4"))
import summarize_A1 as S  # noqa: E402
import population_values as P  # noqa: E402

A1_RUNS = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results" / "A1_simulations" / "runs"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "A4_readpair"
FIVE = ["MML", "NME", "PDR", "CHALM", "MCR"]
EMP = ["MML", "NME", "PDR", "CHALM", "MCR", "FDRP", "qFDRP", "RC", "CC", "NRC", "NCC"]
SCEN = ["A", "B", "C", "D", "M"]
LEVELS = [0, 25, 50, 75]


def load_mixture_runs():
    runs = []
    for d in sorted((OUT / "runs").iterdir()):
        mf = d / "metadata.json"
        if not mf.exists():
            continue
        meta = json.loads(mf.read_text())
        if meta["status"] != "complete":     # a run still in progress keeps rewriting its checkpoint
            print(f"skipping mixture run {d.name}: {meta['status']}, {meta['completed_reps']} replicates")
            continue
        z = np.load(d / "results.npz")
        runs.append(dict(block="M", scenario="M", mode=meta["mode"], m=meta["m"], n=meta["n"],
                         reads=meta["reads"], missing=meta["missing"], tag=d.name, status=meta["status"],
                         reps=meta["completed_reps"], n_errors=len(meta["errors"]),
                         model_p=z["model_p"], obs_p=z["obs_p"],
                         model_names=[str(v) for v in z["model_metrics"]],
                         obs_names=[str(v) for v in z["obs_metrics"]], npz=d / "results.npz"))
    return runs


def load_s2_runs():
    settings = [s for s in S.load_settings(ROOT / "code" / "sim" / "settings_A1.tsv") if s["block"] == "S2"]
    runs = S.load_runs(A1_RUNS, settings)
    for r in runs:
        r["npz"] = A1_RUNS / r["tag"] / "results.npz"
    return runs


def population_table():
    pop = {}
    for sc, groups in P.SCENARIOS.items():
        pop[sc] = [P.population_metrics([4], comps) for comps in groups]
    return pop


def estimates(runs, pop):
    """Mean fitted (CPEL) and empirical values per group and level, with the population values."""
    rows = []
    for r in runs:
        if r["mode"] != "unmat" or r["m"] != 5:
            continue
        z = np.load(r["npz"])
        mv, ov = z["model_values"], z["obs_values"]          # (reps, L, 2, m, k)
        onames = [str(v) for v in z["obs_metrics"]]
        if r["block"] != "M":      # the stored empirical qFDRP of A1 is the pooled version
            ov = ov.copy()
            ov[..., onames.index("qFDRP")] = np.nan
        for li, lev in enumerate(r["missing"]):
            for g in range(2):
                truth = pop[r["scenario"]][g]
                for fam, arr, names in (("model", mv, FIVE), ("empirical", ov, onames)):
                    for j, k in enumerate(names):
                        v = arr[:, li, g, :, j].ravel()
                        v = v[np.isfinite(v)]
                        if len(v) == 0:
                            continue
                        rows.append(dict(scenario=r["scenario"], group=g + 1, missing_percent=lev, family=fam,
                                         metric=k, n=len(v), population=round(truth[k], 6),
                                         mean=round(float(v.mean()), 6),
                                         bias=round(float(v.mean() - truth[k]), 6),
                                         rmse=round(float(np.sqrt(np.mean((v - truth[k]) ** 2))), 6)))
    return rows


def heatmap(lt, pop, path):
    rows = [("model", k) for k in FIVE + ["PDM"]] + [("empirical", k) for k in EMP]
    labels = [f"$T_{{\\mathrm{{{k}}}}}$" for k in FIVE] + ["$T_{\\mathrm{PDM}}$"] + EMP
    designs = [S.design_label("unmat", 5), S.design_label("unmat", 8)]
    cols = [(sc, lev) for sc in SCEN for lev in LEVELS]
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "blue", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#0f4a96", "#0e3d7e"])
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 8.6))
    for ax, des, letter in zip(axes, designs, "AB"):
        M = np.full((len(rows), len(cols)), np.nan)
        for x in lt:
            if x["design"] != des or (x["family"], x["metric"]) not in rows:
                continue
            key = (x["scenario"], int(x["missing_percent"]))
            if key in cols:
                M[rows.index((x["family"], x["metric"])), cols.index(key)] = x["rejection_rate"]
        ax.pcolormesh(np.arange(len(cols) + 1) - 0.5, np.arange(len(rows) + 1) - 0.5, np.ma.masked_invalid(M),
                      cmap=cmap, vmin=0, vmax=1, edgecolors="white", linewidth=0.6)
        for (i, j), v in np.ndenumerate(M):
            sc = cols[j][0]
            k = rows[i][1]
            same = sc != "A" and k != "PDM" and abs(pop[sc][0][k] - pop[sc][1][k]) < 1e-9
            if same:
                ax.add_patch(plt.Rectangle((j - 0.45, i - 0.45), 0.9, 0.9, fill=False,
                                           edgecolor="#191919", linewidth=0.7))
            if np.isfinite(v):
                txt = "1" if round(v, 2) >= 1 else f"{v:.2f}"[1:]
                ax.text(j, i, txt, ha="center", va="center", fontsize=5.0,
                        color="white" if v > 0.6 else "#191919")
            else:
                ax.text(j, i, "–", ha="center", va="center", fontsize=5.0, color="#9c9c9c")
        ax.set_xlim(-0.5, len(cols) - 0.5)
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels([str(lev) for _, lev in cols], fontsize=5.8)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels(labels, fontsize=6.3)
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
        for b in range(1, len(SCEN)):
            ax.axvline(4 * b - 0.5, color="#191919", linewidth=0.8)
        ax.axhline(4.5, color="#9c9c9c", linewidth=0.5)
        ax.axhline(5.5, color="#191919", linewidth=0.8)
        for s, sc in enumerate(SCEN):
            ax.text(4 * s + 1.5, -0.75, f"Scenario {sc}", ha="center", va="bottom", fontsize=7)
        ax.text(-0.12, 1.085, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
        ax.text(-0.085, 1.085, des[0].upper() + des[1:], transform=ax.transAxes, fontsize=7.5, va="bottom")
        ax.set_xlabel("Missing CpG observations (%)", fontsize=6.8)
    fig.tight_layout(h_pad=2.0)
    fig.savefig(path)
    fig.savefig(str(path)[:-4] + ".png", dpi=300)
    plt.close(fig)


def main():
    (OUT / "tables").mkdir(parents=True, exist_ok=True)
    (OUT / "figures").mkdir(parents=True, exist_ok=True)
    s2 = load_s2_runs()
    mix = load_mixture_runs()
    for r in mix:
        print(f"mixture run {r['tag']}: {r['status']}, {r['reps']} replicates, {r['n_errors']} errors")
    lt = S.long_table(s2 + mix)
    S.write_csv(OUT / "tables" / "A4_rejection_long.csv", lt)
    pop = population_table()
    S.write_csv(OUT / "tables" / "A4_estimates.csv", estimates(s2 + mix, pop))
    heatmap(lt, pop, OUT / "figures" / "FigS3.1.pdf")
    print(f"tables and figure -> {OUT}")


if __name__ == "__main__":
    main()
