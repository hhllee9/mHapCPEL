"""Summaries for analysis A1 from the seeded simulation runs.

Writes, under results/A1_simulations/:
  tables/A1_rejection_long.csv   rejection rate at P <= 0.05 for every setting, level and metric
  tables/A1_table_S3_model.csv   wide power table for the model-based statistics (Supplementary Table S3)
  tables/A1_table_S3_empirical.csv  the same for the 11 empirical metrics
  tables/A1_true_values.csv      population metric values of every scenario (closed forms)
  tables/A1_type1_summary.csv    range of the type I error over all null settings
  figures/Figure2_unmat_m5_n4.pdf/.png      main-text Figure 2 (ECDF grid)
  figures/S1_ecdf_<design>_n<N>.pdf        the same grid for every design and CpG layout
  figures/S1_power_heatmap.pdf             power of the model-based statistics, all complete-read settings
  figures/S2_missingness.pdf               rejection rate against missingness (4-CpG regions)
  figures/S3_empirical_heatmap.pdf         power of the 11 empirical metrics against missingness

Usage (from scripts/):  python code/sim/summarize_A1.py [runs_dir] [out_dir]
"""
import csv
import json
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "CPELmHap" / "src"))
import Inference as I  # noqa: E402

FIVE = ["MML", "NME", "PDR", "CHALM", "MCR"]
DESIGNS = [("unmat", 5), ("unmat", 8), ("mat", 6), ("mat", 10)]
BLUE, STAR = "#257de0", "#ec4647"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]   # fixed slot order
MARKERS = ["o", "s", "^", "D", "v", "P"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6,
                     "axes.edgecolor": "#666666", "xtick.color": "#666666", "ytick.color": "#666666",
                     "pdf.fonttype": 42, "ps.fonttype": 42})


def design_label(mode, m):
    return f"unpaired {m} vs {m}" if mode == "unmat" else f"paired, {m} pairs"


def n_label(n):
    return "+".join(map(str, n))


def theta_label(t):
    return "(" + " ".join(f"{v:g}" for v in t) + ")"


# ----------------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------------
def load_settings(path):
    rows = []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows.append(dict(block=r["block"], scenario=r["scenario"], mode=r["mode"], m=int(r["m"]),
                             n=[int(v) for v in r["n"].split(",")],
                             theta1=[float(v) for v in r["theta1"].split(",")],
                             theta2=[float(v) for v in r["theta2"].split(",")],
                             reads=int(r["reads"]), missing=[int(v) for v in r["missing"].split(",")]))
    return rows


def key(c):
    return (c["mode"], c["m"], tuple(c["n"]), tuple(c["theta1"]), tuple(c["theta2"]),
            c["reads"], tuple(c["missing"]))


def load_runs(runs_dir, settings):
    want = {key(s): s for s in settings}
    runs = []
    for d in sorted(Path(runs_dir).iterdir()):
        mf = d / "metadata.json"
        if not mf.exists():
            continue
        meta = json.loads(mf.read_text())
        s = want.get(key(meta))
        if s is None:
            print(f"warning: {d.name} is not in the settings list, ignored")
            continue
        z = np.load(d / "results.npz")
        obs_p = z["obs_p"].copy()
        # empirical qFDRP: equal weight per read pair (recompute_qfdrp.py); the stored pooled
        # version equals 1 - RC and is not reported
        jq = [str(v) for v in z["obs_metrics"]].index("qFDRP")
        qf = d / "qfdrp_pair.npz"
        if qf.exists():
            obs_p[:, :, jq] = np.load(qf)["obs_p"]
        else:
            print(f"warning: {d.name} has no qfdrp_pair.npz (run code/sim/recompute_qfdrp.py); qFDRP left out")
            obs_p[:, :, jq] = np.nan
        runs.append(dict(s, tag=d.name, status=meta["status"], reps=meta["completed_reps"],
                         n_errors=len(meta["errors"]), model_p=z["model_p"], obs_p=obs_p,
                         model_names=[str(v) for v in z["model_metrics"]],
                         obs_names=[str(v) for v in z["obs_metrics"]]))
    missing = [s for s in settings if key(s) not in {key(r) for r in runs}]
    for s in missing:
        print(f"warning: no run for {s['block']} {s['scenario']} {s['mode']} m={s['m']} n={s['n']}")
    return runs


def rate(p):
    p = p[np.isfinite(p)]
    if len(p) == 0:
        return np.nan, np.nan, 0
    r = float(np.mean(p <= 0.05))
    return r, float(np.sqrt(r * (1 - r) / len(p))), len(p)


# ----------------------------------------------------------------------------
# Tables
# ----------------------------------------------------------------------------
def true_values(settings):
    out, seen = [], set()
    for s in settings:
        k = (tuple(s["n"]), s["scenario"])
        if k in seen:
            continue
        seen.add(k)
        n = np.asarray(s["n"])
        vals = []
        for t in (s["theta1"], s["theta2"]):
            th = np.asarray(t, float)
            g = I.get_grad_logZ(n, th)
            vals.append([I.comp_mml(n, g), I.comp_nme(n, th, g), I.comp_pdr(n, th),
                         I.comp_chalm(n, th), I.comp_mcr(n, th, g)])
        row = dict(N=n_label(s["n"]), scenario=s["scenario"], theta1=theta_label(s["theta1"]),
                   theta2=theta_label(s["theta2"]))
        for j, name in enumerate(FIVE):
            row[f"{name}_1"] = round(vals[0][j], 4)
            row[f"{name}_2"] = round(vals[1][j], 4)
            row[f"{name}_diff"] = round(vals[1][j] - vals[0][j], 4)
        out.append(row)
    return out


def write_csv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def long_table(runs):
    rows = []
    for r in runs:
        for li, lev in enumerate(r["missing"]):
            for fam, P, names in (("model", r["model_p"], r["model_names"]),
                                  ("empirical", r["obs_p"], r["obs_names"])):
                for j, name in enumerate(names):
                    rt, se, v = rate(P[:, li, j])
                    if v == 0:
                        continue
                    rows.append(dict(block=r["block"], N=n_label(r["n"]), scenario=r["scenario"],
                                     design=design_label(r["mode"], r["m"]), mode=r["mode"], m=r["m"],
                                     reads=r["reads"] or "10-30", missing_percent=lev, family=fam,
                                     metric=name, valid=v, rejection_rate=round(rt, 4), mcse=round(se, 4),
                                     fit_errors=r["n_errors"], status=r["status"]))
    return rows


def wide_table(long_rows, family):
    groups = {}
    for x in long_rows:
        if x["family"] != family:
            continue
        k = (x["block"], x["N"], x["scenario"], x["design"], x["missing_percent"])
        groups.setdefault(k, {})[x["metric"]] = x["rejection_rate"]
    metrics = list(dict.fromkeys(x["metric"] for x in long_rows if x["family"] == family))
    rows = []
    for (block, N, scen, des, miss), vals in groups.items():
        row = dict(block=block, N=N, scenario=scen, design=des, missing_percent=miss)
        row.update({m: vals.get(m, "") for m in metrics})
        rows.append(row)
    return rows


def type1_summary(long_rows):
    out = []
    for fam in ("model", "empirical"):
        for block in ("S1", "S2"):
            null = [x for x in long_rows if x["family"] == fam and x["block"] == block and x["scenario"] == "A"
                    and x["metric"] != "PDM"]
            if not null:
                continue
            lo = min(null, key=lambda x: x["rejection_rate"])
            hi = max(null, key=lambda x: x["rejection_rate"])
            n_above = sum(x["rejection_rate"] - 1.96 * x["mcse"] > 0.05 for x in null)
            out.append(dict(family=fam, block=block, tests=len(null), min=lo["rejection_rate"],
                            min_setting=f"{lo['metric']} N={lo['N']} {lo['design']} miss={lo['missing_percent']}",
                            max=hi["rejection_rate"],
                            max_setting=f"{hi['metric']} N={hi['N']} {hi['design']} miss={hi['missing_percent']}",
                            mean=round(float(np.mean([x["rejection_rate"] for x in null])), 4),
                            n_significantly_above_0_05=n_above))
    return out


# ----------------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------------
def ecdf_grid(runs_by_scen, scen_order, title, path, names=FIVE):
    fig, axes = plt.subplots(len(scen_order), len(names), figsize=(1.55 * len(names) + 0.6,
                                                                    1.45 * len(scen_order) + 0.7),
                             sharex=True, sharey=True, squeeze=False)
    for i, sc in enumerate(scen_order):
        r = runs_by_scen.get(sc)
        for j, name in enumerate(names):
            ax = axes[i, j]
            ax.grid(color="#e6e6e6", linewidth=0.5)
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1.05)
            if i == 0:
                ax.set_title(f"$T_{{\\mathrm{{{name}}}}}$", fontsize=9)
            if j == 0:
                ax.set_ylabel("Cumulative probability", fontsize=7)
                ax.text(-0.42, 1.02, sc, transform=ax.transAxes, fontsize=10, fontweight="bold")
            if i == len(scen_order) - 1:
                ax.set_xlabel("$P$-value", fontsize=7)
            ax.tick_params(labelsize=6.5, length=2)
            if r is None:
                continue
            p = r["model_p"][:, 0, r["model_names"].index(name)]
            p = np.sort(p[np.isfinite(p)])
            ax.step(np.r_[0, p, 1], np.r_[0, np.arange(1, len(p) + 1) / len(p), 1], where="post",
                    color=BLUE, linewidth=1.2)
            pw = float(np.mean(p <= 0.05))
            ax.text(0.97, 0.05, f"Pr[P ≤ 0.05] = {pw:.3f}", ha="right", va="bottom", fontsize=6.5,
                    color="#191919", bbox=dict(facecolor="white", edgecolor="none", pad=0.5))
            if pw >= 0.95:
                ax.plot(0.5, 0.5, marker="*", markersize=9, color=STAR, markeredgewidth=0)
    if title:
        fig.suptitle(title, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.97 if title else 1))
    fig.savefig(path)
    if path.endswith(".pdf"):
        fig.savefig(path[:-4] + ".png", dpi=200)
    plt.close(fig)


def power_heatmap(long_rows, path, family="model", block="S1", metrics=None, row_key=None, title=""):
    sel = [x for x in long_rows if x["family"] == family and x["block"] == block]
    metrics = metrics or list(dict.fromkeys(x["metric"] for x in sel))
    row_key = row_key or (lambda x: (x["N"], x["scenario"], x["design"], x["missing_percent"]))
    rows = list(dict.fromkeys(row_key(x) for x in sel))
    M = np.full((len(rows), len(metrics)), np.nan)
    for x in sel:
        if x["metric"] in metrics:
            M[rows.index(row_key(x)), metrics.index(x["metric"])] = x["rejection_rate"]
    fig, ax = plt.subplots(figsize=(0.55 * len(metrics) + 3.2, 0.17 * len(rows) + 1.2))
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "blue", ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#0f4a96", "#0e3d7e"])
    im = ax.pcolormesh(np.arange(len(metrics) + 1) - 0.5, np.arange(len(rows) + 1) - 0.5,
                       np.ma.masked_invalid(M), cmap=cmap, vmin=0, vmax=1,
                       edgecolors="white", linewidth=0.6)
    ax.set_xlim(-0.5, len(metrics) - 0.5)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    for (i, j), v in np.ndenumerate(M):
        txt, col = (f"{v:.2f}", "white" if v > 0.6 else "#191919") if np.isfinite(v) else ("n/a", "#9c9c9c")
        ax.text(j, i, txt, ha="center", va="center", fontsize=5.5, color=col)
    ax.set_xticks(range(len(metrics)))
    ax.set_xticklabels(metrics, fontsize=7, rotation=45 if len(metrics) > 6 else 0)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([" | ".join(map(str, r)) for r in rows], fontsize=5.5)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    for i in range(1, len(rows)):
        if rows[i][:2] != rows[i - 1][:2]:
            ax.axhline(i - 0.5, color="#191919", linewidth=0.6)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label("Pr[P ≤ 0.05]", fontsize=7)
    cb.ax.tick_params(labelsize=6)
    ax.set_title(title, fontsize=8, pad=18)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def missingness_plot(long_rows, path, metrics=FIVE, family="model"):
    sel = [x for x in long_rows if x["block"] == "S2" and x["family"] == family]
    scen = list(dict.fromkeys(x["scenario"] for x in sel))
    designs = [design_label(*d) for d in DESIGNS]
    fig, axes = plt.subplots(len(designs), len(scen), figsize=(1.9 * len(scen) + 0.8, 1.6 * len(designs) + 0.8),
                             sharex=True, squeeze=False)
    for i, des in enumerate(designs):
        for j, sc in enumerate(scen):
            ax = axes[i, j]
            ax.grid(color="#e6e6e6", linewidth=0.5)
            for k, name in enumerate(metrics):
                pts = sorted((x["missing_percent"], x["rejection_rate"], x["mcse"]) for x in sel
                             if x["design"] == des and x["scenario"] == sc and x["metric"] == name)
                if not pts:
                    continue
                xs, ys, es = map(np.array, zip(*pts))
                ax.errorbar(xs + (k - 2) * 1.2, ys, yerr=es, color=SERIES[k], marker=MARKERS[k],
                            markersize=3.5, linewidth=1.2, capsize=1.5, label=name)
            if sc == "A":
                ax.axhline(0.05, color="#666666", linestyle="--", linewidth=0.7)
                ax.set_ylim(0, 0.12)
            else:
                ax.set_ylim(-0.03, 1.03)
            ax.set_xticks([0, 25, 50, 75])
            ax.tick_params(labelsize=6.5, length=2)
            if i == 0:
                ax.set_title(f"Scenario {sc}", fontsize=8)
            if j == 0:
                ax.set_ylabel(f"{des}\nPr[P ≤ 0.05]", fontsize=7)
            if i == len(designs) - 1:
                ax.set_xlabel("Missing CpG observations (%)", fontsize=7)
    h, lab = axes[0, -1].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=len(metrics), frameon=False, fontsize=7)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(path)
    plt.close(fig)


# ----------------------------------------------------------------------------
def main():
    runs_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "results" / "A1_simulations" / "runs"
    out = Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results" / "A1_simulations"
    (out / "tables").mkdir(parents=True, exist_ok=True)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    settings = load_settings(ROOT / "code" / "sim" / "settings_A1.tsv")
    runs = load_runs(runs_dir, settings)

    write_csv(out / "tables" / "A1_true_values.csv", true_values(settings))
    lt = long_table(runs)
    write_csv(out / "tables" / "A1_rejection_long.csv", lt)
    write_csv(out / "tables" / "A1_table_S3_model.csv", wide_table(lt, "model"))
    write_csv(out / "tables" / "A1_table_S3_empirical.csv", wide_table(lt, "empirical"))
    t1 = type1_summary(lt)
    if t1:
        write_csv(out / "tables" / "A1_type1_summary.csv", t1)
        for x in t1:
            print(x)

    # ECDF grids (complete reads): main Figure 2 is unpaired 5 vs 5, N = 4
    for mode, m in DESIGNS:
        for n in ([4], [6], [5, 5]):
            by = {r["scenario"]: r for r in runs if r["block"] == "S1" and r["mode"] == mode
                  and r["m"] == m and r["n"] == n}
            if not by:
                continue
            order = [s for s in ("A", "B", "C", "D", "E", "F") if s in {x["scenario"] for x in settings
                                                                      if x["n"] == n}]
            names = FIVE + (["PDM"] if mode == "unmat" else [])
            title = f"{design_label(mode, m)}, N = {n_label(n)} CpG sites, depth 10 to 30"
            ecdf_grid(by, order, title, str(out / "figures" / f"S1_ecdf_{mode}{m}_n{'-'.join(map(str, n))}.pdf"),
                      names=names)
            if (mode, m, n) == ("unmat", 5, [4]):
                ecdf_grid(by, order, "", str(out / "figures" / "Figure2_unmat_m5_n4.pdf"))
    if any(x["block"] == "S1" for x in lt):
        power_heatmap(lt, str(out / "figures" / "S1_power_heatmap.pdf"),
                      metrics=FIVE + ["PDM"], title="Model-based statistics, complete reads")
    if any(x["block"] == "S2" for x in lt):
        missingness_plot(lt, str(out / "figures" / "S2_missingness.pdf"))
        power_heatmap(lt, str(out / "figures" / "S3_empirical_heatmap.pdf"), family="empirical", block="S2",
                      row_key=lambda x: (x["scenario"], x["design"], x["missing_percent"]),
                      title="Empirical metrics, 4 CpG sites, 20 reads per sample")
    print(f"{len(runs)} runs summarised -> {out}")


if __name__ == "__main__":
    main()
