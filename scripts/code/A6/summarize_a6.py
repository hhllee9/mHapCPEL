"""Summary of the A6 simulation (analysis A6, step 4).

Pools the per-task CSVs of simulate.py over replicates and writes
  tables/A6_power.csv     power (associated genes detected / associated genes), FDR among rejections,
                          nominal false positive rate among null genes, and the shares of associated
                          genes that MML misses but MML + MCR jointly finds, and the reverse, by
                          scenario, model, R^2, number of lines and test, with Monte Carlo SEs over
                          replicates;
  tables/A6_drivers.csv   per scenario, how the true population values vary across lines within a
                          window (median over windows of the across-line SD of MML, CHALM and MCR, and of
                          the across-line correlation between them);
  tables/A6_realism.csv   simulated against real empirical metrics (scenario 'both', replicate 0): per
                          metric, median over windows of the across-line SD, real and simulated, and the
                          correlation over all windows and lines of the real and the simulated values.

Usage (from ~/CPEL, env cpel):
  python code/A6/summarize_a6.py results/A6_expression/fits_N10.npz results/A6_expression/sim
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

EMP = ["MML", "MCR", "S", "CHALM"]


def power_table(sim):
    d = pd.concat([pd.read_csv(f) for f in sorted(sim.glob("*_rep*.csv"))], ignore_index=True)
    keys = ["variation", "model", "driver", "R2", "lines", "test"]
    d["power"] = d["detected"] / d["n_assoc"]
    d["fdr"] = d["null_rejected"] / d["rejected"].where(d["rejected"] > 0)
    d["fpr_nominal"] = d["null_nominal"] / (d["n_genes"] - d["n_assoc"])
    d["mml_missed_joint_found_share"] = d["mml_missed_joint_found"] / d["n_assoc"]
    d["mml_found_joint_missed_share"] = d["mml_found_joint_missed"] / d["n_assoc"]
    g = d.groupby(keys)
    out = g[["n_assoc", "detected", "null_rejected", "rejected", "null_nominal", "n_genes",
             "mml_missed_joint_found", "mml_found_joint_missed", "unusable_assoc"]].sum()
    out["reps"] = g.size()
    out["power"] = out["detected"] / out["n_assoc"]
    out["power_se"] = g["power"].std() / np.sqrt(out["reps"])
    out["fdr"] = out["null_rejected"] / out["rejected"].where(out["rejected"] > 0)
    out["fpr_nominal"] = out["null_nominal"] / (out["n_genes"] - out["n_assoc"])
    out["mml_missed_joint_found_share"] = out["mml_missed_joint_found"] / out["n_assoc"]
    out["mml_found_joint_missed_share"] = out["mml_found_joint_missed"] / out["n_assoc"]
    out["median_lines"] = g["median_lines"].median()
    return out.reset_index()


def driver_table(sim):
    t = np.load(sim / "truth.npz")
    rows = []
    for v in ("alpha", "beta", "both"):
        if f"{v}_MML" not in t:
            continue
        m = {k: t[f"{v}_{k}"] for k in ("MML", "CHALM", "MCR")}
        sd = {k: np.nanstd(x, axis=1) for k, x in m.items()}
        row = dict(variation=v, windows=int(np.sum(np.isfinite(m["MML"]).any(1))))
        for k in m:
            row[f"sd_{k}_median"] = float(np.nanmedian(sd[k]))
            row[f"mean_{k}_median"] = float(np.nanmedian(np.nanmean(m[k], axis=1)))
        for a, b in (("MML", "CHALM"), ("MML", "MCR"), ("CHALM", "MCR")):
            r = []
            for g in range(m[a].shape[0]):
                ok = np.isfinite(m[a][g]) & np.isfinite(m[b][g])
                if ok.sum() > 3 and np.std(m[a][g][ok]) > 1e-8 and np.std(m[b][g][ok]) > 1e-8:
                    r.append(np.corrcoef(m[a][g][ok], m[b][g][ok])[0, 1])
            row[f"r_{a}_{b}_median"] = float(np.median(r)) if r else np.nan
        # ratio of the across-line SD of CHALM to that of MML: large when MML barely moves
        ratio = sd["CHALM"] / np.where(sd["MML"] > 0, sd["MML"], np.nan)
        row["sd_CHALM_over_sd_MML_median"] = float(np.nanmedian(ratio))
        rows.append(row)
    return pd.DataFrame(rows)


def realism_table(fits, sim):
    f = np.load(fits)
    real = f["emp"]
    fitted = np.isfinite(f["theta"][..., 0])
    p = sim / "both_rep00_emp.npz"
    if not p.exists():
        return pd.DataFrame()
    simu = np.load(p)["emp"].astype(float)
    G = simu.shape[0]
    real, fitted = real[:G], fitted[:G]
    rows = []
    for i, k in enumerate(EMP):
        a = np.where(fitted, real[..., i], np.nan)
        b = np.where(fitted, simu[..., i], np.nan)
        ok = np.isfinite(a) & np.isfinite(b)
        rows.append(dict(metric=k, mean_real=float(np.mean(a[ok])), mean_sim=float(np.mean(b[ok])),
                         sd_across_lines_real=float(np.nanmedian(np.nanstd(a, axis=1))),
                         sd_across_lines_sim=float(np.nanmedian(np.nanstd(b, axis=1))),
                         r_real_sim=float(np.corrcoef(a[ok], b[ok])[0, 1]),
                         n=int(ok.sum())))
    return pd.DataFrame(rows)


def main():
    fits, sim = Path(sys.argv[1]), Path(sys.argv[2])
    out = sim.parent / "tables"
    out.mkdir(exist_ok=True)
    p = power_table(sim)
    p.to_csv(out / "A6_power.csv", index=False)
    driver_table(sim).to_csv(out / "A6_drivers.csv", index=False)
    realism_table(fits, sim).to_csv(out / "A6_realism.csv", index=False)
    pd.set_option("display.width", 200)
    view = p[(p["R2"] == 0.1) & (p["lines"] == 171)].pivot_table(index=["variation", "model"], columns="test",
                                                                  values="power")
    print("power, R2 = 0.1, 171 lines\n", view.round(3))
    miss = p[(p["R2"] == 0.1) & (p["lines"] == 171) & (p["test"] == "MML")][
        ["variation", "model", "mml_missed_joint_found_share", "mml_found_joint_missed_share"]]
    print(miss.round(3).to_string(index=False))
    print("FDR (max over settings) per test:", p.groupby("test")["fdr"].max().round(3).to_dict())
    print(f"-> {out}")


if __name__ == "__main__":
    main()
