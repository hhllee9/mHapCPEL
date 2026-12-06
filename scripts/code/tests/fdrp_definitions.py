"""A7, part 3: FDRP and qFDRP under the original, the Supplementary S.3 and the mHapCPEL definitions.

FDRP and qFDRP were introduced by Scherer et al. (2020, Nucleic Acids Res 48:e46) as
per-CpG scores. The reference implementation (WSH R package, R/calculate_scores.R)
  * takes the reads covering the focal CpG c (score NA if fewer than 3; at most 40 reads,
    sampled at random),
  * keeps read pairs that overlap by at least 35 bp,
  * compares the CpGs covered by both reads inside a 50-bp window containing c,
  * scores a pair as NA when it shares fewer than 2 such CpGs; NA pairs stay in the
    denominator (sum(ret, na.rm=TRUE) / length(ret)), so they count as concordant,
  * FDRP(c) = mean over pairs of I(any shared CpG differs),
    qFDRP(c) = mean over pairs of (discordant shared CpGs / shared CpGs).
No region-level aggregate is defined; here the region value is the mean over CpGs.

The CPEL manuscript uses region-level versions:
  * S.3 as written: all T reads of the region, pair terms as above, denominator C(T, 2);
  * mHapCPEL (ObservedMetrics.py): denominator = pairs sharing at least one CpG;
    qFDRP pools all shared-CpG comparisons (Dsum / Hsum), hence qFDRP = 1 - RC exactly;
    qFDRP_pair (diagnostic) is the per-pair average over the same pairs.

Reads are drawn from the exact CPEL distribution and masked with the S.2 procedure
(nested_end_masking, the same function used by the A1 simulations). Each estimate is
compared with the model value for complete haplotypes:
  FDRP = 1 - sum_x p(x)^2,  qFDRP = (2/N) sum_n q_n (1 - q_n),  q_n = Pr[X_n = 1].
Simulated regions have no base-pair coordinates: all CpGs are taken to lie within the
50-bp window, and any two reads covering c are taken to overlap by at least 35 bp.

Usage (from scripts/):  python code/tests/fdrp_definitions.py results/A7_audit/fdrp
"""
import csv
import json
import os
import sys
from math import comb

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cpel_audit_lib as A  # noqa: E402  (also puts mHapCPEL/src on sys.path)
import ObservedMetrics as O  # noqa: E402
from Simulations_missing import nested_end_masking  # noqa: E402

SEED = 20261204
REPS = 500
T = 20
MISSING = [0, 25, 50, 75]
SETTINGS = [  # (label, n, alpha, beta): every parameter vector used in Supplementary Table S1
    ("N4 a=0.5 b=0.5", [4], [0.5], 0.5),
    ("N4 a=-0.5 b=0.5", [4], [-0.5], 0.5),
    ("N4 a=0 b=0.5", [4], [0.0], 0.5),
    ("N4 a=0 b=0", [4], [0.0], 0.0),
    ("N4 a=-1 b=1", [4], [-1.0], 1.0),
    ("N4 a=0 b=-1", [4], [0.0], -1.0),
    ("N6 a=0.5 b=0.5", [6], [0.5], 0.5),
    ("N6 a=-1 b=1", [6], [-1.0], 1.0),
    ("N5+5 a=-1,-0.5 b=1", [5, 5], [-1.0, -0.5], 1.0),
    ("N5+5 a=0,-0.5 b=-1", [5, 5], [0.0, -0.5], -1.0),
]


def model_values(n, alpha, beta):
    X, p, _ = A.exact_pmf(n, alpha, beta)
    q = p @ (X == 1)
    return dict(FDRP=float(1 - np.sum(p ** 2)), qFDRP=float(2 * np.mean(q * (1 - q))))


def definitions(x):
    """All variants for one reads x CpGs matrix (-1/0/+1)."""
    T_, N = x.shape
    obs = (x != 0).astype(np.int64)
    xi = x.astype(np.int64)
    H = obs @ obs.T                      # shared CpGs per read pair
    D = (H - xi @ xi.T) // 2             # discordant shared CpGs per read pair
    iu = np.triu_indices(T_, k=1)
    h, d = H[iu], D[iu]
    valid = h > 0
    frac = np.divide(d, h, out=np.zeros(len(h)), where=valid)
    out = {
        "S3_FDRP": np.sum(d > 0) / comb(T_, 2),
        "S3_qFDRP": frac.sum() / comb(T_, 2),
        "code_FDRP": np.sum(d[valid] > 0) / valid.sum(),
        "code_qFDRP": d.sum() / h.sum(),
        "code_qFDRP_pair": frac[valid].mean(),
    }
    # original per-CpG scores (WSH), averaged over the CpGs that receive a score
    fd_c, qf_c = [], []
    for c in range(N):
        rc = np.flatnonzero(x[:, c] != 0)
        if len(rc) < 3:
            continue
        sub = np.ix_(rc, rc)
        ju = np.triu_indices(len(rc), k=1)
        hc, dc = H[sub][ju], D[sub][ju]
        ok = hc >= 2                     # pairs sharing < 2 CpGs: NA, kept in the denominator
        fd_c.append(np.sum((dc > 0) & ok) / len(hc))
        qf_c.append(np.sum(np.divide(dc, hc, out=np.zeros(len(hc)), where=ok)) / len(hc))
    out["WSH_FDRP"] = float(np.mean(fd_c)) if fd_c else np.nan
    out["WSH_qFDRP"] = float(np.mean(qf_c)) if qf_c else np.nan
    # check against mHapCPEL itself
    ref, diag = O.compute_region_metrics(x, include_diagnostics=True)
    out["chk"] = max(abs(out["code_FDRP"] - ref["FDRP"]), abs(out["code_qFDRP"] - ref["qFDRP"]),
                     abs(out["code_qFDRP_pair"] - diag["qFDRP_pair"]), abs(out["code_qFDRP"] - (1 - ref["RC"])))
    return out


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else "results/A7_audit/fdrp"
    os.makedirs(outdir, exist_ok=True)
    defs = ["S3", "code", "code_pair", "WSH"]
    rows, max_chk = [], 0.0
    for si, (label, n, alpha, beta) in enumerate(SETTINGS):
        truth = model_values(n, alpha, beta)
        X, p, _ = A.exact_pmf(n, alpha, beta)
        vals = {lev: [] for lev in MISSING}
        for r in range(REPS):
            rng = np.random.default_rng(np.random.SeedSequence([SEED, si, r]))
            complete = X[rng.choice(len(X), size=T, p=p)].astype(np.int8)
            masked = nested_end_masking(complete, MISSING, rng)
            for li, lev in enumerate(MISSING):
                v = definitions(masked[li])
                max_chk = max(max_chk, v.pop("chk"))
                vals[lev].append(v)
        for lev in MISSING:
            for metric in ("FDRP", "qFDRP"):
                for dname in defs:
                    key = f"code_{metric}_pair" if dname == "code_pair" else f"{dname}_{metric}"
                    if key not in vals[lev][0]:
                        continue
                    est = np.array([v[key] for v in vals[lev]], float)
                    est = est[np.isfinite(est)]
                    err = est - truth[metric]
                    rows.append(dict(setting=label, missing=lev, metric=metric, definition=dname,
                                     truth=round(truth[metric], 4), mean=round(est.mean(), 4),
                                     bias=round(err.mean(), 4), sd=round(est.std(ddof=1), 4),
                                     rmse=round(float(np.sqrt(np.mean(err ** 2))), 4), n=len(est)))
        print(f"{label}: done", flush=True)
    with open(os.path.join(outdir, "fdrp_definitions.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    # compact summary: mean |bias| and mean RMSE over settings
    summ = {}
    for row in rows:
        k = (row["metric"], row["definition"], row["missing"])
        summ.setdefault(k, []).append((abs(row["bias"]), row["rmse"], row["bias"]))
    table = [dict(metric=k[0], definition=k[1], missing=k[2],
                  mean_abs_bias=round(float(np.mean([a for a, _, _ in v])), 4),
                  min_bias=round(float(np.min([b for _, _, b in v])), 4),
                  max_bias=round(float(np.max([b for _, _, b in v])), 4),
                  mean_rmse=round(float(np.mean([e for _, e, _ in v])), 4))
             for k, v in sorted(summ.items())]
    with open(os.path.join(outdir, "fdrp_definitions_summary.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0]), delimiter="\t")
        w.writeheader()
        w.writerows(table)
    meta = dict(seed=SEED, reps=REPS, reads=T, missing=MISSING, settings=[s[0] for s in SETTINGS],
                max_abs_diff_vs_mHapCPEL=max_chk)
    with open(os.path.join(outdir, "fdrp_definitions.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    print(json.dumps(meta))
    for t in table:
        print("\t".join(str(v) for v in t.values()))


if __name__ == "__main__":
    main()
