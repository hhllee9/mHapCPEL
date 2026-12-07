"""Does a final local search fix the fits where est_theta_sa stops short? (A3 diagnostics)

For a random subsample of tables/optimum_check.csv (the sample of check_optimum.py) the reads are
regenerated, and the stored est_theta_sa estimate is refined by bounded Powell searches started at the
stored estimate and at the centre of the parameter box (the better result is kept), with three sets of
tolerances: scipy's defaults (d), medium (m: xtol 1e-6, ftol 1e-10) and tight (t: xtol 1e-8,
ftol 1e-12). These refinements leave the annealing loop and its random numbers unchanged. The
reference optimum is the best of all these points and of medium Powell searches from four more starts,
refined by L-BFGS-B. The replicate whose fit went to the corner of the box (repro_fail.py) is added.
Rows are written as they finish.

Usage (from scripts/, env cpel):
  python code/A3/check_polish.py results/A3_readplacement --per-run 100 --workers 32
"""
import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import csv  # noqa: E402
import importlib.util  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_optimum as C  # noqa: E402
import run_a3 as A  # noqa: E402

METAS = {}
# the fixed estimator's final local search, loaded under its own name next to run_a3's Inference module
_spec = importlib.util.spec_from_file_location(
    "Inference_fix", Path(__file__).resolve().parents[1] / "mHapCPEL_fix" / "src" / "Inference.py")
IF = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(IF)
OPTS = {"d": None, "m": dict(xtol=1e-6, ftol=1e-10, maxfev=5000), "t": dict(xtol=1e-8, ftol=1e-12, maxfev=20000)}
EXTRA = [(3, 3), (-3, 3), (3, -3), (-3, -3)]


class Counted:
    def __init__(self, f):
        self.f, self.n = f, 0

    def __call__(self, x):
        self.n += 1
        return self.f(x)


def powell(f, x0, bounds, opts):
    res = minimize(f, np.asarray(x0, float), bounds=bounds, method="Powell", options=opts)
    return res.x.copy(), float(res.fun)


def polish(f, th, bounds, opts):
    """Powell from th and from the centre; the best of th and the two results."""
    best_x, best_f = th, f(th)
    for s in (th, np.zeros(2)):
        x, v = powell(f, s, bounds, opts)
        if np.isfinite(v) and v < best_f:
            best_x, best_f = x, v
    return best_x, best_f


def task(row):
    cfg = METAS[(int(row["N"]), row["layout"])]
    ti = [tuple(t) for t in cfg["thetas"]].index((float(row["alpha"]), float(row["beta"])))
    di = cfg["depths"].index(int(row["depth"]))
    xobs = C.regenerate(cfg, ti, di, int(row["rep"]))
    n = np.array([cfg["N"]])
    f = A.create_Llkhd_weighted(n, xobs)
    bounds = [(-A.I.ETA_MAX_ABS, A.I.ETA_MAX_ABS)] * 2
    th_sa = np.array([float(row["a_sa"]), float(row["b_sa"])])
    cand = {"sa": (th_sa, f(th_sa), 0, 0.0)}
    for tag, opts in OPTS.items():
        cf = Counted(f)
        t0 = time.perf_counter()
        x, v = polish(cf, th_sa, bounds, opts)
        cand[tag] = (x, v, cf.n, time.perf_counter() - t0)
    cf = Counted(f)
    t0 = time.perf_counter()
    x = IF.polish_estimate(cf, th_sa, bounds)
    cand["f"] = (x, f(x), cf.n, time.perf_counter() - t0)
    pts = [(c[0], c[1]) for c in cand.values()]
    for s in EXTRA:
        pts.append(powell(f, s, bounds, OPTS["m"]))
    xb, fb = min(pts, key=lambda p: p[1])
    res = minimize(f, xb, bounds=bounds, method="L-BFGS-B", options=dict(ftol=1e-15, gtol=1e-10))
    if np.isfinite(res.fun) and res.fun < fb:
        xb, fb = res.x.copy(), float(res.fun)
    out = dict(N=row["N"], layout=row["layout"], alpha=row["alpha"], beta=row["beta"], depth=row["depth"],
               rep=row["rep"], reads=xobs.shape[0], f_ref=fb, a_ref=xb[0], b_ref=xb[1])
    ref = A.model_values(n, xb)
    out.update({f"{m}_ref": v for m, v in zip(A.METRICS, ref)})
    for tag, (x, v, ne, sec) in cand.items():
        mv = A.model_values(n, x)
        out.update({f"gap_{tag}": v - fb, f"dmet_{tag}": float(np.max(np.abs(np.subtract(mv, ref)))),
                    f"nfev_{tag}": ne, f"sec_{tag}": sec, f"a_{tag}": x[0], f"b_{tag}": x[1], f"MML_{tag}": mv[0]})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("root")
    ap.add_argument("--per-run", type=int, default=100)
    ap.add_argument("--workers", type=int, default=32)
    a = ap.parse_args()
    root = Path(a.root)
    allw = json.load(open(root / "windows.json"))["windows"]
    for k, v in allw.items():
        C.WINDOWS[int(k)] = v
    for d in sorted((root / "runs").iterdir()):
        if (d / "metadata.json").exists():
            meta = json.loads((d / "metadata.json").read_text())
            METAS[(meta["N"], meta["layout"])] = dict(N=meta["N"], layout=meta["layout"], thetas=meta["thetas"],
                                                      depths=meta["depths"], seed=meta["seed"])
    rows = list(csv.DictReader(open(root / "tables" / "optimum_check.csv")))
    rng = np.random.default_rng(11)
    by_run = {}
    for r in rows:
        by_run.setdefault((r["N"], r["layout"]), []).append(r)
    sample = []
    for k in sorted(by_run):
        g = by_run[k]
        sample += [g[i] for i in rng.choice(len(g), size=min(a.per_run, len(g)), replace=False)]
    # keep every replicate whose stored fit was more than 1e-3 from check_optimum's reference
    sample += [r for r in rows if float(r["gap"]) > 1e-3 and r not in sample]
    d = np.load(root / "runs" / "N10_rrbs_se100_reps200_seed20261207" / "results.npz")
    err = np.abs(d["cpel"][..., 0] - d["truth"][:, None, None, 0])
    erre = np.abs(d["emp"][..., 0] - d["truth"][:, None, None, 0])
    ti, di, r = [int(v) for v in np.argwhere((err > 0.3) & (erre < 0.1))[0]]
    th = d["theta_hat"][ti, di, r]
    cfg = METAS[(10, "rrbs_se100")]
    sample.append(dict(N="10", layout="rrbs_se100", alpha=str(cfg["thetas"][ti][0]), beta=str(cfg["thetas"][ti][1]),
                       depth=str(cfg["depths"][di]), rep=str(r), a_sa=str(th[0]), b_sa=str(th[1])))
    out = root / "tables" / "polish_check.csv"
    t0 = time.time()
    res = []
    with mp.get_context("fork").Pool(a.workers) as pool, open(out, "w", newline="") as fh:
        w = None
        for i, row in enumerate(pool.imap_unordered(task, sample, chunksize=1)):
            if w is None:
                w = csv.DictWriter(fh, fieldnames=list(row.keys()))
                w.writeheader()
            w.writerow(row)
            fh.flush()
            res.append(row)
            if (i + 1) % 200 == 0:
                print(f"{i + 1}/{len(sample)} in {time.time() - t0:.0f} s", flush=True)
    print(f"{len(res)} replicates in {time.time() - t0:.0f} s -> {out}")
    for tag in ["sa"] + list(OPTS) + ["f"]:
        g = np.array([r[f"gap_{tag}"] for r in res])
        dm = np.array([r[f"dmet_{tag}"] for r in res])
        ne = np.array([r[f"nfev_{tag}"] for r in res])
        sec = np.array([r[f"sec_{tag}"] for r in res])
        print(f"{tag}: gap > 1e-6 {int((g > 1e-6).sum())}, > 1e-3 {int((g > 1e-3).sum())}, > 0.1 {int((g > 0.1).sum())}, "
              f"max {g.max():.3g}; |metric - ref| > 1e-4 {int((dm > 1e-4).sum())}, > 1e-3 {int((dm > 1e-3).sum())}, "
              f"> 0.01 {int((dm > 0.01).sum())}, max {dm.max():.3g}; evaluations median {np.median(ne):.0f}, "
              f"max {ne.max()}; seconds median {np.median(sec):.3f}, max {sec.max():.2f}")
    for tag in ("m", "t"):
        for r in sorted(res, key=lambda r: -r[f"dmet_{tag}"])[:3]:
            print(f"  worst {tag}: dmet {r[f'dmet_{tag}']:.3g} gap {r[f'gap_{tag}']:.3g} N={r['N']} {r['layout']} "
                  f"({r['alpha']}, {r['beta']}) d={r['depth']} reads={r['reads']} {tag}=({r[f'a_{tag}']:.3f}, "
                  f"{r[f'b_{tag}']:.3f}) ref=({r['a_ref']:.3f}, {r['b_ref']:.3f}) sa=({r['a_sa']:.3f}, {r['b_sa']:.3f})")
    big = [r for r in res if r["gap_sa"] > 100]
    for r in big:
        print("  corner fit:", {k: round(r[k], 4) for k in ("gap_sa", "gap_d", "gap_m", "gap_t", "MML_sa", "MML_m",
                                                             "gap_f", "MML_ref", "MML_f", "a_f", "b_f")})
    same = sum(1 for r in res if r["a_f"] == r["a_sa"] and r["b_f"] == r["b_sa"])
    print(f"f: estimate unchanged (bit-identical) in {same}/{len(res)}")


if __name__ == "__main__":
    main()
