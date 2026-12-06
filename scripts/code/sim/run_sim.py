"""Seeded, parallel Monte Carlo simulations for the CPEL differential tests (analysis A1).

One run = one simulation setting (design, sample size, CpG layout, two parameter
vectors, read depth, optional missingness levels) replicated `--reps` times.
Every replicate uses its own random streams derived from (seed, replicate, stage),
so results do not depend on the number of worker processes.

For each replicate and each missingness level the script
  1. simulates reads for 2 x m samples with the CPELmHap sampler (gen_xobs),
  2. optionally trims read ends (nested end masking, as in Supplementary S.2),
  3. fits CPEL to every sample with est_theta_sa (the estimator used in the paper),
  4. runs the model-based permutation tests (unmat_tests / mat_tests),
  5. computes the 11 empirical read-level metrics and runs the same permutation
     tests on them (unmat_observed_tests / mat_observed_tests).

Examples (from scripts/):
  python code/sim/run_sim.py --mode unmat --m 5 --n 4 --theta1 0.5,0.5 --theta2 -0.5,0.5
  python code/sim/run_sim.py --mode mat --m 6 --n 4 --theta1=-1,1 --theta2 0,-1 \
         --reads 20 --missing 0,25,50,75
"""
import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import platform  # noqa: E402
import random  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import scipy  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]          # scripts/
CPEL_SRC = ROOT / "code" / "CPELmHap" / "src"
sys.path.insert(0, str(CPEL_SRC))

import Inference as I  # noqa: E402
import HypothesisTesting as H  # noqa: E402
import ObservedMetrics as O  # noqa: E402
from Simulations import gen_xobs  # noqa: E402
from Simulations_missing import nested_end_masking  # noqa: E402

MODEL_METRICS = ["MML", "NME", "PDR", "CHALM", "MCR", "PDM"]   # PDM = CpelTdm T_PDM (unpaired only)
OBS_METRICS = list(O.METRIC_NAMES)                                # 11 empirical metrics


def seed_stream(seed, *keys):
    return int(np.random.SeedSequence([seed, *keys]).generate_state(1)[0])


def seed_globals(s):
    np.random.seed(s)
    random.seed(s)


def model_values(n, theta):
    g = I.get_grad_logZ(n, theta)
    return [I.comp_mml(n, g), I.comp_nme(n, theta, g), I.comp_pdr(n, theta),
            I.comp_chalm(n, theta), I.comp_mcr(n, theta, g)]


def run_replicate(task):
    """Simulate, fit and test one replicate at every missingness level."""
    cfg, r = task
    n = np.asarray(cfg["n"], int)
    N, m, levels = int(n.sum()), cfg["m"], cfg["missing"]
    L = len(levels)
    max_reads = cfg["reads"] or cfg["reads_max"]
    out = dict(
        n_reads=np.zeros((2, m), np.int16),
        xobs=np.zeros((L, 2, m, max_reads, N), np.int8),
        theta_hat=np.full((L, 2, m, len(n) + 1), np.nan),
        model_values=np.full((L, 2, m, 5), np.nan),
        obs_values=np.full((L, 2, m, len(OBS_METRICS)), np.nan),
        model_stat=np.full((L, len(MODEL_METRICS)), np.nan),
        model_p=np.full((L, len(MODEL_METRICS)), np.nan),
        obs_stat=np.full((L, len(OBS_METRICS)), np.nan),
        obs_p=np.full((L, len(OBS_METRICS)), np.nan),
        errors=[],
    )
    try:
        # 1. reads
        seed_globals(seed_stream(cfg["seed"], r, 0))
        complete = []
        for g, theta in enumerate((cfg["theta1"], cfg["theta2"])):
            for s in range(m):
                k = cfg["reads"] or int(np.random.randint(cfg["reads_min"], cfg["reads_max"] + 1))
                complete.append(gen_xobs(n, np.asarray(theta, float), reads=k))
                out["n_reads"][g, s] = k
        # 2. masking (only with a fixed number of reads, as in Supplementary S.2)
        if levels == [0]:
            masked = [complete]
        else:
            arr = np.stack(complete).reshape(2, m, cfg["reads"], N)
            mk = nested_end_masking(arr, levels, np.random.default_rng(seed_stream(cfg["seed"], r, 1)))
            masked = [[mk[li, g, s] for g in range(2) for s in range(m)] for li in range(L)]
        for li in range(L):
            for idx, x in enumerate(masked[li]):
                g, s = divmod(idx, m)
                out["xobs"][li, g, s, :len(x)] = x
                # 3. fit
                try:
                    seed_globals(seed_stream(cfg["seed"], r, 2, li, g, s))
                    th = np.asarray(I.est_theta_sa(n, np.asarray(x, float)), float)
                    if not np.all(np.isfinite(th)):
                        raise ValueError("non-finite estimate")
                    out["theta_hat"][li, g, s] = th
                    out["model_values"][li, g, s] = model_values(n, th)
                except Exception as exc:  # keep NaN, do not replace samples
                    out["errors"].append(f"rep{r} level{levels[li]} fit g{g} s{s}: {exc!r}")
                # 5a. empirical metrics
                vals = O.compute_region_metrics(np.asarray(x))
                out["obs_values"][li, g, s] = [vals[k] for k in OBS_METRICS]
            th1, th2 = out["theta_hat"][li, 0], out["theta_hat"][li, 1]
            # 4. model-based tests
            if np.all(np.isfinite(th1)) and np.all(np.isfinite(th2)):
                seed_globals(seed_stream(cfg["seed"], r, 3, li))
                if cfg["mode"] == "unmat":
                    res = H.unmat_tests(n, th1, th2, Lmax=cfg["perms"],
                                        test_types=[k.lower() for k in MODEL_METRICS])
                else:
                    res = H.mat_tests(n, th1, th2, Lmax=cfg["perms"],
                                      test_types=[k.lower() for k in MODEL_METRICS if k != "PDM"])
                for j, k in enumerate(MODEL_METRICS):
                    if k.lower() in res:
                        out["model_stat"][li, j], out["model_p"][li, j] = res[k.lower()]
            # 5b. empirical tests (a NaN in any sample makes that metric NaN)
            seed_globals(seed_stream(cfg["seed"], r, 4, li))
            test = H.unmat_observed_tests if cfg["mode"] == "unmat" else H.mat_observed_tests
            ores = test(out["obs_values"][li, 0], out["obs_values"][li, 1], Lmax=cfg["perms"],
                        test_types=OBS_METRICS)
            for j, k in enumerate(OBS_METRICS):
                out["obs_stat"][li, j], out["obs_p"][li, j] = ores[k]
    except Exception:
        out["errors"].append(f"rep{r}: " + traceback.format_exc(limit=3))
    return r, out


def setting_tag(cfg):
    fmt = lambda v: "_".join(f"{float(x):g}" for x in v)
    depth = (f"reads{cfg['reads']}" if cfg["reads"] else f"reads{cfg['reads_min']}-{cfg['reads_max']}")
    miss = "" if cfg["missing"] == [0] else "_miss" + "-".join(map(str, cfg["missing"]))
    return (f"{cfg['mode']}_m{cfg['m']}_n{'-'.join(map(str, cfg['n']))}_t1_{fmt(cfg['theta1'])}"
            f"_t2_{fmt(cfg['theta2'])}_{depth}{miss}_seed{cfg['seed']}")


def save(outdir, cfg, results, status, t0):
    keys = [k for k in results[0] if k != "errors"]
    arrays = {k: np.stack([res[k] for res in results]) for k in keys}
    arrays.update(missing=np.array(cfg["missing"]), model_metrics=np.array(MODEL_METRICS),
                  obs_metrics=np.array(OBS_METRICS))
    tmp = outdir / "results.tmp.npz"
    np.savez_compressed(tmp, **arrays)
    tmp.replace(outdir / "results.npz")
    meta = dict(cfg, status=status, completed_reps=len(results),
                elapsed_seconds=round(time.time() - t0, 1),
                errors=[e for res in results for e in res["errors"]])
    (outdir / "metadata.json").write_text(json.dumps(meta, indent=2))
    # summary: rejection rate at P <= 0.05 per level and metric
    rows = ["missing_percent,family,metric,valid,rejected,rejection_rate,mcse"]
    for fam, pk, names in (("model", "model_p", MODEL_METRICS), ("empirical", "obs_p", OBS_METRICS)):
        P = arrays[pk]
        for li, lev in enumerate(cfg["missing"]):
            for j, name in enumerate(names):
                v = P[:, li, j]
                v = v[np.isfinite(v)]
                if len(v) == 0:
                    continue
                rate = float(np.mean(v <= 0.05))
                rows.append(f"{lev},{fam},{name},{len(v)},{int(np.sum(v <= 0.05))},{rate:.4f},"
                            f"{np.sqrt(rate * (1 - rate) / len(v)):.4f}")
    (outdir / "summary.csv").write_text("\n".join(rows) + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=["unmat", "mat"], required=True)
    ap.add_argument("--m", type=int, required=True, help="samples per group (unmat) or pairs (mat)")
    ap.add_argument("--n", required=True, help="CpGs per subregion, e.g. 4 or 5,5")
    ap.add_argument("--theta1", required=True, help="alpha_1[,alpha_2...],beta")
    ap.add_argument("--theta2", required=True)
    ap.add_argument("--reps", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261204)
    ap.add_argument("--reads", type=int, default=0, help="fixed reads per sample (required with --missing)")
    ap.add_argument("--reads-range", default="10,30", help="reads per sample drawn uniformly (inclusive)")
    ap.add_argument("--missing", default="0", help="missingness levels in percent, e.g. 0,25,50,75")
    ap.add_argument("--perms", type=int, default=1000, help="permutation budget (exact if fewer)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--outdir", default=str(ROOT / "results" / "A1_simulations" / "runs"))
    ap.add_argument("--checkpoint", type=int, default=100)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()

    n = [int(v) for v in a.n.split(",")]
    t1 = [float(v) for v in a.theta1.split(",")]
    t2 = [float(v) for v in a.theta2.split(",")]
    lo, hi = (int(v) for v in a.reads_range.split(","))
    missing = [int(v) for v in a.missing.split(",")]
    if len(t1) != len(n) + 1 or len(t2) != len(n) + 1:
        ap.error("theta must have one alpha per subregion plus beta")
    if missing != [0] and not a.reads:
        ap.error("--missing requires a fixed --reads")
    cfg = dict(mode=a.mode, m=a.m, n=n, theta1=t1, theta2=t2, reps=a.reps, seed=a.seed,
               reads=a.reads, reads_min=lo, reads_max=hi, missing=missing, perms=a.perms,
               workers=a.workers, python=platform.python_version(), numpy=np.__version__,
               scipy=scipy.__version__, host=platform.node(),
               cpelmhap_commit=(ROOT / "code" / "CPELMHAP_COMMIT").read_text().strip(),
               sources_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                               [Path(__file__)] + [CPEL_SRC / f for f in
                                ("Inference.py", "HypothesisTesting.py", "ObservedMetrics.py",
                                 "Simulations.py", "Simulations_missing.py")]})
    outdir = Path(a.outdir) / setting_tag(cfg)
    if (outdir / "results.npz").exists() and not a.force:
        meta = json.loads((outdir / "metadata.json").read_text())
        if meta.get("status") == "complete":
            print(f"skip (complete): {outdir}")
            return
    outdir.mkdir(parents=True, exist_ok=True)
    print(f"{setting_tag(cfg)}: {a.reps} replicates on {a.workers} workers -> {outdir}", flush=True)
    t0 = time.time()
    results = []
    with mp.get_context("fork").Pool(a.workers) as pool:
        for r, res in pool.imap(run_replicate, ((cfg, r) for r in range(a.reps)), chunksize=1):
            results.append(res)
            if len(results) % a.checkpoint == 0 and len(results) < a.reps:
                save(outdir, cfg, results, "running", t0)
                print(f"  {len(results)}/{a.reps} done, {time.time() - t0:.0f} s", flush=True)
    save(outdir, cfg, results, "complete", t0)
    print(f"done in {time.time() - t0:.0f} s; errors: "
          f"{sum(len(x['errors']) for x in results)}", flush=True)


if __name__ == "__main__":
    main()
