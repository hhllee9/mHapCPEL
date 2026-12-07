"""Read placement simulation: WGBS-like versus RRBS-like reads (analysis A3).

One run = one window size N and one read layout, over a grid of CPEL parameters
(alpha, beta) and read depths, each replicated --reps times. Each replicate
  1. draws a window of N consecutive promoter CpG sites (make_windows.py),
  2. draws read placements for the layout and keeps reads covering >= 1 CpG site,
  3. draws one molecule per read from the CPEL distribution over the N sites
     (gen_xobs) and masks the CpG sites the read does not cover,
  4. computes the empirical metrics (ObservedMetrics, all reads; PDR and CHALM also
     from the reads covering >= 4 CpG sites only, as in mHapSuite),
  5. fits CPEL with the marginal likelihood and the hybrid simulated annealing of
     est_theta_sa, and computes the model-based metrics from the fit.
The truth is the region-level value of each metric under the generating parameters.

Layouts (read length L, all reads single molecules):
  wgbs_se100, wgbs_se150   random start, single-end read of L bp
  wgbs_pe150               random fragment of 200-400 bp (uniform), 150 bp from each end
  rrbs_se100               MspI fragment of 40-220 bp, read of 100 bp from either end
Depth d = expected number of reads per CpG site, averaged over the N sites.

Speed: identical reads are collapsed and weighted by their count. The objective is
the same function as create_Llkhd (checked by --check), so the fit is unchanged.

Usage (from scripts/, env cpel):
  python code/A3/run_a3.py --N 6 --layout wgbs_se100 --reps 200 --workers 32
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
CPEL_SRC = ROOT / "code" / "mHapCPEL" / "src"
sys.path.insert(0, str(CPEL_SRC))

import Inference as I  # noqa: E402
import ObservedMetrics as O  # noqa: E402
from Simulations import gen_xobs  # noqa: E402

LAYOUTS = ["wgbs_se100", "wgbs_se150", "wgbs_pe150", "rrbs_se100"]
METRICS = ["MML", "NME", "PDR", "CHALM", "MCR"]
EMP4 = ["PDR", "CHALM"]                     # empirical metrics also computed from reads with >= 4 CpG sites
K_MIN = 4
PE_FRAG = (200, 400)
PE_READ = 150


def seed_stream(seed, *keys):
    return int(np.random.SeedSequence([seed, *keys]).generate_state(1)[0])


def seed_globals(s):
    np.random.seed(s)
    random.seed(s)


def model_values(n, theta):
    g = I.get_grad_logZ(n, theta)
    return [I.comp_mml(n, g), I.comp_nme(n, theta, g), I.comp_pdr(n, theta),
            I.comp_chalm(n, theta), I.comp_mcr(n, theta, g)]


# ------------------------------------------------------------------ likelihood
def create_Llkhd_weighted(n, xobs):
    """create_Llkhd with identical reads collapsed: same objective, fewer evaluations."""
    n = np.asarray(n, int)
    xobs = np.asarray(xobs, float)
    N = xobs.shape[1]
    subid = np.repeat(np.arange(1, len(n) + 1), n)
    pats, counts = np.unique(xobs, axis=0, return_counts=True)
    segs = []
    for x in pats:
        absx = np.abs(x)
        d = absx[1:] - absx[:-1]
        zerost = np.flatnonzero(d == -1) + 1
        zeroend = np.flatnonzero(d == 1) + 1
        if x[0] == 0:
            zerost = np.insert(zerost, 0, 0)
        if x[-1] == 0:
            zeroend = np.append(zeroend, N)
        segs.append(list(zip(zerost.tolist(), zeroend.tolist())))
    n_reads = int(counts.sum())

    def Llkhd_fun(theta):
        a = theta[:-1]
        b = float(theta[-1])
        Ux = I.create_Ux(n, a, b)
        logZ = I.comp_logZ(n, a, b)
        total = 0.0
        for x, c, sg in zip(pats, counts, segs):
            aux = 0.0
            for s, e in sg:
                ap1 = a[0] if s == 0 else 2.0 * x[s - 1] * b + a[subid[s] - 1]
                ap2 = a[-1] if e == N else 2.0 * x[e] * b + a[subid[e - 1] - 1]
                b_id = subid[s:e]
                if b_id.size == 0:
                    continue
                uniq, cnt = np.unique(b_id, return_counts=True)
                aux += I.comp_log_g(cnt.astype(int), a[uniq - 1], b, ap1, ap2)
            aux += -Ux(x)
            total += c * aux
        return -total + n_reads * logZ

    return Llkhd_fun


def est_theta(n, xobs):
    """est_theta_sa with the collapsed objective (same optimizer and settings)."""
    if n.sum() == 1:
        return I.est_alpha(xobs)
    L = create_Llkhd_weighted(n, xobs)
    bounds = [(-I.ETA_MAX_ABS, I.ETA_MAX_ABS)] * (len(n) + 1)
    return I.hybrid_simulated_annealing(L, bounds, max_iter=1000, initial_temp=10, cooling_rate=0.98,
                                        local_search_interval=50, f_tol=1e-6)


# ------------------------------------------------------------------ read placement
def placement_model(window, layout):
    """Return (sampler, expected coverage per read of each CpG site) for one window.

    sampler(rng, K) -> boolean matrix (K, N): CpG sites covered by each read.
    """
    c = np.asarray(window["cpg"], int)
    c = c - c[0]
    span = int(c[-1])
    if layout.startswith("wgbs_se"):
        L = int(layout[-3:])
        lo, hi = -L + 1, span                      # all starts whose read overlaps [0, span]
        p = np.full(c.size, L / (hi - lo + 1))

        def sampler(rng, K):
            s = rng.integers(lo, hi + 1, size=K)
            return (c[None, :] >= s[:, None]) & (c[None, :] < s[:, None] + L)
        return sampler, p
    if layout == "wgbs_pe150":
        F = np.arange(PE_FRAG[0], PE_FRAG[1] + 1)
        p = np.full(c.size, np.mean(np.minimum(F, 2 * PE_READ) / (span + F)))

        def sampler(rng, K):
            f = rng.integers(PE_FRAG[0], PE_FRAG[1] + 1, size=K)
            s = rng.integers(-f + 1, span + 1)
            rel = c[None, :] - s[:, None]
            return (rel >= 0) & ((rel < PE_READ) | ((rel >= f[:, None] - PE_READ) & (rel < f[:, None])))
        return sampler, p
    if layout == "rrbs_se100":
        L = 100
        c_abs = np.asarray(window["cpg"], int)
        ends = []                                  # (start, end) of the region each read end covers
        for fs, fe in window["frags"]:
            ends.append((fs, fs + L, 0))           # top strand: C positions in [fs, fs + L)
            ends.append((fe - L, fe, 1))           # bottom strand: G (c + 1) in [fe - L, fe)
        cov = np.array([((c_abs + sh) >= a) & ((c_abs + sh) < b) for a, b, sh in ends])
        p = cov.mean(axis=0)
        assert np.all(p > 0), "window has an RRBS-unobservable CpG site"

        def sampler(rng, K):
            return cov[rng.integers(0, len(ends), size=K)]
        return sampler, p
    raise ValueError(layout)


# ------------------------------------------------------------------ one replicate
def run_task(task):
    cfg, ti, di, r = task
    N = cfg["N"]
    n = np.array([N])
    theta = np.array(cfg["thetas"][ti], float)
    depth = cfg["depths"][di]
    keys = (cfg["N"], LAYOUTS.index(cfg["layout"]), ti, depth, r)
    out = dict(ti=ti, di=di, r=r, err="")
    try:
        rng = np.random.default_rng(seed_stream(cfg["seed"], *keys, 0))
        w = cfg["windows"][int(rng.integers(len(cfg["windows"])))]
        sampler, p = placement_model(w, cfg["layout"])
        K = max(1, int(round(depth / p.mean())))
        cover = sampler(rng, K)
        cover = cover[cover.any(axis=1)]
        seed_globals(seed_stream(cfg["seed"], *keys, 1))
        x = gen_xobs(n, theta, reads=cover.shape[0]) if cover.shape[0] else np.zeros((0, N), int)
        xobs = np.where(cover, x, 0).astype(np.int8)
        out["window_span"] = w["cpg"][-1] - w["cpg"][0]
        out["n_reads"] = xobs.shape[0]
        nc = (xobs != 0).sum(axis=1)
        out["n_reads4"] = int((nc >= K_MIN).sum())
        out["n_complete"] = int((nc == N).sum())
        out["mean_cpg_per_read"] = float(nc.mean()) if nc.size else np.nan
        out["coverage_mean"] = float((xobs != 0).sum(axis=0).mean())
        emp = np.full(len(METRICS), np.nan)
        emp4 = np.full(len(EMP4), np.nan)
        if xobs.shape[0]:
            m = O.compute_region_metrics(xobs)
            emp = np.array([m[k] for k in METRICS])
            if out["n_reads4"]:
                m4 = O.compute_region_metrics(xobs[nc >= K_MIN])
                emp4 = np.array([m4[k] for k in EMP4])
        out["emp"], out["emp4"] = emp, emp4
        seed_globals(seed_stream(cfg["seed"], *keys, 2))
        t0 = time.time()
        th = np.asarray(est_theta(n, xobs.astype(float)), float)
        out["fit_seconds"] = time.time() - t0
        out["theta_hat"] = th
        out["cpel"] = np.array(model_values(n, th))
    except Exception:  # noqa: BLE001
        out["err"] = traceback.format_exc()
    return out


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check_likelihood(seed=1):
    """The collapsed objective equals create_Llkhd on simulated partial reads."""
    rng = np.random.default_rng(seed)
    worst = 0.0
    for N in (6, 10):
        n = np.array([N])
        for _ in range(20):
            th = rng.uniform(-2, 2, 2)
            seed_globals(int(rng.integers(1 << 30)))
            x = gen_xobs(n, th, reads=40)
            mask = rng.random(x.shape) < 0.6
            xo = np.where(mask, x, 0).astype(float)
            xo = xo[(xo != 0).any(axis=1)]
            f0, f1 = I.create_Llkhd(n, xo), create_Llkhd_weighted(n, xo)
            for _ in range(5):
                t = rng.uniform(-5, 5, 2)
                worst = max(worst, abs(f0(t) - f1(t)) / max(1.0, abs(f0(t))))
    return worst


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--N", type=int, required=True)
    ap.add_argument("--layout", choices=LAYOUTS, required=True)
    ap.add_argument("--alphas", default="-1,0,1")
    ap.add_argument("--betas", default="0,0.5,1")
    ap.add_argument("--depths", default="5,10,20,40")
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261207)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--windows", default=str(ROOT / "results" / "A3_readplacement" / "windows.json"))
    ap.add_argument("--outdir", default=str(ROOT / "results" / "A3_readplacement" / "runs"))
    ap.add_argument("--check", action="store_true", help="only compare the collapsed and original likelihoods")
    a = ap.parse_args()

    if a.check:
        print(f"max relative difference of the objectives: {check_likelihood():.3e}")
        return

    alphas = [float(v) for v in a.alphas.split(",")]
    betas = [float(v) for v in a.betas.split(",")]
    thetas = [(al, be) for al in alphas for be in betas]
    depths = [int(v) for v in a.depths.split(",")]
    with open(a.windows) as fh:
        windows = json.load(fh)["windows"][str(a.N)]
    cfg = dict(N=a.N, layout=a.layout, thetas=thetas, depths=depths, seed=a.seed, windows=windows)
    tag = f"N{a.N}_{a.layout}_reps{a.reps}_seed{a.seed}"
    out = Path(a.outdir) / tag
    out.mkdir(parents=True, exist_ok=True)

    T, D, R = len(thetas), len(depths), a.reps
    res = dict(
        emp=np.full((T, D, R, len(METRICS)), np.nan), emp4=np.full((T, D, R, len(EMP4)), np.nan),
        cpel=np.full((T, D, R, len(METRICS)), np.nan), theta_hat=np.full((T, D, R, 2), np.nan),
        n_reads=np.zeros((T, D, R), np.int32), n_reads4=np.zeros((T, D, R), np.int32),
        n_complete=np.zeros((T, D, R), np.int32), mean_cpg_per_read=np.full((T, D, R), np.nan),
        coverage_mean=np.full((T, D, R), np.nan), window_span=np.zeros((T, D, R), np.int32),
        fit_seconds=np.full((T, D, R), np.nan),
    )
    truth = np.array([model_values(np.array([a.N]), np.array(t)) for t in thetas])
    tasks = [(cfg, ti, di, r) for ti in range(T) for di in range(D) for r in range(R)]
    errors = []
    t0 = time.time()
    with mp.get_context("fork").Pool(a.workers) as pool:
        for k, o in enumerate(pool.imap_unordered(run_task, tasks, chunksize=1), 1):
            ti, di, r = o["ti"], o["di"], o["r"]
            if o["err"]:
                errors.append(dict(ti=ti, di=di, r=r, err=o["err"]))
                continue
            for key in res:
                res[key][ti, di, r] = o[key]
            if k % 500 == 0 or k == len(tasks):
                print(f"{tag}: {k}/{len(tasks)} tasks, {time.time() - t0:.0f} s, {len(errors)} errors", flush=True)
    np.savez_compressed(out / "results.npz", truth=truth, thetas=np.array(thetas), depths=np.array(depths), **res)
    meta = dict(
        N=a.N, layout=a.layout, thetas=thetas, depths=depths, reps=R, seed=a.seed, workers=a.workers,
        metrics=METRICS, emp4_metrics=EMP4, k_min=K_MIN, n_windows=len(windows), windows=a.windows,
        python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__, host=platform.node(),
        sources_sha256={p.name: sha(p) for p in [Path(__file__), CPEL_SRC / "Inference.py",
                                                  CPEL_SRC / "ObservedMetrics.py", CPEL_SRC / "Simulations.py"]},
        elapsed_seconds=round(time.time() - t0, 1), n_errors=len(errors), errors=errors[:20],
        status="complete" if not errors else "complete_with_errors",
    )
    (out / "metadata.json").write_text(json.dumps(meta, indent=1))
    print(f"{tag}: done in {time.time() - t0:.0f} s, {len(errors)} errors")


if __name__ == "__main__":
    main()
