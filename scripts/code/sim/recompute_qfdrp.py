"""Recompute the empirical qFDRP of finished A1 runs with equal weight per read pair.

The A1 runs used CPELmHap commit 905ffea, whose qFDRP pools all shared-CpG comparisons
(qFDRP = 1 - RC). The revised definition (Scherer et al. 2020 weighting) is in
code/patches/CPELmHap_qfdrp_per_pair.patch, applied in code/CPELmHap_qfdrp. Because every
run stores the simulated reads and every test draws its permutations from a fixed seed
(seed, replicate, 4, missingness level), the patched qFDRP and its permutation test are
recomputed here exactly as a rerun with the patched code would produce them. As a check,
the same pass reproduces the stored values of all 11 empirical metrics (with the pooled
qFDRP, now the diagnostic qFDRP_pooled) and the stored qFDRP statistics and P-values.

Output per run directory: qfdrp_pair.npz (obs_values: reps x levels x 2 x m,
obs_stat and obs_p: reps x levels) and qfdrp_pair.json (checks).

Usage (from scripts/):
  python code/sim/recompute_qfdrp.py [runs_dir] [--workers 8] [--patched-src code/CPELmHap_qfdrp/src]
"""
import argparse
import hashlib
import json
import multiprocessing as mp
import os
import random
import sys
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
G = {}


def seed_stream(seed, *keys):          # identical to run_sim.py
    return int(np.random.SeedSequence([seed, *keys]).generate_state(1)[0])


def seed_globals(s):
    np.random.seed(s)
    random.seed(s)


def same(a, b, tol=1e-12):
    a, b = np.asarray(a, float), np.asarray(b, float)
    both_nan = np.isnan(a) & np.isnan(b)
    return bool(np.all(both_nan | (np.abs(a - b) <= tol)))


def one_rep(r):
    O, H, z, meta = G["O"], G["H"], G["z"], G["meta"]
    names = list(z["obs_metrics"])
    jq = names.index("qFDRP")
    L, m = len(meta["missing"]), meta["m"]
    vals = np.full((L, 2, m), np.nan)
    stat = np.full(L, np.nan)
    pval = np.full(L, np.nan)
    chk = dict(values_mismatch=0, replay_mismatch=0)
    test = H.unmat_observed_tests if meta["mode"] == "unmat" else H.mat_observed_tests
    for li in range(L):
        pooled = np.full((2, m), np.nan)
        for g in range(2):
            for s in range(m):
                k = int(z["n_reads"][r, g, s])
                x = z["xobs"][r, li, g, s, :k]
                met, diag = O.compute_region_metrics(x, include_diagnostics=True)
                vals[li, g, s] = met["qFDRP"]
                pooled[g, s] = diag["qFDRP_pooled"]
                old = [diag["qFDRP_pooled"] if n == "qFDRP" else met[n] for n in names]
                chk["values_mismatch"] += not same(old, z["obs_values"][r, li, g, s])
        stored_p = z["obs_p"][r, li, jq]
        if not np.isfinite(stored_p) and not np.all(np.isfinite(pooled)):
            continue  # the stored test was undefined for this replicate
        seed_globals(seed_stream(meta["seed"], r, 4, li))
        old_res = test(pooled[0][:, None], pooled[1][:, None], Lmax=meta["perms"], test_types=["qFDRP"])
        chk["replay_mismatch"] += not (same(old_res["qFDRP"][0], z["obs_stat"][r, li, jq])
                                       and same(old_res["qFDRP"][1], stored_p))
        seed_globals(seed_stream(meta["seed"], r, 4, li))
        new_res = test(vals[li, 0][:, None], vals[li, 1][:, None], Lmax=meta["perms"], test_types=["qFDRP"])
        stat[li], pval[li] = new_res["qFDRP"]
    return r, vals, stat, pval, chk


def process(run_dir, workers, patched_src, force):
    out_npz = run_dir / "qfdrp_pair.npz"
    meta = json.loads((run_dir / "metadata.json").read_text())
    if meta.get("status") != "complete":
        print(f"skip (not complete): {run_dir.name}")
        return None
    if out_npz.exists() and not force:
        print(f"skip (done): {run_dir.name}")
        return None
    z = dict(np.load(run_dir / "results.npz"))
    G.update(z=z, meta=meta)
    reps = z["obs_p"].shape[0]
    with mp.get_context("fork").Pool(workers) as pool:
        res = sorted(pool.map(one_rep, range(reps), chunksize=max(1, reps // (4 * workers))),
                     key=lambda t: t[0])
    vals = np.stack([t[1] for t in res])
    stat = np.stack([t[2] for t in res])
    pval = np.stack([t[3] for t in res])
    chk = {k: int(sum(t[4][k] for t in res)) for k in res[0][4]}
    np.savez_compressed(out_npz, obs_values=vals, obs_stat=stat, obs_p=pval, missing=np.array(meta["missing"]))
    rates = {}
    for li, lev in enumerate(meta["missing"]):
        v = pval[:, li]
        v = v[np.isfinite(v)]
        jq = list(z["obs_metrics"]).index("qFDRP")
        w = z["obs_p"][:, li, jq]
        w = w[np.isfinite(w)]
        rates[str(lev)] = dict(per_pair=round(float(np.mean(v <= 0.05)), 4) if len(v) else None,
                               pooled=round(float(np.mean(w <= 0.05)), 4) if len(w) else None,
                               valid=int(len(v)))
    info = dict(definition="qFDRP, equal weight per read pair sharing >= 1 CpG",
                patched_ObservedMetrics_sha256=hashlib.sha256(
                    (Path(patched_src) / "ObservedMetrics.py").read_bytes()).hexdigest(),
                reps=int(reps), checks=chk, rejection_rate_at_0_05=rates)
    (run_dir / "qfdrp_pair.json").write_text(json.dumps(info, indent=2))
    print(f"{run_dir.name}: {chk} {rates}", flush=True)
    return chk


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs_dir", nargs="?", default=str(ROOT / "results" / "A1_simulations" / "runs"))
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--patched-src", default=str(ROOT / "code" / "CPELmHap_qfdrp" / "src"))
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    sys.path.insert(0, a.patched_src)     # patched ObservedMetrics; other modules are unchanged
    import ObservedMetrics as O
    import HypothesisTesting as H
    if "qFDRP_pooled" not in O.compute_region_metrics(np.array([[1, -1], [1, 1]]), include_diagnostics=True)[1]:
        sys.exit(f"{a.patched_src} does not contain the per-pair qFDRP patch")
    G.update(O=O, H=H)
    bad = 0
    for d in sorted(Path(a.runs_dir).iterdir()):
        if (d / "metadata.json").exists():
            chk = process(d, a.workers, a.patched_src, a.force)
            bad += bool(chk and any(chk.values()))
    print(f"finished; runs with check failures: {bad}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
