"""Simulations with a two-population mixture in one group (analysis A4, scenario M).

Reuses run_replicate() and save() of code/sim/run_sim.py (analysis A1) unchanged. The only
difference is the read generator: a group given as a mixture draws the number of reads from
each component binomially and then shuffles them, using the same seeded global stream as
run_sim.py, so the runs are reproducible and independent of the number of workers.
Empirical metrics use the mHapCPEL checkout with the per-pair qFDRP (code/mHapCPEL_qfdrp).

Group specification: semicolon-separated components "weight:alpha,...,beta"; a single
component without weight is a plain CPEL population.

Example (from scripts/, env cpel):
  python code/A4/run_sim_mixture.py --mode unmat --m 5 --n 4 \
      --group1 "0.5:2,1;0.5:-2,1" --group2 "0,0" --reads 20 --missing 0,25,50,75 --workers 32
"""
import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import platform  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import scipy  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "code" / "mHapCPEL_qfdrp" / "src"
sys.path.insert(0, str(SRC))
# import the patched modules first so that run_sim.py picks up these copies
import Inference  # noqa: E402,F401
import HypothesisTesting  # noqa: E402,F401
import ObservedMetrics  # noqa: E402,F401
import Simulations  # noqa: E402
import Simulations_missing  # noqa: E402,F401

sys.path.insert(0, str(ROOT / "code" / "sim"))
import run_sim as R  # noqa: E402

assert Path(R.O.__file__).resolve().parent == SRC.resolve(), R.O.__file__

MIXTURES = {}   # tuple(placeholder theta) -> list of (weight, theta)


def parse_group(text, n_sub):
    comps = []
    for part in text.split(";"):
        w, _, th = part.rpartition(":")
        theta = [float(v) for v in th.split(",")]
        if len(theta) != n_sub + 1:
            raise ValueError(f"need {n_sub} alpha values and one beta: {part}")
        comps.append((float(w) if w else 1.0, theta))
    total = sum(w for w, _ in comps)
    if abs(total - 1) > 1e-9:
        raise ValueError(f"weights must sum to 1: {text}")
    return comps


def gen_reads(n, theta, reads):
    """Drop-in replacement for gen_xobs: plain CPEL, or a mixture registered in MIXTURES."""
    comps = MIXTURES.get(tuple(np.round(np.asarray(theta, float), 9)))
    if comps is None:
        return Simulations.gen_xobs(n, theta, reads=reads)
    w = np.array([c[0] for c in comps])
    counts = np.random.multinomial(reads, w)
    parts = [Simulations.gen_xobs(n, np.asarray(th, float), reads=int(k)) for (_, th), k in zip(comps, counts) if k]
    x = np.concatenate(parts, axis=0)
    return x[np.random.permutation(len(x))]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=["unmat", "mat"], required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--n", required=True)
    ap.add_argument("--group1", required=True)
    ap.add_argument("--group2", required=True)
    ap.add_argument("--reps", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261207)
    ap.add_argument("--reads", type=int, required=True)
    ap.add_argument("--missing", default="0")
    ap.add_argument("--perms", type=int, default=1000)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--outdir", default=str(ROOT / "results" / "A4_readpair" / "runs"))
    ap.add_argument("--tag", default="")
    ap.add_argument("--checkpoint", type=int, default=100)
    a = ap.parse_args()

    n = [int(v) for v in a.n.split(",")]
    groups = [parse_group(a.group1, len(n)), parse_group(a.group2, len(n))]
    thetas = []
    for gi, comps in enumerate(groups):
        if len(comps) == 1:
            thetas.append(comps[0][1])
        else:   # unique placeholder theta that never occurs as a real parameter
            ph = [1000.0 + gi] * (len(n) + 1)
            MIXTURES[tuple(np.round(ph, 9))] = comps
            thetas.append(ph)
    R.gen_xobs = gen_reads          # looked up at call time inside run_sim.run_replicate
    missing = [int(v) for v in a.missing.split(",")]
    cfg = dict(mode=a.mode, m=a.m, n=n, theta1=thetas[0], theta2=thetas[1], reps=a.reps, seed=a.seed,
               reads=a.reads, reads_min=a.reads, reads_max=a.reads, missing=missing, perms=a.perms,
               workers=a.workers, group1=a.group1, group2=a.group2,
               python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
               host=platform.node(),
               sources_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                               [Path(__file__), Path(R.__file__)] + [SRC / f for f in
                                ("Inference.py", "HypothesisTesting.py", "ObservedMetrics.py",
                                 "Simulations.py", "Simulations_missing.py")]})
    tag = a.tag or (f"{a.mode}_m{a.m}_n{'-'.join(map(str, n))}_g1_{a.group1}_g2_{a.group2}"
                    f"_reads{a.reads}_miss{'-'.join(map(str, missing))}_seed{a.seed}")
    tag = tag.replace(";", "+").replace(":", "x").replace(",", "_")
    outdir = Path(a.outdir) / tag
    outdir.mkdir(parents=True, exist_ok=True)
    print(f"{tag}: {a.reps} replicates on {a.workers} workers -> {outdir}", flush=True)
    t0 = time.time()
    results = []
    with mp.get_context("fork").Pool(a.workers) as pool:
        for r, res in pool.imap(R.run_replicate, ((cfg, r) for r in range(a.reps)), chunksize=1):
            results.append(res)
            if len(results) % a.checkpoint == 0 and len(results) < a.reps:
                R.save(outdir, cfg, results, "running", t0)
                print(f"  {len(results)}/{a.reps} done, {time.time() - t0:.0f} s", flush=True)
    R.save(outdir, cfg, results, "complete", t0)
    print(f"done in {time.time() - t0:.0f} s; errors: {sum(len(x['errors']) for x in results)}", flush=True)


if __name__ == "__main__":
    main()
