"""Scenario M (A4): model-based rejection rates and CPEL fits, old runs vs recomputed runs.

Usage (from scripts/, env cpel): python code/fix/m_compare.py results/A4_readpair/runs results/A4_readpair_fix/runs
"""
import sys
from pathlib import Path

import numpy as np

old_root, new_root = Path(sys.argv[1]), Path(sys.argv[2])
for d in sorted(old_root.iterdir()):
    if not (d / "results.npz").exists():
        continue
    zo, zn = np.load(d / "results.npz"), np.load(new_root / d.name / "results.npz")
    names = [str(v) for v in zo["model_metrics"]]
    levels = list(zo["missing"])
    print(d.name[:16])
    for li, lev in enumerate(levels):
        po, pn = zo["model_p"][:, li], zn["model_p"][:, li]
        ro = np.nanmean(po <= 0.05, axis=0)
        rn = np.nanmean(pn <= 0.05, axis=0)
        print(f"  {lev:>2}% missing: " + ", ".join(f"{k} {a:.3f}->{b:.3f}" for k, a, b in zip(names, ro, rn)))
    for tag, z in (("old", zo), ("new", zn)):
        th = z["theta_hat"][:, 0, 0]          # level 0 (complete reads), group 1 (mixture), all samples
        mv = z["model_values"][:, 0, 0]       # MML NME PDR CHALM MCR
        print(f"  {tag}: complete reads, group 1: alpha mean {th[..., 0].mean():+.4f}, "
              f"beta >= 4.99 in {np.mean(th[..., 1] >= 4.99):.3f}, beta mean {th[..., 1].mean():.3f}; "
              f"mean MML {mv[..., 0].mean():.4f} NME {mv[..., 1].mean():.4f} PDR {mv[..., 2].mean():.4f} "
              f"CHALM {mv[..., 3].mean():.4f} MCR {mv[..., 4].mean():.4f}")
        th2 = z["theta_hat"][:, 0, 1]
        mv2 = z["model_values"][:, 0, 1]
        print(f"       group 2: alpha mean {th2[..., 0].mean():+.4f}, beta mean {th2[..., 1].mean():+.4f}; "
              f"mean MML {mv2[..., 0].mean():.4f} NME {mv2[..., 1].mean():.4f} PDR {mv2[..., 2].mean():.4f} "
              f"CHALM {mv2[..., 3].mean():.4f} MCR {mv2[..., 4].mean():.4f}")
