"""Figure 1 (A to E): the five metrics over the (alpha, beta) grid of Stat_para/Statistics_Parameters.py
(N = 4 CpG sites, alpha and beta = linspace(-8, 8, 2000)), computed exactly by enumeration of the 16
states, checked against the closed forms of PDR and CHALM (Eqs. 21 and 22), and compared with the
closed-form functions of mHapCPEL that Stat_para calls: the version of the first public commit
(72e636a, 2026-07-01, the code closest to the one that drew Figure 1) and the current one (src of
6d8e3eb). The mHapCPEL functions are evaluated on every STEP-th grid point (as in Stat_para, one call
per point; MML and NME use a finite-difference gradient of log Z).

Outputs in <out>: exact_grid.npz (float32 metrics, alpha, beta), range_summary.tsv,
closed_form_check.tsv, legacy_<version>.npz (metrics of mHapCPEL on the subgrid), legacy_errors.tsv.
The two mHapCPEL versions are checkouts in code/mHapCPEL_72e636a and code/mHapCPEL_fix (see README, Setup).
Usage (from scripts/, env cpel): python code/F1/landscape.py [out_dir] [--step 5]
(--step 1, the full grid, takes about 1 h on one thread)
"""
import argparse
import importlib.util
import os
import sys
import time
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import f1lib  # noqa: E402

N = 4
GRID = np.linspace(-8, 8, 2000)
VERSIONS = {"72e636a": "code/mHapCPEL_72e636a/src/Inference.py",
            "6d8e3eb": "code/mHapCPEL_fix/src/Inference.py"}


def load_inference(tag, path):
    src_dir = os.path.dirname(os.path.abspath(path))
    sys.path.insert(0, src_dir)                     # sibling modules (functions.py) of the current src
    spec = importlib.util.spec_from_file_location(f"Inference_{tag}", path)
    mod = importlib.util.module_from_spec(spec)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        spec.loader.exec_module(mod)
    sys.path.remove(src_dir)
    return mod


def mhapcpel_metrics(inf, a, b):
    """One grid point exactly as in Stat_para/Statistics_Parameters.py."""
    n = np.array([N])
    theta = np.array([a, b])
    g = inf.get_grad_logZ(n, theta)
    return (inf.comp_mml(n, g), inf.comp_pdr(n, theta), inf.comp_chalm(n, theta),
            inf.comp_mcr(n, theta, g), inf.comp_nme(n, theta, g))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out", nargs="?", default="results/F1_landscape")
    ap.add_argument("--step", type=int, default=5)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    log = lambda *x: print(time.strftime("[%H:%M:%S]"), *x, flush=True)  # noqa: E731

    # exact values on the full grid (rows = beta, columns = alpha, as in Stat_para)
    A, B = np.meshgrid(GRID, GRID)
    ex = {k: np.empty_like(A) for k in f1lib.NAMES}
    pdr_cf, chalm_cf = np.empty_like(A), np.empty_like(A)
    for i0 in range(0, len(GRID), 200):
        sl = slice(i0, i0 + 200)
        m = f1lib.exact_metrics(A[sl], B[sl], N)
        for k in f1lib.NAMES:
            ex[k][sl] = m[k]
        pdr_cf[sl], chalm_cf[sl] = f1lib.closed_form_pdr_chalm(A[sl], B[sl], N)
    np.savez_compressed(os.path.join(args.out, "exact_grid.npz"), alpha=GRID, beta=GRID,
                        **{k: ex[k].astype(np.float32) for k in f1lib.NAMES})
    with open(os.path.join(args.out, "range_summary.tsv"), "w") as f:
        f.write("metric\tmin\tmax\talpha_at_max\tbeta_at_max\n")
        for k in f1lib.NAMES:
            j = np.unravel_index(np.argmax(ex[k]), ex[k].shape)
            f.write(f"{k}\t{ex[k].min():.6g}\t{ex[k].max():.6g}\t{A[j]:.4f}\t{B[j]:.4f}\n")
    with open(os.path.join(args.out, "closed_form_check.tsv"), "w") as f:
        f.write("metric\tmax_abs_diff_closed_form_vs_enumeration\n")
        f.write(f"PDR\t{np.abs(pdr_cf - ex['PDR']).max():.3g}\n")
        f.write(f"CHALM\t{np.abs(chalm_cf - ex['CHALM']).max():.3g}\n")
    log("exact grid done:", {k: (round(float(ex[k].min()), 4), round(float(ex[k].max()), 4)) for k in f1lib.NAMES})

    # mHapCPEL functions on the subgrid
    idx = np.arange(0, len(GRID), args.step)
    rows = []
    for tag, path in VERSIONS.items():
        inf = load_inference(tag, path)
        out = np.full((5, len(idx), len(idx)), np.nan)
        t0 = time.time()
        for jj, j in enumerate(idx):                 # beta
            for ii, i in enumerate(idx):             # alpha
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    out[:, jj, ii] = mhapcpel_metrics(inf, GRID[i], GRID[j])
            if jj % 50 == 0:
                log(f"{tag}: row {jj}/{len(idx)} ({time.time() - t0:.0f} s)")
        np.savez_compressed(os.path.join(args.out, f"legacy_{tag}.npz"), alpha=GRID[idx], beta=GRID[idx],
                            **{k: out[q] for q, k in enumerate(f1lib.NAMES)})
        for q, k in enumerate(f1lib.NAMES):
            e = out[q] - ex[k][np.ix_(idx, idx)]
            j = np.unravel_index(np.nanargmax(np.abs(e)), e.shape)
            rows.append((tag, k, np.nanmax(np.abs(e)), GRID[idx][j[1]], GRID[idx][j[0]],
                         int((np.abs(e) > 0.01).sum()), int((np.abs(e) > 0.05).sum()), e.size,
                         np.nanmin(out[q]), np.nanmax(out[q])))
        log(f"{tag} done in {time.time() - t0:.0f} s")
    with open(os.path.join(args.out, "legacy_errors.tsv"), "w") as f:
        f.write("version\tmetric\tmax_abs_error\talpha_at_max\tbeta_at_max\tn_err_gt_0.01\tn_err_gt_0.05\t"
                "n_points\tmin_value\tmax_value\n")
        for r in rows:
            f.write("\t".join([r[0], r[1], f"{r[2]:.3g}", f"{r[3]:.3f}", f"{r[4]:.3f}", str(r[5]), str(r[6]),
                               str(r[7]), f"{r[8]:.4g}", f"{r[9]:.4g}"]) + "\n")
    log("done ->", args.out)


if __name__ == "__main__":
    main()
