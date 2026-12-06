"""Write the A7 implementation-audit report (numbers quoted in the response letter).

Usage (from scripts/):  python code/tests/make_audit_report.py results/A7_audit
"""
import json
import os
import platform
import random
import subprocess
import sys
import time

import numpy as np
import scipy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cpel_audit_lib as A  # noqa: E402  (sets the mHapCPEL path)
import Inference as I  # noqa: E402
import ObservedMetrics as O  # noqa: E402
import Simulations as S  # noqa: E402

METRICS = ["MML", "PDR", "CHALM", "MCR", "NME"]


def closed_form_errors(k=200):
    worst = {m: 0.0 for m in METRICS + ["logZ"]}
    max_N = 0
    for n, alpha, beta in A.random_settings(k, seed=1):
        max_N = max(max_N, int(np.sum(n)))
        ref, got = A.exact_metrics(n, alpha, beta), A.code_metrics(n, alpha, beta)
        for m in worst:
            worst[m] = max(worst[m], abs(ref[m] - got[m]))
    return dict(settings=k, max_cpgs=max_N, max_abs_error=worst)


def marginal_errors():
    rng = np.random.default_rng(3)
    worst, count = 0.0, 0
    for n, alpha, beta in A.random_settings(60, seed=3):
        for _ in range(5):
            x = A.random_partial_read(int(np.sum(n)), rng)
            ref = A.exact_marginal(x, n, alpha, beta)
            worst = max(worst, abs(A.code_marginal(x, n, alpha, beta) - ref) / ref)
            count += 1
    return dict(reads=count, max_relative_error=worst)


def sampler():
    out = []
    for n, alpha, beta in [([4], [0.5], 0.5), ([4], [-1.0], 1.0), ([2, 3], [1.0, -0.5], -0.8)]:
        tv, p = A.sampler_check(n, alpha, beta, draws=20000, seed=6)
        out.append(dict(n=n, alpha=alpha, beta=beta, draws=20000, total_variation=tv, chisq_p=p))
    return out


def mle_recovery():
    """Fit CPEL with est_theta_sa (the estimator used in the paper) on large samples."""
    out = []
    cases = [([4], [0.5], 0.5, 0.0), ([4], [-1.0], 1.0, 0.0), ([4], [0.0], -1.0, 0.0),
             ([3, 3], [1.0, -0.5], 0.5, 0.0), ([4], [0.5], 0.5, 0.4), ([3, 3], [1.0, -0.5], 0.5, 0.4)]
    for i, (n, alpha, beta, pmiss) in enumerate(cases):
        rng = np.random.default_rng(100 + i)
        reads = A.simulate_partial_reads(n, alpha, beta, T=1000, rng=rng, p_missing_end=pmiss)
        np.random.seed(100 + i)
        random.seed(100 + i)
        t0 = time.time()
        theta_hat = I.est_theta_sa(np.asarray(n), reads.astype(float))
        L = I.create_Llkhd(np.asarray(n), reads.astype(float))
        truth = np.r_[alpha, beta]
        out.append(dict(n=n, truth=truth.tolist(), estimate=np.round(theta_hat, 4).tolist(),
                        reads=1000, fraction_reads_trimmed=pmiss,
                        max_abs_error=float(np.max(np.abs(theta_hat - truth))),
                        neg_loglik_at_estimate=float(L(theta_hat)),
                        neg_loglik_at_truth=float(L(truth)), seconds=round(time.time() - t0, 1)))
    return out


def empirical_checks():
    """Identity and pairwise-metric definitions on simulated partial reads."""
    rng = np.random.default_rng(7)
    diff_identity, diff_cov, fdrp_diff, qfdrp_diff = [], [], [], []
    for n, alpha, beta in A.random_settings(200, seed=11):
        reads = A.simulate_partial_reads(n, alpha, beta, T=30, rng=rng, p_missing_end=0.5)
        got = O.compute_region_metrics(reads)
        ref = A.table_s2_metrics(reads)
        diff_identity.append(got["MML"] + got["MCR"] - got["CHALM"])
        diff_cov.append(ref["CHALM_w"] - ref["CHALM"] - ref["cov_term"])
        s3 = A.pairwise_s3_metrics(reads)
        fdrp_diff.append(got["FDRP"] - s3["FDRP"])
        qfdrp_diff.append(got["qFDRP"] - s3["qFDRP"])
    a = lambda v: dict(mean=float(np.mean(v)), mean_abs=float(np.mean(np.abs(v))),
                       max_abs=float(np.max(np.abs(v))))
    return dict(regions=200, reads_per_region=30, fraction_reads_trimmed=0.5,
                mml_plus_mcr_minus_chalm=a(diff_identity),
                covariance_formula_residual=a(diff_cov),
                fdrp_code_minus_s3_formula=a(fdrp_diff),
                qfdrp_code_minus_s3_formula=a(qfdrp_diff))


def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    commit = open(os.path.join(os.path.dirname(A.CPEL_SRC), "..", "MHAPCPEL_COMMIT")).read().strip()
    report = dict(mhapcpel_commit=commit, python=platform.python_version(),
                  numpy=np.__version__, scipy=scipy.__version__,
                  closed_forms=closed_form_errors(), marginal_likelihood=marginal_errors(),
                  sampler=sampler(), empirical=empirical_checks(), mle=mle_recovery())
    with open(os.path.join(outdir, "A7_audit_report.json"), "w") as fh:
        json.dump(report, fh, indent=2)
    cf, ml, em = report["closed_forms"], report["marginal_likelihood"], report["empirical"]
    lines = [
        "# A7. Implementation audit of mHapCPEL",
        "",
        f"mHapCPEL commit: `{commit}`; Python {report['python']}, NumPy {report['numpy']}, SciPy {report['scipy']}.",
        "",
        "## 1. Closed-form metrics (Eqs. 19-22) versus exhaustive enumeration",
        f"{cf['settings']} random settings (1-3 subregions, up to {cf['max_cpgs']} CpGs, alpha and beta in [-3, 3]).",
        "",
        "| Quantity | Max absolute error |", "|---|---|",
    ] + [f"| {k} | {v:.2e} |" for k, v in cf["max_abs_error"].items()] + [
        "",
        "comp_pdr includes the factor 2 of Eq. 21 (check value at alpha = beta = 0, N = 4: 0.875).",
        "",
        "## 2. Likelihood of partially observed reads (Eqs. 17-18)",
        f"create_Llkhd returns the negative log-likelihood, which est_theta_sa minimises. "
        f"For {ml['reads']} random partial reads (arbitrary missing patterns), the code's read "
        f"probability matched brute-force marginalisation with max relative error {ml['max_relative_error']:.2e}.",
        "",
        "## 3. Read sampler used in all simulations (gen_x_mc)",
        "", "| n | alpha | beta | draws | total variation | chi-square P |", "|---|---|---|---|---|---|",
    ] + [f"| {s['n']} | {s['alpha']} | {s['beta']} | {s['draws']} | {s['total_variation']:.4f} | {s['chisq_p']:.3f} |"
         for s in report["sampler"]] + [
        "",
        "## 4. Parameter recovery with the estimator used in the paper (est_theta_sa)",
        "", "| n | truth | estimate | trimmed reads | max abs error | -logL(est) | -logL(truth) | s |",
        "|---|---|---|---|---|---|---|---|",
    ] + [f"| {r['n']} | {r['truth']} | {r['estimate']} | {r['fraction_reads_trimmed']} | {r['max_abs_error']:.3f} | "
         f"{r['neg_loglik_at_estimate']:.2f} | {r['neg_loglik_at_truth']:.2f} | {r['seconds']} |" for r in report["mle"]] + [
        "",
        "## 5. Empirical metrics on partial reads (ObservedMetrics.compute_region_metrics)",
        f"{em['regions']} simulated regions, {em['reads_per_region']} reads each, {int(100*em['fraction_reads_trimmed'])}% of reads trimmed at random ends.",
        "",
        f"* MML + MCR - CHALM: mean {em['mml_plus_mcr_minus_chalm']['mean']:.4f}, mean |.| {em['mml_plus_mcr_minus_chalm']['mean_abs']:.4f}, max |.| {em['mml_plus_mcr_minus_chalm']['max_abs']:.4f}.",
        f"* Residual of MML + MCR = CHALM + Cov(N_t, I_t)/mean(N_t): max |.| {em['covariance_formula_residual']['max_abs']:.1e} (exact).",
        f"* FDRP, code minus Supplementary S.3 formula: mean |.| {em['fdrp_code_minus_s3_formula']['mean_abs']:.4f}, max |.| {em['fdrp_code_minus_s3_formula']['max_abs']:.4f}.",
        f"* qFDRP, code minus Supplementary S.3 formula: mean |.| {em['qfdrp_code_minus_s3_formula']['mean_abs']:.4f}, max |.| {em['qfdrp_code_minus_s3_formula']['max_abs']:.4f}.",
        "",
        "The code computes FDRP over read pairs that share at least one CpG and pools qFDRP over all shared "
        "CpG comparisons (so qFDRP = 1 - RC); Supplementary S.3 divides by all C(T,2) read pairs and weights "
        "each pair equally. The two agree under complete coverage (unit test) but not for partial reads.",
    ]
    with open(os.path.join(outdir, "A7_audit_report.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "results/A7_audit")
