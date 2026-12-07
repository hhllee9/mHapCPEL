"""Unit tests auditing mHapCPEL against the corrected equations of the manuscript (A7).

Run from scripts/:  python -m pytest -q code/tests
"""
import numpy as np
import pytest

import cpel_audit_lib as A
import Inference as I
import HypothesisTesting as H
import ObservedMetrics as O

METRICS = ["MML", "PDR", "CHALM", "MCR", "NME"]


@pytest.mark.parametrize("n,alpha,beta", A.random_settings(200, seed=1))
def test_closed_forms_match_enumeration(n, alpha, beta):
    """Eqs. 19-22 as implemented (comp_mml, comp_nme, comp_pdr, comp_chalm, comp_mcr)."""
    ref = A.exact_metrics(n, alpha, beta)
    got = A.code_metrics(n, alpha, beta)
    assert abs(got["logZ"] - ref["logZ"]) < 1e-9
    for k in METRICS:
        assert abs(got[k] - ref[k]) < 1e-6, k


def test_pdr_has_factor_two():
    """alpha = beta = 0, N = 4: every pattern has probability 1/16, so PDR = 1 - 2/16."""
    assert I.comp_pdr(np.array([4]), np.array([0.0, 0.0])) == pytest.approx(0.875, abs=1e-12)


def test_identity_chalm_equals_mml_plus_mcr_population():
    for n, alpha, beta in A.random_settings(50, seed=2):
        ref = A.exact_metrics(n, alpha, beta)
        assert ref["CHALM"] == pytest.approx(ref["MML"] + ref["MCR"], abs=1e-12)
        assert ref["CHALM"] == pytest.approx(ref["PDR"] + float(A.exact_pmf(n, alpha, beta)[1][-1]), abs=1e-12)


def test_marginal_likelihood_of_partial_reads():
    """Eq. 17: each partial read contributes the sum over compatible complete states."""
    rng = np.random.default_rng(3)
    for n, alpha, beta in A.random_settings(60, seed=3):
        N = int(np.sum(n))
        for _ in range(5):
            x = A.random_partial_read(N, rng)
            assert A.code_marginal(x, n, alpha, beta) == pytest.approx(
                A.exact_marginal(x, n, alpha, beta), rel=1e-9, abs=1e-14)


def test_objective_is_minus_log_likelihood():
    """create_Llkhd returns -sum log p(x_m); minimising it maximises the likelihood (Eq. 18)."""
    rng = np.random.default_rng(4)
    n, alpha, beta = np.array([3, 2]), np.array([0.7, -0.4]), 0.6
    reads = np.array([A.random_partial_read(5, rng) for _ in range(12)])
    L = I.create_Llkhd(n, reads)(np.r_[alpha, beta])
    ref = -sum(np.log(A.exact_marginal(r, n, alpha, beta)) for r in reads)
    assert L == pytest.approx(ref, rel=1e-10)


def test_sign_symmetry_used_in_reply_to_reviewer2():
    """p(x; -alpha, beta) = p(-x; alpha, beta): NME and PDR invariant, MML -> 1 - MML."""
    for n, alpha, beta in A.random_settings(30, seed=5):
        a = A.exact_metrics(n, alpha, beta)
        b = A.exact_metrics(n, -np.asarray(alpha), beta)
        assert b["NME"] == pytest.approx(a["NME"], abs=1e-12)
        assert b["PDR"] == pytest.approx(a["PDR"], abs=1e-12)
        assert b["MML"] == pytest.approx(1 - a["MML"], abs=1e-12)
    for beta in (-1.0, 0.0, 0.5, 2.0):
        assert A.exact_metrics([4], [0.0], beta)["MML"] == pytest.approx(0.5, abs=1e-12)


@pytest.mark.parametrize("n,alpha,beta", [([4], [0.5], 0.5), ([4], [-1.0], 1.0),
                                          ([2, 3], [1.0, -0.5], -0.8)])
def test_sampler_matches_exact_distribution(n, alpha, beta):
    tv, pval = A.sampler_check(n, alpha, beta, draws=20000, seed=6)
    assert tv < 0.02
    assert pval > 1e-3


def test_empirical_metrics_match_table_s2_and_weighting_identity():
    rng = np.random.default_rng(7)
    for n, alpha, beta in A.random_settings(40, seed=7):
        reads = A.simulate_partial_reads(n, alpha, beta, T=int(rng.integers(5, 40)), rng=rng)
        got = O.compute_region_metrics(reads)
        ref = A.table_s2_metrics(reads)
        for k in ("MML", "MCR", "PDR", "CHALM"):
            assert got[k] == pytest.approx(ref[k], abs=1e-12), k
        # MML + MCR is the CpG-weighted CHALM, and differs from CHALM by Cov(N_t, I_t) / mean(N_t)
        assert got["MML"] + got["MCR"] == pytest.approx(ref["CHALM_w"], abs=1e-12)
        assert ref["CHALM_w"] - ref["CHALM"] == pytest.approx(ref["cov_term"], abs=1e-12)


def test_identity_exact_for_complete_reads():
    rng = np.random.default_rng(8)
    for n, alpha, beta in A.random_settings(40, seed=8):
        reads = A.simulate_partial_reads(n, alpha, beta, T=25, rng=rng, p_missing_end=0.0)
        got = O.compute_region_metrics(reads)
        assert got["CHALM"] == pytest.approx(got["MML"] + got["MCR"], abs=1e-12)


def test_pairwise_metrics_complete_coverage():
    """Under complete coverage the code and the S.3 formulas coincide, and RC = 1 - qFDRP."""
    rng = np.random.default_rng(9)
    for n, alpha, beta in A.random_settings(20, seed=9):
        reads = A.simulate_partial_reads(n, alpha, beta, T=20, rng=rng, p_missing_end=0.0)
        got = O.compute_region_metrics(reads)
        ref = A.pairwise_s3_metrics(reads)
        assert got["FDRP"] == pytest.approx(ref["FDRP"], abs=1e-12)
        assert got["qFDRP"] == pytest.approx(ref["qFDRP"], abs=1e-12)
        assert got["RC"] == pytest.approx(1 - got["qFDRP"], abs=1e-12)


def test_pairwise_metrics_partial_reads():
    """Partial reads: FDRP is taken over pairs sharing at least one CpG. qFDRP gives each
    such pair equal weight (patched branch, diagnostic qFDRP_pooled = 1 - RC) or pools the
    comparisons (commit 905ffea: qFDRP = 1 - RC, diagnostic qFDRP_pair)."""
    rng = np.random.default_rng(11)
    for n, alpha, beta in A.random_settings(20, seed=11):
        reads = A.simulate_partial_reads(n, alpha, beta, T=20, rng=rng, p_missing_end=0.7)
        got, diag = O.compute_region_metrics(reads, include_diagnostics=True)
        ref = A.pairwise_region_metrics(reads)
        assert got["FDRP"] == pytest.approx(ref["FDRP"], abs=1e-12, nan_ok=True)
        if "qFDRP_pooled" in diag:
            assert got["qFDRP"] == pytest.approx(ref["qFDRP_pair"], abs=1e-12, nan_ok=True)
            assert diag["qFDRP_pooled"] == pytest.approx(ref["qFDRP_pooled"], abs=1e-12, nan_ok=True)
        else:
            assert got["qFDRP"] == pytest.approx(ref["qFDRP_pooled"], abs=1e-12, nan_ok=True)
            assert diag["qFDRP_pair"] == pytest.approx(ref["qFDRP_pair"], abs=1e-12, nan_ok=True)
        assert ref["qFDRP_pooled"] == pytest.approx(1 - got["RC"], abs=1e-12, nan_ok=True)


def test_unpaired_permutation_minimum_pvalue():
    """5 vs 5: all 252 splits are enumerated; the smallest two-sided P is 2/252."""
    t1 = np.array([[1.0 + 0.1 * i, 0.3] for i in range(5)])
    t2 = np.array([[-1.0 - 0.1 * i, 0.3] for i in range(5)])
    res = H.unmat_tests(np.array([4]), t1, t2, test_types=["mml"])
    assert res["mml"][1] == pytest.approx(2 / 252)


def test_paired_permutation_minimum_pvalue():
    """6 pairs: all 64 sign flips are enumerated; the smallest two-sided P is 2/64."""
    t1 = np.array([[1.0 + 0.1 * i, 0.3] for i in range(6)])
    t2 = np.array([[-1.0, 0.3] for _ in range(6)])
    res = H.mat_tests(np.array([4]), t1, t2, test_types=["mml"])
    assert res["mml"][1] == pytest.approx(2 / 64)


def test_est_theta_sa_does_not_stop_at_the_box_corner():
    """Regression test for the early stop of hybrid_simulated_annealing (found in analysis A3).

    With this seed the annealing accepted three points and stopped at (-5, 5) (MML 0) for 20 fully
    methylated reads of 10 CpG sites, because one accepted move improved the objective by less than
    f_tol; the final local search of est_theta_sa (polish_estimate) moves the estimate to MML 1.
    """
    import random
    n = np.array([10])
    x = np.ones((20, 10))
    np.random.seed(2849134129)
    random.seed(2849134129)
    th = np.asarray(I.est_theta_sa(n, x), float)
    assert I.comp_mml(n, I.get_grad_logZ(n, th)) > 0.99


def test_polish_estimate_never_worse_and_keeps_converged_estimates():
    rng = np.random.default_rng(3)
    n = np.array([6])
    x = rng.choice([-1.0, 0.0, 1.0], size=(40, 6), p=[0.4, 0.2, 0.4])
    x[:, 0] = rng.choice([-1.0, 1.0], size=40)          # every read observes at least one CpG site
    L = I.create_Llkhd(n, x)
    bounds = [(-I.ETA_MAX_ABS, I.ETA_MAX_ABS)] * 2
    for start in (np.zeros(2), np.array([-5.0, 5.0]), np.array([4.0, -3.0])):
        th = I.polish_estimate(L, start, bounds)
        assert L(th) <= L(start)
        assert np.array_equal(I.polish_estimate(L, th, bounds), th)
