"""Supplementary Table S6 (analysis A3) from the summary tables.

Usage: python build_table_s6.py <tables_dir> <out.xlsx>
"""
import csv
import sys

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill

LAYOUT = {"wgbs_se100": "WGBS-like, 100 bp reads", "wgbs_se150": "WGBS-like, 150 bp reads",
          "wgbs_pe150": "WGBS-like, 2 x 150 bp pairs", "rrbs_se100": "RRBS-like, 100 bp reads"}
EST = {"empirical": "empirical, all reads", "empirical_k4": "empirical, reads with >= 4 CpG sites",
       "cpel": "CPEL (marginal likelihood)"}
ORDER = list(LAYOUT)
HEAD_FILL = PatternFill("solid", fgColor="E7E6E6")


def read(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def num(v, nd=4):
    try:
        x = float(v)
    except ValueError:
        return None
    if x != x:
        return None
    return round(x, nd)


def sheet(wb, name, header, rows, widths):
    ws = wb.create_sheet(name)
    ws.append(header)
    for c in ws[1]:
        c.font = Font(bold=True)
        c.fill = HEAD_FILL
        c.alignment = Alignment(wrap_text=True, vertical="top")
    for r in rows:
        ws.append(r)
    for i, w in enumerate(widths):
        ws.column_dimensions[openpyxl.utils.get_column_letter(i + 1)].width = w
    ws.freeze_panes = "A2"


def main():
    tdir, out = sys.argv[1], sys.argv[2]
    summ = read(f"{tdir}/summary_long.csv")
    stats = read(f"{tdir}/read_stats.csv")
    strata = read(f"{tdir}/strata.csv")
    ident = read(f"{tdir}/identity.csv")
    key = lambda r: (int(r["N"]), ORDER.index(r["layout"]), float(r["alpha"]) if "alpha" in r else 0,
                     float(r["beta"]) if "beta" in r else 0, int(r["depth"]))

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "README"
    readme = [
        "Supplementary Table S6. Empirical and CPEL-based estimates of MML, NME, PDR, CHALM and MCR with WGBS-like and RRBS-like reads (Supplementary Section S.6).",
        "",
        "Regions: windows of N = 6 or 10 consecutive CpG sites in the 18,774 promoters of Figure 3 of the main text (hg38), one per promoter, kept when every CpG site lies in an MspI fragment of 40 to 220 bp and within 100 bp of one of its ends (13,127 windows of 6 and 11,906 of 10 CpG sites). Each replicate used a window drawn at random.",
        "Read layouts: WGBS-like single-end reads of 100 or 150 bp with uniformly random start positions; WGBS-like read pairs of 2 x 150 bp from fragments of 200 to 400 bp (uniform); RRBS-like single-end reads of 100 bp starting at either end of an MspI fragment. Depth: expected number of reads per CpG site, averaged over the CpG sites of the window. Reads covering no CpG site of the window were discarded.",
        "Methylation states: each read observes one molecule drawn from the CPEL distribution of the window (one subregion, parameters alpha and beta) at the CpG sites it covers. 200 replicates per setting; random numbers from streams seeded by (20261207, N, layout, parameter vector, depth, replicate, stage).",
        "Estimators: empirical estimators of Supplementary Table S2 from all reads; empirical PDR and CHALM from the reads covering at least four CpG sites only (as in mHapSuite); CPEL fitted to all reads by maximizing the marginal likelihood (Eqs. 17 and 18 of the main text, estimator est_theta_sa of mHapCPEL: simulated annealing followed by a final local search), metrics from the fitted parameters (Eqs. 19 to 22). Region-level value: value of the metric for the generating distribution over all N CpG sites.",
        "",
        "Sheet 'Bias and RMSE': one row per window size, layout, parameter vector, depth, metric and estimator; bias = mean estimate minus region-level value; RMSE over the replicates with a defined value (the empirical NME is defined only when at least one read covers all N CpG sites; empirical PDR and CHALM from reads with >= 4 CpG sites only when there is such a read).",
        "Sheet 'Read statistics': per window size, layout and depth, averaged over the parameter vectors: reads per replicate, CpG sites per read as a fraction of N, fraction of reads covering all N CpG sites and fraction covering at least four, fraction of replicates in which every read covers all N CpG sites.",
        "Sheet 'Bias by read completeness': bias pooled over the 15 parameter vectors (root mean square of the per-vector bias), separately for the replicates in which every read covers all N CpG sites and for the other replicates; parameter vectors with fewer than 10 replicates in a group are left out of that group.",
        "Sheet 'CHALM - (MML + MCR)': mean over the replicates of CHALM - (MML + MCR) and its largest absolute value in one replicate, for the empirical estimates (all reads) and the CPEL-based estimates.",
        "",
        "Code: mHapCPEL (https://github.com/hhllee9/mHapCPEL), scripts/code/A3 (make_windows.py, run_a3.py, summarize_a3.py, strata_a3.py, figure_s6.py, check_optimum.py). The simulations were run with mHapCPEL commit 905ffea, and the CPEL fits were then updated with the corrected estimator of commit 6d8e3eb (final local search of est_theta_sa; scripts/code/fix/polish_a3.py), which gives the same fits as rerunning the simulations with that commit.",
    ]
    for line in readme:
        ws.append([line])
    ws.column_dimensions["A"].width = 160
    for row in ws.iter_rows():
        for c in row:
            c.alignment = Alignment(wrap_text=True, vertical="top")
    ws["A1"].font = Font(bold=True)

    rows = []
    for r in sorted(summ, key=lambda r: key(r) + (["MML", "NME", "PDR", "CHALM", "MCR"].index(r["metric"]),
                                                  list(EST).index(r["estimator"]))):
        rows.append([int(r["N"]), LAYOUT[r["layout"]], float(r["alpha"]), float(r["beta"]), int(r["depth"]),
                     r["metric"], EST[r["estimator"]], num(r["truth"]), num(r["mean"]), num(r["bias"]),
                     num(r["sd"]), num(r["rmse"]), int(r["n_defined"]), num(r["reads"], 1)])
    sheet(wb, "Bias and RMSE",
          ["CpG sites N", "Read layout", "alpha", "beta", "Reads per CpG site", "Metric", "Estimator",
           "Region-level value", "Mean estimate", "Bias", "SD", "RMSE", "Replicates with a defined value",
           "Reads per replicate (mean)"],
          rows, [8, 26, 7, 7, 9, 8, 34, 10, 10, 10, 10, 10, 12, 12])

    rows = [[int(r["N"]), LAYOUT[r["layout"]], int(r["depth"]), num(r["reads"], 1), num(r["cpg_per_read_frac"], 3),
             num(r["complete_read_frac"], 3), num(r["k4_read_frac"], 3), num(r["all_complete_rep_frac"], 3)]
            for r in sorted(stats, key=key)]
    sheet(wb, "Read statistics",
          ["CpG sites N", "Read layout", "Reads per CpG site", "Reads per replicate", "CpG sites per read / N",
           "Reads covering all N CpG sites", "Reads covering >= 4 CpG sites",
           "Replicates in which every read covers all N CpG sites"],
          rows, [8, 26, 9, 11, 12, 14, 14, 18])

    rows = [[int(r["N"]), LAYOUT[r["layout"]], int(r["depth"]), r["metric"], EST[r["estimator"]],
             num(r["bias_rms_all_complete"]), int(r["n_all_complete"]), num(r["bias_rms_partial"]), int(r["n_partial"])]
            for r in sorted(strata, key=lambda r: key(r) + (["PDR", "CHALM", "MCR"].index(r["metric"]),))]
    sheet(wb, "Bias by read completeness",
          ["CpG sites N", "Read layout", "Reads per CpG site", "Metric", "Estimator",
           "Pooled bias, every read complete", "Replicates", "Pooled bias, other replicates", "Replicates"],
          rows, [8, 26, 9, 8, 30, 14, 10, 14, 10])

    rows = [[int(r["N"]), LAYOUT[r["layout"]], float(r["alpha"]), float(r["beta"]), int(r["depth"]),
             EST[r["estimator"]], num(r["mean_dev"], 5), float(f"{float(r['max_abs_dev']):.3g}"), int(r["n_defined"])]
            for r in sorted(ident, key=lambda r: key(r) + (r["estimator"] != "empirical",))]
    sheet(wb, "CHALM - (MML + MCR)",
          ["CpG sites N", "Read layout", "alpha", "beta", "Reads per CpG site", "Estimator",
           "Mean of CHALM - (MML + MCR)", "Largest absolute value in one replicate", "Replicates"],
          rows, [8, 26, 7, 7, 9, 30, 14, 16, 10])
    wb.save(out)
    print(f"written {out}")


if __name__ == "__main__":
    main()
