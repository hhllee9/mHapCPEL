"""Supplementary Table S7 (analysis A6) from the summary tables of summarize_a6.py and, when present, the
results of cpel_tests.py (<res>/cpel), figure_s7_2.py (<res>/cpel/A6_power_diff.csv) and misspec_check.py
(<res>/misspec).

Usage (env with openpyxl): python build_table_s7.py <results/A6_expression> <out.xlsx>
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill

HEAD_FILL = PatternFill("solid", fgColor="E7E6E6")
VAR = {"alpha": "alpha varies, beta fixed", "beta": "beta varies, alpha fixed", "both": "alpha and beta as fitted"}
MODEL = {"M1": "M1, driven by MML", "M2": "M2, driven by CHALM", "M3": "M3, driven by MCR"}
TEST = {"MML": "MML", "MCR": "MCR", "S": "MML + MCR", "CHALM": "CHALM (reads with >= 4 CpG sites)",
        "MML+MCR": "MML and MCR jointly (F test)", "MML_cpel": "MML, CPEL-based", "MCR_cpel": "MCR, CPEL-based",
        "CHALM_cpel": "CHALM, CPEL-based", "MML+MCR_cpel": "MML and MCR jointly, CPEL-based (F test)",
        "oracle": "true driver (oracle)"}
GEN = {"cpel": "CPEL (fitted alpha and beta)", "markov": "Markov chain (site-specific levels)",
       "mixture": "two-population mixture"}
SUBSET = {"all": "all pairs", "intermediate": "region-level MML 0.05 to 0.95"}


def read(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def num(v, nd=4):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return None if x != x else round(x, nd)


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
    res, out = Path(sys.argv[1]), sys.argv[2]
    cpel = res / "cpel" / "A6_power_cpel.csv"
    has_cpel = cpel.exists()
    power = read(cpel if has_cpel else res / "tables" / "A6_power.csv")
    has_mis = (res / "misspec" / "summary.csv").exists()
    drivers = read(res / "tables" / "A6_drivers.csv")
    realism = read(res / "tables" / "A6_realism.csv")
    info = json.loads((res / "sim" / "run_info.json").read_text())
    f = np.load(res / "fits_N10.npz")
    fitted = np.isfinite(f["theta"][..., 0])
    G = int(fitted.any(1).sum())
    lines_per_window = np.median(fitted.sum(1))
    n_fits = int(fitted.sum())
    reps = max(int(r["reps"]) for r in power)

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "README"
    readme = [
        "Supplementary Table S7. Detection of promoter methylation and expression associations by tests based on MML, MCR, MML + MCR, CHALM and MML and MCR jointly" + (", empirical and CPEL-based," if has_cpel else "") + " in data simulated from the CCLE lung cancer cell lines" + (", and accuracy of the empirical and CPEL-based metrics when the reads come from other distributions" if has_mis else "") + " (Supplementary Section S.7).",
        "",
        f"Windows: {G:,} windows of 10 consecutive CpG sites, one in each of {G:,} GREATv4 promoters (TSS +/- 1 kb, hg19) drawn at random from the 7,644 autosomal single-promoter genes whose promoter had nReads >= 20 and K4plus >= 10 in at least 150 of the 171 lines (mHapSuite output of Figure 4). In each promoter the window was chosen from read coverage only: among the windows with at least 10 reads covering >= 4 of their CpG sites in at least 150 lines, the one covered by the most reads.",
        f"CPEL fits: one alpha and one beta per window and cell line, fitted to the CCLE reads by maximum marginal likelihood (estimator est_theta_sa of mHapCPEL 6d8e3eb) in every line with at least 10 reads covering >= 4 window CpG sites ({n_fits:,} fits; median {lines_per_window:.0f} lines per window).",
        "Scenarios: 'alpha and beta as fitted' uses the fitted parameters; 'alpha varies, beta fixed' and 'beta varies, alpha fixed' hold one parameter at its median over the informative lines of the window (lines with both methylated and unmethylated calls and a fit inside the box |alpha|, |beta| < 5).",
        "Reads: each line keeps its real coverage of the window (number of reads and the CpG sites each covers); the states of each read are those of a molecule drawn from the CPEL distribution of the window, restricted to the CpG sites the read covers. Empirical metrics as in the main text: MML and MCR from all reads (CpG-weighted), MML + MCR, CHALM from the reads covering at least four CpG sites.",
        f"Expression: in each replicate 10% of the windows are associated genes, with expression y = -sqrt(R2) z(d) + sqrt(1 - R2) e across the lines, where d is the region-level value of the driver (MML in model M1, CHALM in M2, MCR in M3) under the parameters of the line, z standardizes it across the lines and e is standard normal; the other windows are null genes (y = e). R2 = 0.05, 0.1 or 0.2; all 171 lines or random subsets of 100 or 50. {reps} replicates per setting; random numbers seeded by ({info['seed']}, scenario, replicate, stage).",
        "Tests: per gene, two-sided Pearson correlation of y with each empirical metric, F test of MML and MCR jointly (y ~ MML + MCR), and the correlation with the true driver (oracle, the best any metric could do); Benjamini-Hochberg over all genes at 5% FDR, per test.",
    ]
    if has_cpel:
        readme.append("CPEL-based tests: in every scenario and replicate the simulated reads of every window and line were fitted again with the same estimator (18,836,100 fits), and the CPEL-based MML, MCR and CHALM are the region-level values of the fitted distribution; the reads and the expression values are those of the empirical tests, so the two are paired. Tests as for the empirical metrics: Pearson correlation with each CPEL-based metric, and F test of the CPEL-based MML and MCR jointly.")
    if has_mis:
        readme.append("Misspecification check: 200 random windows; every fitted line keeps its CCLE coverage, and the read states are drawn from (i) CPEL with the fitted alpha and beta, (ii) a first-order Markov chain with the site-specific methylation levels of the line (methylated fraction of each CpG site in the CCLE reads, shrunk to the line MML with 2 pseudo-reads, within [0.001, 0.999]) and one adjacent-site correlation per window estimated from the CCLE reads of the lines with MML 0.05 to 0.95, or (iii) a mixture of a methylated (0.95 per site) and an unmethylated (0.002) population with independent sites, mixed to give the line's CCLE MML. The region-level metrics are computed exactly from the generating distribution; the reads are fitted with the same estimator, and the CPEL-based metrics are those of the fitted distribution.")
    readme += [
        "",
        "Sheet 'Power': per scenario, expression model, R2, number of lines and test: associated genes (summed over replicates), power (detected / associated) with its Monte Carlo SE over replicates, FDR (null genes among the rejected, pooled over replicates; it is high where almost nothing is rejected), the false positive rate of null genes at nominal P <= 0.05, and, in the rows of the MML test, the share of associated genes that MML missed and MML and MCR jointly detected, and the reverse" + (" (in the rows of the CPEL-based MML test, the same for the CPEL-based MML and joint tests)." if has_cpel else "."),
        "Sheet 'Driver variation': per scenario, median over windows of the across-line mean and SD of the region-level MML, CHALM and MCR, and of the across-line correlations between them.",
        "Sheet 'Realism': empirical metrics of the simulated reads (scenario 'alpha and beta as fitted', first replicate) against those of the CCLE reads, over all fitted window-line pairs.",
    ]
    if has_cpel:
        readme.append("Sheet 'CPEL minus empirical': per scenario, expression model, R2, number of lines and metric: power of the empirical and of the CPEL-based test, their difference and its SE from the paired differences over the 20 replicates.")
    if has_mis:
        readme.append("Sheets 'Misspecification' and 'Misspecification realism': per generator, metric and estimator (empirical or CPEL-based), over all window-line pairs and over the pairs with a region-level MML of 0.05 to 0.95: bias (mean of estimate minus true value), mean absolute error, correlation with the true value over all pairs, median over windows of the across-line correlation with the true value (windows with at least 10 lines and a true value that varies), and median over windows of the across-line SD of the true value and of the error; and the empirical metrics of the simulated reads against those of the CCLE reads.")
    code = ["extract_windows.py", "fit_windows.py", "simulate.py", "summarize_a6.py", "figure_s7.py", "build_table_s7.py"]
    code += ["cpel_tests.py", "figure_s7_2.py"] if has_cpel else []
    code += ["misspec_check.py"] if has_mis else []
    readme += ["", f"Code: mHapCPEL (https://github.com/hhllee9/mHapCPEL), scripts/code/A6 ({', '.join(code)}), with mHapCPEL commit 6d8e3eb."]
    for line in readme:
        ws.append([line])
    ws.column_dimensions["A"].width = 160
    for row in ws.iter_rows():
        for c in row:
            c.alignment = Alignment(wrap_text=True, vertical="top")
    ws["A1"].font = Font(bold=True)

    order = lambda r: (list(VAR).index(r["variation"]), r["model"], float(r["R2"]), int(r["lines"]), list(TEST).index(r["test"]))
    rows = []
    for r in sorted(power, key=order):
        is_mml = r["test"] in ("MML", "MML_cpel")
        rows.append([VAR[r["variation"]], MODEL[r["model"]], float(r["R2"]), int(r["lines"]), TEST[r["test"]],
                     int(r["n_assoc"]), num(r["power"], 3), num(r["power_se"], 3), num(r["fdr"], 3),
                     num(r["fpr_nominal"], 4), num(r["mml_missed_joint_found_share"], 3) if is_mml else None,
                     num(r["mml_found_joint_missed_share"], 3) if is_mml else None])
    sheet(wb, "Power", ["Scenario", "Expression model", "R2", "Cell lines", "Test", "Associated genes",
                        "Power at 5% FDR", "SE", "FDR", "False positive rate of null genes at P <= 0.05",
                        "Missed by MML, detected by MML and MCR jointly", "Detected by MML, missed by MML and MCR jointly"],
          rows, [24, 20, 6, 8, 32, 10, 10, 7, 8, 14, 16, 16])

    rows = [[VAR[r["variation"]], int(r["windows"]),
             num(r["mean_MML_median"]), num(r["sd_MML_median"]), num(r["mean_CHALM_median"]), num(r["sd_CHALM_median"]),
             num(r["mean_MCR_median"]), num(r["sd_MCR_median"]), num(r["r_MML_CHALM_median"], 3),
             num(r["r_MML_MCR_median"], 3), num(r["r_CHALM_MCR_median"], 3)] for r in drivers]
    sheet(wb, "Driver variation", ["Scenario", "Windows", "MML, mean", "MML, SD", "CHALM, mean", "CHALM, SD",
                                   "MCR, mean", "MCR, SD", "r(MML, CHALM)", "r(MML, MCR)", "r(CHALM, MCR)"],
          rows, [24, 9, 10, 10, 10, 10, 10, 10, 12, 12, 12])

    rows = [[r["metric"].replace("S", "MML + MCR") if r["metric"] == "S" else r["metric"], int(r["n"]),
             num(r["mean_real"]), num(r["mean_sim"]), num(r["sd_across_lines_real"]), num(r["sd_across_lines_sim"]),
             num(r["r_real_sim"], 3)] for r in realism]
    sheet(wb, "Realism", ["Metric", "Window-line pairs", "Mean, CCLE reads", "Mean, simulated reads",
                          "Across-line SD, CCLE (median over windows)", "Across-line SD, simulated",
                          "Correlation, CCLE versus simulated"], rows, [12, 12, 12, 12, 16, 16, 14])
    if has_cpel:
        diff = read(res / "cpel" / "A6_power_diff.csv")
        order_d = lambda r: (list(VAR).index(r["variation"]), r["model"], float(r["R2"]), int(r["lines"]),
                             list(TEST).index(r["metric"]))
        rows = [[VAR[r["variation"]], MODEL[r["model"]], float(r["R2"]), int(r["lines"]), TEST[r["metric"]],
                 num(r["power_empirical"], 3), num(r["power_cpel"], 3), num(r["diff"], 3), num(r["diff_se"], 3)]
                for r in sorted(diff, key=order_d)]
        sheet(wb, "CPEL minus empirical", ["Scenario", "Expression model", "R2", "Cell lines", "Metric",
                                           "Power, empirical", "Power, CPEL-based", "Difference",
                                           "SE of the difference (paired, 20 replicates)"],
              rows, [24, 20, 6, 8, 32, 10, 10, 10, 14])
    if has_mis:
        ms = read(res / "misspec" / "summary.csv")
        rows = [[GEN[r["gen"]], SUBSET[r["subset"]], r["metric"], "CPEL-based" if r["estimator"] == "cpel" else "empirical",
                 int(r["pairs"]), num(r["truth_mean"]), num(r["truth_sd_within"]), num(r["bias"]), num(r["mae"]),
                 num(r["r_all"], 3), num(r["r_within_median"], 3), int(float(r["windows_r"])), num(r["err_sd_within"])]
                for r in ms]
        sheet(wb, "Misspecification", ["Reads drawn from", "Pairs", "Metric", "Estimator", "Window-line pairs",
                                       "True value, mean", "True value, across-line SD (median over windows)",
                                       "Bias", "Mean absolute error", "Correlation with true value, all pairs",
                                       "Across-line correlation with true value (median over windows)",
                                       "Windows in that median", "Error, across-line SD (median over windows)"],
              rows, [30, 22, 8, 11, 10, 10, 14, 9, 10, 12, 14, 10, 14])
        import pandas as pd
        pr = pd.read_csv(res / "misspec" / "pairs.csv.gz")
        rows = []
        for g in GEN:
            x = pr[pr["gen"] == g]
            for k in ("MML", "MCR", "CHALM"):
                rows.append([GEN[g], k, len(x), num(x[f"emp_{k}"].mean()), num(x[f"real_{k}"].mean()),
                             num(np.corrcoef(x[f"emp_{k}"], x[f"real_{k}"])[0, 1], 3)])
        sheet(wb, "Misspecification realism", ["Reads drawn from", "Metric", "Window-line pairs",
                                               "Mean, simulated reads", "Mean, CCLE reads",
                                               "Correlation, CCLE versus simulated"], rows, [30, 8, 10, 12, 12, 14])
    wb.save(out)
    print(f"written {out}")


if __name__ == "__main__":
    main()
