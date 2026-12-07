"""Supplementary Table S7 (analysis A6) from the summary tables of summarize_a6.py.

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
        "MML+MCR": "MML and MCR jointly (F test)", "oracle": "true driver (oracle)"}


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
    power = read(res / "tables" / "A6_power.csv")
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
        "Supplementary Table S7. Detection of promoter methylation and expression associations by tests based on MML, MCR, MML + MCR, CHALM and MML and MCR jointly, in data simulated from the CCLE lung cancer cell lines (Supplementary Section S.7).",
        "",
        f"Windows: {G:,} windows of 10 consecutive CpG sites, one in each of {G:,} GREATv4 promoters (TSS +/- 1 kb, hg19) drawn at random from the 7,644 autosomal single-promoter genes whose promoter had nReads >= 20 and K4plus >= 10 in at least 150 of the 171 lines (mHapSuite output of Figure 4). In each promoter the window was chosen from read coverage only: among the windows with at least 10 reads covering >= 4 of their CpG sites in at least 150 lines, the one covered by the most reads.",
        f"CPEL fits: one alpha and one beta per window and cell line, fitted to the CCLE reads by maximum marginal likelihood (estimator est_theta_sa of mHapCPEL 6d8e3eb) in every line with at least 10 reads covering >= 4 window CpG sites ({n_fits:,} fits; median {lines_per_window:.0f} lines per window).",
        "Scenarios: 'alpha and beta as fitted' uses the fitted parameters; 'alpha varies, beta fixed' and 'beta varies, alpha fixed' hold one parameter at its median over the informative lines of the window (lines with both methylated and unmethylated calls and a fit inside the box |alpha|, |beta| < 5).",
        "Reads: each line keeps its real coverage of the window (number of reads and the CpG sites each covers); the states of each read are those of a molecule drawn from the CPEL distribution of the window, restricted to the CpG sites the read covers. Empirical metrics as in the main text: MML and MCR from all reads (CpG-weighted), MML + MCR, CHALM from the reads covering at least four CpG sites.",
        f"Expression: in each replicate 10% of the windows are associated genes, with expression y = -sqrt(R2) z(d) + sqrt(1 - R2) e across the lines, where d is the region-level value of the driver (MML in model M1, CHALM in M2, MCR in M3) under the parameters of the line, z standardizes it across the lines and e is standard normal; the other windows are null genes (y = e). R2 = 0.05, 0.1 or 0.2; all 171 lines or random subsets of 100 or 50. {reps} replicates per setting; random numbers seeded by ({info['seed']}, scenario, replicate, stage).",
        "Tests: per gene, two-sided Pearson correlation of y with each empirical metric, F test of MML and MCR jointly (y ~ MML + MCR), and the correlation with the true driver (oracle, the best any metric could do); Benjamini-Hochberg over all genes at 5% FDR, per test.",
        "",
        "Sheet 'Power': per scenario, expression model, R2, number of lines and test: associated genes (summed over replicates), power (detected / associated) with its Monte Carlo SE over replicates, FDR (null genes among the rejected), the false positive rate of null genes at nominal P <= 0.05, and, in the rows of the MML test, the share of associated genes that MML missed and MML and MCR jointly detected, and the reverse.",
        "Sheet 'Driver variation': per scenario, median over windows of the across-line mean and SD of the region-level MML, CHALM and MCR, and of the across-line correlations between them.",
        "Sheet 'Realism': empirical metrics of the simulated reads (scenario 'alpha and beta as fitted', first replicate) against those of the CCLE reads, over all fitted window-line pairs.",
        "",
        "Code: mHapCPEL (https://github.com/hhllee9/mHapCPEL), scripts/code/A6 (extract_windows.py, fit_windows.py, simulate.py, summarize_a6.py, figure_s7.py, build_table_s7.py), with mHapCPEL commit 6d8e3eb.",
    ]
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
        is_mml = r["test"] == "MML"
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
    wb.save(out)
    print(f"written {out}")


if __name__ == "__main__":
    main()
