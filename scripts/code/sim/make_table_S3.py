"""Supplementary Table S3 (spreadsheet) from the A1 summary tables."""
import csv
import sys
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter

T = sys.argv[1]      # results/A1_simulations/tables
OUT = sys.argv[2]
FIVE = ["MML", "NME", "PDR", "CHALM", "MCR"]
DES = ["unpaired 5 vs 5", "unpaired 8 vs 8", "paired, 6 pairs", "paired, 10 pairs"]
NORD = {"4": 0, "6": 1, "5+5": 2}
SETTINGS = {}
with open(sys.argv[3]) as fh:            # settings_A1.tsv: theta per (N, scenario)
    for r in csv.DictReader(fh, delimiter="\t"):
        n = "+".join(r["n"].split(","))
        SETTINGS[(n, r["scenario"])] = (r["theta1"], r["theta2"])


def th(s):
    return "(" + ", ".join(f"{float(v):g}" for v in s.split(",")) + ")"


def nlab(n):
    return "[5,5]" if n == "5+5" else n


rows = list(csv.DictReader(open(f"{T}/A1_rejection_long.csv")))
rows = [r for r in rows if r["family"] == "model" and r["metric"] in FIVE]
key = {}
for r in rows:
    k = (r["block"], r["N"], r["scenario"], r["design"], int(r["missing_percent"]))
    d = key.setdefault(k, {"valid": set()})
    d[r["metric"]] = (float(r["rejection_rate"]), float(r["mcse"]))
    d["valid"].add(int(r["valid"]))
    d["reads"] = r["reads"]
ks = sorted(key, key=lambda k: (k[0], NORD[k[1]], k[2], DES.index(k[3]), k[4]))

HDR = Font(name="Arial", size=10, bold=True)
BODY = Font(name="Arial", size=10)
FILL = PatternFill("solid", start_color="E7E6E6")
THIN = Border(bottom=Side(style="thin", color="808080"))


def sheet(ws, header, data, widths, fmt_from=None, fmt="0.000"):
    ws.append(header)
    for c in ws[1]:
        c.font, c.fill, c.border = HDR, FILL, THIN
        c.alignment = Alignment(wrap_text=True, vertical="center", horizontal="center")
    for row in data:
        ws.append(row)
    for row in ws.iter_rows(min_row=2):
        for c in row:
            c.font = BODY
            if fmt_from is not None and c.column >= fmt_from and isinstance(c.value, float):
                c.number_format = fmt
                c.alignment = Alignment(horizontal="right")
    for i, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(i)].width = w
    ws.row_dimensions[1].height = 42
    ws.freeze_panes = "A2"


wb = Workbook()
ws = wb.active
ws.title = "README"
readme = [
    ("Supplementary Table S3. Rejection rates of the model-based differential tests in the simulations of Supplementary S.1 and S.2, and population values of the metrics in each scenario.", True),
    ("", False),
    ("Sheet 'Rejection rates': fraction of the 1,000 Monte Carlo replicates with P <= 0.05 for the tests of MML, NME, PDR, CHALM and MCR, for every setting. "
     "Under identical group parameters (scenario A) this is the type I error rate; otherwise it is the power. "
     "The Monte Carlo standard error of each rate r is sqrt(r(1 - r)/1000); these are given in the columns 'SE'.", False),
    ("Sheet 'Population values': value of each metric under the CPEL distribution of each group, computed from the closed-form expressions, and the difference group 1 minus group 2.", False),
    ("", False),
    ("Scenarios. N = 4 or 6 CpG sites: A, (alpha, beta) = (0.5, 0.5) in both groups; B, (0.5, 0.5) versus (-0.5, 0.5); C, (0, 0.5) versus (0, 0); D, (-1, 1) versus (0, -1). "
     "N = [5,5] (two subregions of 5 CpG sites, theta = (alpha1, alpha2, beta)): A, (0.5, 0.5, 0.5) in both groups; E, (-1, -0.5, 1) versus (0, -0.5, -1); F, (-1, -1, 1) versus (0, 0, -1). "
     "Group 1 is theta1, group 2 is theta2 (Supplementary Table S1).", False),
    ("S.1, complete reads: the number of reads of each sample was drawn uniformly from the integers 10 to 30. "
     "S.2, incomplete reads: 4 CpG sites, 20 reads per sample, with 0%, 25%, 50% or 75% of the CpG observations removed from the read ends (every read keeps at least one CpG site).", False),
    ("Designs: unpaired, 5 versus 5 or 8 versus 8 samples; paired, 6 or 10 sample pairs. P-values from permutation tests: all 252 group assignments (5 versus 5) and all 64 sign assignments (6 pairs) were enumerated; "
     "1,000 random group or sign assignments were used for 8 versus 8 and 10 pairs. All tests are two-sided.", False),
    ("Every replicate drew its random numbers from streams seeded by (20261204, replicate, stage). Code: mHapCPEL (https://github.com/hhllee9/mHapCPEL), scripts/code/sim. The simulations were run with commit 905ffea, and the CPEL fits and model-based tests were then updated with the corrected estimator of commit 6d8e3eb (final local search of est_theta_sa; scripts/code/fix/polish_runs.py), which gives the same results as rerunning the simulations with that commit.", False),
]
for text, bold in readme:
    ws.append([text])
    c = ws.cell(row=ws.max_row, column=1)
    c.font = Font(name="Arial", size=10, bold=bold)
    c.alignment = Alignment(wrap_text=True, vertical="top")
ws.column_dimensions["A"].width = 120

ws2 = wb.create_sheet("Rejection rates")
hdr = (["Block", "CpG sites N", "Scenario", "theta1", "theta2", "Design", "Reads per sample",
        "Missing CpG observations (%)", "Replicates"] + FIVE + [f"SE {m}" for m in FIVE])
data = []
for k in ks:
    b, n, sc, des, miss = k
    d = key[k]
    t1, t2 = SETTINGS[(n, sc)]
    assert len(d["valid"]) == 1
    data.append(["S.1 complete reads" if b == "S1" else "S.2 incomplete reads", nlab(n), sc, th(t1), th(t2), des,
                 "10 to 30" if d["reads"] == "10-30" else int(d["reads"]), miss, d["valid"].pop()]
                + [d[m][0] for m in FIVE] + [d[m][1] for m in FIVE])
sheet(ws2, hdr, data, [20, 9, 9, 15, 15, 17, 10, 12, 11] + [8] * 10, fmt_from=10)

ws3 = wb.create_sheet("Population values")
hdr3 = ["CpG sites N", "Scenario", "theta1", "theta2"]
for m in FIVE:
    hdr3 += [f"{m} group 1", f"{m} group 2", f"{m} difference"]
data3 = []
for r in csv.DictReader(open(f"{T}/A1_true_values.csv")):
    n = r["N"]
    t1, t2 = SETTINGS[(n, r["scenario"])]
    row = [nlab(n), r["scenario"], th(t1), th(t2)]
    for m in FIVE:
        g1, g2 = float(r[f"{m}_1"]), float(r[f"{m}_2"])
        diff = -float(r[f"{m}_diff"])          # the csv stores group 2 minus group 1, unrounded
        assert abs(diff - (g1 - g2)) < 2e-4
        row += [round(g1, 4), round(g2, 4), round(diff, 4) + 0.0]
    data3.append(row)
data3.sort(key=lambda x: ({"4": 0, "6": 1, "[5,5]": 2}[x[0]], x[1]))
sheet(ws3, hdr3, data3, [9, 9, 15, 15] + [10] * 15, fmt_from=5, fmt="0.0000")
wb.save(OUT)
print(len(data), "setting rows;", len(data3), "scenario rows ->", OUT)
