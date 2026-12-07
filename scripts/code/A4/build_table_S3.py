"""Add the A4 sheets to Supplementary Table S3 and save the workbook under a new name.

New sheets
  'Empirical rejection rates'  blocks S.1 and S.2 (A1 runs, per-pair qFDRP) and scenario M (A4 runs):
                               rejection rates of the eleven empirical tests and of T_PDM
  'Population values, all'     population values of the eleven metrics in each group, every setting
The existing sheets are copied unchanged; the README gets one paragraph per new sheet.

Usage: python build_table_S3.py <Table_S3.xlsx> <A1_rejection_long.csv> <A4_rejection_long.csv>
                                <population_values_all.csv> <out.xlsx>
"""
import csv
import math
import sys

import openpyxl
from openpyxl.styles import Font

EMP = ["MML", "NME", "PDR", "CHALM", "MCR", "FDRP", "qFDRP", "RC", "CC", "NRC", "NCC"]
BLOCK = {"S1": "S.1 complete reads", "S2": "S.2 incomplete reads", "M": "S.3 mixture"}
DESIGN_ORDER = ["unpaired 5 vs 5", "unpaired 8 vs 8", "paired, 6 pairs", "paired, 10 pairs"]
M_THETA = ("0.5 x (2, 1) + 0.5 x (-2, 1)", "(0, 0)")


def read_long(path, blocks):
    rows = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            if r["block"] not in blocks:
                continue
            fam = r["family"]
            if fam == "model" and r["metric"] != "PDM":
                continue
            key = (r["block"], r["N"], r["scenario"], r["design"], int(r["missing_percent"]))
            rows.setdefault(key, {})[(fam, r["metric"])] = r
    return rows


def num(x):
    if x in ("", "nan", "NaN", None):
        return None
    v = float(x)
    return None if math.isnan(v) else v


def main():
    src, a1, a4, popf, out = sys.argv[1:6]
    wb = openpyxl.load_workbook(src)
    old = wb["Rejection rates"]
    head = [c.value for c in old[1]]
    thetas, reads = {}, {}
    for r in old.iter_rows(min_row=2, values_only=True):
        d = dict(zip(head, r))
        nlab = {"[5,5]": "5+5"}.get(d["CpG sites N"], d["CpG sites N"])
        blk = "S1" if d["Block"].startswith("S.1") else "S2"
        thetas[(nlab, d["Scenario"])] = (d["theta1"], d["theta2"])
        reads[blk] = d["Reads per sample"]
    long = read_long(a1, {"S1", "S2"})
    long.update(read_long(a4, {"M"}))

    ws = wb.create_sheet("Empirical rejection rates")
    cols = (["Block", "CpG sites N", "Scenario", "theta1", "theta2", "Design", "Reads per sample",
             "Missing CpG observations (%)", "Replicates", "Replicates with NME defined"]
            + EMP + ["T_PDM"] + [f"SE {k}" for k in EMP] + ["SE T_PDM"])
    ws.append(cols)
    for c in ws[1]:
        c.font = Font(bold=True)
    order = {"S1": 0, "S2": 1, "M": 2}
    nord = {"4": 0, "6": 1, "5+5": 2}
    keys = sorted(long, key=lambda k: (order[k[0]], nord.get(k[1], 9), k[2], DESIGN_ORDER.index(k[3]), k[4]))
    n_rows = {"S1": 0, "S2": 0, "M": 0}
    for k in keys:
        blk, nlab, sc, design, miss = k
        cells = long[k]
        th = M_THETA if blk == "M" else thetas[(nlab, sc)]
        rd = 20 if blk == "M" else reads[blk]
        reps = max(int(r["valid"]) for r in cells.values())
        nme = cells.get(("empirical", "NME"))
        rates, ses = [], []
        for fam, met in [("empirical", m) for m in EMP] + [("model", "PDM")]:
            r = cells.get((fam, met))
            rates.append(num(r["rejection_rate"]) if r else None)
            ses.append(round(num(r["mcse"]), 4) if r and num(r["mcse"]) is not None else None)
        ws.append([BLOCK[blk], {"5+5": "[5,5]"}.get(nlab, nlab), sc, th[0], th[1], design, rd, miss, reps,
                   int(nme["valid"]) if nme else 0] + rates + ses)
        n_rows[blk] += 1

    ws2 = wb.create_sheet("Population values, all")
    pop = {}
    with open(popf) as fh:
        for r in csv.DictReader(fh):
            pop[(r["N"], r["scenario"], int(r["group"]))] = {m: float(r[m]) for m in EMP}
    cols2 = ["CpG sites N", "Scenario", "theta1", "theta2"]
    for m in EMP:
        cols2 += [f"{m} group 1", f"{m} group 2", f"{m} difference"]
    ws2.append(cols2)
    for c in ws2[1]:
        c.font = Font(bold=True)
    # check the five model metrics against the closed-form values of the existing sheet
    oldpop = wb["Population values"]
    ohead = [c.value for c in oldpop[1]]
    max_dev = 0.0
    for r in oldpop.iter_rows(min_row=2, values_only=True):
        d = dict(zip(ohead, r))
        for g in (1, 2):
            for m in ["MML", "NME", "PDR", "CHALM", "MCR"]:
                max_dev = max(max_dev, abs(pop[(d["CpG sites N"], d["Scenario"], g)][m] - d[f"{m} group {g}"]))
    assert max_dev < 6e-5, max_dev
    seen = []
    for (nlab, sc, g) in pop:
        if (nlab, sc) not in seen:
            seen.append((nlab, sc))
    for nlab, sc in seen:
        th = M_THETA if sc == "M" else thetas[({"[5,5]": "5+5"}.get(nlab, nlab), sc)]
        row = [nlab, sc, th[0], th[1]]
        for m in EMP:
            a, b = pop[(nlab, sc, 1)][m], pop[(nlab, sc, 2)][m]
            row += [round(a, 4), round(b, 4), round(a - b, 4)]
        ws2.append(row)

    rd = wb["README"]
    rd.cell(row=1, column=1).value = (
        "Supplementary Table S3. Rejection rates of the model-based and empirical differential tests in the "
        "simulations of Supplementary S.1, S.2 and S.3, and population values of the metrics in each scenario.")
    add = [
        None,
        "Sheet 'Empirical rejection rates' (Supplementary S.3): rejection rates at P <= 0.05 of the permutation "
        "tests of the eleven empirical metrics (Supplementary Table S2 and Section S.3) and of the CpelTdm "
        "statistic T_PDM, which compares the whole fitted distributions, on the same reads as the model-based "
        "tests. qFDRP is the per-read-pair version (Section S.3). Rates are over the replicates in which the "
        "metric could be computed for every sample; only the empirical NME, which uses only the reads that cover "
        "every CpG site, was undefined in some replicates (column 'Replicates with NME defined'). T_PDM is "
        "available for the unpaired designs only. Empty cells: the metric was undefined in every replicate, or "
        "T_PDM in a paired design. SE: Monte Carlo standard error.",
        "Scenario M (S.3 mixture): group 1 is a 50:50 mixture of CPEL populations with (alpha, beta) = (2, 1) "
        "and (-2, 1), group 2 is (0, 0); 4 CpG sites, 20 reads per sample, missingness as in S.2, unpaired "
        "designs; random numbers seeded by (20261207, replicate, stage). Code: scripts/code/A4 of the mHapCPEL repository, run with mHapCPEL commit e1bafc9; CPEL fits and "
        "model-based tests updated with the corrected estimator of commit 6d8e3eb, as in the sheet 'Rejection rates'.",
        "Sheet 'Population values, all': population value of each of the eleven metrics in each group, by "
        "enumeration of the 2^N methylation states, and the difference group 1 minus group 2. FDRP, qFDRP, RC "
        "and NRC are the limits for many reads. The values of MML, NME, PDR, CHALM and MCR agree with the sheet "
        "'Population values' to the four decimals shown.",
    ]
    for line in add:
        rd.append([line])
    wb.save(out)
    print("rows", n_rows, "population settings", len(seen), "max deviation from closed form", f"{max_dev:.1e}")


if __name__ == "__main__":
    main()
