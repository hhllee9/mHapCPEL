"""Every number of analyses A1 and A4 quoted in Section 3.2, Supplementary S.1 to S.3 and the
response letter that depends on the model-based (CPEL-fit) tests, recomputed from one A1 tables
folder (A1_rejection_long.csv) and one A4 tables folder (A4_rejection_long.csv).

Usage: python a1_numbers.py <A1 tables dir> <A4 tables dir>
"""
import csv
import sys

A1 = list(csv.DictReader(open(f"{sys.argv[1]}/A1_rejection_long.csv")))
A4 = list(csv.DictReader(open(f"{sys.argv[2]}/A4_rejection_long.csv")))
FIVE = ["MML", "NME", "PDR", "CHALM", "MCR"]
U5, U8, P6, P10 = "unpaired 5 vs 5", "unpaired 8 vs 8", "paired, 6 pairs", "paired, 10 pairs"
DESIGNS = [U5, U8, P6, P10]


def sel(rows, **kw):
    out = []
    for r in rows:
        ok = True
        for k, v in kw.items():
            vals = v if isinstance(v, (list, tuple, set)) else [v]
            if r[k] not in [str(x) for x in vals]:
                ok = False
                break
        if ok:
            out.append(r)
    return out


def rr(rows):
    return [float(r["rejection_rate"]) for r in rows if r["rejection_rate"] not in ("", "nan")]


def one(rows, **kw):
    g = sel(rows, **kw)
    assert len(g) == 1, (kw, len(g))
    return float(g[0]["rejection_rate"])


def span(v):
    return f"{min(v):.3f} to {max(v):.3f} (n={len(v)})"


out = []
p = out.append
m1 = sel(A1, family="model", metric=FIVE)
# ---------------- S.1 / Section 3.2 (complete reads, block S1)
p("S1 scenario A, five tests, all N and designs: " + span(rr(sel(m1, block="S1", scenario="A"))))
p("S1 scenario A, 5 vs 5, N=4 (Figure 2A): " + span(rr(sel(m1, block="S1", scenario="A", design=U5, N=4))))
p("S1 scenarios D, E, F, min over everything: " + f"{min(rr(sel(m1, block='S1', scenario=['D', 'E', 'F']))):.3f}")
p("S1 scenario D, 5 vs 5, N=4 (Figure 2D) min: " + f"{min(rr(sel(m1, block='S1', scenario='D', design=U5, N=4))):.3f}")
nominal = sel(m1, block="S1", scenario="B", metric=["NME", "PDR"]) + sel(m1, block="S1", scenario="C", metric="MML")
p("S1 B NME/PDR and C MML (N=4, 6; all designs): " + span(rr(sel(nominal, N=[4, 6]))))
pw = sel(m1, block="S1", scenario=["B", "C"], metric=["CHALM", "MCR"], N=[4, 6])
pw = [r for r in pw if not (r["scenario"] == "B" and r["metric"] == "CHALM")]
p("S1 power of MCR (B, C) and CHALM (C), N=4, 6, all designs: " + span(rr(pw)))
p("  MCR B N=4 6 pairs: " + f"{one(m1, block='S1', scenario='B', metric='MCR', N=4, design=P6):.3f}")
for sc, met in (("B", "MCR"), ("C", "CHALM"), ("C", "NME"), ("C", "PDR"), ("C", "MCR")):
    p(f"Figure 2 {sc} {met} (5 vs 5, N=4): {one(m1, block='S1', scenario=sc, metric=met, N=4, design=U5):.3f}")
p("Letter R2-5 table (5 vs 5 N4, 8 vs 8 N4, 5 vs 5 N6, 8 vs 8 N6):")
for sc in ("B", "C"):
    for met in FIVE:
        vals = [one(m1, block="S1", scenario=sc, metric=met, N=n, design=d) for n in (4, 6) for d in (U5, U8)]
        vals = [vals[0], vals[1], vals[2], vals[3]]
        p(f"  {sc} {met}: " + "  ".join(f"{v:.3f}" for v in vals))
p("S1 PDM, unpaired designs, scenario A: " + span(rr(sel(A1, family="model", metric="PDM", block="S1", scenario="A"))))
# ---------------- S.2 (block S2, 4 CpG sites, 20 reads)
s2 = sel(m1, block="S2")
p("S2 scenario A, five tests, 4 designs, 4 levels: " + span(rr(sel(s2, scenario="A"))))
p("  CHALM 6 pairs 75%: " + f"{one(s2, scenario='A', metric='CHALM', design=P6, missing_percent=75):.3f}")
p("S2 scenario C at 75%, NME/PDR/CHALM/MCR, all designs: "
  + span(rr(sel(s2, scenario="C", missing_percent=75, metric=["NME", "PDR", "CHALM", "MCR"]))))
p("S2 scenario B MCR 5 vs 5, 0% -> 75%: "
  + " -> ".join(f"{one(s2, scenario='B', metric='MCR', design=U5, missing_percent=l):.3f}" for l in (0, 25, 50, 75)))
p("S2 scenario B MML/CHALM min: " + f"{min(rr(sel(s2, scenario='B', metric=['MML', 'CHALM']))):.3f}")
p("S2 scenario D min over all tests: " + f"{min(rr(sel(s2, scenario='D'))):.3f}")
# ---------------- S.3 (A4: unpaired 5 and 8 per group, scenarios A to D and M)
m4 = sel(A4, family="model")
p("A4 scenario A, model-based tests (incl. PDM), unpaired: " + span(rr(sel(m4, scenario="A", design=[U5, U8]))))
p("A4 scenario C, 5 per group, 50%: " + ", ".join(
    f"{m} {one(m4, scenario='C', design=U5, missing_percent=50, metric=m):.3f}" for m in ("PDR", "NME", "CHALM")))
for d in (U5, U8):
    for met in FIVE + ["PDM"]:
        p(f"A4 scenario M {d} {met} at 0/25/50/75%: " + "  ".join(
            f"{one(m4, scenario='M', design=d, metric=met, missing_percent=l):.3f}" for l in (0, 25, 50, 75)))
print("\n".join(out))
outl = (sel(m4, scenario="B", metric=["NME", "PDR"], design=[U5, U8]) + sel(m4, scenario="C", metric="MML", design=[U5, U8]))
print("A4 outlined model-based cells (B NME/PDR, C MML; unpaired; all levels): " + span(rr(outl)))
print("A4 outlined model-based cells in M (MML): " + span(rr(sel(m4, scenario="M", metric="MML"))))
