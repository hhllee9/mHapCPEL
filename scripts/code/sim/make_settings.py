"""Write the list of A1 simulation settings (one line per run_sim.py call).

Scenarios follow Supplementary Table S1:
  N = 4 or 6 CpGs, theta = (alpha, beta)
    A  [0.5, 0.5]  vs [0.5, 0.5]    identical groups (type I error)
    B  [0.5, 0.5]  vs [-0.5, 0.5]   alpha sign flip only
    C  [0.0, 0.5]  vs [0.0, 0.0]    beta only (alpha = 0)
    D  [-1.0, 1.0] vs [0.0, -1.0]   alpha and beta
  N = [5, 5], theta = (alpha_1, alpha_2, beta)
    A  [0.5, 0.5, 0.5]    vs [0.5, 0.5, 0.5]
    E  [-1.0, -0.5, 1.0]  vs [0.0, -0.5, -1.0]
    F  [-1.0, -1.0, 1.0]  vs [0.0, 0.0, -1.0]
Designs: unpaired 5 vs 5 and 8 vs 8; paired 6 and 10 pairs.
Block S1: complete reads, depth uniform on 10..30 per sample.
Block S2: N = 4, 20 reads per sample, 0/25/50/75% of CpG observations removed from read ends.

Usage: python code/sim/make_settings.py > code/sim/settings_A1.tsv
"""
SCEN_1 = {"A": ("0.5,0.5", "0.5,0.5"), "B": ("0.5,0.5", "-0.5,0.5"),
          "C": ("0,0.5", "0,0"), "D": ("-1,1", "0,-1")}
SCEN_2 = {"A": ("0.5,0.5,0.5", "0.5,0.5,0.5"), "E": ("-1,-0.5,1", "0,-0.5,-1"),
          "F": ("-1,-1,1", "0,0,-1")}
DESIGNS = [("unmat", 5), ("unmat", 8), ("mat", 6), ("mat", 10)]

print("block\tscenario\tmode\tm\tn\ttheta1\ttheta2\treads\tmissing")
for n, scen in (("4", SCEN_1), ("6", SCEN_1), ("5,5", SCEN_2)):
    for s, (t1, t2) in scen.items():
        for mode, m in DESIGNS:
            print(f"S1\t{s}\t{mode}\t{m}\t{n}\t{t1}\t{t2}\t0\t0")
for s in ("A", "D", "B", "C"):       # A and D first: they replace Supplementary Figure S2.1
    t1, t2 = SCEN_1[s]
    for mode, m in DESIGNS:
        print(f"S2\t{s}\t{mode}\t{m}\t4\t{t1}\t{t2}\t20\t0,25,50,75")
