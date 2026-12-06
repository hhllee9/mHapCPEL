"""A8: how mHapSuite stat treats reads that extend beyond a region, with and without -cutReads.

Ten CpGs 20 bp apart; the region holds CpGs 1-5. Five reads cover CpGs 3-8 with the pattern
111000, so their CpGs inside the region are all methylated and those outside unmethylated.
If a read enters with all its CpGs: tBase = 30, mBase = 15, MM = 0.5, K4plus = 5.
If only the CpGs in the region are kept: tBase = 15, mBase = 15, MM = 1, K4plus = 0.

Usage (from scripts/): python code/A8/overlap_check.py <outdir> --jar <mHapSuite jar> --htslib <dir>
"""
import argparse
import csv
import json
import os
import subprocess


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--jar", required=True, help="mHapSuite-2.1-jar-with-dependencies.jar")
    ap.add_argument("--htslib", required=True, help="directory with bgzip and tabix")
    a = ap.parse_args()
    d = os.path.join(a.outdir, "overlap")
    os.makedirs(d, exist_ok=True)
    bgzip, tabix = os.path.join(a.htslib, "bgzip"), os.path.join(a.htslib, "tabix")
    pos = [10000 + 20 * i for i in range(10)]
    with open(os.path.join(d, "c"), "w") as fh:
        fh.write("".join(f"chrS\t{p}\t{p + 1}\n" for p in pos))
    with open(os.path.join(d, "r.mhap"), "w") as fh:
        fh.write("".join(f"chrS\t{pos[2]}\t{pos[7]}\t111000\t1\t+\n" for _ in range(5)))
    for f in ("c", "r.mhap"):
        subprocess.run([bgzip, "-f", os.path.join(d, f)], check=True)
        subprocess.run([tabix, "-f", "-b", "2", "-e", "3", "-s", "1", os.path.join(d, f + ".gz")], check=True)
    region = f"chrS:{pos[0] - 5}-{pos[4] + 5}"
    rows = []
    for cut in (False, True):
        o = os.path.join(d, f"stat_{'cut' if cut else 'nocut'}.tsv")
        cmd = ["java", "-jar", a.jar, "stat", "-metrics", "MM", "MCR", "CHALM",
               "-mhapPath", os.path.join(d, "r.mhap.gz"), "-cpgPath", os.path.join(d, "c.gz"),
               "-region", region, "-outputFile", o, "-cpgCov", "1", "-k4Plus", "1"] + (["-cutReads"] if cut else [])
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode != 0:
            rows.append(dict(cutReads=cut, error=p.stderr.strip().splitlines()[-1] if p.stderr else "failed"))
            continue
        r = list(csv.DictReader(open(o), delimiter="\t"))[0]
        rows.append(dict(cutReads=cut, **{k: r[k] for k in ("nReads", "mBase", "tBase", "K4plus", "nCPG", "MM", "MCR", "CHALM")}))
    res = dict(region=region, cpgs_in_region=5, reads="5 x 111000 over CpGs 3-8",
               expected_full_reads=dict(tBase=30, mBase=15, MM=0.5, K4plus=5),
               expected_cut_reads=dict(tBase=15, mBase=15, MM=1.0, K4plus=0), rows=rows)
    with open(os.path.join(d, "overlap_check.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
