"""A7, part 2: audit of the mHapSuite `stat` command against the empirical formulas.

Reads are simulated from the CPEL model (exact enumeration, random end trimming),
written as an mHap file on a synthetic chromosome, and summarised with
`mHapSuite stat`. Its MM, CHALM, PDR and MCR are then compared with
  * the read-level formulas of Supplementary Table S2 (all reads in the region),
  * the same formulas restricted to reads that cover at least K CpGs,
  * K-mer versions (every window of K consecutive CpGs inside each read).
The definition that reproduces mHapSuite exactly is reported.

Usage (from scripts/):
  python code/tests/mhapsuite_audit.py results/A7_audit/mhapsuite \
      --jar <path>/mHapSuite-2.1-jar-with-dependencies.jar \
      --htslib <directory with bgzip and tabix>
"""
import argparse
import csv
import json
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cpel_audit_lib as A  # noqa: E402

SPACING, GAP = 10, 200       # bp between CpGs, bp between regions (< 500, see boundary_test)


def simulate_regions(seed=2026):
    rng = np.random.default_rng(seed)
    regions = []
    fixed = [([4], [0.5], 0.5), ([4], [-1.0], 1.0), ([4], [0.0], 0.0), ([6], [0.5], 0.5),
             ([6], [0.0], -1.0), ([8], [1.0], 0.3), ([3, 3], [1.0, -1.0], 0.5), ([5, 5], [-1.0, 0.5], 1.0)]
    settings = fixed + [(list(n), list(a), b) for n, a, b in A.random_settings(40, seed=seed, max_sub=2,
                                                                               max_ncpg=5, lim=2.0)]
    for n, alpha, beta in settings:
        N = int(np.sum(n))
        if N > 12:
            continue
        for p_trim in (0.0, 0.5):
            T = int(rng.integers(15, 60))
            reads = A.simulate_partial_reads(n, alpha, beta, T=T, rng=rng, p_missing_end=p_trim)
            regions.append(dict(n=[int(v) for v in n], alpha=[float(v) for v in alpha], beta=float(beta),
                                p_trim=p_trim, reads=reads))
    return regions


def write_inputs(regions, outdir, htslib):
    cpg_lines, mhap_lines, bed_lines = [], [], []
    pos0 = 10000
    for i, reg in enumerate(regions):
        N = reg["reads"].shape[1]
        pos = pos0 + SPACING * np.arange(N)
        reg["pos"] = pos
        reg["name"] = f"region{i}"
        bed_lines.append(f"chrS\t{pos[0] - 5}\t{pos[-1] + 5}\t{reg['name']}")
        cpg_lines += [f"chrS\t{p}\t{p + 1}" for p in pos]
        for r in reg["reads"]:
            obs = np.flatnonzero(r != 0)
            if len(obs) == 0:
                continue
            a, b = obs[0], obs[-1]
            hap = "".join("1" if v == 1 else "0" for v in r[a:b + 1])
            mhap_lines.append((pos[a], f"chrS\t{pos[a]}\t{pos[b]}\t{hap}\t1\t+"))
        pos0 = pos[-1] + GAP
    mhap_lines.sort(key=lambda x: x[0])
    with open(os.path.join(outdir, "sim_CpG"), "w") as fh:
        fh.write("\n".join(cpg_lines) + "\n")
    with open(os.path.join(outdir, "sim.mhap"), "w") as fh:
        fh.write("\n".join(x[1] for x in mhap_lines) + "\n")
    with open(os.path.join(outdir, "regions.bed"), "w") as fh:
        fh.write("\n".join(bed_lines) + "\n")
    bgzip, tabix = os.path.join(htslib, "bgzip"), os.path.join(htslib, "tabix")
    for f, preset in (("sim_CpG", ["-b", "2", "-e", "3", "-s", "1"]), ("sim.mhap", ["-b", "2", "-e", "3", "-s", "1"])):
        path = os.path.join(outdir, f)
        subprocess.run([bgzip, "-f", path], check=True)
        subprocess.run([tabix, "-f"] + preset + [path + ".gz"], check=True)


def run_mhapsuite(jar, outdir, K):
    out = os.path.join(outdir, f"stat_K{K}.tsv")
    cmd = ["java", "-jar", jar, "stat", "-metrics", "MM", "PDR", "CHALM", "MCR", "MHL", "Entropy",
           "-mhapPath", os.path.join(outdir, "sim.mhap.gz"), "-cpgPath", os.path.join(outdir, "sim_CpG.gz"),
           "-bedPath", os.path.join(outdir, "regions.bed"), "-outputFile", out,
           "-cpgCov", "1", "-k4Plus", "1", "-r2Cov", "1", "-K", str(K), "-cutReads"]
    log = subprocess.run(cmd, capture_output=True, text=True)
    with open(os.path.join(outdir, f"stat_K{K}.log"), "w") as fh:
        fh.write(" ".join(cmd) + "\n" + log.stdout + log.stderr)
    if log.returncode != 0:
        raise RuntimeError(log.stderr[-2000:])
    with open(out) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return rows


def reference_metrics(reads, K):
    """Candidate definitions computed from the reads x CpGs matrix (-1/0/+1)."""
    x = np.asarray(reads)
    out = {}
    # (a) Table S2, all reads
    s2 = A.table_s2_metrics(x)
    out.update({f"S2_{k}": s2[k] for k in ("MML", "MCR", "PDR", "CHALM")})
    # (b) Table S2 restricted to reads that cover >= K CpGs
    Nt = (x != 0).sum(axis=1)
    keep = x[Nt >= K]
    if len(keep):
        s2k = A.table_s2_metrics(keep)
        out.update({f"S2geK_{k}": s2k[k] for k in ("MML", "MCR", "PDR", "CHALM")})
    # (c) K-mers: every window of K consecutive observed CpGs within a read
    kmers = []
    for r in x:
        obs = np.flatnonzero(r != 0)
        for s in range(0, len(obs) - K + 1):
            kmers.append(r[obs[s:s + K]])
    if kmers:
        km = np.array(kmers)
        M = (km == 1).sum(axis=1)
        out["kmer_CHALM"] = float(np.mean(M >= 1))
        out["kmer_PDR"] = float(np.mean((M >= 1) & (M <= K - 1)))
        out["kmer_MML"] = float(M.sum() / km.size)
        out["kmer_MCR"] = float(np.sum((M >= 1) * (K - M)) / km.size)
    out["n_reads"] = int(len(x))
    out["n_reads_geK"] = int(np.sum(Nt >= K))
    return out


def boundary_test(jar, outdir, htslib):
    """Region CpG count as a function of the distance to the next CpG after the region end."""
    d = os.path.join(outdir, "boundary")
    os.makedirs(d, exist_ok=True)
    bgzip, tabix = os.path.join(htslib, "bgzip"), os.path.join(htslib, "tabix")
    pos = 10000 + SPACING * np.arange(4)
    with open(os.path.join(d, "b.mhap"), "w") as fh:
        fh.write("".join(f"chrS\t{pos[0]}\t{pos[-1]}\t1010\t1\t+\n" for _ in range(5)))
    subprocess.run([bgzip, "-f", os.path.join(d, "b.mhap")], check=True)
    subprocess.run([tabix, "-f", "-b", "2", "-e", "3", "-s", "1", os.path.join(d, "b.mhap.gz")], check=True)
    region_end = int(pos[-1] + 10)
    out = []
    for nxt in (None, region_end + 100, region_end + 499, region_end + 500, region_end + 501, region_end + 2000):
        cpgs = list(pos) + ([nxt] if nxt else [])
        with open(os.path.join(d, "c"), "w") as fh:
            fh.write("".join(f"chrS\t{p}\t{p + 1}\n" for p in cpgs))
        subprocess.run([bgzip, "-f", os.path.join(d, "c")], check=True)
        subprocess.run([tabix, "-f", "-b", "2", "-e", "3", "-s", "1", os.path.join(d, "c.gz")], check=True)
        row = dict(next_cpg_after_region_end=None if nxt is None else int(nxt - region_end))
        for cut in (False, True):
            o = os.path.join(d, "o.tsv")
            cmd = ["java", "-jar", jar, "stat", "-metrics", "MM", "-mhapPath", os.path.join(d, "b.mhap.gz"),
                   "-cpgPath", os.path.join(d, "c.gz"), "-region", f"chrS:{pos[0] - 10}-{region_end}",
                   "-outputFile", o, "-cpgCov", "1", "-k4Plus", "1"] + (["-cutReads"] if cut else [])
            subprocess.run(cmd, capture_output=True, check=True)
            r = list(csv.DictReader(open(o), delimiter="\t"))[0]
            tag = "cut" if cut else "nocut"
            row[f"nCPG_{tag}"], row[f"tBase_{tag}"], row[f"MM_{tag}"] = int(r["nCPG"]), int(r["tBase"]), float(r["MM"])
        out.append(row)
    return dict(expected=dict(nCPG=4, tBase=20, MM=0.5), rows=out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--jar", required=True)
    ap.add_argument("--htslib", required=True, help="directory with bgzip and tabix")
    ap.add_argument("--K", default="3,4")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    regions = simulate_regions()
    write_inputs(regions, a.outdir, a.htslib)
    report = dict(jar=os.path.basename(a.jar), regions=len(regions), comparisons={},
                  boundary=boundary_test(a.jar, a.outdir, a.htslib))
    table = []
    for K in (int(v) for v in a.K.split(",")):
        rows = run_mhapsuite(a.jar, a.outdir, K)
        if K == int(a.K.split(",")[0]):
            report["mhapsuite_columns"] = list(rows[0].keys())
        by_start = {int(r["start"]): r for r in rows}     # mHapSuite reports BED start + 1
        diffs = {}
        for reg in regions:
            r = by_start.get(int(reg["pos"][0] - 4))
            if r is None:
                continue
            ref = reference_metrics(reg["reads"], K)
            row = dict(region=reg["name"], K=K, n=reg["n"], p_trim=reg["p_trim"], **ref)
            for col in ("MM", "CHALM", "PDR", "MCR"):
                v = r.get(col, "NA")
                row[f"mHapSuite_{col}"] = float(v) if v not in ("NA", "NaN", "", None) else np.nan
            table.append(row)
            for col, cands in (("MM", ["S2_MML", "S2geK_MML", "kmer_MML"]),
                               ("CHALM", ["S2_CHALM", "S2geK_CHALM", "kmer_CHALM"]),
                               ("PDR", ["S2_PDR", "S2geK_PDR", "kmer_PDR"]),
                               ("MCR", ["S2_MCR", "S2geK_MCR", "kmer_MCR"])):
                mv = row[f"mHapSuite_{col}"]
                for c in cands:
                    if np.isfinite(mv) and c in ref:
                        diffs.setdefault(f"{col} vs {c}", []).append(abs(mv - ref[c]))
        report["comparisons"][f"K={K}"] = {k: dict(n=len(v), max_abs=float(np.max(v)), mean_abs=float(np.mean(v)))
                                           for k, v in diffs.items()}
    with open(os.path.join(a.outdir, "mhapsuite_vs_formulas.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0]), delimiter="\t")
        w.writeheader()
        w.writerows(table)
    with open(os.path.join(a.outdir, "mhapsuite_audit.json"), "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
