"""A4: the eleven empirical metrics of Supplementary Section S.3 at the WGBS promoters of Figure 3.

For one merged cell-type mHap file of the atlas and the 18,774 promoters of Figure 3 (TSS - 500
to TSS + 499, hg38), every read overlapping a promoter is turned into a row of the reads x CpG
matrix of mHapCPEL (+1 methylated, -1 unmethylated, 0 not observed), restricted to the CpG sites
inside the promoter. A CpG site without a call ('.', mostly the gap between the two mates of a
pair) is treated as not observed. Each mHap record is repeated by its count. The metrics come
from ObservedMetrics.compute_region_metrics (mHapCPEL, per-pair qFDRP).

Two region types are written:
  promoter  all reads, all CpG sites of the promoter (NME is undefined here, because it needs
            reads covering every CpG site);
  window    the first four CpG sites of the promoter and only the reads that cover all four,
            the complete-read setting of the simulations (prefix W_).

Usage: python atlas_metric_table.py <merged.mhap.gz> <regions.tsv> <hg38_CpG.gz> <tabix> <out.tsv.gz>
       [--obs-src DIR] [--limit N]
"""
import argparse
import gzip
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CODE_DIR = os.path.dirname(os.path.dirname(HERE))   # scripts/code
sys.path.insert(0, os.path.join(CODE_DIR, "A2"))
from atlas_read_terms import GAP, merged_intervals, tabix_lines  # noqa: E402

METRICS = ["MML", "NME", "PDR", "CHALM", "MCR", "FDRP", "qFDRP", "RC", "CC", "NRC", "NCC"]
CODE = {ord("1"): 1, ord("0"): -1, ord("."): 0}


def fmt(v):
    return "NA" if v is None or (isinstance(v, float) and not np.isfinite(v)) else repr(float(v))


def main():
    ap = argparse.ArgumentParser()
    for k in ("mhap", "regions", "cpg", "tabix", "out"):
        ap.add_argument(k)
    ap.add_argument("--obs-src", default=os.path.join(CODE_DIR, "mHapCPEL_qfdrp", "src"))
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()
    sys.path.insert(0, a.obs_src)
    import ObservedMetrics as O

    regions = []
    with open(a.regions) as fh:
        next(fh)
        for line in fh:
            c, s, e, g = line.rstrip("\n").split("\t")[:4]
            regions.append((c, int(s), int(e), g))
    if a.limit:
        regions = regions[:a.limit]
    t0 = time.time()
    res = {}
    for chrom in dict.fromkeys(r[0] for r in regions):
        reg = [r for r in regions if r[0] == chrom]
        iv = merged_intervals([(s, e) for _, s, e, _ in reg], GAP)
        rec = [line.split("\t") for line in tabix_lines(a.tabix, a.mhap, chrom, iv)]
        rec.sort(key=lambda f: int(f[1]))
        s = np.array([int(f[1]) for f in rec], dtype=np.int64)
        e = np.array([int(f[2]) for f in rec], dtype=np.int64)
        hap = [np.frombuffer(f[3].encode(), dtype=np.uint8) for f in rec]
        w = np.array([int(f[4]) for f in rec], dtype=np.int64)
        maxspan = int((e - s).max()) if len(rec) else 0
        assert maxspan < GAP, maxspan
        cp = [int(line.split("\t")[1]) for line in
              tabix_lines(a.tabix, a.cpg, chrom, merged_intervals([(x - maxspan - 10, y + 10) for x, y in iv], 1))]
        cp = np.unique(np.array(cp, dtype=np.int64))
        lut = np.zeros(256, dtype=np.int8)
        lut[ord("1")], lut[ord("0")] = 1, -1
        for c, s0, e0, g in reg:
            k0, k1 = np.searchsorted(cp, s0), np.searchsorted(cp, e0, side="right")
            n_cpg = int(k1 - k0)
            lo, hi = np.searchsorted(s, s0 - maxspan), np.searchsorted(s, e0, side="right")
            idx = np.arange(lo, hi)
            idx = idx[e[idx] >= s0]
            rows, counts = [], []
            for j in idx:
                off = np.searchsorted(cp, s[j])
                if off >= cp.size or cp[off] != s[j]:
                    continue                          # read start is not a CpG site of the file
                calls = lut[hap[j]]
                a0, a1 = max(off, k0), min(off + len(calls), k1)
                if a1 <= a0:
                    continue
                x = np.zeros(n_cpg, dtype=np.int8)
                x[a0 - k0:a1 - k0] = calls[a0 - off:a1 - off]
                if not x.any():
                    continue
                rows.append(x)
                counts.append(w[j])
            out = dict(nCpG=n_cpg, nReads=int(sum(counts)))
            if rows:
                X = np.repeat(np.stack(rows), counts, axis=0)
                out.update(O.compute_region_metrics(X))
                if n_cpg >= 4:
                    W = X[:, :4]
                    W = W[(W != 0).all(axis=1)]
                    out["W_nReads"] = len(W)
                    if len(W):
                        out.update({"W_" + k: v for k, v in O.compute_region_metrics(W).items()})
            res[(c, s0, e0)] = out
        print(f"{chrom}: {len(reg)} regions, {len(rec)} records, {time.time() - t0:.0f} s", flush=True)
    cols = ["nCpG", "nReads"] + METRICS + ["W_nReads"] + ["W_" + k for k in METRICS]
    with gzip.open(a.out, "wt") as fh:
        fh.write("\t".join(["chr", "start", "end", "gene"] + cols) + "\n")
        for c, s0, e0, g in regions:
            r = res[(c, s0, e0)]
            vals = [str(r.get(k, 0)) if k in ("nCpG", "nReads", "W_nReads") else fmt(r.get(k)) for k in cols]
            fh.write("\t".join([c, str(s0), str(e0), g] + vals) + "\n")
    print(f"done: {len(regions)} regions in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
