"""A2: read-level terms behind the departure of CHALM from MML + MCR in the WGBS atlas (Figure 3).

For one merged cell-type mHap file and the 18,774 promoter regions of Figure 3 (TSS - 500 to
TSS + 499, hg38), recompute from the reads, with the semantics of `mHapSuite stat` (version 2.1,
no -cutReads) established for these files:
  * a read enters a region when it overlaps it (read start <= region end, read end >= region
    start), with all of its CpG sites (code/A8/overlap_check.py);
  * reads whose methylation string contains "." (a CpG site without a call, e.g. the gap between
    the two mates of a pair) are left out of every metric (found here by running mHapSuite on
    single reads; counted as nDot).
Per region:
  nReads, tBase, mBase, cBase   all reads            MM = mBase/tBase, MCR = cBase/tBase
  K4plus, nMR                   reads with >= 4 CpGs CHALM (as reported) = nMR/K4plus
  nMRall                        all reads            CHALM_all = nMRall/nReads
  tBaseK4, wBaseK4              reads with >= 4 CpGs CHALM_w4 = wBaseK4/tBaseK4
  meanN, sdN                    all reads            N_t = number of CpG sites of read t
  nDot                          reads left out because of "."
With I_t = 1 if read t carries a methylated CpG, MM + MCR = sum I_t N_t / sum N_t, so
  (MM + MCR) - CHALM = [MM + MCR - CHALM_all]   (read weighting)
                     + [CHALM_all - CHALM]      (read filter N_t >= 4).
Complete-read check: the first 4 CpG sites inside the region and the reads that cover all 4;
restricted to these 4 sites, CHALM and MM + MCR from the same reads (nWin, S_win, CHALM_win).

Usage: python atlas_read_terms.py <merged.mhap.gz> <regions.tsv> <hg38_CpG.gz> <tabix> <out.tsv.gz> [--limit N]
regions.tsv: chr, start, end, gene (as in the Figure 3 tables; 1-based, inclusive).
"""
import argparse
import gzip
import subprocess
import tempfile

import numpy as np

GAP = 10000          # merge query intervals closer than this, so that no read is reported twice
COUNTS = ("nReads", "tBase", "mBase", "cBase", "K4plus", "nMR", "nMRall", "tBaseK4", "wBaseK4", "nDot", "nWin")


def merged_intervals(iv, gap):
    iv = sorted(iv)
    out = [list(iv[0])]
    for a, b in iv[1:]:
        if a - out[-1][1] < gap:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def tabix_lines(tabix, path, chrom, iv):
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
        fh.write("".join(f"{chrom}\t{max(0, a - 1)}\t{b}\n" for a, b in iv))
        name = fh.name
    return subprocess.run([tabix, "-R", name, path], check=True, capture_output=True, text=True).stdout.splitlines()


def fmt(k, v):
    if isinstance(v, str):
        return v
    return str(int(round(v))) if k in COUNTS else repr(float(v))


def main():
    ap = argparse.ArgumentParser()
    for k in ("mhap", "regions", "cpg", "tabix", "out"):
        ap.add_argument(k)
    ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args()

    regions = []
    with open(a.regions) as fh:
        next(fh)
        for line in fh:
            c, s, e, g = line.rstrip("\n").split("\t")[:4]
            regions.append((c, int(s), int(e), g))
    if a.limit:
        regions = regions[:a.limit]
    res = {}
    n_records = n_dot_records = maxspan_all = 0
    for chrom in dict.fromkeys(r[0] for r in regions):
        reg = [r for r in regions if r[0] == chrom]
        iv = merged_intervals([(s, e) for _, s, e, _ in reg], GAP)
        rec = [line.split("\t") for line in tabix_lines(a.tabix, a.mhap, chrom, iv)]
        rec.sort(key=lambda f: int(f[1]))
        n_records += len(rec)
        s = np.array([int(f[1]) for f in rec]); e = np.array([int(f[2]) for f in rec])
        hap = [f[3] for f in rec]; w = np.array([int(f[4]) for f in rec], dtype=float)
        dot = np.array(["." in h for h in hap]); n_dot_records += int(dot.sum())
        n = np.array([len(h) for h in hap]); m = np.array([h.count("1") for h in hap])
        I = (m > 0).astype(float)
        maxspan = int((e - s).max()) if len(rec) else 0
        maxspan_all = max(maxspan_all, maxspan)
        assert maxspan < GAP, maxspan
        cp = [int(line.split("\t")[1]) for line in
              tabix_lines(a.tabix, a.cpg, chrom, merged_intervals([(x - maxspan - 10, y + 10) for x, y in iv], 1))]
        cp = np.unique(np.array(cp, dtype=np.int64))
        for c, s0, e0, g in reg:
            row = {k: 0 for k in COUNTS}
            row.update(meanN="NA", sdN="NA", S_win="NA", CHALM_win="NA")
            lo, hi = np.searchsorted(s, s0 - maxspan), np.searchsorted(s, e0, side="right")
            idx = np.arange(lo, hi)
            idx = idx[e[idx] >= s0]
            row["nDot"] = w[idx][dot[idx]].sum()
            idx = idx[~dot[idx]]
            if idx.size:
                wi, ni, mi, Ii = w[idx], n[idx], m[idx], I[idx]
                k4 = ni >= 4
                row.update(nReads=wi.sum(), tBase=(wi * ni).sum(), mBase=(wi * mi).sum(),
                           cBase=(wi * Ii * (ni - mi)).sum(), K4plus=wi[k4].sum(), nMR=(wi * Ii)[k4].sum(),
                           nMRall=(wi * Ii).sum(), tBaseK4=(wi * ni)[k4].sum(), wBaseK4=(wi * Ii * ni)[k4].sum())
                mu = (wi * ni).sum() / wi.sum()
                row.update(meanN=mu, sdN=np.sqrt((wi * (ni - mu) ** 2).sum() / wi.sum()))
                k0 = np.searchsorted(cp, s0)
                win = cp[k0:k0 + 4]
                if win.size == 4 and win[-1] <= e0:
                    nw = tw = mw = cw = iw = 0.0
                    for j in idx[(s[idx] <= win[0]) & (e[idx] >= win[-1])]:
                        off = np.searchsorted(cp, s[j])
                        if off >= cp.size or cp[off] != s[j]:
                            continue                     # read start is not a CpG site of the file
                        h = hap[j][k0 - off:k0 - off + 4]
                        if len(h) < 4:
                            continue
                        mm = h.count("1"); ww = w[j]
                        nw += ww; tw += 4 * ww; mw += mm * ww
                        cw += ww * (mm > 0) * (4 - mm); iw += ww * (mm > 0)
                    if nw > 0:
                        row.update(nWin=nw, S_win=(mw + cw) / tw, CHALM_win=iw / nw)
            res[(c, s0, e0)] = row
    cols = ["chr", "start", "end", "gene", *COUNTS[:-2], "meanN", "sdN", "nDot", "nWin", "S_win", "CHALM_win"]
    with gzip.open(a.out, "wt") as out:
        out.write("\t".join(cols) + "\n")
        for c, s0, e0, g in regions:
            row = res[(c, s0, e0)]
            out.write("\t".join([c, str(s0), str(e0), g] + [fmt(k, row[k]) for k in cols[4:]]) + "\n")
    print(f"{a.mhap}: {len(regions)} regions; {n_records} read records ({n_dot_records} with '.'); "
          f"max read span {maxspan_all} bp")


if __name__ == "__main__":
    main()
