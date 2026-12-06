"""A8: share of CpG calls in promoter metrics that lie outside the promoter.

Without -cutReads, mHapSuite stat uses every CpG of a read that overlaps the region
(code/A8/overlap_check.py). This script counts, for each promoter, the CpG calls of the
overlapping reads inside and outside the promoter, checks that their sum equals tBase of the
submitted output, and summarises the outside share.

Usage (from scripts/):
  python code/A8/spillover.py <mhap.gz> <hg19_CpG.gz> <promoter BED> <submitted stat.txt> <out.tsv>
"""
import csv
import gzip
import sys
from collections import defaultdict

import numpy as np


def load_cpg(path):
    pos = defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            c, s = line.split("\t", 2)[:2]
            pos[c].append(int(s))
    return {c: np.asarray(v, dtype=np.int64) for c, v in pos.items()}


def load_mhap(path):
    reads = defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            c, s, e, hap, cnt = line.split("\t")[:5]
            reads[c].append((int(s), int(e), hap, int(cnt)))
    out = {}
    for c, v in reads.items():
        v.sort(key=lambda x: x[0])
        out[c] = (np.array([x[0] for x in v]), np.array([x[1] for x in v]), [x[2] for x in v],
                  np.array([x[3] for x in v]))
    return out


def main():
    mhap, cpgf, bed, sub, out = sys.argv[1:6]
    cpg = load_cpg(cpgf)
    rd = load_mhap(mhap)
    maxspan = max(int(np.max(e - s)) for s, e, _, _ in rd.values())
    submitted = list(csv.DictReader(open(sub), delimiter="\t"))
    rows, bad_len = [], 0
    for i, line in enumerate(open(bed)):
        c, b0, e0 = line.split("\t")[:3]
        ps, pe = int(b0) + 1, int(e0)                # 1-based inclusive, as reported by mHapSuite
        t_in = t_out = m_in = m_out = 0
        if c in rd:
            s, e, haps, cnt = rd[c]
            lo, hi = np.searchsorted(s, ps - maxspan), np.searchsorted(s, pe, side="right")
            for j in range(lo, hi):
                if e[j] < ps:
                    continue
                k0 = np.searchsorted(cpg[c], s[j])
                p = cpg[c][k0:k0 + len(haps[j])]
                if len(p) != len(haps[j]) or p[0] != s[j] or p[-1] != e[j]:
                    bad_len += 1
                    continue
                inside = (p >= ps) & (p <= pe)
                meth = np.frombuffer(haps[j].encode(), dtype=np.uint8) == ord("1")
                t_in += cnt[j] * int(inside.sum())
                t_out += cnt[j] * int((~inside).sum())
                m_in += cnt[j] * int((inside & meth).sum())
                m_out += cnt[j] * int((~inside & meth).sum())
        r = submitted[i]
        rows.append(dict(chr=c, start=ps, end=pe, tBase_submitted=int(r["tBase"]), tBase_in=t_in,
                         tBase_out=t_out, mBase_submitted=int(r["mBase"]), mBase_in=m_in, mBase_out=m_out))
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    t_sub = np.array([r["tBase_submitted"] for r in rows])
    t_in = np.array([r["tBase_in"] for r in rows])
    t_out = np.array([r["tBase_out"] for r in rows])
    m_in = np.array([r["mBase_in"] for r in rows])
    m_out = np.array([r["mBase_out"] for r in rows])
    ok = t_sub == t_in + t_out
    print(f"reads whose CpG positions did not match the CpG file: {bad_len}")
    print(f"promoters with tBase_in + tBase_out == submitted tBase: {ok.sum()} / {len(rows)}")
    use = t_sub >= 10
    share = t_out[use] / t_sub[use]
    print(f"promoters with tBase >= 10: {use.sum()}; CpG calls outside the promoter: "
          f"{t_out[use].sum() / t_sub[use].sum():.4f} overall, per promoter median {np.median(share):.4f}, "
          f"90th percentile {np.quantile(share, 0.9):.4f}, max {share.max():.4f}")
    mm_sub = (m_in + m_out)[use] / t_sub[use]
    mm_in = np.divide(m_in[use], t_in[use], out=np.full(use.sum(), np.nan), where=t_in[use] > 0)
    d = np.abs(mm_sub - mm_in)
    print(f"|MM (all CpGs of overlapping reads) - MM (CpGs in the promoter only)|: median {np.nanmedian(d):.4f}, "
          f"90th percentile {np.nanquantile(d, 0.9):.4f}, share > 0.05: {np.nanmean(d > 0.05):.4f}")


if __name__ == "__main__":
    main()
