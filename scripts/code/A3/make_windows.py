"""Windows of N consecutive promoter CpG sites with their MspI (RRBS) fragments (analysis A3).

For every promoter of the atlas list (Figure 3 of the main text), the script finds
the CpG sites in the promoter, the MspI sites (C^CGG) in the promoter and 400 bp on
each side, and the MspI fragment that carries each CpG site. A window of N
consecutive CpG sites is kept when every one of its CpG sites lies in a fragment of
40 to 220 bp (RRBS size selection) and within L bp of one fragment end, so that an
RRBS read of length L can observe it. One such window is drawn per promoter.

Coordinates are 0-based; a CpG site is given by the position of its C on the plus
strand. A fragment is [fs, fe): it starts at the C of the CGG overhang of one MspI
site and ends two bases after the first C of the next site (fill-in by end repair).

Usage (from scripts/, env cpel):
  python code/A3/make_windows.py data/ref/atlas_promoters_TSS500_hg38.tsv \
      <GRCh38.primary_assembly.genome.fa, with .fai index> \
      results/A3_readplacement/windows.json --N 6 10 --read-length 100 --seed 20261207
"""
import argparse
import json
import re
import sys

import numpy as np

FLANK = 400
FRAG_MIN, FRAG_MAX = 40, 220


def read_fai(path):
    fai = {}
    with open(path + ".fai") as fh:
        for line in fh:
            name, length, offset, lbases, lwidth = line.split("\t")[:5]
            fai[name] = (int(length), int(offset), int(lbases), int(lwidth))
    return fai


def fetch(fh, fai, chrom, start, end):
    """Plus-strand sequence [start, end), 0-based, upper case, clipped to the chromosome."""
    length, offset, lbases, lwidth = fai[chrom]
    start, end = max(0, start), min(length, end)
    b0 = offset + (start // lbases) * lwidth + start % lbases
    b1 = offset + (end // lbases) * lwidth + end % lbases
    fh.seek(b0)
    return start, fh.read(b1 - b0).replace(b"\n", b"").decode().upper()


def promoter_windows(seq, seq_start, p_start, p_end, sizes, L, rng):
    """Return {N: window or None} for one promoter."""
    cpg = np.array([m.start() for m in re.finditer("(?=CG)", seq)], int) + seq_start
    cpg = cpg[(cpg >= p_start) & (cpg <= p_end)]
    msp = np.array([m.start() for m in re.finditer("(?=CCGG)", seq)], int) + seq_start
    out = {N: None for N in sizes}
    if cpg.size == 0 or msp.size < 2:
        return out
    # fragment k runs from msp[k] + 1 to msp[k + 1] + 3 (exclusive)
    k = np.searchsorted(msp + 1, cpg, side="right") - 1
    ok = (k >= 0) & (k < msp.size - 1)
    fs = np.where(ok, msp[np.clip(k, 0, msp.size - 1)] + 1, -1)
    fe = np.where(ok, msp[np.clip(k + 1, 0, msp.size - 1)] + 3, -1)
    flen = fe - fs
    # top-strand read covers [fs, fs + L); bottom-strand read covers [fe - L, fe) and sees the G at c + 1
    cover = ok & (flen >= FRAG_MIN) & (flen <= FRAG_MAX) & ((cpg < fs + L) | (cpg + 1 >= fe - L))
    for N in sizes:
        if cpg.size < N:
            continue
        run = np.convolve(cover.astype(int), np.ones(N, int), mode="valid")
        starts = np.flatnonzero(run == N)
        if starts.size == 0:
            continue
        i = int(rng.choice(starts))
        frags = sorted({(int(fs[j]), int(fe[j])) for j in range(i, i + N)})
        out[N] = dict(cpg=[int(c) for c in cpg[i:i + N]], frags=[list(f) for f in frags],
                      n_eligible=int(starts.size))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("promoters")
    ap.add_argument("fasta")
    ap.add_argument("out")
    ap.add_argument("--N", type=int, nargs="+", default=[6, 10])
    ap.add_argument("--read-length", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20261207)
    a = ap.parse_args()

    rng = np.random.default_rng(a.seed)
    fai = read_fai(a.fasta)
    windows = {str(N): [] for N in a.N}
    n_prom = n_skip = 0
    with open(a.promoters) as ph, open(a.fasta, "rb") as fh:
        header = ph.readline().rstrip("\n").split("\t")
        assert header[:4] == ["chr", "start", "end", "gene"], header
        for line in ph:
            chrom, start, end, gene = line.rstrip("\n").split("\t")[:4]
            if chrom not in fai:
                n_skip += 1
                continue
            n_prom += 1
            start, end = int(start), int(end)
            s0, seq = fetch(fh, fai, chrom, start - FLANK, end + FLANK + 4)
            res = promoter_windows(seq, s0, start, end, a.N, a.read_length, rng)
            for N, w in res.items():
                if w is not None:
                    w.update(chr=chrom, gene=gene)
                    windows[str(N)].append(w)
    meta = dict(promoters=a.promoters, fasta=a.fasta, read_length=a.read_length, seed=a.seed,
                frag_min=FRAG_MIN, frag_max=FRAG_MAX, flank=FLANK, n_promoters=n_prom, n_skipped=n_skip,
                n_windows={k: len(v) for k, v in windows.items()})
    with open(a.out, "w") as fh:
        json.dump(dict(meta=meta, windows=windows), fh)
    print(json.dumps(meta, indent=1))
    for N, ws in windows.items():
        span = np.array([w["cpg"][-1] - w["cpg"][0] for w in ws])
        nf = np.array([len(w["frags"]) for w in ws])
        print(f"N={N}: {len(ws)} windows; span median {np.median(span):.0f} bp "
              f"(IQR {np.percentile(span, 25):.0f}-{np.percentile(span, 75):.0f}); "
              f"fragments per window median {np.median(nf):.0f} (max {nf.max()})", file=sys.stderr)


if __name__ == "__main__":
    main()
