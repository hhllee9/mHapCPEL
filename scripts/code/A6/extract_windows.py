"""CCLE RRBS reads at promoter windows, the input of the A6 simulation.

For a random set of well-covered promoters, the script collects the reads of all 171
lung cancer cell lines and picks in each promoter one window of N consecutive CpG
sites, chosen from read coverage only (never from methylation states):

  1. Candidate promoters: GREATv4 promoters (TSS +/- 1 kb, hg19) on autosomes, of genes
     with a single promoter, with nReads >= 20 and K4plus >= 10 in the mHapSuite output
     (data/raw/ccle_expression/methylation_CCLE_LUNG) of at least --min-lines lines,
     and not overlapping another candidate. --n-promoters of them are drawn at random.
  2. Reads: tabix on each cell line's mHap file. A read covers consecutive CpG sites of
     the hg19 CpG list from its start to its end (mHap start and end are the 0-based CpG
     starts of that list, one methylation character per CpG). The part of the read inside
     the promoter is kept; identical reads are collapsed in mHap (count column).
  3. Window: among the windows of N consecutive promoter CpG sites that have at least
     --min-k4 reads covering >= 4 of their CpG sites in at least --min-lines lines (so that
     CHALM is defined there), the one with the most reads covering any of its CpG sites
     (summed over lines), then the leftmost. Promoters without such a window are dropped.

Output (pickle): one record per kept promoter with the gene, coordinates, the window CpG
positions and, for every line, the reads clipped to the window: first CpG index,
number of CpG sites, methylation states (1 = methylated, 0 = unmethylated) and count.
With --survey, statistics for several N are printed instead and nothing is written.

Usage (from ~/CPEL, env cpel; the run of Supplementary S.7):
  python code/A6/extract_windows.py --n-promoters 3000 --N 10 --seed 2026120706 \
      --out results/A6_expression/windows_N10.pkl
  python code/A6/extract_windows.py --n-promoters 300 --survey 6 8 10 12 --seed 1
"""
import argparse
import gzip
import pickle
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

STAT_DIR = "data/raw/ccle_expression/methylation_CCLE_LUNG"
BED = "data/ref/GREATv4.genes.promoter_UD1000.hg19.bed"
SAMPLES = "data/raw/ccle_expression/sample.txt"
MHAP_DIR = "data/interim/ccle_mhap"
CPG = str(Path.home() / "idx" / "CpG" / "hg19_CpG.gz")
FLANK = 1000            # reads overlapping a promoter can start up to this far outside it
K_MIN = 4               # CHALM uses reads covering at least 4 CpG sites (mHapSuite -k4Plus 4)


def read_samples(path):
    s = pd.read_csv(path, sep=r"\s+", header=None, names=["srx", "type"])
    assert s["srx"].str.startswith("SRX").all() and set(s["type"]) == {"NSCLC", "SCLC"}
    return s["srx"].tolist(), s


def candidates(args, samples):
    bed = pd.read_csv(args.bed, sep="\t", header=None, names=["chr", "start", "end", "strand", "gene"])
    nr, k4 = [], []
    for sx in samples:
        d = pd.read_csv(f"{args.stat_dir}/{sx}.txt", sep="\t", usecols=["chr", "start", "nReads", "K4plus"])
        assert len(d) == len(bed) and (d["chr"].values == bed["chr"].values).all() \
            and (d["start"].values == bed["start"].values + 1).all(), f"promoter order differs in {sx}"
        nr.append(d["nReads"].values)
        k4.append(d["K4plus"].values)
    nr, k4 = np.array(nr), np.array(k4)
    lines_ok = ((nr >= 20) & (k4 >= 10)).sum(0)
    auto = bed["chr"].str.fullmatch(r"chr\d+").values
    single = ~bed["gene"].duplicated(keep=False).values
    cand = bed[(lines_ok >= args.min_lines) & auto & single].copy()
    # drop promoters that overlap another candidate (a read would belong to both)
    cand = cand.sort_values(["chr", "start"])
    prev_end = cand.groupby("chr")["end"].shift(1)
    next_start = cand.groupby("chr")["start"].shift(-1)
    cand = cand[~((prev_end > cand["start"]) | (next_start < cand["end"]))]
    print(f"candidate promoters: {len(cand)} (well covered in >= {args.min_lines} lines, autosomal, "
          f"single-promoter genes, no overlap)", flush=True)
    return cand


def cpg_positions(cpg_file, regions):
    """0-based CpG starts in promoter +/- FLANK, per promoter index."""
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
        for r in regions.itertuples():
            fh.write(f"{r.chr}\t{max(0, r.start - FLANK)}\t{r.end + FLANK}\n")
        reg = fh.name
    out = subprocess.run(["tabix", "-R", reg, cpg_file], capture_output=True, text=True, check=True).stdout
    per_chr = defaultdict(set)
    for line in out.splitlines():
        c, s, _ = line.split("\t")
        per_chr[c].add(int(s))
    return {c: np.array(sorted(v)) for c, v in per_chr.items()}


def reads_of_line(mhap, regions_file):
    out = subprocess.run(["tabix", "-R", regions_file, mhap], capture_output=True, text=True, check=True).stdout
    return sorted(set(out.splitlines()))          # tabix -R can repeat a record for adjacent regions


def collect(args, cand, samples):
    """reads[promoter][line] = list of (first promoter CpG index, states array, count)."""
    cpgs = cpg_positions(args.cpg, cand)
    prom = []
    for r in cand.itertuples():
        allc = cpgs[r.chr]
        inside = allc[(allc >= r.start) & (allc < r.end)]
        prom.append(dict(gene=r.gene, chr=r.chr, start=int(r.start), end=int(r.end), strand=r.strand,
                         cpg=inside))
    by_chr = defaultdict(list)
    for i, p in enumerate(prom):
        by_chr[p["chr"]].append(i)
    starts = {c: np.array([prom[i]["start"] for i in ids]) for c, ids in by_chr.items()}
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
        for p in prom:
            fh.write(f"{p['chr']}\t{p['start']}\t{p['end']}\n")
        reg = fh.name
    reads = [defaultdict(list) for _ in prom]
    bad = 0
    for si, sx in enumerate(samples):
        for line in reads_of_line(f"{args.mhap_dir}/{sx}.mhap.gz", reg):
            c, s, e, m, cnt, _ = line.split("\t")
            s, e, cnt = int(s), int(e), int(cnt)
            allc = cpgs[c]
            i0 = np.searchsorted(allc, s)
            if i0 >= len(allc) or allc[i0] != s or i0 + len(m) - 1 >= len(allc) or allc[i0 + len(m) - 1] != e:
                bad += 1
                continue
            pos = allc[i0:i0 + len(m)]
            k = np.searchsorted(starts[c], s, side="right") - 1      # promoter starting at or before s ...
            for j in (k, k + 1):                                    # ... or the next one
                if j < 0 or j >= len(by_chr[c]):
                    continue
                p = prom[by_chr[c][j]]
                keep = (pos >= p["start"]) & (pos < p["end"])
                if not keep.any():
                    continue
                first = int(np.searchsorted(p["cpg"], pos[keep][0]))
                st = np.frombuffer(m.encode(), np.uint8)[keep] - ord("0")
                assert set(np.unique(st)) <= {0, 1}, m
                reads[by_chr[c][j]][si].append((first, st.astype(np.int8), cnt))
        if (si + 1) % 20 == 0:
            print(f"  {si + 1} lines read", flush=True)
    print(f"reads whose CpG count did not match the CpG list: {bad}", flush=True)
    return prom, reads


def window_stats(p_reads, n_cpg, N, n_lines):
    """For every window start j: per line, reads covering >= 1 and >= K_MIN window CpG sites."""
    nw = n_cpg - N + 1
    n1 = np.zeros((nw, n_lines), int)
    n4 = np.zeros((nw, n_lines), int)
    js = np.arange(nw)
    for si, rl in p_reads.items():
        for first, st, cnt in rl:
            last = first + len(st)                                   # exclusive
            cov = np.minimum(last, js + N) - np.maximum(first, js)   # CpG sites of window j covered
            n1[:, si] += cnt * (cov >= 1)
            n4[:, si] += cnt * (cov >= K_MIN)
    return n1, n4


def best_window(p_reads, n_cpg, N, n_lines, min_k4, min_lines):
    """Among the windows with >= min_k4 reads covering >= K_MIN of their CpG sites in >= min_lines lines
    (so that CHALM is defined), the one with the most reads covering any of its CpG sites, then the
    leftmost. Choosing by reads of any length keeps the share of long reads typical of the promoter;
    choosing by long reads would raise it (and favour CHALM). None if no window qualifies."""
    if n_cpg < N:
        return None
    n1, n4 = window_stats(p_reads, n_cpg, N, n_lines)
    good = (n4 >= min_k4).sum(1)
    ok = np.flatnonzero(good >= min_lines)
    if ok.size == 0:
        return None
    j = int(ok[np.argmax(n1[ok].sum(1))])                            # argmax returns the leftmost on ties
    return j, int(good[j]), n1[j], n4[j]


def clip(p_reads, j, N):
    out = {}
    for si, rl in p_reads.items():
        rr = []
        for first, st, cnt in rl:
            a, b = max(first, j), min(first + len(st), j + N)
            if b > a:
                rr.append((a - j, st[a - first:b - first].copy(), cnt))
        if rr:
            out[si] = rr
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stat-dir", default=STAT_DIR)
    ap.add_argument("--bed", default=BED)
    ap.add_argument("--samples", default=SAMPLES)
    ap.add_argument("--mhap-dir", default=MHAP_DIR)
    ap.add_argument("--cpg", default=CPG)
    ap.add_argument("--n-promoters", type=int, required=True)
    ap.add_argument("--N", type=int, default=10)
    ap.add_argument("--min-lines", type=int, default=150)
    ap.add_argument("--min-k4", type=int, default=10)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--survey", type=int, nargs="*")
    ap.add_argument("--out")
    args = ap.parse_args()

    samples, sample_table = read_samples(args.samples)
    cand = candidates(args, samples)
    rng = np.random.default_rng(args.seed)
    pick = np.sort(rng.choice(len(cand), size=min(args.n_promoters, len(cand)), replace=False))
    cand = cand.iloc[pick].sort_values(["chr", "start"])
    prom, reads = collect(args, cand, samples)
    S = len(samples)

    if args.survey:
        lens = np.concatenate([np.repeat([len(st) for _, st, _ in rl], [c for _, _, c in rl])
                               for pr in reads for rl in pr.values() if rl])
        print("CpG sites per read inside the promoter, percentiles 5/25/50/75/95:",
              np.percentile(lens, [5, 25, 50, 75, 95]), f"mean {lens.mean():.2f}, >= 4: {np.mean(lens >= 4):.3f}")
        print("CpG sites per promoter, percentiles 5/50/95:",
              np.percentile([len(p["cpg"]) for p in prom], [5, 50, 95]))
        for N in args.survey:
            kept, med1, med4, share = 0, [], [], []
            for p, pr in zip(prom, reads):
                b = best_window(pr, len(p["cpg"]), N, S, args.min_k4, args.min_lines)
                if b is None:
                    continue
                j, good, n1, n4 = b
                kept += 1
                med1.append(np.median(n1))
                med4.append(np.median(n4))
                share.append(n4.sum() / n1.sum())
            print(f"N = {N}: kept {kept} of {len(prom)} promoters; median over lines of reads covering the window, "
                  f"percentiles 5/50/95 over promoters: >= 1 CpG {np.percentile(med1, [5, 50, 95])}, "
                  f">= 4 CpGs {np.percentile(med4, [5, 50, 95])}; share of window reads with >= 4 window CpGs "
                  f"{np.percentile(share, [5, 50, 95])}", flush=True)
        return

    records = []
    for p, pr in zip(prom, reads):
        b = best_window(pr, len(p["cpg"]), args.N, S, args.min_k4, args.min_lines)
        if b is None:
            continue
        j, good, n1, n4 = b
        records.append(dict(gene=p["gene"], chr=p["chr"], start=p["start"], end=p["end"], strand=p["strand"],
                            n_cpg_promoter=len(p["cpg"]), window_first=j, window_cpg=p["cpg"][j:j + args.N],
                            lines_ok=good, n1=n1, n4=n4, reads=clip(pr, j, args.N)))
    meta = dict(samples=samples, sample_table=sample_table.to_dict("list"), N=args.N, seed=args.seed,
                n_drawn=len(prom), min_lines=args.min_lines, min_k4=args.min_k4, k_min=K_MIN,
                argv=sys.argv)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "wb") as fh:
        pickle.dump(dict(meta=meta, windows=records), fh)
    print(f"kept {len(records)} of {len(prom)} drawn promoters -> {args.out}")


if __name__ == "__main__":
    main()
