# A5: CpG island overlap and CpG content of the 18,549 GREATv4 promoters (TSS +/- 1 kb, hg19).
#
# Inputs: data/ref/GREATv4.genes.promoter_UD1000.hg19.bed (0-based starts, same order as the
#         mHapSuite tables); data/ref/cpgIslandExt.hg19.txt.gz (UCSC table cpgIslandExt, hg19,
#         downloaded 2026-12-08; islands on unplaced and alternative contigs dropped);
#         BSgenome.Hsapiens.UCSC.hg19.
# Output: <out>/promoter_annotation.tsv with one row per promoter: gene, chr, start, end (1-based),
#         cgi_bp (promoter bases inside a CpG island), cgi (cgi_bp > 0), n_CpG, gc (GC fraction),
#         cpg_oe (observed / expected CpG = n_CpG * length / (n_C * n_G)).
# Usage (from scripts/): Rscript code/A5/promoter_annotation.R [out_dir]

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(BSgenome.Hsapiens.UCSC.hg19)
})
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "results/A5_ccle/annotation"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
log <- function(...) cat(sprintf(...), "\n", sep = "")

bed <- read.table("data/ref/GREATv4.genes.promoter_UD1000.hg19.bed", sep = "\t")
pr <- GRanges(bed$V1, IRanges(bed$V2 + 1, bed$V3))
cg <- read.table(gzfile("data/ref/cpgIslandExt.hg19.txt.gz"), sep = "\t", quote = "")
cg <- cg[!grepl("_", cg$V2), ]
cgi <- reduce(GRanges(cg$V2, IRanges(cg$V3 + 1, cg$V4)))
log("promoters: %d; CpG islands (main chromosomes): %d", length(pr), length(cgi))

h <- findOverlaps(pr, cgi)
w <- width(pintersect(pr[queryHits(h)], cgi[subjectHits(h)]))
cgi_bp <- numeric(length(pr))
s <- rowsum(w, queryHits(h))
cgi_bp[as.integer(rownames(s))] <- s[, 1]

seqs <- getSeq(BSgenome.Hsapiens.UCSC.hg19, pr)
nuc <- letterFrequency(seqs, c("C", "G"))
n_cg <- vcountPattern("CG", seqs)
len <- width(pr)
ann <- data.frame(gene = bed$V5, chr = bed$V1, start = bed$V2 + 1, end = bed$V3,
                  cgi_bp = cgi_bp, cgi = cgi_bp > 0, n_CpG = n_cg,
                  gc = (nuc[, "C"] + nuc[, "G"]) / len,
                  cpg_oe = ifelse(nuc[, "C"] * nuc[, "G"] > 0, n_cg * len / (nuc[, "C"] * nuc[, "G"]), NA))
write.table(ann, file.path(out, "promoter_annotation.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("promoters overlapping a CpG island: %d (%.1f%%); median CpG o/e %.3f (CGI %.3f, non-CGI %.3f)",
    sum(ann$cgi), 100 * mean(ann$cgi), median(ann$cpg_oe, na.rm = TRUE),
    median(ann$cpg_oe[ann$cgi], na.rm = TRUE), median(ann$cpg_oe[!ann$cgi], na.rm = TRUE))
log("done -> %s", out)
