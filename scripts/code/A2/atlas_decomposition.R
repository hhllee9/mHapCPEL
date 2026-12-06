# A2: sources of the departure of CHALM from MML + MCR in the WGBS atlas (Figure 3).
#
# Inputs (from scripts/):
#   data/raw/atlas_promoter_summary/<group>.tsv.gz  mHapSuite stat output used for Figure 3 (82 groups)
#   results/A2_atlas/terms/<group>.tsv.gz            read-level terms (code/A2/atlas_read_terms.py)
# Rows are the promoters used in Figure 3: CHALM, MCR and MM all reported (K4plus >= 4, nReads >= 10).
#
# With S = MM + MCR (CpG-weighted CHALM over all reads), CHALM as reported (reads with >= 4 CpGs)
# and CHALM_all (read-level CHALM over all reads):
#   S - CHALM = (S - CHALM_all) + (CHALM_all - CHALM) = weighting term + read-filter term.
# Outputs in results/A2_atlas/decomposition/: per_sample.tsv, by_cv.tsv, by_short_share.tsv,
# by_coverage.tsv (reads per promoter), summary.txt.
# Usage (from scripts/): Rscript code/A2/atlas_decomposition.R

out <- "results/A2_atlas/decomposition"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sdir <- "data/raw/atlas_promoter_summary"; tdir <- "results/A2_atlas/terms"
groups <- sub("\\.tsv\\.gz$", "", list.files(sdir, "\\.tsv\\.gz$"))
stopifnot(length(groups) == 82, all(file.exists(file.path(tdir, paste0(groups, ".tsv.gz")))))
log <- function(...) cat(sprintf(...), "\n", sep = "")
pcc <- function(x, y) cor(x, y)

# ---- Figure 3 as submitted: six per-group PCCs (pairwise complete, as in the submitted Atlas_cor.R) and tests ----
cp <- function(x, y) { ok <- complete.cases(x, y); cor(x[ok], y[ok]) }
fig3 <- do.call(rbind, lapply(groups, function(g) {
  s <- read.delim(file.path(sdir, paste0(g, ".tsv.gz")))
  S <- s$MCR + s$ratio_Base
  data.frame(group = g, CHALM_S = cp(s$CHALM, S), MML_S = cp(s$ratio_Base, S), CHALM_MML = cp(s$CHALM, s$ratio_Base),
             MCR_S = cp(s$MCR, S), MCR_CHALM = cp(s$MCR, s$CHALM), MCR_MML = cp(s$MCR, s$ratio_Base))
}))
write.table(fig3, file.path(out, "figure3_pcc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
tests <- do.call(rbind, lapply(list(c("CHALM_S", "MML_S"), c("MML_S", "CHALM_MML"), c("MCR_S", "MCR_CHALM")), function(p) {
  x <- fig3[[p[1]]]; y <- fig3[[p[2]]]
  data.frame(a = p[1], b = p[2], median_a = median(x), median_b = median(y), median_paired_diff = median(x - y),
             a_greater = sum(x > y), n = length(x),
             p_signed_rank = wilcox.test(x, y, paired = TRUE, exact = FALSE)$p.value,
             p_rank_sum = wilcox.test(x, y, exact = FALSE)$p.value)
}))
write.table(tests, file.path(out, "figure3_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cv_breaks <- c(0, 0.3, 0.4, 0.5, 0.6, 0.7, Inf)
sh_breaks <- c(0, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0001)
cov_breaks <- c(10, 50, 100, 200, 500, 1000, Inf)
per <- list(); bycv <- list(); bysh <- list(); bycov <- list(); win <- list()
for (g in groups) {
  s <- read.delim(file.path(sdir, paste0(g, ".tsv.gz")))
  t <- read.delim(file.path(tdir, paste0(g, ".tsv.gz")))
  stopifnot(nrow(s) == nrow(t), all(s$start == t$start), all(s$chr == t$chr))
  for (k in c("nReads", "tBase", "mBase", "cBase", "K4plus", "nMR"))
    if (any(s[[k]] != t[[k]])) stop(sprintf("%s: %s differs at %d promoters", g, k, sum(s[[k]] != t[[k]])))
  use <- !is.na(s$CHALM) & !is.na(s$MCR) & !is.na(s$ratio_Base)          # promoters of Figure 3
  S <- (s$MCR + s$ratio_Base)[use]; CH <- s$CHALM[use]
  CHa <- (t$nMRall / t$nReads)[use]; CHw4 <- (t$wBaseK4 / t$tBaseK4)[use]
  stopifnot(max(abs(S - (t$mBase + t$cBase)[use] / t$tBase[use])) < 1e-8)
  a <- S - CHa; b <- CHa - CH; dd <- S - CH
  cv <- (t$sdN / t$meanN)[use]; short <- (1 - t$K4plus / t$nReads)[use]
  per[[g]] <- data.frame(group = g, n = sum(use), median_reads = median(s$nReads[use]),
    dot_share = sum(t$nDot) / (sum(t$nDot) + sum(t$nReads)),
    short_share = 1 - sum(t$K4plus[use]) / sum(t$nReads[use]),
    pcc_S_CHALM = pcc(S, CH), pcc_S_CHALMall = pcc(S, CHa), pcc_CHALMall_CHALM = pcc(CHa, CH),
    pcc_S_CHALMw4 = pcc(S, CHw4), pcc_CHALMw4_CHALM = pcc(CHw4, CH),
    mean_abs_diff = mean(abs(dd)), mean_abs_weight = mean(abs(a)), mean_abs_filter = mean(abs(b)),
    mean_diff = mean(dd), mean_weight = mean(a), mean_filter = mean(b),
    share_weight = sum(a * dd) / sum(dd^2), share_filter = sum(b * dd) / sum(dd^2))
  f <- function(brk, x) {
    bin <- cut(x, brk, right = FALSE)
    do.call(rbind, lapply(split(seq_along(x), bin), function(i) if (length(i) < 50) NULL else
      data.frame(group = g, bin = as.character(bin[i[1]]), n = length(i), pcc_S_CHALM = pcc(S[i], CH[i]),
                 pcc_S_CHALMall = pcc(S[i], CHa[i]), mean_abs_diff = mean(abs(dd[i])),
                 mean_abs_weight = mean(abs(a[i])), mean_abs_filter = mean(abs(b[i])),
                 sd_S = sd(S[i]))))
  }
  bycv[[g]] <- f(cv_breaks, cv); bysh[[g]] <- f(sh_breaks, short); bycov[[g]] <- f(cov_breaks, s$nReads[use])
  w <- t$nWin > 0
  win[[g]] <- data.frame(group = g, windows = sum(w), max_abs = max(abs(t$S_win - t$CHALM_win)[w]))
}
per <- do.call(rbind, per); bycv <- do.call(rbind, bycv); bysh <- do.call(rbind, bysh); bycov <- do.call(rbind, bycov); win <- do.call(rbind, win)
write.table(per, file.path(out, "per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(bycv, file.path(out, "by_cv.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(bysh, file.path(out, "by_short_share.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(bycov, file.path(out, "by_coverage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(win, file.path(out, "complete_read_windows.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

sink(file.path(out, "summary.txt"), split = TRUE)
log("Figure 3 as submitted (per-group PCC, median over %d groups):", nrow(fig3))
print(round(apply(fig3[, -1], 2, median), 3))
log("Figure 3 comparisons (paired two-sided Wilcoxon signed-rank over groups; rank-sum for reference):")
print(transform(tests, median_a = round(median_a, 4), median_b = round(median_b, 4),
                median_paired_diff = signif(median_paired_diff, 3), p_signed_rank = signif(p_signed_rank, 3),
                p_rank_sum = signif(p_rank_sum, 3)), row.names = FALSE)
log("\nA2 atlas decomposition: %d groups; read-level counts equal mHapSuite output at every promoter", nrow(per))
med <- function(x) sprintf("%.4f (range %.4f to %.4f)", median(x), min(x), max(x))
log("promoters per group (Figure 3 rows): %s", med(per$n))
log("median reads per promoter: %s", med(per$median_reads))
log("reads with an uncalled CpG ('.'), left out by mHapSuite: %s", med(per$dot_share))
log("reads with < 4 CpG sites (left out of CHALM): %s", med(per$short_share))
log("\nPer-group PCC across promoters, median (range) over the 82 groups:")
for (k in grep("^pcc_", names(per), value = TRUE)) log("  %-20s %s", k, med(per[[k]]))
log("\nMean absolute difference, median over groups:")
for (k in c("mean_abs_diff", "mean_abs_weight", "mean_abs_filter", "mean_diff", "mean_weight", "mean_filter"))
  log("  %-16s %s", k, med(per[[k]]))
log("share of sum (S - CHALM)^2 carried by weighting %s, by read filter %s", med(per$share_weight), med(per$share_filter))
log("\nComplete-read windows (first 4 CpGs, reads covering all 4): %d windows, max |S - CHALM| = %g",
    sum(win$windows), max(win$max_abs))
agg <- function(x) aggregate(cbind(n, pcc_S_CHALM, pcc_S_CHALMall, mean_abs_diff, mean_abs_weight, mean_abs_filter, sd_S) ~ bin,
                             data = x, FUN = median)
log("\nBy CV of CpGs per read (median over groups):"); print(agg(bycv), digits = 3, row.names = FALSE)
log("\nBy share of reads with < 4 CpG sites (median over groups):"); print(agg(bysh), digits = 3, row.names = FALSE)
log("\nBy reads per promoter (median over groups):")
print(agg(bycov)[order(as.numeric(sub("^\\[([0-9.e+]+),.*", "\\1", agg(bycov)$bin))), ], digits = 3, row.names = FALSE)
sink()
