# Figure 4A: exact P values of the paired comparisons, and the share of reads that the
# CHALM read filter (reads covering at least K = 4 CpG sites) leaves out.
#
# Inputs: results/A5_ccle/reproduce_submitted/expression_correlations.tsv (per-line PCC with
# expression, written by reproduce_submitted.R) and the mHapSuite stat output of the submitted
# analysis (data/raw/ccle_expression/methylation_CCLE_LUNG/*.txt).
#
# Usage (from scripts/):  Rscript code/A5/figure4a_tests_reads.R [out_dir]

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "results/A5_ccle/figure4a"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Paired tests over cell lines (as in CCLE_exp_cor.R, with exact P values) ----
rM <- read.delim("results/A5_ccle/reproduce_submitted/expression_correlations.tsv",
                 row.names = 1, check.names = FALSE)
tests <- list(c("MCR_MM", "CHALM"), c("MCR_MM", "MCR"), c("MCR_MM", "MML"), c("CHALM", "MML"))
rows <- lapply(tests, function(ab) {
  ok <- complete.cases(rM[[ab[1]]], rM[[ab[2]]])
  x <- rM[[ab[1]]][ok]; y <- rM[[ab[2]]][ok]
  wt <- wilcox.test(x, y, paired = TRUE)
  d <- x - y
  data.frame(a = ab[1], b = ab[2], n_lines = sum(ok),
             median_a = median(x), median_b = median(y),
             median_diff = median(d), q25_diff = unname(quantile(d, 0.25)),
             q75_diff = unname(quantile(d, 0.75)), frac_a_more_negative = mean(d < 0),
             V = unname(wt$statistic), p_signed_rank = wt$p.value)
})
tab <- do.call(rbind, rows)
write.table(tab, file.path(out_dir, "paired_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("Paired two-sided Wilcoxon signed-rank tests over cell lines:")
print(format(tab, digits = 3), row.names = FALSE)

# ---- 2. Reads left out by the CHALM filter ----
# nReads = reads overlapping the promoter; K4plus = those covering >= 4 CpG sites (whole reads,
# no -cutReads). CHALM uses the K4plus reads; MM and MCR use all nReads reads.
files <- list.files("data/raw/ccle_expression/methylation_CCLE_LUNG", "[.]txt$", full.names = TRUE)
acc <- list()
for (f in files) {
  tx <- read.delim(f, colClasses = c("character", rep("numeric", 14)))
  sets <- list(mm_reported = tx$nReads >= 10,           # MM and MCR reported by mHapSuite
               expr_filter = tx$tBase > 20,             # MM/MCR filter of the expression analysis
               expr_both   = tx$tBase > 20 & tx$K4plus > 20)
  for (s in names(sets)) {
    k <- sets[[s]] & !is.na(tx$nReads)
    acc[[length(acc) + 1]] <- data.frame(sample = sub("[.]txt$", "", basename(f)), set = s,
                                         promoters = sum(k), reads = sum(tx$nReads[k]),
                                         reads_k4 = sum(tx$K4plus[k]),
                                         promoters_no_chalm = sum(k & tx$K4plus < 4))
  }
}
per <- do.call(rbind, acc)
per$share_excluded <- 1 - per$reads_k4 / per$reads
write.table(per, file.path(out_dir, "chalm_read_filter_per_line.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
summ <- do.call(rbind, lapply(split(per, per$set), function(d) data.frame(
  set = d$set[1], lines = nrow(d), promoter_line_pairs = sum(d$promoters),
  pooled_share_excluded = 1 - sum(d$reads_k4) / sum(d$reads),
  median_line_share = median(d$share_excluded),
  q25_line_share = unname(quantile(d$share_excluded, 0.25)),
  q75_line_share = unname(quantile(d$share_excluded, 0.75)),
  share_promoters_no_chalm = sum(d$promoters_no_chalm) / sum(d$promoters))))
write.table(summ, file.path(out_dir, "chalm_read_filter_summary.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
message("Reads covering fewer than 4 CpG sites (left out of CHALM):")
print(format(summ, digits = 3), row.names = FALSE)
