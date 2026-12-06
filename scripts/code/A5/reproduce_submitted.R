# A5, step 0: reproduce the submitted CCLE analysis (the original R scripts, not included here) from data/raw.
#
# Same computations as CCLE_methylation_diff.R, CCLE_methylation_diff_summary.R,
# CCLE_methylation_cor.R and CCLE_exp_cor.R (plots left out), with paths relative to scripts/.
# Checks:
#   1. promoter calls (MM, MCR, CHALM, DEG) against data/raw/ccle_expression/promoters.RDA
#   2. Fisher tests against the results recorded in CCLE_methylation_diff_summary.R
#   3. per-sample correlations between metrics (CCLE_methylation_cor.R)
#   4. per-sample correlations with expression against the table in CCLE_exp_cor.R
#   5. direction and thresholds of the expression calls stored in Exp
# Usage (from scripts/): Rscript code/A5/reproduce_submitted.R results/A5_ccle/reproduce_submitted

suppressPackageStartupMessages(library(GenomicRanges))
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "results/A5_ccle/reproduce_submitted"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
raw <- "data/raw/ccle_expression"
mdir <- file.path(raw, "methylation_CCLE_LUNG")
bed_file <- "data/ref/GREATv4.genes.promoter_UD1000.hg19.bed"
log <- function(...) cat(sprintf(...), "\n", sep = "")

# ---- inputs -------------------------------------------------------------------------
files <- list.files(mdir, "\\.txt$")
samples <- sub("\\.txt$", "", files)
tabs <- lapply(file.path(mdir, files), read.table, header = TRUE, sep = "\t")
first <- tabs[[1]]
bed <- read.table(bed_file, header = FALSE, sep = "\t")
stopifnot(all(bed$V1 == first$chr), all(bed$V2 + 1 == first$start), all(bed$V3 == first$end))
gene <- bed$V5
grab <- function(col) sapply(tabs, `[[`, col)
tBase <- grab("tBase"); K4 <- grab("K4plus")
MM <- grab("MM"); MCR <- grab("MCR"); CHALM <- grab("CHALM")
colnames(MM) <- colnames(MCR) <- colnames(CHALM) <- colnames(tBase) <- colnames(K4) <- samples
smp <- read.table(file.path(raw, "sample.txt"), row.names = 1, header = FALSE, sep = " ")
s1 <- rownames(smp)[smp$V2 == "NSCLC"]
s2 <- rownames(smp)[smp$V2 == "SCLC"]
load(file.path(raw, "Exp_raw.RData"))      # Exp
load(file.path(raw, "promoters.RDA"))      # promoters (submitted result)
log("samples: %d (NSCLC %d, SCLC %d); promoters: %d", length(samples), length(s1), length(s2), nrow(MM))

# ---- 1. differential methylation calls (CCLE_methylation_diff.R) ---------------------
row_wilcox_test <- function(M1, M2, min_n = 10) {
  n <- nrow(M1); med1 <- med2 <- p <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    x <- na.omit(M1[i, ]); y <- na.omit(M2[i, ])
    if (length(x) >= min_n && length(y) >= min_n) {
      med1[i] <- median(x); med2[i] <- median(y)
      p[i] <- tryCatch(suppressWarnings(wilcox.test(x, y)$p.value), error = function(e) NA_real_)
    }
  }
  padj <- p.adjust(p, method = "BH"); d <- med1 - med2
  call <- ifelse(!is.na(padj) & padj < 0.05 & d > 0, "Hyper",
                 ifelse(!is.na(padj) & padj < 0.05 & d < 0, "Hypo", "NC"))
  data.frame(median_NSCLC = med1, median_SCLC = med2, diff = d, p = p, padj = padj, call = call)
}
mm10 <- ifelse(tBase >= 10, MM, NA); mcr10 <- ifelse(tBase >= 10, MCR, NA)
ch10 <- ifelse(K4 >= 10, CHALM, NA)
res <- list(MM = row_wilcox_test(mm10[, s1], mm10[, s2]),
            MCR = row_wilcox_test(mcr10[, s1], mcr10[, s2]),
            CHALM = row_wilcox_test(ch10[, s1], ch10[, s2]))
up <- setdiff(rownames(Exp)[Exp$DEG == "Up"], NA)
dn <- setdiff(rownames(Exp)[Exp$DEG == "Down"], NA)
deg <- ifelse(gene %in% up, "Up", ifelse(gene %in% dn, "Dn", "NC"))
calls <- data.frame(chr = first$chr, start = first$start, end = first$end, gene = gene,
                    MM = res$MM$call, MCR = res$MCR$call, CHALM = res$CHALM$call, DEG = deg)
for (k in c("MM", "MCR", "CHALM")) {
  calls[[paste0(k, "_padj")]] <- res[[k]]$padj
  calls[[paste0(k, "_diff")]] <- res[[k]]$diff
  calls[[paste0(k, "_tested")]] <- !is.na(res[[k]]$p)
}
write.table(calls, file.path(out, "promoter_calls.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (k in c("MM", "MCR", "CHALM", "DEG")) {
  agree <- sum(calls[[k]] == mcols(promoters)[[k]])
  log("check 1 %-5s: %d / %d calls identical to promoters.RDA; tested promoters: %s", k, agree,
      nrow(calls), if (k == "DEG") "-" else sum(calls[[paste0(k, "_tested")]]))
}

# ---- 2. Fisher tests (CCLE_methylation_diff_summary.R) -------------------------------
mxg <- function(r1_mm, r1_mcr, c1) {
  r1 <- calls$MM == r1_mm & calls$MCR == r1_mcr
  r2 <- calls$MM == "NC" & calls$MCR == "NC"
  g1 <- calls$DEG == c1; g2 <- calls$DEG == "NC"
  f <- fisher.test(matrix(c(sum(r1 & g1), sum(r1 & g2), sum(r2 & g1), sum(r2 & g2)), 2, 2))
  data.frame(MM = r1_mm, MCR = r1_mcr, DEG = c1, n_class = sum(r1), n_class_DEG = sum(r1 & g1),
             or = unname(f$estimate), p = f$p.value)
}
fis <- rbind(mxg("Hyper", "Hyper", "Dn"), mxg("Hyper", "NC", "Dn"), mxg("NC", "Hyper", "Dn"),
             mxg("Hypo", "Hypo", "Up"), mxg("Hypo", "NC", "Up"), mxg("NC", "Hypo", "Up"))
fis$or_submitted <- c(13.1, 2.74, 9.65, 10.6, 2.78, 4.83)
fis$p_submitted <- c(0, 5.30e-41, 4.03e-40, 1.08e-95, 9.72e-19, 3.98e-15)
write.table(fis, file.path(out, "fisher_tests.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("check 2 Fisher tests (or vs submitted):"); print(fis[, c("MM", "MCR", "DEG", "or", "or_submitted", "p", "p_submitted")])

# ---- 3. correlations between metrics (CCLE_methylation_cor.R) -------------------------
rM <- t(sapply(seq_along(samples), function(i) {
  ok <- !(is.na(mm10[, i]) | is.na(mcr10[, i]) | is.na(ch10[, i]))
  a <- mm10[ok, i]; b <- mcr10[ok, i]; c <- ch10[ok, i]
  c(CHALM_MCR_MM = cor(c, a + b), CHALM_MM = cor(c, a), CHALM_MCR = cor(c, b), MM_MCR = cor(a, b),
    n_promoters = sum(ok))
}))
rownames(rM) <- samples
write.table(rM, file.path(out, "metric_correlations.tsv"), sep = "\t", quote = FALSE)
log("check 3 per-sample PCC between metrics, median over %d samples:", nrow(rM)); print(round(apply(rM, 2, median), 3))

# ---- 4. correlations with expression (CCLE_exp_cor.R) --------------------------------
gmean <- function(v) {   # gene-level mean ignoring NA; NaN when no value (as dplyr mean(na.rm = TRUE))
  s <- rowsum(ifelse(is.na(v), 0, v), gene); n <- rowsum(as.numeric(!is.na(v)), gene)
  setNames((s / n)[, 1], rownames(s))
}
keep <- samples[samples %in% colnames(Exp)]
rE <- t(sapply(keep, function(sn) {
  mm20 <- ifelse(tBase[, sn] > 20, MM[, sn], NA); mcr20 <- ifelse(tBase[, sn] > 20, MCR[, sn], NA)
  ch20 <- ifelse(K4[, sn] > 20, CHALM[, sn], NA)
  g <- cbind(CHALM = gmean(ch20), MML = gmean(mm20), MCR = gmean(mcr20), MCR_MM = gmean(mm20 + mcr20))
  g <- g[stats::complete.cases(g) & !apply(is.nan(g), 1, any), , drop = FALSE]
  common <- intersect(rownames(g), rownames(Exp))
  e <- as.numeric(Exp[common, sn])
  c(apply(g[common, ], 2, function(x) cor(x, e, use = "complete.obs")), n_genes = length(common))
}))
write.table(rE, file.path(out, "expression_correlations.tsv"), sep = "\t", quote = FALSE)
log("check 4 per-sample PCC with expression (submitted: MCR+MM -0.464/-0.464, CHALM -0.447/-0.446, MCR -0.433/-0.453, MML -0.423/-0.423)")
print(round(rbind(mean = colMeans(rE[, 1:4]), median = apply(rE[, 1:4], 2, median)), 3))
w1 <- wilcox.test(rE[, "MCR_MM"], rE[, "CHALM"], paired = TRUE)
w2 <- wilcox.test(rE[, "MCR_MM"], rE[, "MCR"], paired = TRUE)
log("paired Wilcoxon MCR+MM vs CHALM p = %.3g; MCR+MM vs MCR p = %.3g", w1$p.value, w2$p.value)

# ---- 5. expression calls stored in Exp ---------------------------------------------------
X <- as.matrix(Exp[, samples])
d_ns <- rowMeans(X[, s1]) - rowMeans(X[, s2])
log("check 5 Exp$DEG: %s", paste(names(table(Exp$DEG, useNA = "ifany")), table(Exp$DEG, useNA = "ifany"), collapse = ", "))
for (k in c("Up", "Down")) {
  ix <- which(Exp$DEG == k)
  log("  %s genes: mean(NSCLC) - mean(SCLC) > 0 for %d / %d; logFC > 0 for %d; delta > 0 for %d; q_value max %.3g; |logFC| min %.3g",
      k, sum(d_ns[ix] > 0), length(ix), sum(Exp$logFC[ix] > 0), sum(Exp$delta[ix] > 0),
      max(Exp$q_value[ix]), min(abs(Exp$logFC[ix])))
}
nc <- which(Exp$DEG == "NC" | is.na(Exp$DEG))
log("  other genes: q_value < 0.05 and |logFC| >= 1 for %d of %d", sum(Exp$q_value[nc] < 0.05 & abs(Exp$logFC[nc]) >= 1, na.rm = TRUE), length(nc))
log("  cor(logFC, mean NSCLC - mean SCLC) = %.3f; cor(delta, mean NSCLC - mean SCLC) = %.3f",
    cor(Exp$logFC, d_ns, use = "complete.obs"), cor(Exp$delta, d_ns, use = "complete.obs"))
log("done -> %s", out)
