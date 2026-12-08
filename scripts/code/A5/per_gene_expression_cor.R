# A5, item 4: per-gene correlation between promoter methylation and expression across the 171
# CCLE lung cancer lines (Reviewer 1, Comment 6).
#
# Figure 4A correlates methylation with expression across genes within each line. Here each gene
# is taken in turn and its promoter methylation is correlated with its expression across lines.
# Filters as in Figure 4A (CCLE_exp_cor.R, reproduce_submitted.R check 4): MML and MCR where
# tBase > 20, CHALM where K4plus > 20; values of several promoters of one gene averaged; a
# gene-line pair enters when MML, MCR, CHALM and MML + MCR are all available and the gene has
# an expression value. A gene is analysed when at least MIN_LINES lines remain (20; 50 as a
# sensitivity check) and its expression and every metric vary across those lines.
#
# For each gene and metric: Pearson r and two-sided P (t test with n - 2 df), BH over the genes
# of each metric; partial r adjusted for the group (NSCLC or SCLC; residuals from the group
# means, P with n - 3 df); r within the NSCLC lines alone (at least MIN_LINES of them).
# Null: one permutation of the lines applied to the expression of all genes (methylation and its
# missing values kept in place), NPERM times; the same summaries are computed on each.
#
# Outputs in <out>: per_gene_cor.tsv, summary.tsv, by_variability.tsv, null_hist.tsv,
# metric_comparison.tsv, permutations.rds. Needs results/A5_ccle/annotation/promoter_annotation.tsv
# (promoter_annotation.R) for the CpG island shares.
# Usage (from scripts/): Rscript code/A5/per_gene_expression_cor.R [out_dir]

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "results/A5_ccle/per_gene_cor"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
raw <- "data/raw/ccle_expression"
mdir <- file.path(raw, "methylation_CCLE_LUNG")
MIN_LINES <- 20
NPERM <- 200
log <- function(...) cat(sprintf(...), "\n", sep = "")
set.seed(20261208)

# ---- inputs (as reproduce_submitted.R) --------------------------------------------------------
files <- list.files(mdir, "\\.txt$")
samples <- sub("\\.txt$", "", files)
tabs <- lapply(file.path(mdir, files), read.table, header = TRUE, sep = "\t")
bed <- read.table("data/ref/GREATv4.genes.promoter_UD1000.hg19.bed", sep = "\t")
gene <- bed$V5
grab <- function(col) { m <- sapply(tabs, `[[`, col); colnames(m) <- samples; m }
tBase <- grab("tBase"); K4 <- grab("K4plus")
mm20 <- ifelse(tBase > 20, grab("MM"), NA)
mcr20 <- ifelse(tBase > 20, grab("MCR"), NA)
ch20 <- ifelse(K4 > 20, grab("CHALM"), NA)
smp <- read.table(file.path(raw, "sample.txt"), row.names = 1, header = FALSE, sep = " ")
load(file.path(raw, "Exp_raw.RData"))      # Exp
lines <- samples[samples %in% colnames(Exp)]
grp <- smp[lines, "V2"]
stopifnot(length(lines) == 171, all(grp %in% c("NSCLC", "SCLC")))

gmean <- function(M) {   # gene-level mean over promoters, NaN where no promoter has a value
  s <- rowsum(ifelse(is.na(M), 0, M), gene); n <- rowsum((!is.na(M)) * 1, gene)
  s / n
}
G <- list(MML = gmean(mm20[, lines]), MCR = gmean(mcr20[, lines]), CHALM = gmean(ch20[, lines]),
          MML_MCR = gmean((mm20 + mcr20)[, lines]))
genes <- intersect(rownames(G$MML), rownames(Exp))
G <- lapply(G, function(M) M[genes, ])
E <- as.matrix(Exp[genes, lines])
ok <- Reduce(`&`, lapply(G, function(M) !is.na(M) & !is.nan(M))) & !is.na(E)
G <- lapply(G, function(M) { M[!ok] <- NA; M })
n_lines <- rowSums(ok)
log("genes with expression and a promoter: %d; gene-line pairs with all metrics: %d (median %d lines per gene)",
    length(genes), sum(ok), median(n_lines))

# ---- row-wise Pearson r under a common mask ----------------------------------------------------
rowcor <- function(X, Y) {   # X, Y genes x lines with NA in the same places
  mx <- rowMeans(X, na.rm = TRUE); my <- rowMeans(Y, na.rm = TRUE)
  dx <- X - mx; dy <- Y - my
  sxy <- rowSums(dx * dy, na.rm = TRUE); sxx <- rowSums(dx^2, na.rm = TRUE); syy <- rowSums(dy^2, na.rm = TRUE)
  ifelse(sxx > 0 & syy > 0, sxy / sqrt(sxx * syy), NA)
}
rowsd <- function(X) sqrt(rowSums((X - rowMeans(X, na.rm = TRUE))^2, na.rm = TRUE) / (rowSums(!is.na(X)) - 1))
center_by_group <- function(X) {   # residuals from the group means of each gene
  for (g in unique(grp)) { j <- grp == g; X[, j] <- X[, j] - rowMeans(X[, j, drop = FALSE], na.rm = TRUE) }
  X[is.nan(X)] <- NA; X
}
p_of_r <- function(r, df) 2 * pt(-abs(r * sqrt(df / pmax(1 - r^2, 1e-15))), df)
mask <- function(Y) { Y[!ok] <- NA; Y }

metrics <- names(G)
EM <- mask(E)
keep <- n_lines >= MIN_LINES & rowsd(EM) > 0 & Reduce(`&`, lapply(G, function(M) rowsd(M) > 0))
keep[is.na(keep)] <- FALSE
log("genes analysed (at least %d lines, expression and all metrics variable): %d", MIN_LINES, sum(keep))

res <- data.frame(gene = genes, n_lines = n_lines, analysed = keep,
                  mean_MML_MCR = rowMeans(G$MML_MCR, na.rm = TRUE), sd_MML_MCR = rowsd(G$MML_MCR),
                  sd_MML = rowsd(G$MML), mean_exp = rowMeans(EM, na.rm = TRUE), sd_exp = rowsd(EM))
Gc <- lapply(G, center_by_group); Ec <- center_by_group(EM)
ns <- grp == "NSCLC"; n_ns <- rowSums(ok[, ns])
for (k in metrics) {
  r <- rowcor(G[[k]], EM); r[!keep] <- NA
  p <- p_of_r(r, n_lines - 2)
  res[[paste0("r_", k)]] <- r
  res[[paste0("p_", k)]] <- p
  res[[paste0("padj_", k)]] <- p.adjust(p, "BH")
  rp <- rowcor(Gc[[k]], Ec); rp[!keep] <- NA
  res[[paste0("rpartial_", k)]] <- rp
  res[[paste0("padjpartial_", k)]] <- p.adjust(p_of_r(rp, n_lines - 3), "BH")
  rn <- rowcor(G[[k]][, ns], EM[, ns]); rn[!keep | n_ns < MIN_LINES] <- NA
  res[[paste0("rNSCLC_", k)]] <- rn
}
write.table(res, file.path(out, "per_gene_cor.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- summaries ----------------------------------------------------------------------------------
summ <- function(r, padj) {
  r <- r[!is.na(r)]; padj <- padj[!is.na(padj)]
  c(n = length(r), median_r = median(r), q25 = unname(quantile(r, 0.25)), q75 = unname(quantile(r, 0.75)),
    frac_neg = mean(r < 0), frac_abs_lt_0.1 = mean(abs(r) < 0.1), frac_gt_0.1 = mean(r > 0.1),
    frac_lt_m0.3 = mean(r < -0.3), n_sig_neg = sum(padj < 0.05 & r < 0), n_sig_pos = sum(padj < 0.05 & r > 0))
}
# permutation null
breaks <- seq(-1, 1, by = 0.05)
null_counts <- setNames(lapply(metrics, function(k) matrix(0, NPERM, length(breaks) - 1)), metrics)
summ_names <- c("n", "median_r", "q25", "q75", "frac_neg", "frac_abs_lt_0.1", "frac_gt_0.1", "frac_lt_m0.3",
                "n_sig_neg", "n_sig_pos")
null_summ <- setNames(lapply(metrics, function(k) matrix(NA_real_, NPERM, 10, dimnames = list(NULL, summ_names))), metrics)
for (b in seq_len(NPERM)) {
  Ep <- mask(E[, sample(ncol(E))])
  for (k in metrics) {
    r <- rowcor(G[[k]], Ep); r[!keep] <- NA
    padj <- p.adjust(p_of_r(r, n_lines - 2), "BH")
    null_counts[[k]][b, ] <- hist(r[!is.na(r)], breaks = breaks, plot = FALSE)$counts
    null_summ[[k]][b, ] <- summ(r, padj)
  }
}
saveRDS(list(counts = null_counts, summ = null_summ), file.path(out, "permutations.rds"))
S <- do.call(rbind, lapply(metrics, function(k) {
  obs <- summ(res[[paste0("r_", k)]], res[[paste0("padj_", k)]])
  par <- summ(res[[paste0("rpartial_", k)]], res[[paste0("padjpartial_", k)]])
  nul <- colMeans(null_summ[[k]])
  hi <- apply(null_summ[[k]], 2, quantile, 0.975)
  rbind(data.frame(metric = k, set = "observed", t(obs)),
        data.frame(metric = k, set = "adjusted for NSCLC/SCLC", t(par)),
        data.frame(metric = k, set = "permutation mean", t(nul)),
        data.frame(metric = k, set = "permutation 97.5%", t(hi)))
}))
write.table(S, file.path(out, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("\nPer-gene PCC with expression across lines (genes analysed: %d)", sum(keep))
print(transform(S, median_r = round(median_r, 3), q25 = round(q25, 3), q75 = round(q75, 3),
                frac_neg = round(frac_neg, 3), frac_abs_lt_0.1 = round(frac_abs_lt_0.1, 3),
                frac_gt_0.1 = round(frac_gt_0.1, 3), frac_lt_m0.3 = round(frac_lt_m0.3, 3)), row.names = FALSE)
NH <- do.call(rbind, lapply(metrics, function(k) data.frame(metric = k, lo = head(breaks, -1), hi = breaks[-1],
  observed = hist(res[[paste0("r_", k)]][keep], breaks = breaks, plot = FALSE)$counts,
  null_mean = colMeans(null_counts[[k]]))))
write.table(NH, file.path(out, "null_hist.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- sensitivity: at least 50 lines -------------------------------------------------------------
k50 <- keep & n_lines >= 50
r50 <- res$r_MML_MCR[k50]; p50 <- p.adjust(p_of_r(r50, n_lines[k50] - 2), "BH")
log("\nMML + MCR, genes with at least 50 lines: %d; median r %.3f; BH < 0.05 negative %d, positive %d",
    sum(k50), median(r50), sum(p50 < 0.05 & r50 < 0), sum(p50 < 0.05 & r50 > 0))
rn <- res$rNSCLC_MML_MCR; rn <- rn[!is.na(rn)]
log("MML + MCR within NSCLC lines (genes with at least %d NSCLC lines: %d): median r %.3f, r < 0 for %.1f%%",
    MIN_LINES, length(rn), median(rn), 100 * mean(rn < 0))

# ---- by variability of methylation across lines --------------------------------------------------
ann <- read.delim("results/A5_ccle/annotation/promoter_annotation.tsv")
cgi_gene <- tapply(ann$cgi, ann$gene, any)
res$cgi <- unname(cgi_gene[res$gene])
A <- res[keep, ]
A$sd_bin <- cut(A$sd_MML_MCR, c(0, 0.02, 0.05, 0.1, 0.2, Inf), right = FALSE,
                labels = c("<0.02", "0.02-0.05", "0.05-0.1", "0.1-0.2", ">=0.2"))
A$level_bin <- cut(A$mean_MML_MCR, c(-Inf, 0.1, 0.3, 0.7, Inf), right = FALSE,
                   labels = c("<0.1", "0.1-0.3", "0.3-0.7", ">=0.7"))
bin_tab <- function(f, name) do.call(rbind, lapply(split(A, f), function(x) data.frame(
  variable = name, bin = as.character(f[match(x$gene, A$gene)][1]), n = nrow(x),
  median_r = median(x$r_MML_MCR), frac_neg = mean(x$r_MML_MCR < 0),
  frac_sig_neg = mean(x$padj_MML_MCR < 0.05 & x$r_MML_MCR < 0),
  frac_sig_pos = mean(x$padj_MML_MCR < 0.05 & x$r_MML_MCR > 0),
  median_r_MML = median(x$r_MML), median_r_MCR = median(x$r_MCR), median_r_CHALM = median(x$r_CHALM),
  frac_cgi = mean(x$cgi, na.rm = TRUE))))
BV <- rbind(bin_tab(A$sd_bin, "SD of MML + MCR across lines"), bin_tab(A$level_bin, "mean MML + MCR"),
            bin_tab(factor(ifelse(A$cgi, "CGI", "non-CGI")), "CpG island"))
write.table(BV, file.path(out, "by_variability.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("\nMML + MCR by variability and level:"); print(transform(BV, median_r = round(median_r, 3), frac_neg = round(frac_neg, 3),
  frac_sig_neg = round(frac_sig_neg, 3), frac_sig_pos = round(frac_sig_pos, 3), median_r_MML = round(median_r_MML, 3),
  median_r_MCR = round(median_r_MCR, 3), median_r_CHALM = round(median_r_CHALM, 3), frac_cgi = round(frac_cgi, 3)), row.names = FALSE)

# ---- comparison of metrics per gene ---------------------------------------------------------------
sig_any <- with(A, (padj_MML < 0.05) | (padj_MCR < 0.05) | (padj_CHALM < 0.05) | (padj_MML_MCR < 0.05))
cmp <- do.call(rbind, lapply(c("MML", "MCR", "CHALM"), function(k) do.call(rbind, lapply(list(all = rep(TRUE, nrow(A)), sig_any = sig_any), function(sel) {
  d <- A$r_MML_MCR[sel] - A[[paste0("r_", k)]][sel]
  data.frame(versus = k, genes = sum(sel), median_diff = median(d), frac_MML_MCR_more_negative = mean(d < 0),
             p_signed_rank = wilcox.test(d)$p.value)
}))))
cmp$subset <- rep(c("all", "significant for any metric"), 3)
write.table(cmp, file.path(out, "metric_comparison.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("\nPer-gene r of MML + MCR minus r of each metric:"); print(cmp, row.names = FALSE)

pos <- A[A$padj_MML_MCR < 0.05 & A$r_MML_MCR > 0, ]
log("\nSignificant positive genes (MML + MCR): %d; CGI %.1f%% (all analysed %.1f%%); median mean MML + MCR %.2f (all %.2f)",
    nrow(pos), 100 * mean(pos$cgi, na.rm = TRUE), 100 * mean(A$cgi, na.rm = TRUE), median(pos$mean_MML_MCR), median(A$mean_MML_MCR))
log("done -> %s", out)
