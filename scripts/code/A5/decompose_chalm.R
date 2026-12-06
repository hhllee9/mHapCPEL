# A5, step 1: decomposition of the NSCLC versus SCLC CHALM difference into MM and MCR differences.
#
# For every read set, MM + MCR = CpG-weighted CHALM (S below), so for group means
#   dS = dMM + dMCR   exactly, and equivalently   dMM = dS + (-dMCR):
# a change in methylation level is the sum of a change in the share of CpGs that sit on
# methylated molecules (dS, "more or fewer methylated molecules") and a change in the share of
# methylated CpGs within methylated molecules (-dMCR, "denser or sparser methylated molecules").
# mHapSuite CHALM (read-weighted, reads with >= K CpGs) is reported alongside.
#
# Checks: (1) number of differential promoters for MM, MCR, S and mHapSuite CHALM on the SAME
# promoter set; (2) covariance of dMM and dMCR across promoters; (3) the same by methylation
# level, since S close to 1 forces MCR = 1 - MM; (4) which component goes with expression.
#
# Usage (from scripts/): Rscript code/A5/decompose_chalm.R results/A5_ccle/decompose_chalm

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "results/A5_ccle/decompose_chalm"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
raw <- "data/raw/ccle_expression"
mdir <- file.path(raw, "methylation_CCLE_LUNG")
log <- function(...) cat(sprintf(...), "\n", sep = "")

files <- list.files(mdir, "\\.txt$")
samples <- sub("\\.txt$", "", files)
tabs <- lapply(file.path(mdir, files), read.table, header = TRUE, sep = "\t")
grab <- function(col) { m <- sapply(tabs, `[[`, col); colnames(m) <- samples; m }
tBase <- grab("tBase"); K4 <- grab("K4plus")
MM <- ifelse(tBase >= 10, grab("MM"), NA)         # thresholds as in the submitted analysis
MCR <- ifelse(tBase >= 10, grab("MCR"), NA)
CH <- ifelse(K4 >= 10, grab("CHALM"), NA)
S <- MM + MCR                                       # CpG-weighted CHALM, same reads as MM and MCR
bed <- read.table("data/ref/GREATv4.genes.promoter_UD1000.hg19.bed", sep = "\t")
gene <- bed$V5
smp <- read.table(file.path(raw, "sample.txt"), row.names = 1, sep = " ")
g1 <- rownames(smp)[smp$V2 == "NSCLC"]; g2 <- rownames(smp)[smp$V2 == "SCLC"]
load(file.path(raw, "Exp_raw.RData"))

# ---- per-promoter group differences and Wilcoxon tests ----------------------------------
n_ok <- function(M, g) rowSums(!is.na(M[, g]))
setA <- n_ok(MM, g1) >= 10 & n_ok(MM, g2) >= 10       # MM, MCR and S defined in the same samples
setB <- setA & n_ok(CH, g1) >= 10 & n_ok(CH, g2) >= 10
log("promoters testable: MM/MCR/S %d; also mHapSuite CHALM %d", sum(setA), sum(setB))
dmean <- function(M) rowMeans(M[, g1], na.rm = TRUE) - rowMeans(M[, g2], na.rm = TRUE)
wtest <- function(M, keep) {
  p <- rep(NA_real_, nrow(M))
  for (i in which(keep)) p[i] <- suppressWarnings(wilcox.test(na.omit(M[i, g1]), na.omit(M[i, g2]))$p.value)
  padj <- rep(NA_real_, nrow(M)); padj[keep] <- p.adjust(p[keep], "BH"); padj
}
d <- data.frame(gene = gene, setA = setA, setB = setB,
                dMM = dmean(MM), dMCR = dmean(MCR), dS = dmean(S), dCHALM = dmean(CH),
                base_S = rowMeans(S, na.rm = TRUE), base_MM = rowMeans(MM, na.rm = TRUE))
stopifnot(max(abs(d$dS - d$dMM - d$dMCR)[setA]) < 1e-12)   # additivity of group means
for (k in c("MM", "MCR", "S")) d[[paste0("padj_", k)]] <- wtest(get(k), setA)
d$padj_CHALM <- wtest(CH, setB)
call <- function(p, x) ifelse(!is.na(p) & p < 0.05, ifelse(x > 0, "Hyper", "Hypo"), "NC")
for (k in c("MM", "MCR", "S", "CHALM")) d[[paste0("call_", k)]] <- call(d[[paste0("padj_", k)]], d[[paste0("d", k)]])

# ---- expression difference of the promoter's gene -----------------------------------------
X <- as.matrix(Exp[, samples])
dexp <- rowMeans(X[, g1]) - rowMeans(X[, g2])
d$dExp <- dexp[match(gene, rownames(Exp))]
write.table(d, file.path(out, "promoter_differences.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- 1. counts on the same promoter sets ---------------------------------------------------
cnt <- function(set) sapply(c("MM", "MCR", "S", "CHALM"), function(k) {
  x <- d[set, paste0("call_", k)]; c(Hyper = sum(x == "Hyper"), Hypo = sum(x == "Hypo"))
})
log("\n1. Differential promoters (BH < 0.05), NSCLC versus SCLC")
log("set A (%d promoters, MM/MCR/S):", sum(setA)); print(cnt(setA)[, 1:3])
log("set B (%d promoters, all four):", sum(setB)); print(cnt(setB))

# ---- 2. covariance of the components -------------------------------------------------------
vd <- function(set) {
  a <- d$dMM[set]; b <- d$dMCR[set]
  c(n = sum(set), var_dMM = var(a), var_dMCR = var(b), cov2 = 2 * cov(a, b), var_dS = var(a + b),
    cor_dMM_dMCR = cor(a, b), opposite_sign = mean(sign(a) != sign(b)))
}
log("\n2. Across promoters: var(dS) = var(dMM) + var(dMCR) + 2 cov(dMM, dMCR)")
sigMM <- setA & d$call_MM != "NC"
v2 <- rbind(all_setA = vd(setA), MM_significant = vd(sigMM))
print(signif(v2, 3))
tab <- table(MM = d$call_MM[setA], S = d$call_S[setA])
log("MM call versus S (= MM + MCR) call, set A:"); print(tab)
mmsig <- sigMM & !is.na(d$dS)
share <- abs(d$dS[mmsig]) / (abs(d$dS[mmsig]) + abs(d$dMCR[mmsig]))
log("MM-significant promoters: |dS| / (|dS| + |dMCR|) median %.2f; dS and -dMCR same sign in %.1f%%; |dMCR| > |dS| in %.1f%%",
    median(share, na.rm = TRUE), 100 * mean(sign(d$dS[mmsig]) == sign(-d$dMCR[mmsig])),
    100 * mean(abs(d$dMCR[mmsig]) > abs(d$dS[mmsig])))

# ---- 3. by methylation level (S near 1 forces MCR = 1 - MM) -------------------------------
d$level <- cut(d$base_S, c(-Inf, 0.2, 0.5, 0.8, 0.95, Inf),
               labels = c("S<0.2", "0.2-0.5", "0.5-0.8", "0.8-0.95", ">=0.95"))
lev <- t(sapply(levels(d$level), function(l) {
  set <- setA & d$level == l
  x <- vd(set)
  c(x[c("n", "cor_dMM_dMCR", "opposite_sign")], var_ratio_dS_dMM = unname(x["var_dS"] / x["var_dMM"]),
    MM_sig = sum(d$call_MM[set] != "NC"), MCR_sig = sum(d$call_MCR[set] != "NC"),
    S_sig = sum(d$call_S[set] != "NC"), MM_sig_S_NC = sum(d$call_MM[set] != "NC" & d$call_S[set] == "NC"))
}))
log("\n3. By mean S over all lines (set A)"); print(signif(lev, 3))
write.table(lev, file.path(out, "by_methylation_level.tsv"), sep = "\t", quote = FALSE)

# ---- 4. which component goes with expression ----------------------------------------------
e <- setA & is.finite(d$dExp)
z <- function(x) (x - mean(x)) / sd(x)
log("\n4. Expression difference (mean log2 expression NSCLC - SCLC), %d promoters with a gene in Exp", sum(e))
cors <- sapply(c("dMM", "dMCR", "dS"), function(k) cor(d[[k]][e], d$dExp[e]))
eb <- setB & is.finite(d$dExp)
log("Pearson r with dExp: dMM %.3f, dMCR %.3f, dS %.3f; mHapSuite dCHALM %.3f (set B, n = %d; dMM there %.3f)",
    cors[1], cors[2], cors[3], cor(d$dCHALM[eb], d$dExp[eb]), sum(eb), cor(d$dMM[eb], d$dExp[eb]))
f1 <- lm(z(dExp) ~ z(dS) + z(-dMCR), data = d[e, ])
log("standardized regression dExp ~ dS (more/fewer methylated molecules) + (-dMCR) (denser/sparser):")
print(signif(summary(f1)$coefficients, 3))
log("R2: dS alone %.3f, -dMCR alone %.3f, dMM alone %.3f, both %.3f",
    summary(lm(dExp ~ dS, d[e, ]))$r.squared, summary(lm(dExp ~ dMCR, d[e, ]))$r.squared,
    summary(lm(dExp ~ dMM, d[e, ]))$r.squared, summary(f1)$r.squared)
for (l in c("S<0.2", "0.2-0.5", "0.5-0.8", "0.8-0.95", ">=0.95")) {
  s <- e & d$level == l
  if (sum(s) < 30) next
  f <- lm(z(dExp) ~ z(dS) + z(-dMCR), data = d[s, ])
  cf <- summary(f)$coefficients
  log("  %-9s n = %5d: beta dS %6.3f (p %.2g), beta -dMCR %6.3f (p %.2g), R2 %.3f", l, sum(s),
      cf[2, 1], cf[2, 4], cf[3, 1], cf[3, 4], summary(f)$r.squared)
}
log("done -> %s", out)
