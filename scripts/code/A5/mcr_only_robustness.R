# A5, step 5: robustness of the "MCR only" differentially methylated promoters (DMPs) to the
# definition of "MML unchanged".
#
# Output: Supplementary Table S5.
# Main definition (Figure 4C, Supplementary Table S4): MCR differs (BH adjusted P < 0.05, sign of
# the difference in group means) and MML does not (adjusted P >= 0.05). A reviewer may ask whether
# these promoters are simply MML changes that fall just short of the threshold. Here "MML
# unchanged" is made stricter in two ways:
#   (a) significance: MML adjusted P >= 0.1, 0.2, 0.5, or unadjusted P >= 0.05;
#   (b) effect size: in addition to the main definition, |dMML| < 0.05, 0.02, 0.01, or
#       |dMML| < |dMCR|.
# For every definition: number of promoters, share of the DMPs of that direction (main
# definition), mean dMML and dMCR, differentially expressed genes (DEGs) in the expected and the
# opposite direction, and the odds ratio against promoters unchanged in both MML and MCR (the
# reference set of Supplementary Table S4, kept fixed).
# Also checks whether calling direction by the difference in medians instead of means would
# change any class.
#
# Inputs: results/A5_ccle/decompose_chalm/promoter_differences.tsv (decompose_chalm.R) and the
#         per-line mHapSuite tables and Exp_raw.RData under data/raw/ccle_expression.
# Usage (from scripts/): Rscript code/A5/mcr_only_robustness.R [out_dir]

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "results/A5_ccle/mcr_only_robustness"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
raw <- "data/raw/ccle_expression"
mdir <- file.path(raw, "methylation_CCLE_LUNG")
log <- function(...) cat(sprintf(...), "\n", sep = "")

d <- read.delim("results/A5_ccle/decompose_chalm/promoter_differences.tsv")

# ---- recompute unadjusted P and median differences (same inputs as decompose_chalm.R) --------
files <- list.files(mdir, "\\.txt$")
samples <- sub("\\.txt$", "", files)
tabs <- lapply(file.path(mdir, files), read.table, header = TRUE, sep = "\t")
grab <- function(col) { m <- sapply(tabs, `[[`, col); colnames(m) <- samples; m }
tBase <- grab("tBase")
MM <- ifelse(tBase >= 10, grab("MM"), NA)
MCR <- ifelse(tBase >= 10, grab("MCR"), NA)
smp <- read.table(file.path(raw, "sample.txt"), row.names = 1, sep = " ")
g1 <- rownames(smp)[smp$V2 == "NSCLC"]; g2 <- rownames(smp)[smp$V2 == "SCLC"]
stopifnot(nrow(MM) == nrow(d), length(g1) == 122, length(g2) == 49)
A <- which(d$setA)
p_MM <- rep(NA_real_, nrow(d))
for (i in A) p_MM[i] <- suppressWarnings(wilcox.test(na.omit(MM[i, g1]), na.omit(MM[i, g2]))$p.value)
stopifnot(max(abs(p.adjust(p_MM[A], "BH") - d$padj_MM[A])) < 1e-12)   # same tests as decompose_chalm.R
d$p_MM <- p_MM
rmed <- function(M, g) apply(M[, g], 1, median, na.rm = TRUE)
d$medMM <- rmed(MM, g1) - rmed(MM, g2)
d$medMCR <- rmed(MCR, g1) - rmed(MCR, g2)
d <- d[A, ]
log("set A: %d promoters (NSCLC %d lines, SCLC %d lines)", nrow(d), length(g1), length(g2))

# ---- direction by means versus medians --------------------------------------------------------
sgn_chk <- function(k) {
  sig <- d[[paste0("call_", k)]] != "NC"
  dm <- d[[paste0("d", k)]][sig]; md <- d[[paste0("med", k)]][sig]
  c(significant = sum(sig), median_diff_zero = sum(md == 0), sign_differs = sum(sign(md) != sign(dm) & md != 0))
}
sc <- rbind(MML = sgn_chk("MM"), MCR = sgn_chk("MCR"))
log("\nDirection of significant promoters, mean versus median difference:"); print(sc)
write.table(sc, file.path(out, "direction_mean_vs_median.tsv"), sep = "\t", quote = FALSE)

# ---- DEG calls (adjusted P <= 0.05, |log2 FC| >= 1; Up = higher in NSCLC) ----------------------
load(file.path(raw, "Exp_raw.RData"))
deg <- ifelse(d$gene %in% rownames(Exp)[Exp$DEG %in% "Up"], "Up",
              ifelse(d$gene %in% rownames(Exp)[Exp$DEG %in% "Down"], "Dn", "NC"))

# ---- definitions of "MML unchanged" -----------------------------------------------------------
main_nc <- d$padj_MM >= 0.05
defs <- list(
  "MML adjusted P >= 0.05 (main)" = main_nc,
  "MML adjusted P >= 0.1"         = d$padj_MM >= 0.1,
  "MML adjusted P >= 0.2"         = d$padj_MM >= 0.2,
  "MML adjusted P >= 0.5"         = d$padj_MM >= 0.5,
  "MML unadjusted P >= 0.05"      = d$p_MM >= 0.05,
  "main and |dMML| < 0.05"        = main_nc & abs(d$dMM) < 0.05,
  "main and |dMML| < 0.02"        = main_nc & abs(d$dMM) < 0.02,
  "main and |dMML| < 0.01"        = main_nc & abs(d$dMM) < 0.01,
  "main and |dMML| < |dMCR|"      = main_nc & abs(d$dMM) < abs(d$dMCR))
ref <- d$call_MM == "NC" & d$call_MCR == "NC"           # reference set of Supplementary Table S4
res <- do.call(rbind, lapply(c("Hyper", "Hypo"), function(dir_) {
  want <- if (dir_ == "Hyper") "Dn" else "Up"; other <- if (dir_ == "Hyper") "Up" else "Dn"
  # DMPs of this direction under the main definition: Both + MML only + MCR only
  dmp <- (d$call_MM == dir_ & d$call_MCR %in% c(dir_, "NC")) | (d$call_MM == "NC" & d$call_MCR == dir_)
  do.call(rbind, lapply(names(defs), function(nm) {
    inC <- d$call_MCR == dir_ & defs[[nm]]
    tab <- matrix(c(sum(inC & deg == want), sum(inC & deg == "NC"),
                    sum(ref & deg == want), sum(ref & deg == "NC")), 2, 2)
    f <- fisher.test(tab)
    data.frame(direction = dir_, definition = nm, n = sum(inC), share_of_DMPs = sum(inC) / sum(dmp),
               dMML = mean(d$dMM[inC]), dMCR = mean(d$dMCR[inC]),
               dMML_same_sign = mean(sign(d$dMM[inC]) == sign(d$dMCR[inC])),
               n_expected_DEG = sum(inC & deg == want), n_opposite_DEG = sum(inC & deg == other),
               OR = unname(f$estimate), CI_low = f$conf.int[1], CI_high = f$conf.int[2], p = f$p.value,
               check.names = FALSE)
  }))
}))
log("\nMCR-only promoters under stricter definitions of 'MML unchanged' (reference: unchanged in both)")
print(transform(res, share_of_DMPs = round(share_of_DMPs, 3), dMML = round(dMML, 3), dMCR = round(dMCR, 3),
                dMML_same_sign = round(dMML_same_sign, 2), OR = round(OR, 2), CI_low = round(CI_low, 2),
                CI_high = round(CI_high, 2), p = signif(p, 2)), row.names = FALSE)
write.table(res, file.path(out, "mcr_only_robustness.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# the main row must reproduce Supplementary Table S4
s5 <- read.delim("results/A5_ccle/decompose_chalm/decomposition_enrichment.tsv")
for (dir_ in c("Hyper", "Hypo")) {
  a <- res[res$direction == dir_ & res$definition == names(defs)[1], ]
  b <- s5[s5$direction == dir_ & s5$class == "MCR only", ]
  stopifnot(a$n == b$n, a$n_expected_DEG == b$n_expected_DEG, abs(a$OR - b$OR) < 1e-9)
}
log("main definition reproduces Supplementary Table S4 -> %s", out)
