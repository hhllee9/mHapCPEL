# A5, step 2: draft figure and numbers for the decomposition dCHALM = dMML + dMCR (NSCLC - SCLC).
# Input: results/A5_ccle/decompose_chalm/promoter_differences.tsv (code/A5/decompose_chalm.R).
# Output: figure_decomposition.pdf/.png and decomposition_numbers.tsv in the same directory.
# Usage (from scripts/): Rscript code/A5/figure_decomposition.R

suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
dir <- "results/A5_ccle/decompose_chalm"
d <- read.delim(file.path(dir, "promoter_differences.tsv"))
A <- d[d$setA, ]
ink <- "#191919"; ink2 <- "#666666"; c_mml <- "#257de0"; c_mcr <- "#f47230"
th <- theme_classic(base_size = 8) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2),
        axis.line = element_line(colour = ink2, linewidth = 0.3), axis.ticks = element_line(colour = ink2, linewidth = 0.3),
        strip.background = element_blank(), strip.text = element_text(colour = ink, size = 7),
        plot.tag = element_text(face = "bold", size = 10), legend.key.size = unit(3, "mm"))
num <- list()

# ---- A. dMML versus dMCR by methylation level ----------------------------------------------
lv <- c("S<0.2", "0.2-0.5", "0.5-0.8", "0.8-0.95", ">=0.95")
lab <- c("below 0.2", "0.2 to 0.5", "0.5 to 0.8", "0.8 to 0.95", "0.95 to 1")
A$level <- cut(A$base_S, c(-Inf, 0.2, 0.5, 0.8, 0.95, Inf), labels = paste("MML + MCR", lab))
fmt <- function(x) formatC(x, format = "d", big.mark = ",")
ann <- do.call(rbind, lapply(split(A, A$level), function(x)
  data.frame(level = x$level[1], r = cor(x$dMM, x$dMCR), n = nrow(x))))
ann$label <- sprintf("r = %.2f\nn = %s", ann$r, fmt(ann$n))
pA <- ggplot(A, aes(dMM, dMCR)) +
  geom_hline(yintercept = 0, colour = "#d0d0d0", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "#d0d0d0", linewidth = 0.3) +
  geom_abline(slope = -1, intercept = 0, linetype = "dashed", colour = ink2, linewidth = 0.3) +
  geom_point(size = 0.35, alpha = 0.3, colour = c_mml, stroke = 0) +
  geom_text(data = ann, aes(x = -Inf, y = -Inf, label = label), hjust = -0.08, vjust = -0.25,
            size = 2.3, colour = ink, lineheight = 0.9) +
  facet_wrap(~level, nrow = 1) +
  scale_x_continuous(breaks = c(-0.4, 0, 0.4)) +
  labs(x = expression(Delta * "MML (NSCLC" - "SCLC)"), y = expression(Delta * "MCR")) +
  th + theme(panel.spacing.x = unit(4, "mm"))
num$A <- ann[, c("level", "r", "n")]

# ---- B. decomposition at differentially methylated promoters ---------------------------
cls <- function(dir_, mm, mcr) {
  ifelse(mm == dir_ & mcr == dir_, "Both",
         ifelse(mm == dir_ & mcr == "NC", "MML only", ifelse(mm == "NC" & mcr == dir_, "MCR only", NA)))
}
B <- rbind(data.frame(direction = "Hypermethylated in NSCLC", class = cls("Hyper", A$call_MM, A$call_MCR), A[, c("dMM", "dMCR", "dS", "dExp", "padj_MM", "call_MM", "call_MCR")]),
           data.frame(direction = "Hypomethylated in NSCLC", class = cls("Hypo", A$call_MM, A$call_MCR), A[, c("dMM", "dMCR", "dS", "dExp", "padj_MM", "call_MM", "call_MCR")]))
B <- B[!is.na(B$class), ]
B$class <- factor(B$class, levels = c("Both", "MML only", "MCR only"))
B$direction <- factor(B$direction, levels = c("Hypermethylated in NSCLC", "Hypomethylated in NSCLC"),
                      labels = c("Hyper in NSCLC", "Hypo in NSCLC"))
sumB <- do.call(rbind, lapply(split(B, list(B$direction, B$class), drop = TRUE), function(x)
  data.frame(direction = x$direction[1], class = x$class[1], n = nrow(x), dMML = mean(x$dMM),
             dMCR = mean(x$dMCR), dS = mean(x$dS), share_MCR = mean(x$dMCR) / mean(x$dS))))
sumB$xlab <- paste0(sub(" only", "\nonly", sumB$class), "\n(", fmt(sumB$n), ")")
sumB$xlab <- factor(sumB$xlab, levels = unique(sumB$xlab[order(sumB$direction, sumB$class)]))
longB <- rbind(data.frame(sumB[, c("direction", "class", "xlab")], component = "MML", value = sumB$dMML),
               data.frame(sumB[, c("direction", "class", "xlab")], component = "MCR", value = sumB$dMCR))
longB$component <- factor(longB$component, levels = c("MML", "MCR"))
pB <- ggplot(longB, aes(xlab, value)) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
  geom_col(aes(fill = component), width = 0.62, colour = "white", linewidth = 0.4) +
  geom_point(data = sumB, aes(y = dS, shape = "MML + MCR"), size = 1.6, colour = ink) +
  facet_wrap(~direction, scales = "free") +
  scale_fill_manual(values = c(MML = c_mml, MCR = c_mcr), name = NULL,
                    labels = c(expression(Delta * "MML"), expression(Delta * "MCR"))) +
  scale_shape_manual(values = c("MML + MCR" = 18), name = NULL,
                     labels = expression(Delta * "MML" + Delta * "MCR")) +
  scale_y_continuous(expand = expansion(mult = c(0.12, 0.15))) +
  labs(x = "Differentially methylated promoters (n)", y = "Mean difference (NSCLC - SCLC)") +
  th + theme(legend.position = "bottom", legend.box = "horizontal")
num$B <- sumB

# ---- C. variance of the expression difference explained -----------------------------------
E <- A[is.finite(A$dExp), ]
r2 <- function(f) summary(lm(f, data = E))$r.squared
C <- data.frame(model = c("MML", "MML +\nMCR", "MCR", "MML, MCR\n(two terms)"),
                R2 = c(r2(dExp ~ dMM), r2(dExp ~ dS), r2(dExp ~ dMCR), r2(dExp ~ dMM + dMCR)))
C$model <- factor(C$model, levels = C$model)
pC <- ggplot(C, aes(model, R2)) +
  geom_col(width = 0.6, fill = c_mml) +
  geom_text(aes(label = sprintf("%.3f", R2)), vjust = -0.4, size = 2.3, colour = ink) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = expression("Predictor of " * Delta * "expression"), y = expression("Variance explained (" * R^2 * ")")) + th
num$C <- C
sp <- sapply(c("dMM", "dMCR", "dS"), function(k) cor(E[[k]], E$dExp, method = "spearman"))

fig <- pA / (pB | pC + plot_layout(widths = c(1.5, 1))) + plot_layout(heights = c(1, 1.15)) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(dir, "figure_decomposition.pdf"), fig, width = 7.2, height = 5.6)
ggsave(file.path(dir, "figure_decomposition.png"), fig, width = 7.2, height = 5.6, dpi = 200)

# ---- numbers for the text: enrichment among DEGs and direction agreement ---------------------
# gene-level DEG calls stored in Exp (q <= 0.05, |logFC| >= 1; Up = higher in NSCLC)
load("data/raw/ccle_expression/Exp_raw.RData")
degA <- ifelse(A$gene %in% rownames(Exp)[Exp$DEG %in% "Up"], "Up",
               ifelse(A$gene %in% rownames(Exp)[Exp$DEG %in% "Down"], "Dn", "NC"))
enr <- do.call(rbind, lapply(c("Hyper", "Hypo"), function(dir_) {
  want <- if (dir_ == "Hyper") "Dn" else "Up"
  other <- if (dir_ == "Hyper") "Up" else "Dn"
  k <- cls(dir_, A$call_MM, A$call_MCR)
  ref <- A$call_MM == "NC" & A$call_MCR == "NC"
  do.call(rbind, lapply(c("Both", "MML only", "MCR only"), function(cl) {
    inC <- !is.na(k) & k == cl
    tab <- matrix(c(sum(inC & degA == want), sum(inC & degA == "NC"),
                    sum(ref & degA == want), sum(ref & degA == "NC")), 2, 2)
    f <- fisher.test(tab)
    data.frame(direction = dir_, class = cl, n = sum(inC), n_expected_DEG = sum(inC & degA == want),
               n_opposite_DEG = sum(inC & degA == other),
               concordant_fraction = sum(inC & degA == want) / sum(inC & degA != "NC"),
               OR = unname(f$estimate), CI_low = f$conf.int[1], CI_high = f$conf.int[2], p = f$p.value)
  }))
}))
num$enrichment <- enr
cat("A. r(dMML, dMCR) by level\n"); print(num$A, row.names = FALSE)
cat("\nB. mean components per DMP class\n"); print(transform(num$B, dMML = signif(dMML, 3), dMCR = signif(dMCR, 3), dS = signif(dS, 3), share_MCR = round(share_MCR, 2)), row.names = FALSE)
cat("\nC. R2 of the expression difference\n"); print(transform(C, R2 = round(R2, 3)), row.names = FALSE)
cat(sprintf("Spearman with dExp: dMML %.3f, dMCR %.3f, dMML + dMCR %.3f\n", sp[1], sp[2], sp[3]))
cat("\nEnrichment among DEGs (expected direction) versus promoters NC for both\n")
print(transform(enr, concordant_fraction = round(concordant_fraction, 3), OR = round(OR, 2), CI_low = round(CI_low, 2), CI_high = round(CI_high, 2), p = signif(p, 3)), row.names = FALSE)
cat(sprintf("\nCHALM_w = MML + MCR at all set A promoters: mean share of dS carried by dMCR, MML-significant promoters: %.2f\n",
            with(A[A$call_MM != "NC", ], median(dMCR / dS, na.rm = TRUE))))
write.table(enr, file.path(dir, "decomposition_enrichment.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(sumB, file.path(dir, "decomposition_by_class.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
