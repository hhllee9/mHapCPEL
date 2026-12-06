# Revised main-text Figure 4 (single column, 3.35 in wide):
#   A  per-line PCC between promoter methylation and expression (the submitted Figure 4A, with
#      exact P values of paired two-sided Wilcoxon signed-rank tests and the label "MML + MCR");
#   B  dMML versus dMCR (NSCLC - SCLC) by mean MML + MCR;
#   C  decomposition of the mean difference in MML + MCR per class of differentially methylated
#      promoters;
#   D  variance of the expression difference explained by the methylation differences.
# Inputs: results/A5_ccle/reproduce_submitted/expression_correlations.tsv (reproduce_submitted.R),
#         results/A5_ccle/figure4a/paired_tests.tsv (figure4a_tests_reads.R),
#         results/A5_ccle/decompose_chalm/promoter_differences.tsv (decompose_chalm.R).
# Usage (from scripts/):  Rscript code/A5/figure4.R [out_dir]

suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggbeeswarm) })
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else "results/A5_ccle/figure4"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

ink <- "#191919"; ink2 <- "#666666"; grid <- "#d0d0d0"
c_mml <- "#257de0"; c_mcr <- "#f47230"
th <- theme_classic(base_size = 6) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2, size = 5),
        axis.line = element_line(colour = ink2, linewidth = 0.25),
        axis.ticks = element_line(colour = ink2, linewidth = 0.25),
        axis.ticks.length = unit(0.6, "mm"),
        strip.background = element_blank(), strip.text = element_text(colour = ink, size = 5.5),
        plot.tag = element_text(face = "bold", size = 8), plot.title = element_text(size = 5.5, hjust = 0.5),
        legend.key.size = unit(2.2, "mm"), legend.text = element_text(size = 5),
        plot.margin = margin(2, 3, 2, 2))
fmt <- function(x) formatC(x, format = "d", big.mark = ",")
sci <- function(p) {            # plotmath label "P = a x 10^b"
  e <- floor(log10(p)); m <- p / 10^e
  sprintf("italic(P) == %.1f %%*%% 10^%d", m, e)
}

# ---- A. per-line PCC with expression -------------------------------------------------------
rM <- read.delim("results/A5_ccle/reproduce_submitted/expression_correlations.tsv", row.names = 1)
grp <- c(MCR_MM = "MML + MCR", CHALM = "CHALM", MCR = "MCR", MML = "MML")
LA <- do.call(rbind, lapply(names(grp), function(k) data.frame(metric = grp[[k]], pcc = rM[[k]])))
LA$metric <- factor(LA$metric, levels = grp)
pt <- read.delim("results/A5_ccle/figure4a/paired_tests.tsv")
pt <- pt[pt$a == "MCR_MM" & pt$b %in% c("CHALM", "MCR", "MML"), ]
pt$x2 <- match(grp[pt$b], grp)
pt <- pt[order(pt$x2), ]
ytop <- max(LA$pcc) + 0.06
pt$y <- ytop + (seq_len(nrow(pt)) - 1) * 0.12
pt$lab <- sapply(pt$p_signed_rank, sci)
set.seed(1)
pA <- ggplot(LA, aes(metric, pcc)) +
  geom_quasirandom(size = 0.35, colour = ink2, alpha = 0.55, width = 0.3, stroke = 0) +
  geom_boxplot(width = 0.55, outlier.shape = NA, fill = NA, colour = ink, linewidth = 0.3) +
  geom_segment(data = pt, aes(x = 1, xend = x2, y = y, yend = y), inherit.aes = FALSE,
               colour = ink, linewidth = 0.25) +
  geom_text(data = pt, aes(x = (1 + x2) / 2, y = y + 0.008, label = lab), inherit.aes = FALSE,
            parse = TRUE, size = 1.75, vjust = 0, colour = ink) +
  scale_y_continuous(breaks = seq(-0.8, 0, 0.2), limits = c(NA, max(pt$y) + 0.1)) +
  labs(x = NULL, y = "PCC with expression\n(one point per cell line)") + th

# ---- B. dMML versus dMCR by methylation level -----------------------------------------------
d <- read.delim("results/A5_ccle/decompose_chalm/promoter_differences.tsv")
A <- d[d$setA, ]
labs5 <- c("below 0.2", "0.2 to 0.5", "0.5 to 0.8", "0.8 to 0.95", "0.95 to 1")
A$level <- cut(A$base_S, c(-Inf, 0.2, 0.5, 0.8, 0.95, Inf), labels = labs5)
ann <- do.call(rbind, lapply(split(A, A$level), function(x)
  data.frame(level = x$level[1], r = cor(x$dMM, x$dMCR), n = nrow(x))))
ann$label <- sprintf("%s\nr = %.2f, n = %s", ann$level, ann$r, fmt(ann$n))
A$facet <- factor(ann$label[match(A$level, ann$level)], levels = ann$label)
pB <- ggplot(A, aes(dMM, dMCR)) +
  geom_hline(yintercept = 0, colour = grid, linewidth = 0.25) +
  geom_vline(xintercept = 0, colour = grid, linewidth = 0.25) +
  geom_abline(slope = -1, intercept = 0, linetype = "dashed", colour = ink2, linewidth = 0.25) +
  geom_point(size = 0.2, alpha = 0.3, colour = c_mml, stroke = 0) +
  facet_wrap(~facet, ncol = 3) +
  scale_x_continuous(breaks = c(-0.4, 0, 0.4)) +
  scale_y_continuous(breaks = c(-0.1, 0, 0.1, 0.2)) +
  coord_cartesian(xlim = c(-0.55, 0.55), ylim = c(-0.13, 0.24)) +
  labs(title = "Mean MML + MCR of the promoter", x = expression(Delta * "MML (NSCLC" - "SCLC)"),
       y = expression(Delta * "MCR (NSCLC" - "SCLC)")) +
  th + theme(panel.spacing.x = unit(2.5, "mm"), panel.spacing.y = unit(1.5, "mm"),
             strip.text = element_text(size = 5, lineheight = 0.95, margin = margin(1, 0, 1, 0)))

# ---- C. decomposition at differentially methylated promoters ---------------------------------
cls <- function(dir_, mm, mcr) {
  ifelse(mm == dir_ & mcr == dir_, "Both",
         ifelse(mm == dir_ & mcr == "NC", "MML only", ifelse(mm == "NC" & mcr == dir_, "MCR only", NA)))
}
B <- rbind(data.frame(direction = "Hyper in NSCLC", class = cls("Hyper", A$call_MM, A$call_MCR), A[, c("dMM", "dMCR", "dS")]),
           data.frame(direction = "Hypo in NSCLC", class = cls("Hypo", A$call_MM, A$call_MCR), A[, c("dMM", "dMCR", "dS")]))
B <- B[!is.na(B$class), ]
B$class <- factor(B$class, levels = c("Both", "MML only", "MCR only"))
sumB <- do.call(rbind, lapply(split(B, list(B$direction, B$class), drop = TRUE), function(x)
  data.frame(direction = x$direction[1], class = x$class[1], n = nrow(x), dMML = mean(x$dMM),
             dMCR = mean(x$dMCR), dS = mean(x$dS))))
sumB$xlab <- paste0(sumB$class, " (", fmt(sumB$n), ")")
sumB$xlab <- factor(sumB$xlab, levels = rev(unique(sumB$xlab[order(sumB$direction, sumB$class)])))
longB <- rbind(data.frame(sumB[, c("direction", "xlab")], component = "MML", value = sumB$dMML),
               data.frame(sumB[, c("direction", "xlab")], component = "MCR", value = sumB$dMCR))
longB$component <- factor(longB$component, levels = c("MML", "MCR"))
pC <- ggplot(longB, aes(value, xlab)) +
  geom_vline(xintercept = 0, colour = ink2, linewidth = 0.25) +
  geom_col(aes(fill = component), width = 0.62, colour = "white", linewidth = 0.3) +
  geom_point(data = sumB, aes(x = dS, shape = "S"), size = 1.1, colour = ink) +
  facet_wrap(~direction, ncol = 1, scales = "free") +
  scale_fill_manual(values = c(MML = c_mml, MCR = c_mcr), name = NULL,
                    labels = c(expression(Delta * "MML"), expression(Delta * "MCR"))) +
  scale_shape_manual(values = c(S = 18), name = NULL,
                     labels = expression(Delta * "MML" + Delta * "MCR")) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.08)), n.breaks = 4) +
  labs(y = NULL, x = "Mean difference\n(NSCLC - SCLC)") +
  th + theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0),
             legend.box.spacing = unit(0.5, "mm"), legend.spacing.x = unit(0.5, "mm"),
             panel.spacing.y = unit(1.5, "mm"))

# ---- D. variance of the expression difference explained ----------------------------------------
E <- A[is.finite(A$dExp), ]
r2 <- function(f) summary(lm(f, data = E))$r.squared
D <- data.frame(model = c("MML", "MML + MCR", "MCR", "MML and MCR"),
                R2 = c(r2(dExp ~ dMM), r2(dExp ~ dS), r2(dExp ~ dMCR), r2(dExp ~ dMM + dMCR)))
D$model <- factor(D$model, levels = rev(D$model))
pD <- ggplot(D, aes(R2, model)) +
  geom_col(width = 0.6, fill = c_mml) +
  geom_text(aes(label = sprintf("%.3f", R2)), hjust = -0.15, size = 1.75, colour = ink) +
  scale_x_continuous(expand = expansion(mult = c(0, 0)), limits = c(0, 0.25), breaks = c(0, 0.1, 0.2)) +
  coord_cartesian(clip = "off") +
  labs(y = NULL, x = "Variance of \u0394expression\nexplained (R\u00b2)") +
  th + theme(plot.margin = margin(2, 9, 2, 2))

fig <- pA / pB / (pC | pD + plot_layout(widths = c(1.45, 1))) +
  plot_layout(heights = c(1.25, 1.75, 1.3)) + plot_annotation(tag_levels = "A")
ggsave(file.path(out, "Figure4.pdf"), fig, width = 3.35, height = 5.9, device = cairo_pdf)
ggsave(file.path(out, "Figure4.png"), fig, width = 3.35, height = 5.9, dpi = 600)
cat(sprintf("Figure 4 -> %s; per-gene expression difference available for %s promoters\n",
            file.path(out, "Figure4.pdf"), fmt(nrow(E))))
print(ann[, c("level", "r", "n")], row.names = FALSE)
print(transform(D, R2 = round(R2, 3)), row.names = FALSE)
