# A2: Figure 3 (A and B) and Supplementary Figure S5.1 from results/A2_atlas/decomposition.
#   Figure 3A: the six per-group PCCs of the submitted Figure 3, with the paired two-sided Wilcoxon
#     signed-rank tests of figure3_tests.tsv in place of the submitted stars.
#   Figure 3B (single column): mean absolute departure of CHALM from MML + MCR per promoter, and its
#     read-weighting and read-filter terms, by the share of reads with fewer than 4 CpG sites and by
#     the coefficient of variation of the number of CpG sites per read (median over the 82 groups,
#     bars: interquartile range).
#   Supplementary Figure S5.1: (A) per-group PCC of MML + MCR with CHALM computed in different ways;
#     (B) per-group mean of the signed terms; (C) the terms of Figure 3B by reads per promoter.
# Usage (from scripts/): Rscript code/A2/figure3b_s5.R

suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(ggbeeswarm) })
dir <- "results/A2_atlas/decomposition"; out <- "results/A2_atlas/figures"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
ink <- "#191919"; ink2 <- "#666666"; c_w <- "#257de0"; c_f <- "#f47230"
th <- theme_classic(base_size = 6) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2, size = 5),
        axis.line = element_line(colour = ink2, linewidth = 0.25), axis.ticks = element_line(colour = ink2, linewidth = 0.25),
        axis.ticks.length = unit(0.6, "mm"), strip.background = element_blank(),
        strip.text = element_text(colour = ink, size = 5.5), plot.tag = element_text(face = "bold", size = 8),
        legend.key.size = unit(2.4, "mm"), legend.text = element_text(size = 5), legend.title = element_blank(),
        plot.margin = margin(2, 3, 2, 2))

# ---- Figure 3B -------------------------------------------------------------------------------------
mid <- list(short = c("[0,0.1)" = 0.05, "[0.1,0.2)" = 0.15, "[0.2,0.3)" = 0.25, "[0.3,0.5)" = 0.4,
                      "[0.5,0.7)" = 0.6, "[0.7,1)" = 0.85),
            cv = c("[0,0.3)" = 0.25, "[0.3,0.4)" = 0.35, "[0.4,0.5)" = 0.45, "[0.5,0.6)" = 0.55,
                   "[0.6,0.7)" = 0.65, "[0.7,Inf)" = 0.8))
lab <- c(short = "Share of reads with < 4 CpGs", cv = "CV of CpGs per read")
terms <- c(mean_abs_diff = "MML + MCR − CHALM", mean_abs_weight = "Read weighting",
           mean_abs_filter = "Read filter")
long <- do.call(rbind, lapply(c("short", "cv"), function(k) {
  x <- read.delim(file.path(dir, if (k == "short") "by_short_share.tsv" else "by_cv.tsv"))
  do.call(rbind, lapply(names(terms), function(v) {
    s <- aggregate(x[[v]], list(bin = x$bin), function(z) quantile(z, c(0.25, 0.5, 0.75)))
    data.frame(axis = lab[[k]], term = terms[[v]], x = unname(mid[[k]][s$bin]),
               lo = s$x[, 1], med = s$x[, 2], hi = s$x[, 3])
  }))
}))
stopifnot(!anyNA(long$x))
long$term <- factor(long$term, levels = terms); long$axis <- factor(long$axis, levels = lab)
pB <- ggplot(long, aes(x, med, colour = term, shape = term)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.3) +
  geom_line(linewidth = 0.35) + geom_point(size = 1.1, stroke = 0.3) +
  facet_wrap(~axis, nrow = 1, scales = "free_x", strip.position = "bottom") +
  scale_colour_manual(values = setNames(c(ink, c_w, c_f), terms)) +
  scale_shape_manual(values = setNames(c(16, 17, 15), terms)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Mean absolute difference\nper promoter") +
  th + theme(strip.placement = "outside", strip.text = element_text(size = 5.5, margin = margin(1, 0, 0, 0)),
             legend.position = "top", legend.margin = margin(0, 0, -4, 0), panel.spacing.x = unit(3, "mm"))
ggsave(file.path(out, "Figure3B.pdf"), pB, width = 3.35, height = 1.75, device = cairo_pdf)
ggsave(file.path(out, "Figure3B.png"), pB, width = 3.35, height = 1.75, dpi = 600)

# ---- Figure 3 (A and B) -----------------------------------------------------------------------------
f3 <- read.delim(file.path(dir, "figure3_pcc.tsv")); tt <- read.delim(file.path(dir, "figure3_tests.tsv"))
boxes <- c(CHALM_S = "CHALM ~\nMML + MCR", MML_S = "MML ~\nMML + MCR", CHALM_MML = "CHALM ~\nMML",
           MCR_S = "MCR ~\nMML + MCR", MCR_CHALM = "MCR ~\nCHALM", MCR_MML = "MCR ~\nMML")
L <- do.call(rbind, lapply(names(boxes), function(k) data.frame(k = k, pcc = f3[[k]])))
L$x <- match(L$k, names(boxes))
med <- data.frame(x = seq_along(boxes), m = sapply(names(boxes), function(k) median(f3[[k]])),
                  lo = sapply(names(boxes), function(k) min(f3[[k]])))
med$lab <- gsub("-", "\u2212", sprintf("%.2f", med$m))
pval <- function(a, b) {
  p <- tt$p_signed_rank[tt$a == a & tt$b == b]; stopifnot(length(p) == 1)
  e <- floor(log10(p)); sprintf("italic(P)==%.1f%%*%%10^%d", p / 10^e, e)
}
br <- data.frame(x1 = c(1, 2, 4), x2 = c(2, 3, 5), y = c(1.1, 1.28, 0.2),
                 lab = c(pval("CHALM_S", "MML_S"), pval("MML_S", "CHALM_MML"), pval("MCR_S", "MCR_CHALM")))
set.seed(1)
pA3 <- ggplot(L, aes(x, pcc)) +
  geom_hline(yintercept = 0, colour = "#d9d9d9", linewidth = 0.25) +
  geom_quasirandom(aes(group = x), size = 0.35, colour = ink2, alpha = 0.55, width = 0.22, stroke = 0) +
  geom_boxplot(aes(group = x), width = 0.55, outlier.shape = NA, fill = NA, colour = ink, linewidth = 0.3) +
  geom_text(data = med, aes(x, lo - 0.08, label = lab), size = 1.9, colour = ink, vjust = 1) +
  geom_segment(data = br, aes(x = x1, xend = x2, y = y, yend = y), colour = ink2, linewidth = 0.25) +
  geom_text(data = br, aes(x = (x1 + x2) / 2, y = y + 0.03, label = lab), parse = TRUE, size = 1.8,
            colour = ink, vjust = 0) +
  scale_x_continuous(breaks = seq_along(boxes), labels = unname(boxes), expand = expansion(add = 0.4)) +
  scale_y_continuous(breaks = c(-0.5, 0, 0.5, 1), limits = c(-0.95, 1.42)) +
  labs(x = NULL, y = "PCC across promoters") +
  th + theme(axis.text.x = element_text(size = 4.6, lineheight = 0.9))
f3all <- pA3 / pB + plot_layout(heights = c(1.3, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(out, "Figure3.pdf"), f3all, width = 3.35, height = 4.0, device = cairo_pdf)
ggsave(file.path(out, "Figure3.png"), f3all, width = 3.35, height = 4.0, dpi = 600)

# ---- Supplementary Figure S5.1 ----------------------------------------------------------------------
per <- read.delim(file.path(dir, "per_sample.tsv"))
pc <- c(pcc_S_CHALM = "CHALM,\nas reported\n(≥ 4 CpGs)",
        pcc_S_CHALMall = "CHALM,\nall reads",
        pcc_S_CHALMw4 = "CpG-weighted\nCHALM\n(≥ 4 CpGs)")
A <- do.call(rbind, lapply(names(pc), function(k) data.frame(what = pc[[k]], pcc = per[[k]])))
A$what <- factor(A$what, levels = pc)
set.seed(1)
pA <- ggplot(A, aes(what, pcc)) +
  geom_quasirandom(size = 0.5, colour = ink2, alpha = 0.6, width = 0.25, stroke = 0) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, colour = ink, linewidth = 0.3) +
  labs(x = NULL, y = "PCC with MML + MCR across promoters\n(one point per group)") + th
tm <- c(mean_weight = "Read weighting", mean_filter = "Read filter",
        mean_diff = "Total\n(MML + MCR − CHALM)")
Bd <- do.call(rbind, lapply(names(tm), function(k) data.frame(what = tm[[k]], v = per[[k]])))
Bd$what <- factor(Bd$what, levels = tm)
pS <- ggplot(Bd, aes(what, v)) +
  geom_hline(yintercept = 0, colour = ink2, linewidth = 0.25) +
  geom_quasirandom(size = 0.5, colour = ink2, alpha = 0.6, width = 0.25, stroke = 0) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, colour = ink, linewidth = 0.3) +
  labs(x = NULL, y = "Mean signed difference over promoters\n(one point per group)") + th
cvl <- c("[10,50)" = "10–49", "[50,100)" = "50–99", "[100,200)" = "100–199", "[200,500)" = "200–499",
         "[500,1e+03)" = "500–999", "[1e+03,Inf)" = "≥ 1000")
xc <- read.delim(file.path(dir, "by_coverage.tsv"))
C <- do.call(rbind, lapply(names(terms), function(v) {
  s <- aggregate(xc[[v]], list(bin = xc$bin), function(z) quantile(z, c(0.25, 0.5, 0.75)))
  data.frame(term = terms[[v]], bin = factor(cvl[s$bin], levels = cvl), lo = s$x[, 1], med = s$x[, 2], hi = s$x[, 3])
}))
stopifnot(!anyNA(C$bin))
C$term <- factor(C$term, levels = terms)
pC <- ggplot(C, aes(bin, med, colour = term, shape = term, group = term)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.3, position = position_dodge(0.4)) +
  geom_line(linewidth = 0.35, position = position_dodge(0.4)) +
  geom_point(size = 1.1, stroke = 0.3, position = position_dodge(0.4)) +
  scale_colour_manual(values = setNames(c(ink, c_w, c_f), terms)) +
  scale_shape_manual(values = setNames(c(16, 17, 15), terms)) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Reads per promoter", y = "Mean absolute difference\nper promoter") +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  th + theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0),
             axis.text.x = element_text(angle = 35, hjust = 1))
fS <- pA + pS + pC + plot_layout(widths = c(1, 1, 1.15)) + plot_annotation(tag_levels = "A")
ggsave(file.path(out, "FigureS5_1.pdf"), fS, width = 7, height = 2.5, device = cairo_pdf)
ggsave(file.path(out, "FigureS5_1.png"), fS, width = 7, height = 2.5, dpi = 300)
cat("figures ->", out, "\n")
print(long[order(long$axis, long$term, long$x), ], row.names = FALSE, digits = 3)
