# A5, item 5: what kind of genes are the MCR-only differentially methylated promoters (DMPs)?
#
# Classes (set A of decompose_chalm.R, 15,009 promoters; Figure 4C, Supplementary Tables S4, S5),
# for each direction (Hyper or Hypo in NSCLC versus SCLC): Both (MML and MCR significant in that
# direction), MML only (MCR not significant), MCR only (MML adjusted P >= 0.05); reference:
# promoters significant for neither.
# (1) CpG content: share of promoters overlapping a CpG island (annotation/promoter_annotation.tsv),
#     median CpG observed/expected ratio, median mean MML + MCR over the lines (base_S); Fisher
#     test of the CpG island share of each class against the reference.
# (2) Gene sets, decided before the test: lineage programmes of SCLC (neuroendocrine) and NSCLC
#     (epithelial), Polycomb targets, and genes methylated in lung cancer, from MSigDB 2024.1; and
#     targets of ASCL1, NEUROD1 and POU2F3 in SCLC lines from ChIP-Atlas (hg19, peak within 1 kb of
#     the TSS in at least half of the experiments in SCLC lines; no INSM1 data in ChIP-Atlas).
#     For each class: two-sided Fisher test against all other set A genes (odds ratio and 95% CI),
#     and a Mantel-Haenszel odds ratio stratified by CpG island status.
# (3) Scan of MSigDB Hallmark, C2 CGP, C3 TFT (GTRD) and C8 (sets with 10 to 500 genes in the
#     universe): one-sided Fisher test for enrichment, BH within each class over all sets.
# Universe: genes of the set A promoters.
#
# Outputs in <out>: cpg_by_class.tsv, prespecified_sets.tsv, top_sets.tsv, chipatlas_sets.tsv,
#                   class_genes.tsv, robustness_strict_definitions.tsv
# Needs results/A5_ccle/decompose_chalm (decompose_chalm.R), results/A5_ccle/annotation
# (promoter_annotation.R) and the reference files of code/data/download_a5_refs.sh.
# Usage (from scripts/): Rscript code/A5/mcr_only_enrichment.R [out_dir]

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "results/A5_ccle/mcr_only_enrichment"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
log <- function(...) cat(sprintf(...), "\n", sep = "")

d <- read.delim("results/A5_ccle/decompose_chalm/promoter_differences.tsv")
ann <- read.delim("results/A5_ccle/annotation/promoter_annotation.tsv")
stopifnot(nrow(d) == nrow(ann), all(d$gene == ann$gene))
d <- cbind(d, ann[, c("cgi", "cgi_bp", "n_CpG", "gc", "cpg_oe")])
A <- d[d$setA, ]
cls <- function(dir_) ifelse(A$call_MM == dir_ & A$call_MCR == dir_, "Both",
                      ifelse(A$call_MM == dir_ & A$call_MCR == "NC", "MML only",
                      ifelse(A$call_MM == "NC" & A$call_MCR == dir_, "MCR only", NA)))
A$class_hyper <- cls("Hyper"); A$class_hypo <- cls("Hypo")
A$ref <- A$call_MM == "NC" & A$call_MCR == "NC"
classes <- list()
for (dir_ in c("Hyper", "Hypo")) for (cl in c("Both", "MML only", "MCR only")) {
  v <- if (dir_ == "Hyper") A$class_hyper else A$class_hypo
  classes[[paste(dir_, cl, sep = ": ")]] <- which(v %in% cl)
}
classes[["Reference (neither)"]] <- which(A$ref)
log("set A promoters: %d; classes: %s", nrow(A), paste(names(classes), sapply(classes, length), sep = " = ", collapse = "; "))
cg <- do.call(rbind, lapply(names(classes), function(k) data.frame(class = k, gene = A$gene[classes[[k]]])))
write.table(cg, file.path(out, "class_genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- (1) CpG content ------------------------------------------------------------------------------
ref <- classes[["Reference (neither)"]]
CP <- do.call(rbind, lapply(names(classes), function(k) {
  i <- classes[[k]]
  ft <- if (k == "Reference (neither)") NULL else
    fisher.test(matrix(c(sum(A$cgi[i]), sum(!A$cgi[i]), sum(A$cgi[ref]), sum(!A$cgi[ref])), 2))
  bt <- binom.test(sum(A$cgi[i]), length(i))
  data.frame(class = k, n = length(i), cgi_share = mean(A$cgi[i]), cgi_lo = bt$conf.int[1], cgi_hi = bt$conf.int[2],
             cgi_or_vs_ref = if (is.null(ft)) NA else unname(ft$estimate),
             cgi_p_vs_ref = if (is.null(ft)) NA else ft$p.value,
             median_cpg_oe = median(A$cpg_oe[i], na.rm = TRUE), median_gc = median(A$gc[i]),
             median_base_S = median(A$base_S[i], na.rm = TRUE), median_base_MML = median(A$base_MM[i], na.rm = TRUE),
             mean_dMML = mean(A$dMM[i]), mean_dMCR = mean(A$dMCR[i]))
}))
write.table(CP, file.path(out, "cpg_by_class.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("\n(1) CpG content by class"); print(transform(CP, cgi_share = round(cgi_share, 3), cgi_lo = round(cgi_lo, 3),
  cgi_hi = round(cgi_hi, 3), cgi_or_vs_ref = round(cgi_or_vs_ref, 2), cgi_p_vs_ref = signif(cgi_p_vs_ref, 2),
  median_cpg_oe = round(median_cpg_oe, 3), median_gc = round(median_gc, 3), median_base_S = round(median_base_S, 3),
  median_base_MML = round(median_base_MML, 3), mean_dMML = round(mean_dMML, 3), mean_dMCR = round(mean_dMCR, 3)), row.names = FALSE)

# ---- gene sets --------------------------------------------------------------------------------------
read_gmt <- function(f) {
  x <- strsplit(readLines(f), "\t")
  setNames(lapply(x, function(v) unique(v[-(1:2)])), sapply(x, `[`, 1))
}
gdir <- "data/ref/msigdb_2024.1"
coll <- list(H = read_gmt(file.path(gdir, "h.all.v2024.1.Hs.symbols.gmt")),
             C2_CGP = read_gmt(file.path(gdir, "c2.cgp.v2024.1.Hs.symbols.gmt")),
             C3_GTRD = read_gmt(file.path(gdir, "c3.tft.gtrd.v2024.1.Hs.symbols.gmt")),
             C8 = read_gmt(file.path(gdir, "c8.all.v2024.1.Hs.symbols.gmt")))
cdir <- "data/ref/chipatlas_hg19_target_1kb"
sclc <- list(ASCL1 = c("DMS_53", "NCI-H1963", "NCI-H128", "NCI-H2107", "NCI-H889"),
             NEUROD1 = c("DMS_53", "NCI-H446", "NCI-H524", "NCI-H82"),
             POU2F3 = c("COR-L311", "NCI-H1048", "NCI-H211", "NCI-H526"))
chip <- list(); chip_info <- NULL
for (tf in names(sclc)) {
  x <- read.delim(file.path(cdir, paste0(tf, ".1.tsv")), check.names = FALSE)
  cell <- sub("^[^|]*\\|", "", colnames(x))
  j <- which(cell %in% sclc[[tf]])
  hit <- rowSums(as.matrix(x[, j]) > 0)
  chip[[paste0("CHIPATLAS_", tf, "_SCLC_LINES")]] <- unique(x$Target_genes[hit >= length(j) / 2])
  chip_info <- rbind(chip_info, data.frame(tf = tf, experiments = length(j), cell_lines = paste(sort(unique(cell[j])), collapse = ", "),
                                           genes_listed = nrow(x), targets = length(chip[[length(chip)]])))
}
write.table(chip_info, file.path(out, "chipatlas_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("\nChIP-Atlas targets in SCLC lines:"); print(chip_info, row.names = FALSE)

universe <- unique(A$gene)
in_any <- universe %in% unique(unlist(c(coll, chip)))
log("universe: %d genes (%d in at least one gene set)", length(universe), sum(in_any))
gene_cgi <- tapply(A$cgi, A$gene, any)[universe]

pre <- c("DESCARTES_FETAL_LUNG_NEUROENDOCRINE_CELLS", "NOURUZI_NEPC_ASCL1_TARGETS", "OSADA_ASCL1_TARGETS_UP",
         "OSADA_ASCL1_TARGETS_DN", "CHIPATLAS_ASCL1_SCLC_LINES", "CHIPATLAS_NEUROD1_SCLC_LINES", "CHIPATLAS_POU2F3_SCLC_LINES",
         "BOCHKIS_FOXA2_TARGETS", "BENPORATH_SOX2_TARGETS", "DESCARTES_FETAL_LUNG_BRONCHIOLAR_AND_ALVEOLAR_EPITHELIAL_CELLS",
         "DESCARTES_FETAL_LUNG_SQUAMOUS_EPITHELIAL_CELLS", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
         "BENPORATH_PRC2_TARGETS", "BENPORATH_ES_WITH_H3K27ME3", "HATADA_METHYLATED_IN_LUNG_CANCER_UP")
allsets <- c(unlist(unname(coll), recursive = FALSE), chip)
stopifnot(all(pre %in% names(allsets)))

test_set <- function(cl_genes, set_genes) {
  x <- universe %in% cl_genes; y <- universe %in% set_genes
  ft <- fisher.test(matrix(c(sum(x & y), sum(x & !y), sum(!x & y), sum(!x & !y)), 2))
  mh <- tryCatch(mantelhaen.test(table(factor(x, c(TRUE, FALSE)), factor(y, c(TRUE, FALSE)), gene_cgi), exact = TRUE),
                 error = function(e) NULL)
  data.frame(set_size = sum(y), class_size = sum(x), overlap = sum(x & y), expected = sum(x) * sum(y) / length(universe),
             OR = unname(ft$estimate), lo = ft$conf.int[1], hi = ft$conf.int[2], p = ft$p.value,
             OR_cgi_adjusted = if (is.null(mh)) NA else unname(mh$estimate),
             p_cgi_adjusted = if (is.null(mh)) NA else mh$p.value)
}
cl_names <- setdiff(names(classes), "Reference (neither)")
PS <- do.call(rbind, lapply(cl_names, function(k) do.call(rbind, lapply(pre, function(s)
  cbind(class = k, set = s, test_set(unique(A$gene[classes[[k]]]), allsets[[s]]))))))
PS$padj_within_class <- ave(PS$p, PS$class, FUN = function(p) p.adjust(p, "BH"))
write.table(PS, file.path(out, "prespecified_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("\n(2) Pre-specified gene sets (two-sided Fisher; BH within class over the %d sets)", length(pre))
print(transform(PS[, c("class", "set", "set_size", "overlap", "expected", "OR", "lo", "hi", "padj_within_class", "OR_cgi_adjusted", "p_cgi_adjusted")],
  set = substr(set, 1, 38), expected = round(expected, 1), OR = round(OR, 2), lo = round(lo, 2), hi = round(hi, 2),
  padj_within_class = signif(padj_within_class, 2), OR_cgi_adjusted = round(OR_cgi_adjusted, 2), p_cgi_adjusted = signif(p_cgi_adjusted, 2)), row.names = FALSE)

# ---- (3) scan -----------------------------------------------------------------------------------------
scan_sets <- unlist(unname(coll), recursive = FALSE)
sz <- sapply(scan_sets, function(s) sum(universe %in% s))
scan_sets <- scan_sets[sz >= 10 & sz <= 500]
src <- rep(names(coll), sapply(coll, function(cc) sum(names(cc) %in% names(scan_sets))))
log("\n(3) scan: %d sets with 10 to 500 genes in the universe", length(scan_sets))
TOP <- do.call(rbind, lapply(cl_names, function(k) {
  x <- universe %in% A$gene[classes[[k]]]; nx <- sum(x)
  r <- do.call(rbind, lapply(names(scan_sets), function(s) {
    y <- universe %in% scan_sets[[s]]; a <- sum(x & y); K <- sum(y)
    data.frame(set = s, set_size = K, overlap = a, expected = nx * K / length(universe),
               p_enrich = phyper(a - 1, K, length(universe) - K, nx, lower.tail = FALSE))
  }))
  r$padj <- p.adjust(r$p_enrich, "BH")
  r <- r[order(r$p_enrich), ]
  cbind(class = k, n_sets_padj_lt_0.05 = sum(r$padj < 0.05), head(r, 15))
}))
write.table(TOP, file.path(out, "top_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (k in cl_names) {
  x <- TOP[TOP$class == k, ]
  log("\n%s: %d sets at BH < 0.05; top 8:", k, x$n_sets_padj_lt_0.05[1])
  print(transform(head(x[, c("set", "set_size", "overlap", "expected", "p_enrich", "padj")], 8), set = substr(set, 1, 55),
                  expected = round(expected, 1), p_enrich = signif(p_enrich, 2), padj = signif(padj, 2)), row.names = FALSE)
}
log("done -> %s", out)

# ---- (4) robustness: stricter definitions of "MML unchanged" (as mcr_only_robustness.R) --------------
strict <- list("MML adjusted P >= 0.05 (main)" = A$padj_MM >= 0.05, "MML adjusted P >= 0.2" = A$padj_MM >= 0.2,
               "MML adjusted P >= 0.5" = A$padj_MM >= 0.5, "main and |dMML| < 0.02" = A$padj_MM >= 0.05 & abs(A$dMM) < 0.02,
               "main and |dMML| < |dMCR|" = A$padj_MM >= 0.05 & abs(A$dMM) < abs(A$dMCR))
rob_sets <- c("BENPORATH_PRC2_TARGETS", "BENPORATH_ES_WITH_H3K27ME3", "HATADA_METHYLATED_IN_LUNG_CANCER_UP",
              "DESCARTES_FETAL_LUNG_NEUROENDOCRINE_CELLS")
RB <- do.call(rbind, lapply(c("Hyper", "Hypo"), function(dir_) do.call(rbind, lapply(names(strict), function(def) {
  i <- which(A$call_MCR == dir_ & strict[[def]])
  do.call(rbind, lapply(rob_sets, function(s) cbind(direction = dir_, definition = def, n = length(i), cgi_share = mean(A$cgi[i]),
                                                     set = s, test_set(unique(A$gene[i]), allsets[[s]]))))
}))))
write.table(RB, file.path(out, "robustness_strict_definitions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
log("\n(4) MCR-only promoters under stricter definitions of 'MML unchanged'")
print(transform(RB[, c("direction", "definition", "n", "cgi_share", "set", "overlap", "expected", "OR", "lo", "hi", "p")],
  set = substr(set, 1, 30), cgi_share = round(cgi_share, 3), expected = round(expected, 1), OR = round(OR, 2),
  lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2)), row.names = FALSE)
log("done (4)")
