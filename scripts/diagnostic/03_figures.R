# 03_figures.R  Usage: Rscript 03_figures.R <results_dir> <fig_dir>
suppressPackageStartupMessages({library(ggplot2); library(data.table)})
a <- commandArgs(TRUE); r <- function(f) fread(file.path(a[1], f)); dir.create(a[2], FALSE, TRUE)
col <- c(Normal = "#56B4E9", Tumour = "#D55E00")
th <- theme_classic(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 11), legend.position = "none",
  strip.background = element_blank(), strip.text = element_text(face = "bold"), plot.title.position = "plot")
sv <- function(p, f, w, h) ggsave(file.path(a[2], f), p, width = w, height = h, dpi = 600, bg = "white")

# Forest plot
M <- r("table_all_cohorts_metrics.csv"); S <- r("table_main_pooled_results.csv")
GR <- c("Microarray", "RNA-seq", "Pooled", "Not eligible")
pl <- S[c(1, 2, 3, 4, 7)]; lb <- c("All eligible cohorts", "Eligible + GSE70947", "Eligible, microarray", "Eligible, RNA-seq", "Eligible, no FFPE")
d <- rbind(M[order(auc), .(lab = sprintf("%s (%s; T %d / N %d)", cohort, platform, tumour_n, normal_n), auc, lo, hi, k = ifelse(included, type, GR[4]), txt = sprintf("%.3f (%.3f\u2013%.3f)", auc, lo, hi))],
  pl[, .(lab = sprintf("%s (k = %d)", lb, k), auc = AUC, lo, hi, k = GR[3], txt = sprintf("%.3f (%.3f\u2013%.3f), I\u00b2 = %.0f%%", AUC, lo, hi, I2))])
d[, lab := factor(lab, rev(lab))]; d[, k := factor(k, GR)]
p <- ggplot(d, aes(auc, lab)) + geom_vline(xintercept = .5, linetype = 2, colour = "grey60") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = .25, orientation = "y", colour = "grey25") +
  geom_point(aes(shape = k, fill = k), size = 2.6) + scale_shape_manual(values = c(21, 21, 23, 21)) + scale_fill_manual(values = c("#0072B2", "#0072B2", "#222222", "white")) +
  geom_text(aes(x = 1.03, label = txt), hjust = 0, size = 2.8) + facet_grid(k ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_continuous(breaks = seq(.5, 1, .1), limits = c(.48, 1.4)) + labs(title = "TMEM220 mRNA in tumour versus normal breast tissue", x = "AUC (95% CI)", y = NULL) + th +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, size = 7.5), strip.clip = "off")
sv(p, "Fig_A_forest_eligible_cohorts.png", 8.6, 8)

# Probe audit
A <- r("table_probe_audit.csv"); A[, lab := sprintf("%s\n%s", cohort, probe)]
A[, lab := factor(lab, A[order(signal_percentile), lab])]
B <- rbind(A[, .(lab, v = signal_percentile, lo = NA_real_, hi = NA_real_, f = "Probe signal (percentile on the array)")], A[, .(lab, v = auc, lo, hi, f = "AUC (95% CI)")])
B[, f := factor(f, unique(f))]
p <- ggplot(B, aes(v, lab)) + geom_vline(data = data.table(f = factor("AUC (95% CI)", levels(B$f)), x = .5), aes(xintercept = x), linetype = 2, colour = "grey60") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = .15, orientation = "y", colour = "grey25", na.rm = TRUE) + geom_point(size = 3, colour = "#0072B2") +
  facet_wrap(~f, scales = "free_x") + geom_blank(data = data.table(f = factor(rep(levels(B$f), each = 2), levels(B$f)), v = c(0, 100, .4, 1), lab = B$lab[1])) +
  labs(title = "Weak-signal Agilent probes miss the TMEM220 difference", x = NULL, y = NULL) + th
sv(p, "Fig_B_probe_audit.png", 7.2, 3.2)

# mRNA cut-off transfer
D <- r("sample_values_8cohorts.csv")[platform == "GPL570"]; U <- r("sample_values_uniform_fRMA.csv"); C <- r("table_mRNA_locked_cutoff.csv")
m <- c("Values as deposited in GEO", "All arrays re-processed with fRMA"); o <- c("GSE10780", "GSE42568", "GSE29044", "GSE65194", "GSE29431")
X <- rbind(D[, .(cohort, group, v = hk_delta, m = m[1])], U[, .(cohort, group, v = hk, m = m[2])])
K <- C[grepl("^Housekeeping", method)][, m := ifelse(grepl("fRMA", method), ..m[2], ..m[1])]
K[, t := sprintf("Sens %.0f%%\nSpec %.0f%%", 100 * sens, 100 * spec)]
for (z in list(X, K)) { z[, cohort := factor(cohort, o, c("GSE10780\n(training)", o[-1]))]; z[, m := factor(m, ..m)] }
p <- ggplot(X, aes(group, v)) + geom_jitter(aes(colour = group), width = .2, size = .7, alpha = .6) + geom_boxplot(fill = NA, outlier.shape = NA, width = .5) +
  geom_hline(data = K, aes(yintercept = cutoff), linetype = 2, colour = "#222222") + geom_text(data = K, aes(x = 1.5, y = 1.2, label = t), size = 2.8, lineheight = .95) +
  facet_grid(m ~ cohort) + scale_colour_manual(values = col) + scale_y_continuous(expand = expansion(c(.03, .12))) +
  labs(title = "Locked GSE10780 mRNA cut-off (dashed) in the GPL570 cohorts", x = NULL, y = "TMEM220 minus housekeeping genes (log2)") + th
sv(p, "Fig_C_mRNA_cutoff_transfer.png", 8.4, 5.4)

# Methylation cut-off transfer
V <- r("sample_values_methylation.csv"); R <- r("table_methylation_locked_cutoff.csv")[marker == "cg02025583"]
V <- V[cohort != "GSE69914 (vs adjacent normal)"]; R <- R[cohort != "GSE69914 (vs adjacent normal)"]
lv <- unique(R$cohort); nl <- c("TCGA-BRCA\n(training)", "GSE66695\n(external)", "GSE69914\n(external)", "GSE101961\n(external, normal only)")
R[, t := ifelse(tumour_n > 0, sprintf("Sens %.0f%%\nSpec %.0f%%", 100 * sens, 100 * spec), sprintf("Spec %.0f%%", 100 * spec))]
for (z in list(V, R)) z[, cohort := factor(cohort, ..lv, ..nl)]
p <- ggplot(V[is.finite(cg02025583)], aes(group, cg02025583)) + geom_jitter(aes(colour = group), width = .22, size = .6, alpha = .5) + geom_boxplot(fill = NA, outlier.shape = NA, width = .5) +
  geom_hline(yintercept = R$cutoff[1], linetype = 2) + geom_text(data = R, aes(x = 1.5, y = 1.08, label = t), size = 2.9, lineheight = .95) + facet_grid(~cohort) +
  scale_colour_manual(values = col) + scale_y_continuous(breaks = seq(0, 1, .2), limits = c(0, 1.12)) + scale_x_discrete(drop = FALSE) +
  labs(title = sprintf("Locked TCGA cg02025583 cut-off (\u03b2 \u2265 %.3f, dashed)", R$cutoff[1]), x = NULL, y = "cg02025583 methylation (\u03b2)") + th
sv(p, "Fig_D_methylation_cutoff_transfer.png", 7.4, 3.9)
