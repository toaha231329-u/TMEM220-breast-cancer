# =============================================================================
# 02  Diagnostic value: TMEM220 in tumor vs normal breast tissue
#     TCGA-BRCA (tumor vs adjacent normal; all and patient-paired),
#     by stage and PAM50, plus 3 independent GPL570 GEO cohorts (local files).
#     AUC direction is FIXED as normal > tumor (TMEM220 is expected lower in tumor).
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(pROC); library(metafor); library(GEOquery); library(Biobase)
  library(limma); library(patchwork) })

expr <- readRDS(file.path(CACHE, "tcga_log2tpm.rds"))
clin <- readRDS(file.path(CACHE, "tcga_clin.rds"))
clin <- clin[sample_type %in% c("Primary Tumor", "Solid Tissue Normal")]
clin[, group := factor(fifelse(sample_type == "Primary Tumor", "Tumor", "Normal"), levels = c("Normal", "Tumor"))]
clin[, TMEM220 := expr[GENE, sample]]

hedges_g <- function(t, n) {
  n1 <- length(t); n0 <- length(n)
  sp <- sqrt(((n1 - 1) * var(t) + (n0 - 1) * var(n)) / (n1 + n0 - 2))
  g  <- (1 - 3 / (4 * (n1 + n0) - 9)) * (mean(t) - mean(n)) / sp
  c(g = g, var = (n1 + n0) / (n1 * n0) + g^2 / (2 * (n1 + n0)))
}
rocs <- list()
diag_row <- function(name, y, x, pair = NULL) {
  ok <- !is.na(x); y <- droplevels(factor(y[ok], levels = c("Normal", "Tumor"))); x <- x[ok]
  t <- x[y == "Tumor"]; n <- x[y == "Normal"]
  r  <- roc(y, x, levels = c("Normal", "Tumor"), direction = ">", quiet = TRUE)   # normal > tumor
  ci <- ci.auc(r, method = "delong")
  b  <- coords(r, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"),
               transpose = FALSE)[1, ]
  hg <- hedges_g(t, n); rocs[[name]] <<- r
  pp <- NA; np <- NA
  if (!is.null(pair)) {
    w <- data.table(pair = pair[ok], y, x)[, if (uniqueN(y) == 2) .SD, by = pair]
    if (nrow(w)) { wd <- dcast(w, pair ~ y, value.var = "x", fun.aggregate = mean)
      np <- nrow(wd); pp <- wilcox.test(wd$Tumor, wd$Normal, paired = TRUE)$p.value }
  }
  data.table(cohort = name, n_tumor = length(t), n_normal = length(n), n_pairs = np,
             mean_tumor = mean(t), mean_normal = mean(n), log2FC = mean(t) - mean(n),
             hedges_g = hg[["g"]], hedges_g_var = hg[["var"]],
             wilcox_p = wilcox.test(t, n)$p.value, paired_wilcox_p = pp,
             AUC = as.numeric(ci[2]), AUC_lo = as.numeric(ci[1]), AUC_hi = as.numeric(ci[3]),
             AUC_se = sqrt(pROC::var(r)), youden_cut = b$threshold, sens = b$sensitivity, spec = b$specificity)
}

res <- list()
res$all    <- diag_row("TCGA tumor vs adjacent normal", clin$group, clin$TMEM220, clin$patient)
pairs <- clin[, if (uniqueN(group) == 2) .SD, by = patient]
res$paired <- diag_row("TCGA paired tumor-normal only", pairs$group, pairs$TMEM220, pairs$patient)

# genome-wide rank of TMEM220 in TCGA tumor vs normal (limma on log2 TPM)
e <- expr[, clin$sample]; e <- e[rowMeans(e) > 1, ]
fit <- eBayes(lmFit(e, model.matrix(~ clin$group)))
tt <- topTable(fit, coef = 2, number = Inf); tt$rank <- seq_len(nrow(tt))
fwrite(data.table(gene = rownames(tt), tt), file.path(TAB, "02a_TCGA_tumor_vs_normal_limma_genomewide.csv"))
message("TMEM220 limma: logFC ", round(tt[GENE, "logFC"], 2), ", adjP ", signif(tt[GENE, "adj.P.Val"], 3),
        ", rank ", tt[GENE, "rank"], "/", nrow(tt))

# subgroup AUCs (each tumor subgroup vs all normals)
N <- clin[group == "Normal"]
for (s in c("I", "II", "III", "IV")) {
  d <- rbind(N, clin[group == "Tumor" & stage == s])
  if (sum(d$group == "Tumor") >= 5) res[[paste0("st", s)]] <- diag_row(paste0("TCGA stage ", s, " vs normal"), d$group, d$TMEM220)
}
for (s in c("LumA", "LumB", "Her2", "Basal", "Normal")) {
  d <- rbind(N, clin[group == "Tumor" & PAM50 == s])
  res[[paste0("p", s)]] <- diag_row(paste0("TCGA PAM50 ", s, " vs normal"), d$group, d$TMEM220)
}

# ---- GEO validation (GPL570 probe 229693_at = TMEM220) -----------------------
PROBE <- "229693_at"
geo <- list(
  GSE10780 = list(file = file.path(SRC$geo_local, "GSE10780_series_matrix.txt.gz"),
    label = function(pd) ifelse(grepl("\\(Normal\\)", pd$title), "Normal",
                         ifelse(grepl("IDC|invasive ductal", pd$title, ignore.case = TRUE), "Tumor", NA))),
  GSE42568 = list(file = file.path(SRC$geo_local, "GSE42568_series_matrix.txt.gz"),
    label = function(pd) ifelse(grepl("^Normal", pd$title), "Normal",
                         ifelse(grepl("cancer", pd$title, ignore.case = TRUE), "Tumor", NA))),
  GSE29044 = list(file = file.path(SRC$geo_dl, "GSE29044/GSE29044-GPL570_series_matrix.txt.gz"),
    label = function(pd) { h <- grep("tumor/normal", colnames(pd), ignore.case = TRUE, value = TRUE)[1]
                           x <- pd[[h]]; ifelse(x == "N", "Normal", ifelse(x == "T", "Tumor", NA)) }))
geo_samples <- list()
for (nm in names(geo)) {
  es <- getGEO(filename = geo[[nm]]$file, getGPL = FALSE, AnnotGPL = FALSE)
  ex <- exprs(es); if (max(ex, na.rm = TRUE) > 50) ex <- log2(pmax(ex, 1))
  y <- geo[[nm]]$label(pData(es)); k <- !is.na(y)
  x <- ex[PROBE, k]; y <- y[k]
  pct <- median(apply(ex[, k], 2, function(v) mean(v <= v[PROBE], na.rm = TRUE)))  # detection percentile
  r <- diag_row(nm, y, x); r[, probe_percentile := pct]; res[[nm]] <- r
  geo_samples[[nm]] <- data.table(cohort = nm, sample = colnames(ex)[k], group = y, TMEM220 = x)
}

out <- rbindlist(res, fill = TRUE)
val <- out[cohort %in% names(geo)]
ma_auc <- rma(yi = AUC, sei = AUC_se, data = val, method = "REML")
ma_g   <- rma(yi = hedges_g, vi = hedges_g_var, data = val, method = "REML")
out <- rbind(out, data.table(cohort = sprintf("Pooled GEO validation (RE, k=%d)", nrow(val)),
                             AUC = ma_auc$b[1], AUC_lo = ma_auc$ci.lb, AUC_hi = ma_auc$ci.ub,
                             hedges_g = ma_g$b[1], I2_AUC = ma_auc$I2, I2_g = ma_g$I2), fill = TRUE)
fwrite(out, file.path(TAB, "02b_TMEM220_diagnostic_performance.csv"))
fwrite(rbind(clin[, .(cohort = "TCGA", sample, group, TMEM220)], rbindlist(geo_samples)),
       file.path(TAB, "02c_TMEM220_diagnostic_sample_values.csv"))

# ---- figures -------------------------------------------------------------------
p1 <- ggplot(clin, aes(group, TMEM220, fill = group)) +
  geom_violin(alpha = 0.5, colour = NA) + geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = c(Normal = "#7fb3d5", Tumor = "#e59866")) +
  labs(x = NULL, y = "TMEM220 log2(TPM+1)", title = "TCGA-BRCA",
       subtitle = sprintf("Wilcoxon P = %.1e; AUC %.3f", res$all$wilcox_p, res$all$AUC)) +
  theme(legend.position = "none")
p2 <- ggplot(pairs, aes(group, TMEM220, group = patient)) + geom_line(alpha = 0.3, colour = "grey40") +
  geom_point(aes(colour = group), size = 1) +
  scale_colour_manual(values = c(Normal = "#2a6fdb", Tumor = "#d35400")) +
  labs(x = NULL, y = "TMEM220 log2(TPM+1)", title = sprintf("TCGA paired (n = %d)", res$paired$n_pairs),
       subtitle = sprintf("paired Wilcoxon P = %.1e", res$paired$paired_wilcox_p)) + theme(legend.position = "none")
gs <- rbindlist(geo_samples); gs[, group := factor(group, levels = c("Normal", "Tumor"))]
p3 <- ggplot(gs, aes(group, TMEM220, fill = group)) + geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.5) + facet_wrap(~ cohort, scales = "free_y") +
  scale_fill_manual(values = c(Normal = "#7fb3d5", Tumor = "#e59866")) +
  labs(x = NULL, y = "TMEM220 (229693_at, log2)", title = "GEO validation cohorts") + theme(legend.position = "none")
fp <- out[!is.na(AUC_lo)]
fp[, lab := ifelse(is.na(n_tumor), cohort, sprintf("%s (T=%d, N=%d)", cohort, n_tumor, n_normal))]
fp[, lab := factor(lab, levels = rev(lab))]
p4 <- ggplot(fp, aes(AUC, lab)) + geom_vline(xintercept = 0.5, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = AUC_lo, xmax = AUC_hi), width = 0.2, orientation = "y") +
  geom_point(aes(colour = grepl("Pooled", cohort)), size = 2.5) +
  scale_colour_manual(values = c(`FALSE` = "#2a6fdb", `TRUE` = "#c0392b"), guide = "none") +
  coord_cartesian(xlim = c(0.4, 1)) + labs(x = "AUC (normal > tumor), 95% DeLong CI", y = NULL,
                                           title = "TMEM220 diagnostic AUC")
save_plot((p1 | p2 | p3) / p4 + plot_layout(heights = c(1, 1.2)) + plot_annotation(tag_levels = "A"),
          "Fig1_TMEM220_diagnostic", w = 14, h = 10)

png(file.path(FIG, "Fig1E_TMEM220_ROC.png"), width = 6, height = 6, units = "in", res = 300)
cols <- c("black", "#2a6fdb", "#c0392b", "#27ae60")
nm <- c("TCGA tumor vs adjacent normal", names(geo))
for (i in seq_along(nm)) plot(rocs[[nm[i]]], col = cols[i], add = i > 1, legacy.axes = TRUE,
                              main = if (i == 1) "TMEM220 ROC: tumor vs normal" else "")
legend("bottomright", bty = "n", col = cols, lwd = 2, legend = sprintf("%s  AUC %.3f", nm, out[match(nm, cohort), AUC]))
dev.off()

options(width = 200)
print(out[, .(cohort, n_tumor, n_normal, n_pairs, log2FC = round(log2FC, 2), g = round(hedges_g, 2),
              p = signif(wilcox_p, 2), paired_p = signif(paired_wilcox_p, 2), AUC = round(AUC, 3),
              lo = round(AUC_lo, 3), hi = round(AUC_hi, 3), sens = round(sens, 2), spec = round(spec, 2))])
