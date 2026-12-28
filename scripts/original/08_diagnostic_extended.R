# =============================================================================
# 08  Wider diagnostic meta-analysis: TMEM220 tumour vs normal breast in 7
#     independent GEO cohorts on 4 platforms (adds non-GPL570 cohorts to 02).
#   GPL570   GSE10780, GSE42568, GSE29044 (from 02), GSE65194 (healthy
#            mammoplasty normals; replicate arrays averaged per tumour)
#   GPL13607 GSE70947  paired adjacent normal   probe A_33_P3266639 (row 21850)
#   GPL5175  GSE109169 paired adjacent normal   transcript cluster 3745525
#   GPL6480  GSE22820  normal vs tumour         A_23_P4069 / A_24_P116700
#   Probe IDs from GEO platform tables in 00_DOWNLOADS/annot.
#   AUC direction fixed as normal > tumour; random-effects pooling of AUC and g.
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(GEOquery); library(Biobase); library(pROC); library(metafor) })
DL_OLD <- SRC$geo_dl; DL <- file.path(BASE, "00_DOWNLOADS")
pcol <- function(pd, pat) { h <- grep(pat, colnames(pd), ignore.case = TRUE, value = TRUE); if (length(h)) pd[[h[1]]] else NA }

hedges_g <- function(t, n) {
  n1 <- length(t); n0 <- length(n)
  sp <- sqrt(((n1 - 1) * var(t) + (n0 - 1) * var(n)) / (n1 + n0 - 2))
  g  <- (1 - 3 / (4 * (n1 + n0) - 9)) * (mean(t) - mean(n)) / sp
  c(g = g, var = (n1 + n0) / (n1 * n0) + g^2 / (2 * (n1 + n0)))
}
diag_row <- function(name, platform, probe, y, x, pair = NULL) {
  ok <- !is.na(x) & !is.na(y); y <- factor(y[ok], levels = c("Normal", "Tumor")); x <- x[ok]
  t <- x[y == "Tumor"]; n <- x[y == "Normal"]
  r <- roc(y, x, levels = c("Normal", "Tumor"), direction = ">", quiet = TRUE); ci <- ci.auc(r, method = "delong")
  hg <- hedges_g(t, n); pp <- NA; np <- NA
  if (!is.null(pair)) { w <- data.table(pair = pair[ok], y, x)[, if (uniqueN(y) == 2) .SD, by = pair]
    if (nrow(w)) { wd <- dcast(w, pair ~ y, value.var = "x", fun.aggregate = mean); np <- nrow(wd)
      pp <- wilcox.test(wd$Tumor, wd$Normal, paired = TRUE)$p.value } }
  data.table(cohort = name, platform, probe, n_tumor = length(t), n_normal = length(n), n_pairs = np,
             log2FC = mean(t) - mean(n), hedges_g = hg[["g"]], hedges_g_var = hg[["var"]],
             wilcox_p = wilcox.test(t, n)$p.value, paired_wilcox_p = pp,
             AUC = as.numeric(ci[2]), AUC_lo = as.numeric(ci[1]), AUC_hi = as.numeric(ci[3]), AUC_se = sqrt(pROC::var(r)))
}
read_es <- function(path) {
  es <- getGEO(filename = path, getGPL = FALSE, AnnotGPL = FALSE)
  ex <- exprs(es); ex[!is.finite(ex)] <- NA; if (max(ex, na.rm = TRUE) > 50) ex <- log2(pmax(ex, 1))
  list(ex = ex, pd = pData(es))
}
pick <- function(ex, probes) { pr <- intersect(probes, rownames(ex)); pr[which.max(rowMeans(ex[pr, , drop = FALSE], na.rm = TRUE))] }

res <- list(); samp <- list()
add <- function(name, platform, probe, y, x, pair = NULL, ids) {
  res[[name]] <<- diag_row(name, platform, probe, y, x, pair)
  samp[[name]] <<- data.table(cohort = name, sample = ids, group = y, TMEM220 = x)
}

# GPL570 cohorts from script 02
cfg570 <- list(
  GSE10780 = list(f = file.path(SRC$geo_local, "GSE10780_series_matrix.txt.gz"),
    lab = function(pd) ifelse(grepl("\\(Normal\\)", pd$title), "Normal", ifelse(grepl("IDC|invasive ductal", pd$title, ignore.case = TRUE), "Tumor", NA))),
  GSE42568 = list(f = file.path(SRC$geo_local, "GSE42568_series_matrix.txt.gz"),
    lab = function(pd) ifelse(grepl("^Normal", pd$title), "Normal", ifelse(grepl("cancer", pd$title, ignore.case = TRUE), "Tumor", NA))),
  GSE29044 = list(f = file.path(DL_OLD, "GSE29044/GSE29044-GPL570_series_matrix.txt.gz"),
    lab = function(pd) { x <- pcol(pd, "tumor/normal"); ifelse(x == "N", "Normal", ifelse(x == "T", "Tumor", NA)) }))
for (nm in names(cfg570)) { m <- read_es(cfg570[[nm]]$f); y <- cfg570[[nm]]$lab(m$pd); k <- !is.na(y)
  add(nm, "GPL570", "229693_at", y[k], m$ex["229693_at", k], ids = colnames(m$ex)[k]) }

# GSE65194: healthy mammoplasty vs tumours (cell lines dropped; repA/repB averaged)
m <- read_es(file.path(DL, "GSE65194/GSE65194_series_matrix.txt.gz"))
src <- m$pd$source_name_ch1
y <- ifelse(grepl("^Healthy", src), "Normal", ifelse(grepl("^Breast tumor", src), "Tumor", NA))
id <- sub("_rep[A-Z]$", "", sub("^.*, ", "", m$pd$title)); k <- !is.na(y)
d <- data.table(id = id[k], y = y[k], x = m$ex["229693_at", k])[, .(x = mean(x)), by = .(id, y)]
add("GSE65194", "GPL570", "229693_at", d$y, d$x, ids = d$id)

# GSE70947 (GPL13607): paired adjacent normal
m <- read_es(file.path(DL_OLD, "GSE70947/GSE70947_series_matrix.txt.gz"))
x <- pcol(m$pd, "^tissue"); y <- ifelse(x == "normal", "Normal", ifelse(x == "tumor", "Tumor", NA)); k <- !is.na(y)
add("GSE70947", "GPL13607", "A_33_P3266639", y[k], m$ex["21850", k], sub("-.*$", "", m$pd$title)[k], colnames(m$ex)[k])

# GSE109169 (GPL5175): paired adjacent normal
m <- read_es(file.path(DL_OLD, "GSE109169/GSE109169_series_matrix.txt.gz"))
y <- ifelse(grepl("Normal$", m$pd$title), "Normal", ifelse(grepl("Tumor$", m$pd$title), "Tumor", NA)); k <- !is.na(y)
add("GSE109169", "GPL5175", "3745525", y[k], m$ex["3745525", k], pcol(m$pd, "patient identifier")[k], colnames(m$ex)[k])

# GSE22820 (GPL6480)
m <- read_es(file.path(DL_OLD, "GSE22820/GSE22820_series_matrix.txt.gz"))
y <- ifelse(grepl("normal", m$pd$source_name_ch1, ignore.case = TRUE), "Normal",
     ifelse(grepl("cancer|tumor", m$pd$source_name_ch1, ignore.case = TRUE), "Tumor", NA)); k <- !is.na(y)
pr <- pick(m$ex, c("A_23_P4069", "A_24_P116700"))
add("GSE22820", "GPL6480", pr, y[k], m$ex[pr, k], ids = colnames(m$ex)[k])

out <- rbindlist(res)
ma_auc <- rma(yi = AUC, sei = AUC_se, data = out, method = "REML")
ma_g   <- rma(yi = hedges_g, vi = hedges_g_var, data = out, method = "REML")
loo <- rbindlist(lapply(seq_len(nrow(out)), function(i) { m <- rma(yi = AUC, sei = AUC_se, data = out[-i], method = "REML")
  data.table(left_out = out$cohort[i], AUC = m$b[1], lo = m$ci.lb, hi = m$ci.ub) }))
pooled <- data.table(measure = c("AUC", "Hedges_g"), k = nrow(out),
                     estimate = c(ma_auc$b[1], ma_g$b[1]), lo = c(ma_auc$ci.lb, ma_g$ci.lb), hi = c(ma_auc$ci.ub, ma_g$ci.ub),
                     I2 = c(ma_auc$I2, ma_g$I2), p = c(2 * pnorm(-abs((ma_auc$b[1] - 0.5) / ma_auc$se)), ma_g$pval))
fwrite(out,    file.path(TAB, "08a_TMEM220_diagnostic_7_GEO_cohorts.csv"))
fwrite(pooled, file.path(TAB, "08b_TMEM220_diagnostic_pooled.csv"))
fwrite(loo,    file.path(TAB, "08c_TMEM220_diagnostic_leave_one_out.csv"))
fwrite(rbindlist(samp), file.path(TAB, "08d_TMEM220_diagnostic_GEO_sample_values.csv"))

fp <- copy(out)[, lab := sprintf("%s [%s] (T=%d, N=%d)", cohort, platform, n_tumor, n_normal)]
fp <- rbind(fp, data.table(lab = sprintf("Pooled (RE, k=%d, I2=%.0f%%)", nrow(out), ma_auc$I2), AUC = ma_auc$b[1],
                           AUC_lo = ma_auc$ci.lb, AUC_hi = ma_auc$ci.ub, cohort = "Pooled"), fill = TRUE)
fp[, lab := factor(lab, levels = rev(lab))]
p1 <- ggplot(fp, aes(AUC, lab, colour = cohort == "Pooled")) + geom_vline(xintercept = 0.5, linetype = 2) +
  geom_errorbar(aes(xmin = AUC_lo, xmax = AUC_hi), width = 0.2, orientation = "y") + geom_point(size = 2.5) +
  scale_colour_manual(values = c(`FALSE` = "#2a6fdb", `TRUE` = "#c0392b"), guide = "none") + coord_cartesian(xlim = c(0.4, 1)) +
  labs(x = "AUC (normal > tumour), 95% DeLong CI", y = NULL, title = "TMEM220 tumour vs normal: 7 GEO cohorts, 4 platforms")
sl <- rbindlist(samp)[, group := factor(group, levels = c("Normal", "Tumor"))]
p2 <- ggplot(sl, aes(group, TMEM220, fill = group)) + geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, size = 0.4, alpha = 0.4) + facet_wrap(~ cohort, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c(Normal = "#7fb3d5", Tumor = "#e59866"), guide = "none") + labs(x = NULL, y = "TMEM220 (log2, platform scale)")
suppressPackageStartupMessages(library(patchwork))
save_plot(p1 / p2 + plot_annotation(tag_levels = "A"), "Fig9_TMEM220_diagnostic_7cohorts", w = 14, h = 9)

options(width = 200)
print(out[, .(cohort, platform, probe, n_tumor, n_normal, n_pairs, log2FC = round(log2FC, 2), g = round(hedges_g, 2),
              p = signif(wilcox_p, 2), paired_p = signif(paired_wilcox_p, 2), AUC = round(AUC, 3), lo = round(AUC_lo, 3), hi = round(AUC_hi, 3))])
print(pooled); print(loo)
