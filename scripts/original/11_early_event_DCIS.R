# =============================================================================
# 11  Is TMEM220 loss an early event? Normal -> DCIS -> invasive carcinoma
#   GSE21422  GPL570   5 healthy, 9 DCIS, 5 IDC                   (229693_at)
#   GSE59246  GPL13607 3 normal, 46 DCIS, 56 invasive (IBC)       (row 21850 = A_33_P3266639)
#   GSE26304  pure DCIS / mixed DCIS+IDC / IDC (+ normals if present)
#   Also within TCGA: stage I tumours vs normals (script 02 gives AUC 0.98).
#   Tests: Kruskal-Wallis across stages, Jonckheere-type trend (Spearman on the
#   ordered stage), pairwise Wilcoxon normal vs DCIS and DCIS vs invasive.
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(GEOquery); library(Biobase); library(patchwork) })
DL <- file.path(BASE, "00_DOWNLOADS")
read_es <- function(g) { es <- getGEO(filename = file.path(DL, g, paste0(g, "_series_matrix.txt.gz")), getGPL = FALSE, AnnotGPL = FALSE)
  ex <- exprs(es); if (max(ex, na.rm = TRUE) > 50) ex <- log2(pmax(ex, 1)); list(ex = ex, pd = pData(es)) }
LV <- c("Normal", "DCIS", "Invasive")

dd <- list()
m <- read_es("GSE21422")
y <- c(healthy = "Normal", DCIS = "DCIS", tumor = "Invasive")[m$pd$source_name_ch1]
dd$GSE21422 <- data.table(cohort = "GSE21422 (GPL570)", sample = colnames(m$ex), stage = y, TMEM220 = m$ex["229693_at", ])

m <- read_es("GSE59246")
s <- m$pd$source_name_ch1
y <- ifelse(grepl("^Normal", s), "Normal", ifelse(grepl("DCIS", s), "DCIS", ifelse(grepl("Invasive", s), "Invasive", NA)))
dd$GSE59246 <- data.table(cohort = "GSE59246 (GPL13607)", sample = colnames(m$ex), stage = y, TMEM220 = m$ex["21850", ])

f26 <- file.path(DL, "GSE26304/GSE26304_series_matrix.txt.gz")
if (file.exists(f26)) {
  m <- read_es("GSE26304")
  y <- c(NORMAL = "Normal", DCIS = "DCIS", MIXED = "Mixed DCIS/IDC", IDC = "Invasive")[m$pd$`diagnosis:ch1`]
  gpl <- unique(m$pd$platform_id)[1]
  pr <- if (gpl %in% c("GPL6848", "GPL6480", "GPL4133")) c("A_23_P4069", "A_24_P116700") else if (gpl == "GPL570") "229693_at" else NA
  pr <- intersect(pr, rownames(m$ex))
  if (length(pr)) { pr <- pr[which.max(rowMeans(m$ex[pr, , drop = FALSE], na.rm = TRUE))]
    dd$GSE26304 <- data.table(cohort = sprintf("GSE26304 (%s)", gpl), sample = colnames(m$ex), stage = y, TMEM220 = m$ex[pr, ]) }
  message("GSE26304 platform ", gpl, "; probe ", paste(pr, collapse = ","), "; groups ", paste(names(table(y)), table(y), collapse = " "))
}
d <- rbindlist(dd)[!is.na(stage) & !is.na(TMEM220)]
d[, stage := factor(stage, levels = intersect(c("Normal", "DCIS", "Mixed DCIS/IDC", "Invasive"), unique(stage)))]

tests <- d[, {
  ord <- as.integer(stage)
  pw <- function(a, b) { x <- TMEM220[stage == a]; z <- TMEM220[stage == b]
    if (length(x) >= 3 && length(z) >= 3) wilcox.test(x, z)$p.value else NA_real_ }
  .(groups = paste(sprintf("%s n=%d median %.2f", levels(droplevels(stage)), as.integer(table(droplevels(stage))),
                           tapply(TMEM220, droplevels(stage), median)), collapse = "; "),
    KW_p = kruskal.test(TMEM220, droplevels(stage))$p.value,
    trend_rho = cor(ord, TMEM220, method = "spearman"), trend_p = cor.test(ord, TMEM220, method = "spearman", exact = FALSE)$p.value,
    p_Normal_vs_DCIS = pw("Normal", "DCIS"), p_DCIS_vs_Invasive = pw("DCIS", "Invasive"), p_Normal_vs_Invasive = pw("Normal", "Invasive"),
    log2FC_DCIS_vs_Normal = median(TMEM220[stage == "DCIS"]) - median(TMEM220[stage == "Normal"]),
    log2FC_Invasive_vs_DCIS = median(TMEM220[stage == "Invasive"]) - median(TMEM220[stage == "DCIS"]))
}, by = cohort]
fwrite(tests, file.path(TAB, "11a_TMEM220_normal_DCIS_invasive.csv"))
fwrite(d, file.path(TAB, "11b_TMEM220_DCIS_sample_values.csv"))

p <- ggplot(d, aes(stage, TMEM220, fill = stage)) + geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 0.8, alpha = 0.6) + facet_wrap(~ cohort, scales = "free") +
  scale_fill_manual(values = c(Normal = "#7fb3d5", DCIS = "#f5b041", `Mixed DCIS/IDC` = "#eb984e", Invasive = "#c0392b"), guide = "none") +
  geom_text(data = tests, aes(x = 1, y = Inf, label = sprintf("KW P = %.1e; trend rho = %.2f", KW_p, trend_rho)),
            inherit.aes = FALSE, hjust = 0, vjust = 1.5, size = 3) +
  labs(x = NULL, y = "TMEM220 (log2, platform scale)", title = "TMEM220 along breast cancer progression")
save_plot(p, "Fig15_TMEM220_DCIS_progression", w = 12, h = 5)

options(width = 220); print(tests)
