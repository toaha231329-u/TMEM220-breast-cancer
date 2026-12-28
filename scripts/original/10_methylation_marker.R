# =============================================================================
# 10  TMEM220 CpG methylation as a diagnostic marker and its clinical pattern
#   A. TCGA 450K (cache from script 09): per-CpG AUC tumour vs normal
#      (AUC > 0.5 = higher beta in tumour), patient-paired test, island mean.
#   B. Island methylation vs PAM50, stage, age and TMEM220 expression (tumours).
#   C. Validation in GSE66695 (450K, tumour vs normal breast; GEO download).
#   D. Does island methylation add to expression for tumour/normal calls?
#      (logistic, 10-fold cross-validated AUC)
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(pROC); library(patchwork) })
set.seed(2026)

B <- readRDS(file.path(CACHE, "tcga_TMEM220_methylation_betas.rds"))
B[, type := fifelse(substr(sample_id, 14, 15) == "11", "Normal", fifelse(substr(sample_id, 14, 15) == "01", "Tumor", NA_character_))]
B <- B[!is.na(type) & !is.na(beta)]
B[, patient := substr(sample_id, 1, 12)]
ISLAND <- c("cg00549475", "cg02025583", "cg08989441", "cg01275588")     # island / N-shore CpGs (table 09e)

auc_row <- function(y, x, name, pair = NULL) {
  r <- roc(y, x, levels = c("Normal", "Tumor"), direction = "<", quiet = TRUE); ci <- ci.auc(r, method = "delong")
  b <- coords(r, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE)[1, ]
  pp <- NA; np <- NA
  if (!is.null(pair)) { w <- dcast(data.table(pair, y, x), pair ~ y, value.var = "x", fun.aggregate = mean)[!is.na(Normal) & !is.na(Tumor)]
    np <- nrow(w); pp <- wilcox.test(w$Tumor, w$Normal, paired = TRUE)$p.value }
  data.table(marker = name, n_tumor = sum(y == "Tumor"), n_normal = sum(y == "Normal"), n_pairs = np,
             AUC_tumor_higher = as.numeric(ci[2]), lo = as.numeric(ci[1]), hi = as.numeric(ci[3]),
             cut = b$threshold, sens = b$sensitivity, spec = b$specificity, paired_p = pp)
}
res <- rbindlist(lapply(unique(B$probe), function(p) { d <- B[probe == p]; if (sum(d$type == "Normal") < 10) return(NULL)
  auc_row(d$type, d$beta, p, d$patient) }))
isl <- B[probe %in% ISLAND, .(beta = mean(beta)), by = .(sample_id, patient, type)]
res <- rbind(res, auc_row(isl$type, isl$beta, "Island mean (4 CpGs)", isl$patient))
res[, cohort := "TCGA 450K"]

# ---- B. clinical pattern of island methylation (tumours) -------------------------------
clin <- readRDS(file.path(CACHE, "tcga_clin.rds")); clin[, sid := substr(sample, 1, 16)]
expr <- readRDS(file.path(CACHE, "tcga_log2tpm.rds"))
it <- merge(isl[type == "Tumor"], clin[sample_type == "Primary Tumor", .(sid, sample, PAM50, stage, age)],
            by.x = "sample_id", by.y = "sid")
it[, TMEM220 := expr[GENE, sample]]
cl <- rbind(
  data.table(variable = "PAM50", test = "Kruskal-Wallis", p = kruskal.test(beta ~ factor(PAM50), it[!is.na(PAM50)])$p.value,
             detail = it[!is.na(PAM50), paste(sprintf("%s %.3f", PAM50, median(beta)), collapse = "; "), by = PAM50][, paste(V1, collapse = "; ")]),
  data.table(variable = "stage", test = "Kruskal-Wallis", p = kruskal.test(beta ~ factor(stage), it[!is.na(stage)])$p.value,
             detail = it[!is.na(stage), .(m = median(beta)), by = stage][order(stage), paste(sprintf("%s %.3f", stage, m), collapse = "; ")]),
  data.table(variable = "age", test = "Spearman", p = cor.test(it$beta, it$age, method = "spearman", exact = FALSE)$p.value,
             detail = sprintf("rho %.3f", cor(it$beta, it$age, method = "spearman", use = "complete"))),
  data.table(variable = "TMEM220 expression", test = "Spearman", p = cor.test(it$beta, it$TMEM220, method = "spearman", exact = FALSE)$p.value,
             detail = sprintf("rho %.3f", cor(it$beta, it$TMEM220, method = "spearman", use = "complete"))))
fwrite(cl, file.path(TAB, "10b_TCGA_island_methylation_clinical.csv"))

# ---- C. GSE66695 validation ----------------------------------------------------------------
gse <- file.path(BASE, "00_DOWNLOADS/GSE66695/GSE66695_series_matrix.txt.gz")
lines_hdr <- readLines(gzfile(gse), n = 200)
src <- strsplit(grep("^!Sample_source_name_ch1", lines_hdr, value = TRUE), "\t")[[1]][-1]
ttl <- strsplit(grep("^!Sample_title", lines_hdr, value = TRUE), "\t")[[1]][-1]
gsm <- strsplit(grep("^!Sample_geo_accession", lines_hdr, value = TRUE), "\t")[[1]][-1]
chs <- grep("^!Sample_characteristics_ch1", lines_hdr, value = TRUE)
lab_txt <- tolower(paste(src, ttl, vapply(seq_along(gsm), function(j) paste(vapply(chs, function(l) strsplit(l, "\t")[[1]][j + 1], ""), collapse = " "), "")))
gy <- ifelse(grepl("normal", lab_txt) & !grepl("tumou?r|cancer|carcinoma", gsub("normal adjacent|adjacent normal", "", lab_txt)), "Normal",
      ifelse(grepl("tumou?r|cancer|carcinoma", lab_txt), "Tumor", NA))
message("GSE66695 groups: ", paste(names(table(gy, useNA = "ifany")), table(gy, useNA = "ifany"), collapse = "; "))
pat <- paste0('^"(', paste(unique(B$probe), collapse = "|"), ')"')
con <- gzfile(gse, "r"); keep <- character(0)                 # stream the 234 MB matrix, keep only TMEM220 CpGs
repeat { l <- readLines(con, n = 50000); if (!length(l)) break; keep <- c(keep, grep(pat, l, value = TRUE)) }
close(con)
gm <- fread(text = keep, header = FALSE)
gl <- melt(gm, id.vars = "V1", variable.name = "col", value.name = "beta")
gl[, `:=`(probe = gsub('"', "", V1), sample = gsm[as.integer(sub("V", "", col)) - 1])]
gl[, type := gy[match(sample, gsm)]]; gl <- gl[!is.na(type) & !is.na(beta)]
val <- rbindlist(lapply(unique(gl$probe), function(p) { d <- gl[probe == p]; if (sum(d$type == "Normal") < 5) return(NULL)
  auc_row(d$type, d$beta, p) }))
gi <- gl[probe %in% ISLAND, .(beta = mean(beta)), by = .(sample, type)]
val <- rbind(val, auc_row(gi$type, gi$beta, "Island mean (4 CpGs)"))[, cohort := "GSE66695 450K"]
out <- rbind(res, val, fill = TRUE)
fwrite(out, file.path(TAB, "10a_TMEM220_CpG_diagnostic_AUC.csv"))

# ---- D. methylation + expression, cross-validated (TCGA samples with both) ---------------------
both <- merge(isl, clin[, .(sid, sample)], by.x = "sample_id", by.y = "sid")
both[, TMEM220 := expr[GENE, sample]]; both[, y := as.integer(type == "Tumor")]
folds <- sample(rep(1:10, length.out = nrow(both)))
cv <- function(f) { p <- numeric(nrow(both))
  for (k in 1:10) { m <- glm(f, binomial, both[folds != k]); p[folds == k] <- predict(m, both[folds == k], type = "response") }
  r <- roc(both$y, p, levels = c(0, 1), direction = "<", quiet = TRUE); ci <- ci.auc(r); c(ci[2], ci[1], ci[3]) }
cvt <- rbindlist(lapply(list(`Expression only` = y ~ TMEM220, `Island methylation only` = y ~ beta,
                             `Expression + methylation` = y ~ TMEM220 + beta), function(f) as.list(cv(f))), idcol = "model")
setnames(cvt, c("model", "cvAUC", "lo", "hi")); cvt[, n := nrow(both)][, n_normal := sum(both$y == 0)]
fwrite(cvt, file.path(TAB, "10c_TMEM220_expression_vs_methylation_cvAUC.csv"))

# ---- figures ----------------------------------------------------------------------------------
pl <- rbind(isl[, .(cohort = "TCGA", type, beta)], gi[, .(cohort = "GSE66695", type, beta)])
pA <- ggplot(pl, aes(type, beta, fill = type)) + geom_boxplot(outlier.size = 0.4) + facet_wrap(~ cohort) +
  scale_fill_manual(values = c(Normal = "#7fb3d5", Tumor = "#e59866"), guide = "none") +
  labs(x = NULL, y = "Mean beta, 4 island CpGs", title = "TMEM220 CpG-island methylation")
fp <- copy(out)[, lab := paste(cohort, marker)][, lab := factor(lab, levels = rev(lab))]
pB <- ggplot(fp, aes(AUC_tumor_higher, lab, colour = cohort)) + geom_vline(xintercept = 0.5, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3) + scale_colour_manual(values = c("#2a6fdb", "#c0392b")) +
  labs(x = "AUC (>0.5 = higher methylation in tumour)", y = NULL, colour = NULL, title = "Per-CpG diagnostic AUC") +
  theme(legend.position = "bottom")
pC <- ggplot(it[!is.na(PAM50)], aes(factor(PAM50, levels = c("LumA", "LumB", "Her2", "Basal", "Normal")), beta, fill = PAM50)) +
  geom_boxplot(outlier.size = 0.4) + scale_fill_manual(values = PAM50_COL, guide = "none") +
  labs(x = NULL, y = "Island beta", title = sprintf("Tumours by PAM50 (P = %.1e)", cl[variable == "PAM50", p]))
save_plot((pA | pC) / pB + plot_annotation(tag_levels = "A"), "Fig12_TMEM220_methylation_marker", w = 12, h = 10)

options(width = 200)
print(out[, .(cohort, marker, n_tumor, n_normal, n_pairs, AUC = round(AUC_tumor_higher, 3), lo = round(lo, 3), hi = round(hi, 3),
              sens = round(sens, 2), spec = round(spec, 2), paired_p = signif(paired_p, 2))])
print(cl); print(cvt)
