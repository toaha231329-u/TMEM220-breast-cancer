# =============================================================================
# 14  Independent normal reference: TCGA breast tumours vs GTEx normal breast
#     (UCSC Xena TOIL recompute, same pipeline for TCGA and GTEx; cache from 12)
#   - Female GTEx breast vs TCGA adjacent normal vs TCGA primary tumour
#   - AUC tumour vs GTEx-only normals (independent of TCGA normals)
#   - TMEM220 across all GTEx tissues (where is it normally expressed?)
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(pROC); library(patchwork) })
XD <- file.path(BASE, "00_DOWNLOADS/Xena")
v  <- readRDS(file.path(XD, "TOIL_TMEM220_log2tpm.rds"))
ph <- fread(file.path(XD, "TcgaTargetGTEX_phenotype.txt.tsv.gz")); setnames(ph, make.names(names(ph)))
d <- merge(data.table(sample = colnames(v), x = as.numeric(v[1, ])),
           ph[, .(sample, study = X_study, site = X_primary_site, stype = X_sample_type, sex = X_gender, category = detailed_category)], by = "sample")

br <- d[site == "Breast" & ((study == "GTEX" & sex == "Female") | (study == "TCGA" & stype %in% c("Primary Tumor", "Solid Tissue Normal")))]
br[, group := factor(fcase(study == "GTEX", "GTEx normal breast (female)", stype == "Solid Tissue Normal", "TCGA adjacent normal",
                           default = "TCGA primary tumour"), levels = c("GTEx normal breast (female)", "TCGA adjacent normal", "TCGA primary tumour"))]
cmp <- function(a, b) { x <- br[group == a, x]; y <- br[group == b, x]
  r <- roc(c(rep(0, length(x)), rep(1, length(y))), c(x, y), levels = c(0, 1), direction = ">", quiet = TRUE); ci <- ci.auc(r)
  data.table(reference = a, comparison = b, n_ref = length(x), n_cmp = length(y), median_ref_TPM = median(2^x), median_cmp_TPM = median(2^y),
             log2FC = median(y) - median(x), wilcox_p = wilcox.test(y, x)$p.value, AUC_ref_higher = as.numeric(ci[2]), lo = ci[1], hi = ci[3]) }
res <- rbind(cmp("GTEx normal breast (female)", "TCGA primary tumour"),
             cmp("TCGA adjacent normal", "TCGA primary tumour"),
             cmp("GTEx normal breast (female)", "TCGA adjacent normal"))
fwrite(res, file.path(TAB, "14a_TMEM220_GTEx_vs_TCGA_breast.csv"))

gt <- d[study == "GTEX", .(n = .N, median_TPM = median(2^x - 0.001), q25 = quantile(2^x, 0.25), q75 = quantile(2^x, 0.75)), by = site][order(-median_TPM)]
fwrite(gt, file.path(TAB, "14b_TMEM220_GTEx_tissues.csv"))

pA <- ggplot(br, aes(group, x, fill = group)) + geom_violin(alpha = 0.5, colour = NA) + geom_boxplot(width = 0.15, outlier.size = 0.3) +
  scale_fill_manual(values = c("#5dade2", "#7fb3d5", "#e59866"), guide = "none") +
  labs(x = NULL, y = "TMEM220 log2(TPM+0.001)", title = "Breast: GTEx vs TCGA (Xena TOIL, same pipeline)",
       subtitle = sprintf("Tumour vs GTEx: AUC %.3f; tumour vs adjacent normal: AUC %.3f", res$AUC_ref_higher[1], res$AUC_ref_higher[2])) +
  theme(axis.text.x = element_text(angle = 15, hjust = 1))
pB <- ggplot(d[study == "GTEX"], aes(reorder(site, x, median), x, fill = site == "Breast")) + geom_boxplot(outlier.size = 0.2) + coord_flip() +
  scale_fill_manual(values = c("grey80", "#d35400"), guide = "none") + labs(x = NULL, y = "TMEM220 log2(TPM+0.001)", title = "GTEx normal tissues")
save_plot(pA | pB, "Fig16_TMEM220_GTEx_reference", w = 13, h = 7)

options(width = 200); print(res); print(head(gt, 12)); print(gt[site == "Breast"])
