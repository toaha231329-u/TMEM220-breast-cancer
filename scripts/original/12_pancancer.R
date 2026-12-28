# =============================================================================
# 12  Pan-cancer: is TMEM220 downregulated across tumour types, and is it
#     prognostic outside breast?
#   UCSC Xena TOIL recompute (TCGA + GTEx, RSEM TPM, log2(TPM+0.001)) for
#   TMEM220 only, plus TCGA-CDR survival (Liu 2018; OS, DSS, DFI, PFI).
#   Normal reference per tumour type = TCGA adjacent normal + GTEx tissue of the
#   same primary site. Downloads cached in 00_DOWNLOADS/Xena.
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(UCSCXenaTools); library(pROC); library(patchwork) })
XD <- file.path(BASE, "00_DOWNLOADS/Xena"); dir.create(XD, showWarnings = FALSE, recursive = TRUE)

expr_f <- file.path(XD, "TOIL_TMEM220_log2tpm.rds")
if (!file.exists(expr_f)) {
  v <- fetch_dense_values("https://toil.xenahubs.net", "TcgaTargetGtex_rsem_gene_tpm", identifiers = GENE,
                          use_probeMap = TRUE)
  saveRDS(v, expr_f)
}
v <- readRDS(expr_f)
dl <- function(host, ds, gz = TRUE) {                 # some hub files are served gzipped, others plain
  f <- file.path(XD, paste0(basename(ds), if (gz) ".tsv.gz" else ".tsv"))
  if (!file.exists(f)) download.file(paste0(host, "/download/", ds, if (gz) ".gz" else ""), f, mode = "wb", quiet = TRUE)
  fread(f)
}
ph  <- dl("https://toil.xenahubs.net", "TcgaTargetGTEX_phenotype.txt")
cdr <- dl("https://pancanatlas.xenahubs.net", "Survival_SupplementalTable_S1_20171025_xena_sp", gz = FALSE)
setnames(ph, make.names(names(ph)))
setnames(cdr, "cancer type abbreviation", "type")
d <- data.table(sample = colnames(v), TMEM220 = as.numeric(v[1, ]))
d <- merge(d, ph[, .(sample, study = X_study, site = X_primary_site, stype = X_sample_type, category = detailed_category)], by = "sample")
d[, TPM := 2^TMEM220 - 0.001]

# TCGA tumour types (cancer type = CDR abbreviation)
d[, patient := substr(sample, 1, 12)]
tc <- merge(d[study == "TCGA"], cdr[, .(sample, type)], by = "sample", all.x = TRUE)
tc[is.na(type), type := cdr$type[match(patient, substr(cdr$sample, 1, 12))]]
gt <- d[study == "GTEX"]

de <- rbindlist(lapply(sort(unique(na.omit(tc$type))), function(ct) {
  tu <- tc[type == ct & stype %in% c("Primary Tumor", "Primary Solid Tumor", "Primary Blood Derived Cancer - Peripheral Blood")]
  st <- names(sort(table(tu$site), decreasing = TRUE))[1]
  nn <- rbind(tc[type == ct & stype == "Solid Tissue Normal", .(TMEM220, src = "TCGA")],
              gt[site == st, .(TMEM220, src = "GTEx")])
  if (nrow(tu) < 10 || nrow(nn) < 5) return(data.table(type = ct, site = st, n_tumor = nrow(tu), n_normal = nrow(nn)))
  r <- roc(c(rep(0, nrow(nn)), rep(1, nrow(tu))), c(nn$TMEM220, tu$TMEM220), levels = c(0, 1), direction = ">", quiet = TRUE)
  data.table(type = ct, site = st, n_tumor = nrow(tu), n_normal = nrow(nn), n_normal_TCGA = sum(nn$src == "TCGA"),
             n_normal_GTEx = sum(nn$src == "GTEx"), median_TPM_tumor = median(2^tu$TMEM220), median_TPM_normal = median(2^nn$TMEM220),
             log2FC = median(tu$TMEM220) - median(nn$TMEM220), wilcox_p = wilcox.test(tu$TMEM220, nn$TMEM220)$p.value,
             AUC_normal_higher = as.numeric(auc(r)))
}), fill = TRUE)
de[, FDR := p.adjust(wilcox_p, "BH")]
de[, call := fifelse(FDR < 0.05 & log2FC <= -1, "Down (>=2-fold)", fifelse(FDR < 0.05 & log2FC < 0, "Down",
             fifelse(FDR < 0.05 & log2FC >= 1, "Up (>=2-fold)", fifelse(FDR < 0.05 & log2FC > 0, "Up", "ns"))))]
setorder(de, log2FC)
fwrite(de, file.path(TAB, "12a_TMEM220_pancancer_tumor_vs_normal.csv"))

# ---- pan-cancer survival (TCGA-CDR), per 1 SD within cancer type -----------------------------
sv <- merge(tc[stype %in% c("Primary Tumor", "Primary Solid Tumor")][!duplicated(patient)],
            cdr[, .(sample, age = age_at_initial_pathologic_diagnosis, stage = ajcc_pathologic_tumor_stage,
                    OS, OS.time, DSS, DSS.time, PFI, PFI.time, DFI, DFI.time)], by = "sample")
sv[, stage4 := fcase(grepl("IV", stage), "IV", grepl("III", stage), "III", grepl("II", stage), "II", grepl("I", stage), "I", default = NA)]
cx <- rbindlist(lapply(sort(unique(sv$type)), function(ct) rbindlist(lapply(c("OS", "PFI"), function(ep) {
  s <- sv[type == ct, .(t = get(paste0(ep, ".time")), e = get(ep), x = TMEM220, age, stage4)][!is.na(t) & t > 0 & !is.na(e)]
  if (sum(s$e) < 20 || sd(s$x) == 0) return(NULL)
  s[, z := as.numeric(scale(x))]
  m <- coxph(Surv(t, e) ~ z, data = s)
  out <- cox_row(m, "z", type = ct, endpoint = ep, model = "Unadjusted")
  sa <- s[!is.na(age)]; f <- if (uniqueN(na.omit(sa$stage4)) > 1) Surv(t, e) ~ z + age + stage4 else Surv(t, e) ~ z + age
  sa <- if (uniqueN(na.omit(sa$stage4)) > 1) sa[!is.na(stage4)] else sa
  ma <- tryCatch(coxph(f, data = sa), error = function(e) NULL)
  if (!is.null(ma)) out <- rbind(out, cox_row(ma, "z", type = ct, endpoint = ep, model = "Age + stage"))
  out
}))))
cx[, FDR := p.adjust(p, "BH"), by = .(endpoint, model)]
fwrite(cx, file.path(TAB, "12b_TMEM220_pancancer_Cox.csv"))
fwrite(sv[type == "BRCA"], file.path(CACHE, "tcga_brca_toil_cdr.csv"))     # used by script 13

# ---- figures ----------------------------------------------------------------------------------
pl <- rbind(tc[type %in% de$type & stype %in% c("Primary Tumor", "Primary Solid Tumor"), .(type, grp = "Tumour", TMEM220)],
            rbindlist(lapply(de[!is.na(AUC_normal_higher), type], function(ct) { st <- de[type == ct, site]
              rbind(tc[type == ct & stype == "Solid Tissue Normal", .(type = ct, grp = "Normal", TMEM220)],
                    gt[site == st, .(type = ct, grp = "Normal", TMEM220)]) })))
pl[, type := factor(type, levels = de$type)]
pA <- ggplot(pl, aes(type, TMEM220, fill = grp)) + geom_boxplot(outlier.size = 0.2, linewidth = 0.3) +
  scale_fill_manual(values = c(Normal = "#7fb3d5", Tumour = "#e59866")) +
  geom_text(data = de[!is.na(FDR)], aes(type, max(pl$TMEM220) + 0.5, label = ifelse(FDR < 0.05, ifelse(log2FC < 0, "v", "^"), "")),
            inherit.aes = FALSE, size = 3) +
  labs(x = NULL, y = "TMEM220 log2(TPM+0.001)", fill = NULL, title = "TMEM220 across TCGA tumours vs TCGA+GTEx normals",
       subtitle = "v / ^ = significantly lower / higher in tumour (FDR < 0.05); sorted by fold change") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1), legend.position = "top")
hc <- cx[model == "Unadjusted"]
pB <- ggplot(hc, aes(endpoint, factor(type, levels = rev(sort(unique(type)))), fill = log2(HR))) + geom_tile() +
  geom_text(aes(label = ifelse(FDR < 0.05, "**", ifelse(p < 0.05, "*", ""))), size = 3) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b") +
  labs(x = NULL, y = NULL, fill = "log2 HR\nper SD", title = "Prognosis (unadjusted)", subtitle = "* P<0.05, ** FDR<0.05")
save_plot(pA + pB + plot_layout(widths = c(4, 1)), "Fig13_TMEM220_pancancer", w = 16, h = 8)

options(width = 200)
print(de[, .(type, site, n_tumor, n_normal, log2FC = round(log2FC, 2), AUC = round(AUC_normal_higher, 3), FDR = signif(FDR, 2), call)])
print(cx[FDR < 0.05 | type == "BRCA"][order(endpoint, model, p), .(type, endpoint, model, n, events, HR = round(HR, 2), p = signif(p, 2), FDR = signif(FDR, 2))])
