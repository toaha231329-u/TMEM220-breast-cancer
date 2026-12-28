# =============================================================================
# 26  Individual figure panels for the TMEM220 figure decks
#     Fig 9A: the ~11,700 background points are one 600-dpi picture (ggrastr) so the slide stays light; all text stays editable.
#     Each panel is kept as a ggplot object in PANELS (with its natural width/height in inches);
#     29_editable_figure_decks.R sources this file and writes every panel into PowerPoint as
#     editable vector graphics (rvg::dml), so all text is Times New Roman text boxes.
#     Panels are re-drawn only from saved outputs of scripts 01-21 (no new statistics).
#   Main:  F2 TCGA diagnostic | F3 validation | F4 methylation | F5 DCIS |
#          F6 single cell | F7 clinicopathology | F8 prognosis | F9 co-expression/TME |
#          F10 CPTAC     (Figure 1 = workflow diagram drawn in PowerPoint)
#   Supp:  S1 GEO ROC | S2 GTEx tissues | S3 methylation/CNV | S4 pan-cancer |
#          S5 multivariable
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(pROC); library(Matrix) })
PD <- file.path(BASE, "manuscript/figures_final/panels"); dir.create(PD, showWarnings = FALSE, recursive = TRUE)
COL <- list(tumor = "#D55E00", normal = "#56B4E9", line = "grey45", acc = "#0072B2", hi = "#C0392B")
PAM <- c(LumA = "#1F78B4", LumB = "#A6CEE3", Her2 = "#FB9A99", Basal = "#E31A1C", Normal = "#33A02C")
# Times New Roman throughout ("serif" is mapped to Times New Roman by rvg::dml); text sizes are the
# printed point sizes on the slide: titles 10.5, axis titles 10, tick labels / legends 9, subtitles 8.5
th <- theme_classic(base_size = 10, base_family = "serif") +
  theme(plot.title = element_text(face = "bold", size = 10.5, margin = margin(b = 2)), plot.subtitle = element_text(size = 8.5, margin = margin(b = 3)),
        axis.title = element_text(size = 10), axis.text = element_text(size = 9, colour = "black"),
        legend.text = element_text(size = 9), legend.position = "bottom", legend.title = element_blank(),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 9.5),
        plot.title.position = "plot", plot.margin = margin(t = 3, r = 5, b = 2, l = 15))   # l = room for the panel letter
theme_set(th)
W1 <- 3.6; W2 <- 7.25; H <- 3.0
PANELS <- list()
sp <- function(p, name, w = W1, h = H) PANELS[[name]] <<- list(p = p, w = w, h = h)
fp <- function(x) ifelse(x < 1e-4, "P < 0.0001", sprintf("P = %.2g", x))
TAB_ <- function(f) fread(file.path(TAB, f))

# ---------------- Figure 2: TCGA diagnostic --------------------------------------------------------
dv <- TAB_("02c_TMEM220_diagnostic_sample_values.csv")
tc <- dv[cohort == "TCGA"][, group := factor(group, levels = c("Normal", "Tumor"), labels = c("Adjacent normal", "Primary tumour"))]
d2 <- TAB_("02b_TMEM220_diagnostic_performance.csv")
r_all <- d2[cohort == "TCGA tumor vs adjacent normal"]
p <- ggplot(tc, aes(group, TMEM220, fill = group)) + geom_violin(colour = NA, alpha = 0.55) +
  geom_boxplot(width = 0.14, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = c(COL$normal, COL$tumor), guide = "none") +
  scale_x_discrete(labels = c(sprintf("Adjacent normal\n(n=%d)", sum(tc$group == "Adjacent normal")), sprintf("Primary tumour\n(n=%d)", sum(tc$group == "Primary tumour")))) +
  labs(x = NULL, y = "TMEM220 log₂(TPM + 1)", title = "TMEM220 expression in breast cancer",
       subtitle = sprintf("TCGA-BRCA; Wilcoxon %s", fp(r_all$wilcox_p)))
sp(p, "F2A_TCGA_tumour_vs_normal")
tc[, patient := substr(sample, 1, 12)]
pr <- tc[, if (uniqueN(group) == 2) .SD, by = patient]
pw <- dcast(pr, patient ~ group, value.var = "TMEM220", fun.aggregate = mean)
pr <- merge(pr, pw[, .(patient, dir = ifelse(`Primary tumour` < `Adjacent normal`, "Lower in tumour", "Higher in tumour"))], by = "patient")
p <- ggplot(pr, aes(group, TMEM220)) + geom_line(aes(group = patient, colour = dir), alpha = 0.45, linewidth = 0.3) +
  geom_boxplot(aes(fill = group), width = 0.25, outlier.shape = NA, alpha = 0.8) +
  scale_fill_manual(values = c(COL$normal, COL$tumor), guide = "none") + scale_colour_manual(values = c(`Lower in tumour` = COL$normal, `Higher in tumour` = COL$tumor)) +
  labs(x = NULL, y = "TMEM220 log₂(TPM + 1)", title = "Matched adjacent-normal and tumour pairs",
       subtitle = sprintf("TCGA-BRCA; n = %d pairs; paired Wilcoxon %s", uniqueN(pr$patient), fp(d2[cohort == "TCGA paired tumor-normal only", paired_wilcox_p])))
sp(p, "F2B_TCGA_matched_pairs")
r <- roc(tc$group, tc$TMEM220, levels = c("Adjacent normal", "Primary tumour"), direction = ">", quiet = TRUE)
rd <- data.table(fpr = 1 - r$specificities, tpr = r$sensitivities)[order(fpr, tpr)]
p <- ggplot(rd, aes(fpr, tpr)) + geom_abline(linetype = 2, colour = "grey60") + geom_path(colour = COL$hi, linewidth = 0.8) +
  annotate("label", x = 0.62, y = 0.18, hjust = 0, size = 3, family = "serif",
           label = sprintf("AUC = %.3f\n95%% CI %.3f-%.3f\nSensitivity = %.2f\nSpecificity = %.2f", r_all$AUC, r_all$AUC_lo, r_all$AUC_hi, r_all$sens, r_all$spec)) +
  coord_equal() + labs(x = "1 - Specificity", y = "Sensitivity", title = "Diagnostic performance of TMEM220",
                       subtitle = "Primary tumour versus adjacent normal tissue")
sp(p, "F2C_TCGA_ROC")
sub <- d2[grepl("TCGA", cohort)][, lab := sub("TCGA ", "", cohort)]
sub[, lab := sub(" vs normal", "", sub("tumor vs adjacent normal", "All tumours", sub("paired tumor-normal only", "Matched pairs", lab)))]
sub[, lab := sprintf("%s (n=%d)", lab, n_tumor)][, lab := factor(lab, levels = rev(lab))]
sub[, grp := fifelse(grepl("stage", cohort), "AJCC stage", fifelse(grepl("PAM50", cohort), "PAM50 subtype", "Overall"))]
p <- ggplot(sub, aes(AUC, lab, colour = grp)) + geom_vline(xintercept = 0.5, linetype = 2, colour = "grey60") +
  geom_errorbarh(aes(xmin = AUC_lo, xmax = AUC_hi), height = 0.25) + geom_point(size = 1.8) +
  scale_colour_manual(values = c(Overall = "black", `AJCC stage` = COL$acc, `PAM50 subtype` = COL$tumor)) +
  coord_cartesian(xlim = c(0.5, 1)) + labs(x = "AUC (95% DeLong CI)", y = NULL, title = "Discrimination by stage and subtype",
                                           subtitle = "Each tumour subgroup versus all 112 normal tissues") +
  theme(legend.position = "inside", legend.position.inside = c(0.03, 0.03), legend.justification = c(0, 0), legend.direction = "vertical")
sp(p, "F2D_TCGA_AUC_by_stage_subtype")

# ---------------- Figure 3: validation -------------------------------------------------------------------
gv <- TAB_("08d_TMEM220_diagnostic_GEO_sample_values.csv"); ga <- TAB_("08a_TMEM220_diagnostic_7_GEO_cohorts.csv"); gp <- TAB_("08b_TMEM220_diagnostic_pooled.csv")
gv[, group := factor(group, levels = c("Normal", "Tumor"), labels = c("Normal", "Tumour"))]
gv[, cohort := factor(cohort, levels = ga$cohort, labels = sprintf("%s\n%s", ga$cohort, ga$platform))]
p <- ggplot(gv, aes(group, TMEM220, fill = group)) + geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
  geom_jitter(width = 0.15, size = 0.25, alpha = 0.35) + facet_wrap(~ cohort, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(COL$normal, COL$tumor), guide = "none") +
  labs(x = NULL, y = "TMEM220 (log₂, platform scale)", title = "TMEM220 in seven independent GEO cohorts",
       subtitle = "Wilcoxon P < 0.001 in every cohort") + theme(axis.text.x = element_text(angle = 45, hjust = 1))
sp(p, "F3A_GEO_boxplots", W2, H)
ff <- rbind(ga[, .(lab = sprintf("%s [%s] (T=%d, N=%d)", cohort, platform, n_tumor, n_normal), AUC, AUC_lo, AUC_hi, kind = "Cohort")],
            gp[measure == "AUC", .(lab = sprintf("Pooled, random effects (k=%d; I2=%.0f%%)", k, I2), AUC = estimate, AUC_lo = lo, AUC_hi = hi, kind = "Pooled")])
ff[, lab := factor(lab, levels = rev(lab))]
p <- ggplot(ff, aes(AUC, lab)) + geom_vline(xintercept = 0.5, linetype = 2, colour = "grey60") +
  geom_errorbarh(aes(xmin = AUC_lo, xmax = AUC_hi), height = 0.25) + geom_point(aes(shape = kind, colour = kind), size = 2) +
  scale_shape_manual(values = c(Cohort = 16, Pooled = 18), guide = "none") + scale_colour_manual(values = c(Cohort = COL$acc, Pooled = COL$hi), guide = "none") +
  coord_cartesian(xlim = c(0.4, 1)) + labs(x = "AUC (95% DeLong CI)", y = NULL, title = "Diagnostic AUC across validation cohorts")
sp(p, "F3B_GEO_AUC_forest")
XD <- file.path(BASE, "00_DOWNLOADS/Xena")
v <- readRDS(file.path(XD, "TOIL_TMEM220_log2tpm.rds")); ph <- fread(file.path(XD, "TcgaTargetGTEX_phenotype.txt.tsv.gz")); setnames(ph, make.names(names(ph)))
xd <- merge(data.table(sample = colnames(v), x = as.numeric(v[1, ])), ph[, .(sample, study = X_study, site = X_primary_site, stype = X_sample_type, sex = X_gender)], by = "sample")
br <- xd[site == "Breast" & ((study == "GTEX" & sex == "Female") | (study == "TCGA" & stype %in% c("Primary Tumor", "Solid Tissue Normal")))]
br[, g := factor(fcase(study == "GTEX", "GTEx normal\nbreast", stype == "Solid Tissue Normal", "TCGA adjacent\nnormal", default = "TCGA primary\ntumour"),
                 levels = c("GTEx normal\nbreast", "TCGA adjacent\nnormal", "TCGA primary\ntumour"))]
gt <- TAB_("14a_TMEM220_GTEx_vs_TCGA_breast.csv")
br[, g := factor(g, levels = levels(g), labels = sprintf("%s\n(n=%d)", levels(g), as.integer(table(br$g))))]
p <- ggplot(br, aes(g, x, fill = g)) + geom_violin(colour = NA, alpha = 0.55) + geom_boxplot(width = 0.14, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = c("#9ecae1", COL$normal, COL$tumor), guide = "none") +
  labs(x = NULL, y = "TMEM220 log₂(TPM + 0.001)", title = "GTEx normal breast as reference",
       subtitle = sprintf("UCSC Xena TOIL\nTumour vs GTEx AUC %.3f; GTEx vs adjacent AUC %.2f", gt$AUC_ref_higher[1], gt$AUC_ref_higher[3]))
sp(p, "F3C_GTEx_reference")
suppressPackageStartupMessages(library(readxl))
TW <- file.path(INPUT, "proteomics/Taiwan_MolCancer2026_supp/Table S1.xlsx")
x <- suppressMessages(read_excel(TW, sheet = "Table S1E_geneExpression_log2TN", col_names = FALSE))
h <- which(apply(x[1:10, ], 1, function(r) any(r %in% c("Accession", "Gene", "ID"))))[1]
y <- x[-(1:h), ]; names(y) <- as.character(unlist(x[h, ]))
tw <- suppressWarnings(as.numeric(unlist(y[y$Gene == GENE, -1]))); tw <- tw[!is.na(tw)]
twr <- TAB_("09d_Taiwan_TMEM220_tumor_vs_normal.csv")[layer == "mRNA log2 T/N"]
p <- ggplot(data.table(v = tw), aes(v)) + geom_histogram(bins = 35, fill = COL$normal, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = 0, linetype = 2) +
  labs(x = "TMEM220 log₂(tumour / paired normal)", y = "Patients", title = "Paired tumour/normal ratios (Taiwanese cohort)",
       subtitle = sprintf("%d of %d patients lower in tumour; median %.2f; Wilcoxon %s", twr$n_lower_in_tumor, twr$n, twr$median_log2TN, fp(twr$p)))
sp(p, "F3D_Taiwan_paired")

# ---------------- Figure 4: methylation ---------------------------------------------------------------------
B <- readRDS(file.path(CACHE, "tcga_TMEM220_methylation_betas.rds"))
B[, type := fifelse(substr(sample_id, 14, 15) == "11", "Normal", fifelse(substr(sample_id, 14, 15) == "01", "Tumour", NA_character_))]
B <- B[!is.na(type) & !is.na(beta)]
mt <- TAB_("09e_TCGA_TMEM220_methylation_by_CpG.csv")[!is.na(delta_beta)]
mt[, lab := factor(sprintf("%s (%s)", probe, sub(";.*", "", region)), levels = sprintf("%s (%s)", probe, sub(";.*", "", region)))]
p <- ggplot(mt, aes(lab, delta_beta, fill = delta_beta > 0)) + geom_col(width = 0.7) + geom_hline(yintercept = 0) +
  geom_text(aes(label = ifelse(FDR_TN < 0.05, "*", ""), vjust = ifelse(delta_beta > 0, -0.2, 1.2)), size = 4.5) +
  scale_fill_manual(values = c(`FALSE` = COL$normal, `TRUE` = COL$tumor), guide = "none") +
  labs(x = "CpG (5' to 3' along TMEM220)", y = "Δβ (tumour − normal)", title = "Methylation of TMEM220 CpGs",
       subtitle = "TCGA-BRCA 450K; * FDR < 0.05") + theme(axis.text.x = element_text(size = 8, angle = 35, hjust = 1))
sp(p, "F4A_CpG_delta_beta")
ISL <- c("cg00549475", "cg02025583", "cg08989441", "cg01275588")
isl <- B[probe %in% ISL, .(beta = mean(beta)), by = .(sample_id, type)][, cohort := "TCGA-BRCA"]
gse <- file.path(BASE, "00_DOWNLOADS/GSE66695/GSE66695_series_matrix.txt.gz")
hdr <- readLines(gzfile(gse), n = 200)
gsm <- gsub('"', "", strsplit(grep("^!Sample_geo_accession", hdr, value = TRUE), "\t")[[1]][-1])
src <- gsub('"', "", strsplit(grep("^!Sample_source_name_ch1", hdr, value = TRUE), "\t")[[1]][-1])
con <- gzfile(gse, "r"); keep <- character(0); pat <- paste0('^"(', paste(ISL, collapse = "|"), ')"')
repeat { l <- readLines(con, n = 50000); if (!length(l)) break; keep <- c(keep, grep(pat, l, value = TRUE)) }; close(con)
gm <- fread(text = keep, header = FALSE); setnames(gm, c("probe", gsm))
gl <- melt(gm, id.vars = "probe", variable.name = "sample_id", value.name = "beta", variable.factor = FALSE)
gl[, type := ifelse(src[match(sample_id, gsm)] == "Normal", "Normal", "Tumour")]
gi <- gl[, .(beta = mean(as.numeric(beta), na.rm = TRUE)), by = .(sample_id, type)][, cohort := "GSE66695"]
ib <- rbind(isl, gi)[, cohort := factor(cohort, levels = c("TCGA-BRCA", "GSE66695"))]
ma <- TAB_("10a_TMEM220_CpG_diagnostic_AUC.csv")
p <- ggplot(ib, aes(type, beta, fill = type)) + geom_violin(colour = NA, alpha = 0.55) + geom_boxplot(width = 0.15, fill = "white", outlier.shape = NA) +
  facet_wrap(~ cohort) + scale_fill_manual(values = c(Normal = COL$normal, Tumour = COL$tumor), guide = "none") +
  labs(x = NULL, y = "Mean β, four island CpGs", title = "CpG-island hypermethylation in tumours",
       subtitle = sprintf("Island AUC: TCGA %.3f; GSE66695 %.3f", ma[cohort == "TCGA 450K" & marker == "Island mean (4 CpGs)", AUC_tumor_higher],
                          ma[cohort == "GSE66695 450K" & marker == "Island mean (4 CpGs)", AUC_tumor_higher]))
sp(p, "F4B_island_beta")
cl <- readRDS(file.path(CACHE, "tcga_clin.rds")); cl[, sid := substr(sample, 1, 16)]
ex <- readRDS(file.path(CACHE, "tcga_log2tpm.rds"))
lead <- B[probe == "cg02025583" & type == "Tumour"]
lead[, TMEM220 := { s <- cl$sample[match(sample_id, cl$sid)]; o <- rep(NA_real_, length(s)); k <- !is.na(s); o[k] <- ex[GENE, s[k]]; o }]
lead <- lead[!is.na(TMEM220)]
ct <- cor.test(lead$beta, lead$TMEM220, method = "spearman", exact = FALSE)
p <- ggplot(lead, aes(beta, TMEM220)) + geom_point(size = 0.5, alpha = 0.4, colour = COL$tumor) + geom_smooth(method = "lm", colour = "black", linewidth = 0.6) +
  labs(x = "cg02025583 β", y = "TMEM220 log₂(TPM + 1)", title = "Methylation versus expression",
       subtitle = sprintf("TCGA tumours (n=%d); Spearman rho = %.2f, %s", nrow(lead), ct$estimate, fp(ct$p.value)))
sp(p, "F4C_methylation_vs_expression")
mf <- ma[marker %in% c("cg00549475", "cg02025583", "cg08989441", "cg01275588", "Island mean (4 CpGs)")]
mf[, lab := factor(marker, levels = rev(c("cg00549475", "cg02025583", "cg08989441", "cg01275588", "Island mean (4 CpGs)")))]
p <- ggplot(mf, aes(AUC_tumor_higher, lab, colour = cohort)) + geom_vline(xintercept = 0.5, linetype = 2, colour = "grey60") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, position = position_dodge(width = 0.5)) + geom_point(size = 1.8, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c(`TCGA 450K` = "black", `GSE66695 450K` = COL$hi), labels = c("GSE66695", "TCGA-BRCA")) +
  coord_cartesian(xlim = c(0.4, 1)) + labs(x = "AUC (95% CI)", y = NULL, title = "Diagnostic accuracy of TMEM220 CpGs")
sp(p, "F4D_CpG_AUC")

# ---------------- Figure 5: DCIS -----------------------------------------------------------------------------
dc <- TAB_("11b_TMEM220_DCIS_sample_values.csv"); dtst <- TAB_("11a_TMEM220_normal_DCIS_invasive.csv")
dc[, stage := factor(stage, levels = c("Normal", "DCIS", "Mixed DCIS/IDC", "Invasive"))]
lab5 <- dtst[, .(cohort, txt = sprintf("Kruskal-Wallis %s; trend rho = %.2f", fp(KW_p), trend_rho))]
FILL5 <- c(Normal = COL$normal, DCIS = "#F0C987", `Mixed DCIS/IDC` = "#E89A5C", Invasive = COL$tumor)
dtst <- dtst[order(match(sub(" .*", "", cohort), c("GSE21422", "GSE26304", "GSE59246")))]
for (i in seq_len(nrow(dtst))) {
  co <- dtst$cohort[i]; d <- dc[cohort == co]
  p <- ggplot(d, aes(stage, TMEM220, fill = stage)) + geom_boxplot(outlier.shape = NA, alpha = 0.85, width = 0.6) + geom_jitter(width = 0.12, size = 0.6, alpha = 0.5) +
    scale_fill_manual(values = FILL5, guide = "none") + scale_x_discrete(labels = setNames(sprintf("%s\n(n=%d)", levels(d$stage), as.integer(table(d$stage))), levels(d$stage))) +
    labs(x = NULL, y = "TMEM220 (log₂, platform scale)", title = co,
         subtitle = sprintf("Kruskal-Wallis %s; trend rho = %.2f (%s)", fp(dtst$KW_p[i]), dtst$trend_rho[i], fp(dtst$trend_p[i])))
  sp(p, sprintf("F5%s_DCIS_%s", LETTERS[i], sub(" .*", "", co)))
}

# ---------------- Figure 6: single cell ----------------------------------------------------------------------------
s6 <- TAB_("06a_TMEM220_scRNA_by_celltype.csv"); pb <- TAB_("06b_TMEM220_scRNA_patient_pseudobulk.csv")
s6[, ct := gsub("_", " ", sub("Normal epithelial: ", "Normal epi.: ", celltype))]
mk <- function(co, ttl) ggplot(s6[cohort == co], aes(pct_detected, reorder(ct, pct_detected),
                    fill = grepl("Normal epi", ct) | grepl("Cancer", ct))) + geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", pct_detected)), hjust = -0.1, size = 3, family = "serif") +
  scale_fill_manual(values = c(`FALSE` = "grey70", `TRUE` = COL$acc), guide = "none") + scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = "% of cells with TMEM220 > 0", y = NULL, title = ttl)
sp(mk("GSE176078 (Wu 2021)", "TMEM220 detection by cell type (GSE176078)"), "F6A_scRNA_Wu")
sp(mk("Bassez 2021 cohort 1", "TMEM220 detection by cell type (Bassez 2021)"), "F6B_scRNA_Bassez")
pb[, ct := gsub("_", " ", sub("Normal epithelial: ", "Normal epi.: ", celltype))]
p <- ggplot(pb, aes(reorder(ct, pct, median), pct)) + geom_boxplot(fill = "grey85", outlier.size = 0.4) + coord_flip() + facet_wrap(~ cohort, scales = "free_y") +
  labs(x = NULL, y = "% TMEM220-positive cells per patient", title = "Patient-level detection (cell types with ≥ 20 cells)")
sp(p, "F6C_scRNA_patient_level", W2, H)

# ---------------- Figure 7: clinicopathology ----------------------------------------------------------------------
tcl <- cl[sample_type == "Primary Tumor"][, TMEM220 := ex[GENE, sample]]
se <- readRDS(file.path(CACHE, "scanb_expr.rds")); sc <- readRDS(file.path(CACHE, "scanb_clin.rds")); sc[, TMEM220 := se[GENE, sample]]; rm(se); gc()
a3 <- TAB_("03a_TMEM220_clinicopathological_associations.csv")
pam <- function(d, co, ttl, yl) ggplot(d[PAM50 %in% names(PAM)], aes(factor(PAM50, levels = names(PAM)), TMEM220, fill = PAM50)) +
  geom_boxplot(outlier.size = 0.3, width = 0.65) + scale_fill_manual(values = PAM, guide = "none") +
  scale_x_discrete(labels = function(z) sprintf("%s\n(n=%d)", z, as.integer(table(d$PAM50)[z]))) +
  labs(x = NULL, y = yl, title = ttl, subtitle = sprintf("Kruskal-Wallis %s", fp(a3[cohort == co & variable == "PAM50", p])))
sp(pam(tcl, "TCGA", "PAM50 subtype (TCGA-BRCA)", "TMEM220 log₂(TPM + 1)"), "F7A_PAM50_TCGA")
sp(pam(sc, "SCAN-B", "PAM50 subtype (SCAN-B)", "TMEM220 log₂(FPKM + 0.1)"), "F7B_PAM50_SCANB")
p <- ggplot(sc[!is.na(grade)], aes(paste0("Grade ", grade), TMEM220, fill = grade)) + geom_boxplot(outlier.size = 0.3, width = 0.6) +
  scale_fill_manual(values = c("#FDD0A2", "#FD8D3C", "#D94801"), guide = "none") +
  labs(x = NULL, y = "TMEM220 log₂(FPKM + 0.1)", title = "Histological grade (SCAN-B)", subtitle = sprintf("Kruskal-Wallis %s", fp(a3[cohort == "SCAN-B" & variable == "grade", p])))
sp(p, "F7C_grade_SCANB", 2.35, H)
p <- ggplot(sc[!is.na(HER2)], aes(factor(HER2, labels = c("HER2-", "HER2+")), TMEM220, fill = factor(HER2))) + geom_boxplot(outlier.size = 0.3, width = 0.6) +
  scale_fill_manual(values = c("#BDD7E7", "#3182BD"), guide = "none") +
  labs(x = NULL, y = "TMEM220 log₂(FPKM + 0.1)", title = "HER2 status (SCAN-B)", subtitle = sprintf("Wilcoxon %s", fp(a3[cohort == "SCAN-B" & variable == "HER2", p])))
sp(p, "F7D_HER2_SCANB", 2.35, H)
sz <- sc[!is.na(size_mm) & size_mm > 0][, sg := cut(size_mm, c(0, 20, 50, Inf), labels = c("≤20 mm", "21–50 mm", ">50 mm"))][!is.na(sg)]
p <- ggplot(sz, aes(sg, TMEM220, fill = sg)) + geom_boxplot(outlier.size = 0.3, width = 0.6) + scale_fill_manual(values = c("#DADAEB", "#9E9AC8", "#6A51A3"), guide = "none") +
  labs(x = NULL, y = "TMEM220 log₂(FPKM + 0.1)", title = "Tumour size (SCAN-B)", subtitle = sprintf("Spearman %s", fp(a3[cohort == "SCAN-B" & variable == "size_mm", p])))
sp(p, "F7E_size_SCANB", 2.35, H)

# ---------------- Figure 8: prognosis ---------------------------------------------------------------------------------
pc <- TAB_("16b_prognostic_per_cohort_HR.csv"); pm <- TAB_("16c_prognostic_meta_random_effects.csv")
forest <- function(ep, ttl) {
  x <- pc[endpoint == ep & model == "Per SD, univariable"][order(-n)]
  m <- pm[endpoint == ep & model == "Per SD, univariable"]
  f <- rbind(x[, .(lab = sprintf("%s (n=%d, %d events)", cohort, n, events), HR, lo, hi, kind = "Cohort")],
             m[, .(lab = sprintf("Pooled, random effects (k=%d; I2=%.0f%%)", k, I2), HR, lo, hi, kind = "Pooled")])
  f[, lab := factor(lab, levels = rev(lab))]
  ggplot(f, aes(HR, lab)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey60") + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25) +
    geom_point(aes(shape = kind, colour = kind), size = 2) + scale_shape_manual(values = c(Cohort = 15, Pooled = 18), guide = "none") +
    scale_colour_manual(values = c(Cohort = COL$acc, Pooled = COL$hi), guide = "none") + scale_x_log10() +
    labs(x = "HR per SD (95% CI)", y = NULL, title = ttl,
         subtitle = sprintf("Pooled HR %.2f (%.2f-%.2f), %s", m$HR, m$lo, m$hi, fp(m$p)))
}
sp(forest("Relapse", "Relapse-free survival"), "F8A_forest_relapse")
sp(forest("OS", "Overall survival"), "F8B_forest_OS")
pq <- pm[model %in% c("Per SD, univariable", "Per SD, proliferation-adjusted", "High vs low (median), univariable", "Lowest quartile vs rest, univariable") & endpoint != "DMFS"]
pq[, model := factor(model, levels = rev(c("Per SD, univariable", "Per SD, proliferation-adjusted", "High vs low (median), univariable", "Lowest quartile vs rest, univariable")),
                     labels = rev(c("Per SD", "Per SD, proliferation-adjusted", "High vs low (median)", "Lowest quartile vs rest")))]
p <- ggplot(pq, aes(HR, model, colour = endpoint)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey60") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2, position = position_dodge(width = 0.5)) + geom_point(size = 1.8, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c(Relapse = COL$hi, OS = COL$acc)) + scale_x_log10() + labs(x = "Pooled HR (95% CI)", y = NULL, title = "Pooled estimates by exposure")
sp(p, "F8C_pooled_estimates")
km <- TAB_("16a_prognostic_meta_sample_level.csv")
km[, `:=`(REL_t = fifelse(!is.na(RFS_t), RFS_t, DMFS_t), REL_e = fifelse(!is.na(RFS_t), RFS_e, DMFS_e))]
km <- km[!is.na(REL_t) & REL_t > 0 & !is.na(REL_e) & cohort %in% pc[endpoint == "Relapse", unique(cohort)]]
km[, grp := factor(ifelse(low_q1 == 1, "Lowest quartile", "Upper three quartiles"), levels = c("Upper three quartiles", "Lowest quartile"))]
sf <- survfit(Surv(pmin(REL_t, 15), ifelse(REL_t > 15, 0, REL_e)) ~ grp, data = km)
cs <- summary(coxph(Surv(REL_t, REL_e) ~ grp + strata(cohort), data = km))
kd <- rbind(data.table(time = 0, surv = 1, grp = levels(km$grp)), data.table(time = sf$time, surv = sf$surv, grp = rep(sub("grp=", "", names(sf$strata)), sf$strata)))
p <- ggplot(kd, aes(time, surv, colour = grp)) + geom_step(linewidth = 0.6) + scale_colour_manual(values = c(`Upper three quartiles` = COL$acc, `Lowest quartile` = COL$hi)) +
  coord_cartesian(ylim = c(0.4, 1)) + labs(x = "Years", y = "Relapse-free probability", title = sprintf("Pooled relapse-free survival (%d cohorts, n=%d)", uniqueN(km$cohort), nrow(km)),
       subtitle = sprintf("Lowest quartile HR %.2f (%.2f-%.2f), %s\nCox model stratified by cohort", cs$conf.int[1, 1], cs$conf.int[1, 3], cs$conf.int[1, 4], fp(cs$coefficients[1, 5])))
sp(p, "F8D_pooled_KM")

# ---------------- Figure 9: co-expression / TME ------------------------------------------------------------------------
cm <- TAB_("05c_coexpression_merged_three_cohorts.csv"); ag <- TAB_("05b_coexpression_cross_cohort_agreement.csv")
top <- cm[order(-(TCGA + `SCAN-B`))][1:8]
top9a <- top[order(-`SCAN-B`)][, `:=`(tx = 0.05, ty = seq(0.68, by = -0.06, length.out = .N))]
p <- ggplot(cm, aes(TCGA, `SCAN-B`)) + ggrastr::rasterise(geom_point(size = 0.2, alpha = 0.25, colour = "grey40"), dpi = 600) + geom_abline(linetype = 2, colour = "grey60") +
  geom_point(data = top, colour = COL$hi, size = 1) +
  geom_segment(data = top9a, aes(x = tx + 0.01, y = ty, xend = TCGA, yend = `SCAN-B`), colour = COL$hi, linewidth = 0.2) +
  geom_text(data = top9a, aes(tx, ty, label = gene), hjust = 1, size = 3, family = "serif", colour = COL$hi) +
  labs(x = "Spearman rho with TMEM220 (TCGA)", y = "Spearman rho with TMEM220 (SCAN-B)", title = "Reproducible co-expression profile",
       subtitle = sprintf("%s genes; correlation of coefficients = %.2f", format(ag$n_genes[1], big.mark = ","), ag[pair == "TCGA vs SCAN-B", rho_of_rhos]))
sp(p, "F9A_coexpression_TCGA_SCANB")
mk5 <- TAB_("05e_TMEM220_vs_compartment_markers.csv")[cohort %in% c("TCGA", "SCAN-B")]
p <- ggplot(mk5, aes(rho, reorder(compartment, rho, median), colour = cohort)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_point(position = position_dodge(width = 0.5), size = 1.3) + scale_colour_manual(values = c(TCGA = "black", `SCAN-B` = COL$acc)) +
  labs(x = "Spearman rho with TMEM220", y = NULL, title = "Compartment marker genes (5 per compartment)")
sp(p, "F9B_compartment_markers")
tm <- TAB_("05g_TMEM220_vs_TME_scores.csv")
p <- ggplot(tm, aes(cohort, reorder(score, rho, median), fill = rho)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", rho)), size = 3, family = "serif") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1)) + labs(x = NULL, y = NULL, title = "ESTIMATE and MCP-counter scores") +
  theme(legend.position = "right")
sp(p, "F9C_TME_scores")
gs <- TAB_("05d_TMEM220_GSEA_Hallmark_GOBP.csv")[collection == "Hallmark"]
both <- gs[, .(ok = all(padj < 0.05) & .N == 2 & uniqueN(sign(NES)) == 1), by = pathway][ok == TRUE, pathway]
g2 <- gs[pathway %in% both][, pw := gsub("_", " ", sub("HALLMARK_", "", pathway))]
ordr <- g2[cohort == "TCGA"][order(NES), pw]
p <- ggplot(g2, aes(NES, factor(pw, levels = ordr), fill = cohort)) + geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = c(TCGA = "grey30", `SCAN-B` = COL$acc)) + geom_vline(xintercept = 0) +
  labs(x = "Normalised enrichment score", y = NULL, title = "Hallmark gene sets (FDR < 0.05 in both cohorts)") + theme(axis.text.y = element_text(size = 8))
sp(p, "F9D_Hallmark_GSEA", W2, 3.4)

# ---------------- Figure 10: CPTAC --------------------------------------------------------------------------------------------
cp <- TAB_("21b_CPTAC_protein_GSEA_Hallmark.csv"); cc <- TAB_("21c_protein_vs_mRNA_pathway_concordance.csv"); pr2 <- TAB_("21a_CPTAC_proteins_vs_TMEM220_mRNA.csv")
cp[, pw := gsub("_", " ", sub("HALLMARK_", "", pathway))]
cp[, lab := c(EPITHELIAL_MESENCHYMAL_TRANSITION = "EMT", OXIDATIVE_PHOSPHORYLATION = "OXPHOS")[sub("HALLMARK_", "", pathway)]]
cp[is.na(lab), lab := pw]
# hand-placed labels (repel left overlaps in this dense cluster)
lb10 <- merge(cp[padj < 0.05 & abs(NES) > 1.9, .(pathway, lab, NES_TCGA_mRNA, NES)], data.table(
  pathway = paste0("HALLMARK_", c("COAGULATION", "COMPLEMENT", "APICAL_JUNCTION", "EPITHELIAL_MESENCHYMAL_TRANSITION", "MYOGENESIS", "HYPOXIA", "ALLOGRAFT_REJECTION", "OXIDATIVE_PHOSPHORYLATION", "MYC_TARGETS_V2")),
  tx = c(0.95, 0.95, 0.95, 2.25, 2.25, 2.25, 4.4, -1.35, 0.95), ty = c(3.4, 2.9, 2.4, 3.5, 3.1, 2.7, 0.9, -2.25, -2.3),
  hj = c(1, 1, 1, 0, 0, 0, 1, 1, 0)), by = "pathway")
p <- ggplot(cp, aes(NES_TCGA_mRNA, NES, colour = padj < 0.05)) + geom_hline(yintercept = 0, colour = "grey70") + geom_vline(xintercept = 0, colour = "grey70") +
  geom_point(size = 1.4) + geom_segment(data = lb10, aes(x = tx, y = ty, xend = NES_TCGA_mRNA, yend = NES), colour = COL$hi, linewidth = 0.2, inherit.aes = FALSE) +
  geom_label(data = lb10, aes(tx, ty, label = lab, hjust = hj), size = 3, family = "serif", colour = COL$hi, label.size = 0, label.padding = unit(0.6, "pt"), fill = "white", inherit.aes = FALSE) +
  scale_y_continuous(limits = c(-2.4, 3.6)) + scale_x_continuous(limits = c(-2.2, 4.4), breaks = -2:4) +
  scale_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = COL$hi), labels = c("Protein FDR ≥ 0.05", "Protein FDR < 0.05")) +
  labs(x = "NES, TCGA mRNA co-expression", y = "NES, CPTAC protein correlation", title = "Pathway concordance: mRNA versus protein",
       subtitle = sprintf("CPTAC (n=117); rho = %.2f across 50 Hallmarks\n%d gene sets significant in the same direction", cc$spearman_NES, cc$sig_both_same_direction))
sp(p, "F10A_CPTAC_pathway_concordance")
tp <- rbind(head(pr2[FDR < 0.05][order(-rho)], 15), head(pr2[FDR < 0.05][order(rho)], 15))
p <- ggplot(tp, aes(rho, reorder(protein, rho), fill = rho > 0)) + geom_col(width = 0.7) + scale_fill_manual(values = c(`FALSE` = COL$acc, `TRUE` = COL$hi), guide = "none") +
  labs(x = "Spearman rho with TMEM220 mRNA", y = NULL, title = sprintf("Top correlated proteins (%d at FDR < 0.05)", nrow(pr2[FDR < 0.05]))) + theme(axis.text.y = element_text(size = 8))
sp(p, "F10B_CPTAC_top_proteins", W1, 3.6)
cs10 <- cp[padj < 0.05][order(NES)][, pw := factor(pw, levels = pw)]
p <- ggplot(cs10, aes(NES, pw, fill = NES > 0)) + geom_col(width = 0.7) + geom_vline(xintercept = 0) +
  scale_fill_manual(values = c(`FALSE` = COL$acc, `TRUE` = COL$hi), guide = "none") + theme(axis.text.y = element_text(size = 8)) +
  labs(x = "Normalised enrichment score (protein level)", y = NULL, title = sprintf("Hallmark gene sets enriched at the protein level (%d at FDR < 0.05)", nrow(cs10)))
sp(p, "F10C_CPTAC_Hallmark", W2, 3.6)

# ---------------- Supplementary ---------------------------------------------------------------------------------------------------
gvv <- TAB_("08d_TMEM220_diagnostic_GEO_sample_values.csv")
rr <- rbindlist(lapply(unique(gvv$cohort), function(co) { d <- gvv[cohort == co]
  r <- roc(d$group, d$TMEM220, levels = c("Normal", "Tumor"), direction = ">", quiet = TRUE)
  data.table(cohort = sprintf("%s (AUC %.3f)", co, as.numeric(auc(r))), fpr = 1 - r$specificities, tpr = r$sensitivities)[order(fpr, tpr)] }))
p <- ggplot(rr, aes(fpr, tpr, colour = cohort)) + geom_abline(linetype = 2, colour = "grey60") + geom_path(linewidth = 0.6) + coord_equal() +
  labs(x = "1 - Specificity", y = "Sensitivity", title = "ROC curves of the seven GEO validation cohorts") + theme(legend.position = "right")
sp(p, "S1A_GEO_ROC", W2, 3.4)
gx <- xd[study == "GTEX"]
p <- ggplot(gx, aes(reorder(site, x, median), x, fill = site == "Breast")) + geom_boxplot(outlier.size = 0.2, linewidth = 0.3) + coord_flip() +
  scale_fill_manual(values = c("grey85", COL$normal), guide = "none") + labs(x = NULL, y = "TMEM220 log₂(TPM + 0.001)", title = "TMEM220 across GTEx normal tissues")
sp(p, "S2A_GTEx_tissues", W1 + 1, 4.4)
pr9 <- B[probe %in% c("cg02025583"), .(beta, type)]
p <- ggplot(B[probe %in% ISL], aes(type, beta, fill = type)) + geom_boxplot(outlier.size = 0.2) + facet_wrap(~ probe, nrow = 1) +
  scale_fill_manual(values = c(Normal = COL$normal, Tumour = COL$tumor), guide = "none") + labs(x = NULL, y = "β", title = "Individual island CpGs, TCGA-BRCA")
sp(p, "S3A_island_CpGs", W2, H)
CN <- readRDS(file.path(CACHE, "tcga_TMEM220_copy_number.rds"))[!is.na(CN)]
CN[, cat := factor(fifelse(CN <= 1, "Loss (CN ≤ 1)", fifelse(CN == 2, "Neutral (CN = 2)", "Gain (CN ≥ 3)")), levels = c("Loss (CN ≤ 1)", "Neutral (CN = 2)", "Gain (CN ≥ 3)"))]
CN[, TMEM220 := { s <- cl$sample[match(substr(sample_id, 1, 16), cl$sid)]; o <- rep(NA_real_, length(s)); k <- !is.na(s); o[k] <- ex[GENE, s[k]]; o }]
cnr <- TAB_("09h_TCGA_TMEM220_CN_vs_expression.csv")
p <- ggplot(CN[!is.na(TMEM220)], aes(cat, TMEM220, fill = cat)) + geom_boxplot(outlier.size = 0.3, width = 0.6) +
  scale_fill_manual(values = c(COL$acc, "grey80", COL$hi), guide = "none") +
  labs(x = NULL, y = "TMEM220 log₂(TPM + 1)", title = "Copy number versus expression", subtitle = sprintf("TCGA-BRCA; Spearman rho = %.2f, %s", cnr$rho_CN_expr, fp(cnr$p_CN_expr)))
sp(p, "S3B_copy_number")
pc12 <- TAB_("12a_TMEM220_pancancer_tumor_vs_normal.csv")[!is.na(log2FC)][order(log2FC)]
pc12[, type := factor(type, levels = type)]
p <- ggplot(pc12, aes(type, log2FC, fill = call)) + geom_col(width = 0.75) + geom_hline(yintercept = 0) +
  scale_fill_manual(values = c(`Down (>=2-fold)` = COL$acc, Down = "#9ECAE1", ns = "grey80", Up = "#FCBBA1", `Up (>=2-fold)` = COL$hi)) +
  labs(x = NULL, y = "log₂ fold change (tumour vs normal)", title = "TMEM220 across TCGA tumour types (TCGA + GTEx normals)") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1), legend.position = "right")
sp(p, "S4A_pancancer_foldchange", W2, H + 0.3)
r17 <- TAB_("17a_TMEM220_multivariable_Cox_per_cohort.csv")[!grepl("METABRIC", cohort) & PAM50_in_model == FALSE & marker == "Lowest quartile vs rest" & population == "All"]
m17 <- TAB_("17b_TMEM220_multivariable_meta.csv")[marker == "Lowest quartile vs rest" & population == "All"]
mv <- function(ep) { f <- rbind(r17[endpoint == ep, .(lab = sprintf("%s (n=%d; %s)", cohort, n, covariates), HR, lo, hi, kind = "Cohort")],
                                m17[endpoint == ep, .(lab = sprintf("Pooled: %s (k=%d)", tolower(analysis), k), HR, lo, hi, kind = "Pooled")])
  f[, lab := factor(lab, levels = rev(lab))]
  ggplot(f, aes(HR, lab)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey60") + geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25) +
    geom_point(aes(colour = kind, shape = kind), size = 1.8) + scale_colour_manual(values = c(Cohort = COL$acc, Pooled = COL$hi), guide = "none") +
    scale_shape_manual(values = c(Cohort = 15, Pooled = 18), guide = "none") + scale_x_log10() + theme(axis.text.y = element_text(size = 8)) +
    labs(x = "Adjusted HR, lowest quartile vs rest (95% CI)", y = NULL, title = sprintf("Multivariable Cox models: %s", ifelse(ep == "OS", "overall survival", "relapse"))) }
sp(mv("Relapse"), "S5A_multivariable_relapse", W2, 3.2)
sp(mv("OS"), "S5B_multivariable_OS", W2, 2.7)
cat(length(PANELS), "panels built
")
