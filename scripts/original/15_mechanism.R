# =============================================================================
# 15  Mechanism of TMEM220 loss and its correlates
#   A. Demethylation rescue in breast cancer cells
#      GSE103426 (HuGene 2.0; MDA-MB-231 & MDA-MB-468, decitabine vs untreated;
#                 transcript cluster 16841435 = TMEM220) + GSE103425 (450K, same
#                 cells: TMEM220 CpG methylation after decitabine)
#      GSE97482  (Agilent two-colour log ratio vs mock; MCF7 + DAC, probe row 43747)
#   B. Estrogen: GSE11324 MCF7 estradiol 0-12 h (GPL570; GREB1/PGR as positive controls)
#   C. TCGA: antisense lncRNA TMEM220-AS1, DNA methylation machinery
#      (DNMT1/3A/3B, TET1-3, UHRF1, EZH2), driver mutations (MAF)
#   D. Pathways reported downstream of TMEM220 in HCC (PI3K-AKT, Wnt/beta-catenin,
#      FOXO): ssGSEA scores vs TMEM220 in TCGA tumours, adjusted for purity
#      (ESTIMATE) and proliferation
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(GEOquery); library(Biobase); library(GSVA); library(msigdbr); library(patchwork) })
DL <- file.path(BASE, "00_DOWNLOADS")
es_of <- function(g) { es <- getGEO(filename = file.path(DL, g, paste0(g, "_series_matrix.txt.gz")), getGPL = FALSE, AnnotGPL = FALSE)
  list(ex = exprs(es), pd = pData(es)) }

# ---- A1. GSE103426 decitabine, RNA ----------------------------------------------------------
m <- es_of("GSE103426"); t <- m$pd$title
a1 <- data.table(sample = colnames(m$ex), title = t, TMEM220 = m$ex["16841435", ],
                 line = ifelse(grepl("^231", t), "MDA-MB-231", "MDA-MB-468"),
                 construct = sub("^(231|468)_([^_]+)_.*$", "\\2", t),
                 DAC = grepl("_dac", t), RA = grepl("_ra", t))
a1 <- a1[RA == FALSE]                                                        # decitabine alone vs untreated
dac_rna <- a1[, { x <- TMEM220[DAC]; y <- TMEM220[!DAC]
  .(n_dac = length(x), n_nt = length(y), mean_nt = mean(y), mean_dac = mean(x), log2FC = mean(x) - mean(y),
    p_t = tryCatch(t.test(x, y)$p.value, error = function(e) NA_real_)) }, by = .(line, construct)]
# overall, with line/construct as blocking factor
fit <- lm(TMEM220 ~ DAC + interaction(line, construct), data = a1)
dac_rna <- rbind(dac_rna, data.table(line = "All", construct = "blocked", n_dac = sum(a1$DAC), n_nt = sum(!a1$DAC),
  log2FC = coef(fit)["DACTRUE"], p_t = summary(fit)$coefficients["DACTRUE", 4]), fill = TRUE)
dac_rna[, dataset := "GSE103426 (RNA)"]

# ---- A2. GSE103425 decitabine, methylation ---------------------------------------------------------
cpgs <- c("cg00549475", "cg02025583", "cg08989441", "cg01275588", "cg26234644", "cg26898567", "cg11750736")
mm <- es_of("GSE103425"); tt <- sub(" \\[methylation\\]", "", mm$pd$title)
pr <- intersect(cpgs, rownames(mm$ex))
a2 <- melt(data.table(probe = pr, mm$ex[pr, , drop = FALSE]), id.vars = "probe", variable.name = "sample", value.name = "beta")
a2[, title := tt[match(sample, colnames(mm$ex))]]
a2 <- a2[!grepl("_ra", title)][, `:=`(line = ifelse(grepl("^231", title), "MDA-MB-231", "MDA-MB-468"), DAC = grepl("_dac", title))]
dac_meth <- a2[, .(beta_nt = mean(beta[!DAC], na.rm = TRUE), beta_dac = mean(beta[DAC], na.rm = TRUE),
                   delta_beta = mean(beta[DAC], na.rm = TRUE) - mean(beta[!DAC], na.rm = TRUE),
                   n_nt = sum(!DAC), n_dac = sum(DAC)), by = .(probe, line)]

# ---- A3. GSE97482 MCF7, log ratio treated / mock ------------------------------------------------------
m3 <- es_of("GSE97482"); t3 <- m3$pd$title
a3 <- data.table(title = t3, lr = as.numeric(m3$ex["43747", ]),
                 treat = sub("^MCF7 Cells treated with (.*) Replicate.*$", "\\1", t3))
mcf_dac <- a3[, .(n = .N, mean_log_ratio_vs_mock = mean(lr), p_vs_0 = tryCatch(t.test(lr)$p.value, error = function(e) NA_real_)), by = treat]
fwrite(rbind(dac_rna, mcf_dac[, .(dataset = "GSE97482 MCF7 (log ratio vs mock)", line = "MCF7", construct = treat, n_dac = n,
                                 log2FC = mean_log_ratio_vs_mock, p_t = p_vs_0)], fill = TRUE),
       file.path(TAB, "15a_TMEM220_decitabine_reexpression.csv"))
fwrite(dac_meth, file.path(TAB, "15b_TMEM220_CpG_methylation_after_decitabine.csv"))

# ---- B. estradiol time course -------------------------------------------------------------------------
m4 <- es_of("GSE11324"); t4 <- m4$pd$title
ex4 <- m4$ex; if (max(ex4, na.rm = TRUE) > 50) ex4 <- log2(pmax(ex4, 1))
e2 <- data.table(time_h = as.numeric(sub("hr.*$", "", t4)), TMEM220 = ex4["229693_at", ], GREB1 = ex4["205862_at", ], PGR = ex4["208305_at", ])
e2l <- melt(e2, id.vars = "time_h", variable.name = "gene")
e2t <- e2l[, { f <- lm(value ~ factor(time_h)); a <- anova(f)
  .(change_12h_vs_0h = mean(value[time_h == 12]) - mean(value[time_h == 0]), anova_p = a$`Pr(>F)`[1]) }, by = gene]
fwrite(e2t, file.path(TAB, "15c_TMEM220_estradiol_MCF7.csv"))

# ---- C. TCGA correlates -----------------------------------------------------------------------------------
expr <- readRDS(file.path(CACHE, "tcga_log2tpm.rds")); clin <- readRDS(file.path(CACHE, "tcga_clin.rds"))
tum <- clin[sample_type == "Primary Tumor"]; nor <- clin[sample_type == "Solid Tissue Normal"]
reg <- c("TMEM220-AS1", "DNMT1", "DNMT3A", "DNMT3B", "TET1", "TET2", "TET3", "UHRF1", "EZH2")
reg <- intersect(reg, rownames(expr))
tme <- readRDS(file.path(CACHE, "tme_scores.rds"))$TCGA
purity <- setNames(tme$Purity, tme$sample)
cc <- rbindlist(lapply(reg, function(g) rbindlist(lapply(list(Tumour = tum, Normal = nor), function(s) {
  x <- expr[GENE, s$sample]; y <- expr[g, s$sample]
  ct <- cor.test(x, y, method = "spearman", exact = FALSE)
  pc <- if (identical(s, tum)) { pu <- purity[s$sample]; k <- !is.na(pu)
    summary(lm(rank(y[k]) ~ rank(x[k]) + pu[k] + factor(s$PAM50[k], exclude = NULL)))$coefficients[2, c(1, 4)] } else c(NA, NA)
  data.table(gene = g, tissue = if (identical(s, tum)) "Tumour" else "Normal", n = length(x), rho = unname(ct$estimate), p = ct$p.value,
             adj_rank_beta = pc[1], adj_p = pc[2])
}), idcol = NULL)))
cc[, FDR := p.adjust(p, "BH")]
as1 <- data.table(gene = "TMEM220-AS1", log2FC_T_vs_N = mean(expr["TMEM220-AS1", tum$sample]) - mean(expr["TMEM220-AS1", nor$sample]),
                  wilcox_p = wilcox.test(expr["TMEM220-AS1", tum$sample], expr["TMEM220-AS1", nor$sample])$p.value)
fwrite(cc, file.path(TAB, "15d_TMEM220_vs_antisense_and_methylation_machinery.csv"))
fwrite(as1, file.path(TAB, "15e_TMEM220-AS1_tumor_vs_normal.csv"))

maf <- readRDS(file.path(INPUT, "TCGA/maf_raw.rds"))
maf <- as.data.table(maf)
bc_col <- intersect(c("Tumor_Sample_Barcode", "tumor_sample_barcode"), names(maf))[1]
maf <- maf[!Variant_Classification %in% c("Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "RNA", "IGR")]
maf[, patient := substr(get(bc_col), 1, 12)]
drivers <- c("TP53", "PIK3CA", "GATA3", "CDH1", "MAP3K1", "KMT2C", "PTEN", "AKT1", "CBFB", "NF1")
mut_pat <- unique(maf$patient)
tm <- tum[patient %in% mut_pat][, TMEM220 := expr[GENE, sample]]
mu <- rbindlist(lapply(drivers, function(g) {
  mp <- unique(maf[Hugo_Symbol == g, patient]); tm[, mut := patient %in% mp]
  if (sum(tm$mut) < 10) return(NULL)
  f <- summary(lm(TMEM220 ~ mut + factor(PAM50, exclude = NULL), data = tm))$coefficients
  data.table(gene = g, n_mut = sum(tm$mut), n_wt = sum(!tm$mut), median_mut = median(tm$TMEM220[tm$mut]), median_wt = median(tm$TMEM220[!tm$mut]),
             wilcox_p = wilcox.test(TMEM220 ~ mut, data = tm)$p.value, PAM50_adj_beta = f["mutTRUE", 1], PAM50_adj_p = f["mutTRUE", 4])
}))
mu[, `:=`(FDR = p.adjust(wilcox_p, "BH"), FDR_adj = p.adjust(PAM50_adj_p, "BH"))]
fwrite(mu, file.path(TAB, "15f_TMEM220_vs_driver_mutations.csv"))

# ---- D. HCC-reported pathways, purity/proliferation adjusted ---------------------------------------------
H <- msigdbr(species = "Homo sapiens", collection = "H")
K <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")
gs <- c(split(H$gene_symbol, H$gs_name), split(K$gene_symbol, K$gs_name)[c("KEGG_FOXO_SIGNALING_PATHWAY", "KEGG_WNT_SIGNALING_PATHWAY")])
gs <- gs[!vapply(gs, is.null, TRUE)]
et <- expr[rowMeans(expr[, tum$sample]) > 0.5, tum$sample]
sc <- gsva(ssgseaParam(et, gs), verbose = FALSE)
pro <- colMeans(sc[c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT"), ])
pw <- rbindlist(lapply(rownames(sc), function(p) {
  y <- sc[p, ]; x <- expr[GENE, colnames(sc)]; pu <- purity[colnames(sc)]; k <- !is.na(pu)
  ct <- cor.test(x, y, method = "spearman", exact = FALSE)
  f <- summary(lm(scale(y[k]) ~ scale(x[k]) + pu[k] + pro[k]))$coefficients
  data.table(pathway = p, rho = unname(ct$estimate), p = ct$p.value, beta_adj_purity_prolif = f[2, 1], p_adj = f[2, 4])
}))
pw[, `:=`(FDR = p.adjust(p, "BH"), FDR_adj = p.adjust(p_adj, "BH"))]; setorder(pw, p_adj)
fwrite(pw, file.path(TAB, "15g_TMEM220_vs_pathway_ssGSEA_TCGA.csv"))

# ---- figures --------------------------------------------------------------------------------------------------
pA <- ggplot(a1, aes(ifelse(DAC, "Decitabine", "Untreated"), TMEM220, colour = construct)) +
  geom_point(position = position_jitter(width = 0.1), size = 2) + facet_wrap(~ line) +
  labs(x = NULL, y = "TMEM220 (HuGene 2.0, log2)", colour = "Construct", title = "Decitabine re-expression (GSE103426)")
pB <- ggplot(a3, aes(treat, lr)) + geom_hline(yintercept = 0, linetype = 2) + geom_point(size = 2) +
  labs(x = NULL, y = "log ratio vs mock", title = "MCF7 (GSE97482)") + theme(axis.text.x = element_text(angle = 30, hjust = 1))
pC <- ggplot(e2l[, .(m = mean(value), s = sd(value) / sqrt(.N)), by = .(time_h, gene)][, m0 := m - m[time_h == 0], by = gene],
             aes(time_h, m0, colour = gene)) + geom_line() + geom_point() +
  labs(x = "Hours of estradiol", y = "Change vs 0 h (log2)", colour = NULL, title = "MCF7 + E2 (GSE11324)")
pD <- ggplot(pw[grepl("PI3K|WNT|FOXO|E2F|G2M|ESTROGEN|NOTCH|HEDGEHOG|TNFA|HYPOXIA|EMT|EPITHELIAL", pathway)],
             aes(beta_adj_purity_prolif, reorder(sub("HALLMARK_|KEGG_", "", pathway), beta_adj_purity_prolif), colour = FDR_adj < 0.05)) +
  geom_vline(xintercept = 0, linetype = 2) + geom_point(size = 2) +
  scale_colour_manual(values = c(`FALSE` = "grey50", `TRUE` = "#c0392b"), labels = c("FDR >= 0.05", "FDR < 0.05")) +
  labs(x = "Std beta (TMEM220 -> pathway score), adj. purity + proliferation", y = NULL, colour = NULL, title = "Pathways (TCGA tumours)")
save_plot((pA | pB | pC) / pD + plot_annotation(tag_levels = "A"), "Fig17_TMEM220_mechanism", w = 15, h = 11)

options(width = 220)
print(dac_rna); print(dac_meth); print(mcf_dac); print(e2t); print(cc); print(as1); print(mu); print(head(pw, 20))
