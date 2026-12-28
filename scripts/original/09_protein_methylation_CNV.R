# =============================================================================
# 09  Protein, DNA methylation and copy number for TMEM220
#   A. Protein: Human Protein Atlas (v25 tables + gene JSON), CPTAC breast
#      proteomes (PDC000120 Krug 2020, PDC000173 Mertins 2016; matrices already on
#      disk), Taiwan paired T/N cohort (Mol Cancer 2026,
#      Table S1F proteome / S1E RNA log2 tumour/normal).
#   B. TCGA 450K methylation (GDC sesame betas): TMEM220 CpGs, tumour vs normal,
#      methylation-expression correlation.
#   C. TCGA copy number (GDC ASCAT3 gene level) and METABRIC GISTIC calls;
#      expression by copy number; joint model expression ~ CN + promoter beta.
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(readxl); library(jsonlite); library(patchwork) })
UNIPROT <- "Q6QAJ8"

# ---- A. protein -----------------------------------------------------------------------
hpa <- fromJSON(file.path(BASE, "00_DOWNLOADS/HPA/TMEM220_HPA_gene.json"))
hpa_tab <- data.table(field = c("Antibody", "Protein tissue specificity", "Protein cell type specificity",
                                "RNA tissue specific nTPM", "RNA single cell type specific nCPM",
                                "Cancer prognostics - Breast Invasive Carcinoma (TCGA)"),
                      value = vapply(c("Antibody", "Protein tissue specificity", "Protein cell type specificity",
                                       "RNA tissue specific nTPM", "RNA single cell type specific nCPM",
                                       "Cancer prognostics - Breast Invasive Carcinoma (TCGA)"),
                                     function(k) paste(unlist(hpa[[k]]), collapse = "; "), ""))
hpa_rows <- rbindlist(lapply(c("HPA_v25_normal_ihc_data.tsv.zip", "HPA_v25_cancer_data.tsv.zip", "HPA_v25_cancer_cptac.tsv.zip"), function(z) {
  x <- fread(cmd = sprintf('unzip -p "%s"', file.path(INPUT, "HPA_tables", z)))
  data.table(table = z, n_rows_TMEM220 = nrow(x[`Gene name` == GENE]),
             rows = paste(apply(x[`Gene name` == GENE], 1, paste, collapse = " | "), collapse = " || "))
}))
pdc <- rbindlist(lapply(c("PDC000120", "PDC000173"), function(s) {
  m <- fromJSON(file.path(INPUT, "proteomics", paste0(s, "_log2ratio.json")))$data[[1]]
  genes <- m[-1, 1]; data.table(study = s, proteins_in_matrix = length(genes), TMEM220_quantified = GENE %in% genes)
}))
tw_file <- file.path(INPUT, "proteomics/Taiwan_MolCancer2026_supp/Table S1.xlsx")
rd <- function(sheet) { x <- suppressMessages(read_excel(tw_file, sheet = sheet, col_names = FALSE))
  h <- which(apply(x[1:10, ], 1, function(r) any(r %in% c("Accession", "Gene", "ID"))))[1]
  y <- x[-(1:h), ]; names(y) <- as.character(unlist(x[h, ])); y }
prot <- rd("TableS1F_proteome_log2TN"); rna <- rd("Table S1E_geneExpression_log2TN")
tw <- list(protein_quantified = UNIPROT %in% prot$Accession)
tw_res <- NULL
if (GENE %in% rna$Gene) {
  v <- suppressWarnings(as.numeric(unlist(rna[rna$Gene == GENE, -1]))); v <- v[!is.na(v)]
  w <- wilcox.test(v, mu = 0, conf.int = TRUE)
  tw_res <- data.table(cohort = "Taiwan paired T/N (Mol Cancer 2026)", layer = "mRNA log2 T/N", n = length(v),
                       n_lower_in_tumor = sum(v < 0), median_log2TN = median(v), HL = w$estimate,
                       HL_lo = w$conf.int[1], HL_hi = w$conf.int[2], p = w$p.value,
                       percentile_among_genes = {
                         allm <- apply(rna[, -1], 1, function(r) median(suppressWarnings(as.numeric(r)), na.rm = TRUE))
                         mean(allm <= median(v), na.rm = TRUE) })
  tw$mRNA_values <- v
}
if (tw$protein_quantified) {
  v <- suppressWarnings(as.numeric(unlist(prot[prot$Accession == UNIPROT, -1]))); v <- v[!is.na(v)]
  w <- wilcox.test(v, mu = 0, conf.int = TRUE)
  tw_res <- rbind(tw_res, data.table(cohort = "Taiwan paired T/N (Mol Cancer 2026)", layer = "protein log2 T/N", n = length(v),
                  n_lower_in_tumor = sum(v < 0), median_log2TN = median(v), HL = w$estimate, HL_lo = w$conf.int[1],
                  HL_hi = w$conf.int[2], p = w$p.value), fill = TRUE)
}
fwrite(hpa_tab, file.path(TAB, "09a_HPA_TMEM220_summary.csv"))
fwrite(hpa_rows, file.path(TAB, "09b_HPA_tables_TMEM220_rows.csv"))
fwrite(pdc[, Taiwan_protein_quantified := tw$protein_quantified], file.path(TAB, "09c_proteomics_TMEM220_coverage.csv"))
if (!is.null(tw_res)) fwrite(tw_res, file.path(TAB, "09d_Taiwan_TMEM220_tumor_vs_normal.csv"))

# ---- B. methylation ----------------------------------------------------------------------
suppressPackageStartupMessages(library(IlluminaHumanMethylation450kanno.ilmn12.hg19))
ann <- as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19))
hit <- vapply(strsplit(ann$UCSC_RefGene_Name, ";"), function(g) GENE %in% g, TRUE)
probes <- ann[hit, c("Name", "chr", "pos", "UCSC_RefGene_Group", "Relation_to_Island")]
probes$promoter <- grepl("TSS1500|TSS200|5'UTR|1stExon", probes$UCSC_RefGene_Group)
mmap <- fread(file.path(INPUT, "TCGA/methylation_UUID_GDC_mapping.csv"))
meth_cache <- file.path(CACHE, "tcga_TMEM220_methylation_betas.rds")
if (!file.exists(meth_cache)) {
  B <- rbindlist(lapply(seq_len(nrow(mmap)), function(i) {
    x <- fread(mmap$file[i], header = FALSE, col.names = c("probe", "beta"))
    x[probe %in% probes$Name][, sample_id := mmap$sample_id[i]]
  }))
  saveRDS(B, meth_cache)
}
B <- readRDS(meth_cache)
B[, type := fifelse(substr(sample_id, 14, 15) == "11", "Normal", fifelse(substr(sample_id, 14, 15) == "01", "Tumor", NA_character_))]
B <- B[!is.na(type)]
expr <- readRDS(file.path(CACHE, "tcga_log2tpm.rds")); clin <- readRDS(file.path(CACHE, "tcga_clin.rds"))
clin[, sid := substr(sample, 1, 16)]
ex_of <- function(sid) { s <- clin$sample[match(sid, clin$sid)]; out <- rep(NA_real_, length(s))
  k <- !is.na(s) & s %in% colnames(expr); out[k] <- expr[GENE, s[k]]; out }
B[, TMEM220 := ex_of(sample_id)]
mt <- B[, {
  t <- beta[type == "Tumor"]; n <- beta[type == "Normal"]
  ct <- if (sum(type == "Tumor" & !is.na(TMEM220) & !is.na(beta)) > 20)
    cor.test(beta[type == "Tumor"], TMEM220[type == "Tumor"], method = "spearman", exact = FALSE) else NULL
  .(n_tumor = sum(!is.na(t)), n_normal = sum(!is.na(n)), mean_beta_tumor = mean(t, na.rm = TRUE), mean_beta_normal = mean(n, na.rm = TRUE),
    delta_beta = mean(t, na.rm = TRUE) - mean(n, na.rm = TRUE),
    wilcox_p = tryCatch(wilcox.test(t, n)$p.value, error = function(e) NA_real_),
    rho_expr_tumor = if (is.null(ct)) NA_real_ else unname(ct$estimate), p_expr = if (is.null(ct)) NA_real_ else ct$p.value)
}, by = probe]
mt <- merge(as.data.table(probes)[, .(probe = Name, pos, region = UCSC_RefGene_Group, island = Relation_to_Island, promoter)], mt, by = "probe")
setorder(mt, pos); mt[, `:=`(FDR_TN = p.adjust(wilcox_p, "BH"), FDR_expr = p.adjust(p_expr, "BH"))]
fwrite(mt, file.path(TAB, "09e_TCGA_TMEM220_methylation_by_CpG.csv"))
prom <- B[probe %in% probes$Name[probes$promoter], .(prom_beta = mean(beta, na.rm = TRUE)), by = .(sample_id, type, TMEM220)]
pm_t <- prom[type == "Tumor" & !is.na(TMEM220)]
meth_sum <- data.table(n_promoter_CpGs = sum(probes$promoter), n_tumor = nrow(prom[type == "Tumor"]), n_normal = nrow(prom[type == "Normal"]),
  promoter_beta_tumor = median(prom[type == "Tumor", prom_beta]), promoter_beta_normal = median(prom[type == "Normal", prom_beta]),
  TN_wilcox_p = wilcox.test(prom_beta ~ type, data = prom)$p.value,
  rho_promoter_expr_tumor = cor(pm_t$prom_beta, pm_t$TMEM220, method = "spearman"),
  p_promoter_expr = cor.test(pm_t$prom_beta, pm_t$TMEM220, method = "spearman", exact = FALSE)$p.value)
fwrite(meth_sum, file.path(TAB, "09f_TCGA_TMEM220_promoter_methylation_summary.csv"))

# ---- C. copy number -----------------------------------------------------------------------
cmap <- fread(file.path(INPUT, "TCGA/CNV_with_TCGA_ID.csv"))[sample_type == "Primary Tumor"]
cmap[, method := fifelse(grepl("ascat3", file), "ascat3", fifelse(grepl("ascat2", file), "ascat2", "other"))]
cmap <- cmap[order(sample_id, factor(method, levels = c("ascat3", "ascat2", "other")))][!duplicated(sample_id)]
cn_cache <- file.path(CACHE, "tcga_TMEM220_copy_number.rds")
if (!file.exists(cn_cache)) {
  CN <- rbindlist(lapply(seq_len(nrow(cmap)), function(i) {
    x <- fread(cmap$file[i], select = c("gene_name", "copy_number"))[gene_name == GENE]
    data.table(sample_id = cmap$sample_id[i], method = cmap$method[i], CN = if (nrow(x)) x$copy_number[1] else NA_real_)
  }))
  saveRDS(CN, cn_cache)
}
CN <- readRDS(cn_cache)[!is.na(CN)]
CN[, cat := factor(fifelse(CN <= 1, "Loss (CN<=1)", fifelse(CN == 2, "Neutral (CN=2)", "Gain (CN>=3)")),
                   levels = c("Loss (CN<=1)", "Neutral (CN=2)", "Gain (CN>=3)"))]
CN[, TMEM220 := ex_of(substr(sample_id, 1, 16))]
CN <- merge(CN, prom[type == "Tumor", .(sample_id, prom_beta)], by = "sample_id", all.x = TRUE)
cn_freq <- CN[, .N, by = cat][, pct := 100 * N / sum(N)]
cnt <- CN[!is.na(TMEM220)]
cn_res <- data.table(n = nrow(cnt), rho_CN_expr = cor(cnt$CN, cnt$TMEM220, method = "spearman"),
                     p_CN_expr = cor.test(cnt$CN, cnt$TMEM220, method = "spearman", exact = FALSE)$p.value,
                     KW_p = kruskal.test(TMEM220 ~ cat, data = cnt)$p.value)
jm <- lm(TMEM220 ~ pmin(CN, 6) + prom_beta, data = cnt[!is.na(prom_beta)])
joint <- data.table(term = names(coef(jm)), estimate = coef(jm), p = summary(jm)$coefficients[, 4],
                    R2 = summary(jm)$r.squared, n = nobs(jm))
mb_cna <- fread(cmd = sprintf('grep -P "^(Hugo_Symbol|%s)\\t" "%s"', GENE, file.path(SRC$mb_dir, "data_cna.txt")))
mbv <- as.numeric(unlist(mb_cna[Hugo_Symbol == GENE, -(1:2)]))
mb_freq <- data.table(call = c(-2, -1, 0, 1, 2), label = c("Deep deletion", "Shallow deletion", "Diploid", "Gain", "Amplification"))
mb_freq[, `:=`(N = vapply(call, function(k) sum(mbv == k, na.rm = TRUE), 1L))][, pct := 100 * N / sum(N)]
fwrite(cn_freq, file.path(TAB, "09g_TCGA_TMEM220_copy_number_frequency.csv"))
fwrite(cn_res,  file.path(TAB, "09h_TCGA_TMEM220_CN_vs_expression.csv"))
fwrite(joint,   file.path(TAB, "09i_TCGA_TMEM220_expression_CN_methylation_lm.csv"))
fwrite(mb_freq, file.path(TAB, "09j_METABRIC_TMEM220_GISTIC_frequency.csv"))

# ---- figures --------------------------------------------------------------------------------
pA <- ggplot(mt, aes(factor(pos), delta_beta, fill = promoter)) + geom_col() +
  geom_text(aes(label = ifelse(FDR_TN < 0.05, "*", "")), vjust = -0.3) +
  scale_fill_manual(values = c(`FALSE` = "grey60", `TRUE` = "#c0392b"), labels = c("body/other", "promoter")) +
  labs(x = "TMEM220 CpG (chr17 position)", y = "Mean beta tumour - normal", fill = NULL,
       title = "TCGA 450K: TMEM220 CpGs, tumour vs normal", subtitle = "* FDR < 0.05") +
  theme(axis.text.x = element_text(angle = 90, size = 6), legend.position = "bottom")
pB <- ggplot(prom, aes(type, prom_beta, fill = type)) + geom_boxplot(outlier.size = 0.4) +
  scale_fill_manual(values = c(Normal = "#7fb3d5", Tumor = "#e59866"), guide = "none") +
  labs(x = NULL, y = "Mean promoter beta", title = sprintf("Promoter methylation (P = %.1e)", meth_sum$TN_wilcox_p))
pC <- ggplot(pm_t, aes(prom_beta, TMEM220)) + geom_point(size = 0.6, alpha = 0.4) + geom_smooth(method = "lm", colour = "#c0392b") +
  labs(x = "Mean promoter beta", y = "TMEM220 log2(TPM+1)", title = sprintf("Tumours: rho = %.2f", meth_sum$rho_promoter_expr_tumor))
pD <- ggplot(cnt, aes(cat, TMEM220, fill = cat)) + geom_boxplot(outlier.size = 0.4) +
  scale_fill_manual(values = c("#2a6fdb", "grey80", "#c0392b"), guide = "none") +
  labs(x = NULL, y = "TMEM220 log2(TPM+1)", title = sprintf("Copy number vs expression (rho = %.2f)", cn_res$rho_CN_expr))
save_plot((pA | pB) / (pC | pD) + plot_annotation(tag_levels = "A"), "Fig10_TMEM220_methylation_CNV", w = 13, h = 10)
if (!is.null(tw$mRNA_values)) {
  pT <- ggplot(data.table(v = tw$mRNA_values), aes(v)) + geom_histogram(bins = 40, fill = "#2a6fdb") + geom_vline(xintercept = 0, linetype = 2) +
    labs(x = "TMEM220 mRNA log2(tumour / paired normal)", y = "Patients", title = "Taiwan paired cohort (Mol Cancer 2026)")
  save_plot(pT, "Fig11_TMEM220_Taiwan_paired_TN", w = 6, h = 4)
}

options(width = 200)
print(hpa_tab); print(hpa_rows[, .(table, n_rows_TMEM220)]); print(pdc); print(tw$protein_quantified); print(tw_res)
print(mt[, .(probe, pos, region, island, n_tumor, n_normal, d = round(delta_beta, 3), FDR_TN = signif(FDR_TN, 2), rho = round(rho_expr_tumor, 2), FDR_expr = signif(FDR_expr, 2))])
print(meth_sum); print(cn_freq); print(cn_res); print(joint); print(mb_freq)
