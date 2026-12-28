# =============================================================================
# 06  Which cells express TMEM220? Single-cell localisation in two breast
#     cancer scRNA-seq atlases.
#   - GSE176078 (Wu 2021, 26 tumours, TISCH log-normalised h5) with the authors'
#     major and minor labels (normal epithelium incl. myoepithelial, cancer
#     epithelium, CAFs, PVL, endothelial, immune).
#   - Bassez 2021 BioKey cohort 1 (31 patients, raw counts), author labels.
#   The large source files are read once; a small gene subset is cached in
#   data_cache/ and reused on later runs.
#   Per cell type: % cells with TMEM220 > 0, mean log-normalised expression,
#   patient-level pseudobulk, and share of all TMEM220 signal per cell type.
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(Matrix); library(rhdf5); library(patchwork) })

markers <- c(GENE, "TMEM220-AS1", "KRT14", "KRT5", "ACTA2", "TP63", "OXTR", "MYH11", "KRT8", "KRT18", "EPCAM",
             "ESR1", "PECAM1", "VWF", "CDH5", "ACKR1", "PDGFRB", "RGS5", "COL1A1", "DCN", "PTPRC", "S100B",
             "SOX10", "ID4", "MKI67")

# ---- GSE176078 ----------------------------------------------------------------
h5   <- file.path(INPUT, "GSE176078/BRCA_GSE176078_expression.h5")
meta <- fread(file.path(INPUT, "GSE176078/BRCA_GSE176078_CellMetainfo_table.tsv"))
sub1 <- file.path(CACHE, "GSE176078_TMEM220_marker_subset.rds")
if (!file.exists(sub1)) {
  feat <- as.character(h5read(h5, "/matrix/features/name")); bc <- as.character(h5read(h5, "/matrix/barcodes"))
  indptr <- as.numeric(h5read(h5, "/matrix/indptr"))
  keep_idx <- which(feat %in% markers); row_map <- integer(length(feat)); row_map[keep_idx] <- seq_along(keep_idx)
  pieces <- list()
  for (s in seq(1, length(bc), by = 10000)) {
    e <- min(s + 9999, length(bc)); a <- indptr[s] + 1; b <- indptr[e + 1]; if (b < a) next
    idx <- as.integer(h5read(h5, "/matrix/indices", start = a, count = b - a + 1)) + 1L
    val <- as.numeric(h5read(h5, "/matrix/data", start = a, count = b - a + 1))
    col <- rep(s:e, times = diff(indptr[s:(e + 1)])); k <- row_map[idx] > 0
    pieces[[length(pieces) + 1]] <- data.table(i = row_map[idx[k]], j = col[k], x = val[k])
  }
  trip <- rbindlist(pieces)
  X1 <- sparseMatrix(i = trip$i, j = trip$j, x = trip$x, dims = c(length(keep_idx), length(bc)),
                     dimnames = list(feat[keep_idx], bc))
  saveRDS(X1, sub1, compress = "xz"); rm(trip, pieces); gc()
}
X1 <- readRDS(sub1)
m1 <- meta[match(colnames(X1), Cell)]
m1[, celltype := Celltype_major]
m1[Celltype_major == "Cancer Epithelial", celltype := "Cancer epithelial"]
# TISCH left the authors' normal-epithelium cells (4,561) unlabelled (NA; TISCH calls them malignant).
# Split them by marker score into myoepithelial-like (KRT14/KRT5/ACTA2/TP63/OXTR) vs luminal-like.
myo <- intersect(c("KRT14", "KRT5", "ACTA2", "TP63", "OXTR"), rownames(X1))
lum <- intersect(c("KRT8", "KRT18", "ESR1"), rownames(X1))
myo_score <- Matrix::colMeans(X1[myo, ]) - Matrix::colMeans(X1[lum, ])
m1[is.na(Celltype_major) & `Celltype (major-lineage)` == "Malignant",
   celltype := ifelse(myo_score[is.na(m1$Celltype_major) & m1$`Celltype (major-lineage)` == "Malignant"] > 0,
                      "Normal epithelial: myoepithelial-like", "Normal epithelial: luminal-like")]
message("GSE176078: ", ncol(X1), " cells; TMEM220 detected in ", round(100 * mean(X1[GENE, ] > 0), 2), "% of cells")

# ---- Bassez 2021 cohort 1 ------------------------------------------------------------
bz_dir <- file.path(INPUT, "Bassez2021")
sub2 <- file.path(CACHE, "Bassez_TMEM220_marker_subset_counts.rds")
bmeta <- fread(file.path(bz_dir, "1872-BIOKEY_metaData_cohort1_web.csv"))
if (!file.exists(sub2)) {
  full <- readRDS(file.path(bz_dir, "1863-counts_cells_cohort1.rds"))
  X2 <- as(full[intersect(markers, rownames(full)), ], "CsparseMatrix"); rm(full); gc()
  saveRDS(X2, sub2, compress = "xz")
}
X2 <- readRDS(sub2)
m2 <- bmeta[match(colnames(X2), Cell)]
L2 <- X2 %*% Diagonal(x = 1e4 / m2$nCount_RNA); L2@x <- log1p(L2@x)       # log-normalise (author library size)
m2[, celltype := cellType]
message("Bassez: ", ncol(X2), " cells; TMEM220 detected in ", round(100 * mean(X2[GENE, ] > 0), 2), "% of cells")

# ---- summaries ---------------------------------------------------------------------------
summarise <- function(L, m, cohort) {
  x <- as.numeric(L[GENE, ]); d <- data.table(celltype = m$celltype, patient = if ("Patient" %in% names(m)) m$Patient else m$patient_id, x)
  d <- d[!is.na(celltype)]
  ct <- d[, .(cells = .N, pct_detected = 100 * mean(x > 0), mean_expr = mean(x), sum_expr = sum(x)), by = celltype]
  ct[, share_of_TMEM220_signal := 100 * sum_expr / sum(sum_expr)]
  # patient pseudobulk: mean per patient x celltype (>= 20 cells), then median across patients
  pb <- d[, if (.N >= 20) .(mean_expr = mean(x), pct = 100 * mean(x > 0)), by = .(patient, celltype)]
  ct <- merge(ct, pb[, .(n_patients = .N, median_patient_pct = median(pct), median_patient_mean = median(mean_expr)), by = celltype],
              by = "celltype", all.x = TRUE)
  ct[, cohort := cohort]; setorder(ct, -pct_detected); list(ct = ct, pb = pb[, cohort := cohort])
}
s1 <- summarise(X1, m1, "GSE176078 (Wu 2021)")
s2 <- summarise(L2, m2, "Bassez 2021 cohort 1")
ct <- rbind(s1$ct, s2$ct); pb <- rbind(s1$pb, s2$pb)
fwrite(ct, file.path(TAB, "06a_TMEM220_scRNA_by_celltype.csv"))
fwrite(pb, file.path(TAB, "06b_TMEM220_scRNA_patient_pseudobulk.csv"))

# Does detection in malignant cells exceed the background of e.g. T cells? (patient-level paired test)
cmp <- rbindlist(lapply(list(list(pb = s1$pb, a = "Cancer epithelial"), list(pb = s2$pb, a = "Cancer_cell")), function(z) {
  w <- dcast(z$pb, patient ~ celltype, value.var = "pct")
  others <- setdiff(names(w), c("patient", z$a))
  rbindlist(lapply(others, function(o) { k <- !is.na(w[[z$a]]) & !is.na(w[[o]]); if (sum(k) < 5) return(NULL)
    data.table(cohort = z$pb$cohort[1], comparison = paste(o, "vs", z$a), n_patients = sum(k),
               median_diff_pct = median(w[[o]][k] - w[[z$a]][k]),
               paired_wilcox_p = wilcox.test(w[[o]][k], w[[z$a]][k], paired = TRUE)$p.value) }))
}))
cmp[, FDR := p.adjust(paired_wilcox_p, "BH")]
fwrite(cmp, file.path(TAB, "06c_TMEM220_celltype_vs_malignant_paired.csv"))

# ---- figures ----------------------------------------------------------------------------
pA <- ggplot(ct, aes(pct_detected, reorder(paste(cohort, celltype, sep = " | "), pct_detected), fill = cohort)) +
  geom_col() + scale_fill_manual(values = c("#2a6fdb", "#c0392b")) +
  labs(x = "% of cells with TMEM220 > 0", y = NULL, fill = NULL, title = "TMEM220 detection by cell type") +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7))
pB <- ggplot(pb, aes(reorder(celltype, pct, median), pct, fill = cohort)) + geom_boxplot(outlier.size = 0.4) +
  coord_flip() + facet_wrap(~ cohort, scales = "free_y") + scale_fill_manual(values = c("#2a6fdb", "#c0392b"), guide = "none") +
  labs(x = NULL, y = "% TMEM220+ cells per patient (cell types with >= 20 cells)", title = "Patient-level detection")
save_plot(pA | pB, "Fig7_TMEM220_singlecell", w = 15, h = 8)

options(width = 200)
print(ct[, .(cohort, celltype, cells, pct = round(pct_detected, 2), mean = signif(mean_expr, 3),
             share = round(share_of_TMEM220_signal, 1), n_patients, med_pt_pct = round(median_patient_pct, 2))])
print(cmp[order(cohort, paired_wilcox_p)])
