# Step 3: patient-paired normal luminal versus malignant epithelial cells, GSE176078
suppressMessages(library(data.table)); a <- commandArgs(TRUE); D <- a[1]; O <- a[2]; W <- file.path(D, "sc/Wu_etal_2021_BRCA_scRNASeq"); set.seed(1)
m <- fread(file.path(W, "metadata.csv")); setnames(m, c(1, 2), c("cell", "patient")); g <- readLines(file.path(W, "count_matrix_genes.tsv")); stopifnot(identical(m$cell, readLines(file.path(W, "count_matrix_barcodes.tsv"))))
s <- fread(file.path(D, "sc/sel.txt")); i <- s[V1 == which(g == "TMEM220")]; m[, t := 0L]; m[i$V2, t := i$V3]
m[, comp := fcase(celltype_major == "Cancer Epithelial", "Malignant", celltype_minor %in% c("Luminal Progenitors", "Mature Luminal"), "Normal luminal", celltype_minor == "Myoepithelial", "Normal myoepithelial", default = NA_character_)]
fwrite(m[, .(cells = .N, detected_pct = 100 * mean(t > 0), CP10K = 1e4 * sum(t) / sum(nCount_RNA), median_UMI = as.numeric(median(nCount_RNA))), by = .(celltype_major, celltype_minor)][order(-CP10K)], file.path(O, "GSE176078_all_cell_types.csv"))
f <- function(d) d[, .(cells = .N, det = 100 * mean(t > 0), pb = 1e4 * sum(t) / sum(nCount_RNA), pos = if (any(t > 0)) mean(log2(1 + 1e4 * t[t > 0] / nCount_RNA[t > 0])) else NA_real_), by = .(patient, subtype)]
test <- function(norm, thr, dat = m) { x <- f(dat[comp == "Malignant"]); y <- f(dat[comp %in% norm]); j <- merge(x, y, by = c("patient", "subtype"), suffixes = c("_mal", "_nor"))[cells_mal >= thr & cells_nor >= thr]
  out <- rbindlist(lapply(c("det", "pb", "pos"), function(k) { p <- j[[paste0(k, "_mal")]]; q <- j[[paste0(k, "_nor")]]; ok <- !is.na(p + q); p <- p[ok]; q <- q[ok]
    data.table(measure = c(det = "Detection rate (%)", pb = "Pseudobulk CP10K", pos = "log2(CP10K+1) in positive cells")[[k]], normal = paste(norm, collapse = " + "), min_cells = thr, patients = length(p), median_normal = median(q), median_malignant = median(p), n_lower_in_malignant = sum(p < q), P_wilcoxon = if (length(p) > 1) wilcox.test(p, q, paired = TRUE, exact = TRUE)$p.value else NA) })); list(j, out) }
r <- test("Normal luminal", 10); fwrite(r[[1]], file.path(O, "GSE176078_per_patient.csv")); print(r[[1]])
R <- rbind(r[[2]], test("Normal luminal", 5)[[2]], test("Normal luminal", 20)[[2]], test(c("Normal luminal", "Normal myoepithelial"), 10)[[2]], test("Normal myoepithelial", 10)[[2]])
# same patients, malignant and normal cells matched one-to-one on UMI depth (removes the sequencing-depth difference)
R[, analysis := "all cells"]; pt <- r[[1]]$patient
dm <- replicate(200, { z <- m[patient %in% pt & comp %in% c("Malignant", "Normal luminal")]; o <- z[, { b <- cut(log2(nCount_RNA), seq(7, 18, .5)); k <- unlist(lapply(levels(b), function(l) { x <- which(b == l & comp == "Malignant"); y <- which(b == l & comp != "Malignant"); n <- min(length(x), length(y)); c(x[sample.int(length(x), n)], y[sample.int(length(y), n)]) })); .SD[k] }, by = patient]
  d <- dcast(o[, .(v = 100 * mean(t > 0)), by = .(patient, comp)], patient ~ comp, value.var = "v"); c(median(d$Malignant), median(d[["Normal luminal"]]), sum(d$Malignant < d[["Normal luminal"]]), nrow(d), suppressWarnings(wilcox.test(d$Malignant, d[["Normal luminal"]], paired = TRUE)$p.value)) })
q <- apply(dm, 1, median); R <- rbind(R, data.table(measure = "Detection rate (%)", normal = "Normal luminal", min_cells = 10, patients = q[4], median_normal = q[2], median_malignant = q[1], n_lower_in_malignant = q[3], P_wilcoxon = q[5], analysis = "UMI-depth matched, median of 200 draws"))
fwrite(R, file.path(O, "GSE176078_paired_tests.csv")); print(R)
# patient-level fold change (pseudobulk, small offset for zeros)
j <- r[[1]]; lf <- log2((j$pb_mal + .01) / (j$pb_nor + .01)); cat("median log2FC", median(lf), "\n"); w <- wilcox.test(lf, conf.int = TRUE); cat("HL", w$estimate, w$conf.int, "\n")
