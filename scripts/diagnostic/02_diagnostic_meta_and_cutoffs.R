# 02_diagnostic_meta_and_cutoffs.R
# 8-cohort AUC meta-analysis, GSE70947 probe audit,
# locked mRNA cut-off (GPL570) and locked methylation cut-off.
# Usage: Rscript 02_diagnostic_meta_and_cutoffs.R <geo_dir> <meth_dir> <frma_csv> <out_dir>
#   geo_dir/<GSE>/<GSE>_series_matrix.txt.gz (GEO); meth_dir/<GSE>.txt = header and the four
#   TMEM220 probe rows of the methylation series matrices; meth_dir/TCGA.csv = the same four
#   probes from UCSC Xena (TCGA.BRCA.sampleMap/HumanMethylation450);
#   frma_csv = combined output of 01_uniform_fRMA_GPL570.R
suppressPackageStartupMessages({library(data.table); library(pROC); library(metafor)})
a <- commandArgs(TRUE); geo <- a[1]; meth <- a[2]; frma_csv <- a[3]; out <- a[4]
dir.create(out, FALSE, TRUE)
w <- function(d, f) fwrite(d, file.path(out, f))

read_gse <- function(path) {
  l <- readLines(gzfile(path)); b <- grep("^!series_matrix_table_begin", l)
  f <- function(k) { x <- grep(paste0("^!Sample_", k, "\t"), l[1:b], value = TRUE)
    lapply(strsplit(x, "\t"), function(v) gsub('"', "", v[-1])) }
  e <- grep("^!series_matrix_table_end", l)
  d <- fread(text = l[(b + 1):(e - 1)], header = TRUE, na.strings = c("NA", "null", ""))
  m <- as.matrix(d[, -1]); rownames(m) <- as.character(d[[1]])
  list(m = m, title = f("title")[[1]], source = f("source_name_ch1")[[1]], ch = f("characteristics_ch1"))
}
matrix_file <- function(g) file.path(geo, g, paste0(g, if (g == "GSE29044") "-GPL570" else "", "_series_matrix.txt.gz"))
HK <- c("200801_x_at", "212581_x_at", "211720_x_at")

# ---- 1. TMEM220 values, one row per tumour / normal sample ------------------------------
load1 <- function(g, probe, plat, tum, nor, log2it = FALSE) {
  s <- read_gse(matrix_file(g)); x <- s$m[probe, ]; if (log2it) x <- log2(x)
  hk <- if (plat == "GPL570") x - colMeans(s$m[HK, ]) else NA_real_
  t <- paste(s$title, s$source, vapply(seq_along(s$title), function(i) paste(sapply(s$ch, `[`, i), collapse = "|"), ""), sep = "|")
  grp <- ifelse(grepl(tum, t), "Tumour", ifelse(grepl(nor, t), "Normal", NA))
  d <- data.table(cohort = g, platform = plat, gsm = colnames(s$m), title = s$title, group = grp, x = x, hk = hk,
                  pct = colMeans(sweep(s$m, 2, s$m[probe, ], "<"), na.rm = TRUE))
  d[!is.na(group)]
}
L <- list(
  GSE10780  = load1("GSE10780",  "229693_at",   "GPL570",  "Invasive ductal", "Unremarkable"),
  GSE42568  = load1("GSE42568",  "229693_at",   "GPL570",  "Breast tissue, cancer", "Breast tissue, normal"),
  GSE29044  = load1("GSE29044",  "229693_at",   "GPL570",  "tumor/normal: T", "tumor/normal: N"),
  GSE65194  = load1("GSE65194",  "229693_at",   "GPL570",  "Breast tumor sample", "Healthy breast"),
  GSE70947  = load1("GSE70947",  "21850",       "GPL13607", "tissue: tumor", "tissue: normal"),
  GSE109169 = load1("GSE109169", "3745525",     "GPL5175", "-Tumor", "-Normal"),
  # GEO values of GSE22820 are linear GeneSpring ratios, so log2 is taken here
  GSE22820  = load1("GSE22820",  "A_24_P116700", "GPL6480", "primary breast cancer", "normal breast tissue", TRUE))
# GSE29431: fRMA values from the CEL files (01_uniform_fRMA_GPL570.R), groups from the GEO sample titles
F <- fread(frma_csv); F[, gsm := sub("^(GSM[0-9]+).*", "\\1", gsm)]; F[, hk := TMEM220 - (ACTB + GAPDH + RPLP0) / 3]
u <- read_gse(matrix_file("GSE29431")); u <- data.table(gsm = colnames(u$m), group = ifelse(grepl("^Normal", u$title), "Normal", "Tumour"))
u <- merge(u, F, by = "gsm")
L$GSE29431 <- u[, .(cohort = "GSE29431", platform = "GPL570", gsm, title = gsm, group, x = TMEM220, hk, pct = NA_real_)]
# Patient / tumour identifier; replicate arrays share one identifier
L$GSE65194[, id := sub("_rep[AB]$", "", title)]
L$GSE10780[, id := paste(group, sub("^[NT]?([0-9]+).*", "\\1", title))]
for (g in names(L)) if (is.null(L[[g]]$id)) L[[g]][, id := gsm]
collapse <- function(d) d[, .(x = mean(x), hk = mean(hk), n_arrays = .N), by = .(cohort, platform, group, id)]
cat("GSE65194 arrays:", L$GSE65194[, .N, by = group][, paste(group, N, collapse = "; ")], "\n")
D <- L; D$GSE65194 <- collapse(L$GSE65194); D$GSE10780 <- collapse(L$GSE10780) # one value per patient
cat("GSE65194 unique:", D$GSE65194[, .N, by = group][, paste(group, N, collapse = "; ")], "\n")

roc1 <- function(g, x, dir = ">") roc(g, x, levels = c("Normal", "Tumour"), direction = dir, quiet = TRUE)
met <- function(d) {
  d <- d[is.finite(x)]; T <- d[group == "Tumour", x]; N <- d[group == "Normal", x]; nt <- length(T); nn <- length(N)
  r <- roc1(d$group, d$x); ci <- as.numeric(ci.auc(r)); se <- sqrt(var(r))
  sp <- sqrt(((nt - 1) * var(T) + (nn - 1) * var(N)) / (nt + nn - 2))
  g <- (1 - 3 / (4 * (nt + nn - 2) - 1)) * (mean(T) - mean(N)) / sp
  data.table(cohort = d$cohort[1], platform = d$platform[1], tumour_n = nt, normal_n = nn, log2FC = mean(T) - mean(N),
             hedges_g = g, g_se = sqrt((nt + nn) / (nt * nn) + g^2 / (2 * (nt + nn))),
             P = wilcox.test(T, N, exact = FALSE)$p.value, auc = ci[2], lo = ci[1], hi = ci[3], auc_se = se)
}
M <- rbindlist(lapply(D, met)); print(M, digits = 3); w(M, "table_8cohort_metrics.csv")
w(rbindlist(lapply(D, function(d) d[, .(cohort, platform, id, group, tmem220 = x, hk_delta = hk)])), "sample_values_8cohorts.csv")

# ---- 2. Meta-analyses -----------------------------------------------------------------
sets <- list(
  "All 8 cohorts (primary)" = M$cohort,
  "Without GSE70947 (sensitivity)" = setdiff(M$cohort, "GSE70947"),
  "Without GSE29431" = setdiff(M$cohort, "GSE29431"),
  "GPL570 only, 5 cohorts" = M[platform == "GPL570", cohort],
  "GPL570 only, without GSE29431" = setdiff(M[platform == "GPL570", cohort], "GSE29431"),
  "Non-GPL570, 3 cohorts" = M[platform != "GPL570", cohort])
pool <- function(n) { d <- M[cohort %in% sets[[n]]]
  r <- rma(auc, sei = auc_se, data = d); p <- predict(r)
  k <- rma(auc, sei = auc_se, data = d, test = "knha")
  l <- rma(qlogis(auc), sei = auc_se / (auc * (1 - auc)), data = d); lp <- predict(l, transf = plogis)
  h <- rma(hedges_g, sei = g_se, data = d)
  data.table(analysis = n, k = nrow(d), AUC = r$beta[1], lo = r$ci.lb, hi = min(1, r$ci.ub), pi_lo = p$pi.lb, pi_hi = min(1, p$pi.ub),
    I2 = r$I2, tau2 = r$tau2, Q = r$QE, Q_p = r$QEp, HK_lo = k$ci.lb, HK_hi = min(1, k$ci.ub),
    logit_AUC = lp$pred, logit_lo = lp$ci.lb, logit_hi = lp$ci.ub, logit_I2 = l$I2, g = h$beta[1], g_lo = h$ci.lb, g_hi = h$ci.ub, g_I2 = h$I2) }
S <- rbindlist(lapply(names(sets), pool)); print(S, digits = 3); w(S, "table_pooled_results.csv")
loo <- rbindlist(lapply(M$cohort, function(c0) { r <- rma(auc, sei = auc_se, data = M[cohort != c0])
  l <- rma(qlogis(auc), sei = auc_se / (auc * (1 - auc)), data = M[cohort != c0])
  data.table(left_out = c0, AUC = r$beta[1], lo = r$ci.lb, hi = min(1, r$ci.ub), I2 = r$I2, logit_AUC = plogis(l$beta[1]), logit_I2 = l$I2) }))
print(loo, digits = 3); w(loo, "table_leave_one_out.csv")
mt <- rma(auc, sei = auc_se, mods = ~ I(platform == "GPL570"), data = M[cohort != "GSE70947"])
cat("Platform moderator without GSE70947: P =", mt$QMp, "\n")
# One value per patient in GSE10780 (143 normal arrays come from fewer patients)
p1 <- collapse(L$GSE10780); cat("GSE10780 per patient:", p1[, .N, by = group][, paste(group, N, collapse = "; ")], "\n"); print(met(p1), digits = 3)

# ---- 3. GSE70947 probe audit ------------------------------------------------------------
s5 <- read_gse(file.path(geo, "GSE70905", "GSE70905_series_matrix.txt.gz")); g5 <- ifelse(grepl("adenocarcinoma", s5$source), "Tumour", "Normal") # normal = adjacent (47) + reduction mammoplasty (43)

s7 <- read_gse(matrix_file("GSE70947")); g7 <- ifelse(grepl("adjacent", s7$source), "Normal", "Tumour")
aud <- function(s, g, row, coh, plat, probe) { x <- s$m[row, ]; ok <- is.finite(x); r <- ci.auc(roc1(g[ok], x[ok])); mn <- rowMeans(s$m, na.rm = TRUE)
  data.table(cohort = coh, platform = plat, probe = probe, tumour_n = sum(ok & g == "Tumour"), normal_n = sum(ok & g == "Normal"),
    not_measured = sum(!ok), signal_percentile = 100 * mean(mn < mn[row], na.rm = TRUE), log2FC = mean(x[ok & g == "Tumour"]) - mean(x[ok & g == "Normal"]),
    auc = r[2], lo = r[1], hi = r[3]) }
A <- rbind(aud(s7, g7, "21850", "GSE70947", "GPL13607", "A_33_P3266639"),
           aud(s5, g5, "10433", "GSE70905", "GPL4133", "A_23_P4069"),
           aud(s5, g5, "15282", "GSE70905", "GPL4133", "A_24_P116700"))
x <- s7$m["21850", ]; x[is.na(x)] <- min(x, na.rm = TRUE) - 1
cat("GSE70947 with not-measured arrays set to lowest: AUC", auc(roc1(g7, x)), "\n")
pp <- merge(data.table(p = sub("-.*", "", s7$title), g = g7, x = s7$m["21850", ])[g == "Tumour"],
            data.table(p = sub("-.*", "", s7$title), g = g7, x = s7$m["21850", ])[g == "Normal"], by = "p")[is.finite(x.x) & is.finite(x.y)]
cat("GSE70947 pairs", nrow(pp), "lower in tumour", sum(pp$x.x < pp$x.y), "paired P", wilcox.test(pp$x.x, pp$x.y, paired = TRUE)$p.value, "\n")
s2 <- read_gse(matrix_file("GSE22820")); g2 <- ifelse(grepl("cancer", s2$source), "Tumour", "Normal")
for (p in c("A_24_P116700", "A_23_P4069")) A <- rbind(A, aud(list(m = log2(s2$m)), g2, p, "GSE22820", "GPL6480", p))
print(A, digits = 3); w(A, "table_probe_audit.csv")
# What the pooled result would be with the well-measured sister cohort GSE70905 (A_23_P4069) in place of GSE70947
b <- A[probe == "A_23_P4069" & cohort == "GSE70905"]; rr <- roc1(g5[is.finite(s5$m["10433", ])], s5$m["10433", ][is.finite(s5$m["10433", ])])
r9 <- rma(c(M$auc, auc(rr)), sei = c(M$auc_se, sqrt(var(rr)))); cat("8 cohorts + GSE70905: ", r9$beta[1], r9$ci.lb, r9$ci.ub, "I2", r9$I2, "\n")

# ---- 4. Locked GPL570 mRNA cut-off --------------------------------------------------------
F <- merge(F, rbindlist(lapply(L[c("GSE10780", "GSE42568", "GSE29044", "GSE65194", "GSE29431")], function(d) d[, .(gsm, group, id)])), by = "gsm")
FU <- F[, .(x = mean(TMEM220), hk = mean(hk)), by = .(cohort, group, id)]
GD <- rbindlist(lapply(D[c("GSE10780", "GSE42568", "GSE29044", "GSE65194", "GSE29431")], function(d) d[, .(cohort, group, id, x, hk)]))
apply_cut <- function(d, v, lab, dir = "<=") {
  tr <- d[cohort == "GSE10780"]; cut <- coords(roc1(tr$group, tr[[v]]), "best", best.method = "youden", ret = "threshold")[1, 1]
  rbindlist(lapply(unique(d$cohort), function(c0) { e <- d[cohort == c0]; pr <- e[[v]] <= cut; t <- e$group == "Tumour"
    s <- binom.test(sum(pr & t), sum(t))$conf.int; q <- binom.test(sum(!pr & !t), sum(!t))$conf.int
    data.table(method = lab, cohort = c0, role = if (c0 == "GSE10780") "Training" else "External", tumour_n = sum(t), normal_n = sum(!t), cutoff = cut,
      auc = as.numeric(auc(roc1(e$group, e[[v]]))), normal_median = median(e[[v]][!t]), tumour_median = median(e[[v]][t]),
      sens = mean(pr[t]), sens_lo = s[1], sens_hi = s[2], spec = mean(!pr[!t]), spec_lo = q[1], spec_hi = q[2]) }))
}
C <- rbind(apply_cut(GD, "hk", "Housekeeping-normalised, values as deposited"),
           apply_cut(FU, "hk", "Housekeeping-normalised, uniform fRMA"),
           apply_cut(FU, "x", "TMEM220 alone, uniform fRMA"))
print(C, digits = 3); w(C, "table_mRNA_locked_cutoff.csv"); w(FU, "sample_values_uniform_fRMA.csv")
U <- rbindlist(lapply(split(FU, FU$cohort), function(d) met(d[, platform := "GPL570"])))
print(U, digits = 3); w(U, "table_GPL570_uniform_fRMA_metrics.csv")
ru <- rma(auc, sei = auc_se, data = U); cat("GPL570 uniform fRMA pooled:", ru$beta[1], ru$ci.lb, ru$ci.ub, "I2", ru$I2, "\n")

# ---- 5. Locked methylation cut-off ---------------------------------------------------------
cg <- c("cg00549475", "cg02025583", "cg08989441", "cg01275588")
T0 <- fread(file.path(meth, "TCGA.csv")); ty <- substr(T0$sample, 14, 15)
T0 <- T0[ty %in% c("01", "11")][, group := ifelse(substr(sample, 14, 15) == "11", "Normal", "Tumour")]
rdm <- function(g) { l <- readLines(file.path(meth, paste0(g, ".txt"))); sp <- strsplit(l, "\t"); k <- gsub('"', "", sapply(sp, `[`, 1))
  n <- length(sp[[which(k == "ID_REF")]]) - 1
  v <- lapply(cg, function(p) { z <- sp[[which(k == p)]][-1]; length(z) <- n; as.numeric(z) }); names(v) <- cg
  list(d = as.data.table(v), l = lapply(sp, function(z) gsub('"', "", z[-1])), k = k) }
a6 <- rdm("GSE66695"); d6 <- a6$d[, group := ifelse(a6$l[[which(a6$k == "!Sample_source_name_ch1")]] == "Tumor", "Tumour", "Normal")]
a9 <- rdm("GSE69914"); st <- Filter(function(z) grepl("^status", z[1]), a9$l)[[1]]; d9 <- a9$d[, st := sub(".*: *", "", st)]
print(table(GSE69914_status = d9$st)); a1 <- rdm("GSE101961"); d1 <- a1$d[, group := "Normal"]
V <- list("TCGA-BRCA" = T0, "GSE66695" = d6,
  "GSE69914 (vs healthy normal)" = d9[st %in% c("0", "2")][, group := ifelse(st == "2", "Tumour", "Normal")],
  "GSE69914 (vs adjacent normal)" = d9[st %in% c("1", "2")][, group := ifelse(st == "2", "Tumour", "Normal")],
  "GSE101961 (healthy normal only)" = d1)
for (n in names(V)) V[[n]][, island := rowMeans(.SD, na.rm = TRUE), .SDcols = cg]
set.seed(220)
R <- rbindlist(lapply(c("cg02025583", "cg00549475", "island"), function(v) {
  tr <- V[[1]][is.finite(get(v))]; cut <- coords(roc1(tr$group, tr[[v]], "<"), "best", best.method = "youden", ret = "threshold")[1, 1]
  rbindlist(lapply(names(V), function(n) { e <- V[[n]][is.finite(get(v))]; pr <- e[[v]] >= cut; t <- e$group == "Tumour"
    ci <- if (any(t)) as.numeric(ci.auc(roc1(e$group, e[[v]], "<"))) else rep(NA_real_, 3)
    s <- if (any(t)) binom.test(sum(pr & t), sum(t))$conf.int else c(NA, NA); q <- binom.test(sum(!pr & !t), sum(!t))$conf.int
    data.table(marker = v, cohort = n, tumour_n = sum(t), normal_n = sum(!t), cutoff = cut, auc = ci[2], auc_lo = ci[1], auc_hi = ci[3],
      sens = mean(pr[t]), sens_lo = s[1], sens_hi = s[2], spec = mean(!pr[!t]), spec_lo = q[1], spec_hi = q[2],
      ppv = if (any(t)) sum(pr & t) / sum(pr) else NA, npv = if (any(t)) sum(!pr & !t) / sum(!pr) else NA, TP = sum(pr & t), FN = sum(!pr & t), TN = sum(!pr & !t), FP = sum(pr & !t)) })) }))
print(R, digits = 3); w(R, "table_methylation_locked_cutoff.csv")
tr <- T0[is.finite(cg02025583)]
bt <- replicate(500, { i <- c(sample(which(tr$group == "Tumour"), replace = TRUE), sample(which(tr$group == "Normal"), replace = TRUE))
  coords(roc1(tr$group[i], tr$cg02025583[i], "<"), "best", best.method = "youden", ret = "threshold")[1, 1] })
cat("Bootstrap 95% interval of the TCGA cg02025583 cut-off:", quantile(bt, c(.025, .975)), "\n")
w(rbindlist(lapply(names(V), function(n) V[[n]][, .(cohort = n, group, cg02025583, cg00549475, island)])), "sample_values_methylation.csv")
