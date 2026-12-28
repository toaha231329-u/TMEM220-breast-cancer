# Step 1: TMEM220 in laser-microdissected breast tissue
# usage: Rscript 01_microdissected.R <data_dir> <out_dir>
suppressMessages({library(data.table); library(metafor); library(affy); library(openxlsx)})
a <- commandArgs(TRUE); D <- a[1]; O <- a[2]
rd <- function(g) {
  L <- readLines(gzfile(Sys.glob(file.path(D, g, "*matrix.txt.gz"))[1])); L <- gsub('"', "", L)
  f <- function(k) strsplit(grep(k, L, value = TRUE)[1], "\t")[[1]][-1]
  i <- grep("^!series_matrix_table_begin", L); j <- grep("^!series_matrix_table_end", L)
  m <- fread(text = L[(i + 1):(j - 1)], sep = "\t", header = TRUE)
  list(title = f("^!Sample_title"), gsm = f("^!Sample_geo_accession"), id = as.character(m[[1]]), x = as.matrix(m[, -1]))
}
val <- list()
add <- function(ds, pr, pat, grp, y) val[[length(val) + 1]] <<- data.table(dataset = ds, probe = pr, patient = as.character(pat), group = grp, log2 = as.numeric(y))

# GSE14548 (Affymetrix X3P): epithelium and stroma, paired. DCIS arrays are analysed in run_DCIS_progression_TMEM220.R and are left out here.
s <- rd("GSE14548"); t <- s$title; k <- sub(".*-", "", t)
g <- c(N = "Normal epithelium", INV = "Invasive epithelium", NSS = "Normal stroma", INVS = "Invasive stroma")[k]
ok <- !is.na(g); add("GSE14548", "Hs.154574.0.A1_3p_at", sub("-.*", "", t)[ok], g[ok], s$x[s$id == "Hs.154574.0.A1_3p_at", ok])

# GSE5764 (GPL570): normexp background, quantile normalisation, median polish from CEL files; normal ductal + lobular averaged per patient. MAS5 calls for detectability.
cel <- list.files(file.path(D, "GSE5764/raw"), "CEL.gz$", full.names = TRUE)
ab <- ReadAffy(filenames = cel); pmx <- limma::normalizeQuantiles(limma::backgroundCorrect.matrix(pm(ab), method = "normexp", normexp.method = "saddle", verbose = FALSE))
mp <- medpolish(log2(pmx[probeNames(ab) == "229693_at", ]), trace.iter = FALSE); r <- mp$overall + mp$col
call <- exprs(mas5calls(ab, verbose = FALSE))["229693_at", ]
s <- rd("GSE5764"); idx <- match(s$gsm, sub("[._].*", "", basename(cel))); stopifnot(!anyNA(idx))
pat <- sub("_.*", "", s$title); tum <- grepl("tumor", s$title)
d <- data.table(pat, tum, y = r[idx])[, .(y = mean(y)), by = .(pat, tum)]
add("GSE5764", "229693_at", d$pat, ifelse(d$tum, "Invasive epithelium", "Normal epithelium"), d$y)
det <- data.table(dataset = "GSE5764", probe = "229693_at", rule = "MAS5 present/marginal call", n_detected = sum(call != "A"), n = length(call))

# GSE72644 (GPL6480): tumour vs mean of three normal ducts, paired. Patient 8 gave two series (8a, 8b): averaged.
s <- rd("GSE72644"); pat <- sub("[ab]?_.*", "", s$title); tum <- grepl("Tumor$", s$title)
for (p in c("A_23_P4069", "A_24_P116700")) {
  d <- data.table(pat, tum, y = s$x[s$id == p, ])[, .(y = mean(y)), by = .(pat, tum)]
  add("GSE72644", p, d$pat, ifelse(d$tum, "Invasive epithelium", "Normal epithelium"), d$y) }

# GSE38959 (GPL4133): TNBC cells vs normal ductal cells, unpaired
s <- rd("GSE38959"); g <- ifelse(grepl("^triple", s$title), "Invasive epithelium", ifelse(grepl("^normal mam", s$title), "Normal epithelium", NA)); ok <- !is.na(g)
for (p in list(c("10433", "A_23_P4069"), c("15282", "A_24_P116700"))) add("GSE38959", p[2], s$gsm[ok], g[ok], log2(s$x[s$id == p[1], ok]))

# GSE33692 (GPL5175 exon array): normal vs invasive epithelium, only 3 normals
s <- rd("GSE33692"); g <- ifelse(grepl("^NORMAL.*E$", s$title), "Normal epithelium", ifelse(grepl("^IDC.*E$", s$title), "Invasive epithelium", NA)); ok <- !is.na(g)
add("GSE33692", "3745525", s$title[ok], g[ok], log2(s$x[s$id == "3745525", ok]))

# GSE83591 (GPL14550): probe never above background, listed but not used as evidence
s <- rd("GSE83591"); ok <- grepl("Epithelium", s$title, ignore.case = TRUE)
add("GSE83591", "A_33_P3266639", s$gsm[ok], ifelse(grepl("Tumor", s$title[ok]), "Invasive epithelium", "Normal epithelium"), s$x[s$id == "A_33_P3266639", ok])

# Agilent feature-extraction flags (extracted from the raw files)
for (g in c("GSE72644", "GSE38959", "GSE83591")) { f <- fread(file.path(D, "flags", paste0(g, "_fe.tsv")))
  z <- f[, .(rule = "Agilent IsWellAboveBG flag", n_detected = sum(gWell == 1), n = .N), by = probe]; det <- rbind(det, cbind(dataset = g, z)[, names(det), with = FALSE]) }
L <- readLines(gzfile(file.path(D, "gpl/GPL571.txt.gz"))); det <- rbind(det, data.table(dataset = "GSE10797", probe = "none on GPL571", rule = paste("TMEM220 rows in the platform table:", sum(grepl("TMEM220|NM_001004313", L))), n_detected = 0, n = 66))
fwrite(det, file.path(O, "S_TMEM220_detectability.csv"))

val <- rbindlist(val); fwrite(val, file.path(O, "microdissected_values.csv"))
paired <- c("GSE14548", "GSE5764", "GSE72644")
res <- val[group %in% c("Normal epithelium", "Invasive epithelium"), {
  n <- log2[group == "Normal epithelium"]; t <- log2[group == "Invasive epithelium"]
  if (dataset %in% paired) { w <- dcast(.SD, patient ~ group, value.var = "log2"); w <- w[complete.cases(w)]
    dd <- w[["Invasive epithelium"]] - w[["Normal epithelium"]]; tt <- t.test(dd)
    .(design = "paired", n_normal = nrow(w), n_invasive = nrow(w), log2FC = mean(dd), se = sd(dd) / sqrt(length(dd)), lo = tt$conf.int[1], hi = tt$conf.int[2], P_t = tt$p.value, P_wilcoxon = wilcox.test(dd, exact = TRUE)$p.value, n_lower = sum(dd < 0))
  } else { tt <- t.test(t, n); .(design = "unpaired", n_normal = length(n), n_invasive = length(t), log2FC = mean(t) - mean(n), se = unname(tt$stderr), lo = tt$conf.int[1], hi = tt$conf.int[2], P_t = tt$p.value, P_wilcoxon = wilcox.test(t, n, exact = TRUE)$p.value, n_lower = NA_integer_) }
}, by = .(dataset, probe)]
fwrite(res, file.path(O, "microdissected_normal_vs_invasive.csv")); print(res); print(det)
# Manuscript rule for two-probe platforms: use the higher-expressed probe (A_23_P4069 here). The other probe is a sensitivity analysis.
pool <- function(d, lab) { m <- metafor::rma(yi = d$log2FC, sei = d$se, method = "REML", test = "knha"); data.table(analysis = lab, k = m$k, log2FC = m$b[1], lo = m$ci.lb, hi = m$ci.ub, P = m$pval, I2 = m$I2) }
use <- res[dataset != "GSE83591"]
P <- rbind(pool(use[probe != "A_24_P116700"], "Main: higher-expressed probe"), pool(use[probe != "A_23_P4069"], "Sensitivity: other Agilent probe"), pool(use[probe != "A_24_P116700" & dataset != "GSE33692"], "Main without GSE33692 (3 normals)"))
fwrite(P, file.path(O, "microdissected_pooled.csv")); print(P)
w <- dcast(val[dataset == "GSE14548"], patient ~ group, value.var = "log2")
st <- rbindlist(lapply(list(c("Invasive stroma", "Normal stroma"), c("Normal stroma", "Normal epithelium"), c("Invasive stroma", "Invasive epithelium")), function(k) { d <- na.omit(w[[k[1]]] - w[[k[2]]]); tt <- t.test(d); data.table(contrast = paste(k, collapse = " - "), n = length(d), log2FC = mean(d), lo = tt$conf.int[1], hi = tt$conf.int[2], P_t = tt$p.value, P_wilcoxon = wilcox.test(d, exact = TRUE)$p.value) }))
fwrite(st, file.path(O, "GSE14548_stroma_contrasts.csv")); print(st)

# GSE141828: RNA-seq of microdissected NORMAL breast (epithelium, stroma, adipose), log2 CPM
g <- function(k) { d <- read.xlsx(file.path(D, "GSE141828", paste0("GSE141828_RNAseq_Microdissected_Breast_", k, ".xlsx"))); h <- which(d[[1]] == "Symbol")
  i <- which(d[[1]] == "TMEM220"); b <- grep("^Raw", names(d), ignore.case = TRUE); a0 <- grep("Log2CPM", names(d)); j <- a0:(b - 1)
  data.table(compartment = k, sample = unlist(d[h, j]), log2cpm = as.numeric(unlist(d[i, j]))) }
n <- rbindlist(lapply(c("Epithelium", "Stroma", "Adipose_Tissue"), g))[!is.na(log2cpm)]
fwrite(n, file.path(O, "GSE141828_normal_compartments.csv")); print(n[, .(n = .N, mean = mean(log2cpm), sd = sd(log2cpm), median = median(log2cpm)), by = compartment]); print(head(n)); print(n[, kruskal.test(log2cpm, factor(compartment))$p.value])
