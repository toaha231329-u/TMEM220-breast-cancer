# Step 2: breast cell lines (no stroma) - expression and CpG-island methylation
suppressMessages(library(data.table)); a <- commandArgs(TRUE); D <- a[1]; O <- a[2]
hdr <- function(g) { L <- gsub('"', "", readLines(gzfile(Sys.glob(file.path(D, g, "*matrix.txt.gz"))[1]))); L }
row <- function(L, k, n = 1) strsplit(grep(k, L, value = TRUE)[n], "\t")[[1]][-1]
# --- expression ---
L <- hdr("GSE48213"); m <- data.table(gsm = row(L, "^!Sample_geo_acc"), line = sub(",.*", "", row(L, "^!Sample_title")), subtype = sub("subtype: ", "", row(L, "subtype: ")))
v <- sapply(m$gsm, function(g) { d <- read.delim(gzfile(Sys.glob(file.path(D, "GSE48213/raw", paste0(g, "*"))))); d[[2]][d[[1]] == "ENSG00000187824"] })
m[, y := log2(v + 0.1)][, group := ifelse(subtype == "Non-malignant", "Non-malignant", "Cancer")]
don <- c(`21MT1`="21T",`21MT2`="21T",`21NT`="21T",`21PT`="21T",EFM192A="EFM192",EFM192B="EFM192",EFM192C="EFM192",LY2="MCF7",AU565="SKBR3",ZR75B="ZR751",`T47D Kbluc`="T47D",MCF10F="MCF10",MCF10A="MCF10",`184A1`="184",`184B5`="184")
m[, donor := ifelse(line %in% names(don), don[line], line)]
e1 <- m[, .(dataset = "GSE48213", y = mean(y)), by = .(donor, group)]
L <- hdr("GSE50470"); d <- data.table(s = row(L, "^!Sample_source_name_ch2"), y = as.numeric(row(L, "^23107\t")))
nm <- c("vHMEC-1","vHMEC-2","vHMEC-3","HME-CC","HMEC BL* p2","HMEC CB","ME16C","MCF10A","MCF12A","MCF12F")
d <- d[!grepl("sort|Sort|Mani|Stem|hESC|RFM|PB-|MDA-MB-435", s)][, group := ifelse(s %in% nm, "Non-malignant", "Cancer")]
stopifnot(sum(d$group == "Non-malignant") == length(nm)); d[, donor := s][grepl("^ZR75", s), donor := "ZR75"][grepl("^MCF12", s), donor := "MCF12"]
e2 <- d[, .(dataset = "GSE50470", y = mean(y)), by = .(donor, group)]
L <- hdr("GSE44552"); d <- data.table(s = row(L, "^!Sample_source_name_ch2"), y = as.numeric(row(L, "^A_23_P4069\t")))[s != "MB435"]
d[, group := ifelse(s %in% c("184A1","184B5","MCF10A","MCF12A"), "Non-malignant", "Cancer")][, donor := sub("^184.*", "184", s)]
e3 <- d[, .(dataset = "GSE44552", y = mean(y)), by = .(donor, group)]
E <- rbind(e1, e2, e3); fwrite(E, file.path(O, "cell_line_expression_values.csv"))
re <- E[, { c <- y[group == "Cancer"]; n <- y[group != "Cancer"]; w <- suppressWarnings(wilcox.test(c, n)); .(n_cancer = length(c), n_nonmalignant = length(n), median_cancer = median(c), median_nonmalignant = median(n), diff_medians = median(c) - median(n), AUC_nonmalignant_higher = 1 - unname(w$statistic) / length(c) / length(n), P = w$p.value) }, by = dataset]
fwrite(re, file.path(O, "cell_line_expression_tests.csv")); print(re); print(e2[group != "Cancer"])
# --- methylation ---
cp <- c("cg00549475","cg02025583","cg08989441","cg01275588")
L <- hdr("GSE87177"); t <- row(L, "^!Sample_title"); M <- fread(file.path(D, "meth87.txt"), header = FALSE, sep = "\t"); x <- as.matrix(M[, seq(2, by = 2, length.out = 119), with = FALSE]); p <- as.matrix(M[, seq(3, by = 2, length.out = 119), with = FALSE]); storage.mode(x) <- "numeric"
cat("detection P > 0.01:", sum(p > 0.01, na.rm = TRUE), "of", length(p), "\n"); x[p > 0.01] <- NA; rownames(x) <- gsub('"', "", M[[1]]); colnames(x) <- t
g <- ifelse(t == "HMEC", "HMEC (primary normal epithelium)", ifelse(t == "MCF10A", "MCF10A (immortalised)", ifelse(t %in% c("HUVEC", "HMMEC"), "Endothelial cells", ifelse(grepl("^FFPE", t), "Breast cancer tissue (FFPE)", ifelse(grepl("Pool", t), "Adjacent normal epithelium (pool)", ifelse(grepl("^HVBD", t), "Blood", ifelse(t == "Papilloma", "Papilloma", "Breast cancer cell lines")))))))
A <- data.table(dataset = "GSE87177", sample = t, group = g, t(x[cp, ]))
rs <- function(f, ds) { R <- lapply(strsplit(gsub('"', "", readLines(file.path(D, f))), "\t"), identity); X <- do.call(rbind, lapply(R[-1], function(r) as.numeric(r[-1]))); rownames(X) <- sapply(R[-1], `[`, 1); data.table(dataset = ds, sample = R[[1]][-1], t(X[cp, ])) }
b <- rs("meth44.txt", "GSE44837")[, group := "Breast cancer cell lines"]
k <- rs("meth77.txt", "GSE77348")[grepl("_nt_", sample)][, group := ifelse(grepl("MCF10A", sample), "MCF10A (immortalised)", "Breast cancer cell lines")]
moss <- function(p) { R <- strsplit(gsub('"', "", readLines(file.path(D, paste0("meth122_", p, ".txt")))), "\t"); n <- R[[which(sapply(R, `[`, 1) == "!Sample_title")]][-1]; X <- t(sapply(cp, function(c) as.numeric(R[[which(sapply(R, `[`, 1) == c)]][-1]))); data.table(dataset = "GSE122126", sample = n, t(X)) }
q <- rbind(moss("GPL13534"), moss("GPL21145")); fwrite(q, file.path(O, "GSE122126_all_samples.csv"))
q <- q[grepl("adipocytes|vascular_endothelial", sample)][, group := ifelse(grepl("adip", sample), "Adipocytes", "Endothelial cells")]
Z <- rbind(A, b, k, q, use.names = TRUE)
Z[, line := toupper(gsub("[^A-Za-z0-9]", "", sub("(-array.*|_day3.*|_nt_.*)", "", sample)))][line == "CAMA", line := "CAMA1"][line == "MDA231", line := "MDAMB231"]
Z[, island_mean := rowMeans(.SD), .SDcols = cp]; fwrite(Z, file.path(O, "cell_line_methylation_values.csv"))
cl <- Z[group == "Breast cancer cell lines", lapply(.SD, mean, na.rm = TRUE), by = line, .SDcols = c(cp, "island_mean")]; print(sort(cl$line))
sm <- rbind(cl[, .(group = "Breast cancer cell lines (unique)", n = .N, median = median(cg02025583), min = min(cg02025583), max = max(cg02025583), n_above_0.5 = sum(cg02025583 > .5), island_median = median(island_mean))],
  Z[group != "Breast cancer cell lines", .(n = .N, median = median(cg02025583, na.rm = TRUE), min = min(cg02025583, na.rm = TRUE), max = max(cg02025583, na.rm = TRUE), n_above_0.5 = sum(cg02025583 > .5, na.rm = TRUE), island_median = median(island_mean, na.rm = TRUE)), by = group])
fwrite(sm, file.path(O, "cell_line_methylation_summary.csv")); print(sm)
# expression versus methylation in the same lines
u <- merge(cl, m[group == "Cancer", .(line = toupper(gsub("[^A-Za-z0-9]", "", line)), y)], by = "line"); for (c in c("cg02025583", "island_mean")) { ct <- cor.test(u[[c]], u$y, method = "spearman", exact = FALSE); cat(c, "vs expression: n", nrow(u), "rho", ct$estimate, "P", ct$p.value, "\n") }
