# Step 4: stroma-, endothelium- and purity-adjusted bulk models in TCGA-BRCA and SCAN-B
# usage: Rscript 04_bulk_adjusted.R <data_dir> <out_dir> <TCGA|SCANB>
suppressMessages({library(data.table); library(survival); library(fgsea)}); a <- commandArgs(TRUE); D <- a[1]; O <- a[2]; C <- a[3]; set.seed(1); setDTthreads(2)
sig <- fread(file.path(D, "sig/estimate_genes.csv")); cg <- unique(fread(file.path(D, "sig/common_genes.csv"))$hgnc_symbol)
mcp <- fread(file.path(D, "sig/genes.txt")); names(mcp)[1:2] <- c("gene", "cell")
estimate <- function(X) { X <- X[rownames(X) %in% c(cg, unlist(sig)), ]; n <- nrow(X); ss <- function(r, S) { o <- order(r, decreasing = TRUE); h <- o %in% S; w <- r[o]^0.25; sum(cumsum(h * w) / sum(w[h]) - cumsum(!h) / (n - sum(h))) }
  R <- apply(X, 2, rank); R <- 10000 * R / n; S1 <- which(rownames(X) %in% sig$stromal_signature); S2 <- which(rownames(X) %in% sig$immune_signature); cat("ESTIMATE genes used: common", n, "stromal", length(S1), "immune", length(S2), "\n")
  data.table(sample = colnames(X), stromal = apply(R, 2, ss, S1), immune = apply(R, 2, ss, S2)) }
sc <- function(X, g) { g <- intersect(g, rownames(X)); colMeans(X[g, , drop = FALSE]) }
z <- function(v) as.numeric(scale(v)); rz <- function(v) as.numeric(scale(rank(v, na.last = "keep")))
if (C == "TCGA") { d <- fread(cmd = paste("zcat", file.path(D, "xena/HiSeqV2.gz"))) } else d <- fread(cmd = paste("zcat", Sys.glob(file.path(D, "SCANB/*csv.gz"))))
G <- d[[1]]; X <- as.matrix(d[, -1]); rm(d); invisible(gc()); X <- X[!duplicated(G), ]; rownames(X) <- G[!duplicated(G)]
if (C == "TCGA") {
  cl <- fread(file.path(D, "xena/BRCA_clinicalMatrix")); su <- fread(file.path(D, "xena/BRCA_survival.txt"))
  fem <- cl[gender != "MALE", sampleID]; ty <- substr(colnames(X), 14, 15); keep <- colnames(X) %in% fem & ty %in% c("01", "11"); X <- X[, keep]; ty <- ty[keep]
} else { X <- X[, !grepl("repl", colnames(X))]; ty <- rep("01", ncol(X)) }
stopifnot("TMEM220" %in% rownames(X)); X <- X[apply(X, 1, sd) > 0, ]
S <- estimate(X); S[, `:=`(type = ty, TMEM220 = X["TMEM220", ], endo = sc(X, mcp[cell == "Endothelial cells", gene]), fibro = sc(X, mcp[cell == "Fibroblasts", gene]),
  adipo = sc(X, c("ADIPOQ", "PLIN1", "CIDEC", "LEP", "FABP4")), prolif = rowMeans(scale(t(X[c("MKI67", "TOP2A", "CCNB1", "BIRC5", "AURKA"), ]))))]
S[, est_purity := cos(0.6049872018 + 0.0001467884 * (stromal + immune))]
if (C == "TCGA") { p <- fread(file.path(D, "sig/TCGA_tumor_purity_Aran2015.csv")); p[, sample := substr(Sample.ID, 1, 15)]; nn <- function(v) as.numeric(sub(",", ".", v)); p <- p[!duplicated(sample), .(sample, ABSOLUTE = nn(ABSOLUTE), IHC = nn(IHC), CPE = nn(CPE), ESTIMATE_pub = nn(ESTIMATE))]
  S <- merge(S, p, by = "sample", all.x = TRUE, sort = FALSE); S[type == "11", c("ABSOLUTE", "IHC", "CPE", "ESTIMATE_pub") := NA]; S <- S[match(colnames(X), sample)]
  t <- S[type == "01"]; cat("own stromal+immune versus published ESTIMATE purity, rho", cor(t$stromal + t$immune, t$ESTIMATE_pub, use = "p", method = "s"), "\n") }
fwrite(S, file.path(O, paste0(C, "_scores.csv"))); print(S[, .N, by = type])
T <- S[type == "01"]; XT <- X[, S$type == "01"]
# (A) variance of TMEM220 explained within tumours, and correlations
pc <- if (C == "TCGA") "ABSOLUTE" else "est_purity"
co <- rbindlist(lapply(c("stromal", "immune", "endo", "fibro", "adipo", "est_purity", if (C == "TCGA") c("ABSOLUTE", "CPE", "IHC")), function(v) { k <- cor.test(T$TMEM220, T[[v]], method = "spearman", exact = FALSE); data.table(cohort = C, score = v, n = sum(!is.na(T[[v]])), rho = k$estimate, P = k$p.value) }))
u <- T[!is.na(get(pc))]; r2 <- function(f) summary(lm(as.formula(f), u))$adj.r.squared
co <- rbind(co, data.table(cohort = C, score = c(paste("R2:", pc), "R2: stromal", "R2: endothelial", paste("R2: stromal+endothelial+", pc)), n = nrow(u), rho = c(r2(paste("rz(TMEM220)~rz(", pc, ")")), r2("rz(TMEM220)~rz(stromal)"), r2("rz(TMEM220)~rz(endo)"), r2(paste("rz(TMEM220)~rz(stromal)+rz(endo)+rz(", pc, ")"))), P = NA), fill = TRUE)
fwrite(co, file.path(O, paste0(C, "_within_tumour_correlations.csv"))); print(co)
# (B) tumour versus normal, adjusted for composition (TCGA only)
if (C == "TCGA") { S[, tumour := as.integer(type == "01")]; mods <- list("Unadjusted" = "TMEM220~tumour", "+ stromal" = "TMEM220~tumour+z(stromal)", "+ endothelial" = "TMEM220~tumour+z(endo)", "+ stromal + endothelial" = "TMEM220~tumour+z(stromal)+z(endo)", "+ stromal + endothelial + immune" = "TMEM220~tumour+z(stromal)+z(endo)+z(immune)", "+ stromal + endothelial + immune + adipocyte" = "TMEM220~tumour+z(stromal)+z(endo)+z(immune)+z(adipo)")
  S[, pt := substr(sample, 1, 12)]; pr <- S[pt %in% S[type == "11", pt] & pt %in% S[type == "01", pt]]
  one <- function(f, d, lab, set) { m <- lm(as.formula(f), d); k <- summary(m)$coef["tumour", ]; ci <- confint(m)["tumour", ]; data.table(set, model = lab, n_tumour = sum(d$tumour), n_normal = sum(1 - d$tumour), log2FC = k[1], lo = ci[1], hi = ci[2], P = k[4]) }
  tn <- rbindlist(lapply(names(mods), function(k) one(mods[[k]], S, k, "all samples")))
  w <- S[type == "01" & sample %in% T[ABSOLUTE >= .7, sample] | type == "11"]; tn <- rbind(tn, one(mods[[1]], w, "ABSOLUTE purity >= 0.7 only, unadjusted", "all samples"))
  for (q in c("Lowest", "Highest")) { qq <- quantile(T$stromal, c(.25, .75)); s <- if (q == "Lowest") T[stromal <= qq[1], sample] else T[stromal >= qq[2], sample]; tn <- rbind(tn, one(mods[[1]], S[sample %in% s | type == "11"], paste(q, "stromal quartile of tumours, unadjusted"), "all samples")) }
  W <- dcast(pr[!duplicated(paste(pt, type))], pt ~ type, value.var = c("TMEM220", "stromal", "endo", "immune", "adipo")); df <- function(v) W[[paste0(v, "_01")]] - W[[paste0(v, "_11")]]
  Q <- data.table(y = df("TMEM220"), s = df("stromal") / sd(S$stromal), e = df("endo") / sd(S$endo), i = df("immune") / sd(S$immune), f = df("adipo") / sd(S$adipo))
  for (k in list(c("y~1", "matched pairs, unadjusted"), c("y~s+e", "matched pairs, + stromal + endothelial"), c("y~s+e+i+f", "matched pairs, + stromal + endothelial + immune + adipocyte"))) { m <- lm(as.formula(k[1]), Q); h <- summary(m)$coef[1, ]; ci <- confint(m)[1, ]; tn <- rbind(tn, data.table(set = "matched pairs", model = k[2], n_tumour = nrow(Q), n_normal = nrow(Q), log2FC = h[1], lo = ci[1], hi = ci[2], P = h[4])) }
  # nearest-neighbour matching of tumours to normals on the four composition scores
  M <- scale(as.matrix(S[, .(stromal, endo, immune, adipo)])); nr <- which(S$type == "11"); tu <- which(S$type == "01"); dd <- as.matrix(dist(rbind(M[nr, ], M[tu, ])))[seq_along(nr), -seq_along(nr)]; near <- apply(dd, 1, min); hit <- tu[apply(dd, 1, which.min)]
  cat("closest tumour for each normal: median distance (SD units)", median(near), "; log2FC", mean(S$TMEM220[hit] - S$TMEM220[nr]), "; tumours used", length(unique(hit)), "\n"); print(S[, lapply(.SD, median), by = type, .SDcols = c("stromal", "immune", "endo", "fibro", "adipo")])
  fwrite(tn, file.path(O, "TCGA_tumour_normal_adjusted.csv")); print(tn) }
# (C) co-expression GSEA before and after adjustment (partial Spearman)
ok <- !is.na(T[[pc]]); cv <- cbind(1, rz(T$stromal[ok]), rz(T$endo[ok]), rz(T[[pc]][ok])); E <- XT[, ok]; E <- E[rowMeans(E > (if (C == "TCGA") 1 else log2(.2))) > .5 , ]; Rk <- t(apply(E, 1, rank)); qrX <- qr(cv); rs <- function(M) t(qr.resid(qrX, t(M))); y <- Rk["TMEM220", ]
raw <- cor(t(Rk), y)[, 1]; A <- rs(Rk); adj <- cor(t(A), A["TMEM220", ])[, 1]; k <- names(raw) != "TMEM220"; raw <- raw[k]; adj <- adj[k]; fwrite(data.table(gene = names(raw), rho = raw, partial_rho = adj), file.path(O, paste0(C, "_coexpression.csv"))); cat("genes", length(raw), "samples", sum(ok), "correlation raw vs adjusted", cor(raw, adj), "\n")
H <- fread(file.path(D, "sig/hallmark_v7.5.1.csv")); H <- split(H$gene_symbol, H$gs_name); gs <- function(s) as.data.table(fgsea(H, s, minSize = 15, maxSize = 500, nproc = 1, eps = 0, nPermSimple = 100000))[, .(pathway = sub("HALLMARK_", "", pathway), NES, padj)]
F <- merge(gs(raw), gs(adj), by = "pathway", suffixes = c("_raw", "_adj"))[order(-NES_adj)]; fwrite(cbind(cohort = C, F), file.path(O, paste0(C, "_hallmark_raw_vs_adjusted.csv"))); print(F)
# (D) survival sensitivity
T[, x := z(TMEM220)][, q1 := as.integer(TMEM220 <= quantile(TMEM220, .25))]
if (C == "TCGA") { T <- merge(T, su, by = "sample", all.x = TRUE); T[, adj_p := ABSOLUTE]; ends <- list(PFI = c("PFI.time", "PFI"), OS = c("OS.time", "OS")) } else {
  cl <- rbindlist(lapply(c("GPL11154", "GPL18573"), function(p) { L <- gsub('"', "", readLines(gzfile(file.path(D, "SCANB", paste0(p, ".gz"))))); r <- function(k) strsplit(grep(k, L, value = TRUE)[1], "\t")[[1]][-1]; data.table(sample = r("^!Sample_title"), OS.time = as.numeric(sub(".*: ", "", r("overall survival days"))), OS = as.numeric(sub(".*: ", "", r("overall survival event")))) })); T <- merge(T, cl, by = "sample"); T[, adj_p := est_purity]; ends <- list(OS = c("OS.time", "OS")) }
sv <- rbindlist(lapply(names(ends), function(e) { b <- T[!is.na(get(ends[[e]][1])) & get(ends[[e]][1]) > 0 & !is.na(adj_p)]; rbindlist(lapply(c("x", "q1"), function(v) rbindlist(lapply(list(c("", "unadjusted"), c("+z(stromal)+z(endo)+z(adj_p)", "+ stromal + endothelial + purity"), c("+prolif", "+ proliferation"), c("+z(stromal)+z(endo)+z(adj_p)+prolif", "+ stromal + endothelial + purity + proliferation")), function(m) { f <- coxph(as.formula(paste0("Surv(", ends[[e]][1], ",", ends[[e]][2], ")~", v, m[1])), b); s <- summary(f); data.table(cohort = C, endpoint = e, exposure = c(x = "per SD higher", q1 = "lowest quartile vs rest")[[v]], model = m[2], n = f$n, events = f$nevent, HR = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4], P = s$coef[1, 5]) })))) }))
fwrite(sv, file.path(O, paste0(C, "_survival_adjusted.csv"))); print(sv)
