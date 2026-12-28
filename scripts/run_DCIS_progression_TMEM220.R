# TMEM220 in normal breast -> DCIS -> invasive carcinoma
# Usage: Rscript run_DCIS_progression_TMEM220.R <output_dir> <download_cache_dir>
# Needs: metafor, ggplot2, patchwork. Data are downloaded from GEO if not in the cache.
suppressMessages({library(metafor); library(ggplot2); library(patchwork)})
a <- commandArgs(TRUE); out <- if (length(a) > 0) a[1] else "."; cache <- if (length(a) > 1) a[2] else "geo_cache"
dir.create(out, FALSE, TRUE); dir.create(cache, FALSE, TRUE); options(timeout = 1200)
get <- function(gse, file, sub) { f <- file.path(cache, file)
  if (!file.exists(f)) download.file(sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/%s/%s",
    substr(gse, 1, nchar(gse) - 3), gse, sub, file), f, mode = "wb"); f }

# ---- 1. TMEM220 values ----------------------------------------------------------
read_probe <- function(gse, probe) {
  x <- readLines(gzfile(get(gse, paste0(gse, "_series_matrix.txt.gz"), "matrix")))
  sp <- function(l) gsub('"', "", strsplit(l, "\t", fixed = TRUE)[[1]][-1])
  id <- gsub('"', "", sub("\t.*", "", x))
  ch <- sapply(x[id == "!Sample_characteristics_ch1"], sp)
  data.frame(dataset = gse, sample = sp(x[id == "ID_REF"]), title = sp(x[id == "!Sample_title"]),
             chars = apply(ch, 1, paste, collapse = "; "), value = as.numeric(sp(x[id == probe])))
}
lab <- c(N = "Normal", D = "DCIS", M = "Mixed", I = "Invasive")
mk <- function(d, stage, patient, comp) data.frame(d[c("dataset", "sample", "title")], patient = patient,
             compartment = comp, stage = unname(lab[stage]), value = d$value)
d <- read_probe("GSE14548", "Hs.154574.0.A1_3p_at"); s <- sub(".*-", "", d$title)
g14548 <- mk(d, c(N="N",IS="D",INV="I",NSS="N",ISS="D",INVS="I")[s], sub("-.*", "", d$title),
             ifelse(grepl("SS|INVS", s), "stroma", "epithelium"))
d <- read_probe("GSE33692", "3745525"); d$value <- log2(d$value)
g33692 <- mk(d, c(NORMAL="N",DCIS="D",IDC="I")[sub(" .*", "", d$title)], sub("[ES]$", "", d$title),
             ifelse(grepl("E$", d$title), "epithelium", "stroma"))
d <- read_probe("GSE35019", "ILMN_2105549"); d <- d[!grepl("DUPL", d$title), ]
tt <- sub(".*tissue type: ([^;]+).*", "\\1", d$chars)
g35019 <- mk(d, c(DCIS="D",IDC="I","DCIS-S"="D","IDC-S"="I","BC-NS"="N","RM-NS"="N")[tt],
             sub("[A-E]$", "", d$title), ifelse(tt %in% c("DCIS","IDC"), "epithelium", "stroma"))
d <- read_probe("GSE21422", "229693_at"); d$value <- log2(d$value)
g21422 <- mk(d, c(healthy="N",DCIS="D",IDC="I")[sub(" .*", "", d$title)], d$title, "bulk")
d <- read_probe("GSE26304", "A_24_P116700")
g26304 <- mk(d, c(NORMAL="N",DCIS="D",MIXED="M",IDC="I")[sub("-.*", "", d$title)], d$title, "bulk")
d <- read_probe("GSE59246", "21850")   # feature 21850 = A_33_P3266639
g59246 <- mk(d, c(Normal="N",DCIS="D",IBC="I")[sub("-.*", "", d$title)],
             ifelse(grepl("^Normal", d$title), "Ambion RNA (1 sample, 3 arrays)", d$title), "bulk")
h <- read.delim(gzfile(get("GSE69240", "GSE69240_Preprocessed_datamatrix.csv.gz", "suppl")), check.names = FALSE)
v <- unlist(h[which(h$GeneID == "TMEM220"), -(1:3)])
g69240 <- data.frame(dataset = "GSE69240", sample = names(v), title = names(v), patient = names(v),
  compartment = "organoid vs bulk DCIS", stage = ifelse(grepl("^N", names(v)), "Normal", "DCIS"), value = unname(v))
h <- read.delim(gzfile(get("GSE47462", "GSE47462_Normalized_RefSeq_genes.txt.gz", "suppl")), check.names = FALSE)
v <- h[h[[1]] == "TMEM220", -1]; p <- do.call(rbind, strsplit(names(v), "_"))
g47462 <- data.frame(dataset = "GSE47462", sample = p[, 1], title = names(v), patient = p[, 3], compartment = "bulk (FFPE)",
  stage = c(normal = "Normal", EN = "Early neoplasia", DCIS = "DCIS", IDC = "Invasive")[p[, 4]], value = as.numeric(unlist(v)))
all <- rbind(g14548, g33692, g35019, g69240, g47462, g21422, g26304, g59246); rownames(all) <- NULL
write.csv(all, file.path(out, "TMEM220_DCIS_sample_values.csv"), row.names = FALSE)

# ---- 2. Contrasts, with the smallest difference detectable at 80% power ------------
unp <- function(d, s1, s2, note = "") { x <- d$value[d$stage == s1]; y <- d$value[d$stage == s2]
  t <- t.test(x, y); sdp <- sqrt(((length(x)-1)*var(x) + (length(y)-1)*var(y)) / (length(x)+length(y)-2))
  ncpow <- function(delta) { df <- length(x)+length(y)-2; nc <- delta/(sdp*sqrt(1/length(x)+1/length(y))); q <- qt(.975, df)
    pt(q, df, nc, lower.tail = FALSE) + pt(-q, df, nc) }
  data.frame(dataset = d$dataset[1], compartment = d$compartment[1], contrast = paste(s1, "vs", s2), design = "unpaired",
    n1 = length(x), n2 = length(y), diff = mean(x)-mean(y), lo = t$conf.int[1], hi = t$conf.int[2], P_t = t$p.value,
    P_wilcoxon = wilcox.test(x, y, exact = !anyDuplicated(c(x, y)))$p.value, lower_in_first = NA,
    MDD_80 = uniroot(function(z) ncpow(z) - .8, c(1e-3, 50*sdp))$root, note = note) }
pai <- function(d, s1, s2, note = "") { w <- tapply(d$value, list(d$patient, d$stage), mean); q <- na.omit(w[, s1] - w[, s2]); t <- t.test(q)
  data.frame(dataset = d$dataset[1], compartment = d$compartment[1], contrast = paste(s1, "vs", s2), design = "paired",
    n1 = length(q), n2 = length(q), diff = mean(q), lo = t$conf.int[1], hi = t$conf.int[2], P_t = t$p.value,
    P_wilcoxon = wilcox.test(q)$p.value, lower_in_first = sum(q < 0),
    MDD_80 = power.t.test(n = length(q), sd = sd(q), power = .8, type = "paired")$delta, note = note) }
E1 <- function(g, c) g[g$compartment == c, ]
res <- rbind(
  pai(E1(g14548,"epithelium"), "DCIS", "Normal"), pai(E1(g14548,"epithelium"), "Invasive", "Normal"), pai(E1(g14548,"epithelium"), "Invasive", "DCIS"),
  unp(E1(g14548,"epithelium"), "Invasive", "DCIS", "4 patients contribute both"),
  pai(E1(g14548,"stroma"), "DCIS", "Normal"), pai(E1(g14548,"stroma"), "Invasive", "Normal"),
  unp(E1(g33692,"epithelium"), "DCIS", "Normal", "only 3 normals"), unp(E1(g33692,"epithelium"), "Invasive", "Normal", "only 3 normals"), unp(E1(g33692,"epithelium"), "Invasive", "DCIS"),
  pai(E1(g35019,"epithelium"), "Invasive", "DCIS", "no normal epithelium in dataset"), unp(E1(g35019,"epithelium"), "Invasive", "DCIS", "patients overlap; no normal epithelium in dataset"),
  unp(g69240, "DCIS", "Normal", "normal = purified epithelial organoids; DCIS = frozen tissue, not microdissected"),
  pai(g47462, "Early neoplasia", "Normal", "low read counts (median 6.5)"), pai(g47462, "DCIS", "Normal", "low read counts"), pai(g47462, "Invasive", "Normal", "low read counts"),
  unp(g21422, "DCIS", "Normal"), unp(g21422, "Invasive", "DCIS"),
  unp(g26304, "DCIS", "Normal"), unp(g26304, "Invasive", "DCIS"), unp(g26304, "Mixed", "DCIS"),
  unp(g59246, "Invasive", "DCIS", "normal not tested: 3 arrays of one commercial RNA"))
write.csv(res, file.path(out, "TMEM220_DCIS_contrasts_and_power.csv"), row.names = FALSE)
print(cbind(res[c(1:5,7,8)], round(res[c(9,10,11,13)-0], 4), lower = res$lower_in_first), digits = 3)

# ---- 3. Pooled DCIS vs invasive (Hedges g; negative = lower in invasive) -----------
smd <- function(d, name) { x <- d$value[d$stage == "Invasive"]; y <- d$value[d$stage == "DCIS"]
  cbind(study = name, escalc("SMD", m1i = mean(x), sd1i = sd(x), n1i = length(x), m2i = mean(y), sd2i = sd(y), n2i = length(y))) }
es <- rbind(smd(E1(g14548,"epithelium"), "GSE14548 (LCM)"), smd(E1(g33692,"epithelium"), "GSE33692 (LCM)"), smd(E1(g35019,"epithelium"), "GSE35019 (LCM)"),
            smd(g21422, "GSE21422"), smd(g26304, "GSE26304"), smd(g59246, "GSE59246"))
fit <- function(e, n) { m <- rma(yi, vi, data = e, method = "REML", test = "adhoc")  # Knapp-Hartung, never narrower than the standard CI
  data.frame(set = n, k = m$k, g = m$b[1], lo = m$ci.lb, hi = m$ci.ub, P = m$pval, I2 = m$I2) }
es$lo <- es$yi - 1.96*sqrt(es$vi); es$hi <- es$yi + 1.96*sqrt(es$vi)
pool <- rbind(fit(es, "All six cohorts"), fit(es[1:3, ], "Microdissected epithelium"), fit(es[4:6, ], "Bulk tissue"))
write.csv(as.data.frame(es), file.path(out, "DCIS_vs_invasive_effect_sizes.csv"), row.names = FALSE)
write.csv(pool, file.path(out, "DCIS_vs_invasive_pooled.csv"), row.names = FALSE); print(es); print(pool)

# ---- 4. Figure ---------------------------------------------------------------------
cols <- c(Normal = "#257de0", DCIS = "#f47230", Mixed = "#8a8984", Invasive = "#00b894")
th <- theme_classic(base_size = 9) + theme(legend.position = "none", plot.title = element_text(size = 9, face = "bold"),
  plot.subtitle = element_text(size = 7.5, colour = "#52514e"), axis.title.x = element_blank())
pan <- function(d, ti, sub, ylab, lines = FALSE) { d$stage <- factor(d$stage, names(cols)); d <- droplevels(d); n <- table(d$stage)
  p <- ggplot(d, aes(stage, value))
  p <- if (lines) p + geom_line(aes(group = patient), colour = "#c3c2b7", linewidth = .4) else p + geom_boxplot(outlier.shape = NA, width = .5, colour = "#8a8984", linewidth = .35)
  p + geom_point(aes(colour = stage), size = 1.7, position = if (lines) "identity" else position_jitter(.1, 0, seed = 1)) +
    scale_colour_manual(values = cols) + scale_x_discrete(labels = sprintf("%s\n(n=%d)", names(n), n)) + labs(title = ti, subtitle = sub, y = ylab) + th }
fp <- function(p) if (p < .001) "P < 0.001" else sprintf("P = %.*f", if (p < .1) 3 else 2, p)
R <- function(ds, ct, de) res[res$dataset == ds & res$contrast == ct & res$design == de & !grepl("stroma", res$compartment), ]
ln <- function(r, n) sprintf("%s: %.2f (%.2f to %.2f), %s", n, r$diff, r$lo, r$hi, fp(r$P_t))
A <- pan(E1(g14548,"epithelium"), "GSE14548: microdissected epithelium", paste(ln(R("GSE14548","DCIS vs Normal","paired"),"DCIS-normal"), ln(R("GSE14548","Invasive vs Normal","paired"),"Invasive-normal"), sep="\n"), expression(TMEM220~(log[2])), TRUE)
B <- pan(E1(g33692,"epithelium"), "GSE33692: microdissected epithelium", paste(ln(R("GSE33692","DCIS vs Normal","unpaired"),"DCIS-normal"), ln(R("GSE33692","Invasive vs DCIS","unpaired"),"Invasive-DCIS"), sep="\n"), expression(TMEM220~(log[2])))
C <- pan(g69240, "GSE69240: normal organoids, DCIS tissue", paste0(ln(R("GSE69240","DCIS vs Normal","unpaired"),"DCIS-normal"), "\n"), expression(TMEM220~(log[2]~CPM)))
f <- rbind(data.frame(study = es$study, g = as.numeric(es$yi), lo = es$lo, hi = es$hi, k = "Cohort"), data.frame(study = "Pooled (random effects)", g = pool$g[1], lo = pool$lo[1], hi = pool$hi[1], k = "Pooled"))
f$study <- factor(f$study, rev(f$study))
D <- ggplot(f, aes(g, study)) + geom_vline(xintercept = 0, colour = "#c3c2b7") + geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = .6, orientation = "y") +
  geom_point(aes(shape = k), size = 2.6) + scale_shape_manual(values = c(Cohort = 16, Pooled = 18)) +
  labs(title = "Invasive versus DCIS", subtitle = sprintf("Pooled g %.2f (%.2f to %.2f), %s", pool$g[1], pool$lo[1], pool$hi[1], fp(pool$P[1])), x = "Hedges' g (negative = lower in invasive)", y = NULL) + th + theme(axis.title.x = element_text())
fig <- (A | B) / (C | D) + plot_annotation(tag_levels = "A")
ggsave(file.path(out, "Fig_DCIS_microdissected.png"), fig, width = 7.5, height = 6.4, dpi = 300)
ggsave(file.path(out, "Fig_DCIS_microdissected.pdf"), fig, width = 7.5, height = 6.4)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
