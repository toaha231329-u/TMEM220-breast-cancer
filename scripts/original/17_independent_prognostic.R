# =============================================================================
# 17  Is TMEM220 an INDEPENDENT prognostic factor?
#   Per cohort multivariable Cox: TMEM220 (per SD, and lowest quartile vs rest)
#   + every standard clinicopathological covariate the cohort provides
#   (age, tumour size / T, nodal status / stage, histological grade, ER, HER2;
#   PAM50 in SCAN-B / TCGA / METABRIC as an extra layer).
#   Random-effects meta-analysis of adjusted HRs (relapse, OS); ER+ subgroup;
#   large single cohorts reported separately. METABRIC is shown but flagged
#   (TMEM220 probe at background; excluded from pooled estimates).
#   Survival / TMEM220 values come from table 16a (script 16).
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(GEOquery); library(Biobase); library(metafor); library(patchwork) })
DL <- file.path(BASE, "00_DOWNLOADS")
pdat <- function(path) { pd <- pData(getGEO(filename = path, getGPL = FALSE, AnnotGPL = FALSE)); names(pd) <- tolower(names(pd)); pd }
ch <- function(pd, key) { h <- grep(paste0("^", key, ":ch1$"), names(pd), value = TRUE); if (length(h)) pd[[h[1]]] else rep(NA, nrow(pd)) }
yes <- function(x, pos) as.numeric(ifelse(is.na(x) | x %in% c("NA", ""), NA, x %in% pos))

cov <- list()
pd <- pdat(file.path(SRC$geo_local, "GSE42568_series_matrix.txt.gz"))
cov$GSE42568 <- data.table(sample = rownames(pd), age = num(ch(pd, "age")), size = num(ch(pd, "size")), node = num(ch(pd, "lymph node status")),
                           grade = num(ch(pd, "grade")), ER = num(ch(pd, "er_status")))
pd <- pdat(file.path(INPUT, "GSE21653/GSE21653_series_matrix.txt.gz"))
cov$GSE21653 <- data.table(sample = rownames(pd), age = num(ch(pd, "age at diagnosis")), size = num(sub("pT", "", ch(pd, "pt"))),
                           node = num(ch(pd, "pn")), grade = num(ch(pd, "sbr grade")), ER = num(ch(pd, "er ihc")), HER2 = num(ch(pd, "erbb2")))
pd <- pdat(file.path(DL, "GSE20711/GSE20711_series_matrix.txt.gz"))
cov$GSE20711 <- data.table(sample = rownames(pd), age = num(ch(pd, "age \\(bin\\)")), size = num(ch(pd, "size \\(bin\\)")), node = num(ch(pd, "node")),
                           grade = num(ch(pd, "grade")), ER = num(ch(pd, "er status")), HER2 = num(ch(pd, "her2 status")))
for (g in c("GSE9195", "GSE6532")) {
  f <- if (g == "GSE9195") "GSE9195/GSE9195_series_matrix.txt.gz" else "GSE6532/GSE6532-GPL97_series_matrix.txt.gz"
  pd <- pdat(file.path(DL, f))
  cov[[g]] <- data.table(sample = rownames(pd), age = num(ch(pd, "age")), size = num(ch(pd, "size")), node = num(ch(pd, "node")),
                         grade = num(ch(pd, "grade")), ER = num(ch(pd, "er")))
}
pd <- pdat(file.path(DL, "GSE1456/GSE1456-GPL97_series_matrix.txt.gz"))
cov$GSE1456 <- data.table(sample = rownames(pd), grade = num(ch(pd, "elston")))
pd <- pdat(file.path(DL, "GSE4922/GSE4922-GPL97_series_matrix.txt.gz"))
cov$GSE4922 <- data.table(sample = rownames(pd), age = num(ch(pd, "age at diagnosis")), size = num(ch(pd, "tumor size \\(mm\\)")),
                          node = yes(ch(pd, "lymph node status"), "LN+"), grade = num(ch(pd, "elston \\(ngs\\) histologic grade")),
                          ER = yes(ch(pd, "er status"), "ER+"))
pd <- pdat(file.path(DL, "GSE20685/GSE20685_series_matrix.txt.gz"))
cov$GSE20685 <- data.table(sample = rownames(pd), age = num(ch(pd, "age at diagnosis")), size = num(ch(pd, "t_stage")), node = as.numeric(num(ch(pd, "n_stage")) > 0))
pd <- pdat(file.path(DL, "GSE58812/GSE58812_series_matrix.txt.gz"))
cov$GSE58812 <- data.table(sample = rownames(pd), age = num(ch(pd, "age at diag")), ER = 0)
pd <- pdat(file.path(DL, "GSE16446/GSE16446_series_matrix.txt.gz"))
cov$GSE16446 <- data.table(sample = rownames(pd), age = num(ch(pd, "agebin")), size = num(sub("T", "", ch(pd, "t"))),
                           node = as.numeric(num(sub("N", "", ch(pd, "n"))) > 0), grade = num(ch(pd, "grade")), ER = 0)
pd <- pdat(file.path(DL, "GSE19615/GSE19615_series_matrix.txt.gz"))
cov$GSE19615 <- data.table(sample = rownames(pd), age = num(ch(pd, "age")), size = num(ch(pd, "tumor size \\(cm\\)")),
                           node = yes(ch(pd, "lymph nodes"), "positive"), grade = c(I = 1, II = 2, III = 3)[ch(pd, "grade \\(modified, bloom, richardson\\)")],
                           ER = yes(ch(pd, "er"), "pos"), HER2 = yes(ch(pd, "her.2"), c("pos (3+)", "pos")))
sc <- readRDS(file.path(CACHE, "scanb_clin.rds"))
cov$`SCAN-B` <- sc[, .(sample, age, size = size_mm, node = node_pos, grade = num(grade), ER, HER2, PAM50)]
tcl <- readRDS(file.path(CACHE, "tcga_clin.rds"))[sample_type == "Primary Tumor"]
cov$TCGA <- tcl[, .(sample, age, stage, PAM50)]
cov <- rbindlist(cov, idcol = "cohort", fill = TRUE)

all <- fread(file.path(TAB, "16a_prognostic_meta_sample_level.csv"))[, grade := NULL]   # grade re-parsed above with the other covariates
all <- merge(all, cov, by = c("cohort", "sample"), all.x = TRUE)
all[, `:=`(REL_t = fifelse(!is.na(RFS_t), RFS_t, DMFS_t), REL_e = fifelse(!is.na(RFS_t), RFS_e, DMFS_e))]

# METABRIC (flagged; uses its own cache)
me <- readRDS(file.path(CACHE, "metabric_expr.rds")); mc <- readRDS(file.path(CACHE, "metabric_clin.rds"))
mb <- mc[, .(cohort = "METABRIC (probe at background)", sample, TMEM220 = me[GENE, sample], REL_t = RFS_time, REL_e = RFS_event,
             OS_t = OS_time, OS_e = OS_event, age, size = size_mm, node = node_pos, grade = num(grade), ER, HER2, PAM50)]
mb[, `:=`(z = as.numeric(scale(TMEM220)), low_q1 = as.integer(TMEM220 <= quantile(TMEM220, 0.25)))]
rm(me); gc()
all <- rbind(all, mb, fill = TRUE)
fwrite(all, file.path(TAB, "17c_sample_level_with_covariates.csv"))      # reused by script 19

covs_all <- c("age", "size", "node", "grade", "ER", "HER2", "stage")
fit_one <- function(d, co, ep, popn, extra_pam50 = FALSE) {
  avail <- covs_all[vapply(covs_all, function(v) v %in% names(d) && mean(!is.na(d[[v]])) > 0.8 && uniqueN(na.omit(d[[v]])) > 1, TRUE)]
  if (!any(c("grade", "node", "stage") %in% avail)) return(NULL)            # need at least one core prognostic factor
  cv <- c(avail, if (extra_pam50 && "PAM50" %in% names(d) && mean(!is.na(d$PAM50)) > 0.8) "PAM50")
  d <- d[complete.cases(d[, c("t", "e", "z", cv), with = FALSE])]
  if (nrow(d) < 40 || sum(d$e) < 15) return(NULL)
  for (v in intersect(c("grade", "stage", "PAM50"), cv)) d[, (v) := factor(get(v))]
  d[, z := as.numeric(scale(z))]
  out <- list()
  for (x in c("z", "low_q1")) {
    m <- tryCatch(coxph(as.formula(paste("Surv(t, e) ~", paste(c(x, cv), collapse = " + "))), data = d), error = function(e) NULL)
    mu <- coxph(as.formula(paste("Surv(t, e) ~", x)), data = d)                    # univariable on the same patients
    if (is.null(m)) next
    s <- summary(m); su <- summary(mu)
    out[[x]] <- data.table(cohort = co, endpoint = ep, population = popn, PAM50_in_model = extra_pam50,
      marker = ifelse(x == "z", "Per SD higher TMEM220", "Lowest quartile vs rest"), covariates = paste(cv, collapse = "+"),
      n = m$n, events = m$nevent, HR_uni = su$conf.int[x, 1], p_uni = su$coefficients[x, 5],
      HR = s$conf.int[x, 1], lo = s$conf.int[x, 3], hi = s$conf.int[x, 4], p = s$coefficients[x, 5],
      logHR = s$coefficients[x, 1], se = s$coefficients[x, 3])
  }
  rbindlist(out)
}
res <- list()
for (co in unique(all$cohort)) for (ep in c("Relapse", "OS")) for (popn in c("All", "ER+")) for (pm in c(FALSE, TRUE)) {
  d <- all[cohort == co][, `:=`(t = if (ep == "Relapse") REL_t else OS_t, e = if (ep == "Relapse") REL_e else OS_e)]
  d <- d[!is.na(t) & t > 0 & !is.na(e) & !is.na(z)]
  if (popn == "ER+") { if (!"ER" %in% names(d) || all(is.na(d$ER))) next; d <- d[ER == 1] }
  if (pm && !(co %in% c("SCAN-B", "TCGA") || grepl("METABRIC", co))) next
  r <- fit_one(d, co, ep, popn, pm); if (!is.null(r)) res[[length(res) + 1]] <- r
}
res <- rbindlist(res)
fwrite(res, file.path(TAB, "17a_TMEM220_multivariable_Cox_per_cohort.csv"))

rma_v <- function(y, s) rma(yi = y, sei = s, method = "REML")
pool <- function(x, label) x[, { m <- rma_v(logHR, se)
  .(analysis = label, k = .N, n = sum(n), events = sum(events), HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2,
    n_cohorts_favourable_direction = if (.BY$marker == "Lowest quartile vs rest") sum(HR > 1) else sum(HR < 1),
    cohorts = paste(cohort, collapse = ", ")) }, by = .(endpoint, population, marker)]
base_res <- res[!grepl("METABRIC", cohort) & PAM50_in_model == FALSE]
meta <- rbind(pool(base_res, "All cohorts, all available covariates"),
              # sensitivity: only models that contain BOTH histological grade and nodal status / stage
              pool(base_res[grepl("grade", covariates) & grepl("node|stage", covariates)], "Only models with grade + nodes"))
fwrite(meta, file.path(TAB, "17b_TMEM220_multivariable_meta.csv"))

# ---- figure -----------------------------------------------------------------------------------------
fp <- res[marker == "Lowest quartile vs rest" & PAM50_in_model == FALSE]
fp <- rbind(fp, meta[marker == "Lowest quartile vs rest" & analysis == "All cohorts, all available covariates", .(cohort = sprintf("Pooled RE (k=%d, I2=%.0f%%)", k, I2), endpoint, population,
                                                            HR, lo, hi, p, n, events)], fill = TRUE)
fp[, lab := sprintf("%s (n=%d, ev=%d)", cohort, n, events)]
fp[, kind := fifelse(grepl("Pooled", cohort), "Pooled", fifelse(grepl("METABRIC", cohort), "METABRIC (not pooled)", "Cohort"))]
p1 <- ggplot(fp, aes(HR, reorder(lab, -as.integer(kind == "Pooled")), colour = kind)) + geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.25) + facet_grid(population ~ endpoint, scales = "free_y", space = "free_y") +
  scale_x_log10() + scale_colour_manual(values = c(Cohort = "#2a6fdb", Pooled = "#c0392b", `METABRIC (not pooled)` = "grey60")) +
  labs(x = "Adjusted HR, lowest TMEM220 quartile vs rest (95% CI)", y = NULL, colour = NULL,
       title = "Multivariable Cox (age, size/T, nodes/stage, grade, ER, HER2 as available)") +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7))
save_plot(p1, "Fig19_TMEM220_independent_prognostic", w = 13, h = 12)

options(width = 230)
print(res[, .(cohort, endpoint, population, PAM50 = PAM50_in_model, marker, covariates, n, events, HR_uni = round(HR_uni, 2),
              HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2))])
print(meta[, .(analysis, endpoint, population, marker, k, n, events, HR = round(HR, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), I2 = round(I2), consistent = n_cohorts_favourable_direction)])
