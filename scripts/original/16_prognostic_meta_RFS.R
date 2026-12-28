# =============================================================================
# 16  TMEM220 as a prognostic biomarker by hazard ratio: multi-cohort meta-analysis
#     (KM-Plotter-style design, but with per-cohort normalisation and pre-specified
#     cut-offs; REMARK-style reporting of univariable AND adjusted estimates)
#   Probe 229693_at (GPL570 / GPL97). Cohorts with relapse or survival in GEO:
#     RFS/DFS : GSE42568, GSE21653, GSE20711, GSE9195, GSE1456, GSE4922, GSE6532(GPL97)
#     DMFS    : GSE20685, GSE58812, GSE16446, GSE19615, GSE9195, GSE6532
#     OS      : GSE42568, GSE20711, GSE58812, GSE16446, GSE20685, GSE1456
#   plus SCAN-B OS and TCGA PFI/OS from scripts 01/13.
#   Per cohort: HR per 1 SD (z within cohort), high-vs-low median, Q1 vs rest,
#   and HR adjusted for grade (+ proliferation where GPL570 probes allow).
#   Random-effects meta per endpoint; pooled stratified Cox and pooled KM.
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(GEOquery); library(Biobase); library(metafor); library(patchwork) })
DL <- file.path(BASE, "00_DOWNLOADS")
PROLIF570 <- c("212022_s_at", "201292_at", "214710_s_at", "202095_s_at", "204092_s_at")   # MKI67 TOP2A CCNB1 BIRC5 AURKA

rd <- function(path) {
  es <- getGEO(filename = path, getGPL = FALSE, AnnotGPL = FALSE)
  ex <- exprs(es); if (max(ex, na.rm = TRUE) > 50) ex <- log2(pmax(ex, 1))
  pd <- pData(es); names(pd) <- tolower(names(pd)); list(ex = ex, pd = pd)
}
ch <- function(pd, key) { h <- grep(paste0("^", key, ":ch1$"), names(pd), value = TRUE); if (length(h)) pd[[h[1]]] else rep(NA, nrow(pd)) }
prol <- function(ex) { p <- intersect(PROLIF570, rownames(ex)); if (length(p) < 3) return(rep(NA_real_, ncol(ex)))
  colMeans(t(scale(t(ex[p, , drop = FALSE])))) }
base <- function(name, m) data.table(cohort = name, sample = colnames(m$ex), TMEM220 = as.numeric(m$ex["229693_at", ]), prolif = prol(m$ex))

L <- list()
m <- rd(file.path(SRC$geo_local, "GSE42568_series_matrix.txt.gz")); d <- base("GSE42568", m)
d[, `:=`(RFS_t = num(ch(m$pd, "relapse free survival time_days")) / 365.25, RFS_e = num(ch(m$pd, "relapse free survival event")),
         OS_t = num(ch(m$pd, "overall survival time_days")) / 365.25, OS_e = num(ch(m$pd, "overall survival event")), grade = num(ch(m$pd, "grade")))]
L$GSE42568 <- d[!is.na(RFS_t)]
m <- rd(file.path(INPUT, "GSE21653/GSE21653_series_matrix.txt.gz")); d <- base("GSE21653", m)
d[, `:=`(RFS_t = num(ch(m$pd, "dfs time \\(months\\)")) / 12, RFS_e = num(ch(m$pd, "dfs evt")), grade = num(ch(m$pd, "sbr grade")))]; L$GSE21653 <- d
m <- rd(file.path(DL, "GSE20711/GSE20711_series_matrix.txt.gz")); d <- base("GSE20711", m)
d[, `:=`(RFS_t = num(ch(m$pd, "t.rfs")), RFS_e = num(ch(m$pd, "e.rfs")), OS_t = num(sub(" y", "", ch(m$pd, "t.os"))), OS_e = num(ch(m$pd, "e.os")),
         grade = num(ch(m$pd, "grade")))]; L$GSE20711 <- d
m <- rd(file.path(DL, "GSE9195/GSE9195_series_matrix.txt.gz")); d <- base("GSE9195", m)
d[, `:=`(RFS_t = num(ch(m$pd, "t.rfs")) / 365.25, RFS_e = num(ch(m$pd, "e.rfs")), DMFS_t = num(ch(m$pd, "t.dmfs")) / 365.25,
         DMFS_e = num(ch(m$pd, "e.dmfs")), grade = num(ch(m$pd, "grade")))]; L$GSE9195 <- d
m <- rd(file.path(DL, "GSE1456/GSE1456-GPL97_series_matrix.txt.gz")); d <- base("GSE1456", m)
d[, `:=`(RFS_t = num(ch(m$pd, "surv_relapse")), RFS_e = num(ch(m$pd, "relapse")), OS_t = num(ch(m$pd, "surv_death")), OS_e = num(ch(m$pd, "death")),
         grade = num(ch(m$pd, "elston")))]; L$GSE1456 <- d
m <- rd(file.path(DL, "GSE4922/GSE4922-GPL97_series_matrix.txt.gz")); d <- base("GSE4922", m)
dfs_e <- grep("^dfs event", names(m$pd), value = TRUE)[1]
d[, `:=`(RFS_t = num(ch(m$pd, "dfs time \\(yrs\\)")), RFS_e = num(m$pd[[dfs_e]]), grade = num(ch(m$pd, "elston \\(ngs\\) histologic grade")))]; L$GSE4922 <- d
m <- rd(file.path(DL, "GSE6532/GSE6532-GPL97_series_matrix.txt.gz")); d <- base("GSE6532", m)
d[, `:=`(RFS_t = num(ch(m$pd, "t.rfs")) / 365.25, RFS_e = num(ch(m$pd, "e.rfs")), DMFS_t = num(ch(m$pd, "t.dmfs")) / 365.25,
         DMFS_e = num(ch(m$pd, "e.dmfs")), grade = num(ch(m$pd, "grade")))]; L$GSE6532 <- d
m <- rd(file.path(DL, "GSE20685/GSE20685_series_matrix.txt.gz")); d <- base("GSE20685", m)
fu <- num(ch(m$pd, "follow_up_duration \\(years\\)"))
d[, `:=`(DMFS_t = fu, DMFS_e = num(ch(m$pd, "event_metastasis")), OS_t = fu, OS_e = num(ch(m$pd, "event_death")), grade = NA_real_)]; L$GSE20685 <- d
m <- rd(file.path(DL, "GSE58812/GSE58812_series_matrix.txt.gz")); d <- base("GSE58812", m)
d[, `:=`(DMFS_t = num(ch(m$pd, "mfs \\(days\\)")) / 365.25, DMFS_e = num(ch(m$pd, "meta")), OS_t = num(ch(m$pd, "os \\(days\\)")) / 365.25,
         OS_e = num(ch(m$pd, "death")), grade = NA_real_)]; L$GSE58812 <- d
m <- rd(file.path(DL, "GSE16446/GSE16446_series_matrix.txt.gz")); d <- base("GSE16446", m)
d[, `:=`(DMFS_t = num(ch(m$pd, "dmfs_time")), DMFS_e = num(ch(m$pd, "dmfs_event")), OS_t = num(ch(m$pd, "os_time")), OS_e = num(ch(m$pd, "os_event")),
         grade = num(ch(m$pd, "grade")))]; L$GSE16446 <- d
m <- rd(file.path(DL, "GSE19615/GSE19615_series_matrix.txt.gz")); d <- base("GSE19615", m)
g <- ch(m$pd, "grade \\(modified, bloom, richardson\\)")
d[, `:=`(DMFS_t = num(ch(m$pd, "distant recurrence free survival \\(mo\\)")) / 12, DMFS_e = as.numeric(ch(m$pd, "distant recur \\(yn\\)") == "Y"),
         grade = c(I = 1, II = 2, III = 3)[g])]; L$GSE19615 <- d

# SCAN-B and TCGA (RNA-seq; proliferation from Hallmark E2F/G2M as in script 13)
H <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
pg <- unique(H$gene_symbol[H$gs_name %in% c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT")])
ps <- function(e) { g <- intersect(pg, rownames(e)); colMeans(t(scale(t(e[g, ])))) }
se <- readRDS(file.path(CACHE, "scanb_expr.rds")); sc <- readRDS(file.path(CACHE, "scanb_clin.rds"))
L$`SCAN-B` <- sc[, .(cohort = "SCAN-B", sample, TMEM220 = se[GENE, sample], prolif = ps(se)[sample], OS_t = OS_time, OS_e = OS_event, grade = num(grade))]
rm(se); gc()
te <- readRDS(file.path(CACHE, "tcga_log2tpm.rds")); tcl <- readRDS(file.path(CACHE, "tcga_clin.rds"))[sample_type == "Primary Tumor"]
cdr <- fread(file.path(BASE, "00_DOWNLOADS/Xena/Survival_SupplementalTable_S1_20171025_xena_sp.tsv"))[, patient := substr(sample, 1, 12)][!duplicated(patient)]
tc <- merge(tcl[, .(patient, sample)], cdr[, .(patient, PFI, PFI.time, OS, OS.time)], by = "patient")
L$TCGA <- tc[, .(cohort = "TCGA", sample, TMEM220 = te[GENE, sample], prolif = ps(te[, tc$sample])[sample],
                 RFS_t = PFI.time / 365.25, RFS_e = PFI, OS_t = OS.time / 365.25, OS_e = OS, grade = NA_real_)]
rm(te); gc()

all <- rbindlist(L, fill = TRUE)
all[, z := as.numeric(scale(TMEM220)), by = cohort]
all[, prolif_z := as.numeric(scale(prolif)), by = cohort]
all[, `:=`(hi_med = as.integer(TMEM220 > median(TMEM220, na.rm = TRUE)),
           low_q1 = as.integer(TMEM220 <= quantile(TMEM220, 0.25, na.rm = TRUE))), by = cohort]
fwrite(all, file.path(TAB, "16a_prognostic_meta_sample_level.csv"))

# endpoint definitions: "Relapse" = RFS/DFS/PFI, else DMFS when no RFS is available
all[, `:=`(REL_t = fifelse(!is.na(RFS_t), RFS_t, DMFS_t), REL_e = fifelse(!is.na(RFS_t), RFS_e, DMFS_e),
           REL_type = fifelse(!is.na(RFS_t), "RFS/DFS/PFI", fifelse(!is.na(DMFS_t), "DMFS", NA_character_)))]
eps <- list(Relapse = c("REL_t", "REL_e"), DMFS = c("DMFS_t", "DMFS_e"), OS = c("OS_t", "OS_e"))

fits <- list()
for (ep in names(eps)) for (co in unique(all$cohort)) {
  d <- all[cohort == co, .(t = get(eps[[ep]][1]), e = get(eps[[ep]][2]), z, hi_med, low_q1, grade, prolif_z,
                           type = if (ep == "Relapse") REL_type else ep)][!is.na(t) & t > 0 & !is.na(e) & !is.na(z)]
  if (nrow(d) < 30 || sum(d$e) < 10) next
  d[, z := as.numeric(scale(z))]
  row <- function(f, term, model) { m <- tryCatch(coxph(f, data = d), error = function(e) NULL); if (is.null(m)) return(NULL)
    s <- summary(m); data.table(cohort = co, endpoint = ep, type = d$type[1], model, term, n = m$n, events = m$nevent,
      logHR = s$coefficients[term, "coef"], se = s$coefficients[term, "se(coef)"], HR = s$conf.int[term, 1],
      lo = s$conf.int[term, 3], hi = s$conf.int[term, 4], p = s$coefficients[term, "Pr(>|z|)"]) }
  fits[[length(fits) + 1]] <- rbind(
    row(Surv(t, e) ~ z, "z", "Per SD, univariable"),
    row(Surv(t, e) ~ hi_med, "hi_med", "High vs low (median), univariable"),
    row(Surv(t, e) ~ low_q1, "low_q1", "Lowest quartile vs rest, univariable"),
    if (sum(!is.na(d$grade)) > 0.7 * nrow(d) && uniqueN(na.omit(d$grade)) > 1) row(Surv(t, e) ~ z + factor(grade), "z", "Per SD, grade-adjusted"),
    if (sum(!is.na(d$prolif_z)) == nrow(d)) row(Surv(t, e) ~ z + prolif_z, "z", "Per SD, proliferation-adjusted"))
}
fits <- rbindlist(fits)
fwrite(fits, file.path(TAB, "16b_prognostic_per_cohort_HR.csv"))

rma_v <- function(y, s) rma(yi = y, sei = s, method = "REML")
meta <- fits[, { m <- rma_v(logHR, se)
  .(k = .N, n = sum(n), events = sum(events), HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2,
    cohorts = paste(cohort, collapse = ", ")) }, by = .(endpoint, model)]
# pooled individual-patient Cox stratified by cohort
ipd <- rbindlist(lapply(names(eps), function(ep) {
  d <- all[, .(cohort, t = get(eps[[ep]][1]), e = get(eps[[ep]][2]), z, low_q1, hi_med)][!is.na(t) & t > 0 & !is.na(e) & !is.na(z)]
  d <- d[cohort %in% fits[endpoint == ep, unique(cohort)]]
  rbind(cox_row(coxph(Surv(t, e) ~ z + strata(cohort), d), "z", endpoint = ep, model = "IPD stratified, per SD"),
        cox_row(coxph(Surv(t, e) ~ low_q1 + strata(cohort), d), "low_q1", endpoint = ep, model = "IPD stratified, lowest quartile vs rest"),
        cox_row(coxph(Surv(t, e) ~ hi_med + strata(cohort), d), "hi_med", endpoint = ep, model = "IPD stratified, high vs low median"))
}))
fwrite(meta, file.path(TAB, "16c_prognostic_meta_random_effects.csv"))
fwrite(ipd,  file.path(TAB, "16d_prognostic_IPD_stratified_Cox.csv"))

# ---- figures -----------------------------------------------------------------------------------
fp <- fits[model == "Per SD, univariable"]
fp <- rbind(fp, meta[model == "Per SD, univariable", .(cohort = sprintf("Pooled RE (k=%d, I2=%.0f%%)", k, I2), endpoint, HR, lo, hi, p, n, events)], fill = TRUE)
fp[, lab := sprintf("%s (n=%d, ev=%d)", cohort, n, events)]
fp[, pooled := grepl("Pooled", cohort)]
pf <- ggplot(fp, aes(HR, reorder(lab, -as.integer(pooled)), colour = pooled)) + geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3) + facet_wrap(~ endpoint, scales = "free_y") + scale_x_log10() +
  scale_colour_manual(values = c(`FALSE` = "#2a6fdb", `TRUE` = "#c0392b"), guide = "none") +
  labs(x = "HR per 1 SD higher TMEM220 (95% CI), univariable", y = NULL, title = "TMEM220 and outcome across cohorts (HR < 1 = higher TMEM220, better outcome)")
mm <- copy(meta)[, model := factor(model, levels = c("Per SD, univariable", "Per SD, grade-adjusted", "Per SD, proliferation-adjusted",
                                                    "High vs low (median), univariable", "Lowest quartile vs rest, univariable"))]
pm <- ggplot(mm, aes(HR, model, colour = endpoint)) + geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.3) + scale_x_log10() +
  labs(x = "Pooled HR (random effects, 95% CI)", y = NULL, colour = NULL, title = "Pooled estimates") + theme(legend.position = "bottom")
km_d <- all[!is.na(REL_t) & REL_t > 0 & !is.na(REL_e) & cohort %in% fits[endpoint == "Relapse", unique(cohort)]]
km_d[, grp := factor(ifelse(low_q1 == 1, "Lowest 25% TMEM220", "Upper 75%"), levels = c("Upper 75%", "Lowest 25% TMEM220"))]
sf <- survfit(Surv(pmin(REL_t, 15), ifelse(REL_t > 15, 0, REL_e)) ~ grp, data = km_d)
lr <- coxph(Surv(REL_t, REL_e) ~ grp + strata(cohort), data = km_d); slr <- summary(lr)
kmdt <- rbind(data.table(time = 0, surv = 1, grp = levels(km_d$grp)),
              data.table(time = sf$time, surv = sf$surv, grp = rep(sub("grp=", "", names(sf$strata)), sf$strata)))
pk <- ggplot(kmdt, aes(time, surv, colour = grp)) + geom_step() + scale_colour_manual(values = c("#2a6fdb", "#c0392b")) +
  labs(x = "Years", y = "Relapse-free probability", colour = NULL,
       title = sprintf("Pooled relapse, %d cohorts (n = %d)", uniqueN(km_d$cohort), nrow(km_d)),
       subtitle = sprintf("Lowest 25%% vs rest: HR %.2f (%.2f-%.2f), P = %.1e (Cox stratified by cohort)",
                          slr$conf.int[1, 1], slr$conf.int[1, 3], slr$conf.int[1, 4], slr$coefficients[1, 5])) + theme(legend.position = "bottom")
save_plot(pf / (pm | pk) + plot_layout(heights = c(1.3, 1)) + plot_annotation(tag_levels = "A"), "Fig18_TMEM220_prognostic_meta", w = 15, h = 12)

options(width = 220)
print(fits[, .(cohort, endpoint, type, model, n, events, HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2))])
print(meta[, .(endpoint, model, k, n, events, HR = round(HR, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), I2 = round(I2))])
print(ipd)
