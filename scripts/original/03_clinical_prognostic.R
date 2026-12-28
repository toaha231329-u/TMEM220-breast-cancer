# =============================================================================
# 03  Clinicopathological correlation and prognostic value of TMEM220
#     Cohorts: TCGA-BRCA primary tumors (OS), SCAN-B GSE96058 (OS),
#              METABRIC (OS, DSS, RFS).
#     TMEM220 is z-scored within each cohort; Cox HR is per 1 SD.
#     Adjustment ladder: none | clinical | clinical + PAM50.
#     KM: median split (pre-specified) plus maxstat optimal cut (descriptive only).
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(metafor); library(maxstat); library(patchwork) })

load_cohort <- function(nm) {
  e <- readRDS(file.path(CACHE, paste0(nm, if (nm == "tcga") "_log2tpm.rds" else "_expr.rds")))
  c <- readRDS(file.path(CACHE, paste0(nm, "_clin.rds")))
  if (nm == "tcga") c <- c[sample_type == "Primary Tumor"]
  c[, TMEM220 := e[GENE, sample]]
  c[, z := as.numeric(scale(TMEM220))]
  c
}
co <- list(TCGA = load_cohort("tcga"), `SCAN-B` = load_cohort("scanb"), METABRIC = load_cohort("metabric"))
co$TCGA[, PAM50 := fifelse(is.na(PAM50), NA_character_, PAM50)]
for (n in names(co)) co[[n]][PAM50 == "NC", PAM50 := NA]

# ---- 1. clinicopathological associations --------------------------------------
assoc <- list()
add_assoc <- function(cohort, var, x, g) {
  ok <- !is.na(x) & !is.na(g); x <- x[ok]; g <- g[ok]
  if (is.numeric(g) && uniqueN(g) > 5) {
    ct <- cor.test(x, g, method = "spearman", exact = FALSE)
    data.table(cohort, variable = var, test = "Spearman", n = length(x), stat = ct$estimate, p = ct$p.value, detail = "")
  } else {
    g <- factor(g); kt <- kruskal.test(x, g)
    med <- tapply(x, g, median)
    data.table(cohort, variable = var, test = if (nlevels(g) == 2) "Wilcoxon" else "Kruskal-Wallis",
               n = length(x), stat = kt$statistic,
               p = if (nlevels(g) == 2) wilcox.test(x ~ g)$p.value else kt$p.value,
               detail = paste(sprintf("%s:%.2f(n=%d)", levels(g), med, as.integer(table(g))), collapse = "; "))
  }
}
for (n in names(co)) {
  d <- co[[n]]
  vars <- intersect(c("age", "size_mm", "node_pos", "ER", "PR", "HER2", "grade", "stage", "T_cat", "PAM50"), names(d))
  for (v in vars) assoc[[paste(n, v)]] <- add_assoc(n, v, d$TMEM220, d[[v]])
}
assoc <- rbindlist(assoc); assoc[, p_BH := p.adjust(p, "BH")]
fwrite(assoc, file.path(TAB, "03a_TMEM220_clinicopathological_associations.csv"))

# PAM50 / ER / grade boxplots
long <- rbindlist(lapply(names(co), function(n) co[[n]][, .(cohort = n, z, PAM50, ER = if ("ER" %in% names(co[[n]])) ER else NA,
                                                         grade = if ("grade" %in% names(co[[n]])) grade else NA)]), fill = TRUE)
long[, cohort := factor(cohort, levels = names(co))]
lv <- c("LumA", "LumB", "Her2", "Basal", "Normal", "Claudin")
pa <- ggplot(long[!is.na(PAM50)], aes(factor(PAM50, levels = lv), z, fill = PAM50)) +
  geom_boxplot(outlier.size = 0.4) + facet_wrap(~ cohort, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = PAM50_COL) +
  labs(x = NULL, y = "TMEM220 (z-score within cohort)", title = "TMEM220 by PAM50 subtype") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
pb <- ggplot(long[!is.na(ER)], aes(factor(ER, labels = c("ER-", "ER+")), z, fill = factor(ER))) +
  geom_boxplot(outlier.size = 0.4) + facet_wrap(~ cohort, nrow = 1) +
  scale_fill_manual(values = c("#e59866", "#7fb3d5")) + labs(x = NULL, y = "TMEM220 (z)", title = "By ER status") +
  theme(legend.position = "none")
pc <- ggplot(long[!is.na(grade)], aes(paste0("G", grade), z)) + geom_boxplot(fill = "grey85", outlier.size = 0.4) +
  facet_wrap(~ cohort, nrow = 1) + labs(x = NULL, y = "TMEM220 (z)", title = "By histological grade")
save_plot(pa / (pb | pc) + plot_annotation(tag_levels = "A"), "Fig2_TMEM220_clinicopathological", w = 12, h = 9)

# ---- 2. Cox models --------------------------------------------------------------
adj <- list(
  TCGA     = list(clin = c("age", "stage"),                                 pam = "PAM50"),
  `SCAN-B` = list(clin = c("age", "size_mm", "node_pos", "grade", "ER", "HER2"), pam = "PAM50"),
  METABRIC = list(clin = c("age", "size_mm", "node_pos", "grade", "ER", "HER2"), pam = "PAM50"))
endpoints <- list(TCGA = "OS", `SCAN-B` = "OS", METABRIC = c("OS", "DSS", "RFS"))

cox <- list(); km <- list(); km_p <- list(); sub <- list()
for (n in names(co)) for (ep in endpoints[[n]]) {
  d <- copy(co[[n]]); d[, `:=`(t = get(paste0(ep, "_time")), e = get(paste0(ep, "_event")))]
  covs <- c(adj[[n]]$clin, adj[[n]]$pam)
  d <- d[!is.na(t) & !is.na(e) & t > 0 & complete.cases(d[, ..covs])]   # common complete-case set
  for (v in intersect(c("stage", "grade", "PAM50"), covs)) d[, (v) := factor(get(v))]
  d[, PAM50 := relevel(PAM50, ref = names(sort(-table(PAM50)))[1])]
  d[, z := as.numeric(scale(TMEM220))]
  ladder <- list("Unadjusted" = character(0), "Clinical" = adj[[n]]$clin, "Clinical + PAM50" = covs)
  for (a in names(ladder)) {
    m <- coxph(as.formula(paste("Surv(t, e) ~", paste(c("z", ladder[[a]]), collapse = " + "))), data = d)
    zph <- tryCatch(cox.zph(m)$table["z", "p"], error = function(e) NA)
    cox[[length(cox) + 1]] <- cox_row(m, "z", cohort = n, endpoint = ep, model = a)[, `:=`(PH_p = zph,
                                C = unname(m$concordance["concordance"]))]
  }
  # KM: median split and optimal cut
  d[, grp_med := factor(ifelse(TMEM220 > median(TMEM220), "High", "Low"), levels = c("Low", "High"))]
  ms <- maxstat.test(Surv(t, e) ~ TMEM220, data = d, smethod = "LogRank", pmethod = "condMC", B = 2000, minprop = 0.2, maxprop = 0.8)
  d[, grp_opt := factor(ifelse(TMEM220 > ms$estimate, "High", "Low"), levels = c("Low", "High"))]
  for (cut in c("grp_med", "grp_opt")) {
    sf <- survfit(as.formula(paste("Surv(t, e) ~", cut)), data = d)
    lr <- survdiff(as.formula(paste("Surv(t, e) ~", cut)), data = d)
    hr <- summary(coxph(as.formula(paste("Surv(t, e) ~", cut)), data = d))$conf.int
    lab <- sprintf("%s %s (%s)", n, ep, ifelse(cut == "grp_med", "median split", "optimal cut*"))
    pv <- if (cut == "grp_med") pchisq(lr$chisq, 1, lower.tail = FALSE) else ms$p.value
    km_p[[lab]] <- data.table(cohort = n, endpoint = ep, cut = cut, n = nrow(d), events = sum(d$e),
                              cutpoint = if (cut == "grp_med") median(d$TMEM220) else ms$estimate,
                              HR_high_vs_low = hr[1, 1], lo = hr[1, 3], hi = hr[1, 4], p = pv,
                              p_note = ifelse(cut == "grp_med", "log-rank", "maxstat condMC permutation (selection-corrected)"))
    km[[lab]] <- rbind(data.table(time = 0, surv = 1, strata = c("Low", "High")),
                       data.table(time = sf$time, surv = sf$surv,
                                  strata = rep(sub(".*=", "", names(sf$strata)), sf$strata)))[, panel :=
                       sprintf("%s\nHR %.2f (%.2f-%.2f), P = %.2g", lab, hr[1, 1], hr[1, 3], hr[1, 4], pv)]
  }
  # subgroups (unadjusted per-SD HR within PAM50 and ER)
  for (g in c(levels(d$PAM50))) {
    s <- d[PAM50 == g]; if (sum(s$e) < 10) next
    s[, z := as.numeric(scale(TMEM220))]
    sub[[length(sub) + 1]] <- cox_row(coxph(Surv(t, e) ~ z, data = s), "z", cohort = n, endpoint = ep, subgroup = paste("PAM50", g))
  }
  if ("ER" %in% names(d)) for (g in 0:1) {
    s <- d[ER == g]; if (sum(s$e) < 10) next
    s[, z := as.numeric(scale(TMEM220))]
    sub[[length(sub) + 1]] <- cox_row(coxph(Surv(t, e) ~ z, data = s), "z", cohort = n, endpoint = ep,
                                      subgroup = ifelse(g == 1, "ER+", "ER-"))
  }
}
cox <- rbindlist(cox); km_p <- rbindlist(km_p); sub <- rbindlist(sub); km <- rbindlist(km)
sub[, p_BH := p.adjust(p, "BH")]

# random-effects pooling of OS HR across the three cohorts, per adjustment level
pool <- rbindlist(lapply(unique(cox$model), function(a) {
  x <- cox[endpoint == "OS" & model == a]
  m <- rma(yi = log(HR), sei = (log(hi) - log(lo)) / (2 * 1.96), data = x, method = "REML")
  data.table(model = a, k = nrow(x), HR = exp(m$b[1]), lo = exp(m$ci.lb), hi = exp(m$ci.ub), p = m$pval, I2 = m$I2)
}))
fwrite(cox,  file.path(TAB, "03b_TMEM220_Cox_per_SD_adjustment_ladder.csv"))
fwrite(pool, file.path(TAB, "03c_TMEM220_OS_pooled_random_effects.csv"))
fwrite(km_p, file.path(TAB, "03d_TMEM220_KM_high_vs_low.csv"))
fwrite(sub,  file.path(TAB, "03e_TMEM220_Cox_subgroups.csv"))

# ---- figures ---------------------------------------------------------------------
pk <- ggplot(km[grepl("median", panel)], aes(time, surv, colour = strata)) + geom_step() +
  facet_wrap(~ panel, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = c(Low = "#2a6fdb", High = "#d35400")) +
  labs(x = "Years", y = "Survival probability", colour = "TMEM220", title = "Kaplan-Meier, median split") +
  theme(legend.position = "bottom", strip.text = element_text(size = 8))
pk2 <- pk %+% km[grepl("optimal", panel)] + labs(title = "Kaplan-Meier, optimal cut (*maxstat P corrected for cut selection)")
fc <- copy(cox); fc[, lab := paste(cohort, endpoint)]
fc[, model := factor(model, levels = c("Unadjusted", "Clinical", "Clinical + PAM50"))]
pf <- ggplot(fc, aes(HR, lab, colour = model)) + geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), size = 0.3) +
  scale_x_log10() + scale_colour_manual(values = c("#9ECAE1", "#4292C6", "#08306B")) +
  labs(x = "HR per 1 SD TMEM220 (95% CI)", y = NULL, colour = NULL, title = "Cox models") +
  theme(legend.position = "bottom")
fs <- copy(sub); fs[, lab := paste(cohort, endpoint, subgroup)]
fs[, lab := factor(lab, levels = rev(unique(lab)))]
ps <- ggplot(fs, aes(HR, lab)) + geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi, colour = p < 0.05), size = 0.25) +
  scale_colour_manual(values = c(`FALSE` = "grey40", `TRUE` = "#c0392b"), labels = c("P >= 0.05", "P < 0.05")) +
  scale_x_log10() + labs(x = "HR per 1 SD (unadjusted)", y = NULL, colour = NULL, title = "Subgroups") +
  theme(axis.text.y = element_text(size = 7), legend.position = "bottom")
save_plot(pk / pk2, "Fig3_TMEM220_KM", w = 16, h = 8)
save_plot(pf | ps, "Fig4_TMEM220_Cox_forest", w = 13, h = 7)

options(width = 200)
print(assoc[p_BH < 0.05, .(cohort, variable, test, n, stat = round(stat, 3), p = signif(p, 2), detail)])
print(cox[, .(cohort, endpoint, model, n, events, HR = round(HR, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), PH_p = signif(PH_p, 2))])
print(pool); print(km_p[, .(cohort, endpoint, cut, HR = round(HR_high_vs_low, 2), p = signif(p, 2))])
print(sub[, .(cohort, endpoint, subgroup, n, events, HR = round(HR, 2), p = signif(p, 2), p_BH = signif(p_BH, 2))])
