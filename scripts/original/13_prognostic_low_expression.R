# =============================================================================
# 13  Is LOW TMEM220 a (reverse) prognostic marker? Deep-dive.
#   Cohorts: SCAN-B (OS, n = 3,273) and TCGA-BRCA with TCGA-CDR endpoints
#   (PFI, DSS, DFI, OS; Liu 2018), TMEM220 from GDC log2 TPM.
#   METABRIC is left out (TMEM220 probe at background; see report).
#   1. Low-expression cut-offs: bottom quartile vs rest, tertiles.
#   2. Non-linearity: natural spline (3 df) vs linear, LRT.
#   3. Attenuation: how much of the log HR do grade, PAM50 and proliferation
#      (Hallmark E2F + G2M mean z) explain? Bootstrap CI for % explained.
#   4. Subgroups with interaction tests (ER+/HER2-, ER-, LumA, node-neg, grade).
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(splines); library(msigdbr); library(patchwork) })
set.seed(2026)
H <- msigdbr(species = "Homo sapiens", collection = "H")
prolif_genes <- unique(H$gene_symbol[H$gs_name %in% c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT")])
prolif_score <- function(e) { g <- intersect(prolif_genes, rownames(e)); colMeans(t(scale(t(e[g, ])))) }

# ---- cohorts ------------------------------------------------------------------------------
se <- readRDS(file.path(CACHE, "scanb_expr.rds")); sc <- readRDS(file.path(CACHE, "scanb_clin.rds"))
sc[, `:=`(TMEM220 = se[GENE, sample], prolif = prolif_score(se)[sample])]; rm(se); gc()
sc <- sc[!is.na(OS_time) & OS_time > 0 & complete.cases(sc[, .(age, size_mm, node_pos, grade, PAM50, ER, HER2)])]
sc[, `:=`(t = OS_time, e = OS_event)]

te <- readRDS(file.path(CACHE, "tcga_log2tpm.rds")); tcl <- readRDS(file.path(CACHE, "tcga_clin.rds"))[sample_type == "Primary Tumor"]
tcl[, `:=`(TMEM220 = te[GENE, sample], prolif = prolif_score(te[, sample])[sample])]; rm(te); gc()
cdr <- fread(file.path(BASE, "00_DOWNLOADS/Xena/Survival_SupplementalTable_S1_20171025_xena_sp.tsv"))
cdr[, patient := substr(sample, 1, 12)]; cdr <- cdr[!duplicated(patient)]
tc <- merge(tcl, cdr[, .(patient, OS_cdr = OS, OS_cdr.time = OS.time, DSS, DSS.time, PFI, PFI.time, DFI, DFI.time)], by = "patient")
tc <- tc[!is.na(stage) & !is.na(PAM50) & !is.na(age)]

prep <- function(d) { d <- copy(d); d[, z := as.numeric(scale(TMEM220))]
  d[, q := factor(fifelse(TMEM220 <= quantile(TMEM220, 0.25), "Q1 (lowest 25%)", "Q2-4"), levels = c("Q2-4", "Q1 (lowest 25%)"))]
  d[, tert := factor(cut(TMEM220, quantile(TMEM220, c(0, 1/3, 2/3, 1)), include.lowest = TRUE, labels = c("Low", "Mid", "High")), levels = c("High", "Mid", "Low"))]
  d[, prolif_z := as.numeric(scale(prolif))]
  for (v in intersect(c("grade", "PAM50", "stage"), names(d))) d[, (v) := factor(get(v))]
  d[, PAM50 := relevel(PAM50, ref = "LumA")]; d }
sets <- list(
  list(name = "SCAN-B", ep = "OS", d = prep(sc), clin = c("age", "size_mm", "node_pos", "ER", "HER2"), grade = "grade"),
  list(name = "TCGA", ep = "PFI", d = prep(tc[!is.na(PFI.time) & PFI.time > 0][, `:=`(t = PFI.time / 365.25, e = PFI)]), clin = c("age", "stage"), grade = NULL),
  list(name = "TCGA", ep = "DSS", d = prep(tc[!is.na(DSS.time) & DSS.time > 0 & !is.na(DSS)][, `:=`(t = DSS.time / 365.25, e = DSS)]), clin = c("age", "stage"), grade = NULL),
  list(name = "TCGA", ep = "DFI", d = prep(tc[!is.na(DFI.time) & DFI.time > 0 & !is.na(DFI)][, `:=`(t = DFI.time / 365.25, e = DFI)]), clin = c("age", "stage"), grade = NULL),
  list(name = "TCGA", ep = "OS (CDR)", d = prep(tc[!is.na(OS_cdr.time) & OS_cdr.time > 0][, `:=`(t = OS_cdr.time / 365.25, e = OS_cdr)]), clin = c("age", "stage"), grade = NULL))

f_of <- function(x, covs) as.formula(paste("Surv(t, e) ~", paste(c(x, covs), collapse = " + ")))
cut_res <- list(); spl <- list(); att <- list(); sub <- list(); curves <- list()
for (s in sets) {
  d <- s$d; tag <- list(cohort = s$name, endpoint = s$ep)
  full <- c(s$clin, s$grade, "PAM50")
  ladder <- list("Unadjusted" = character(0), "Clinical" = s$clin, "Clinical + grade" = c(s$clin, s$grade),
                 "Clinical + grade + PAM50" = full, "Clinical + grade + PAM50 + proliferation" = c(full, "prolif_z"))
  ladder <- ladder[!duplicated(ladder)]
  # 1. cut-offs
  for (a in names(ladder)) {
    m1 <- coxph(f_of("q", ladder[[a]]), data = d); m2 <- coxph(f_of("tert", ladder[[a]]), data = d); m3 <- coxph(f_of("z", ladder[[a]]), data = d)
    cut_res[[length(cut_res) + 1]] <- rbind(
      do.call(cox_row, c(list(m1, "qQ1 (lowest 25%)"), tag, model = a, contrast = "Lowest quartile vs rest")),
      do.call(cox_row, c(list(m2, "tertLow"), tag, model = a, contrast = "Low vs high tertile")),
      do.call(cox_row, c(list(m2, "tertMid"), tag, model = a, contrast = "Mid vs high tertile")),
      do.call(cox_row, c(list(m3, "z"), tag, model = a, contrast = "Per 1 SD higher (linear)")))
  }
  # 2. spline vs linear (unadjusted and fully adjusted)
  for (a in c("Unadjusted", "Clinical + grade + PAM50")) {
    cv <- ladder[[a]]; ml <- coxph(f_of("z", cv), data = d); ms <- coxph(f_of("ns(z, df = 3)", cv), data = d)
    spl[[length(spl) + 1]] <- data.table(cohort = s$name, endpoint = s$ep, model = a,
                                         p_nonlinear = anova(ml, ms)$`Pr(>|Chi|)`[2], AIC_linear = AIC(ml), AIC_spline = AIC(ms))
    grid <- data.table(z = seq(quantile(d$z, 0.02), quantile(d$z, 0.98), length.out = 100))
    nb <- ns(d$z, df = 3); B <- predict(nb, grid$z); bi <- grep("^ns\\(z", names(coef(ms)))
    b0 <- predict(nb, 0); lp <- (B - matrix(b0, nrow(B), 3, byrow = TRUE)) %*% coef(ms)[bi]
    V <- vcov(ms)[bi, bi]; Bc <- B - matrix(b0, nrow(B), 3, byrow = TRUE); se_lp <- sqrt(rowSums((Bc %*% V) * Bc))
    curves[[length(curves) + 1]] <- grid[, `:=`(HR = exp(lp[, 1]), lo = exp(lp[, 1] - 1.96 * se_lp), hi = exp(lp[, 1] + 1.96 * se_lp),
                                                panel = paste(s$name, s$ep), model = a)]
  }
  # 3. attenuation of the per-SD log HR (bootstrap 500)
  base_cv <- s$clin
  adds <- list(grade = s$grade, PAM50 = "PAM50", proliferation = "prolif_z",
               `grade + PAM50 + proliferation` = c(s$grade, "PAM50", "prolif_z"))
  adds <- adds[vapply(adds, length, 1L) > 0]
  b_ref <- coef(coxph(f_of("z", character(0)), data = d))["z"]
  for (k in names(adds)) {
    b_adj <- coef(coxph(f_of("z", adds[[k]]), data = d))["z"]
    boot <- replicate(500, { i <- sample(nrow(d), replace = TRUE); db <- d[i]
      r0 <- coef(coxph(f_of("z", character(0)), data = db))["z"]; r1 <- coef(coxph(f_of("z", adds[[k]]), data = db))["z"]
      100 * (r0 - r1) / r0 })
    att[[length(att) + 1]] <- data.table(cohort = s$name, endpoint = s$ep, adjusted_for = k,
      HR_unadj = exp(b_ref), HR_adj = exp(b_adj), pct_logHR_explained = 100 * (b_ref - b_adj) / b_ref,
      boot_lo = quantile(boot, 0.025, na.rm = TRUE), boot_hi = quantile(boot, 0.975, na.rm = TRUE))
  }
  # 4. subgroups
  grp <- list(`ER+/HER2-` = if ("ER" %in% names(d)) d[ER == 1 & HER2 == 0] else NULL,
              `ER-` = if ("ER" %in% names(d)) d[ER == 0] else NULL,
              LumA = d[PAM50 == "LumA"], LumB = d[PAM50 == "LumB"], Basal = d[PAM50 == "Basal"],
              `Node-negative` = if ("node_pos" %in% names(d)) d[node_pos == 0] else NULL,
              `Grade 1-2` = if (!is.null(s$grade)) d[grade %in% c("1", "2")] else NULL,
              `Grade 3` = if (!is.null(s$grade)) d[grade == "3"] else NULL,
              `Stage I-II` = if ("stage" %in% names(d)) d[stage %in% c("I", "II")] else NULL)
  for (g in names(grp)) { x <- grp[[g]]; if (is.null(x) || sum(x$e) < 15) next
    x <- copy(x)[, z := as.numeric(scale(TMEM220))]
    m <- coxph(Surv(t, e) ~ z, data = x)
    cvs <- setdiff(full, c(if (g %in% c("LumA", "LumB", "Basal")) "PAM50", if (grepl("Grade", g)) "grade",
                           if (grepl("ER", g)) c("ER", "HER2"), if (g == "Node-negative") "node_pos", if (grepl("Stage", g)) "stage"))
    cvs <- cvs[vapply(cvs, function(v) uniqueN(x[[v]]) > 1, TRUE)]
    ma <- tryCatch(coxph(f_of("z", cvs), data = x), error = function(e) NULL)
    sub[[length(sub) + 1]] <- rbind(do.call(cox_row, c(list(m, "z"), tag, subgroup = g, model = "Unadjusted")),
                                    if (!is.null(ma)) do.call(cox_row, c(list(ma, "z"), tag, subgroup = g, model = "Adjusted")))
  }
}
cut_res <- rbindlist(cut_res); spl <- rbindlist(spl); att <- rbindlist(att); sub <- rbindlist(sub); curves <- rbindlist(curves)
sub[, FDR := p.adjust(p, "BH"), by = model]
fwrite(cut_res, file.path(TAB, "13a_low_TMEM220_cutoff_Cox_ladder.csv"))
fwrite(spl,     file.path(TAB, "13b_TMEM220_spline_nonlinearity.csv"))
fwrite(att,     file.path(TAB, "13c_TMEM220_HR_attenuation_by_grade_PAM50_prolif.csv"))
fwrite(sub,     file.path(TAB, "13d_TMEM220_prognostic_subgroups.csv"))

# ---- figures ------------------------------------------------------------------------------------
fc <- cut_res[contrast %in% c("Lowest quartile vs rest", "Per 1 SD higher (linear)")]
fc[, model := factor(model, levels = unique(cut_res$model))]
pA <- ggplot(fc, aes(HR, paste(cohort, endpoint), colour = model)) + geom_vline(xintercept = 1, linetype = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.7), size = 0.25) +
  facet_wrap(~ contrast, scales = "free_x") + scale_x_log10() +
  scale_colour_manual(values = c("#c6dbef", "#9ecae1", "#4292c6", "#08519c", "#08306b")) +
  labs(x = "Hazard ratio (95% CI)", y = NULL, colour = NULL, title = "Low TMEM220 and outcome: adjustment ladder") +
  theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
pB <- ggplot(curves, aes(z, HR, colour = model, fill = model)) + geom_hline(yintercept = 1, linetype = 2) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) + geom_line() + facet_wrap(~ panel, nrow = 1) +
  scale_y_log10() + scale_colour_manual(values = c("#7f8c8d", "#c0392b")) + scale_fill_manual(values = c("#7f8c8d", "#c0392b")) +
  labs(x = "TMEM220 (z)", y = "HR vs cohort mean", colour = NULL, fill = NULL, title = "Spline (3 df)") + theme(legend.position = "bottom")
pC <- ggplot(att, aes(pct_logHR_explained, paste(cohort, endpoint, adjusted_for, sep = " | "))) + geom_vline(xintercept = c(0, 100), linetype = 2) +
  geom_pointrange(aes(xmin = boot_lo, xmax = boot_hi), size = 0.3) +
  labs(x = "% of unadjusted log HR explained (bootstrap 95% CI)", y = NULL, title = "What explains the association?")
save_plot(pA / pB / pC + plot_annotation(tag_levels = "A"), "Fig14_TMEM220_low_expression_prognosis", w = 14, h = 15)

options(width = 220)
print(cut_res[, .(cohort, endpoint, model, contrast, n, events, HR = round(HR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2))])
print(spl); print(att[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
print(sub[, .(cohort, endpoint, subgroup, model, n, events, HR = round(HR, 2), p = signif(p, 2), FDR = signif(FDR, 2))])
