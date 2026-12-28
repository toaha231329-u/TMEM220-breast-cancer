# 05_main_meta_eligible_cohorts.R  Main diagnostic meta-analysis over every cohort that passes cohort_selection_rules.md
# Usage: Rscript 05_main_meta_eligible_cohorts.R <values_8cohorts.csv> <new_cohorts.csv> <out_dir>
suppressPackageStartupMessages({library(data.table); library(pROC); library(metafor)})
a <- commandArgs(TRUE); out <- a[3]; w <- function(d, f) fwrite(d, file.path(out, f))
o <- fread(a[1])[, .(cohort, platform, id, group, x = tmem220)]; n <- fread(a[2])[, .(cohort, platform, id = as.character(id), group, x)]
V <- rbind(o, n)[is.finite(x)][, .(x = mean(x)), by = .(cohort, platform, group, id)]
met <- function(d) { T <- d[group == "Tumour", x]; N <- d[group == "Normal", x]; nt <- length(T); nn <- length(N)
  r <- roc(d$group, d$x, levels = c("Normal", "Tumour"), direction = ">", quiet = TRUE); ci <- as.numeric(ci.auc(r))
  sp <- sqrt(((nt - 1) * var(T) + (nn - 1) * var(N)) / (nt + nn - 2)); g <- (1 - 3 / (4 * (nt + nn - 2) - 1)) * (mean(T) - mean(N)) / sp
  data.table(tumour_n = nt, normal_n = nn, log2FC = mean(T) - mean(N), hedges_g = g, g_se = sqrt((nt + nn) / (nt * nn) + g^2 / (2 * (nt + nn))),
    P = wilcox.test(T, N, exact = FALSE)$p.value, auc = ci[2], lo = ci[1], hi = ci[3], auc_se = sqrt(as.numeric(var(r)))) }
M <- V[, met(.SD), by = .(cohort, platform)]
why <- c(GSE70947 = "Probe above background in 2 of 296 arrays (1 of 148 normals)", GSE93601 = "TMEM220 signal below the 25th percentile in 93% of normals (FFPE)",
  GSE53752 = "Patient overlap with GSE24124", GSE134359 = "Same centre and overlapping sample numbers as GSE86374", GSE37751 = "Same research group and tumour source as GSE225846; overlap cannot be excluded")
M[, included := !cohort %in% names(why)][, reason := why[cohort]][, source := ifelse(cohort %in% o$cohort, "Earlier analysis", "Added")]
M[, type := ifelse(platform == "RNA-seq", "RNA-seq", "Microarray")][, ffpe := cohort %in% c("GSE343732", "GSE306117", "GSE103512")]
print(M[order(-included, type, auc), .(cohort, platform, tumour_n, normal_n, log2FC, hedges_g, P, auc, lo, hi, auc_se, included)], digits = 3, nrows = 50); w(M, "table_all_cohorts_metrics.csv")
I <- M[(included)]
sets <- list("Main: all eligible cohorts" = I, "Main plus GSE70947 (disclosed sensitivity analysis)" = M[included | cohort == "GSE70947"],
  "Eligible, microarray" = I[type == "Microarray"], "Eligible, RNA-seq" = I[type == "RNA-seq"], "Eligible, GPL570" = I[platform == "GPL570"],
  "Eligible, at least 20 normals" = I[normal_n >= 20], "Eligible, excluding FFPE" = I[ffpe == FALSE], "Eligible, earlier cohorts only" = I[source == "Earlier analysis"], "Eligible, added cohorts only" = I[source == "Added"])
S <- rbindlist(lapply(names(sets), function(k) { d <- sets[[k]]; r <- rma(auc, sei = auc_se, data = d); p <- predict(r); h <- rma(auc, sei = auc_se, data = d, test = "knha")
  l <- rma(qlogis(auc), sei = auc_se / (auc * (1 - auc)), data = d); lp <- predict(l, transf = plogis); g <- rma(hedges_g, sei = g_se, data = d)
  data.table(analysis = k, k = r$k, tumours = sum(d$tumour_n), normals = sum(d$normal_n), AUC = r$beta[1], lo = r$ci.lb, hi = min(1, r$ci.ub), pi_lo = p$pi.lb, pi_hi = min(1, p$pi.ub), I2 = r$I2, Q_p = r$QEp,
    HK_lo = h$ci.lb, HK_hi = h$ci.ub, logit_AUC = lp$pred, logit_lo = lp$ci.lb, logit_hi = lp$ci.ub, logit_pi_lo = lp$pi.lb, logit_pi_hi = lp$pi.ub, logit_I2 = l$I2, g = g$beta[1], g_lo = g$ci.lb, g_hi = g$ci.ub, g_I2 = g$I2) }))
print(S, digits = 3); w(S, "table_main_pooled_results.csv")
L <- rbindlist(lapply(I$cohort, function(c0) { r <- rma(auc, sei = auc_se, data = I[cohort != c0]); data.table(left_out = c0, AUC = r$beta[1], lo = r$ci.lb, hi = min(1, r$ci.ub), I2 = r$I2) }))
cat("Leave-one-out AUC", range(L$AUC), "I2", range(L$I2), "\n"); w(L, "table_main_leave_one_out.csv")
for (m in c("type", "ffpe", "source")) { r <- rma(auc, sei = auc_se, mods = reformulate(m), data = I); cat("Moderator", m, "P =", r$QMp, "R2 =", r$R2, "\n") }
cat("Direction lower in tumour:", sum(I$log2FC < 0), "of", nrow(I), "; P<0.05:", sum(I$P < .05), "; AUC>=0.8:", sum(I$auc >= .8), "\n")
print(regtest(rma(hedges_g, sei = g_se, data = I)))
