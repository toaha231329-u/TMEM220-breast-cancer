# =============================================================================
# 05  Co-expression, pathway enrichment, cell-of-origin and tumour microenvironment
#   A. Genome-wide Spearman co-expression with TMEM220 in TCGA, SCAN-B, METABRIC
#      tumours; cross-cohort agreement of the co-expression profile.
#   B. Pre-ranked GSEA (fgsea) of the TCGA and SCAN-B co-expression ranks:
#      MSigDB Hallmark and GO:BP.
#   C. Cell-of-origin: TMEM220 vs compartment marker genes; ESTIMATE stromal /
#      immune / purity; MCP-counter cell populations (TCGA, SCAN-B).
#   D. Does purity explain the tumour-vs-normal difference? partial correlation
#      and purity-adjusted survival model (TCGA).
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(fgsea); library(msigdbr); library(estimate); library(MCPcounter)
  library(patchwork) })
set.seed(2026)

ld <- function(nm) {
  e <- readRDS(file.path(CACHE, paste0(nm, if (nm == "tcga") "_log2tpm.rds" else "_expr.rds")))
  c <- readRDS(file.path(CACHE, paste0(nm, "_clin.rds")))
  if (nm == "tcga") { c <- c[sample_type == "Primary Tumor"]; e <- e[, c$sample] }
  e <- e[apply(e, 1, sd) > 0, ]
  list(e = e, c = c)
}
co <- list(TCGA = ld("tcga"), `SCAN-B` = ld("scanb"), METABRIC = ld("metabric"))
co$TCGA$e <- co$TCGA$e[rowMeans(co$TCGA$e) > 0.5, ]          # drop barely expressed genes

# ---- A. co-expression ---------------------------------------------------------------
spear <- function(e) {
  r <- apply(e, 2, rank); x <- r[GENE, ]
  rho <- as.numeric(cor(t(r), x))
  n <- ncol(e); tstat <- rho * sqrt((n - 2) / (1 - rho^2))
  data.table(gene = rownames(e), rho = rho, p = 2 * pt(-abs(tstat), n - 2))[gene != GENE]
}
cx <- lapply(co, function(x) spear(x$e))
for (n in names(cx)) { cx[[n]][, FDR := p.adjust(p, "BH")]; setorder(cx[[n]], -rho)
  fwrite(cx[[n]], file.path(TAB, sprintf("05a_TMEM220_coexpression_%s.csv", n))) }
m <- Reduce(function(a, b) merge(a, b, by = "gene"), lapply(names(cx), function(n) setnames(copy(cx[[n]][, .(gene, rho)]), "rho", n)))
agree <- data.table(pair = c("TCGA vs SCAN-B", "TCGA vs METABRIC", "SCAN-B vs METABRIC"),
                    n_genes = nrow(m),
                    rho_of_rhos = c(cor(m$TCGA, m$`SCAN-B`), cor(m$TCGA, m$METABRIC), cor(m$`SCAN-B`, m$METABRIC)))
fwrite(agree, file.path(TAB, "05b_coexpression_cross_cohort_agreement.csv"))
top <- m[order(-(TCGA + `SCAN-B`))][1:30]
fwrite(m[order(-(TCGA + `SCAN-B`))], file.path(TAB, "05c_coexpression_merged_three_cohorts.csv"))

# ---- B. GSEA ---------------------------------------------------------------------------
H  <- msigdbr(species = "Homo sapiens", collection = "H")
BP <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")
sets <- list(Hallmark = split(H$gene_symbol, H$gs_name), GO_BP = split(BP$gene_symbol, BP$gs_name))
gsea <- rbindlist(lapply(c("TCGA", "SCAN-B"), function(n) {
  st <- setNames(cx[[n]]$rho, cx[[n]]$gene); st <- st[!duplicated(names(st))]
  rbindlist(lapply(names(sets), function(s) {
    r <- fgsea(sets[[s]], st, minSize = 15, maxSize = 500, eps = 0)
    r[, `:=`(cohort = n, collection = s, leadingEdge = vapply(leadingEdge, function(x) paste(head(x, 15), collapse = ";"), ""))]
  }))
}))
setorder(gsea, cohort, collection, pval)
fwrite(gsea, file.path(TAB, "05d_TMEM220_GSEA_Hallmark_GOBP.csv"))
hw <- dcast(gsea[collection == "Hallmark"], pathway ~ cohort, value.var = c("NES", "padj"))
hw <- hw[`padj_TCGA` < 0.05 | `padj_SCAN-B` < 0.05]
hl <- melt(gsea[collection == "Hallmark" & pathway %in% hw$pathway], id.vars = c("pathway", "cohort"),
           measure.vars = c("NES", "padj"))
hl <- dcast(hl, pathway + cohort ~ variable)
hl[, pathway := factor(sub("HALLMARK_", "", pathway), levels = sub("HALLMARK_", "", hw[order(NES_TCGA)]$pathway))]
pG <- ggplot(hl, aes(cohort, pathway, fill = NES)) + geom_tile() +
  geom_text(aes(label = ifelse(padj < 0.05, "*", "")), size = 4) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b") +
  labs(x = NULL, y = NULL, title = "Hallmark GSEA of TMEM220 co-expression", subtitle = "* FDR < 0.05") +
  theme(axis.text.y = element_text(size = 7))

# ---- C. cell of origin / TME --------------------------------------------------------------
markers <- list(Adipocyte = c("ADIPOQ", "PLIN1", "LEP", "CIDEA", "FABP4"),
                Fibroblast = c("COL1A1", "DCN", "PDGFRA", "LUM", "FAP"),
                Endothelial = c("PECAM1", "VWF", "CDH5", "CLDN5", "EMCN"),
                Myoepithelial = c("KRT14", "KRT5", "ACTA2", "OXTR", "TP63"),
                `Luminal epithelial` = c("KRT8", "KRT18", "EPCAM", "ESR1", "GATA3"),
                Immune = c("PTPRC", "CD3E", "CD19", "CD68", "MS4A1"),
                Proliferation = c("MKI67", "TOP2A", "CCNB1", "BIRC5", "AURKA"))
mk <- rbindlist(lapply(names(co), function(n) rbindlist(lapply(names(markers), function(k)
  cx[[n]][gene %in% markers[[k]], .(cohort = n, compartment = k, gene, rho, p)]))))
fwrite(mk, file.path(TAB, "05e_TMEM220_vs_compartment_markers.csv"))
pM <- ggplot(mk, aes(rho, reorder(compartment, rho, median), colour = cohort)) +
  geom_vline(xintercept = 0, linetype = 2) + geom_point(position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = c(TCGA = "black", `SCAN-B` = "#2a6fdb", METABRIC = "#c0392b")) +
  labs(x = "Spearman rho with TMEM220 (marker genes)", y = NULL, colour = NULL,
       title = "Which compartment tracks TMEM220?") + theme(legend.position = "bottom")

# ESTIMATE + MCP-counter on TCGA and SCAN-B (METABRIC TMEM220 is near background, skipped here)
mcp_genes_file <- file.path(CACHE, "MCPcounter_genes.txt")
if (!file.exists(mcp_genes_file))
  download.file("https://raw.githubusercontent.com/ebecht/MCPcounter/master/Signatures/genes.txt", mcp_genes_file, quiet = TRUE)
mcp_genes <- read.table(mcp_genes_file, sep = "\t", stringsAsFactors = FALSE, header = TRUE, colClasses = "character", check.names = FALSE)
tme_cache <- file.path(CACHE, "tme_scores.rds")      # ESTIMATE on SCAN-B is slow; reuse if present
tme <- if (file.exists(tme_cache)) readRDS(tme_cache) else list()
for (n in setdiff(c("TCGA", "SCAN-B"), names(tme))) {
  e <- co[[n]]$e
  f_in <- tempfile(fileext = ".txt"); f_gct <- tempfile(fileext = ".gct"); f_out <- tempfile(fileext = ".gct")
  write.table(data.frame(GeneSymbol = rownames(e), e, check.names = FALSE), f_in, sep = "\t", quote = FALSE, row.names = FALSE)
  filterCommonGenes(f_in, f_gct, id = "GeneSymbol")
  estimateScore(f_gct, f_out, platform = "illumina")
  es <- read.table(f_out, skip = 2, header = TRUE, sep = "\t", check.names = FALSE)
  es <- data.table(t(as.matrix(es[, -(1:2)])), keep.rownames = "sample"); setnames(es, c("sample", "Stromal", "Immune", "ESTIMATE"))
  es[, sample := colnames(e)]                               # ESTIMATE mangles "-" in TCGA barcodes; order is preserved
  es[, Purity := cos(0.6049872018 + 0.0001467884 * ESTIMATE)]   # Yoshihara 2013 (Affymetrix-calibrated; relative use only)
  mc <- MCPcounter.estimate(e, featuresType = "HUGO_symbols", genes = mcp_genes)
  mc <- data.table(t(mc), keep.rownames = "sample")
  d <- merge(es, mc, by = "sample")[, TMEM220 := e[GENE, sample]][, cohort := n]
  tme[[n]] <- d
}
saveRDS(tme, tme_cache)
tme <- rbindlist(tme, fill = TRUE)
fwrite(tme, file.path(TAB, "05f_ESTIMATE_MCPcounter_scores.csv"))
tvars <- setdiff(names(tme), c("sample", "cohort", "TMEM220"))
tc <- tme[, rbindlist(lapply(tvars, function(v) { if (sum(is.finite(get(v))) < 10) return(NULL)   # e.g. NK genes absent in SCAN-B
  ct <- cor.test(TMEM220, get(v), method = "spearman", exact = FALSE)
  data.table(score = v, rho = ct$estimate, p = ct$p.value) })), by = cohort]
tc[, FDR := p.adjust(p, "BH")]
fwrite(tc, file.path(TAB, "05g_TMEM220_vs_TME_scores.csv"))
pT <- ggplot(tc, aes(cohort, factor(score, levels = rev(tvars)), fill = rho)) + geom_tile() +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 3) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-1, 1)) +
  labs(x = NULL, y = NULL, title = "TMEM220 vs ESTIMATE / MCP-counter")

# ---- D. purity sensitivity (TCGA) -------------------------------------------------------------
tc_tme <- merge(tme[cohort == "TCGA"], co$TCGA$c, by = "sample")
pur <- list()
for (adj in c("none", "Purity", "Stromal + Immune")) {
  f <- switch(adj, none = "Surv(OS_time, OS_event) ~ z + age + stage + PAM50",
              Purity = "Surv(OS_time, OS_event) ~ z + Purity + age + stage + PAM50",
              `Stromal + Immune` = "Surv(OS_time, OS_event) ~ z + Stromal + Immune + age + stage + PAM50")
  d <- tc_tme[!is.na(OS_time) & OS_time > 0 & !is.na(stage) & !is.na(PAM50)]
  d[, z := as.numeric(scale(TMEM220))]
  pur[[adj]] <- cox_row(coxph(as.formula(f), data = d), "z", adjustment = adj)
}
pur <- rbindlist(pur)
# residual TMEM220 after removing purity / stromal content
rs <- lm(TMEM220 ~ Stromal + Immune, data = tc_tme)
pur_r2 <- data.table(model = c("TMEM220 ~ Purity", "TMEM220 ~ Stromal + Immune"),
                     R2 = c(summary(lm(TMEM220 ~ Purity, data = tc_tme))$r.squared, summary(rs)$r.squared))
fwrite(pur, file.path(TAB, "05h_TCGA_OS_purity_adjusted_Cox.csv"))
fwrite(pur_r2, file.path(TAB, "05i_TMEM220_variance_explained_by_purity.csv"))

pS <- ggplot(tme, aes(Stromal, TMEM220)) + geom_point(size = 0.4, alpha = 0.3) + geom_smooth(method = "lm", colour = "#c0392b") +
  facet_wrap(~ cohort, scales = "free") + labs(x = "ESTIMATE stromal score", y = "TMEM220", title = "TMEM220 vs stromal content")
save_plot((pM | pT) / (pG | pS) + plot_annotation(tag_levels = "A"), "Fig6_TMEM220_coexpression_TME", w = 15, h = 13)

options(width = 200)
print(agree); print(top)
print(gsea[collection == "Hallmark" & padj < 0.05, .(cohort, pathway, NES = round(NES, 2), padj = signif(padj, 2))][order(cohort, -NES)])
print(gsea[collection == "GO_BP"][order(pval)][, head(.SD, 10), by = cohort][, .(cohort, pathway, NES = round(NES, 2), padj = signif(padj, 2))])
print(mk[, .(rho = round(median(rho), 2)), by = .(cohort, compartment)][order(cohort, -rho)])
print(tc[order(cohort, -abs(rho))]); print(pur); print(pur_r2)
