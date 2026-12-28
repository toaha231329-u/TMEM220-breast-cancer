# =============================================================================
# 21  Protein-level pathways that accompany TMEM220 loss (CPTAC, Krug 2020)
#   TMEM220 protein itself is not quantified in CPTAC (script 09), so the
#   question is: which PROTEINS and pathways move with TMEM220 mRNA?
#   Data: cBioPortal brca_cptac_2020 (RNA-seq log2 FPKM; protein abundance
#   ratios, TMT), same sample IDs. Downloads cached in 00_DOWNLOADS/CPTAC.
#   Spearman rho TMEM220 mRNA vs every protein; pre-ranked GSEA (Hallmark);
#   concordance with the TCGA mRNA co-expression GSEA (table 05d).
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages({ library(httr); library(jsonlite); library(fgsea); library(msigdbr); library(org.Hs.eg.db); library(patchwork) })
CD <- file.path(BASE, "00_DOWNLOADS/CPTAC"); dir.create(CD, showWarnings = FALSE)
API <- "https://www.cbioportal.org/api"
fetch <- function(profile, entrez) {
  r <- RETRY("POST", sprintf("%s/molecular-profiles/%s/molecular-data/fetch", API, profile),
             body = toJSON(list(sampleListId = unbox("brca_cptac_2020_all"), entrezGeneIds = as.integer(entrez))),
             content_type_json(), times = 4, pause_base = 2)
  stop_for_status(r); as.data.table(fromJSON(httr::content(r, "text", encoding = "UTF-8")))[, .(sampleId, entrezGeneId, value)]
}
pf <- file.path(CD, "brca_cptac_2020_protein_quantification.rds")
if (!file.exists(pf)) {
  m <- fromJSON(file.path(file.path(INPUT, "proteomics/PDC000120_log2ratio.json")))$data[[1]]
  sym <- unique(m[-1, 1])
  ez <- na.omit(unique(mapIds(org.Hs.eg.db, sym, "ENTREZID", "SYMBOL")))
  chunks <- split(as.integer(ez), ceiling(seq_along(ez) / 200))
  prot <- rbindlist(lapply(chunks, function(x) fetch("brca_cptac_2020_protein_quantification", x)))
  saveRDS(prot, pf)
}
prot <- readRDS(pf)
rna <- fetch("brca_cptac_2020_rna_seq_v2_mrna", 388335L)
prot[, gene := mapIds(org.Hs.eg.db, as.character(entrezGeneId), "SYMBOL", "ENTREZID")]
pw <- dcast(prot[!is.na(gene)], sampleId ~ gene, value.var = "value", fun.aggregate = mean)
d <- merge(rna[, .(sampleId, TMEM220 = value)], pw, by = "sampleId")
P <- as.matrix(d[, -(1:2)]); x <- d$TMEM220
keep <- colSums(!is.na(P)) >= 0.7 * nrow(P); P <- P[, keep]
rho <- apply(P, 2, function(y) suppressWarnings(cor(x, y, method = "spearman", use = "pairwise.complete.obs")))
nn <- colSums(!is.na(P))
tstat <- rho * sqrt((nn - 2) / (1 - rho^2))
res <- data.table(protein = names(rho), n = nn, rho = rho, p = 2 * pt(-abs(tstat), nn - 2))[, FDR := p.adjust(p, "BH")][order(-rho)]
fwrite(res, file.path(TAB, "21a_CPTAC_proteins_vs_TMEM220_mRNA.csv"))

H <- msigdbr(species = "Homo sapiens", collection = "H")
st <- setNames(res$rho, res$protein)
g <- fgsea(split(H$gene_symbol, H$gs_name), st, minSize = 10, maxSize = 500, eps = 0)
g[, leadingEdge := vapply(leadingEdge, function(z) paste(head(z, 12), collapse = ";"), "")]
setorder(g, pval)
tc <- fread(file.path(TAB, "05d_TMEM220_GSEA_Hallmark_GOBP.csv"))[cohort == "TCGA" & collection == "Hallmark", .(pathway, NES_TCGA_mRNA = NES, padj_TCGA = padj)]
g <- merge(g, tc, by = "pathway", all.x = TRUE)
conc <- data.table(n_pathways = sum(!is.na(g$NES_TCGA_mRNA)), spearman_NES = cor(g$NES, g$NES_TCGA_mRNA, method = "spearman", use = "complete"),
                   sig_both_same_direction = g[padj < 0.05 & padj_TCGA < 0.05 & sign(NES) == sign(NES_TCGA_mRNA), .N],
                   sig_protein = g[padj < 0.05, .N])
fwrite(g[order(pval)], file.path(TAB, "21b_CPTAC_protein_GSEA_Hallmark.csv"))
fwrite(conc, file.path(TAB, "21c_protein_vs_mRNA_pathway_concordance.csv"))

pA <- ggplot(g, aes(NES_TCGA_mRNA, NES, colour = padj < 0.05)) + geom_hline(yintercept = 0, linetype = 2) + geom_vline(xintercept = 0, linetype = 2) +
  geom_point() + geom_text(data = g[padj < 0.05], aes(label = sub("HALLMARK_", "", pathway)), size = 2.6, vjust = -0.6, check_overlap = TRUE) +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#c0392b"), labels = c("protein FDR >= .05", "protein FDR < .05")) +
  labs(x = "NES, TCGA mRNA co-expression", y = "NES, CPTAC protein correlation", colour = NULL,
       title = sprintf("Pathways tracking TMEM220: mRNA vs protein (rho = %.2f)", conc$spearman_NES)) + theme(legend.position = "bottom")
top <- rbind(head(res[FDR < 0.05], 15), tail(res[FDR < 0.05], 15))
pB <- ggplot(top, aes(rho, reorder(protein, rho), fill = rho > 0)) + geom_col() +
  scale_fill_manual(values = c(`FALSE` = "#2a6fdb", `TRUE` = "#c0392b"), guide = "none") +
  labs(x = "Spearman rho with TMEM220 mRNA", y = NULL, title = sprintf("Top proteins (CPTAC, n = %d tumours)", nrow(d)))
save_plot(pA | pB, "Fig23_TMEM220_CPTAC_proteome", w = 14, h = 7)

options(width = 200)
print(nrow(d)); print(res[FDR < 0.05, .N]); print(head(res, 15)); print(tail(res, 10))
print(g[padj < 0.05, .(pathway, NES = round(NES, 2), padj = signif(padj, 2), NES_TCGA_mRNA = round(NES_TCGA_mRNA, 2))]); print(conc)
