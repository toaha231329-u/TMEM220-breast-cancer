# =============================================================================
# 01  Build analysis-ready caches for TCGA-BRCA, SCAN-B (GSE96058), METABRIC
#     Output: data_cache/*.rds (expression matrices: genes x samples; clinical)
# =============================================================================
source("00_common.R")
suppressPackageStartupMessages(library(SummarizedExperiment))

# ---- TCGA-BRCA (GDC STAR counts, harmonised) --------------------------------
se <- readRDS(SRC$tcga_se)
rd <- as.data.frame(rowData(se))
pc <- rd$gene_type == "protein_coding" | rd$gene_name %in% c(GENE, "TMEM220-AS1")
tpm <- assay(se, "tpm_unstrand")[pc, ]
sym <- rd$gene_name[pc]
tpm <- rowsum(tpm, sym)                         # collapse duplicated symbols
expr <- log2(tpm + 1)
cd <- as.data.frame(colData(se))
cd <- data.table(
  sample      = colnames(se),
  patient     = substr(colnames(se), 1, 12),
  sample_type = cd$sample_type,
  sex         = cd$sex_at_birth,
  age         = num(cd$age_at_index),
  stage_raw   = cd$ajcc_pathologic_stage,
  T_stage     = cd$ajcc_pathologic_t,
  N_stage     = cd$ajcc_pathologic_n,
  M_stage     = cd$ajcc_pathologic_m,
  PAM50       = cd$paper_BRCA_Subtype_PAM50,
  histology   = cd$paper_BRCA_Pathology,
  vital       = cd$vital_status,
  d_death     = num(cd$days_to_death),
  d_fu        = num(cd$days_to_last_follow_up))
cd[, stage := fcase(grepl("Stage IV", stage_raw), "IV", grepl("Stage III", stage_raw), "III",
                    grepl("Stage II", stage_raw), "II", grepl("Stage I", stage_raw), "I", default = NA)]
cd[, T_cat := fifelse(grepl("^T1", T_stage), "T1", fifelse(grepl("^T2", T_stage), "T2",
              fifelse(grepl("^T[34]", T_stage), "T3-4", NA_character_)))]
cd[, node_pos := fifelse(grepl("^N0", N_stage), 0L, fifelse(grepl("^N[123]", N_stage), 1L, NA_integer_))]
cd[, OS_event := fifelse(vital == "Dead", 1, fifelse(vital == "Alive", 0, NA_real_))]
cd[, OS_time := fifelse(OS_event == 1, d_death, d_fu) / 365.25]
# one sample per patient and type: keep the first vial/aliquot (sorted barcode)
setorder(cd, sample)
cd <- cd[!duplicated(paste(patient, sample_type))]
cd <- cd[sex == "female" | is.na(sex)]
expr <- expr[, cd$sample]
saveRDS(expr, file.path(CACHE, "tcga_log2tpm.rds"))
saveRDS(cd,   file.path(CACHE, "tcga_clin.rds"))
message("TCGA: ", paste(names(table(cd$sample_type)), table(cd$sample_type), collapse = "; "))
rm(se, tpm, expr); gc()

# ---- SCAN-B GSE96058 ----------------------------------------------------------
sc_clin <- rbind(
  read_series_chars(file.path(SRC$scanb_dir, "GSE96058-GPL11154_series_matrix.txt.gz")),
  read_series_chars(file.path(SRC$scanb_dir, "GSE96058-GPL18573_series_matrix.txt.gz")), fill = TRUE)
sc_clin <- sc_clin[, .(
  sample    = SampleID,
  age       = num(`age at diagnosis`),
  size_mm   = num(`tumor size`),
  node_pos  = fifelse(`lymph node status` == "NodePositive", 1L,
                      fifelse(`lymph node status` == "NodeNegative", 0L, NA_integer_)),
  ER        = num(`er status`), PR = num(`pgr status`), HER2 = num(`her2 status`),
  grade     = sub("G", "", nhg),
  PAM50     = `pam50 subtype`,
  OS_time   = num(`overall survival days`) / 365.25,
  OS_event  = num(`overall survival event`),
  endocrine = num(`endocrine treated`),
  chemo     = num(`chemo treated`))]
sc_clin[grade %in% c("NA", ""), grade := NA]
sc_clin <- unique(sc_clin, by = "sample")
sc <- fread(file.path(SRC$scanb_dir, "GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz"))
genes <- sc[[1]]; sc[, 1 := NULL]
keep <- intersect(colnames(sc), sc_clin$sample)
keep <- keep[!grepl("repl$", keep)]                      # drop the 136 technical replicates
sc <- as.matrix(sc[, ..keep]); rownames(sc) <- genes
sc <- sc[rowMeans(sc) > 0 | rownames(sc) == GENE, ]          # log2(FPKM+0.1) scale; drop near-zero genes
storage.mode(sc) <- "double"
sc_clin <- sc_clin[match(keep, sample)]
saveRDS(sc, file.path(CACHE, "scanb_expr.rds"))
saveRDS(sc_clin, file.path(CACHE, "scanb_clin.rds"))
message("SCAN-B: ", ncol(sc), " tumors, ", nrow(sc), " genes")
rm(sc); gc()

# ---- METABRIC (cBioPortal) --------------------------------------------------------
pat <- fread(file.path(SRC$mb_dir, "data_clinical_patient.txt"), skip = "PATIENT_ID")
smp <- fread(file.path(SRC$mb_dir, "data_clinical_sample.txt"),  skip = "PATIENT_ID")
mb_clin <- merge(pat, smp, by = "PATIENT_ID")
mb_clin <- mb_clin[, .(
  sample    = SAMPLE_ID,
  age       = AGE_AT_DIAGNOSIS,
  size_mm   = TUMOR_SIZE,
  node_pos  = fifelse(LYMPH_NODES_EXAMINED_POSITIVE > 0, 1L, 0L),
  ER        = fifelse(ER_STATUS == "Positive", 1, fifelse(ER_STATUS == "Negative", 0, NA_real_)),
  PR        = fifelse(PR_STATUS == "Positive", 1, fifelse(PR_STATUS == "Negative", 0, NA_real_)),
  HER2      = fifelse(HER2_STATUS == "Positive", 1, fifelse(HER2_STATUS == "Negative", 0, NA_real_)),
  grade     = as.character(GRADE),
  stage     = as.character(TUMOR_STAGE),
  PAM50     = fifelse(CLAUDIN_SUBTYPE == "claudin-low", "Claudin", CLAUDIN_SUBTYPE),
  OS_time   = OS_MONTHS / 12,
  OS_event  = as.numeric(substr(OS_STATUS, 1, 1)),
  DSS_event = fifelse(VITAL_STATUS == "Died of Disease", 1,
              fifelse(VITAL_STATUS %in% c("Living", "Died of Other Causes"), 0, NA_real_)),
  RFS_time  = RFS_MONTHS / 12,
  RFS_event = as.numeric(substr(RFS_STATUS, 1, 1)),
  endocrine = fifelse(HORMONE_THERAPY == "YES", 1, fifelse(HORMONE_THERAPY == "NO", 0, NA_real_)),
  chemo     = fifelse(CHEMOTHERAPY == "YES", 1, fifelse(CHEMOTHERAPY == "NO", 0, NA_real_)),
  radio     = fifelse(RADIO_THERAPY == "YES", 1, fifelse(RADIO_THERAPY == "NO", 0, NA_real_)))]
mb_clin[, DSS_time := OS_time]
mb_clin[grade == "NA", grade := NA]; mb_clin[PAM50 %in% c("", "NA"), PAM50 := NA]
mb <- fread(file.path(SRC$mb_dir, "data_mrna_illumina_microarray.txt"))
mb <- mb[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
mb <- mb[!duplicated(Hugo_Symbol)]
genes <- mb$Hugo_Symbol; mb[, c("Hugo_Symbol", "Entrez_Gene_Id") := NULL]
keep <- intersect(colnames(mb), mb_clin$sample)
mb <- as.matrix(mb[, ..keep]); rownames(mb) <- genes
mb_clin <- mb_clin[match(keep, sample)]
saveRDS(mb, file.path(CACHE, "metabric_expr.rds"))
saveRDS(mb_clin, file.path(CACHE, "metabric_clin.rds"))
message("METABRIC: ", ncol(mb), " tumors, ", nrow(mb), " genes")
