# Runs the original analysis pipeline in order. Start R in this folder and set
# TMEM220_BASE and TMEM220_INPUT first (see 00_common.R and INPUTS.md).
scripts <- c("01_prepare_data.R",
             "02_diagnostic.R",
             "03_clinical_prognostic.R",
             "05_coexpression_TME.R",
             "06_singlecell.R",
             "08_diagnostic_extended.R",
             "09_protein_methylation_CNV.R",
             "10_methylation_marker.R",
             "11_early_event_DCIS.R",
             "12_pancancer.R",
             "13_prognostic_low_expression.R",
             "14_GTEx_normal_reference.R",
             "15_mechanism.R",
             "16_prognostic_meta_RFS.R",
             "17_independent_prognostic.R",
             "21_CPTAC_proteome_pathways.R",
             "26_figure_panels.R")
for (s in scripts) {
  message("== ", s); source(s, echo = FALSE); rm(list = setdiff(ls(), c("s", "scripts"))); gc()
}
source("00_common.R"); writeLines(capture.output(sessionInfo()), file.path(BASE, "sessionInfo.txt"))
