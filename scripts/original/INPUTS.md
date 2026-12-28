# Input files for the original scripts

Set two environment variables before you start R in this folder:

- `TMEM220_BASE`: results folder. The scripts create `tables/`, `figures/` and `data_cache/` in it.
- `TMEM220_INPUT`: folder with the first group of files below.

## In `TMEM220_INPUT`

| Path | Content | Source |
|---|---|---|
| `TCGA/expression_se.rds` | TCGA-BRCA STAR counts and TPM (SummarizedExperiment) | GDC |
| `TCGA/maf_raw.rds` | TCGA-BRCA somatic mutations | GDC |
| `TCGA/methylation_UUID_GDC_mapping.csv`, `TCGA/CNV_with_TCGA_ID.csv` | File to patient mapping tables | GDC |
| `GSE96058/` | SCAN-B expression and series matrix files | GEO |
| `brca_metabric/` | METABRIC study files | cBioPortal |
| `GEO_local/` | Series matrices of GSE10780 and GSE42568 | GEO |
| `GEO/<accession>/` | Series matrices of GSE29044, GSE70947, GSE109169, GSE22820 | GEO |
| `GSE21653/` | Series matrix | GEO |
| `GSE176078/` | Expression h5 and cell annotation | TISCH |
| `Bassez2021/` | Counts and cell annotation, cohort 1 | Bassez et al. |
| `HPA_tables/` | Human Protein Atlas v25 tables | Human Protein Atlas |
| `proteomics/` | CPTAC log2 ratios (PDC000120, PDC000173); Table S1 of the Taiwanese cohort in `Taiwan_MolCancer2026_supp/` | PDC; Chang et al. |

## In `TMEM220_BASE/00_DOWNLOADS`

| Path | Content | Source |
|---|---|---|
| `<accession>/` | Series matrices used by scripts 08, 10, 11, 15, 16 and 17 | GEO |
| `HPA/TMEM220_HPA_gene.json` | Gene entry | Human Protein Atlas |
| `Xena/` | TOIL expression, phenotype and TCGA-CDR survival (script 12 downloads them) | UCSC Xena |
| `CPTAC/` | Written by script 21 | cBioPortal API |
