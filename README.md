# TMEM220 in breast cancer: analysis code

Code for the manuscript "Integrative multi-cohort analysis identifies TMEM220 as a potential diagnostic biomarker and grade-linked prognostic correlate in breast cancer".

## Data

All data are public (GDC, UCSC Xena, GEO, cBioPortal). Accession numbers are in Table 1 of the manuscript. No raw patient data are stored here. The download scripts fetch what is needed.

## Installation

Linux or macOS with conda:

    conda env create -f environment.yml
    conda activate tmem220

If fRMA stops with "return code from pthread_create() is 22", reinstall one package from source: download the `preprocessCore` source package from Bioconductor and run `R CMD INSTALL --configure-args="--disable-threading" preprocessCore_*.tar.gz`.

## Folders

| Folder or script | What it does | Manuscript |
|---|---|---|
| `scripts/diagnostic/` | 23-cohort diagnostic meta-analysis, probe check, fixed mRNA and methylation cut-offs. `cohort_selection_rules.md` holds the cohort criteria. | Sections 3.1 and 3.2; Fig 3A, Fig 4E, S1 and S2 Fig, S1 to S6 Tables |
| `scripts/run_DCIS_progression_TMEM220.R` | Normal breast, DCIS and invasive carcinoma | Section 3.3; S6 Fig |
| `scripts/survival/` | Survival analysis by endpoint, adjusted models and C-index | Section 3.6; Fig 8, Table 3, S7 Fig |
| `scripts/stromal_confounding/` | Microdissected tissue, cell lines, paired single cells and composition-adjusted models | Section 3.8; Fig 10, S7 Table |
| `scripts/original/` | First pipeline, used for the other sections and figures. Needs the input files listed in its `INPUTS.md`. | Sections 3.1 to 3.9 |

## How to run

Run all commands from the main folder of this repository.

### 1. Diagnostic analysis

    D=data/diagnostic; R=results/diagnostic; mkdir -p $R
    bash scripts/diagnostic/00_download.sh $D
    for p in 1 2 3; do Rscript scripts/diagnostic/01_uniform_fRMA_GPL570.R $D/cel $D/frma_$p.csv $p 3; done
    (head -n 1 $D/frma_1.csv; tail -q -n +2 $D/frma_[123].csv) > $D/frma.csv
    Rscript scripts/diagnostic/01b_MAS5_present_calls.R $D/cel $R/MAS5_calls.csv 1 1
    Rscript scripts/diagnostic/02_diagnostic_meta_and_cutoffs.R $D/geo $D/meth $D/frma.csv $R
    python3 scripts/diagnostic/04_new_cohorts_extract.py $D/geo $R/sample_values_added_cohorts.csv
    Rscript scripts/diagnostic/05_main_meta_eligible_cohorts.R $R/sample_values_8cohorts.csv $R/sample_values_added_cohorts.csv $R
    Rscript scripts/diagnostic/03_figures.R $R $R/figures
    python3 scripts/diagnostic/06_manuscript_figures.py $R $R/figures

### 2. DCIS analysis

    Rscript scripts/run_DCIS_progression_TMEM220.R results/dcis data/dcis

### 3. Survival analysis

See `scripts/survival/README.md`.

### 4. Stromal analysis

    D=data/stromal; R=results/stromal; S=scripts/stromal_confounding; mkdir -p $R
    bash $S/00_prepare_data.sh $D
    Rscript $S/01_microdissected.R $D $R
    Rscript $S/02_cell_lines.R $D $R
    Rscript $S/03_single_cell_paired.R $D $R
    Rscript $S/04_bulk_adjusted.R $D $R TCGA
    Rscript $S/04_bulk_adjusted.R $D $R SCANB
    Rscript $S/05_figure.R $R $R/Fig10

### 5. First pipeline

Set the two folders described in `scripts/original/INPUTS.md`, then:

    export TMEM220_BASE=/path/to/results TMEM220_INPUT=/path/to/input
    cd scripts/original && Rscript run_all.R

Notes:

- The downloads need about 16 GB of disk space. GEO and UCSC Xena limit the number of requests. If a download stops with error 429, wait and run the same command again. Finished files are kept.
- Tested with R 4.5.3, metafor 5.0.1, pROC 1.19.1, survival 3.8.12, limma 3.66.0, fgsea 1.36.2, frma 1.62.0, Python 3.14, pandas 3.1.2 and numpy 2.5.5.

## Parts of the first pipeline that were replaced

| Script in `scripts/original/` | Replaced by | Reason |
|---|---|---|
| 02 (GEO part) and 08 | `scripts/diagnostic/` | 23 cohorts instead of 7; one row per patient in GSE10780; no floor at 0 in GSE22820; probe check in GSE70947 |
| 11 | `scripts/run_DCIS_progression_TMEM220.R` | More DCIS cohorts; replicate normal arrays in GSE59246 removed |
| 13, 16 and 17 (pooled models) | `scripts/survival/` | 132 patients were in both GSE4922 and GSE6532; endpoints are now analysed separately |
| 26 (Figs 3, 5 and 8, multivariable figure) | Figure scripts in the folders above | Follows from the changes above |

METABRIC (scripts 03, 05 and 17) is reported as a sensitivity analysis and is not pooled in the main analysis, because its TMEM220 probe appeared unreliable.

## Licence

The code is released under the MIT License (see `LICENSE`). The files in `scripts/stromal_confounding/signatures/` come from public sources (MSigDB Hallmark through msigdbr 7.5.1, ESTIMATE, and tumour purity from Aran et al. 2015) and keep the terms of those sources.
