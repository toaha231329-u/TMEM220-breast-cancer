# Survival analysis

Run from the main folder of the repository:

    S=$PWD/scripts/survival
    bash $S/00_download.sh data/survival
    cd data/survival
    python3 $S/00_extract.py
    python3 $S/00b_expression_subsets.py
    Rscript $S/01_build.R
    Rscript $S/02_analysis.R
    Rscript $S/03_incremental.R
    Rscript $S/04_figures.R
    python3 $S/04b_figure8.py out fig/Fig8

| Script | What it does |
|---|---|
| `00_download.sh` | Gets the GEO and UCSC Xena files (`geo/`, `ann/`) |
| `00_extract.py` | Reads the series matrix files and writes `tidy/*.csv` |
| `00b_expression_subsets.py` | Cuts TMEM220 and the Hallmark E2F and G2M genes from the SCAN-B and TCGA matrices |
| `01_build.R` | One patient-level table (`out/raw.rds`) |
| `02_analysis.R` | Endpoints, adjustment, grade 2 and subtypes |
| `03_incremental.R` | C-index and likelihood-ratio tests |
| `04_figures.R` | S7 Fig and a draft of Fig 8 |
| `04b_figure8.py` | Final Fig 8 |

Two sensitivity analyses also need the `tables/` folder written by `scripts/original/`:

    python3 $S/05_TCGA_STAR_sensitivity.py <tables folder> out
    python3 $S/06_METABRIC_sensitivity.py <tables folder> out
