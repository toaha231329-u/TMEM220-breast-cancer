#!/bin/bash
# Downloads and extracts everything used by scripts 01 to 05 (about 2 GB).
# Usage: bash 00_prepare_data.sh <data_dir>. Files that are already there are not downloaded again.
set -euo pipefail
CODE=$(cd "$(dirname "$0")"; pwd)
mkdir -p "$1"; cd "$1"
F=https://ftp.ncbi.nlm.nih.gov/geo/series
fetch() {
  [ -s "$2" ] && return 0
  mkdir -p "$(dirname "$2")"
  curl -sSfL --retry 8 --retry-delay 60 -o "$2.part" "$1" && mv "$2.part" "$2"
}
get() { fetch "$F/GSE${1%???}nnn/GSE$1/$2" "GSE$1/$(basename "$2")"; }

for s in 14548 5764 72644 38959 33692 83591 48213 50470 44552 87177 44837 77348; do get $s matrix/GSE${s}_series_matrix.txt.gz; done
for s in 5764 72644 38959 83591 48213; do get $s suppl/GSE${s}_RAW.tar; done
for k in Epithelium Stroma Adipose_Tissue; do get 141828 suppl/GSE141828_RNAseq_Microdissected_Breast_$k.xlsx; done
get 87177 suppl/GSE87177_Matrix_processed.txt.gz
get 176078 suppl/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz
for p in GPL13534 GPL21145; do get 122126 matrix/GSE122126-${p}_series_matrix.txt.gz; done
mkdir -p GSE5764/raw GSE48213/raw sc flags sig
tar -xf GSE5764/GSE5764_RAW.tar -C GSE5764/raw
tar -xf GSE48213/GSE48213_RAW.tar -C GSE48213/raw
tar -xzf GSE176078/GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz -C sc

# Single cells: keep only the TMEM220 row of the sparse count matrix
W=sc/Wu_etal_2021_BRCA_scRNASeq
i=$(grep -nx TMEM220 $W/count_matrix_genes.tsv | cut -d: -f1)
awk -v i="$i" 'NR>2 && $1==i' $W/count_matrix_sparse.mtx > sc/sel.txt

# Agilent detection flags
( cd flags
  python3 "$CODE/00c_agilent_flags.py" GSE72644 ../GSE72644/GSE72644_RAW.tar A_23_P4069 A_24_P116700
  python3 "$CODE/00c_agilent_flags.py" GSE38959 ../GSE38959/GSE38959_RAW.tar A_23_P4069 A_24_P116700
  python3 "$CODE/00c_agilent_flags.py" GSE83591 ../GSE83591/GSE83591_RAW.tar A_33_P3266639 )
fetch "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL571&targ=self&form=text&view=full" gpl/GPL571.txt
gzip -c gpl/GPL571.txt > gpl/GPL571.txt.gz

# The four TMEM220 island and shore CpGs
C='cg02025583|cg00549475|cg08989441|cg01275588'
gzip -dc GSE87177/GSE87177_Matrix_processed.txt.gz | grep -E "^\"?($C)" > meth87.txt
gzip -dc GSE44837/GSE44837_series_matrix.txt.gz | grep -E "Sample_title|^\"($C)" > meth44.txt
gzip -dc GSE77348/GSE77348_series_matrix.txt.gz | grep -E "Sample_title|^\"($C)" > meth77.txt
for p in GPL13534 GPL21145; do
  gzip -dc GSE122126/GSE122126-${p}_series_matrix.txt.gz | grep -E "Sample_title|^\"($C)" > meth122_$p.txt
done

# Bulk cohorts
X=https://tcga.xenahubs.net/download
fetch $X/TCGA.BRCA.sampleMap/HiSeqV2.gz xena/HiSeqV2.gz
fetch $X/TCGA.BRCA.sampleMap/BRCA_clinicalMatrix xena/BRCA_clinicalMatrix
fetch $X/survival/BRCA_survival.txt xena/BRCA_survival.txt
fetch $F/GSE96nnn/GSE96058/suppl/GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz SCANB/expr.csv.gz
for p in GPL11154 GPL18573; do fetch $F/GSE96nnn/GSE96058/matrix/GSE96058-${p}_series_matrix.txt.gz SCANB/$p.gz; done

# Signatures. Four small tables exported from R packages are in signatures/:
#   estimate_genes.csv, common_genes.csv      (CRAN tidyestimate 1.1.1: gene_sets, common_genes)
#   hallmark_v7.5.1.csv: gs_name,gene_symbol  (CRAN msigdbr 7.5.1, category H)
#   TCGA_tumor_purity_Aran2015.csv            (Bioconductor TCGAbiolinks 2.38.0: Tumor.purity)
fetch https://raw.githubusercontent.com/ebecht/MCPcounter/master/Signatures/genes.txt sig/genes.txt
cp "$CODE"/signatures/*.csv sig/
echo "Done"
