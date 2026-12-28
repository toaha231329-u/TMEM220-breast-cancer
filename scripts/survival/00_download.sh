#!/bin/bash
# Downloads all input files for the survival analysis (about 1 GB) from GEO and UCSC Xena.
# Usage: bash 00_download.sh <work_dir>. Run the other scripts from inside <work_dir>.
set -euo pipefail
mkdir -p "$1"; cd "$1"; mkdir -p geo ann tidy out
F=https://ftp.ncbi.nlm.nih.gov/geo
fetch() { [ -s "$2" ] && return 0; curl -sSfL --retry 8 --retry-delay 60 -o "$2.part" "$1" && mv "$2.part" "$2"; }

for g in GSE42568 GSE20711 GSE9195 GSE21653 GSE20685 GSE58812 GSE16446; do
  fetch $F/series/${g%???}nnn/$g/matrix/${g}_series_matrix.txt.gz geo/${g}_series_matrix.txt.gz
done
for x in GSE6532-GPL570 GSE6532-GPL97 GSE6532-GPL96 GSE4922-GPL97 GSE4922-GPL96 GSE1456-GPL97 GSE1456-GPL96 GSE96058-GPL11154 GSE96058-GPL18573; do
  g=${x%-*}; fetch $F/series/${g%???}nnn/$g/matrix/${x}_series_matrix.txt.gz geo/${x}_series_matrix.txt.gz
done
fetch $F/series/GSE6nnn/GSE6532/suppl/GSE6532_LUMINAL_demo.txt.gz geo/GSE6532_LUMINAL_demo.txt.gz
fetch $F/series/GSE96nnn/GSE96058/suppl/GSE96058_gene_expression_3273_samples_and_136_replicates_transformed.csv.gz geo/GSE96058_expression.csv.gz
fetch $F/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz ann/GPL570.annot.gz
for p in GPL96 GPL97; do fetch $F/platforms/GPLnnn/$p/annot/$p.annot.gz ann/$p.annot.gz; done
X=https://tcga.xenahubs.net/download
fetch $X/TCGA.BRCA.sampleMap/HiSeqV2.gz geo/HiSeqV2.gz
fetch $X/TCGA.BRCA.sampleMap/BRCA_clinicalMatrix geo/BRCA_clinicalMatrix
fetch $X/survival/BRCA_survival.txt geo/BRCA_survival.txt
echo "Done"
