#!/bin/bash
# Downloads all input files for the diagnostic analysis (about 7 GB) from GEO and UCSC Xena.
# Usage: bash 00_download.sh <data_dir>
# Creates <data_dir>/geo (series matrices and count files), <data_dir>/cel (raw CEL files) and
# <data_dir>/meth (the four TMEM220 CpG probes). Files that are already there are not downloaded again.
set -euo pipefail
mkdir -p "$1"; cd "$1"; mkdir -p geo cel meth
F=https://ftp.ncbi.nlm.nih.gov/geo/series
CPG='cg00549475|cg02025583|cg08989441|cg01275588'

# fetch <url> <output file>
fetch() {
  [ -s "$2" ] && return 0
  mkdir -p "$(dirname "$2")"
  curl -sSfL --retry 8 --retry-delay 60 -o "$2.part" "$1" && mv "$2.part" "$2"
}
# geo_file <accession> <path below the series folder> [output name]
geo_file() { fetch "$F/${1%???}nnn/$1/$2" "geo/$1/${3:-$(basename "$2")}"; }

echo "Series matrices"
for g in GSE10780 GSE42568 GSE65194 GSE29431 GSE70947 GSE109169 GSE22820 GSE70905 GSE93601 GSE76250 GSE86374 \
         GSE134359 GSE37751 GSE162228 GSE103512 GSE10810 GSE24124 GSE53752 GSE113184 GSE225846 GSE233242 \
         GSE343732 GSE58135 GSE103001 GSE227679 GSE306117; do
  echo "  $g"; geo_file $g matrix/${g}_series_matrix.txt.gz
done
geo_file GSE29044 matrix/GSE29044-GPL570_series_matrix.txt.gz

echo "RNA-sequencing files"
geo_file GSE113184 suppl/GSE113184_expression_tpm.txt.gz
geo_file GSE225846 suppl/GSE225846_RawCountFile_rsemgenes.txt.gz
geo_file GSE233242 suppl/GSE233242_Processed_file_tpm.csv.gz
geo_file GSE183947 suppl/GSE183947_fpkm.csv.gz
for g in GSE343732 GSE58135 GSE103001 GSE227679 GSE306117; do geo_file $g suppl/${g}_RAW.tar; done

echo "CEL files (GPL570)"
for g in GSE10780 GSE42568 GSE29044 GSE65194 GSE29431; do
  [ -f cel/$g/.done ] && continue
  echo "  $g"; mkdir -p cel/$g
  fetch "$F/${g%???}nnn/$g/suppl/${g}_RAW.tar" cel/${g}_RAW.tar
  tar -xf cel/${g}_RAW.tar -C cel/$g; touch cel/$g/.done
done

echo "Methylation probes"
for g in GSE66695 GSE69914 GSE101961; do
  [ -s meth/$g.txt ] && continue
  echo "  $g"
  fetch "$F/${g%???}nnn/$g/matrix/${g}_series_matrix.txt.gz" meth/${g}_series_matrix.txt.gz
  gzip -dc meth/${g}_series_matrix.txt.gz |
    grep -E "^!Sample_(title|geo_accession|source_name_ch1|characteristics_ch1)|^\"?ID_REF|^\"?($CPG)" > meth/$g.part
  mv meth/$g.part meth/$g.txt
done
if [ ! -s meth/TCGA.csv ]; then
  echo "  TCGA-BRCA"
  fetch https://tcga.xenahubs.net/download/TCGA.BRCA.sampleMap/HumanMethylation450.gz meth/HumanMethylation450.gz
  gzip -dc meth/HumanMethylation450.gz | grep -E "^(sample|$CPG)" > meth/TCGA_rows.tsv
  python3 -c "import pandas as pd; d = pd.read_csv('meth/TCGA_rows.tsv', sep='\t', index_col=0).T; d.index.name = 'sample'; d.to_csv('meth/TCGA.csv')"
fi
echo "Done"
