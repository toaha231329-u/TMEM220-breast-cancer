"""TMEM220 plus the Hallmark E2F and G2M genes from the TCGA and SCAN-B expression matrices.

Usage (from the working folder of 00_download.sh): python3 <path to>/00b_expression_subsets.py
Writes tidy/prolif_sets.csv, tidy/tcga_expr.tsv and tidy/scanb_expr.csv.
"""
import csv
import gzip
import os

here = os.path.dirname(os.path.abspath(__file__))
hallmark = os.path.join(here, "..", "stromal_confounding", "signatures", "hallmark_v7.5.1.csv")
with open(hallmark, encoding="utf-8") as f:
    rows = [r for r in csv.DictReader(f) if r["gs_name"] in ("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT")]
with open("tidy/prolif_sets.csv", "w", newline="") as f:
    w = csv.DictWriter(f, ["gs_name", "gene_symbol"], extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
genes = {r["gene_symbol"] for r in rows} | {"TMEM220"}

for source, target, sep in (("geo/HiSeqV2.gz", "tidy/tcga_expr.tsv", "\t"), ("geo/GSE96058_expression.csv.gz", "tidy/scanb_expr.csv", ",")):
    seen = set()
    with gzip.open(source, "rt") as src, open(target, "w") as out:
        out.write(next(src))
        for line in src:
            gene = line.split(sep, 1)[0].strip('"')
            if gene in genes and gene not in seen:
                seen.add(gene)
                out.write(line)
    print(target, len(seen), "genes; not found:", sorted(genes - seen))
