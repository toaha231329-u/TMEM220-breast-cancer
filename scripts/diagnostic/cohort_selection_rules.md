# Rules for adding tumour/normal cohorts (written 2026-12-26, before TMEM220 was read in any newly searched dataset)

Disclosure: the AUCs of the eight current cohorts were already known, and GSE70905 (sister cohort of GSE70947)
had already been read during the probe audit, before these rules were written.

A GEO series qualifies if ALL are true:
1. Human bulk primary breast carcinoma AND normal or tumour-adjacent breast tissue in the same series and platform.
   Not: cell lines, sorted or laser-microdissected cells, blood, xenografts, DCIS-only, male-only series.
2. Genome-wide expression platform with a probe (or gene-level value) annotated to TMEM220, and values available on GEO.
3. At least 20 tumour and at least 10 normal samples.
4. Tumours not selected after neoadjuvant treatment.
5. No known patient overlap with a cohort already included, or with TCGA/SCAN-B (the larger series is kept).
6. Detection rule, the same for every cohort old and new, and blind to tumour/normal difference in direction:
   TMEM220 must be above background in at least 50% of the NORMAL samples (Agilent gIsWellAboveBG flag;
   Affymetrix MAS5 present call; otherwise normal-tissue signal above the 25th percentile of the array).
   If a platform has more than one TMEM220 probe, use the one with the highest mean signal over all samples.
Every qualifying series is reported whatever its AUC.
