# 01_uniform_fRMA_GPL570.R
# Re-process all five GPL570 cohorts from raw CEL files with the same method (fRMA),
# and save TMEM220 (229693_at) and the housekeeping probes for every array.
# Usage: Rscript 01_uniform_fRMA_GPL570.R <cel_dir> <out_csv> <part> <n_parts>
#   cel_dir holds one folder per cohort (e.g. GSE10780/) with the .CEL.gz files from
#   the GEO <GSE>_RAW.tar archives. fRMA treats each array alone, so the parts can run
#   at the same time and the result does not depend on how arrays are split.
suppressPackageStartupMessages({library(affy); library(frma); library(hgu133plus2frmavecs)})
a <- commandArgs(TRUE); cel_dir <- a[1]; out <- a[2]
part <- as.integer(a[3]); n_parts <- as.integer(a[4])
probes <- c(TMEM220 = "229693_at", ACTB = "200801_x_at", GAPDH = "212581_x_at", RPLP0 = "211720_x_at")
f <- sort(list.files(cel_dir, "\\.CEL(\\.gz)?$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE))
f <- f[seq_along(f) %% n_parts == part %% n_parts]
# The GSE29044 archive also holds exon arrays (HuEx-1_0-st-v2); keep only HG-U133 Plus 2.0
f <- f[vapply(f, function(x) affyio::read.celfile.header(x)$cdfName == "HG-U133_Plus_2", logical(1))]
# 30 of the 109 GSE29044 CEL files on GEO are damaged (impossible intensities), so unreadable files are skipped and listed
ok <- vapply(f, function(x) !inherits(try(affyio::read.celfile(x, intensity.means.only = TRUE), silent = TRUE), "try-error"), logical(1))
if (any(!ok)) message("SKIPPED (damaged CEL): ", paste(basename(f[!ok]), collapse = ", ")); f <- f[ok]
res <- lapply(split(f, ceiling(seq_along(f) / 20)), function(x) {
  e <- exprs(frma(ReadAffy(filenames = x)))
  d <- data.frame(cohort = basename(dirname(x)), gsm = sub("^(GSM[0-9]+).*", "\\1", basename(x)),
                  t(e[probes, , drop = FALSE]), pct_rank = colMeans(sweep(e, 2, e[probes[1], ], "<")))
  names(d)[3:6] <- names(probes); gc(); d
})
write.csv(do.call(rbind, res), out, row.names = FALSE)
