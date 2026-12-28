# 01b_MAS5_present_calls.R  MAS5 present/absent call of TMEM220 (229693_at) per GPL570 array
# Usage: Rscript 01b_MAS5_present_calls.R <cel_dir> <out_csv> <part> <n_parts>
suppressPackageStartupMessages(library(affy)); a <- commandArgs(TRUE)
f <- sort(list.files(a[1], "\\.CEL(\\.gz)?$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE))
f <- f[seq_along(f) %% as.integer(a[4]) == as.integer(a[3]) %% as.integer(a[4])]
f <- f[vapply(f, function(x) affyio::read.celfile.header(x)$cdfName == "HG-U133_Plus_2", logical(1))]
r <- lapply(f, function(x) tryCatch({ m <- mas5calls(ReadAffy(filenames = x), verbose = FALSE)
  data.frame(cohort = basename(dirname(x)), gsm = sub("^(GSM[0-9]+).*", "\\1", basename(x)), call = exprs(m)["229693_at", 1], p = assayData(m)[["se.exprs"]]["229693_at", 1]) }, error = function(e) NULL))
write.csv(do.call(rbind, r), a[2], row.names = FALSE)
