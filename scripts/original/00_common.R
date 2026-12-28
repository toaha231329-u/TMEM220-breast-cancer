# =============================================================================
# TMEM220 in breast cancer: shared paths and helpers (sourced by every script)
# Set TMEM220_BASE (results folder) and TMEM220_INPUT (downloaded input files; see INPUTS.md)
# as environment variables. Input files are only read, never written.
# =============================================================================
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(survival)
})

GENE  <- "TMEM220"
BASE  <- Sys.getenv("TMEM220_BASE", unset = file.path(getwd(), "tmem220_results"))
INPUT <- Sys.getenv("TMEM220_INPUT", unset = file.path(BASE, "input"))
TAB   <- file.path(BASE, "tables")
FIG   <- file.path(BASE, "figures")
CACHE <- file.path(BASE, "data_cache")
for (d in c(TAB, FIG, CACHE)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# read-only inputs
SRC <- list(
  tcga_se    = file.path(INPUT, "TCGA/expression_se.rds"),
  scanb_dir  = file.path(INPUT, "GSE96058"),
  mb_dir     = file.path(INPUT, "brca_metabric"),
  geo_local  = file.path(INPUT, "GEO_local"),
  geo_dl     = file.path(INPUT, "GEO")
)

num <- function(x) suppressWarnings(as.numeric(ifelse(x %in% c("NA", "", "null"), NA, x)))
theme_set(theme_bw(base_size = 11))
PAM50_COL <- c(LumA = "#1f78b4", LumB = "#a6cee3", Her2 = "#e31a1c", Basal = "#6a3d9a",
               Normal = "#33a02c", Claudin = "#ff7f00", NC = "grey60")

save_plot <- function(p, name, w = 7, h = 5) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

# Cox summary for one term
cox_row <- function(m, term, ...) {
  s <- summary(m)
  data.table(..., term = term, n = m$n, events = m$nevent,
             HR = s$conf.int[term, 1], lo = s$conf.int[term, 3], hi = s$conf.int[term, 4],
             p = s$coefficients[term, "Pr(>|z|)"])
}

# GEO series-matrix characteristics -> one row per sample
read_series_chars <- function(path) {
  lines <- readLines(gzfile(path))
  get_row <- function(tag) {
    l <- lines[startsWith(lines, tag)]
    lapply(l, function(x) gsub('^"|"$', "", strsplit(x, "\t")[[1]][-1]))
  }
  titles <- get_row("!Sample_title")[[1]]
  chars  <- get_row("!Sample_characteristics_ch1")
  rows <- lapply(seq_along(titles), function(j) {
    kv <- vapply(chars, `[`, "", j); kv <- kv[nzchar(kv)]
    as.list(setNames(trimws(sub("^[^:]*:", "", kv)), sub(":.*$", "", kv)))
  })
  dt <- rbindlist(rows, fill = TRUE); dt[, SampleID := titles]; dt
}
