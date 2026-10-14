#!/usr/bin/env Rscript
## =====================================================================
## 00_utils.R — shared helpers for the senescence-OA analysis repository
## (base R only; no external packages required for these helpers)
## =====================================================================

## Locate the repository root.  Works when the working directory is the
## repository root, or when a script is run from scripts/.
repo_root <- function() {
  candidates <- c(getwd(), dirname(sys.frame(1)$ofile %||% ""), normalizePath("../"))
  for (cand in candidates) {
    if (file.exists(file.path(cand, "data", "ref"))) return(normalizePath(cand))
  }
  stop("Could not locate the repository root (no data/ref directory found). ",
       "Run from the repository root or setwd() to it.")
}

## Small `%||%` helper (base R alternative to purrr's operator).
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L || is.na(a[1])) b else a

## Read a plain file with one gene symbol per line (blank lines ignored).
read_symbol_file <- function(path) {
  x <- readLines(path, warn = FALSE)
  x <- trimws(x)
  x <- x[nzchar(x) & !startsWith(x, "#")]
  unique(x)
}

## Read all reference gene sets used by the analysis.
## Returns a named list of character vectors.
load_ref_gene_sets <- function(root = repo_root()) {
  ref <- file.path(root, "data", "ref")
  list(
    senmayo   = read_symbol_file(file.path(ref, "senmayo_125_human.txt")),
    go_sen    = read_symbol_file(file.path(ref, "go_cellular_senescence_099.txt")),
    locus_all = read_symbol_file(file.path(ref, "locus_genes_all_659.txt")),
    locus_pc  = read_symbol_file(file.path(ref, "locus_genes_pc_298.txt")),
    universe  = read_symbol_file(file.path(ref, "background_universe_19473.txt"))
  )
}

## One-sided Fisher exact over-representation test for a gene set against
## a locus-derived gene list, using the protein-coding background universe.
## Faithful port of the ORA used in run_all12 (manuscript Table S13).
ora_test <- function(gset, locus, universe, label) {
  gset  <- intersect(gset, universe)
  locus <- intersect(locus, universe)
  N <- length(universe); K <- length(gset); n <- length(locus)
  k <- length(intersect(gset, locus))
  tab <- matrix(c(k, K - k, n - k, N - K - n + k), nrow = 2)
  ft  <- fisher.test(tab, alternative = "greater")
  data.frame(comparison = label, set_size = K, locus_genes = n,
             overlap = k,
             overlap_genes = paste(sort(intersect(gset, locus)), collapse = ";"),
             expected = round(K * n / N, 3),
             OR = round(unname(ft$estimate), 3),
             P = signif(ft$p.value, 4),
             stringsAsFactors = FALSE)
}

## Simple logger: echoes to stdout and appends to a log file.
make_logger <- function(log_file) {
  function(...) {
    msg <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                   paste(..., collapse = " "))
    cat(msg, "\n")
    write(msg, log_file, append = TRUE)
  }
}

## Bind data.frames that have different column sets (base-R rbind.fill).
## Missing columns are filled with NA.
rbind_fill <- function(dfs) {
  all_cols <- unique(unlist(lapply(dfs, colnames)))
  do.call(rbind, lapply(dfs, function(d) {
    for (cc in setdiff(all_cols, colnames(d))) d[[cc]] <- NA
    d[, all_cols, drop = FALSE]
  }))
}

## Run a step inside tryCatch, logging success/error.  `expr` is evaluated
## in the calling frame (so assignments inside the step persist).
run_step <- function(nm, expr) {
  log_msg("---- STEP: ", nm)
  tryCatch(eval(substitute(expr), envir = parent.frame()),
           error = function(e) { log_msg("!! ERROR in ", nm, ": ", e$message); NULL })
}

## Dual-output figure helper: one plotting expression -> PDF + 600 dpi TIFF
## (LZW, cairo backend; requires R >= 4.2 on Windows).  Default output
## directory is output/figures (shared convention across the repo).
save_fig <- function(name, width, height, expr, dpi = 600, dir = "output/figures") {
  e <- substitute(expr); envir <- parent.frame()
  dir.create(file.path(root, dir), showWarnings = FALSE, recursive = TRUE)
  pdf(file.path(root, dir, paste0(name, ".pdf")), width = width, height = height)
  print(eval(e, envir)); dev.off()
  tiff(file.path(root, dir, paste0(name, ".tiff")), width = width, height = height,
       units = "in", res = dpi, compression = "lzw", type = "cairo")
  print(eval(e, envir)); dev.off()
  log_msg("Figure written (PDF + 600dpi TIFF): ", name)
}

## Robust download with retries; skips existing files.
dl_with_retry <- function(url, dest, tries = 4, timeout_sec = 1200) {
  if (file.exists(dest) && file.size(dest) > 1000) {
    log_msg("Already exists, skipping: ", basename(dest)); return(invisible(TRUE))
  }
  for (i in seq_len(tries)) {
    code <- tryCatch(suppressWarnings(
      download.file(url, dest, method = "libcurl", mode = "wb", timeout = timeout_sec)),
      error = function(e) { log_msg("  error: ", e$message); 1 })
    if (code == 0 && file.exists(dest) && file.size(dest) > 1000) return(invisible(TRUE))
    unlink(dest); Sys.sleep(10)
  }
  log_msg("!! Download failed (download manually to: ", dest, ")"); invisible(FALSE)
}

## Read the Saul 2022 SenMayo human gene set.  Priority: repository copy
## (data/ref/) -> original Nature Comm. supplementary xlsx -> 39-gene core
## SASP fallback (kept for backwards compatibility).
load_senmayo <- function(root = repo_root()) {
  ref_file <- file.path(root, "data", "ref", "senmayo_125_human.txt")
  if (file.exists(ref_file)) {
    log_msg("SenMayo full gene set: ", length(read_symbol_file(ref_file)),
            " genes (source: data/ref/senmayo_125_human.txt)")
    return(read_symbol_file(ref_file))
  }
  xlsx <- file.path(root, "data", "41467_2022_32552_MOESM4_ESM.xlsx")
  if (file.exists(xlsx)) {
    if (!requireNamespace("readxl", quietly = TRUE))
      stop("data/ref/senmayo_125_human.txt missing and readxl unavailable; ",
           "install readxl or restore the reference file.")
    sen <- readxl::read_xlsx(xlsx)[[1]]
    log_msg("SenMayo full gene set: ", length(sen), " genes (source: ", basename(xlsx), ")")
    return(sen)
  }
  sen <- c("CCL2","IL6","SERPINE1","ICAM1","TIMP1","MMP10","CXCL8","SERPINE2",
           "TNFRSF10C","PLAU","IL1B","TIMP2","IGFBP7","MMP1","MMP3","TNF","FAS",
           "CCL20","CCL3","CCL5","CXCL1","CXCL2","SPP1","ANGPTL4","GDF15",
           "IGFBP3","IGFBP5","IGFBP6","PAPPA","STC1","MIF","HMGB1","HMGB2",
           "ANXA1","VAMP3","VAMP5","VAMP7","ARHGDIB","CAPG","COPS5")
  log_msg("!! SenMayo reference files not found; falling back to ", length(sen),
          " core SASP genes")
  sen
}
