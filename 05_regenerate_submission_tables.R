#!/usr/bin/env Rscript
## =====================================================================
## 05_regenerate_submission_tables.R
## Rebuild the supplementary/main tables that were found to be defective in
## the v1 submission package, WITHOUT re-running the whole pipeline.
##
## Fixes implemented here (each corresponds to one review comment):
##   1. Table S1 / S2 shrunken log2FC sign was inverted. Rebuilt from the
##      pipeline outputs whose direction already passes check_shrink_direction
##      and assert_export_direction, with an explicit agreement check against
##      the Wald statistic.
##   2. Table S7A contained only the SenMayo row because clusterProfiler's
##      default pvalueCutoff = 0.05 dropped the non-significant GO:0090398 row.
##      Recomputed with pvalueCutoff = 1 (both sets retained).
##   3. Table S5A was an empty table for the same reason. Recomputed from the
##      GSE104782 ranked Wald statistics with pvalueCutoff = 1.
##   4. Table S12A carried two provenance columns (donor_column /
##      condition_column). Dropped.
##   5. Gene-set size provenance (125/124/93 and 99/83/76) made explicit in a
##      new Table S7C so the three numbers used in different analyses are
##      documented rather than contradictory.
##
## Inputs  : Rcode/output/tables/*.csv, Rcode/data/ref/*.txt and the v1
##           submission folder (read only).
## Outputs : Submission_Tables_BiologyDirect_v2/ (all tables; only the five
##           defective ones are rewritten, the rest are copied unchanged)
##           plus 05_fix_log.txt.
## Usage   : Rscript scripts/05_regenerate_submission_tables.R <v1_dir> <v2_dir>
##           (defaults point at the local author workspace and will not exist
##            on another machine)
## =====================================================================

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(dplyr)
})

## ---------------- paths ----------------
args <- commandArgs(trailingOnly = TRUE)
this_file <- tryCatch(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])),
                      error = function(e) NA_character_)
repo <- if (!is.na(this_file) && nzchar(this_file)) dirname(dirname(this_file)) else getwd()
repo <- normalizePath(repo, mustWork = TRUE)

## Legacy v1->v2 table-repair script retained for provenance. Both folders must
## be supplied on the command line (no machine-specific paths are hardcoded):
##   Rscript scripts/05_regenerate_submission_tables.R <v1_dir> <v2_dir>
## See README.md for the mapping from v2 CSV names to RMD Open table numbers.
local_default_v1 <- "submission_tables_v1_local"
local_default_v2 <- "submission_tables_v2_local"

v1 <- if (length(args) >= 1L) args[1] else local_default_v1
v2 <- if (length(args) >= 2L) args[2] else local_default_v2
if (!dir.exists(v1)) {
  stop("Source table folder not found: ", v1,
       "\nUsage: Rscript scripts/05_regenerate_submission_tables.R <v1_dir> <v2_dir>")
}
v1 <- normalizePath(v1, mustWork = TRUE)
v2 <- normalizePath(v2, mustWork = FALSE)

dir.create(v2, showWarnings = FALSE, recursive = TRUE)
log_lines <- character()
log_msg <- function(...) {
  msg <- paste0(...)
  log_lines <<- c(log_lines, msg)
  cat(msg, "\n")
}
log_msg("repo: ", repo)
log_msg("v1  : ", v1)
log_msg("v2  : ", v2)

tab <- function(f) file.path(repo, "output", "tables", f)
ref <- function(f) file.path(repo, "data", "ref", f)
read_syms <- function(f) {
  x <- trimws(readLines(f, warn = FALSE))
  unique(x[nzchar(x) & !startsWith(x, "#")])
}

## ---------------- 0. direction checker ----------------
check_direction <- function(df, label, stat_col = "stat",
                            lfc_col = "log2FoldChange", min_agree = 0.95) {
  stopifnot(all(c(stat_col, lfc_col) %in% names(df)))
  a <- df[[lfc_col]]; b <- df[[stat_col]]
  m <- is.finite(a) & is.finite(b) & abs(b) > 2
  agree <- mean(sign(a[m]) == sign(b[m]))
  if (agree < min_agree)
    stop("Direction check FAILED for ", label, ": ", round(100 * agree, 1), "%")
  log_msg(sprintf("  direction check %s: %.1f%% agreement with Wald stat (n = %d)",
                  label, 100 * agree, sum(m)))
  invisible(agree)
}

## ---------------- 1. Table S1 / S2 ----------------
s1_src <- read.csv(tab("TableS1_FC_subtype_DEGs.csv"), check.names = FALSE)
check_direction(s1_src, "Table S1 (FC-internal)")
write.csv(s1_src, file.path(v2, "TableS1_FC_internal_disease_contrast.csv"), row.names = FALSE)

s2_src <- read.csv(tab("TableS1b_canonical_senescence_markers.csv"), check.names = FALSE)
check_direction(s2_src, "Table S2 (canonical markers)")
write.csv(s2_src, file.path(v2, "TableS2_canonical_senescence_markers.csv"), row.names = FALSE)

## Quantify what used to be wrong, so the fix is auditable.
old_s1 <- read.csv(file.path(v1, "TableS1_FC_internal_disease_contrast.csv"), check.names = FALSE)
old_s2 <- read.csv(file.path(v1, "TableS2_canonical_senescence_markers.csv"), check.names = FALSE)
flip_n <- function(new, old) {
  m <- merge(new[, c("gene", "log2FoldChange")], old[, c("gene", "log2FoldChange")], by = "gene")
  sum(sign(m[[2]]) != sign(m[[3]]), na.rm = TRUE)
}
log_msg("  v1 Table S1 genes with inverted sign: ", flip_n(s1_src, old_s1), " / ", nrow(s1_src))
log_msg("  v1 Table S2 genes with inverted sign: ", flip_n(s2_src, old_s2), " / ", nrow(s2_src))
log_msg("  corrected S1 MMP13 = ", signif(s1_src$log2FoldChange[s1_src$gene == "MMP13"], 4),
        ", COL2A1 = ", signif(s1_src$log2FoldChange[s1_src$gene == "COL2A1"], 4),
        "; S2 CDKN1A = ", signif(s2_src$log2FoldChange[s2_src$gene == "CDKN1A"], 4),
        ", CDKN2A = ", signif(s2_src$log2FoldChange[s2_src$gene == "CDKN2A"], 4))

## ---------------- 2. GSEA helper ----------------
run_gsea <- function(all_df, label, out_file) {
  stopifnot(all(c("gene", "stat") %in% names(all_df)))
  gl <- all_df$stat
  names(gl) <- all_df$gene
  gl <- sort(gl[is.finite(gl)], decreasing = TRUE)
  sen <- read_syms(ref("senmayo_125_human.txt"))
  go  <- read_syms(ref("go_cellular_senescence_099.txt"))
  t2g <- rbind(data.frame(term = "SenMayo", gene = sen),
               data.frame(term = "GO_cellular_senescence", gene = go))
  set.seed(123)
  res <- GSEA(gl, TERM2GENE = t2g, pAdjustMethod = "BH",
              minGSSize = 5, eps = 0, pvalueCutoff = 1)
  out <- as.data.frame(res@result)
  stopifnot(all(c("SenMayo", "GO_cellular_senescence") %in% out$ID))
  out$n_genes_reference <- c(SenMayo = length(sen), GO_cellular_senescence = length(go))[out$ID]
  out$n_genes_tested <- out$setSize
  write.csv(out, file.path(v2, out_file), row.names = FALSE)
  log_msg(sprintf("  %s: %d rows (required 2); %s", label, nrow(out),
                  paste(sprintf("%s NES=%.2f Padj=%.3g", out$ID, out$NES, out$p.adjust),
                        collapse = "; ")))
  invisible(out)
}

t1 <- read.csv(tab("Table1_scRNA_disease_all_genes.csv"), check.names = FALSE)
gsea_disc <- run_gsea(t1, "Table S7A", "TableS7A_senescence_GSEA.csv")

t4 <- read.csv(tab("TableS4_GSE104782_paired_severity_all_genes.csv"), check.names = FALSE)
gsea_782 <- run_gsea(t4, "Table S5A", "TableS5A_GSE104782_senescence_GSEA.csv")

## ---------------- 3. Table S12A ----------------
s12 <- read.csv(file.path(repo, "output", "GSE220243", "GSE220243_donor_scores.csv"),
                check.names = FALSE)
s12 <- s12[, setdiff(names(s12), c("donor_column", "condition_column")), drop = FALSE]
write.csv(s12, file.path(v2, "TableS12A_GSE220243_donor_scores.csv"), row.names = FALSE)
log_msg("  Table S12A columns now: ", paste(names(s12), collapse = ", "))

## ---------------- 4. Gene-set size provenance (new Table S7C) ----------------
universe <- read_syms(ref("background_universe_19473.txt"))
sen <- read_syms(ref("senmayo_125_human.txt"))
go  <- read_syms(ref("go_cellular_senescence_099.txt"))
prov <- data.frame(
  gene_set = c("SenMayo", "GO:0090398 cellular senescence"),
  n_reference = c(length(sen), length(go)),
  n_in_discovery_matrix = c(length(intersect(sen, t1$gene)), length(intersect(go, t1$gene))),
  n_in_severity_matrix = c(length(intersect(sen, t4$gene)), length(intersect(go, t4$gene))),
  n_in_protein_coding_universe = c(length(intersect(sen, universe)), length(intersect(go, universe))),
  stringsAsFactors = FALSE)
prov$n_genes_tested_severity_GSEA <- gsea_782$setSize[match(c("SenMayo", "GO_cellular_senescence"), gsea_782$ID)]
prov$note <- c(
  paste0("125-gene SenMayo source set; 93 genes in the discovery GSEA setSize; ",
         "n_in_severity_matrix (114) is present in the severity matrix, of which ",
         prov$n_genes_tested_severity_GSEA[1], " had finite Wald statistics and entered the severity GSEA (Table S5A setSize); ",
         "124 genes retained for the GWAS-locus ORA (pipeline TableS13_OA_GWAS_senescence_ORA.csv)."),
  paste0("99 annotated GO:0090398 genes; 76 in the discovery GSEA; ",
         "n_in_severity_matrix (76) is present in the severity matrix, of which ",
         prov$n_genes_tested_severity_GSEA[2], " had finite Wald statistics and entered the severity GSEA (Table S5A setSize); ",
         "83 retained for the GWAS-locus ORA (pipeline TableS13_OA_GWAS_senescence_ORA.csv)."))
write.csv(prov, file.path(v2, "TableS7C_gene_set_size_provenance.csv"), row.names = FALSE)
log_msg("  TableS7C: ", paste(apply(prov[, 1:5], 1, function(r) paste(r, collapse = "/")), collapse = " | "))

## ---------------- 5. copy the remaining tables unchanged ----------------
keep <- setdiff(list.files(v1, pattern = "^Table.*\\.csv$"),
                c("TableS1_FC_internal_disease_contrast.csv",
                  "TableS2_canonical_senescence_markers.csv",
                  "TableS7A_senescence_GSEA.csv",
                  "TableS5A_GSE104782_senescence_GSEA.csv",
                  "TableS12A_GSE220243_donor_scores.csv"))
for (f in keep) file.copy(file.path(v1, f), file.path(v2, f), overwrite = TRUE)
log_msg("  copied unchanged: ", length(keep), " tables")

## ---------------- 6. MR test-count cross-check (Figure 7B caption) ----------------
t5_path <- file.path(v1, "Table5_full_cis_MR_results.csv")
if (!file.exists(t5_path)) {
  log_msg("Legacy MR file not found in v1_dir (expected for RMD Open package without MR); skipping MR cross-check.")
  writeLines(log_lines, file.path(v2, "05_fix_log.txt"), useBytes = TRUE)
  quit(save = "no", status = 0)
}
t5 <- read.csv(t5_path, check.names = FALSE)
t5$tissue <- sub("^.*\\((.+)\\)$", "\\1", t5$exposure)
nom <- subset(t5, method == "Wald ratio" & pval < 0.05)
log_msg("  Table 5: ", nrow(t5), " cis-MR tests; ", nrow(nom), " nominal (p<0.05); ",
        length(unique(paste(nom$gene, nom$outcome))), " unique gene-outcome pairs; ",
        length(unique(nom$tissue)), " tissues involved")
log_msg("  Figure 7B caption must state ", nrow(nom), " tissue-specific single-instrument tests, ",
        "not 11, unless the figure also plots non-nominal tests.")

writeLines(log_lines, file.path(v2, "05_fix_log.txt"), useBytes = TRUE)
log_msg("DONE. Outputs in: ", v2)
