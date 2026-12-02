#!/usr/bin/env Rscript
## =====================================================================
## 02_ORA_GWAS_senescence.R
## Exploratory OA GWAS locus x senescence-gene-set over-representation
##
## Revision goals (post-review):
##   * GWAS enrichment and protein direction checks are exploratory only;
##     they do not establish senescence, causality or independent validation.
##   * Cross-cohort direction consistency is calculated from current pipeline
##     output; no fixed 241/271, 88.9% or other hard-coded result is retained.
##   * The doubly significant subset is explicitly conditional; its direction
##     agreement is not an overall replication rate.
##
## Modules
##   1. Boer et al. 2021 OA GWAS loci x SenMayo / GO:0090398 ORA
##      (one-sided Fisher exact test; BH across the two primary tests)
##   2. Conditional cross-cohort direction-consistency summary
##   3. Optional: MAGMA input generation (requires full summary statistics)
##   4. Optional: public OA proteomics direction check (requires CSV inputs)
##   5. Optional: summary figure (requires ggplot2)
##
## Data provenance (captured 2026-09-11):
##   - Boer et al. 2021 Cell (PMID 34450027): 103 independent lead SNPs;
##     gene mapping from GWAS Catalog / Ensembl genomic context.
##   - SenMayo 125 genes: Saul et al. Nat Commun 2022.
##   - GO:0090398 cellular senescence: QuickGO human annotations,
##     NOT-qualified annotations excluded.
##   - Background: Ensembl BioMart protein-coding genes with an HGNC symbol.
##
## Usage:  Rscript scripts/02_ORA_GWAS_senescence.R
## Output: output/tables/TableS13_*.csv, TableS14_*.csv, TableS15_*.csv,
##         output/figures/FigS10_*.pdf (optional), output/logs/*.log
## =====================================================================

## Prefer scripts/R/00_utils.R and retain scripts/00_utils.R as a
## compatibility path.
find_utils <- function() {
  source_file <- NA_character_
  for (fr in rev(sys.frames())) {
    candidate <- tryCatch(fr[["ofile"]], error = function(e) NULL)
    if (!is.null(candidate) && length(candidate) > 0L &&
        !is.na(candidate[1]) && nzchar(candidate[1])) {
      source_file <- as.character(candidate[1])
      break
    }
  }
  script_dir <- if (!is.na(source_file)) {
    tryCatch(dirname(normalizePath(source_file, mustWork = FALSE)),
             error = function(e) NA_character_)
  } else NA_character_
  starts <- c(script_dir, getwd(),
              tryCatch(normalizePath("../", mustWork = FALSE), error = function(e) NA_character_),
              tryCatch(normalizePath("../..", mustWork = FALSE), error = function(e) NA_character_))
  starts <- starts[!is.na(starts) & nzchar(starts)]
  for (s in unique(starts)) {
    p <- tryCatch(normalizePath(s, mustWork = FALSE), error = function(e) NA_character_)
    if (is.na(p) || !nzchar(p)) next
    repeat {
      for (d in c(p, file.path(p, "R"),
                  file.path(p, "scripts", "R"), file.path(p, "scripts"))) {
        f <- file.path(d, "00_utils.R")
        if (file.exists(f)) return(normalizePath(f, mustWork = FALSE))
      }
      parent <- dirname(p)
      if (identical(parent, p)) break
      p <- parent
    }
  }
  stop("Could not locate 00_utils.R near the sourced script. ",
       "Keep 00_utils.R in the same scripts directory, scripts/R/, or scripts/.")
}
source(find_utils())
root <- repo_root()

for (dd in c("output/tables", "output/figures", "output/logs"))
  dir.create(file.path(root, dd), showWarnings = FALSE, recursive = TRUE)
log_file <- file.path(root, "output", "logs",
                      sprintf("run_all12_%s.log", format(Sys.time(), "%Y%m%d_%H%M%S")))
log_msg <- make_logger(log_file)
log_msg("========== 02_ORA_GWAS_senescence.R (v8.0): start ==========")

## ---------------- 1. Reference data ----------------
refs <- load_ref_gene_sets(root)
senmayo       <- refs$senmayo
go_senescence <- refs$go_sen
locus_genes_pc  <- refs$locus_pc
universe        <- refs$universe
boer_map <- read.delim(file.path(root, "data", "ref", "boer2021_oa_loci_map.tsv"),
                       sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                       quote = "", comment.char = "")
log_msg("Boer 2021 lead-SNP mapping table:", nrow(boer_map), "rows;",
        "SenMayo:", length(senmayo), "genes; GO:0090398:", length(go_senescence),
        "genes; background:", length(universe), "genes")

## ---------------- 2. Exploratory ORA ----------------
res_main <- rbind(
  ora_test(senmayo,       locus_genes_pc, universe, "SenMayo x ALL OA loci (Boer 2021)"),
  ora_test(go_senescence, locus_genes_pc, universe, "GO:0090398 cellular senescence x ALL OA loci")
)
res_main$P_adj_BH <- signif(p.adjust(res_main$P, method = "BH"), 4)
res_main$interpretation <- "exploratory_locus_gene_set_enrichment_not_causal_or_senescence_proof"

per_trait <- do.call(rbind, lapply(c("Knee osteoarthritis", "Osteoarthritis (hip)"), function(tr) {
  gns <- unique(unlist(strsplit(boer_map$mapped_genes[boer_map$trait == tr], ",")))
  gns <- gns[nzchar(gns)]
  ora_test(senmayo, gns, universe, paste0("SenMayo x ", tr, " loci"))
}))
per_trait$P_adj_BH <- NA
per_trait$interpretation <- "trait_stratified_descriptive_no_separate_confirmation_claim"

res_all <- rbind(res_main, per_trait)
print(res_all)
write.csv(res_all,
          file.path(root, "output", "tables", "TableS13_OA_GWAS_senescence_ORA.csv"),
          row.names = FALSE)
write.csv(boer_map,
          file.path(root, "output", "tables", "TableS14_Boer2021_locus_gene_mapping.csv"),
          row.names = FALSE)
log_msg("Exploratory ORA done -> TableS13; no causal or bona fide senescence claim")

## ---------------- 3. Current conditional direction consistency ----------------
## This subset is conditioned on significance in both comparisons.  The
## binomial null addresses sign agreement within that subset only; it is not
## an unbiased genome-wide replication test and not an OA validation rate.
rep_path <- file.path(root, "output", "tables",
                      "Table4_cross_validation_significant_in_both.csv")
if (file.exists(rep_path)) {
  rep_dat <- read.csv(rep_path, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("gene", "sc_lfc", "lfc_104782", "direction_consistent")
  if (!all(required %in% colnames(rep_dat))) {
    log_msg("Direction-consistency summary skipped: missing columns in ", basename(rep_path))
  } else {
    keep <- !is.na(rep_dat$direction_consistent)
    concordant <- sum(rep_dat$direction_consistent[keep])
    total <- sum(keep)
    if (total > 0L) {
      bt_two <- binom.test(concordant, total, p = 0.5, alternative = "two.sided")
      bt_greater <- binom.test(concordant, total, p = 0.5, alternative = "greater")
      rep_out <- data.frame(
        analysis = "conditional_direction_consistency_among_genes_significant_in_both",
        concordant = concordant, total = total,
        pct = 100 * concordant / total,
        binomial_two_sided_P = bt_two$p.value,
        binomial_greater_P = bt_greater$p.value,
        CI95_low = bt_two$conf.int[1], CI95_high = bt_two$conf.int[2],
        interpretation = paste("Conditional on double significance; not an overall replication rate,",
                               "independent OA validation, or evidence of bona fide senescence"),
        source_file = basename(rep_path), stringsAsFactors = FALSE)
      print(rep_out)
      write.csv(rep_out,
                file.path(root, "output", "tables", "TableS15_conditional_direction_consistency.csv"),
                row.names = FALSE)
      log_msg("Conditional direction consistency regenerated: ", concordant, "/", total,
              " (", round(100 * concordant / total, 1), "%)")
    } else {
      log_msg("Direction-consistency summary skipped: no non-missing direction calls")
    }
  }
} else {
  log_msg("Direction-consistency summary skipped: run 01_pipeline_main.R first; expected ",
          rep_path)
}

## ---------------- 4. Optional: MAGMA input generation ----------------
## Boer 2021 deposited only top associations in GWAS Catalog.  Full summary
## statistics must be downloaded separately; absent files are skipped.
magma_path <- file.path(root, "data", "GO_knee_OA.gz")
if (file.exists(magma_path)) {
  if (!requireNamespace("data.table", quietly = TRUE))
    stop("Module 4 (MAGMA input) requires the data.table package.")
  ss <- data.table::fread(magma_path)
  magma_snps <- data.frame(SNP = ss$rsid, P = ss$p_value, N = ss$n)
  dir.create(file.path(root, "output", "magma"), showWarnings = FALSE, recursive = TRUE)
  write.table(magma_snps, file.path(root, "output", "magma", "boer.snps.txt"),
              row.names = FALSE, quote = FALSE)
  if (requireNamespace("biomaRt", quietly = TRUE)) {
    bm <- biomaRt::useMart("ensembl", dataset = "hsapiens_gene_ensembl")
    gloc <- biomaRt::getBM(c("hgnc_symbol", "chromosome_name", "start_position", "end_position"),
                           "hgnc_symbol", universe, bm)
    write.table(gloc, file.path(root, "output", "magma", "gene_loc.txt"),
                row.names = FALSE, quote = FALSE, sep = "\t")
  }
  set_file <- c(paste("SENMAYO", paste(senmayo, collapse = " ")),
                paste("GO_CELLSEN", paste(go_senescence, collapse = " ")))
  writeLines(set_file, file.path(root, "output", "magma", "senescence_sets.txt"))
  log_msg("MAGMA input files written under output/magma/ (exploratory)")
} else {
  log_msg("data/GO_knee_OA.gz not found -> MAGMA module skipped")
}

## ---------------- 5. Optional: exploratory protein direction check ----------------
## Required: data/oa_proteomics_de.csv with gene, log2FC and optional padj.
## Discovery directions are read from current Table1 rather than assumed.
prot_path <- file.path(root, "data", "oa_proteomics_de.csv")
discovery_path <- file.path(root, "output", "tables", "Table1_scRNA_disease_all_genes.csv")
if (file.exists(prot_path) && file.exists(discovery_path)) {
  prot <- read.csv(prot_path, stringsAsFactors = FALSE)
  discovery <- read.csv(discovery_path, stringsAsFactors = FALSE)
  if (all(c("gene", "log2FC") %in% colnames(prot)) &&
      all(c("gene", "log2FoldChange") %in% colnames(discovery))) {
    chk <- merge(prot, discovery[, c("gene", "log2FoldChange")], by = "gene", all.x = TRUE)
    names(chk)[names(chk) == "log2FoldChange"] <- "discovery_log2FC"
    chk$direction_consistent_with_discovery <-
      sign(chk$log2FC) == sign(chk$discovery_log2FC)
    chk$interpretation <- "exploratory_cross_omic_direction_check_not_independent_validation"
    print(chk)
    write.csv(chk,
              file.path(root, "output", "tables", "TableS16_proteomics_direction.csv"),
              row.names = FALSE)
    log_msg("Exploratory proteomics direction check written; no validation claim")
  } else {
    log_msg("Proteomics check skipped: required gene/log2FC or discovery columns absent")
  }
} else {
  log_msg("Proteomics check skipped (requires both proteomics CSV and current discovery Table1)")
}

## ---------------- 6. Optional: summary figure ----------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  pd <- res_main
  pd$neglog10P <- -log10(pd$P)
  pd$comparison <- factor(pd$comparison, levels = pd$comparison)
  g <- ggplot(pd, aes(comparison, OR)) +
    geom_col(fill = c("#B2182B", "#2166AC"), width = 0.6) +
    geom_hline(yintercept = 1, linetype = 2) +
    geom_text(aes(label = sprintf("OR=%.2f\nP=%.3g\noverlap %d/%d",
                                  OR, P, overlap, set_size)),
              vjust = -0.3, size = 3.2) +
    coord_cartesian(ylim = c(0, max(pd$OR) * 1.5)) +
    labs(x = NULL, y = "Odds ratio (one-sided Fisher)",
         title = "Exploratory senescence-set enrichment among OA GWAS loci") +
    theme_bw(base_size = 11)
  ggsave(file.path(root, "output", "figures", "FigS10_GWAS_senescence_ORA.pdf"),
         g, width = 5.5, height = 4)
  log_msg("FigS10 written to output/figures/")
} else {
  log_msg("ggplot2 not available -> summary figure skipped")
}

log_msg("========== 02_ORA_GWAS_senescence.R: done ==========")
