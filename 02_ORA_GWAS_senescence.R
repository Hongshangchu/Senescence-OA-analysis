#!/usr/bin/env Rscript
## =====================================================================
## 02_ORA_GWAS_senescence.R
## OA GWAS loci x senescence gene-set over-representation analysis
##
## Refactored, GitHub-ready version of run_all12_GWAS_senescence_ora.R (supplementary Table S13-S16)
## (pre-submission supplementary analysis accompanying the manuscript
## "Single-cell and bulk transcriptomics reveal convergent senescence-
##  associated remodeling in osteoarthritic cartilage").
##
## Modules
##   1. Boer et al. 2021 OA GWAS loci x SenMayo / GO:0090398 ORA
##      (one-sided Fisher exact test; BH across the two primary tests)
##   2. 88.9% cross-cohort direction-consistency check (Fisher + binomial)
##   3. Optional: MAGMA input generation (requires full summary statistics
##      downloaded by the user; skipped automatically if absent)
##   4. Optional: public OA proteomics direction check (requires a CSV)
##   5. Optional: summary figure (requires ggplot2)
##
## Data provenance (captured 2026-09-11; all reference data now shipped
## under data/ref/ instead of being embedded in the script):
##   - Boer et al. 2021 Cell (PMID 34450027): GWAS Catalog 34 studies
##     (GCST90034520-GCST90034533 / GCST90061021-GCST90061040),
##     103 independent lead SNPs; gene mapping from GWAS Catalog /
##     Ensembl genomic context (gene body overlap or nearest gene within
##     +/-50 kb; rs34560402 had no gene within +/-50 kb).
##   - SenMayo 125 genes: Saul et al. Nat Commun 2022 (41467_2022_32552_MOESM4)
##   - GO:0090398 cellular senescence: QuickGO human annotations (99 genes,
##     NOT-qualified annotations excluded)
##   - Background: Ensembl BioMart protein-coding genes with an HGNC symbol
##     (n = 19,473)
##
## Usage:  Rscript scripts/02_ORA_GWAS_senescence.R
##         (base R only; optional ggplot2 for the figure)
## Output: output/tables/TableS13_*.csv, TableS14_*.csv, TableS15_*.csv,
##         output/figures/FigS10_*.pdf (optional), output/logs/*.log
## =====================================================================

root <- normalizePath("../")   # repository root when run from scripts/
if (!file.exists(file.path(root, "data", "ref"))) root <- getwd()
source(file.path(root, "scripts", "00_utils.R"))
root <- repo_root()

for (dd in c("output/tables", "output/figures", "output/logs"))
  dir.create(file.path(root, dd), showWarnings = FALSE, recursive = TRUE)
log_file <- file.path(root, "output", "logs",
                      sprintf("run_all12_%s.log", format(Sys.time(), "%Y%m%d_%H%M%S")))
log_msg <- make_logger(log_file)
log_msg("========== 02_ORA_GWAS_senescence.R: start ==========")

## ---------------- 1. Reference data ----------------
refs <- load_ref_gene_sets(root)
senmayo       <- refs$senmayo
go_senescence <- refs$go_sen
locus_genes_all <- refs$locus_all
locus_genes_pc  <- refs$locus_pc
universe        <- refs$universe
boer_map <- read.delim(file.path(root, "data", "ref", "boer2021_oa_loci_map.tsv"),
                       sep = "\t", header = TRUE, stringsAsFactors = FALSE,
                       quote = "", comment.char = "")
log_msg("Boer 2021 lead-SNP mapping table:", nrow(boer_map), "rows;",
        "SenMayo:", length(senmayo), "genes; GO:0090398:", length(go_senescence),
        "genes; background:", length(universe), "genes")

## ---------------- 2. ORA (one-sided Fisher exact test) ----------------
res_main <- rbind(
  ora_test(senmayo,       locus_genes_pc, universe, "SenMayo x ALL OA loci (Boer 2021)"),
  ora_test(go_senescence, locus_genes_pc, universe, "GO:0090398 cellular senescence x ALL OA loci")
)
## BH correction across the two primary tests only
res_main$P_adj_BH <- signif(p.adjust(res_main$P, method = "BH"), 4)

## Trait-stratified tests (descriptive; excluded from the primary correction)
per_trait <- do.call(rbind, lapply(c("Knee osteoarthritis", "Osteoarthritis (hip)"), function(tr) {
  gns <- unique(unlist(strsplit(boer_map$mapped_genes[boer_map$trait == tr], ",")))
  gns <- gns[nzchar(gns)]
  ora_test(senmayo, gns, universe, paste0("SenMayo x ", tr, " loci"))
}))
per_trait$P_adj_BH <- NA

res_all <- rbind(res_main, per_trait)
print(res_all)
write.csv(res_all,
          file.path(root, "output", "tables", "TableS13_OA_GWAS_senescence_ORA.csv"),
          row.names = FALSE)
write.csv(boer_map,
          file.path(root, "output", "tables", "TableS14_Boer2021_locus_gene_mapping.csv"),
          row.names = FALSE)
log_msg("ORA done -> TableS13 | SenMayo overlap:", res_main$overlap[1], "/",
        res_main$set_size[1], "OR:", res_main$OR[1], "P:", res_main$P[1],
        "| GO-senescence overlap:", res_main$overlap[2], "/", res_main$set_size[2],
        "OR:", res_main$OR[2], "P:", res_main$P[2], "BH:", res_main$P_adj_BH[2])

## ---------------- 3. 88.9% direction consistency (reviewer response) ----------------
## Of 271 genes significant in both the GSE169454 disease contrast and the
## GSE104782 severity contrast, 241 changed in the same direction.
## Null hypothesis: 50% chance agreement.
ft_rep <- fisher.test(matrix(c(241, 30, 135, 136), nrow = 2), alternative = "greater")
bt_rep <- binom.test(241, 271, p = 0.5, alternative = "greater")
rep_out <- data.frame(test = c("Fisher exact (vs 50% expectation)",
                               "Binomial (vs p = 0.5)"),
                      concordant = 241, total = 271, pct = 88.9,
                      P = signif(c(ft_rep$p.value, bt_rep$p.value), 4))
print(rep_out)
write.csv(rep_out,
          file.path(root, "output", "tables", "TableS15_replication_direction_fisher.csv"),
          row.names = FALSE)
log_msg("Direction consistency: 241/271 (88.9%); Fisher P:",
        signif(ft_rep$p.value, 3), "; binomial P:", signif(bt_rep$p.value, 3))

## ---------------- 4. Optional: MAGMA input generation ----------------
## Boer 2021 deposited only top associations in GWAS Catalog
## (fullPvalueSet = FALSE), so genome-wide summary statistics must be
## downloaded separately from the Genetics of Osteoarthritis Consortium:
##   https://msk.hugeamp.org/downloads.html
## Place the file (e.g. GO_knee_OA.gz) under data/ and this module will
## run automatically; otherwise it is skipped.
magma_path <- file.path(root, "data", "GO_knee_OA.gz")
if (file.exists(magma_path)) {
  if (!requireNamespace("data.table", quietly = TRUE))
    stop("Module 4 (MAGMA input) requires the data.table package.")
  ss <- data.table::fread(magma_path)
  magma_snps <- data.frame(SNP = ss$rsid, P = ss$p_value, N = ss$n) # adjust column names if needed
  dir.create(file.path(root, "output", "magma"), showWarnings = FALSE, recursive = TRUE)
  write.table(magma_snps, file.path(root, "output", "magma", "boer.snps.txt"),
              row.names = FALSE, quote = FALSE)
  ## Gene coordinates (requires biomaRt)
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
  log_msg("MAGMA input files written under output/magma/")
} else {
  log_msg("data/GO_knee_OA.gz not found -> MAGMA module skipped",
          "(see script header for download instructions)")
}

## ---------------- 5. Optional: public OA proteomics direction check ----------------
## Provide data/oa_proteomics_de.csv with columns (gene, log2FC, padj)
## to check protein-level direction consistency for MMP13 / SPP1 / IL6.
prot_path <- file.path(root, "data", "oa_proteomics_de.csv")
if (file.exists(prot_path)) {
  prot <- read.csv(prot_path, stringsAsFactors = FALSE)
  key  <- intersect(c("MMP13", "SPP1", "IL6"), prot$gene)
  chk  <- prot[match(key, prot$gene), ]
  chk$direction_consistent_with_scRNA <- chk$log2FC > 0   ## all three are up in scRNA
  print(chk)
  write.csv(chk,
            file.path(root, "output", "tables", "TableS16_proteomics_direction.csv"),
            row.names = FALSE)
  log_msg("Proteomics direction check:", sum(chk$direction_consistent_with_scRNA), "/",
          nrow(chk), "consistent")
} else {
  log_msg("data/oa_proteomics_de.csv not found -> proteomics check skipped (optional)")
}

## ---------------- 6. Optional: summary figure (ggplot2) ----------------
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
         title = "Senescence gene sets among Boer 2021 OA GWAS loci") +
    theme_bw(base_size = 11)
  ggsave(file.path(root, "output", "figures", "FigS10_GWAS_senescence_ORA.pdf"),
         g, width = 5.5, height = 4)
  log_msg("FigS10 written to output/figures/")
} else {
  log_msg("ggplot2 not available -> summary figure skipped (optional)")
}

log_msg("========== 02_ORA_GWAS_senescence.R: done ==========")
