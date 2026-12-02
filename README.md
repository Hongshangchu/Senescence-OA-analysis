# Senescence-associated transcriptional programs in osteoarthritic cartilage

Analysis code accompanying:

> **Senescence-associated transcriptional programs in osteoarthritic
> cartilage: a single-cell and bulk re-analysis with explicit
> cross-cohort and genetic assessment** (submitted to *Biology Direct*,
> 2026)

The repository holds the complete, re-runnable analysis: the discovery
single-cell and bulk pipeline, the OA GWAS-locus over-representation
analysis, the independent GSE220243 validation, and two maintenance
scripts (MR/coloc recovery and submission-table regeneration).

## Scripts

| Script | Analysis | Main outputs |
| --- | --- | --- |
| `scripts/00_utils.R` | Shared helpers: logger, `save_fig` (PDF + 600-dpi LZW TIFF), `dl_with_retry`, `load_senmayo`, ORA helpers, repo-root detection | — (sourced by all scripts) |
| `scripts/01_pipeline_main.R` | Full discovery pipeline, modules 1–15: GEO setup, sample metadata, Harmony integration, pseudobulk DESeq2 with apeglm shrinkage, bulk age × disease interaction (GSE114007), paired severity analysis (GSE104782), GO/GSEA and expression-matched null, donor-level SenMayo scoring, cis-MR (TwoSampleMR), CellChat communication, Monocle3 pseudotime, coloc | `output/tables/*.csv`, `output/figures/*.{pdf,tiff}`, `output/*.RData` |
| `scripts/02_ORA_GWAS_senescence.R` | SenMayo / GO:0090398 over-representation among Boer 2021 OA GWAS loci; conditional cross-cohort direction consistency; optional MAGMA input and proteomics direction check | `output/tables/TableS13–S16_*.csv`, optional summary figure |
| `scripts/03_validation_GSE220243.R` | Independent-cohort validation: donor-level SenMayo contrast (primary) plus cluster- and cell-level descriptive analyses | `output/GSE220243/*.csv`, validation figures |
| `scripts/04_recovery_MR_coloc.R` | Standalone re-run of the MR and coloc modules from a completed run, without repeating the whole pipeline (use after fixing the OpenGWAS JWT) | Table 5 / Table 6 CSVs, MR forest figures, coloc table |
| `scripts/05_regenerate_submission_tables.R` | Rebuilds the five defective submission tables from existing pipeline outputs and copies the rest unchanged | `Submission_Tables_BiologyDirect_v2/` + `05_fix_log.txt` |

`05_regenerate_submission_tables.R` documents each fix in its header:
the inverted shrunken-log2FC direction in Tables S1/S2, the empty
Table S7A and Table S5A (clusterProfiler `pvalueCutoff` dropping
non-significant rows), the two provenance columns removed from Table S12A,
and the new Table S7C that makes gene-set size provenance explicit.

## Repository layout

```
Senescence-OA-analysis/
├── scripts/
│   ├── 00_utils.R                      # shared helpers
│   ├── 01_pipeline_main.R              # full discovery pipeline (v8.1)
│   ├── 02_ORA_GWAS_senescence.R        # GWAS-locus ORA + direction consistency
│   ├── 03_validation_GSE220243.R       # independent-cohort validation
│   ├── 04_recovery_MR_coloc.R          # MR + coloc recovery
│   └── 05_regenerate_submission_tables.R
├── data/
│   ├── README.md                       # input specifications
│   ├── ref/                            # committed reference gene sets
│   └── GSE169454*/ GSE114007*/ GSE104782*/ GSE220243*/   # user-downloaded (gitignored)
├── output/                             # tables + figures + logs (gitignored)
└── .gitignore
```

## Requirements

**Script 01** (the heavy one):

- R >= 4.2 with the cairo backend for TIFF output.
- Bioconductor: `GEOquery`, `DESeq2`, `apeglm`, `limma`, `ComplexHeatmap`,
  `clusterProfiler`, `org.Hs.eg.db`, `Biobase`, `monocle3`, `CellChat`
  (1.6.1), `coloc` (5.x), `TxDb.Hsapiens.UCSC.hg38.knownGene`.
- CRAN: `Seurat` (v5), `harmony`, `tidyverse`, `data.table`, `readxl`,
  `patchwork`, `EnhancedVolcano`, `enrichplot`, `pROC`, `TwoSampleMR`,
  `MRInstruments`, `ieugwasr`.
- OpenGWAS JWT: set `OPENGWAS_JWT` in `~/.Renviron` (MR clumping);
  never commit the token.

**Script 02**: base R only (optional `ggplot2` for the summary figure).
**Script 03**: `Seurat` (v5 recommended), optional `harmony`, `ggplot2`.
**Scripts 04–05**: `tidyverse`, plus `TwoSampleMR`/`ieugwasr`/`coloc`
(04) and `clusterProfiler` (05).

## Quick start

```sh
# 0) helpers are sourced automatically; run from the repo root

# 1) Full discovery pipeline (needs GEO downloads; see data/README.md)
Rscript scripts/01_pipeline_main.R

# 2) GWAS-locus ORA and direction consistency (no external data)
Rscript scripts/02_ORA_GWAS_senescence.R

# 3) Independent-cohort validation (download GSE220243 first)
Rscript scripts/03_validation_GSE220243.R

# 4) Re-run MR / coloc only, after fixing the JWT (needs output/key_results.RData)
Rscript scripts/04_recovery_MR_coloc.R

# 5) Rebuild the submission tables (paths to the v1 and v2 table folders)
Rscript scripts/05_regenerate_submission_tables.R <v1_dir> <v2_dir>
```

Outputs carry a timestamped log under `output/logs/`. The pipeline fixes
`set.seed(123)` and, where relevant, donor × subtype-balanced sampling
seeds, so reruns on the same inputs reproduce the reported numbers.

## Reference data (`data/ref/`, committed)

| Set | Source | Size |
| --- | --- | --- |
| SenMayo | Saul et al., *Nat Commun* 2022 (human) | 125 |
| GO:0090398 cellular senescence | QuickGO, human, NOT-qualified annotations excluded | 99 |
| Boer 2021 OA GWAS lead-locus genes (all / protein-coding) | Boer et al., *Cell* 2021 (103 lead SNPs); mapping by GWAS Catalog / Ensembl genomic context | 659 / 298 |
| ORA background | Ensembl BioMart protein-coding genes with an HGNC symbol | 19,473 |

Note that the sizes used inside a given test are smaller than the
reference lists: sets are intersected with the analysis universe before
testing (e.g. SenMayo contributes 93 genes to the discovery GSEA and 113
to the GSE104782 severity GSEA; GO:0090398 contributes 76 and 74). These
universe sizes are reported in Table S7C and in the Methods.

## Two different SenMayo analyses — do not conflate them

- **GSEA of the ranked disease transcriptome** (module 8; Table S7A,
  manuscript Figure 3A): the headline signal — **NES = 2.61,
  BH-adjusted P = 4.7 × 10⁻¹²**, 34 leading-edge genes.
- **ORA of Boer 2021 OA GWAS loci** (script 02; Table S13): a supporting,
  weak analysis. Against the 298 protein-coding locus genes, SenMayo
  overlaps 2/124 genes (OR ≈ 1.06, one-sided Fisher P = 0.57, BH-adjusted
  P = 0.57); GO:0090398 overlaps 4/83 (OR ≈ 3.29, P = 0.039, BH-adjusted
  P = 0.077). Neither survives correction, which is consistent with the
  manuscript's claim that aging–OA linkage operates at the level of
  convergent programs rather than gene-level overlap.

## Validation cohort (GSE220243)

GSE220243 is an independent human single-cell cohort (Kim Y, Jung G, Han S,
*Cartilage* 2026, doi:10.1177/19476035261481078). It contains 12 cartilage
samples (`CartNorm1`–`CartNorm6`, `CartOA1`–`CartOA6`) plus meniscus
samples (`Men*`, not used). The validation loads 79,225 cells and retains
76,162 after QC, then clusters the cohort independently rather than
projecting the discovery annotations.

Because the public object may not carry the authors' cell-type labels, the
script runs annotation-free tests that mirror the discovery hypothesis:

- **primary (donor-level):** mean SenMayo per donor, OA versus normal —
  median 0.0480 versus 0.0556, exact two-sided Wilcoxon P = 0.485, AUC
  0.361 (bootstrap CI 0.083–0.722). The primary test is **null**, and
  directionally opposite to the discovery cohort;
- **descriptive (cluster-level):** Spearman correlation between cluster
  mean SenMayo and FC-module (`COL1A1`, `COL1A2`) / EffC-module
  (`ADAMTS5`, `CASP3`) scores — both rho = −0.042 (P = 0.919, n = 10
  clusters). The two modules are not interchangeable (rho between them
  0.576), so the identical coefficient is an arithmetical consequence of
  ten rank positions, not a duplicated record;
- **descriptive (cell-level):** one-sided Wilcoxon enrichment of SenMayo in
  top-tertile FC-like (median ratio 1.09, P = 2.0 × 10⁻³²) and EffC-like
  (1.05, 5.8 × 10⁻¹³) cells. Cells are not independent within a donor, so
  these are reported as descriptive only and do not override the donor-level
  result.

If cell-type labels are present in the object, label-based tests and the
donor-level contrast are also run; when the object lacks a condition
column but sample names encode disease (`CartNorm*` / `CartOA*`), the
script derives the condition automatically, giving 6 versus 6 donors.

## Figure and table file names

Output files keep the pipeline's internal numbering, which does **not**
match the manuscript one-to-one:

- figures are written as `Fig1…Fig10` and `FigS0…FigS13`; the submission's
  main Figures 1–7 and supplementary Figures S1–S13 were assembled from
  these files (e.g. the two CellChat overview panels come from
  `Fig9a_CC_overview` and `Fig9b_CC_ranknet`);
- tables are written with their analysis names (`Table1_*`,
  `TableS4b_*`, `TableS9_CC_Normal.csv`, …) and were renumbered into the
  submission's Table 1–6 and Table S1–S15 when the supplementary workbook
  was assembled. `05_regenerate_submission_tables.R` shows the mapping for
  the rebuilt tables.

Gene-set sizes, P values and effect sizes quoted in the manuscript are the
values printed in the corresponding `output/tables` file; if the pipeline
is rerun with different inputs or sampling, the tables, figures and text
must be updated together.

## Notes

- The MAGMA module (script 02, module 3) requires genome-wide summary
  statistics that Boer 2021 did not deposit in the GWAS Catalog; download
  instructions are in the script header and `data/README.md`.
- `05_regenerate_submission_tables.R` takes the source and destination
  table folders as arguments; its built-in defaults point at the local
  author workspace and will not exist on another machine, so pass the
  paths explicitly or edit the two default assignments.
- Keep `data/ref/` untouched for reproducibility.

## License

All rights reserved. Contact the corresponding author for reuse.
