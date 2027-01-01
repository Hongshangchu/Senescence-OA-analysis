# Senescence-associated transcriptional programs in osteoarthritic cartilage — analysis code

Analysis code accompanying the manuscript:

> **Senescence-associated transcriptional programs in osteoarthritic cartilage: a single-cell and bulk re-analysis with explicit cross-cohort and genetic assessment**

This repository contains the re-runnable analysis pipeline and committed reference gene sets for the public datasets re-analysed in the manuscript. All statistical inference for senescence comparisons is performed at the donor/sample level; cell-level summaries are explicitly labelled descriptive.

> **Provenance note for reviewers:** internal R script output names (for example `Fig1`–`Fig10` or `TableS...`) come from pipeline versions and do not match the submitted manuscript's display numbering one-to-one. The exact mapping to the **submitted manuscript's** main and supplementary figures and tables is given below. Historical maintenance scripts retained in the repository include code from earlier exploratory drafts (including Mendelian randomisation / colocalisation modules and earlier table-renumbering layouts). **No MR or colocalisation results are part of the present manuscript.** Genetic analyses in the manuscript are limited to exploratory over-representation of senescence gene sets among published OA GWAS locus genes.

## Cohorts and public datasets

| GEO accession / resource | Original source | Content used in this study |
| --- | --- | --- |
| **GSE169454** (scRNA-seq, discovery) | Fu W, et al. *Ann Rheum Dis* 2021;80:1615–27. doi:10.1136/annrheumdis-2021-220000 | 56,416 chondrocytes from 7 donors (3 normal allograft, 4 KOA) after QC, clustering and removal of one low-quality cluster |
| **GSE114007** (bulk RNA-seq) | Fisch KM, et al. *Osteoarthritis Cartilage* 2018;26:1531–8. doi:10.1016/j.joca.2018.07.012 | 38 cartilage samples (18 normal, 20 KOA) with per-sample ages and sex, across platforms GPL11154 and GPL18573 |
| **GSE104782** (scRNA-seq, severity-graded) | Ji Q, et al. *Ann Rheum Dis* 2019;78:100–10. doi:10.1136/annrheumdis-2017-212863 | 1,464 annotated cells from 10 OA patients; 676 cells retained after QC; patient-paired mild (S≤1) versus severe (S≥3) pseudobulk contrasts |
| **GSE220243** (scRNA-seq, independent validation) | **Swahn H, et al.** *Ann Rheum Dis* 2023;82:403–15. doi:10.1136/ard-2022-223227 (PubMed ID 36564153) | The cartilage subset of this series (26 samples in the full series including meniscus): 12 cartilage samples (`CartNorm1`–`CartNorm6`, 6 normal; `CartOA1`–`CartOA6`, 6 OA). 79,225 cells loaded and 76,162 retained after QC |
| OA GWAS loci | Boer CG, et al. *Cell* 2021;184:4784–818.e17. doi:10.1016/j.cell.2021.07.038 | 103 independent lead SNPs, mapped by GWAS Catalog/Ensembl genomic context to 298 protein-coding locus genes against a 19,473-gene protein-coding background |

*Note on attribution:* GSE220243 originates from **Swahn et al. 2023**. A later independent study (Kim Y, Jung G, Han S, *Cartilage* 2026, doi:10.1177/19476035261481078, discussed in the manuscript's Introduction) re-analysed a processed subset of GSE220243 (11 samples, 72,616 chondrocytes); our validation analysis re-processes GSE220243 independently from the 12 cartilage sample libraries.

## Repository layout and scripts

```
├── scripts/
│   ├── 00_utils.R                       # shared helpers, gene-set loaders, ORA helpers
│   ├── 01_pipeline_main.R               # discovery scRNA-seq, pseudobulk DESeq2, bulk limma, severity model,
│   │                                    # GO/GSEA/expression-matched null, SenMayo scoring, CellChat, Monocle3
│   ├── 02_ORA_GWAS_senescence.R         # GWAS-locus ORA and cross-cohort direction consistency (base R)
│   ├── 03_validation_GSE220243.R        # independent-cohort validation on GSE220243 cartilage libraries
│   ├── 04_recovery_MR_coloc.R           # LEGACY exploratory script (MR/coloc); NOT part of the submitted manuscript
│   └── 05_regenerate_submission_tables.R# LEGACY table-maintenance script from an earlier table layout; see note below
├── data/
│   ├── README.md                        # input download specifications (GEO files are gitignored)
│   └── ref/                             # committed reference gene sets and Boer 2021 locus mappings
└── README.md
```

Notes on scripts 01, 04 and 05:
- `01_pipeline_main.R` also contains legacy `cis-MR` (`TwoSampleMR`) and `coloc` code blocks from an earlier exploratory draft. Those blocks are **not used for any figure or table in the submitted manuscript**. Reproducing the manuscript's figures and tables does not require an OpenGWAS token.
- `05_regenerate_submission_tables.R` and `04_recovery_MR_coloc.R` were maintenance utilities for an earlier draft layout (which had different main-table and main-figure counts and MR outputs). They are kept only for archival provenance and are **not needed** to regenerate the analysis results. For path arguments in any script, always pass your own local input/output directories explicitly rather than relying on built-in default paths.

## Reference data (`data/ref/`, committed)

| Gene set / resource | Source | Reference size | Sizes entering specific tests |
| --- | --- | --- | --- |
| SenMayo (human) | Saul et al., *Nat Commun* 2022 | 125 | 93 discovery GSEA; 114 in severity matrix / 113 with finite Wald statistics in severity GSEA; 124 in GWAS-locus ORA |
| GO:0090398 cellular senescence | QuickGO human annotations, NOT-qualified terms excluded | 99 | 76 discovery GSEA; 76 in severity matrix / 74 with finite Wald statistics in severity GSEA; 83 in GWAS-locus ORA |
| Boer 2021 locus–gene mappings | 103 lead SNPs mapped by GWAS Catalog/Ensembl context | 659 context-mapped symbols overall → 298 protein-coding genes in the 19,473-gene background | 298 locus genes (Table S13 lists all context-mapped symbols per SNP) |

Exact per-analysis gene-set counts are reported in Table S7C.

## Mapping of script outputs to the submitted figures and tables

### Main display items (5 figures + 3 concise summary tables)

- **Main Figures 1–5**: supplied as separate TIFF files with legends at the end of the manuscript.
  - Figure 1: single-cell atlas and per-donor subtype composition (pipeline cluster/proportion plots).
  - Figure 2: pseudobulk disease volcano, top-six DEG pseudobulk VST expression and top-40 DEG heatmap.
  - Figure 3: SenMayo GSEA curve (Table S7A) and donor-level SenMayo scores (Table S8A/S8B).
  - Figure 4: cross-cohort shrunken log2FC concordance for the 220 doubly significant genes (Table S18A) and all 13,552 finite-estimate common genes (Table S18B).
  - Figure 5: expression-versus-age trends for the first six exploratory candidates in Table S15 (GAS7, TRA2A, EVA1B, GTDC1, CDKL3, FGGY).
- **Main Table 1** (concise summary of selected differential-expression results):
  - Full data relocated to **Additional file 2** sheets `S16A_discovery_all_genes` (all 16,900 tested genes) and `S16B_discovery_DEGs` (6,967 DEGs) — equivalent to the former `Table_1.xlsx` sheets `T1A_all_genes` and `T1B_DEGs`.
- **Main Table 2** (top ten genes by age × disease interaction P value):
  - Full data in Additional file 2 sheets `S17A_bulk_interaction` and `S17B_bulk_main_effects` — equivalent to the former `Table_2.xlsx` sheets `T2A_interaction` and `T2B_main_effects`.
- **Main Table 3** (cross-cohort direction-concordance summary):
  - Gene-level data in Additional file 2 sheets `S18A_crosscohort_220` and `S18B_crosscohort_common` — equivalent to the former `Table_3.xlsx` sheets `T3A_doubly_significant` and `T3B_all_common_genes`. Summary statistics are also in `S14_direction_consistency`.

### Supplementary figures S1–S14 (current numbering)

Supplementary figures are ordered by first citation in the submitted manuscript. Mapping from earlier draft labels:

| Current figure | Content | Earlier draft label |
| --- | --- | --- |
| Figure S1 | Pre-annotation cluster UMAP | Figure S1 |
| Figure S2 | Marker-based cluster annotation dot plot | Figure S2 |
| Figure S3 | Endothelial-marker check | Figure S3 |
| Figure S4 | UMAP including the excluded low-quality cluster | Figure S4 |
| Figure S5 | GO enrichment of disease DEGs (up-regulated upper panel from Table S6A; down-regulated lower panel from Table S6B, coloured by p.adjust) | Figure S5 (regenerated directly from current S6A/S6B tables) |
| Figure S6 | FC-internal disease contrast | Figure S6 |
| Figure S7 | Subtype-resolved donor-level SenMayo scores | Figure S7 |
| Figure S8 | SenMayo module score feature plot | Figure S8 |
| Figure S9 | CellChat comparison: original unequal-node networks in panels A/B; matched-domain statistics in Table S9D/S9E | Figure S13 |
| Figure S10 | Monocle3 pseudotime trajectory and SenMayo–pseudotime relationships | Figure S14 |
| Figure S11 | Bulk interaction model diagnostics (histogram of interaction P values) | Figure S9 |
| Figure S12 | GSE220243 UMAPs coloured by SenMayo, FC and EffC module scores | Figure S10 |
| Figure S13 | GSE220243 donor-level SenMayo contrast | Figure S12 |
| Figure S14 | GSE220243 cluster-level descriptive analyses | Figure S11 |

### Supplementary tables S1–S18 (in Additional file 2)

- **S1–S8, S10–S15**: labels unchanged from the manuscript's Table S1–S15 legends.
- **Table S9 (CellChat)**:
  - `S9A_CellChat_Normal` (173 edges), `S9B_CellChat_KOA` (446 edges), `S9C_senescence_ligands` (detected edges only).
  - `S9D_matched_network_summary`: network-level totals (173 / strength 0.6179 in Normal and 446 / strength 1.4486 in KOA on original networks; 173 / 0.6179 versus 130 / 0.5956 after restricting both to FC, HomC and preHTC) and pathway relative information flows on both domains (KOA relative flow = KOA pathway summed probability / (Normal + KOA pathway summed probability)). The column `plotted_in_Figure_S9B_panel_B` flags the 16 pathways shown in Figure S9 panel B.
  - `S9E_shared_subtype_edges`: all 173 Normal and 130 KOA edges in the three-shared-subtype domain.
- **Tables S16–S18**: full gene-level outputs formerly distributed as separate main-table Excel files, as mapped above.

## Two different SenMayo analyses — do not conflate them

- **GSEA of the ranked discovery disease transcriptome** (Table S7A; manuscript Figure 3A): SenMayo NES = 2.61, BH-adjusted P = 4.7 × 10⁻¹², 34 leading-edge genes; exceeds the expression-matched random-set null (observed mean Wald 2.08 versus null 0.22; two-sided empirical P < 0.001; Table S7B). Donor-level SenMayo scores separate the 4 KOA from 3 normal donors (AUC = 1.0, exact two-sided Wilcoxon P = 0.057, reflecting minimum achievable P at 3 versus 4 donors).
- **ORA of SenMayo among Boer 2021 OA GWAS locus genes** (script 02; **Table S12**; locus mapping in **Table S13**): against the 298 protein-coding locus genes, SenMayo overlaps 2 genes (AXL, PAPPA; OR ≈ 1.06, one-sided Fisher P = 0.568, BH-adjusted P = 0.568). GO:0090398 overlaps 4 genes (ECRG4, MAP2K6, NEK4, NPM1; OR ≈ 3.29, nominal P = 0.039, BH-adjusted P = 0.077). Neither set survives BH correction.

## Independent-cohort validation (GSE220243; script `03_validation_GSE220243.R`)

Primary validation test is donor-level mean SenMayo (OA versus Normal, 6 versus 6 donors):
- median SenMayo 0.0480 in OA versus 0.0556 in Normal (median difference −0.0076);
- AUC 0.361 (bootstrap 95% CI 0.083–0.722);
- exact two-sided Wilcoxon P = 0.485 (null and directionally opposite to discovery);
- GO:0090398 donor-level P = 0.589; equal-cells-per-donor (3,928 cells/donor) sensitivity P = 0.485;
- descriptive secondary analyses are reported separately: cluster-level SenMayo versus FC/EffC module means (both ρ = −0.042, P = 0.919, 10 clusters — the identical ρ values arise arithmetically from rank sums in 10 clusters, not a duplicated record) and cell-level top-tertile module enrichment (median ratios 1.09 and 1.05; cell-level P values are descriptive only and cells are never treated as biological replicates).

## Reproducibility environment

- R 4.4 (pipeline developed on R ≥ 4.2 with Cairo backend); `set.seed(123)` for stochastic steps (GSEA, sampling, bootstraps).
- Core Bioconductor packages: `DESeq2`, `apeglm`, `limma`, `clusterProfiler`, `org.Hs.eg.db`, `fgsea` (or `clusterProfiler` GSEA wrapper), `ComplexHeatmap`, `GEOquery`, `monocle3`.
- CRAN / community packages: `Seurat` (v5), `harmony`, `CellChat` (1.6.1), `tidyverse`, `data.table`, `readxl`, `patchwork`, `EnhancedVolcano`, `openxlsx`.
- Raw GEO matrices must be downloaded locally according to `data/README.md` (raw data are gitignored and not redistributed). Reference gene sets and locus mappings are committed in `data/ref/`.
- Key robustness checks in the code: explicit `relevel` of disease reference to `Normal`; coefficient-level `apeglm` shrinkage with explicit coefficient name; 100% sign agreement check between shrunken and unshrunken log2 fold changes; and reporting of gene-set sizes after intersecting with each analysis universe.
