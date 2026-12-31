# Senescence-associated transcriptional programs in osteoarthritic cartilage

Analysis code accompanying the manuscript:

> **Senescence-associated transcriptional programs in osteoarthritic cartilage: a single-cell and bulk re-analysis with explicit cross-cohort and genetic assessment**
> Submitted as **Original research** to ***RMD Open***.

## Scope of the current (RMD Open) manuscript vs. earlier exploratory modules

The revised manuscript is built around donor-level single-cell inference, bulk age × disease modelling, cross-cohort effect-direction comparisons, senescence gene-set scoring against an expression-matched null, and one exploratory OA GWAS-locus over-representation analysis (ORA).

- **Main display items**: **Figures 1–5** and **Tables 1–3** (5 + 3 = 8 items).
- **Supplementary items**: **Figures S1–S14** and **Tables S1–S15** (sub-tables A–D).
- **Mendelian randomization (MR) and colocalization are not part of the current manuscript.** Earlier exploratory cis-MR and colocalization modules remain inside `01_pipeline_main.R` (kept so earlier script structure is auditable) and as `04_recovery_MR_coloc.R`, and legacy MR/coloc output files (`Table5_MR_results.csv`, `Table6_MR_nominal_exploratory_associations.csv`, `TableS11_coloc.csv`, `Fig5_MR_positive.*`, `FigS10_MR_forest_all.*`) may be produced when the full script is run. **None of these MR/coloc results is cited, reported, or used to support conclusions in the RMD Open version.**
- The genetic analysis in the revised manuscript is restricted to the OA GWAS-locus ORA in `scripts/02_ORA_GWAS_senescence.R` (pipeline file `TableS13_OA_GWAS_senescence_ORA.csv`, corresponding to **manuscript Table S12**).
- Pipeline outputs keep their internal filenames (`Fig1_*`, `Fig8_*`, `TableS13_*`, etc.), which **differ from manuscript numbering after panel deletions and table renumbering**. Use the mapping tables below to trace every reported item to its pipeline output.

## Repository scripts

| Script | Role in the revised manuscript | Notes |
|---|---|---|
| `scripts/00_utils.R` | Shared helpers (logger, `save_fig` writing PDF + 600-dpi LZW TIFF, `load_senmayo`, repo-root detection) | Sourced by pipeline scripts |
| `scripts/01_pipeline_main.R` | Main discovery pipeline: QC, Harmony integration, subtype annotation, donor-level pseudobulk DESeq2 (`apeglm` shrinkage with direction checks), bulk GSE114007 interaction model (`limma` with trend on `log2(x+0.5)`), GSE104782 paired severity model, GO/GSEA and expression-matched null, donor-level SenMayo scores and leave-one-donor-out, CellChat, Monocle3 pseudotime | Also contains legacy exploratory MR/coloc code not reported in the revised manuscript. Cross-cohort scatter (`scatter_cross`) and `Table4c` scope labels are updated to match the revised Figure 4 and Table 3C (finite-estimate denominator). |
| `scripts/02_ORA_GWAS_senescence.R` | Boer et al. 2021 OA GWAS-locus ORA; conditional cross-cohort direction-consistency summary | Main outputs for manuscript Tables S12 and S14 |
| `scripts/03_validation_GSE220243.R` | Independent-cohort validation in GSE220243 (donor-level primary test, sensitivity tests, descriptive cluster/cell summaries) | Produces manuscript Figure S10–S12 and Table S11 source files |
| `scripts/04_recovery_MR_coloc.R` | Legacy helper to re-run MR/coloc from a completed run | **Legacy only; not part of the revised manuscript.** Do not run for the revised results. |
| `scripts/05_regenerate_submission_tables.R` | Historical v1 → v2 table-repair script (`pvalueCutoff = 1` GSEA for S5A/S7A, direction checks for S1/S2, S7C provenance table) | Retained for audit trail. Both input/output folders must be passed on the command line (no machine-specific paths). |

Reference gene sets and background universe are committed under `data/ref/` (input specifications in `data/README.md`):

- `senmayo_125_human.txt` (125 genes; Saul et al., *Nat Commun* 2022)
- `go_cellular_senescence_099.txt` (99 genes; QuickGO human GO:0090398, NOT-qualified annotations excluded)
- `background_universe_19473.txt` (19,473 protein-coding genes with HGNC symbols)

## Datasets and provenance

All data are public and de-identified.

| Accession | Role | Original publication (author-year) | Sample structure used here |
|---|---|---|---|
| GSE169454 | Discovery single-cell cartilage | Fu et al., 2021 (*Ann Rheum Dis*) | 3 Normal allograft donors (D1–D3) and 4 KOA donors (D4–D7); 56,416 chondrocytes retained after QC and removal of low-quality cluster |
| GSE114007 | Age-annotated bulk cartilage | Fisch et al., 2018 (*Osteoarthritis Cartilage*) | 38 samples (18 Normal, 20 KOA; platforms GPL11154 and GPL18573); mean age 52.18 years (centred at 52.2 years); shared age range 51–61 years (n = 8) |
| GSE104782 | OA-only severity-graded cartilage | Ji et al., 2019 (*Ann Rheum Dis*) | 10 OA patients, S0–S4 graded regions; mild (S ≤ 1) vs severe (S ≥ 3) patient-paired pseudobulk (676 cells, 20 pseudobulk units) |
| GSE220243 | Independent single-cell cartilage validation | Swahn et al., 2023 (*Ann Rheum Dis*; dataset origin). Also re-analysed by Kim, Jung & Han, 2026 (*Cartilage*, 72,616 cells from 11 samples) | 12 cartilage samples (6 Normal, 6 OA; meniscus samples excluded); 79,225 cells loaded, 76,162 after QC |

Other reference resources: Boer et al., 2021 (*Cell*) 103 OA GWAS lead SNPs (mapped to 659 context gene symbols overall, of which 298 intersect the 19,473-gene protein-coding background for the ORA).

## Main figures and main tables: pipeline file mapping

### Main figures (`output/figures/`)

| Manuscript figure | Source R `save_fig` / figure basename(s) assembled into the panel | Content |
|---|---|---|
| **Figure 1** | A: `Fig1a_01umap_annotated`; B: `Fig1b_umap_by_disease`; C: `Fig1c_composition` | 56,416 chondrocytes: subtype UMAP, Normal/KOA UMAP, per-donor composition (D1–D7) |
| **Figure 2** | A: `Fig1_volcano_scRNA_disease`; B: `Fig4_pseudobulk_top6`; C: `Fig3_heatmap_disease` | Volcano of KOA vs Normal pseudobulk DE (6,967 DEGs; FDR < 0.05 and \|shrunken log2FC\| ≥ 0.5), top-6 DEG VST boxplots by donor, top-40 DEG heatmap |
| **Figure 3** | A: `Fig7_GSEA_SenMayo_curve`; B: `Fig6_senmayo_score` | SenMayo GSEA (NES = 2.61, BH P = 4.7 × 10⁻¹²) and donor-level mean SenMayo score (exact Wilcoxon P = 0.057, AUC = 1.0) |
| **Figure 4** | A: `Fig8_replication_scatter`; B: `Fig8b_cross_cohort_all_common_genes` | Effect-direction concordance between disease and severity contrasts: 201/220 (91.4%), ρ = 0.71 on 220 doubly significant genes; 7,852/13,552 (57.9%), ρ = 0.24 on common genes with finite paired estimates |
| **Figure 5** | **`Fig2_bulk_age_trends` directly** (single figure, no MR panel) | Expression-versus-age trends for the first six exploratory candidates (`GAS7`, `TRA2A`, `EVA1B`, `GTDC1`, `CDKL3`, `FGGY`), nominal interaction P < 0.01 |

### Main tables (`output/tables/`)

| Manuscript item | Source CSV in `output/tables/` | Rows (genes) | Notes |
|---|---|---|---|
| **Table 1A** (sheet `T1A_all_genes`) | `Table1_scRNA_disease_all_genes.csv` | 16,900 | Donor-level pseudobulk DESeq2 with `apeglm` shrinkage (`log2FoldChange_unshrunken` also stored) |
| **Table 1B** (sheet `T1B_DEGs`) | `Table1_scRNA_disease_DEGs.csv` | 6,967 | FDR < 0.05 and \|shrunken log2FC\| ≥ 0.5 (3,353 up, 3,614 down) |
| **Table 2A** (sheet `T2A_interaction`) | `Table2_bulk_interaction_genes.csv` | 11,211 | Interaction term output; `logFC` is the annual age-slope difference (KOA minus Normal). Only `ZNF446` has FDR < 0.05 (0.148/year, FDR = 0.039) |
| **Table 2B** (sheet `T2B_main_effects`) | `Table2b_bulk_main_effects.csv` | 11,211 | Main-effect and interaction coefficients from the same fit (age centred at 52.2 years); workbook columns grouped and labelled as `logFC_age`, `adj.P.Val_age`, `logFC_disease`, `adj.P.Val_disease`, `logFC_interaction`, `adj.P.Val_interaction`, `AveExpr` for readability (statistics identical to CSV) |
| **Table 3A** | `Table4_cross_validation_significant_in_both.csv` | 220 | Doubly significant genes (201 direction-concordant) |
| **Table 3B** | `Table4b_cross_cohort_all_common_genes.csv` | 13,652 | All common genes; 13,552 have finite paired estimates (100 have NA severity estimates retained in the sheet) used for ρ and concordance |
| **Table 3C** | `Table4c_cross_cohort_correlations.csv` | 2 | Spearman correlations and concordance summaries (`all_common_genes_finite_estimates` after script update) |

The three full-gene matrices above are supplied as workbook files for complete transparency; all summary statistics cited in the main text are also given in the main text and supplementary legends.

## Supplementary table mapping (manuscript Tables S1–S15, 32 sheets)

The revised workbook (`Additional file 2`) has **32 sheets**. The mapping below links each sheet to the pipeline CSV that supplies its numbers. A few sheets were exported via `scripts/05_regenerate_submission_tables.R` or carry harmonized presentation labels (noted explicitly so row/column counts are easy to reconcile).

| Manuscript sheet | Source CSV (`output/tables/` unless noted) | Rows | Presentation note |
|---|---|---|---|
| `S1_FC_internal_contrast` | `TableS1_FC_subtype_DEGs.csv` | 16,900 | FC-internal KOA vs Normal contrast (positive = higher in KOA FC) |
| `S2_canonical_markers` | `TableS1b_canonical_senescence_markers.csv` | 16 | MKI67 not in matrix |
| `S3A_sample_metadata` | `TableS2a_GSE114007_sample_metadata.csv` | 38 | |
| `S3B_age_range_interaction` | `TableS2b_bulk_interaction_common_age_range.csv` | 11,211 | Shared age range 51–61 years (n = 8), 0 FDR-significant interactions |
| `S4A_all_genes` | `TableS4_GSE104782_paired_severity_all_genes.csv` | 18,762 | |
| `S4B_severity_DEGs` | `TableS4_GSE104782_paired_severity.csv` | 368 | FDR < 0.05 and \|LFC\| ≥ 0.5 (207 up, 161 down) |
| `S5A_senescence_GSEA` | Regenerated by `05` (`TableS5A_GSE104782_senescence_GSEA.csv`); values identical to severity GSEA with `pvalueCutoff = 1` | 2 | SenMayo `setSize` = 113; GO:0090398 `setSize` = 74 |
| `S5B_SenMayo_scores` | `TableS4c_GSE104782_paired_SenMayo_scores.csv` | 10 | Patient-paired VST scores |
| `S5C_SenMayo_test` | `TableS4d_GSE104782_paired_SenMayo_test.csv` | 1 | Exact paired Wilcoxon P = 0.625 |
| `S6A_GO_up_regulated` | `TableS5_GO_up.csv` | 5,819 | `clusterProfiler` output |
| `S6B_GO_down_regulated` | `TableS6_GO_down.csv` | 6,174 | `clusterProfiler` output |
| `S7A_senescence_GSEA` | `TableS7_GSEA_senescence_sets.csv` (current `01` sets `pvalueCutoff = 1`; identical to `05` output `TableS7A_senescence_GSEA.csv`) | 2 | SenMayo `setSize` = 93 |
| `S7B_matched_null` | `TableS7b_expression_matched_gene_set_null.csv` | 2 | 1,000 random sets matched by `baseMean` decile |
| `S7C_gene_set_size` | Built by `05` (`TableS7C_gene_set_size_provenance.csv`, updated in script) | 2 | Updated `05` writes the 7-column layout directly (`n_reference`, `n_in_discovery_matrix`, `n_in_severity_matrix`, `n_in_protein_coding_universe`, `note`, `n_genes_tested_severity_GSEA`) |
| `S8A_SenMayo_by_donor` | `TableS8_SenMayo_by_donor.csv` | 7 | |
| `S8B_donor_summary` | `TableS8b_SenMayo_donor_summary.csv` | 1 | |
| `S8C_leave_one_donor_out` | `TableS8c_SenMayo_leave_one_donor_out.csv` | 7 | |
| `S8D_by_subtype_donor` | `TableS8d_SenMayo_by_subtype_and_donor.csv` | 32 | RegC cells occur only in OA donors (D4–D7), so there are no Normal RegC rows |
| `S9A_CellChat_Normal` | `TableS9_CC_Normal.csv` | 173 | Normal CellChat object has **three** node labels (`FC`, `HomC`, `preHTC`); RegC is absent in Normal |
| `S9B_CellChat_KOA` | `TableS9_CC_KOA.csv` | 446 | KOA CellChat object has **four** node labels (includes `RegC`) |
| `S9C_senescence_ligands` | `TableS9b_CC_senescence_ligands.csv` | 41 | Curated senescence ligand edges |
| `S10A_pseudotime_per_cell` | `TableS10_pseudotime.csv` | 13,394 | |
| `S10B_by_subtype` | `TableS10b_pseudotime_by_subtype.csv` | 9 | RegC present only in KOA (hence 9 subtype × group rows, not 10) |
| `S10C_within_group` | `TableS10c_pseudotime_SenMayo_within_group.csv` | 2 | |
| `S10D_per_donor` | `TableS10d_pseudotime_SenMayo_per_donor.csv` | 7 | |
| `S11A_donor_scores` | `output/GSE220243/GSE220243_donor_scores.csv` (via `05` which drops two internal provenance columns) | 12 | |
| `S11B_validation_stats` | `output/GSE220243/GSE220243_validation_stats.csv` (7 rows) | 6 | Workbook merges the two module-correlation rows (both ρ = −0.042, P = 0.919, arithmetic coincidence documented in cell note) into one row, giving 6 rows instead of 7 |
| `S11C_cluster_scores` | `output/GSE220243/GSE220243_senmayo_by_cluster.csv` | 10 | |
| `S12_GWAS_senescence_ORA` | `TableS13_OA_GWAS_senescence_ORA.csv` (script `02` internal name is `TableS13`; manuscript number is **S12**) | 4 | One-sided Fisher with BH adjustment |
| `S13_locus_gene_mapping` | `TableS14_Boer2021_locus_gene_mapping.csv` | 103 lead SNPs | Lists all context-mapped symbols per SNP (659 unique symbols overall; 298 protein-coding genes after background intersection) |
| `S14_direction_consistency` | `TableS15_conditional_direction_consistency.csv` (script `02` internal name `TableS15`; manuscript number is **S14**) | 1 | Conditional binomial test and 95% CI (`source_file` label updated in workbook) |
| `S15_exploratory_candidates` | `Table3_exploratory_age_disease_candidates.csv` (28 candidates) | 28 | Nominal interaction P < 0.01 with sign concordance to single-cell shrunken LFC |

## Supplementary figure mapping (Figures S1–S14)

| Manuscript figure | Pipeline figure basename(s) |
|---|---|
| **Figure S1** | `FigS0_umap` |
| **Figure S2** | `FigS1_dotplot_markers` |
| **Figure S3** | `FigS1b_EC_check` |
| **Figure S4** | `Fig1a_umap_annotated` (includes `LowQ(removed)` cluster) |
| **Figure S5** | `FigS9_GO_barplot` |
| **Figure S6** | `FigS11_FC_reparative` (violin distributions for COL2A1, ACAN, COMP in FC; MMP13 statistics in Table S1) |
| **Figure S7** | `FigS12_senmayo_by_subtype` |
| **Figure S8** | `FigS13_senmayo_featureplot` |
| **Figure S9** | `FigS2_interaction_p_hist` |
| **Figure S10** (GSE220243 module UMAPs) | `output/figures/GSE220243/FigS10_GSE220243_senmayo_umap` |
| **Figure S11** (GSE220243 cluster-level) | `output/figures/GSE220243/FigS11_GSE220243_senmayo_fc_effc` |
| **Figure S12** (GSE220243 donor-level) | `output/figures/GSE220243/FigS12_GSE220243_donor_level_SenMayo` |
| **Figure S13** (CellChat; exploratory, node-set asymmetry noted) | A: `Fig9a_CC_overview`; B: `Fig9b_CC_ranknet` |
| **Figure S14** (pseudotime; descriptive) | A: `Fig10a_trajectory`; B: `Fig10b_trajectory_genes`; C: `Fig10c_pseudotime_density` |

## Notes on key summary statistics and gene-set sizes

- **CellChat network asymmetry (exploratory only)**: RegC was absent from the Normal CellChat objects (Normal has three node labels: `FC`, `HomC`, `preHTC`; KOA has four). On the original networks there were 173 (Normal) vs 446 (KOA) edges with summed probabilities 0.618 vs 1.449, but 316 of the 446 KOA edges involve RegC. Restricting both networks to the three shared subtypes (`FC`, `HomC`, `preHTC` as both sender and receiver in `S9A`/`S9B`) gives **173 (Normal) vs 130 (KOA) edges** and summed probabilities **0.618 vs 0.596**. Both sets of numbers are reported transparently in the manuscript.
- **SenMayo / GO:0090398 gene-set sizes** (reference → discovery GSEA, severity GSEA, protein-coding ORA):
  - SenMayo: 125 reference; **93** in discovery GSEA; **114** present in the severity matrix before filtering non-finite Wald statistics, **113** entering the severity GSEA (`setSize` in S5A); **124** in the GWAS-locus ORA universe.
  - GO:0090398: 99 reference; **76** in discovery GSEA; **76** present in the severity matrix, **74** entering the severity GSEA; **83** in the ORA universe.

## Requirements

Analyses were run in **R 4.4** (`set.seed(123)` throughout).

- Core single-cell / bulk / enrichment packages:
  - CRAN: `Seurat` (v5), `harmony`, `tidyverse`, `data.table`, `readxl`, `patchwork`, `EnhancedVolcano`, `pROC`, `httr`
  - Bioconductor: `GEOquery`, `DESeq2`, `apeglm`, `limma`, `ComplexHeatmap`, `clusterProfiler`, `org.Hs.eg.db`, `Biobase`, `monocle3`, `enrichplot`
  - Communication / trajectory: `CellChat` (1.6.1), `monocle3`
- Only required for the **legacy exploratory MR/coloc modules** (not part of the revised manuscript's reported results): `TwoSampleMR`, `MRInstruments`, `ieugwasr`, `coloc`, `TxDb.Hsapiens.UCSC.hg38.knownGene`, and an `OPENGWAS_JWT` set in `~/.Renviron`. **Never commit `OPENGWAS_JWT` or `.Renviron` to this repository.**
- Script `05` requires `clusterProfiler` and `dplyr`.

## Reproducing the analysis

```bash
# Run from the repository root

# 1) Main pipeline (downloads/reads GEO matrices; includes legacy MR modules that
#    can be skipped if MR is not of interest and OPENGWAS_JWT is unset)
Rscript scripts/01_pipeline_main.R

# 2) GWAS-locus ORA and conditional direction consistency (manuscript Tables S12, S14)
Rscript scripts/02_ORA_GWAS_senescence.R

# 3) Independent GSE220243 validation (manuscript Figure S10-S12, Table S11)
Rscript scripts/03_validation_GSE220243.R
```

Notes on rerunning:

- `output/` and downloaded GEO matrices are gitignored and are not committed to the repository. Input folder structure and expected raw files are described in `data/README.md`.
- `scripts/05_regenerate_submission_tables.R` is an optional historical table-repair step; if used, pass both directories explicitly: `Rscript scripts/05_regenerate_submission_tables.R <v1_dir> <v2_dir>`.
- Pseudotime cells were first pre-sampled to at most 600 cells per donor × subtype when creating `tr_obj.rds` and then passed to the Monocle3 module with a non-binding upper cap of 1,500 (effective cap 600; e.g. KOA FC = 4 × 600 = 2,400 cells). This does not affect the reported per-donor counts in Table S10.
- If a full rerun is performed after changing package versions, QC thresholds, or sampling, figures, tables, and manuscript numbers must be updated together. CellChat and MR results are exploratory and sensitive to composition/sampling; all manuscript claims are framed accordingly.

## Repository layout

```text
Senescence-OA-analysis/
├── README.md
├── scripts/
│   ├── 00_utils.R
│   ├── 01_pipeline_main.R
│   ├── 02_ORA_GWAS_senescence.R
│   ├── 03_validation_GSE220243.R
│   ├── 04_recovery_MR_coloc.R              # legacy MR/coloc helper (not in revised manuscript)
│   └── 05_regenerate_submission_tables.R   # historical table-repair utility
├── data/
│   ├── README.md
│   └── ref/                                # committed gene sets and ORA background
├── output/                                 # gitignored pipeline outputs
└── .gitignore
```
