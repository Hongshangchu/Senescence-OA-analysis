#!/usr/bin/env Rscript
## =====================================================================
## 01_pipeline_main.R
## Full analysis pipeline of the manuscript "Single-cell and bulk
## transcriptomics reveal convergent senescence-associated remodeling in
## osteoarthritic cartilage".
##
## GitHub-ready refactor of the original analysis script
## "run_all11.R (pipeline v7.6)" cited in the manuscript data-availability
## statement.  All modules, parameters, output file names (Table S1-S12,
## Fig 1-10, Fig S0-S13) and the fixed RNG seed (set.seed(123)) are
## preserved, so results remain directly comparable to the manuscript.
##
## Modules
##   1  data setup (GSE169454 / GSE104782 / GSE114007; downloads)
##   2  sample metadata (3 Normal + 4 KOA; no per-donor age)
##   3  single-cell preprocessing and Harmony integration
##   4  pseudobulk disease contrast (DESeq2)            -> Table 1 / S1
##   5  bulk age x disease interaction (GSE114007)      -> Table 2 / 3
##   6  paired graded-cohort replication (GSE104782)    -> Table S4 / 4
##   7  main figures (Fig 1-4)
##   8  functional enrichment: GO + SenMayo ORA + GSEA  -> Table S5-S7
##   9  donor-level SASP scoring                        -> Table S8, Fig 6
##  10  cis-MR (TwoSampleMR)                            -> Table 5 / 6
##  13  CellChat communication                          -> Table S9/S9b
##  14  pseudotime (monocle3)                           -> Table S10/S10b
##  15  Bayesian colocalization (DBNL / USF1)           -> Table S11
##  +   Fig 7 (GSEA curve), Fig 8 (replication scatter), Fig S9 (GO bars)
##
## Requirements
##   * R >= 4.2 (cairo backend for TIFF output)
##   * Bioconductor: GEOquery, DESeq2, limma, ComplexHeatmap,
##     clusterProfiler, org.Hs.eg.db, Biobase, monocle3, CellChat (>= 1.6),
##     coloc, TxDb.Hsapiens.UCSC.hg38.knownGene
##   * CRAN: Seurat (>= v5), harmony, tidyverse, data.table, readxl,
##     patchwork, EnhancedVolcano, enrichplot, pROC, TwoSampleMR,
##     MRInstruments, ieugwasr
##   * OpenGWAS JWT: set OPENGWAS_JWT in ~/.Renviron (MR clumping).
##     Never commit the token.
##   * Input data: see data/README.md (GSE169454, GSE114007, GSE104782,
##     coloc_data/ eQTL CSVs).
##
## Usage:  Rscript scripts/01_pipeline_main.R   (run from the repo root)
## Output: output/tables/*.csv, output/figures/*.{pdf,tiff},
##         output/logs/*.log, output/*.RData
## =====================================================================

## ---------------- 0. Environment ----------------
suppressPackageStartupMessages({
  library(GEOquery); library(Seurat); library(DESeq2); library(limma)
  library(Matrix); library(tidyverse); library(data.table); library(readxl)
  library(patchwork); library(ComplexHeatmap); library(EnhancedVolcano)
  library(clusterProfiler); library(org.Hs.eg.db); library(Biobase)
})
library(enrichplot); library(pROC)
if (!requireNamespace("harmony", quietly = TRUE)) install.packages("harmony", type = "binary")
library(harmony)
## Prevent function masking (MASS/AnnotationDbi hijack select/filter, etc.)
select <- dplyr::select; filter <- dplyr::filter; rename <- dplyr::rename; mutate <- dplyr::mutate
count <- dplyr::count; summarise <- dplyr::summarise; arrange <- dplyr::arrange; desc <- dplyr::desc

## Repo root + shared helpers (log_msg / run_step / save_fig /
## dl_with_retry / load_senmayo come from scripts/00_utils.R)
root <- if (file.exists(file.path(getwd(), "data", "ref"))) getwd() else normalizePath("../")
source(file.path(root, "scripts", "00_utils.R"))
root <- repo_root()
setwd(root)

for (d in c("data/GSE104782", "data/GSE114007",
            "output/figures", "output/tables", "output/logs"))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
log_file <- sprintf("output/logs/run_all_%s.log", format(Sys.time(), "%Y%m%d_%H%M%S"))
log_msg <- make_logger(log_file)
log_msg("========== Pipeline start (v7.6, GitHub refactor) ==========")

## ---------------- 1. 数据就位（本地文件模式） ----------------
run_step("setup_data", {
  need <- c("data/GSE104782/GSE104782_allcells_UMI_count.txt.gz",
            "data/GSE104782/GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx",
            "data/GSE169454_RAW.tar")
  missing <- need[!file.exists(need)]
  if (length(missing) > 0)
    stop("缺少文件: ", paste(missing, collapse = ", "),
         "\nGSE169454_RAW.tar: https://ftp.ncbi.nlm.nih.gov/geo/series/GSE169nnn/GSE169454/suppl/GSE169454_RAW.tar")
  exdir <- "data/GSE169454_RAW"
  if (!dir.exists(exdir)) { dir.create(exdir, recursive = TRUE); untar("data/GSE169454_RAW.tar", exdir = exdir) }
  log_msg("GSE169454 解压完成（平铺布局，ReadMtx直读）")
})

## ---------------- 2. 样本元数据（已核对：3 Normal + 4 KOA） ----------------
gse_169 <- getGEO(filename = "data/GSE169454_series_matrix.txt.gz")
pd_169 <- Biobase::pData(gse_169) 
meta_169454 <- tibble(gsm = pd_169$geo_accession, title = pd_169$title, source = pd_169$source_name_ch1) %>%
  mutate(disease = case_when(
    str_detect(tolower(title), "normal|nonarthritic|healthy|control") ~ "Normal",
    str_detect(tolower(source), "normal|nonarthritic|healthy|control") ~ "Normal",
    str_detect(tolower(title), "oa|osteoarthritis") ~ "KOA",
    str_detect(tolower(source), "oa|osteoarthritis") ~ "KOA",
    TRUE ~ NA_character_),
    donor_id = paste0("D", seq_len(n()))) %>%
  mutate(disease = factor(disease, levels = c("Normal","KOA")))
print(as.data.frame(meta_169454))
stopifnot(all(!is.na(meta_169454$disease)), nrow(meta_169454) == 7,
          sum(meta_169454$disease == "Normal") == 3, sum(meta_169454$disease == "KOA") == 4)
log_msg("元数据核对通过；无逐例年龄→疾病对比为年龄混杂设计（方法学已标注）")

## ---------------- 3. 单细胞预处理 ----------------
## Windows下file.symlink需管理员权限会静默失败 → ReadMtx按文件名直读（filtered优先）
read_10x <- function(base, gsm, m) {
  f <- list.files(base, pattern = paste0("^", gsm, "_"), full.names = TRUE)
  f <- f[!dir.exists(f)]                      # 排除文件夹
  pick <- function(pat) {
    cand <- f[str_detect(basename(f), pat)]
    if (!length(cand)) return(NA_character_)
    filtered <- cand[str_detect(basename(cand), "filtered")]
    if (length(filtered)) return(filtered[1])
    cand[1]
  }
  fb <- pick("barcodes"); ff <- pick("features|genes"); fm <- pick("matrix\\.mtx")
  if (any(is.na(c(fb, ff, fm))))
    stop("样本文件不全: ", gsm, " | 找到: ", paste(basename(f), collapse = ", "))
  counts <- ReadMtx(mtx = fm, cells = fb, features = ff, feature.column = 2)
  obj <- CreateSeuratObject(counts, project = m$donor_id, min.cells = 3, min.features = 200)
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")   # 必须显式计算
  obj$disease <- m$disease
  obj$donor_id <- m$donor_id          # 必须写成元数据列，Harmony要用
  subset(obj, subset = nFeature_RNA > 500 & nFeature_RNA < 6000 & percent.mt < 20)
}
objs <- run_step("load_10x", setNames(lapply(seq_len(nrow(meta_169454)), function(i)
  read_10x("data/GSE169454_RAW", meta_169454$gsm[i], meta_169454[i, ])), meta_169454$donor_id))
if (is.null(objs)) stop("load_10x 失败")
log_msg("7个样本载入完成，总细胞数: ", sum(sapply(objs, ncol)))

merged <- run_step("integrate", {
  m <- reduce(objs, merge) %>% NormalizeData() %>% FindVariableFeatures() %>%
       ScaleData() %>% RunPCA()
  m <- RunHarmony(m, group.by.vars = "donor_id")
  m %>% FindNeighbors(reduction = "harmony") %>% FindClusters(resolution = 0.5) %>%
    RunUMAP(reduction = "harmony", dims = 1:30)
})
if (is.null(merged)) stop("integrate 失败")
print(table(merged$donor_id)); print(table(Idents(merged)))

chondro_markers <- c("COL2A1","ACAN","MATN3","COL1A1","COL1A2","PDGFRA",
                     "RUNX2","MMP13","COL10A1","VEGFA","FRZB","PRG4","CHI3L1","COMP","SOX9")
save_fig("FigS0_umap", 7, 6, {
print(DimPlot(merged, reduction = "umap", label = TRUE)); })
save_fig("FigS1_dotplot_markers", 10, 6, {
print(DotPlot(merged, features = chondro_markers) + RotatedAxis()); })
save_fig("FigS1b_EC_check", 7, 5, {
print(DotPlot(merged, features = c("PECAM1","VWF","KDR","EMCN","CLDN5")) + RotatedAxis()); })
log_msg("★ 请查看FigS1/S1b后确认下方cluster_names与实际cluster编号对应")

## 最终命名（依据dotplot：3=MMP13/ADAMTS5最高→preHTC; 4=ADAMTS5/CASP3→EffC;
##            7=FRZB/PRG4/PCNA→RegC; 5=低质量小群(EC标记阴性)→剔除）
Idents(merged) <- merged$seurat_clusters   # 先回退数字编号，防RenameIdents叠加
cluster_names <- c("0"="FC", "1"="FC", "2"="FC", "3"="preHTC",
                   "4"="EffC", "6"="HomC", "7"="RegC")
stopifnot(all(names(cluster_names) %in% levels(Idents(merged))))
merged <- RenameIdents(merged, cluster_names)
chondro <- subset(merged, idents = c("FC","HomC","preHTC","EffC","RegC"))
log_msg("软骨细胞数: ", ncol(chondro), "；剔除cluster 5（低质量，n=", sum(merged$seurat_clusters == "5"), "）")
print(table(chondro$donor_id, Idents(chondro)))   # 验证：正常=HomC/RegC为主，EffC仅见KOA

## ---------------- 4. GSE169454 疾病对比（pseudobulk） ----------------
pb <- AggregateExpression(chondro, group.by = "donor_id", return.seurat = TRUE)
mt <- chondro@meta.data %>% distinct(donor_id, .keep_all = TRUE)
pb$disease <- mt$disease[match(colnames(pb), mt$donor_id)]
dds <- run_step("DESeq2_disease", {
  d <- DESeqDataSetFromMatrix(GetAssayData(pb, layer = "counts"), pb@meta.data, design = ~ disease)
  DESeq(d)
})
if (is.null(dds)) stop("DESeq2 失败")
res_dis <- results(dds, contrast = c("disease", "KOA", "Normal"))
deg_sc <- res_dis %>% as.data.frame() %>% rownames_to_column("gene") %>%
  filter(padj < 0.05, abs(log2FoldChange) > 0.5) %>% arrange(padj)
write.csv(deg_sc, "output/tables/Table1_scRNA_disease_DEGs.csv", row.names = FALSE)
log_msg("scRNA疾病DEG数: ", nrow(deg_sc))

## 阳性对照：MMP13/ADAMTS5/COL10A1应↑；COL2A1/ACAN↑=修复性FC表型（文献一致）
check_genes <- c("MMP13","ADAMTS5","CASP3","COL10A1","COL2A1","ACAN","FRZB","SOX9","COMP","PRG4")
print(res_dis[check_genes, c("log2FoldChange","padj")])

## 敏感性分析：FC亚群内疾病对比（消除构成混杂）
fc_cells <- subset(chondro, idents = "FC")
pb_fc <- AggregateExpression(fc_cells, group.by = "donor_id", return.seurat = TRUE)
mt_fc <- fc_cells@meta.data %>% distinct(donor_id, .keep_all = TRUE)
pb_fc$disease <- mt_fc$disease[match(colnames(pb_fc), mt_fc$donor_id)]
dds_fc <- DESeqDataSetFromMatrix(GetAssayData(pb_fc, layer = "counts"),
                                 pb_fc@meta.data, design = ~ disease) %>% DESeq()
res_fc <- results(dds_fc, contrast = c("disease", "KOA", "Normal"))
write.csv(as.data.frame(res_fc) %>% rownames_to_column("gene"),
          "output/tables/TableS1_FC_subtype_DEGs.csv", row.names = FALSE)
## ★新增：FC亚群内修复性表型小提琴图（FigS11）
fc_exp <- FetchData(fc_cells, vars = c("COL2A1","ACAN","COMP","disease")) %>%
  pivot_longer(COL2A1:COMP, names_to = "gene", values_to = "expr")
## ★v7.4-审稿意见4c：每个面板标注FC内部DESeq2的padj
fc_lab <- as.data.frame(res_fc) %>% rownames_to_column("gene") %>%
  filter(gene %in% c("COL2A1","ACAN","COMP")) %>%
  mutate(label = paste0("FC-internal padj = ", formatC(padj, format = "e", digits = 1)),
         x = 1.5, y = Inf)
save_fig("FigS11_FC_reparative", 8, 3.2, {
print(ggplot(fc_exp, aes(factor(disease, levels = c("Normal","KOA")), expr, fill = disease)) +
      geom_violin(scale = "width") + facet_wrap(~gene, scales = "free_y", nrow = 1) +
      geom_text(data = fc_lab, aes(x = x, y = y, label = label),
                inherit.aes = FALSE, vjust = 1.3, size = 3) +
      scale_fill_manual(values = c("Normal"="#00A087","KOA"="#E64B35")) +
      labs(x = NULL, y = "Expression",
           title = "Reparative fibrocartilage phenotype within FC subset") +
      theme(legend.position = "none"))
})

## ---------------- 5. GSE114007 连续年龄×疾病交互（差异衰老候选） ----------------
run_step("GSE114007_download", {
  geo_ftp <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE114nnn/GSE114007/suppl/%s"
  for (fn in c("GSE114007_OA_normalized.counts.txt.gz", "GSE114007_normal_normalized.counts.txt.gz"))
    dl_with_retry(sprintf(geo_ftp, fn), file.path("data/GSE114007", fn))
})
## 稳健解析：扫描所有characteristics列（两平台列数不同）
parse_geo114 <- function(fn) {
  pd <- Biobase::pData(getGEO(filename = fn)) 
  ch_cols <- colnames(pd)[str_detect(colnames(pd), "characteristics")]
  get_field <- function(pattern) {
    out <- rep(NA_character_, nrow(pd))
    for (cc in ch_cols) {
      hit <- str_extract(pd[[cc]], pattern)
      out[!is.na(hit)] <- hit[!is.na(hit)]
    }
    out
  }
  tibble(gsm = pd$geo_accession, title = pd$title, platform = str_extract(fn, "GPL\\d+"),
         age_yr = as.numeric(get_field("(?<=age: ?)\\d+")),
         sex = get_field("(?<=[Ss]ex: ?)[FM]"),
         oa_grade = as.numeric(get_field("(?<=grade: ?)\\d+")),
         disease = case_when(!is.na(oa_grade) & oa_grade >= 3 ~ "KOA",
                             !is.na(oa_grade) ~ "Normal",
                             str_detect(tolower(title), "oa|osteoarthritis") ~ "KOA",
                             TRUE ~ "Normal"))
}
pd114 <- bind_rows(parse_geo114("data/GSE114007-GPL11154_series_matrix.txt.gz"),
                   parse_geo114("data/GSE114007-GPL18573_series_matrix.txt.gz"))
print(as.data.frame(pd114))
stopifnot(nrow(pd114) == 38, all(!is.na(pd114$age_yr)),
          sum(pd114$disease == "Normal") == 18, sum(pd114$disease == "KOA") == 20)

expr_nm <- fread("data/GSE114007/GSE114007_normal_normalized.counts.txt.gz", data.table = FALSE)
expr_oa <- fread("data/GSE114007/GSE114007_OA_normalized.counts.txt.gz",   data.table = FALSE)
to_mat <- function(df) { m <- as.matrix(df[, -1]); rownames(m) <- df[[1]]; m }
E_nm <- to_mat(expr_nm); E_oa <- to_mat(expr_oa)
## 只保留能匹配pd114的列（自动剔除Average/Max统计列）
E_nm <- E_nm[, colnames(E_nm) %in% pd114$title, drop = FALSE]
E_oa <- E_oa[, colnames(E_oa) %in% pd114$title, drop = FALSE]
E_all <- cbind(E_nm, E_oa)
stopifnot(ncol(E_all) == 38)
pd_expr <- tibble(title = colnames(E_all)) %>%
  left_join(pd114, by = "title") %>%
  mutate(disease = factor(disease, levels = c("Normal","KOA")))
stopifnot(all(!is.na(pd_expr$age_yr)))

## 过滤：去除含NA基因与低表达基因（清除平台伪影如DAZ2）
keep <- rowSums(!is.na(E_all)) == ncol(E_all) & rowMeans(E_all, na.rm = TRUE) > 2
log_msg("基因过滤: ", sum(keep), "/", length(keep), " 保留")
E_f <- E_all[keep, ]

design114 <- model.matrix(~ platform + sex + age_yr * disease, data = pd_expr)
fit_f <- lmFit(E_f[, pd_expr$title], design114) %>% eBayes()
res_inter_bulk <- topTable(fit_f, coef = "age_yr:diseaseKOA", number = Inf, adjust.method = "BH") %>%
  rownames_to_column("gene")
write.csv(res_inter_bulk, "output/tables/Table2_bulk_interaction_genes.csv", row.names = FALSE)

## 模型诊断（补充验证）
age_main <- topTable(fit_f, coef = "age_yr", number = Inf, adjust.method = "BH") %>% rownames_to_column("gene")
dis_main <- topTable(fit_f, coef = "diseaseKOA", number = Inf, adjust.method = "BH") %>% rownames_to_column("gene")
log_msg("年龄主效应FDR<0.05: ", sum(age_main$adj.P.Val < 0.05),
        "；疾病主效应FDR<0.05: ", sum(dis_main$adj.P.Val < 0.05),
        "；交互FDR<0.05: ", sum(res_inter_bulk$adj.P.Val < 0.05),
        "；未校正p<0.01: ", sum(res_inter_bulk$P.Value < 0.01))
save_fig("FigS2_interaction_p_hist", 6, 4, {
hist(res_inter_bulk$P.Value, breaks = 50, main = "Interaction p-value distribution",
     xlab = "P value"); })   # ★v7.4-审稿意见5：去掉默认变量名

## 探索性差异衰老基因（名义p<0.01 + 与scRNA同方向，hypothesis-generating）
deg_inter_explore <- res_inter_bulk %>% filter(P.Value < 0.01)
high_conf <- inner_join(deg_sc %>% select(gene, sc_lfc = log2FoldChange),
                        deg_inter_explore %>% select(gene, slope_inter = logFC, p_inter = P.Value),
                        by = "gene") %>%
  filter(sign(sc_lfc) == sign(slope_inter))
write.csv(high_conf, "output/tables/Table3_high_confidence_genes.csv", row.names = FALSE)
log_msg("高置信基因数(探索性): ", nrow(high_conf))

## ---------------- 6. GSE104782 分级配对验证 ----------------
## 【已实测】xlsx 1600细胞×8列，Cell命名 OA{1-10}_S{0-4}.{n}；1464细胞有Cluster
run_step("GSE104782", {
  counts <- fread("data/GSE104782/GSE104782_allcells_UMI_count.txt.gz", data.table = FALSE)
  rownames(counts) <- counts[[1]]; counts[[1]] <- NULL; counts <- as.matrix(counts)
  anno <- read_xlsx("data/GSE104782/GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx") %>%
    filter(!is.na(Cluster)) %>%
    mutate(patient = str_extract(Cell, "^OA\\d+"),
           grade_num = as.integer(str_extract(Cell, "_S(\\d)\\b", group = 1)),
           severity = ifelse(grade_num <= 1, "Mild", ifelse(grade_num >= 3, "Severe", "Moderate")))
  ov <- mean(anno$Cell %in% colnames(counts))
  if (ov < 0.95) { colnames(counts) <- gsub("-", ".", colnames(counts)); ov <- mean(anno$Cell %in% colnames(counts)) }
  if (ov < 0.95) stop("细胞名匹配率 <95%")
  log_msg("GSE104782 细胞名匹配率: ", round(ov*100,1), "%")
  seu782 <- CreateSeuratObject(counts[, anno$Cell], meta.data = column_to_rownames(anno, "Cell"),
                               min.cells = 3, min.features = 200)
  seu782 <- subset(seu782, subset = nFeature_RNA > 300 & nFeature_RNA < 4000)
  log_msg("GSE104782 QC后细胞数: ", ncol(seu782))
  ## ★pb_id用横杠：AggregateExpression的identity名下划线会被Seurat替换为横杠导致匹配失败
  seu782$pb_id <- paste(seu782$patient, seu782$severity, sep = "-")
  pb782 <- AggregateExpression(seu782, group.by = "pb_id", return.seurat = TRUE)
  mt782 <- seu782@meta.data %>% distinct(pb_id, patient, severity)
  pb782$patient  <- mt782$patient[match(colnames(pb782), mt782$pb_id)]
  pb782$severity <- mt782$severity[match(colnames(pb782), mt782$pb_id)]
  stopifnot(all(!is.na(pb782$severity)))
  keep782 <- pb782$severity %in% c("Mild","Severe")
  log_msg("pseudobulk单元数: ", sum(keep782), "（应为20）")
  dds782 <- DESeqDataSetFromMatrix(GetAssayData(pb782[, keep782], layer = "counts"),
                                   pb782@meta.data[keep782, ], design = ~ patient + severity)
  dds782$severity <- relevel(factor(dds782$severity), ref = "Mild")
  res782 <- DESeq(dds782) %>% results(contrast = c("severity","Severe","Mild")) %>%
    as.data.frame() %>% rownames_to_column("gene") %>%
    filter(padj < 0.05, abs(log2FoldChange) > 0.5)
  write.csv(res782, "output/tables/TableS4_GSE104782_paired_severity.csv", row.names = FALSE)
  cross_valid <- inner_join(deg_sc %>% select(gene, sc_lfc = log2FoldChange),
                            res782 %>% select(gene, lfc_104782 = log2FoldChange), by = "gene") %>%
    mutate(direction_consistent = sign(sc_lfc) == sign(lfc_104782))
  write.csv(cross_valid, "output/tables/Table4_cross_validation.csv", row.names = FALSE)
  log_msg("GSE104782交叉验证: ", nrow(cross_valid), "基因，方向一致率 ",
          round(mean(cross_valid$direction_consistent)*100,1), "%")
})

## ---------------- 7. 可视化 ----------------
save_fig("Fig1_volcano_scRNA_disease", 8, 7, {
print(EnhancedVolcano(res_dis, lab = rownames(res_dis), x = "log2FoldChange", y = "padj",
      title = "KOA vs Normal (GSE169454, age-confounded)")); })
vsd <- vst(dds, blind = FALSE)
top_genes <- deg_sc$gene[1:min(40, nrow(deg_sc))]
mat <- t(scale(t(assay(vsd)[top_genes, ])))
## ★v7.4-审稿意见7：列名标注供体ID+疾病
colnames(mat) <- paste0(colData(dds)$donor_id, " (", colData(dds)$disease, ")")
ha <- HeatmapAnnotation(
  disease = factor(as.character(colData(dds)$disease), levels = c("Normal","KOA")),
  col = list(disease = c("Normal"="#00A087","KOA"="#E64B35")))
save_fig("Fig3_heatmap_disease", 8.5, 9, {
print(Heatmap(mat, top_annotation = ha, name = "z-score",
              show_column_names = TRUE, column_names_gp = gpar(fontsize = 8),
              column_names_rot = 45))
})

plot_bulk_trend <- function(g) {
  p_g <- res_inter_bulk$P.Value[res_inter_bulk$gene == g]
  tibble(age = pd_expr$age_yr, disease = pd_expr$disease, expr = E_f[g, pd_expr$title]) %>%
    ggplot(aes(age, expr, color = disease)) +
    geom_point(size = 2.5) + geom_smooth(method = "lm") +
    scale_color_manual(values = c("Normal" = "#00A087", "KOA" = "#E64B35")) +
    labs(title = g, x = "Age (years)", y = "Expression", color = NULL,
         subtitle = paste0("age × disease interaction p = ", signif(p_g, 2)))  # ★v7.4-审稿意见4a
}
save_fig("Fig2_bulk_age_trends", 12, 7, {
print(wrap_plots(lapply(high_conf$gene[1:min(6, nrow(high_conf))], plot_bulk_trend),
                 ncol = 3, guides = "collect") &                        # ★ 图例收集
      theme(legend.position = "right"))
})

## Fig4 重画：Normal 左、KOA 右
plot_disease_box <- function(g) {
  padj_g <- deg_sc$padj[deg_sc$gene == g]
  tibble(disease = factor(as.character(colData(dds)$disease), levels = c("Normal","KOA")),
         expr = assay(vsd)[g, ]) %>%
    ggplot(aes(disease, expr, fill = disease)) +
    geom_boxplot() + geom_jitter(width = .1) +
    scale_fill_manual(values = c("Normal"="#00A087","KOA"="#E64B35")) +
    labs(title = g, y = "vst expression", x = NULL,
         subtitle = paste0("padj = ", formatC(padj_g, format = "e", digits = 1))) +  # ★v7.4-审稿意见4b
    theme(legend.position = "none")
}
save_fig("Fig4_pseudobulk_top6", 10, 7, {
print(wrap_plots(lapply(deg_sc$gene[1:min(6, nrow(deg_sc))], plot_disease_box), ncol = 3))
})

## 0. 先把被剔除的cluster 5标记出来（仅作图用，不影响已完成的分析）
merged <- RenameIdents(merged, "5" = "LowQ(removed)")
group_cols <- c("FC"="#4DBBD5","HomC"="#00A087","preHTC"="#E64B35",
                "EffC"="#F39B7F","RegC"="#B09C85","LowQ(removed)"="grey85")

## Fig1a: 细胞群注释UMAP（全部细胞，显示被剔除群）
save_fig("Fig1a_umap_annotated", 9, 6.5, {
print(DimPlot(merged, reduction = "umap", label = TRUE, repel = TRUE, cols = group_cols) +
      ggtitle("Chondrocyte subpopulations (GSE169454)") +
      theme(plot.title = element_text(margin = margin(b = 8))))          # ★ 标题下边距
})

merged_plot <- subset(merged, idents = "LowQ(removed)", invert = TRUE)
save_fig("Fig1a_01umap_annotated", 8.5, 6.5, {
print(DimPlot(merged_plot, reduction = "umap", label = TRUE, repel = TRUE,
              cols = group_cols[names(group_cols) != "LowQ(removed)"]) +
      ggtitle("Chondrocyte subpopulations (GSE169454)"))
})

## Fig1b: 按疾病分面（一眼看出preHTC/EffC区域被KOA细胞占据）
merged$disease <- factor(merged_plot$disease, levels = c("Normal","KOA"))
save_fig("Fig1b_umap_by_disease", 12.5, 6, {
print(DimPlot(merged_plot, reduction = "umap", split.by = "disease",   # ★v7.4-审稿意见6：去LowQ
              cols = group_cols[names(group_cols) != "LowQ(removed)"]))
})

merged$disease <- factor(merged$disease, levels = c("Normal","KOA"))
save_fig("Fig1b_02umap_by_disease", 12.5, 6, {
print(DimPlot(merged, reduction = "umap", split.by = "disease", 
              cols = group_cols[names(group_cols) != "LowQ(removed)"]))
})


## Fig1c: 亚群构成堆积图（Normal左、KOA右）
count <- dplyr::count; summarise <- dplyr::summarise
group_cols <- c("FC"="#4DBBD5","HomC"="#00A087","preHTC"="#E64B35",
                "EffC"="#F39B7F","RegC"="#B09C85")
comp <- chondro@meta.data %>%
  count(donor_id, disease, celltype = as.character(Idents(chondro))) %>%
  group_by(donor_id) %>% mutate(pct = n / sum(n) * 100) %>%
  mutate(disease = factor(disease, levels = c("Normal","KOA")),
         donor_id = factor(donor_id, levels = paste0("D", 1:7)))
save_fig("Fig1c_composition", 7.5, 5, {
print(ggplot(comp, aes(donor_id, pct, fill = celltype)) +
      geom_col() + coord_flip() +
      facet_wrap(~disease, scales = "free_y") +
      labs(x = NULL, y = "Percentage of chondrocytes (%)", fill = NULL) +
      scale_fill_manual(values = group_cols))
})

## ---------------- 8. 功能富集（GO + SenMayo ORA + GSEA） ----------------
ego_up <- enrichGO(deg_sc %>% filter(log2FoldChange > 0) %>% pull(gene),
                   OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP")
ego_dn <- enrichGO(deg_sc %>% filter(log2FoldChange < 0) %>% pull(gene),
                   OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP")
write.csv(ego_up@result, "output/tables/TableS5_GO_up.csv", row.names = FALSE)
write.csv(ego_dn@result, "output/tables/TableS6_GO_down.csv", row.names = FALSE)

## SenMayo gene set (Saul et al. Nat Commun 2022; 125 human genes).
## Loaded by scripts/00_utils.R with priority: data/ref/senmayo_125_human.txt
## -> original supplementary xlsx -> 39-gene core SASP fallback.
senmayo <- load_senmayo(root)
t2g <- data.frame(term = "SenMayo", gene = senmayo)

## ORA（universe必须是scRNA背景！）+ GSEA（捕捉分布式偏移——主检验）
universe_sc <- rownames(res_dis)
ego_sen_up <- enricher(deg_sc %>% filter(log2FoldChange > 0) %>% pull(gene),
                       TERM2GENE = t2g, universe = universe_sc, pAdjustMethod = "BH")
ego_sen_dn <- enricher(deg_sc %>% filter(log2FoldChange < 0) %>% pull(gene),
                       TERM2GENE = t2g, universe = universe_sc, pAdjustMethod = "BH")
gene_list <- res_dis$stat
names(gene_list) <- rownames(res_dis)
gene_list <- sort(gene_list, decreasing = TRUE)
set.seed(123)   # ★v7.2：置换检验需固定种子，保证TableS7与Fig7数字一致、结果可复现
gsea_sen <- GSEA(gene_list, TERM2GENE = t2g, pAdjustMethod = "BH", minGSSize = 5, eps = 0)
## ★v7.4-审稿意见1：p.adj以科学计数法字符串写入CSV，防止下溢显示为0
gsea_out <- gsea_sen@result
for (cc in c("pvalue","p.adjust","qvalue")) {
  if (is.numeric(gsea_out[[cc]]))
    gsea_out[[cc]] <- formatC(gsea_out[[cc]], format = "e", digits = 3)
}
write.csv(gsea_out, "output/tables/TableS7_GSEA_SenMayo.csv", row.names = FALSE)
log_msg("GSEA(SenMayo): NES=", round(gsea_sen@result$NES[1], 2),
        " p=", signif(gsea_sen@result$p.adjust[1], 3),
        "（ORA阴性而GSEA阳性=SASP分布式上调，方法学上需并列报告）")

## ---------------- 9. 单细胞SASP评分（供体水平，避免假重复） ----------------
chondro <- AddModuleScore(chondro, features = list(senmayo), name = "SenMayo")
sen_by_donor <- chondro@meta.data %>%
  group_by(donor_id, disease) %>%
  summarise(SenMayo = mean(SenMayo1), .groups = "drop") %>%
  mutate(disease = factor(disease, levels = c("Normal","KOA")))   # ★新增：Normal左、KOA右
print(as.data.frame(sen_by_donor))
sen_test <- wilcox.test(SenMayo ~ disease, data = sen_by_donor)
log_msg("SenMayo评分 donor-level wilcox p = ", signif(sen_test$p.value, 3),
        "（n=3v4时最小可达p≈0.057；完全分离时报告效应量+该说明）")
## ★ 新增：效应量计算（AUC + 中位数倍数），放在画图之前
auc_val  <- as.numeric(pROC::auc(sen_by_donor$disease, sen_by_donor$SenMayo))
med_diff <- median(sen_by_donor$SenMayo[sen_by_donor$disease == "KOA"]) /
            median(sen_by_donor$SenMayo[sen_by_donor$disease == "Normal"])
log_msg("SenMayo: AUC = ", round(auc_val, 2),
        "；KOA/Normal中位数倍数 = ", round(med_diff, 1))

## ★新增：FigS12 亚群×SenMayo箱线图
save_fig("FigS12_senmayo_by_subtype", 7, 4, {
print(chondro@meta.data %>%
  mutate(ct = as.character(Idents(chondro)),
         disease = factor(disease, levels = c("Normal","KOA"))) %>%
  ggplot(aes(reorder(ct, SenMayo1, median), SenMayo1, fill = disease)) +
  geom_boxplot(outlier.size = 0.1) +
  coord_flip() +
  scale_fill_manual(values = c("Normal"="#00A087","KOA"="#E64B35"),
                    breaks = c("Normal","KOA")) +
  labs(x = NULL, y = "SenMayo score", fill = NULL))
})

## ★新增：FigS13 SenMayo UMAP FeaturePlot
save_fig("FigS13_senmayo_featureplot", 7, 5.5, {
print(FeaturePlot(chondro, features = "SenMayo1", pt.size = 0.2) +
      scale_color_viridis_c() + labs(title = "SenMayo score"))
})

save_fig("Fig6_senmayo_score", 6, 5, {
print(ggplot(sen_by_donor, aes(disease, SenMayo, fill = disease)) +
      geom_boxplot() + geom_jitter(width = .1) +
      scale_fill_manual(values = c("Normal"="#00A087","KOA"="#E64B35")) +   # ★新增：与Fig1c配色一致
      theme(legend.position = "none",
      plot.title = element_text(size = 11, margin = margin(t = 6, b = 6))) +
      labs(title = paste0("SenMayo score | wilcox p = ", signif(sen_test$p.value, 3),
                    ", AUC = ", round(auc_val, 2),
                    ", median fold = ", round(med_diff, 1), "×"),
     x = NULL, y = "SenMayo score"))
})
write.csv(sen_by_donor, "output/tables/TableS8_SenMayo_by_donor.csv", row.names = FALSE)

## ---------------- 10. MR：cis-eQTL → OA GWAS ----------------
## 依赖：TwoSampleMR/MRInstruments/ieugwasr（Windows手动zip安装，见README）
## ★令牌在 .Renviron（OPENGWAS_JWT=xxx），勿写入脚本
run_step("MR", {
  if (is.null(high_conf) || nrow(high_conf) == 0) { log_msg("!! 无高置信基因，跳过MR"); return(NULL) }
  library(TwoSampleMR); library(MRInstruments)
  if (nzchar(Sys.getenv("OPENGWAS_JWT")))
    httr::set_config(httr::add_headers(Authorization = paste("Bearer", Sys.getenv("OPENGWAS_JWT"))))
  else log_msg("!! 未设置OPENGWAS_JWT，clump将失败")
  data(gtex_eqtl)
  ## 组织名是空格格式（实测），不是下划线
  proxy_tissues <- c("Cells Transformed fibroblasts", "Whole Blood", "Muscle Skeletal")
  exposure_list <- compact(setNames(map(high_conf$gene, function(g) {
    sub <- subset(gtex_eqtl, gene_name == g & tissue %in% proxy_tissues)
    if (nrow(sub) == 0) return(NULL)
    x <- format_gtex_eqtl(sub)
    x$F_stat <- (x$beta.exposure / x$se.exposure)^2
    filter(x, F_stat > 10)
  }), high_conf$gene))
  log_msg("有cis-eQTL工具变量的基因: ", length(exposure_list), "/", nrow(high_conf))
  exposure_clumped <- compact(map(exposure_list, function(x)
    tryCatch(clump_data(x, clump_r2 = 0.001, clump_kb = 10000),
             error = function(e) { log_msg("clump失败(", e$message, ")"); NULL })))
  outcome_ids <- c("ebi-a-GCST007090","ebi-a-GCST007091","ukb-b-14486")   # 膝/髋/全OA
  outcome_dat <- extract_outcome_data(snps = unique(unlist(map(exposure_clumped, ~ .x$SNP))),
                                      outcomes = outcome_ids)
  ## 单SNP友好版：mr()自动按SNP数选方法（1个→Wald ratio）
  mr_results <- map(exposure_clumped, function(exp) {
    dat <- harmonise_data(exp, outcome_dat, action = 2)
    dat <- dat[dat$mr_keep, ]
    if (nrow(dat) == 0) return(NULL)
    list(mr = mr(dat),
         steiger = tryCatch(directionality_test(dat), error = function(e) NULL),
         harmonised = dat)
  }) %>% compact()
  mr_summary <- map_dfr(mr_results, ~ as.data.frame(.x$mr), .id = "gene")
  write.csv(mr_summary, "output/tables/Table5_MR_results.csv", row.names = FALSE)
  log_msg("mr_summary行数: ", nrow(mr_summary), "；方法分布: ",
          paste(names(table(mr_summary$method)), collapse = "/"))

  wr <- mr_summary %>% filter(method %in% c("Wald ratio", "Inverse variance weighted")) %>%
    select(gene, outcome, method, b, se, pval) %>% arrange(pval)
  print(as.data.frame(wr))
  ## 候选：p<0.05 + Steiger方向正确（steiger_df按基因去重，防join膨胀）
  steiger_df <- map_dfr(mr_results, ~ tryCatch(as.data.frame(.x$steiger), error = function(e) NULL), .id = "gene")
  if (nrow(steiger_df) > 0) steiger_df <- steiger_df %>% distinct(gene, .keep_all = TRUE)
  wr_causal <- wr %>% filter(pval < 0.05) %>% distinct(gene, outcome, .keep_all = TRUE)
  if (nrow(steiger_df) > 0)
    wr_causal <- wr_causal %>%
      left_join(steiger_df %>% select(gene, correct_causal_direction), by = "gene") %>%
      filter(is.na(correct_causal_direction) | correct_causal_direction)
  ## ★修正1：方向终检赋值回wr_causal（并写入Table6）
  if (nrow(wr_causal) > 0)
    wr_causal <- wr_causal %>%
      left_join(high_conf %>% select(gene, sc_lfc, slope_inter), by = "gene") %>%
      mutate(direction_match = sign(b) == sign(sc_lfc) | sign(b) == sign(slope_inter))
  write.csv(wr_causal, "output/tables/Table6_MR_causal_genes.csv", row.names = FALSE)
  print(as.data.frame(wr_causal))
  log_msg("MR名义阳性(p<0.05，未校正多重检验): ", nrow(wr_causal), "个组合")

  ## ========== 公共数据：全部Wald ratio检验（Fig5和FigS10共用） ==========
  wr_all <- mr_summary %>% filter(method == "Wald ratio") %>%
    mutate(outcome_id = str_extract(outcome, "ukb-b-14486|GCST007090|GCST007091"),
           lo = b - 1.96 * se, hi = b + 1.96 * se)

  ## ========== 正文 Fig5：5个名义阳性检验的效应量森林图 ==========
  if (nrow(wr_causal) > 0) {
    ## ★修正2：用outcome全名join（wr_causal没有outcome_id列）
    wr_pos <- wr_all %>%
      semi_join(wr_causal %>% select(gene, outcome), by = c("gene", "outcome")) %>%
      left_join(wr_causal %>% select(gene, outcome, direction_match),
                by = c("gene", "outcome"))
    save_fig("Fig5_MR_positive", 7.5, 3.5, {
    print(ggplot(wr_pos, aes(b, paste(gene, outcome_id), color = direction_match)) +
          geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
          geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.8) +
          geom_point(size = 3) +
          scale_color_manual(values = c("TRUE" = "#E64B35", "FALSE" = "grey50"),
                             labels = c("TRUE" = "Direction-consistent", "FALSE" = "Discordant"),
                             na.value = "grey50") +
          labs(x = "Wald ratio β (per SD expression, 95% CI)", y = NULL, color = NULL,
               title = "cis-MR: nominally significant gene–OA associations") +
          theme(legend.position = "right",
          plot.title = element_text(size = 12, margin = margin(t = 6, b = 8))))
    })
    log_msg("Fig5_MR_positive 已生成（", nrow(wr_pos), "个检验）")
  }

  ## ========== 补充 FigS10：全量58检验森林概览 ==========
  save_fig("FigS10_MR_forest_all", 8, 10, {
  print(ggplot(wr_all, aes(b, paste(gene, outcome_id), color = pval < 0.05)) +
        geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
        geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.2) +
        geom_point(size = 2) +
        scale_color_manual(values = c("TRUE" = "#E64B35", "FALSE" = "grey60"),
                           labels = c("TRUE" = "Nominal p < 0.05", "FALSE" = "NS"), name = NULL) +
        labs(x = "Wald ratio β (per SD expression)", y = NULL,
             title = paste0("All ", nrow(wr_all), " cis-MR tests")) +
        theme(legend.position = "top"))
  })
  log_msg("FigS10_MR_forest_all 已生成（", nrow(wr_all), "个检验）")

  ## 关键对象落盘，防会话丢失
  save(mr_results, mr_summary, wr, wr_causal, wr_all, high_conf,
       file = "output/MR_results.RData")
})


## ==================================================================
## 模块 13：CellChat 1.6.1 适配版（Seurat v5 安全：矩阵输入）
## ==================================================================
library(CellChat); library(tidyverse); library(Matrix)
data(CellChatDB.human)

## ---------- 第0步：取样 + 取出标签（在删大对象之前完成） ----------
set.seed(123)
meta_all <- chondro@meta.data %>%
  rownames_to_column("cell") %>%
  mutate(ct = as.character(Idents(chondro)))

## ① CellChat输入：4个共有亚群，每亚群每疾病≤4000
cells_cc <- meta_all %>%
  filter(ct %in% c("FC","HomC","preHTC","RegC")) %>%
  group_by(disease, ct) %>% slice_sample(n = 4000) %>% pull(cell)

## ② 顺手把模块14的tr_obj存盘（之后删chondro也能跑Monocle2）
cells_tr <- meta_all %>%
  group_by(disease, ct) %>% slice_sample(n = 2500) %>% pull(cell)
saveRDS(subset(chondro, cells = cells_tr), "output/tr_obj.rds")
saveRDS(chondro, "output/chondro_backup.rds")          # 保险备份

## ③ 标签与疾病信息按细胞名取出（与cells_cc对齐）
cc_labels  <- meta_all$ct[match(cells_cc, meta_all$cell)]
cc_disease <- meta_all$disease[match(cells_cc, meta_all$cell)]
rm(cells_tr); gc()

## ---------- 第1步：稀疏合并data层 → 过滤基因 → 删大对象 ----------
cc_raw <- subset(chondro, cells = cells_cc)
ly <- grep("^data", Layers(cc_raw, assay = "RNA"), value = TRUE)
mats <- lapply(ly, function(l) GetAssayData(cc_raw, assay = "RNA", layer = l))

## ★补丁1：各层基因数不一致 → 取交集再合并
common_genes <- Reduce(intersect, lapply(mats, rownames))
log_msg("各层基因数: ", paste(sapply(mats, nrow), collapse = ", "),
        " → 交集 ", length(common_genes))
data_in <- do.call(cbind, lapply(mats, function(m) m[common_genes, , drop = FALSE]))
rm(mats, cc_raw); gc()

## 基因过滤：表达>50细胞的基因 ∪ CellChat数据库信号基因（控内存）
sig_genes <- unique(unlist(strsplit(c(as.character(CellChatDB.human$interaction$ligand),
                                      as.character(CellChatDB.human$interaction$receptor)), "_")))
gene.keep <- rownames(data_in)[Matrix::rowSums(data_in > 0) > 50]
data_use  <- data_in[union(gene.keep, intersect(sig_genes, rownames(data_in))), ]
rm(data_in); gc()
log_msg("CellChat矩阵: ", nrow(data_use), "基因 × ", ncol(data_use), "细胞")

## ★补丁2：矩阵列顺序≠cells_cc顺序 → 按细胞名匹配标签（防张冠李戴）
ord <- match(colnames(data_use), cells_cc)
stopifnot(!any(is.na(ord)))
meta_cc <- data.frame(
  labels  = cc_labels[ord],
  disease = cc_disease[ord],
  row.names = colnames(data_use),
  stringsAsFactors = FALSE)
log_msg("标签对齐: Normal ", sum(meta_cc$disease == "Normal"),
        " / KOA ", sum(meta_cc$disease == "KOA"))
print(table(meta_cc$labels, meta_cc$disease))   # 自检：Normal侧preHTC应只有~180个

## 大对象全部清理
rm(list = intersect(c("chondro","merged","objs","pb_fc","fc_cells","seu782","pb782","pb",
           "cc_labels","cc_disease","cells_cc"), ls()))
gc(reset = TRUE)

## ---------- 第2步：1.6.1兼容的CellChat流程（矩阵输入） ----------
run_cellchat <- function(data_mat, meta, group.by = "labels") {
  ## genes × cells 矩阵直接输入，绕开Seurat v5的slot/layer问题
  cc <- createCellChat(object = as.matrix(data_mat), meta = meta, group.by = group.by)
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc) %>%
    identifyOverExpressedGenes() %>%
    identifyOverExpressedInteractions() %>%
    computeCommunProb(population.size = TRUE) %>%   # 两组细胞数不同，必须校正
    filterCommunication(min.cells = 10) %>%
    computeCommunProbPathway() %>%
    aggregateNet()
  cc
}

idx_N <- meta_cc$disease == "Normal"
idx_K <- meta_cc$disease == "KOA"
log_msg("开始计算 Normal（约15-30分钟，静默属正常）...")
cc_N <- run_cellchat(data_use[, idx_N], meta_cc[idx_N, ])
log_msg("Normal完成；开始计算 KOA...")
cc_K <- run_cellchat(data_use[, idx_K], meta_cc[idx_K, ])
save(cc_N, cc_K, meta_cc, file = "output/CellChat_results.RData")
log_msg("CellChat计算完成并已存档")

## ---------- 第3步：比较分析 ----------
object.list <- list(Normal = cc_N, KOA = cc_K)
merged.cc <- mergeCellChat(object.list, add.names = names(object.list))

## 全量互作表
write.csv(subsetCommunication(cc_N), "output/tables/TableS9_CC_Normal.csv", row.names = FALSE)
write.csv(subsetCommunication(cc_K), "output/tables/TableS9_CC_KOA.csv", row.names = FALSE)

## Fig9a: 总体通讯数量/强度差异
## 拆数据 + 小绘图函数
df9a <- bind_rows(
  tibble(disease = "Normal", measure = "Number of inferred interactions",
         value = nrow(subsetCommunication(cc_N))),
  tibble(disease = "KOA",    measure = "Number of inferred interactions",
         value = nrow(subsetCommunication(cc_K))),
  tibble(disease = "Normal", measure = "Interaction strength",
         value = sum(cc_N@net$weight)),
  tibble(disease = "KOA",    measure = "Interaction strength",
         value = sum(cc_K@net$weight))) %>%
  mutate(disease = factor(disease, levels = c("Normal","KOA")))
print(df9a)   # ★自检：应为 346/466、0.592/1.062

mk9a <- function(d, ylab) {
  ggplot(d, aes(disease, value, fill = disease)) +
    geom_col(width = 0.6) +
    geom_text(aes(label = round(value, 3)), vjust = -0.4, size = 3.5) +
    scale_fill_manual(values = c("Normal"="#00A087","KOA"="#E64B35"),
                      breaks = c("Normal","KOA"), name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    scale_x_discrete(breaks = NULL) +          # 删x轴字
    labs(x = NULL, y = ylab) +
    theme_classic() +
    theme(legend.position = "none",
          axis.ticks.x = element_blank())      # 删x轴刻度线
}
p1 <- mk9a(df9a %>% filter(measure == "Interaction strength"), "Interaction strength")
p2 <- mk9a(df9a %>% filter(measure == "Number of inferred interactions"),
           "Number of inferred interactions")
save_fig("Fig9a_CC_overview", 9.5, 4.5, {
print(wrap_plots(p1, p2, nrow = 1, guides = "collect") +
      plot_annotation(title = "Cell-cell communication: Normal vs KOA") &
      theme(legend.position = "right"))
})

desc <- dplyr::desc
## ================= Fig9b：左Normal(绿) 右KOA(红) =================
## Fig9b: 差异通路排序（核心图：看CSF/IGF/SPP1方向）
## ★关键：levels改为 c("KOA","Normal") → Normal 堆在上层 → coord_flip后位于右侧？不对——
## 实际规则：coord_flip 会把堆叠视觉翻转。为确保"左绿右红"，用 levels=c("KOA","Normal")：
## ---------- 补建 df9b（Fig9b 输入） ----------
get_flow <- function(cc) {
  P  <- cc@netP$prob                          # 三维数组：发送者×接收者×通路
  pw <- dimnames(P)[[3]]
  if (is.null(pw)) pw <- cc@netP$pathways
  stopifnot(length(dim(P)) == 3, dim(P)[3] == length(pw), length(pw) > 0)
  tibble(pathway = pw,
         flow = vapply(seq_along(pw), function(i) sum(P[, , i]), numeric(1)))
}

df9b <- inner_join(get_flow(cc_N) %>% rename(Normal = flow),
                   get_flow(cc_K) %>% rename(KOA = flow), by = "pathway") %>%
  mutate(total = Normal + KOA,
         pctN = Normal / total,
         pctK = KOA / total) %>%
  slice_max(total, n = 25) %>%
  mutate(pathway = reorder(pathway, desc(pctK)),     # MK顶 → LAMININ底
         lab_col = ifelse(pctK > pctN, "#E64B35", "#00A087")) %>%
  pivot_longer(c(pctN, pctK), names_to = "grp", values_to = "rel") %>%
  mutate(grp = factor(ifelse(grp == "pctN", "Normal", "KOA"),
                      levels = c("KOA","Normal")))   # 堆叠顺序：试运行后看左右是否满意

## 自检
print(df9b %>% filter(grp == "KOA") %>% arrange(desc(rel)) %>% select(pathway, rel) %>% head(5))
## 预期前5：LAMININ ~0.90, ANGPTL ~0.84, THBS ~0.80, TGFb ~0.76, FN1 ~0.76

## 通路名颜色向量（对齐因子水平顺序）
lab_df <- df9b %>% filter(grp == "Normal") %>% select(pathway, lab_col) %>%
  mutate(pathway = as.character(pathway))
lab_col_vec <- lab_df$lab_col[match(levels(df9b$pathway), lab_df$pathway)]

## ---------- 画图 ----------
save_fig("Fig9b_CC_ranknet", 8.5, 7, {
print(ggplot(df9b, aes(pathway, rel, fill = grp)) +
      geom_col(width = 0.75) +
      coord_flip() +
      geom_hline(yintercept = 0.5, linetype = 2, color = "grey60") +
      scale_fill_manual(values = c("Normal"="#00A087","KOA"="#E64B35"),
                        breaks = c("Normal","KOA"), name = "group") +
      scale_y_continuous(expand = c(0, 0)) +
      labs(x = NULL, y = "Relative information flow") +
      theme_classic() +
      theme(legend.position = "right",
            axis.text.y = element_text(color = lab_col_vec, size = 9)))
})

## Fig9c: SASP相关通路气泡图
sasp_pathways <- c("CSF","IGF","SPP1","TNF","IL6","MIF","BAFF","VISFATIN","TGFb")
sasp_pathways <- sasp_pathways[sasp_pathways %in%
  unique(c(cc_K@netP$pathways, cc_N@netP$pathways))]
log_msg("SASP相关可用通路: ", paste(sasp_pathways, collapse = ", "))
if (length(sasp_pathways) > 0) {
  save_fig("Fig9c_CC_sasp_bubble", 9, 6, {
  print(netVisual_bubble(merged.cc, signaling = sasp_pathways,
                         comparison = c(1,2), angle.x = 45, remove.isolate = TRUE))
  })
}

## TableS9b: SASP配体的通讯概率定量（正文引用数字来源）
sen_lig <- c("CSF1","IGF1","SPP1","IL6","TNF","MIF","TGFB1")
sen_comm <- bind_rows(
  subsetCommunication(cc_K) %>% filter(ligand %in% sen_lig) %>% mutate(disease = "KOA"),
  subsetCommunication(cc_N) %>% filter(ligand %in% sen_lig) %>% mutate(disease = "Normal")
) %>% select(disease, ligand, receptor, source, target, prob, pval) %>% arrange(desc(prob))
write.csv(sen_comm, "output/tables/TableS9b_CC_senescence_ligands.csv", row.names = FALSE)
print(head(as.data.frame(sen_comm), 20))



## ==================================================================
## 模块 14：Monocle3 轨迹分析（v2 定稿：所有已发现bug修复版）
## 安装（首次）：remotes::install_github("cole-trapnell-lab/monocle3")
## ==================================================================
library(monocle3)

## ---------- 第0步：读入tr_obj → 手动单层化 → 二次降采样 ----------
tr_obj <- readRDS("output/tr_obj.rds")

pd <- tr_obj@meta.data
pd$celltype <- as.character(Idents(tr_obj))
pd$disease  <- factor(pd$disease, levels = c("Normal","KOA"))

## 稀疏合并data层（避开JoinLayers爆内存与Seurat v5多层报错）
ly <- grep("^data", Layers(tr_obj, assay = "RNA"), value = TRUE)
mats <- lapply(ly, function(l) GetAssayData(tr_obj, assay = "RNA", layer = l))
common_genes <- Reduce(intersect, lapply(mats, rownames))
expr <- do.call(cbind, lapply(mats, function(m) m[common_genes, , drop = FALSE]))
rm(mats, tr_obj); gc()

## 二次降采样：每 disease×亚群 ≤1500（总量~1.1万，DDRTree/UMAP可行）
set.seed(123)
keep_cells <- pd %>%
  rownames_to_column("cell") %>%
  group_by(disease, celltype) %>% slice_sample(n = 1500) %>% pull(cell)
expr <- expr[, keep_cells]
pd   <- pd[keep_cells, ]
stopifnot(all(colnames(expr) == rownames(pd)))
rm(keep_cells); gc()
log_msg("轨迹输入: ", nrow(expr), "基因 × ", ncol(expr), "细胞")
print(table(pd$celltype, pd$disease))

## ---------- 第1步：基因子集 + 构建CDS ----------
tr_gene_pool <- c(deg_sc$gene[1:3000],
                  c("FRZB","SOX9","COL2A1","COMP","ACAN","MMP13","ADAMTS5",
                    "COL10A1","RUNX2","MMP3","NOS2","TNFAIP6","PTGES","CHI3L1","CILP","IBSP"))
tr_genes_use <- intersect(unique(tr_gene_pool), rownames(expr))
expr_tr <- expr[tr_genes_use, ]
rm(expr); gc()
log_msg("轨迹基因子集: ", nrow(expr_tr), "基因")

cds <- new_cell_data_set(expression_data = expr_tr,
                         cell_metadata = pd,
                         gene_metadata = data.frame(
                           gene_short_name = rownames(expr_tr),
                           row.names = rownames(expr_tr)))
rm(expr_tr, pd); gc()

## ---------- 第2步：预处理 → UMAP → 学图 → 拟时序 ----------
set.seed(123)
cds <- preprocess_cds(cds, num_dim = 30, verbose = TRUE)
cds <- reduce_dimension(cds, reduction_method = "UMAP", verbose = TRUE)
cds <- cluster_cells(cds, reduction_method = "UMAP")
cds <- learn_graph(cds, use_partition = FALSE)

## 命令行指定根：Normal侧HomC（稳态起点，可复现）
root_cells <- colnames(cds)[colData(cds)$celltype == "HomC" &
                            colData(cds)$disease == "Normal"][1:20]
cds <- order_cells(cds, root_cells = root_cells)

## ★pseudotime双保险提取（此版本存principal_graph_aux而非colData）
if (!"pseudotime" %in% names(colData(cds)))
  colData(cds)$pseudotime <- cds@principal_graph_aux$UMAP$pseudotime

## ★SenMayo评分直接在cds上计算（tr_obj无此列；基因集均值与Fig6尺度不同，
##   仅用于轨迹内相关性，正文数字仍以模块9的AddModuleScore为准）
if (!exists("senmayo"))
  senmayo <- load_senmayo(root)
sen_in <- intersect(senmayo, rownames(cds))
log_msg("SenMayo基因落在轨迹子集: ", length(sen_in), "/", length(senmayo))
colData(cds)$SenMayo1 <- as.numeric(Matrix::colMeans(assay(cds[sen_in, ], "counts")))

stopifnot(all(c("celltype","disease","SenMayo1","pseudotime") %in% names(colData(cds))),
          !any(is.na(colData(cds)$pseudotime)),
          !any(is.na(colData(cds)$SenMayo1)))
save(cds, file = "output/monocle3_cds.RData")
log_msg("Monocle3轨迹构建完成")

## ---------- 第3步：出图 ----------
## Fig10a: plot_cells（★参数名 color_cells_by；关掉分组标签避免报错）
save_fig("Fig10a_trajectory", 14, 4.5, {
print(wrap_plots(
  monocle3::plot_cells(cds, color_cells_by = "celltype",
                       label_cell_groups = FALSE, cell_size = 0.5) +
    scale_color_manual(values = c("FC"="#4DBBD5","HomC"="#00A087","preHTC"="#E64B35",
                                  "EffC"="#F39B7F","RegC"="#B09C85")),  # ★v7.4-审稿意见2
  monocle3::plot_cells(cds, color_cells_by = "disease", cell_size = 0.5,
                       label_cell_groups = FALSE) +
    scale_color_manual(values = c("Normal"="#00A087","KOA"="#E64B35")),
  monocle3::plot_cells(cds, color_cells_by = "pseudotime",
                       label_cell_groups = FALSE, cell_size = 0.5),
  ncol = 3))
})

## Fig10b: 手动ggplot（plot_genes_in_pseudotime无color_by参数，弃用）
tr_genes <- c("FRZB","SOX9","COL2A1","COMP","MMP13","ADAMTS5","COL10A1","RUNX2")
tr_genes <- tr_genes[tr_genes %in% rownames(cds)]
em <- as.matrix(assay(cds[tr_genes, ], "counts"))
gg <- do.call(rbind, lapply(tr_genes, function(g) {
  data.frame(gene = g, pseudotime = colData(cds)$pseudotime,
             expr = as.numeric(em[g, ]),
             disease = factor(colData(cds)$disease, levels = c("Normal","KOA")))
}))
save_fig("Fig10b_trajectory_genes", 11, 6, {
print(ggplot(gg, aes(pseudotime, expr, color = disease)) +
      geom_point(size = .4, alpha = .3) +
      geom_smooth(method = "loess", se = FALSE) +
      facet_wrap(~gene, scales = "free_y", ncol = 4) +
      scale_color_manual(values = c("Normal"="#00A087","KOA"="#E64B35")) +
      labs(x = "Pseudotime", y = "Expression", color = NULL) +
      theme(legend.position = "top"))
})

## ---------- 第4步：核心统计 ----------
pt <- data.frame(pseudotime = colData(cds)$pseudotime,
                 disease    = factor(colData(cds)$disease, levels = c("Normal","KOA")),
                 celltype   = colData(cds)$celltype,
                 senmayo    = colData(cds)$SenMayo1)
write.csv(pt, "output/tables/TableS10_pseudotime.csv", row.names = FALSE)

## 亚群内比较（消除构成混杂——审稿人必问，方法学要点）
pt_summary <- pt %>%
  filter(celltype %in% c("FC","preHTC")) %>%
  group_by(celltype, disease) %>%
  summarise(median_pt = median(pseudotime, na.rm = TRUE),
            mean_senmayo = mean(senmayo, na.rm = TRUE), n = n(), .groups = "drop")
print(as.data.frame(pt_summary))
write.csv(pt_summary, "output/tables/TableS10b_pseudotime_by_subtype.csv", row.names = FALSE)

pt_test <- wilcox.test(pseudotime ~ disease, data = pt %>% filter(celltype == "preHTC"))
pt_cor  <- cor.test(pt$pseudotime, pt$senmayo, method = "spearman")
log_msg("preHTC内拟时序 wilcox p = ", signif(pt_test$p.value, 3),
        "；拟时序×SenMayo rho = ", round(unname(pt_cor$estimate), 2),
        " (p = ", signif(pt_cor$p.value, 3), ")")

save_fig("Fig10c_pseudotime_density", 11, 4.5, {
print(wrap_plots(
  ggplot(pt, aes(pseudotime, fill = disease)) +
    geom_density(alpha = .6) +
    scale_fill_manual(values = c("Normal"="#00A087","KOA"="#E64B35")) +
    labs(title = "Pseudotime by disease", x = "Pseudotime", y = "Density", fill = NULL),
  ggplot(pt, aes(pseudotime, senmayo, color = disease)) +
    geom_point(size = .6, alpha = .4) + geom_smooth(method = "loess") +
    scale_color_manual(values = c("Normal"="#00A087","KOA"="#E64B35")) +
    labs(title = paste0("SenMayo along pseudotime | rho = ",
                        round(unname(pt_cor$estimate), 2)),
         x = "Pseudotime", y = "SenMayo score", color = NULL),
  ncol = 2))
})

save(pt, pt_summary, pt_test, pt_cor, file = "output/pseudotime_results.RData")


## ==================================================================
## 模块 15：coloc 共定位（DBNL / USF1）—— 最终定稿
## eQTL → coloc_data/ 本地CSV（GTEx v8显著cis-eQTL，已备好）
## GWAS → OpenGWAS 按rsID提取（兼容您的ieugwasr版本）
## 判读 → PP.H4 > 0.75 = 共定位成立
## ==================================================================
library(coloc); library(ieugwasr); library(org.Hs.eg.db); library(tidyverse)

coloc_genes <- c("DBNL","USF1")

## ---------- 第1步：coords/ensg_map 自检（丢失则离线重建） ----------
if (!exists("coords") || !exists("ensg_map")) {
  ensg_map <- mapIds(org.Hs.eg.db, keys = coloc_genes,
                     column = "ENSEMBL", keytype = "SYMBOL")
  if (!requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE))
    BiocManager::install("TxDb.Hsapiens.UCSC.hg38.knownGene")
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  entrez_map <- mapIds(org.Hs.eg.db, keys = coloc_genes,
                       column = "ENTREZID", keytype = "SYMBOL")
  gr <- genes(TxDb.Hsapiens.UCSC.hg38.knownGene)[as.character(entrez_map)]
  coords <- tibble(
    hgnc_symbol     = coloc_genes,
    ensembl_gene_id = unname(ensg_map),
    chromosome_name = gsub("^chr", "", as.character(seqnames(gr))),
    start_position  = start(gr),
    end_position    = end(gr))
  log_msg("coords/ensg_map 已重建")
}

## ---------- 第2步：共定位函数 ----------
GwasId <- "ukb-b-14486"; GwasN <- 462933; GwasS <- 38472/462933   # 全OA；换结局改此三行
EqtlN  <- c(Fibroblasts = 483, WholeBlood = 670)                   # GTEx v8各组织样本量

run_coloc <- function(gene, tissue_name) {
  log_msg(gene, " | ", tissue_name)

  ## eQTL：本地CSV（GTEx alt等位基因为效应等位；SE由p值重建：se=|β|/|Z|）
  eq <- read.csv(paste0("coloc_data/eQTL_", gene, "_", tissue_name, ".csv"),
                 stringsAsFactors = FALSE)
  if (nrow(eq) < 10) { log_msg("!! eQTL仅", nrow(eq), "条，跳过"); return(NULL) }
  eq <- eq %>%
    mutate(se_e = abs(beta) / pmax(abs(qnorm(pval / 2)), 0.5)) %>%
    filter(is.finite(se_e), se_e > 0)

  ## GWAS：按eQTL的rsID列表提取
  gw <- tryCatch(ieugwasr::associations(variants = eq$snp, id = GwasId, proxies = 0),
                 error = function(e) { log_msg("GWAS提取失败: ", e$message); NULL })
  if (is.null(gw) || nrow(gw) < 10) {
    log_msg("!! GWAS提取不足(", ifelse(is.null(gw), 0, nrow(gw)), "条)，跳过"); return(NULL)
  }

  ## 列名自适应（不同ieugwasr版本返回列名不同）
  rsid_col <- intersect(c("rsid","variant","snp","name"), names(gw))[1]
  ea_col   <- intersect(c("effect_allele","ea"), names(gw))[1]
  oa_col   <- intersect(c("other_allele","nea","oa"), names(gw))[1]
  p_col    <- intersect(c("p","pval","p_value"), names(gw))[1]

  ## 按rsid合并 + 等位基因方向校验（防flip）
  locus <- gw %>%
    transmute(snp = .data[[rsid_col]],
              beta_g = beta, se_g = se, p_g = .data[[p_col]], maf_g = eaf,
              gw_eff = .data[[ea_col]], gw_oth = .data[[oa_col]]) %>%
    inner_join(eq %>% select(snp, beta_e = beta, se_e, p_e = pval,
                             eq_ref = ref, eq_alt = alt), by = "snp") %>%
    mutate(flip = case_when(
      toupper(eq_alt) == toupper(gw_eff) & toupper(eq_ref) == toupper(gw_oth) ~ 1L,
      toupper(eq_alt) == toupper(gw_oth) & toupper(eq_ref) == toupper(gw_eff) ~ -1L,
      TRUE ~ 0L)) %>%
    filter(flip != 0L) %>%
    mutate(beta_e = beta_e * flip,
           MAF = coalesce(maf_g, 0.3))
  log_msg(gene, " | ", tissue_name, " 共定位SNP数: ", nrow(locus),
          "（eQTL侧", nrow(eq), "条，GWAS侧", nrow(gw), "条）")
  if (nrow(locus) < 10) return(NULL)

  res <- coloc.abf(
    dataset1 = list(beta = locus$beta_e, varbeta = locus$se_e^2,
                    N = EqtlN[[tissue_name]], type = "quant",
                    snp = locus$snp, MAF = locus$MAF),
    dataset2 = list(beta = locus$beta_g, varbeta = locus$se_g^2,
                    N = GwasN, type = "cc", s = GwasS,
                    snp = locus$snp, MAF = locus$MAF))

  ## ★关键修复：coloc 5.x 的summary元素名带".abf"后缀，先统一去后缀再索引
  s <- res$summary
  names(s) <- gsub("\\.abf$", "", names(s))
  tibble(gene = gene, tissue = tissue_name, nsnps = nrow(locus),
         PP.H3 = unname(s["PP.H3"]),
         PP.H4 = unname(s["PP.H4"]),
         colocalized = unname(s["PP.H4"]) > 0.75)
}

## ---------- 第3步：循环：2基因 × 2组织 ----------
tissue_names <- c("Fibroblasts", "WholeBlood")
coloc_results <- map_dfr(coloc_genes, function(g)
  map_dfr(tissue_names, function(t)
    tryCatch(run_coloc(g, t),
             error = function(e) { log_msg("coloc失败(", g, "/", t, "): ", e$message); NULL })))

## ---------- 第4步：输出与存档 ----------
write.csv(coloc_results, "output/tables/TableS11_coloc.csv", row.names = FALSE)
print(as.data.frame(coloc_results))
log_msg("coloc完成: ", sum(coloc_results$colocalized, na.rm = TRUE),
        " 个基因×组织通过 PP.H4 > 0.75")
save(coloc_results, file = "output/coloc_results.RData")
## ========== Fig7: GSEA(SenMayo) 富集曲线（复用模块8的gsea_sen，保证数字一致） ==========
save_fig("Fig7_GSEA_SenMayo_curve", 7, 5.5, {
print(gseaplot2(gsea_sen, geneSetID = 1,
                title = paste0("SenMayo | NES = ", round(gsea_sen@result$NES[1], 2),
                               ", p.adj = ", formatC(gsea_sen@result$p.adjust[1],
                                                      format = "e", digits = 2))))
})
file.size("output/figures/Fig7_GSEA_SenMayo_curve.pdf")


##跨数据集复现散点图
## ★v7.4-审稿意见3：补Spearman ρ
rho_8 <- cor.test(cross_valid$sc_lfc, cross_valid$lfc_104782, method = "spearman")
log_msg("Fig8 Spearman rho = ", round(unname(rho_8$estimate), 2),
        " (p = ", signif(rho_8$p.value, 2), ")")
save_fig("Fig8_replication_scatter", 6, 5.5, {
print(ggplot(cross_valid, aes(sc_lfc, lfc_104782, color = direction_consistent)) +
      geom_point(size = 2, alpha = 0.7) +
      geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey40") +
      geom_hline(yintercept = 0, color = "grey80") + geom_vline(xintercept = 0, color = "grey80") +
      scale_color_manual(values = c("TRUE"="#E64B35","FALSE"="grey70"),
                         labels = c("TRUE"="Consistent","FALSE"="Discordant")) +
      labs(x = "scRNA disease log2FC (GSE169454)",
     y = "Paired severity log2FC (GSE104782)",
     color = NULL,
     title = paste0("Cross-dataset replication (n = ", nrow(cross_valid), ")"),
     subtitle = paste0("direction consistency = ",
                       round(mean(cross_valid$direction_consistent)*100, 1), "%",
                       ", Spearman rho = ", round(unname(rho_8$estimate), 2))))
})

#GO 富集条形图（补充材料）
## GO 富集条形图（补充材料）：上下排布，各享整行宽度
p_up <- barplot(ego_up, showCategory = 8) +
  ggtitle("Up-regulated in KOA") +
  theme(axis.text.x = element_text(size = 8),
        plot.title = element_text(size = 13, face = "bold"))
p_dn <- barplot(ego_dn, showCategory = 8) +
  ggtitle("Down-regulated in KOA") +
  theme(axis.text.x = element_text(size = 8),
        plot.title = element_text(size = 13, face = "bold"))

save_fig("FigS9_GO_barplot", 9, 10, {
print(p_up / p_dn)     # 上下排布：每个面板独占整行，Count 轴不再拥挤
})

file.size("output/figures/FigS9_GO_barplot.pdf")   # 验证非0


## ---------------- 12. 结束：关键对象存档（供画图/写作会话直接加载） ----------------
save(res_dis, deg_sc, dds, high_conf, cross_valid, gsea_sen, sen_by_donor, coloc_results,
     sen_test, auc_val, med_diff, ego_up, ego_dn, pd_expr, E_f,
     file = "output/key_results.RData")
log_msg("key_results.RData 已保存")
log_msg("========== 流程结束 (v7.6) ==========")
