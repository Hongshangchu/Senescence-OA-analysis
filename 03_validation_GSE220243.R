#!/usr/bin/env Rscript
## =====================================================================
## 03_validation_GSE220243.R
## Independent-cohort validation: is the SenMayo senescence program
## enriched in fibrocartilage (FC) and effector (EffC)-like chondrocytes?
##
## Context
##   In the discovery cohort (GSE169454; 56,215 chondrocytes, 3 normal /
##   4 KOA donors) SenMayo module scores were highest in FC and the
##   OA-specific EffC compartment.  This script tests the same hypothesis
##   in an independent single-cell cohort, GSE220243, analysed in
##   Kim Y, Jung G, Han S. CARTILAGE 2026, doi:10.1177/19476035261481078
##   (72,616 chondrocytes from 11 samples: 6 normal, 5 OA).
##
## Design
##   Because the public object may or may not carry the authors' cell-type
##   labels, the primary tests are annotation-free:
##     (i)   cluster-level: Spearman correlation between mean SenMayo
##           score and mean FC-module score (and mean EffC-module score)
##           across clusters;
##     (ii)  cell-level (descriptive; cells within a donor are not
##           independent): one-sided Wilcoxon comparing SenMayo scores in
##           FC-like vs non-FC-like cells, and EffC-like vs non-EffC-like
##           cells, where "FC-like" = top tertile of the FC module score
##           and "EffC-like" = top tertile of the EffC module score.
##   If a cell-type / condition annotation is present (see --help), the
##   script additionally reports the label-based test and, if OA/normal
##   is available, the donor-level disease contrast (median fold change
##   and AUC), mirroring the discovery-cohort statistics.
##
##   FC module  : COL1A1, COL1A2          (manuscript FC markers)
##   EffC module: ADAMTS5, CASP3          (manuscript EffC markers)
##   SenMayo    : 125-gene human set (Saul et al. 2022; data/ref/)
##
## Usage
##   Rscript scripts/03_validation_GSE220243.R [data_dir]
##   default data_dir = data/GSE220243 (relative to the repo root)
##
## Accepted input layouts (auto-detected; only one is needed):
##   1. <data_dir>/GSE220243_seurat.rds        a Seurat object
##      (recommended; requires Seurat)
##   2. <data_dir>/GSE220243.h5ad              AnnData object
##      (requires SeuratDisk; Seurat::LoadH5AD)
##   3. <data_dir>/10x/<sample>/{barcodes,features,matrix}.mtx.gz
##      per-sample 10x directories (matrix.mtx.gz / features.tsv.gz /
##      barcodes.tsv.gz, or genes.tsv instead of features.tsv)
##   4. <data_dir>/matrix.mtx.gz + <data_dir>/barcodes.tsv.gz +
##      <data_dir>/features.tsv.gz (+ optional meta.tsv)
##      a single 10x-format counts matrix; meta.tsv (if present) must
##      contain the cell barcodes as row names and, where available,
##      columns: donor_id / donor / sample; condition / disease / group;
##      cell_type / annotation / cluster_name
##
## Outputs (created under the repo root)
##   output/GSE220243/GSE220243_validation_stats.csv
##   output/GSE220243/GSE220243_senmayo_by_cluster.csv
##   output/figures/GSE220243/FigS11_GSE220243_senmayo_umap.pdf      (if ggplot2)
##   output/figures/GSE220243/FigS12_GSE220243_senmayo_fc_effc.pdf   (if ggplot2)
##   output/logs/validation_GSE220243_<timestamp>.log
## =====================================================================

## ---------------------------------------------------------------------
## 0. Setup
## ---------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath("../")
if (!file.exists(file.path(root, "data", "ref"))) root <- getwd()
source(file.path(root, "scripts", "00_utils.R"))
root <- repo_root()

data_dir <- if (length(args) >= 1L) args[1] else file.path(root, "data", "GSE220243")
if (!dir.exists(data_dir)) {
  stop("GSE220243 data directory not found: ", data_dir, "\n",
       "Please download the dataset (GEO series GSE220243) and place it ",
       "under data/GSE220243/ as described in data/README.md, e.g.\n",
       "  data/GSE220243/GSE220243_seurat.rds\n",
       "or per-sample 10x directories under data/GSE220243/10x/<sample>/.")
}

for (dd in c(file.path("output", "GSE220243"),
             file.path("output", "figures", "GSE220243"),
             file.path("output", "logs")))
  dir.create(file.path(root, dd), showWarnings = FALSE, recursive = TRUE)
log_file <- file.path(root, "output", "logs",
                      sprintf("validation_GSE220243_%s.log",
                              format(Sys.time(), "%Y%m%d_%H%M%S")))
log_msg <- make_logger(log_file)
log_msg("========== 03_validation_GSE220243.R: start ==========")
log_msg("Data directory:", data_dir)

if (!requireNamespace("Seurat", quietly = TRUE))
  stop("This script requires the Seurat package (>= v4). ",
       "Install with: install.packages('Seurat')")
library(Seurat)
if (!requireNamespace("harmony", quietly = TRUE))
  log_msg("harmony not installed -> donor effects will not be batch-corrected ",
          "(results still valid, but see README for a recommended install).")

senmayo <- read_symbol_file(file.path(root, "data", "ref", "senmayo_125_human.txt"))
fc_markers  <- c("COL1A1", "COL1A2")
effc_markers <- c("ADAMTS5", "CASP3")

## ---------------------------------------------------------------------
## 1. Load the cohort (auto-detect layout)
## ---------------------------------------------------------------------
rds_path <- file.path(data_dir, "GSE220243_seurat.rds")
h5ad_path <- file.path(data_dir, "GSE220243.h5ad")
tenx_dir <- file.path(data_dir, "10x")
mtx_path <- file.path(data_dir, "matrix.mtx.gz")
meta_path <- file.path(data_dir, "meta.tsv")

load_obj <- NULL
if (file.exists(rds_path)) {
  log_msg("Loading Seurat object:", rds_path)
  load_obj <- readRDS(rds_path)
} else if (file.exists(h5ad_path)) {
  if (!requireNamespace("SeuratDisk", quietly = TRUE))
    stop("GSE220243.h5ad found but SeuratDisk is not installed. ",
         "Install with: remotes::install_github('mojaveazure/seurat-disk')")
  log_msg("Loading AnnData:", h5ad_path)
  load_obj <- SeuratDisk::LoadH5AD(h5ad_path)
} else if (dir.exists(tenx_dir)) {
  samples <- list.dirs(tenx_dir, recursive = FALSE, full.names = TRUE)
  if (!length(samples))
    stop("data/GSE220243/10x/ exists but contains no sample subdirectories.")
  log_msg("Loading per-sample 10x matrices (", length(samples), " samples)")
  objs <- lapply(samples, function(s) {
    smp <- basename(s)
    m <- tryCatch(Read10X(s), error = function(e) stop("Read10X failed for ", s, ": ", e$message))
    CreateSeuratObject(counts = m, project = smp, min.cells = 3, min.features = 200)
  })
  names(objs) <- basename(samples)
  load_obj <- merge(objs[[1]], y = objs[-1],
                    add.cell.ids = names(objs), project = "GSE220243")
  load_obj[["orig.ident"]] <- factor(Idents(load_obj))
} else if (file.exists(mtx_path) && file.exists(meta_path)) {
  log_msg("Loading single 10x matrix + meta.tsv")
  m <- Read10X(data.dir = data_dir)   # expects matrix.mtx.gz / features / barcodes
  meta <- read.delim(meta_path, sep = "\t", row.names = 1,
                     stringsAsFactors = FALSE, check.names = FALSE)
  load_obj <- CreateSeuratObject(counts = m, meta.data = meta,
                                 min.cells = 3, min.features = 200)
} else {
  stop("No supported input found under ", data_dir, ". ",
       "See data/README.md for the accepted layouts ",
       "(rds / h5ad / per-sample 10x dirs / single matrix + meta).")
}

## Unify feature names: Seurat objects from different sources can use
## either symbol or Ensembl IDs; if symbols are absent, try the object's
## own conversion capability and warn.
if (!all(c("COL1A1", "COL1A2", "ADAMTS5", "CASP3") %in% rownames(load_obj)))
  log_msg("WARNING: expected marker/senescence genes not all found in the ",
          "object feature names; check that GSE220243 was downloaded with ",
          "gene symbols (see data/README.md).")

## If the object carries no condition column but the sample names encode the
## disease (e.g. GSE220243: CartNorm1..6 / CartOA1..6), derive it
## automatically so the donor-level OA vs Normal contrast (4.4) can run.
cond_col0 <- intersect(c("condition", "disease", "group", "status", "diagnosis"),
                       colnames(load_obj@meta.data))
if (!length(cond_col0)) {
  smp <- as.character(load_obj$orig.ident)
  oa  <- grepl("OA", smp) & !grepl("Norm", smp)
  nrm <- grepl("Norm", smp)
  if (any(oa) && any(nrm)) {
    load_obj$condition <- ifelse(oa, "OA", ifelse(nrm, "Normal", NA))
    log_msg("Derived 'condition' from sample names (", sum(oa),
            " OA / ", sum(nrm), " Normal)")
  } else {
    log_msg("No condition column and sample names do not encode OA/Normal; ",
            "disease contrast (4.4) will be skipped.")
  }
}

## ---------------------------------------------------------------------
## 2. QC + normalization + clustering (mirrors the discovery pipeline)
## ---------------------------------------------------------------------
load_obj[["percent.mt"]] <- PercentageFeatureSet(load_obj, pattern = "^MT-")
log_msg("Cells before QC:", ncol(load_obj))
load_obj <- subset(load_obj, subset = nFeature_RNA > 500 & nFeature_RNA < 6000 &
                     percent.mt < 20)
log_msg("Cells after QC:", ncol(load_obj))

load_obj <- NormalizeData(load_obj, normalization.method = "LogNormalize",
                          scale.factor = 10000)
load_obj <- FindVariableFeatures(load_obj, selection.method = "vst", nfeatures = 2000)
load_obj <- ScaleData(load_obj)
load_obj <- RunPCA(load_obj, npcs = 30, verbose = FALSE)

## Batch correction by donor if a donor column exists and harmony is installed
donor_col <- intersect(c("donor_id", "donor", "sample", "orig.ident"),
                       colnames(load_obj@meta.data))
if (length(donor_col) && requireNamespace("harmony", quietly = TRUE)) {
  log_msg("Harmony correction on:", donor_col[1])
  library(harmony)   # registers the RunHarmony S4 generic
  ## harmony's Seurat interface has used both naming schemes across
  ## versions (reduction.use/dims.use vs reduction/dims); probe the
  ## installed signature instead of hard-coding one.
  hf <- tryCatch(names(formals(get("RunHarmony.Seurat", asNamespace("harmony")))),
                 error = function(e) character(0))
  args_use <- list(object = load_obj, group.by.vars = donor_col[1])
  if ("dims.use" %in% hf) args_use$dims.use <- 1:30 else args_use$dims <- 1:30
  if ("reduction.use" %in% hf) args_use$reduction.use <- "pca" else args_use$reduction <- "pca"
  load_obj <- do.call(harmony::RunHarmony, args_use)
  reduc <- "harmony"; dims <- 1:30
} else {
  if (length(donor_col))
    log_msg("Donor column found (", donor_col[1], ") but harmony not installed; ",
            "proceeding with merged PCA (no batch correction).")
  else
    log_msg("No donor column detected; proceeding with merged PCA.")
  reduc <- "pca"; dims <- 1:30
}

load_obj <- FindNeighbors(load_obj, reduction = reduc, dims = dims)
load_obj <- FindClusters(load_obj, resolution = 0.5)
load_obj <- RunUMAP(load_obj, reduction = reduc, dims = dims, verbose = FALSE)
log_msg("Clusters found:", length(levels(Idents(load_obj))))

## ---------------------------------------------------------------------
## 3. Module scores (SenMayo, FC, EffC)
## ---------------------------------------------------------------------
mods <- list(senmayo = senmayo, fc = fc_markers, effc = effc_markers)
for (nm in names(mods)) {
  g <- mods[[nm]]
  present <- intersect(g, rownames(load_obj))
  if (length(present) < length(g) * 0.5)
    stop("Too few module genes present (", length(present), "/", length(g),
         " for ", nm, "); check feature naming.")
  load_obj <- AddModuleScore(load_obj, features = list(present),
                             name = paste0("mod_", nm), ctrl = 100)
}
names <- c(SenMayo = "mod_senmayo1", FC = "mod_fc1", EffC = "mod_effc1")

## ---------------------------------------------------------------------
## 4. Statistics
## ---------------------------------------------------------------------
stats <- list()
md <- load_obj@meta.data

## 4.1 Cluster-level: SenMayo vs FC / EffC module scores -----------------
cl_sum <- aggregate(cbind(SenMayo = md[[names["SenMayo"]]],
                          FC = md[[names["FC"]]],
                          EffC = md[[names["EffC"]]]),
                    by = list(cluster = as.character(Idents(load_obj))), FUN = mean)
cor_fc   <- cor.test(cl_sum$SenMayo, cl_sum$FC,   method = "spearman")
cor_effc <- cor.test(cl_sum$SenMayo, cl_sum$EffC, method = "spearman")
stats$cluster_spearman_fc   <- with(cor_fc,   data.frame(metric = "SenMayo vs FC module (cluster means)",
                                                          rho = round(estimate, 3), P = signif(p.value, 4)))
stats$cluster_spearman_effc <- with(cor_effc, data.frame(metric = "SenMayo vs EffC module (cluster means)",
                                                          rho = round(estimate, 3), P = signif(p.value, 4)))

## 4.2 Annotation-free cell-level enrichment (descriptive) --------------
terc <- function(x) quantile(x, probs = 2/3, names = FALSE)
fc_like   <- md[[names["FC"]]]   > terc(md[[names["FC"]]])
effc_like <- md[[names["EffC"]]] > terc(md[[names["EffC"]]])
w_fc   <- wilcox.test(md[[names["SenMayo"]]][fc_like],
                      md[[names["SenMayo"]]][!fc_like], alternative = "greater")
w_effc <- wilcox.test(md[[names["SenMayo"]]][effc_like],
                      md[[names["SenMayo"]]][!effc_like], alternative = "greater")
stats$fc_enrichment <- data.frame(
  metric = "SenMayo in FC-like vs non-FC-like cells (top-tercile FC module; descriptive)",
  n_fc_like = sum(fc_like), n_other = sum(!fc_like),
  median_senmayo_fc_like = round(median(md[[names["SenMayo"]]][fc_like]), 4),
  median_senmayo_other  = round(median(md[[names["SenMayo"]]][!fc_like]), 4),
  fold_median = round(median(md[[names["SenMayo"]]][fc_like]) /
                        max(median(md[[names["SenMayo"]]][!fc_like]), 1e-6), 3),
  Wilcoxon_P_one_sided = signif(w_fc$p.value, 4))
stats$effc_enrichment <- data.frame(
  metric = "SenMayo in EffC-like vs non-EffC-like cells (top-tercile EffC module; descriptive)",
  n_effc_like = sum(effc_like), n_other = sum(!effc_like),
  median_senmayo_effc_like = round(median(md[[names["SenMayo"]]][effc_like]), 4),
  median_senmayo_other     = round(median(md[[names["SenMayo"]]][!effc_like]), 4),
  fold_median = round(median(md[[names["SenMayo"]]][effc_like]) /
                        max(median(md[[names["SenMayo"]]][!effc_like]), 1e-6), 3),
  Wilcoxon_P_one_sided = signif(w_effc$p.value, 4))

## 4.3 Label-based tests, if the object carries cell-type / condition -----
type_col <- intersect(c("cell_type", "annotation", "cluster_name", "celltype", "subtype"),
                      colnames(md))
cond_col <- intersect(c("condition", "disease", "group", "status", "diagnosis"),
                      colnames(md))
if (length(type_col)) {
  lab <- md[[type_col[1]]]
  fc_lab   <- grepl("FC|fibrocart", lab, ignore.case = TRUE)
  effc_lab <- grepl("EffC|effector", lab, ignore.case = TRUE)
  if (any(fc_lab)) {
    w <- wilcox.test(md[[names["SenMayo"]]][fc_lab],
                     md[[names["SenMayo"]]][!fc_lab], alternative = "greater")
    stats$label_fc <- data.frame(
      metric = paste0("SenMayo in cells annotated ", type_col[1], " as FC vs others"),
      n_fc = sum(fc_lab), n_other = sum(!fc_lab),
      median_senmayo_fc = round(median(md[[names["SenMayo"]]][fc_lab]), 4),
      median_senmayo_other = round(median(md[[names["SenMayo"]]][!fc_lab]), 4),
      Wilcoxon_P_one_sided = signif(w$p.value, 4))
  } else log_msg("Annotation column '", type_col[1], "' found but no FC-like labels; skipped")
  if (any(effc_lab)) {
    w <- wilcox.test(md[[names["SenMayo"]]][effc_lab],
                     md[[names["SenMayo"]]][!effc_lab], alternative = "greater")
    stats$label_effc <- data.frame(
      metric = paste0("SenMayo in cells annotated ", type_col[1], " as EffC vs others"),
      n_effc = sum(effc_lab), n_other = sum(!effc_lab),
      median_senmayo_effc = round(median(md[[names["SenMayo"]]][effc_lab]), 4),
      median_senmayo_other = round(median(md[[names["SenMayo"]]][!effc_lab]), 4),
      Wilcoxon_P_one_sided = signif(w$p.value, 4))
  } else log_msg("Annotation column '", type_col[1], "' found but no EffC-like labels; skipped")
}

## 4.4 Disease contrast (OA vs normal), if a condition column exists ------
if (length(cond_col)) {
  grp <- md[[cond_col[1]]]
  oa   <- grepl("oa|osteoarthrit", grp, ignore.case = TRUE)
  nrm  <- grepl("normal|control|healthy|non", grp, ignore.case = TRUE)
  if (any(oa) && any(nrm)) {
    donor_col2 <- intersect(c("donor_id", "donor", "sample", "orig.ident"), colnames(md))
    if (length(donor_col2)) {
      per_donor <- aggregate(md[[names["SenMayo"]]],
                             by = list(donor = md[[donor_col2[1]]],
                                       group = ifelse(oa, "OA", ifelse(nrm, "Normal", "other"))),
                             FUN = mean)
      per_donor <- per_donor[per_donor$group %in% c("OA", "Normal"), ]
      if (length(unique(per_donor$group)) == 2 && nrow(per_donor) >= 4) {
        a <- per_donor$x[per_donor$group == "OA"]
        b <- per_donor$x[per_donor$group == "Normal"]
        auc <- tryCatch(suppressWarnings(
          if (requireNamespace("pROC", quietly = TRUE)) {
            as.numeric(pROC::auc(pROC::roc(response = c(rep(1, length(a)), rep(0, length(b))),
                                           predictor = c(a, b))))
          } else {
            n1 <- length(a); n2 <- length(b)
            sum(outer(a, b, function(x, y) as.numeric(x > y))) / (n1 * n2)
          }), error = function(e) NA)
        w <- suppressWarnings(wilcox.test(a, b))
        stats$disease_contrast <- data.frame(
          metric = paste0("Donor-level mean SenMayo, OA vs Normal (", cond_col[1], ")"),
          n_oa = length(a), n_normal = length(b),
          median_oa = round(median(a), 4), median_normal = round(median(b), 4),
          fold_median = round(median(a) / max(median(b), 1e-6), 3),
          AUC = round(auc, 3),
          Wilcoxon_P_two_sided = signif(w$p.value, 4))
      } else log_msg("Disease column found but <2 groups or <4 donors; contrast skipped")
    } else log_msg("Disease column found but no donor column; contrast skipped")
  } else log_msg("Disease column '", cond_col[1], "' found but no OA/Normal values; contrast skipped")
} else log_msg("No condition/disease column detected; disease contrast skipped")

## 4.5 Assemble output ----------------------------------------------------
out <- rbind_fill(stats)
out <- cbind(data.frame(analysis = "GSE220243", stringsAsFactors = FALSE), out)
print(out)
write.csv(out, file.path(root, "output", "GSE220243", "GSE220243_validation_stats.csv"),
          row.names = FALSE)
cl_sum_out <- cbind(data.frame(analysis = "GSE220243", stringsAsFactors = FALSE),
                    cl_sum, n_cells = as.integer(table(Idents(load_obj))[cl_sum$cluster]))
write.csv(cl_sum_out,
          file.path(root, "output", "GSE220243", "GSE220243_senmayo_by_cluster.csv"),
          row.names = FALSE)
log_msg("Statistics written to output/GSE220243/")

## ---------------------------------------------------------------------
## 5. Optional figures (ggplot2; no patchwork required)
## ---------------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  um <- as.data.frame(Embeddings(load_obj, "umap"))
  ## UMAP embedding column names vary across Seurat versions (UMAP_1 vs
  ## umap_1, etc.); normalise the first two columns before plotting.
  names(um)[seq_len(min(2, ncol(um)))] <- c("UMAP_1", "UMAP_2")
  um$SenMayo <- md[[names["SenMayo"]]]
  um$FC      <- md[[names["FC"]]]
  um$EffC    <- md[[names["EffC"]]]
  ## Panel style: keep titles short (long titles get clipped at the panel
  ## edge when panels are arranged side by side), reserve right margin.
  th_umap <- theme_classic(base_size = 11) +
    theme(plot.title = element_text(size = 11, hjust = 0.5),
          plot.margin = margin(4, 8, 4, 4))
  th_stat <- theme_bw(base_size = 11) +
    theme(plot.title = element_text(size = 11, hjust = 0.5),
          plot.subtitle = element_text(size = 9.5, hjust = 0.5),
          plot.margin = margin(4, 8, 4, 4))
  g1 <- ggplot(um, aes(UMAP_1, UMAP_2, color = SenMayo)) +
    geom_point(size = 0.2, alpha = 0.6) + scale_color_viridis_c() +
    labs(title = "GSE220243: SenMayo score") + th_umap
  g2 <- ggplot(um, aes(UMAP_1, UMAP_2, color = FC)) +
    geom_point(size = 0.2, alpha = 0.6) + scale_color_viridis_c() +
    labs(title = "GSE220243: FC module (COL1A1/COL1A2)") + th_umap
  g3 <- ggplot(um, aes(UMAP_1, UMAP_2, color = EffC)) +
    geom_point(size = 0.2, alpha = 0.6) + scale_color_viridis_c() +
    labs(title = "GSE220243: EffC module (ADAMTS5/CASP3)") + th_umap

  cl <- cl_sum
  cl$cluster <- factor(cl$cluster, levels = cl$cluster[order(cl$SenMayo)])
  g4 <- ggplot(cl, aes(cluster, SenMayo)) +
    geom_col(fill = "#B2182B", width = 0.7) +
    labs(x = "Cluster (by mean SenMayo)", y = "Mean SenMayo score",
         title = "GSE220243: SenMayo by cluster") + th_stat
  g5 <- ggplot(cl, aes(FC, SenMayo)) + geom_point() +
    geom_smooth(method = "lm", se = TRUE, color = "#2166AC") +
    labs(x = "Mean FC-module score", y = "Mean SenMayo score",
         title = "GSE220243: SenMayo vs FC (cluster level)",
         subtitle = sprintf("Spearman rho = %.2f (p = %.2g)",
                            cor_fc$estimate, cor_fc$p.value)) + th_stat
  g6 <- ggplot(cl, aes(EffC, SenMayo)) + geom_point() +
    geom_smooth(method = "lm", se = TRUE, color = "#2166AC") +
    labs(x = "Mean EffC-module score", y = "Mean SenMayo score",
         title = "GSE220243: SenMayo vs EffC (cluster level)",
         subtitle = sprintf("Spearman rho = %.2f (p = %.2g)",
                            cor_effc$estimate, cor_effc$p.value)) + th_stat

  ## side-by-side arrangement with gridExtra if installed; otherwise one
  ## PDF + 600-dpi TIFF per panel. 15 x 4.5 in -> 5 in per panel, enough
  ## room for titles without clipping.
  save_side_by_side <- function(prefix, plots, width = 15, height = 4.5) {
    figdir <- file.path(root, "output", "figures", "GSE220243")
    if (requireNamespace("gridExtra", quietly = TRUE)) {
      ## PDF vector version
      pdf(file.path(figdir, paste0(prefix, ".pdf")), width = width, height = height)
      do.call(gridExtra::grid.arrange, c(plots, list(ncol = length(plots))))
      dev.off()
      ## 600-dpi TIFF raster version (same layout, same physical size)
      tiff(file.path(figdir, paste0(prefix, ".tiff")), width = width, height = height,
           units = "in", res = 600, compression = "lzw")
      do.call(gridExtra::grid.arrange, c(plots, list(ncol = length(plots))))
      dev.off()
    } else {
      for (i in seq_along(plots)) {
        ggsave(file.path(figdir, sprintf("%s_%d.pdf", prefix, i)),
               plots[[i]], width = width / length(plots), height = height)
        ggsave(file.path(figdir, sprintf("%s_%d.tiff", prefix, i)),
               plots[[i]], width = width / length(plots), height = height, dpi = 600)
      }
    }
  }
  save_side_by_side("FigS10_GSE220243_senmayo_umap", list(g1, g2, g3))
  save_side_by_side("FigS11_GSE220243_senmayo_fc_effc", list(g4, g5, g6))
  log_msg("Figures written to output/figures/GSE220243/")
} else {
  log_msg("ggplot2 not available -> figures skipped (optional)")
}

log_msg("========== 03_validation_GSE220243.R: done ==========")
log_msg("SUMMARY: see output/GSE220243/GSE220243_validation_stats.csv")
