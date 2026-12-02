#!/usr/bin/env Rscript
## =====================================================================
## 03_validation_GSE220243.R
## Independent-cohort assessment of OA-associated SenMayo/SASP-like and
## matrix-remodeling scores in GSE220243.  This is not a test of bona fide
## senescence, and a positive cell-level P value cannot override a donor-level result.
##
## Revision design
##   * Primary: donor-level OA-vs-Normal SenMayo contrast, with exact two-sided
##     Wilcoxon, median difference, safe median ratio and bootstrap AUC CI.
##   * Secondary: GO cellular senescence module, donor x cell-type summaries,
##     equal-cell-per-donor sensitivity, and an age-adjusted model if age exists.
##   * Descriptive only: cluster correlations and cell-level FC/EffC enrichment;
##     cells and clusters are not biological replicates.
##   * Direction consistency and statistical significance are reported separately;
##     the script never assigns an automatic 'validated' label.
##   * Donor numbers are derived from the actual object metadata and written to
##     GSE220243_donor_scores.csv; no sample count is hard-coded here.
##
##   FC module  : COL1A1, COL1A2
##   EffC module: ADAMTS5, CASP3
##   SenMayo    : 125-gene human set (Saul et al. 2022; data/ref/)
##   GO set     : GO:0090398 cellular senescence (data/ref/)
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
##   output/GSE220243/GSE220243_donor_scores.csv
##   output/GSE220243/GSE220243_donor_by_celltype_scores.csv (if annotated)
##   output/GSE220243/GSE220243_age_adjusted_model.csv       (if age available)
##   output/figures/GSE220243/FigS10_GSE220243_senmayo_umap.pdf
##   output/figures/GSE220243/FigS11_GSE220243_senmayo_fc_effc.pdf
##   output/figures/GSE220243/FigS12_GSE220243_donor_level_SenMayo.pdf
##   output/logs/validation_GSE220243_<timestamp>.log
## =====================================================================

## ---------------------------------------------------------------------
## 0. Setup
## ---------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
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
## 3. Module scores (SenMayo, second senescence set, FC, EffC)
## ---------------------------------------------------------------------
go_senescence <- read_symbol_file(file.path(root, "data", "ref",
                                            "go_cellular_senescence_099.txt"))
mods <- list(senmayo = senmayo, go_senescence = go_senescence,
             fc = fc_markers, effc = effc_markers)
for (nm in names(mods)) {
  g <- mods[[nm]]
  present <- intersect(g, rownames(load_obj))
  min_required <- if (nm %in% c("fc", "effc")) 1L else max(5L, floor(length(g) * 0.25))
  if (length(present) < min_required)
    stop("Too few module genes present (", length(present), "/", length(g),
         " for ", nm, "); check feature naming.")
  load_obj <- AddModuleScore(load_obj, features = list(present),
                             name = paste0("mod_", nm), ctrl = 100, seed = 123)
  log_msg("Module ", nm, ": ", length(present), "/", length(g), " genes present")
}
score_cols <- c(SenMayo = "mod_senmayo1", GO_senescence = "mod_go_senescence1",
                FC = "mod_fc1", EffC = "mod_effc1")

## ---------------------------------------------------------------------
## 4. Statistics
## ---------------------------------------------------------------------
stats <- list()
md <- load_obj@meta.data
md$.cell_id <- rownames(md)

## 4.1 Cluster-level associations are descriptive, not donor-level evidence --
cl_sum <- aggregate(cbind(SenMayo = md[[score_cols["SenMayo"]]],
                          GO_senescence = md[[score_cols["GO_senescence"]]],
                          FC = md[[score_cols["FC"]]],
                          EffC = md[[score_cols["EffC"]]]),
                    by = list(cluster = as.character(Idents(load_obj))), FUN = mean)
safe_cor <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)
  if (sum(keep) < 3L || sd(x[keep]) == 0 || sd(y[keep]) == 0)
    return(list(estimate = NA_real_, p.value = NA_real_))
  suppressWarnings(cor.test(x[keep], y[keep], method = "spearman"))
}
cor_fc <- safe_cor(cl_sum$SenMayo, cl_sum$FC)
cor_effc <- safe_cor(cl_sum$SenMayo, cl_sum$EffC)
stats$cluster_spearman_fc <- data.frame(
  metric = "SenMayo vs FC module (cluster means; descriptive)",
  rho = unname(cor_fc$estimate), P = cor_fc$p.value,
  inference_level = "cluster_descriptive_not_biological_replication")
stats$cluster_spearman_effc <- data.frame(
  metric = "SenMayo vs EffC module (cluster means; descriptive)",
  rho = unname(cor_effc$estimate), P = cor_effc$p.value,
  inference_level = "cluster_descriptive_not_biological_replication")

## 4.2 Cell-level enrichment is visualization-only; cells are not replicates --
terc <- function(x) quantile(x, probs = 2/3, names = FALSE, na.rm = TRUE)
fc_like <- md[[score_cols["FC"]]] > terc(md[[score_cols["FC"]]])
effc_like <- md[[score_cols["EffC"]]] > terc(md[[score_cols["EffC"]]])
cell_descriptive <- function(mask, label) {
  x <- md[[score_cols["SenMayo"]]][mask]
  y <- md[[score_cols["SenMayo"]]][!mask]
  w <- suppressWarnings(wilcox.test(x, y, alternative = "greater", exact = FALSE))
  eff <- median_effect(x, y)
  data.frame(metric = paste0(label, "; cell-level descriptive only"),
             n_target = sum(mask), n_other = sum(!mask),
             median_target = eff$median_x, median_other = eff$median_y,
             median_difference = eff$median_difference,
             median_ratio_if_both_positive = eff$median_ratio,
             Wilcoxon_P_descriptive_not_biological_inference = w$p.value,
             inference_level = "cell_descriptive_not_biological_replication")
}
stats$fc_enrichment <- cell_descriptive(fc_like, "SenMayo in top-tercile FC-like vs other cells")
stats$effc_enrichment <- cell_descriptive(effc_like, "SenMayo in top-tercile EffC-like vs other cells")

## 4.3 Label-based cell summaries remain descriptive -------------------------
type_col <- intersect(c("cell_type", "annotation", "cluster_name", "celltype", "subtype"),
                      colnames(md))
cond_col <- intersect(c("condition", "disease", "group", "status", "diagnosis"),
                      colnames(md))
if (length(type_col)) {
  lab <- as.character(md[[type_col[1]]])
  fc_lab <- grepl("FC|fibrocart", lab, ignore.case = TRUE)
  effc_lab <- grepl("EffC|effector", lab, ignore.case = TRUE)
  if (any(fc_lab)) stats$label_fc <- cell_descriptive(fc_lab, "SenMayo in annotated FC vs other cells")
  else log_msg("Annotation column found but no FC-like labels; descriptive FC test skipped")
  if (any(effc_lab)) stats$label_effc <- cell_descriptive(effc_lab, "SenMayo in annotated EffC vs other cells")
  else log_msg("Annotation column found but no EffC-like labels; descriptive EffC test skipped")
}

## 4.4 Primary donor-level OA-vs-Normal contrast -----------------------------
per_donor <- NULL
age_model_out <- NULL
donor_col2 <- intersect(c("donor_id", "donor", "sample", "orig.ident"), colnames(md))

donor_contrast_row <- function(d, score_col, metric, role) {
  a <- d[[score_col]][d$group == "OA"]
  b <- d[[score_col]][d$group == "Normal"]
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  if (!length(a) || !length(b)) return(NULL)
  w <- exact_wilcox(a, b, paired = FALSE)
  auc <- donor_auc(c(a, b), c(rep("OA", length(a)), rep("Normal", length(b))),
                   positive = "OA", B = 2000L, seed = 123L)
  eff <- median_effect(a, b)
  data.frame(metric = metric, analysis_role = role,
             n_oa = length(a), n_normal = length(b),
             median_oa = eff$median_x, median_normal = eff$median_y,
             median_difference_OA_minus_Normal = eff$median_difference,
             median_ratio_if_both_positive = eff$median_ratio,
             AUC = auc$estimate, AUC_CI_low = auc$ci_low, AUC_CI_high = auc$ci_high,
             exact_Wilcoxon_P_two_sided = w$p.value,
             direction_consistent_with_discovery = eff$median_difference > 0,
             inference_level = "donor_biological_replicate",
             interpretation = "direction_and_P_reported_separately_no_automatic_validation_claim")
}

if (length(cond_col) && length(donor_col2)) {
  grp <- as.character(md[[cond_col[1]]])
  oa <- grepl("oa|osteoarthrit", grp, ignore.case = TRUE)
  nrm <- grepl("normal|control|healthy|non", grp, ignore.case = TRUE)
  md$.group <- ifelse(oa, "OA", ifelse(nrm, "Normal", NA_character_))
  use <- !is.na(md$.group) & !is.na(md[[donor_col2[1]]])
  if (any(md$.group == "OA", na.rm = TRUE) && any(md$.group == "Normal", na.rm = TRUE)) {
    per_donor <- aggregate(
      cbind(SenMayo = md[[score_cols["SenMayo"]]],
            GO_senescence = md[[score_cols["GO_senescence"]]]),
      by = list(donor = md[[donor_col2[1]]], group = md$.group), FUN = mean, na.rm = TRUE)
    per_donor <- per_donor[per_donor$group %in% c("OA", "Normal"), , drop = FALSE]
    n_cells <- table(md[[donor_col2[1]]][use])
    per_donor$n_cells <- as.integer(n_cells[per_donor$donor])
    ## Diagnostic columns (donor_column / condition_column) were removed before
    ## submission: they are metadata provenance, not measurements, and must not
    ## appear in a supplementary data table. The provenance is logged instead.
    write.csv(per_donor, file.path(root, "output", "GSE220243",
                                   "GSE220243_donor_scores.csv"), row.names = FALSE)
    log_msg("Actual donor counts from object metadata: OA=", sum(per_donor$group == "OA"),
            ", Normal=", sum(per_donor$group == "Normal"),
            "; source columns=", donor_col2[1], "/", cond_col[1])

    stats$disease_contrast <- donor_contrast_row(
      per_donor, "SenMayo", "Donor-level mean SenMayo, OA vs Normal", "primary_validation_test")
    stats$go_disease_contrast <- donor_contrast_row(
      per_donor, "GO_senescence", "Donor-level mean GO cellular senescence, OA vs Normal",
      "secondary_gene_set_sensitivity")

    ## Equal-cell-per-donor sensitivity prevents uneven capture depth/cell yield
    ## from determining the donor mean.  All eligible donors are retained.
    donor_ids <- unique(as.character(md[[donor_col2[1]]][use]))
    donor_cells <- lapply(donor_ids, function(d) md$.cell_id[use & md[[donor_col2[1]]] == d])
    names(donor_cells) <- donor_ids
    min_cells <- min(lengths(donor_cells))
    if (min_cells >= 20L) {
      set.seed(123)
      balanced_ids <- unlist(lapply(donor_cells, function(ii) sample(ii, min_cells)), use.names = FALSE)
      bm <- md[balanced_ids, , drop = FALSE]
      balanced <- aggregate(
        cbind(SenMayo = bm[[score_cols["SenMayo"]]],
              GO_senescence = bm[[score_cols["GO_senescence"]]]),
        by = list(donor = bm[[donor_col2[1]]], group = bm$.group), FUN = mean)
      stats$disease_contrast_equal_cells <- donor_contrast_row(
        balanced, "SenMayo",
        paste0("Donor-level SenMayo after equal-cell sampling (", min_cells, " cells/donor)"),
        "sensitivity_equal_cells_per_donor")
    } else {
      log_msg("Equal-cell sensitivity skipped: smallest donor has fewer than 20 cells")
    }

    ## Donor x cell-type scores allow inspection without treating cells as n.
    if (length(type_col)) {
      donor_subtype <- aggregate(
        cbind(SenMayo = md[[score_cols["SenMayo"]]],
              GO_senescence = md[[score_cols["GO_senescence"]]]),
        by = list(donor = md[[donor_col2[1]]], group = md$.group,
                  celltype = md[[type_col[1]]]), FUN = mean, na.rm = TRUE)
      donor_subtype <- donor_subtype[donor_subtype$group %in% c("OA", "Normal"), , drop = FALSE]
      write.csv(donor_subtype, file.path(root, "output", "GSE220243",
                                         "GSE220243_donor_by_celltype_scores.csv"), row.names = FALSE)
    }

    ## Optional age-adjusted exploratory model.  Absence of age metadata is
    ## reported explicitly and cannot be used to claim that confounding is resolved.
    age_col <- intersect(c("age", "age_years", "age_yr", "donor_age"), colnames(md))
    if (length(age_col)) {
      age_values <- suppressWarnings(as.numeric(md[[age_col[1]]]))
      age_by_donor <- aggregate(age_values, by = list(donor = md[[donor_col2[1]]]),
                                FUN = function(z) mean(z[is.finite(z)], na.rm = TRUE))
      names(age_by_donor)[2] <- "age"
      model_df <- per_donor
      model_df$age <- age_by_donor$age[match(model_df$donor, age_by_donor$donor)]
      model_df <- model_df[is.finite(model_df$age) & is.finite(model_df$SenMayo), , drop = FALSE]
      model_df$group <- factor(model_df$group, levels = c("Normal", "OA"))
      if (nrow(model_df) >= 5L && length(unique(model_df$group)) == 2L) {
        fit_age <- lm(SenMayo ~ group + age, data = model_df)
        coef_table <- summary(fit_age)$coefficients
        term <- intersect(c("groupOA", "group_OA"), rownames(coef_table))[1]
        if (!is.na(term)) {
          age_model_out <- data.frame(
            metric = "Exploratory donor-level SenMayo ~ OA/Normal + age",
            term = term, estimate = coef_table[term, "Estimate"],
            SE = coef_table[term, "Std. Error"], P = coef_table[term, "Pr(>|t|)"],
            n_donors = nrow(model_df), residual_df = df.residual(fit_age),
            interpretation = "exploratory_small_sample_adjustment_not_causal")
          write.csv(age_model_out, file.path(root, "output", "GSE220243",
                                             "GSE220243_age_adjusted_model.csv"), row.names = FALSE)
        }
      } else {
        log_msg("Age column found but too few complete donors for an adjusted model")
      }
    } else {
      log_msg("No donor age column detected; age confounding cannot be evaluated in GSE220243")
    }
  } else {
    log_msg("Condition column found but OA/Normal values could not be harmonized")
  }
} else {
  log_msg("Primary donor-level disease contrast skipped: condition and/or donor column absent")
}

## 4.5 Assemble output; no automatic 'validated' label ------------------------
stats <- stats[!vapply(stats, is.null, logical(1))]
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
log_msg("Statistics written; donor-level disease contrast is primary, cell/cluster tests descriptive")

## ---------------------------------------------------------------------
## 5. Optional figures (ggplot2; no patchwork required)
## ---------------------------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  um <- as.data.frame(Embeddings(load_obj, "umap"))
  ## UMAP embedding column names vary across Seurat versions (UMAP_1 vs
  ## umap_1, etc.); normalise the first two columns before plotting.
  names(um)[seq_len(min(2, ncol(um)))] <- c("UMAP_1", "UMAP_2")
  um$SenMayo <- md[[score_cols["SenMayo"]]]
  um$FC      <- md[[score_cols["FC"]]]
  um$EffC    <- md[[score_cols["EffC"]]]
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
  if (!is.null(per_donor) && !is.null(stats$disease_contrast)) {
    per_donor$group <- factor(per_donor$group, levels = c("Normal", "OA"))
    p_donor <- ggplot(per_donor, aes(group, SenMayo, fill = group)) +
      geom_boxplot(outlier.shape = NA, width = 0.55) +
      geom_point(position = position_jitter(width = 0.08, height = 0), size = 2) +
      scale_fill_manual(values = c("Normal" = "#00A087", "OA" = "#E64B35")) +
      labs(title = "GSE220243: donor-level SenMayo score",
           subtitle = sprintf("Exact two-sided Wilcoxon p = %.3g; each point is one donor",
                              stats$disease_contrast$exact_Wilcoxon_P_two_sided),
           x = NULL, y = "Donor mean SenMayo score") +
      theme_classic(base_size = 11) + theme(legend.position = "none")
    figdir <- file.path(root, "output", "figures", "GSE220243")
    ggsave(file.path(figdir, "FigS12_GSE220243_donor_level_SenMayo.pdf"),
           p_donor, width = 5, height = 4.5)
    ggsave(file.path(figdir, "FigS12_GSE220243_donor_level_SenMayo.tiff"),
           p_donor, width = 5, height = 4.5, dpi = 600, compression = "lzw")
  }
  log_msg("Figures written to output/figures/GSE220243/")
} else {
  log_msg("ggplot2 not available -> figures skipped (optional)")
}

log_msg("========== 03_validation_GSE220243.R: done ==========")
log_msg("SUMMARY: see output/GSE220243/GSE220243_validation_stats.csv")
