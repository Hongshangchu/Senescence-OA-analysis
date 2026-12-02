#!/usr/bin/env Rscript
## =====================================================================
## 04_recovery_MR_coloc.R
## Standalone recovery for the MR (module 10) and coloc (module 15) steps.
## Use after fixing the OpenGWAS JWT, WITHOUT re-running the whole pipeline.
## Requires output/key_results.RData from a completed v8.1 run (it stores
## the direction-checked exploratory_candidates used as MR input).
## Usage in RStudio (project root = the Rcode folder):
##   source("scripts/04_recovery_MR_coloc.R")
## =====================================================================

suppressPackageStartupMessages({ library(tidyverse) })
select <- dplyr::select; filter <- dplyr::filter; rename <- dplyr::rename
mutate <- dplyr::mutate; count <- dplyr::count; summarise <- dplyr::summarise
arrange <- dplyr::arrange; desc <- dplyr::desc

find_utils <- function() {
  source_file <- NA_character_
  for (fr in rev(sys.frames())) {
    candidate <- tryCatch(fr[["ofile"]], error = function(e) NULL)
    if (!is.null(candidate) && length(candidate) > 0L &&
        !is.na(candidate[1]) && nzchar(candidate[1])) {
      source_file <- as.character(candidate[1]); break
    }
  }
  script_dir <- if (!is.na(source_file)) {
    tryCatch(dirname(normalizePath(source_file, mustWork = FALSE)),
             error = function(e) NA_character_)
  } else NA_character_
  starts <- c(script_dir, getwd())
  starts <- starts[!is.na(starts) & nzchar(starts)]
  for (s in unique(starts)) {
    p <- tryCatch(normalizePath(s, mustWork = FALSE), error = function(e) NA_character_)
    if (is.na(p) || !nzchar(p)) next
    repeat {
      for (d in c(p, file.path(p, "R"), file.path(p, "scripts", "R"), file.path(p, "scripts"))) {
        f <- file.path(d, "00_utils.R")
        if (file.exists(f)) return(normalizePath(f, mustWork = FALSE))
      }
      parent <- dirname(p); if (identical(parent, p)) break; p <- parent
    }
  }
  stop("Could not locate 00_utils.R near the sourced script.")
}
source(find_utils())
root <- repo_root()
setwd(root)
dir.create("output/logs", showWarnings = FALSE, recursive = TRUE)
log_file <- sprintf("output/logs/recovery_MR_coloc_%s.log", format(Sys.time(), "%Y%m%d_%H%M%S"))
log_msg <- make_logger(log_file)
log_msg("========== MR + coloc recovery (v8.1 inputs) ==========")

load("output/key_results.RData")   # provides exploratory_candidates etc.
stopifnot(exists("exploratory_candidates"))
log_msg("探索性候选基因: ", nrow(exploratory_candidates))

## Token sanity check before the long MR step
library(ieugwasr)
tok <- Sys.getenv("OPENGWAS_JWT")
if (!nzchar(tok)) stop("OPENGWAS_JWT is empty in this session. Fix ~/.Renviron and restart R.")
chk <- tryCatch(ieugwasr::gwasinfo("ieu-a-2"), error = function(e) e)
if (inherits(chk, "error"))
  stop("OpenGWAS token test failed: ", conditionMessage(chk),
       "
Generate a new JWT at https://gwas.mrcieu.ac.uk/, update ~/.Renviron, restart R.")
log_msg("OpenGWAS token 验证通过")

## ---------------- 10. MR：cis-eQTL → OA GWAS ----------------
## 依赖：TwoSampleMR/MRInstruments/ieugwasr（Windows手动zip安装，见README）
## ★令牌在 .Renviron（OPENGWAS_JWT=xxx），勿写入脚本
run_step("MR", {
  if (is.null(exploratory_candidates) || nrow(exploratory_candidates) == 0) { log_msg("!! 无探索性候选基因，跳过MR"); return(NULL) }
  library(TwoSampleMR); library(MRInstruments)
  if (nzchar(Sys.getenv("OPENGWAS_JWT")))
    httr::set_config(httr::add_headers(Authorization = paste("Bearer", Sys.getenv("OPENGWAS_JWT"))))
  else log_msg("!! 未设置OPENGWAS_JWT，clump将失败")
  data(gtex_eqtl)
  ## 组织名是空格格式（实测），不是下划线
  proxy_tissues <- c("Cells Transformed fibroblasts", "Whole Blood", "Muscle Skeletal")
  exposure_list <- compact(setNames(map(exploratory_candidates$gene, function(g) {
    sub <- subset(gtex_eqtl, gene_name == g & tissue %in% proxy_tissues)
    if (nrow(sub) == 0) return(NULL)
    x <- format_gtex_eqtl(sub)
    x$F_stat <- (x$beta.exposure / x$se.exposure)^2
    filter(x, F_stat > 10)
  }), exploratory_candidates$gene))
  log_msg("有cis-eQTL工具变量的基因: ", length(exposure_list), "/", nrow(exploratory_candidates))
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
    select(gene, outcome, method, b, se, pval) %>%
    mutate(pval_BH_all_MR_tests = p.adjust(pval, method = "BH")) %>% arrange(pval)
  print(as.data.frame(wr))
  ## Exploratory nominal associations only; neither nominal significance nor
  ## direction matching establishes causality.
  steiger_df <- map_dfr(mr_results, ~ tryCatch(as.data.frame(.x$steiger), error = function(e) NULL), .id = "gene")
  if (nrow(steiger_df) > 0) steiger_df <- steiger_df %>% distinct(gene, .keep_all = TRUE)
  wr_nominal <- wr %>% filter(pval < 0.05) %>% distinct(gene, outcome, .keep_all = TRUE)
  if (nrow(steiger_df) > 0)
    wr_nominal <- wr_nominal %>%
      left_join(steiger_df %>% select(gene, correct_causal_direction), by = "gene") %>%
      filter(is.na(correct_causal_direction) | correct_causal_direction)
  if (nrow(wr_nominal) > 0)
    wr_nominal <- wr_nominal %>%
      left_join(exploratory_candidates %>% select(gene, sc_lfc, slope_inter), by = "gene") %>%
      mutate(direction_match = sign(b) == sign(sc_lfc) | sign(b) == sign(slope_inter))
  write.csv(wr_nominal, "output/tables/Table6_MR_nominal_exploratory_associations.csv", row.names = FALSE)
  print(as.data.frame(wr_nominal))
  log_msg("MR名义阳性(p<0.05): ", nrow(wr_nominal),
          " 个组合；BH校正后阳性: ", sum(wr$pval_BH_all_MR_tests < 0.05, na.rm = TRUE),
          "；不得称为causal genes")

  ## ========== 公共数据：全部Wald ratio检验（Fig5和FigS10共用） ==========
  wr_all <- mr_summary %>% filter(method == "Wald ratio") %>%
    mutate(outcome_id = str_extract(outcome, "ukb-b-14486|GCST007090|GCST007091"),
           lo = b - 1.96 * se, hi = b + 1.96 * se)

  ## ========== 正文 Fig5：5个名义阳性检验的效应量森林图 ==========
  if (nrow(wr_nominal) > 0) {
    ## ★修正2：用outcome全名join（wr_nominal没有outcome_id列）
    wr_pos <- wr_all %>%
      semi_join(wr_nominal %>% select(gene, outcome), by = c("gene", "outcome")) %>%
      left_join(wr_nominal %>% select(gene, outcome, direction_match),
                by = c("gene", "outcome")) %>%
      ## One row per TEST, not per gene: the same gene can be instrumented in
      ## several proxy tissues, and collapsing them onto one y label hides
      ## points behind each other (the plot previously showed fewer points
      ## than the number of tests stated in the caption).
      mutate(tissue = sub("^.*\\((.+)\\)$", "\\1", exposure),
             test_label = paste(gene, tissue, outcome_id, sep = " | "))
    save_fig("Fig5_MR_positive", 7.5, 3.5, {
    print(ggplot(wr_pos, aes(b, test_label, color = direction_match)) +
          geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
          geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.25, linewidth = 0.8) +
          geom_point(size = 2.4) +
          scale_color_manual(values = c("TRUE" = "#E64B35", "FALSE" = "grey50"),
                             labels = c("TRUE" = "Direction-consistent", "FALSE" = "Discordant"),
                             na.value = "grey50") +
          labs(x = "Wald ratio β (per SD expression, 95% CI)", y = NULL, color = NULL,
               title = "cis-MR: nominally significant gene-OA associations",
               subtitle = paste0(nrow(wr_pos), " tissue-specific single-instrument tests (",
                                 length(unique(wr_pos$gene)), " genes, ",
                                 length(unique(wr_pos$outcome_id)), " outcomes)")) +
          theme(legend.position = "right",
          plot.title = element_text(size = 12, margin = margin(t = 6, b = 4)),
          plot.subtitle = element_text(size = 9)))
    })
    log_msg("Fig5_MR_positive 已生成（", nrow(wr_pos), "个检验；",
            nrow(wr_pos) - nrow(distinct(wr_pos, gene, outcome_id)), " 个检验为同基因-结局的不同组织）")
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
  save(mr_results, mr_summary, wr, wr_nominal, wr_all, exploratory_candidates,
       file = "output/MR_results.RData")
})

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

log_msg("========== recovery done ==========")
