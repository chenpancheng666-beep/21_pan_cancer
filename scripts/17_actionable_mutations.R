###############################################################################
# Script: 17_actionable_mutations.R
# Purpose: Identify actionable mutations in the dataset and 
# visualize their distribution across different cancer types.
# Author: Pancheng Chen
# Date: 2026-04-26
# Output: PDF and PNG figures with statistics
###############################################################################

# ---- 0. Environment Setup ----
rm(list=ls())
gc()

source("./scripts/00_pipelines.R")

# Set directories
library(readr)
PROJECT_DIR <- here::here()
PROCESSED_DIR <- file.path(PROJECT_DIR, "data/processed")
RAW_DIR <- file.path(PROJECT_DIR, "data/raw")
OUT_TABLES <- file.path(PROJECT_DIR, "output/Tables")
OUT_FIGS <- file.path(PROJECT_DIR, "output/Figures")

# ---- 1. Load Data ----
clinical <- fread(
  file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv"),
  data.table = FALSE) %>%
  janitor::clean_names() %>%
  mutate(
    age_group = ifelse(is.na(age_group), "Unknown", age_group),
    tmb = as.numeric(tmb),
    sex = ifelse(is.na(sex), "Unknown", sex),
    primary_race = ifelse(is.na(primary_race), "Unknown", primary_race)
  ) %>%
  filter(sample_type_detailed == "Primary tumor")

# Read mutations file using fread for better performance with large files
mutations_file <- file.path(RAW_DIR, "aacr", "data_mutations_extended.txt")

# Read with header but skip metadata lines
mut <- fread(
  mutations_file,
  header = TRUE,
  skip = 0,
  comment.char = "#",
  na.strings = c("", "NA", "Unknown"),
  data.table = FALSE) %>%
  clean_names()
head(mut)
# 列名映射转换
maf_oncokb <- mut %>%
  rename(
    # 必需列（直接重命名，大小写对齐）
    Hugo_Symbol           = hugo_symbol,
    HGVSp_Short           = hgv_sp_short,        # 已含 p. 前缀，可直接用
    Variant_Classification = variant_classification,
    Tumor_Sample_Barcode  = tumor_sample_barcode,
    # 可选列（提高注释精度）
    Chromosome            = chromosome,
    Start_Position        = start_position,
    End_Position          = end_position,
    Reference_Allele      = reference_allele,
    Tumor_Seq_Allele2     = tumor_seq_allele2,
    HGVSc                 = hgv_sc,
    HGVSp                 = hgv_sp
  )
maf_oncokb <- maf_oncokb %>%
  left_join(
    clinical %>% select(sample_id, oncotree_code),
    by = c("Tumor_Sample_Barcode" = "sample_id")
  ) %>%
  mutate(
    tumor_type = case_when(
      oncotree_code == "UNKNOWN" ~ NA_character_,  # UNKNOWN 不传给 API
      is.na(oncotree_code)       ~ NA_character_,
      TRUE                       ~ oncotree_code
    )
  ) %>%
  select(-oncotree_code)  # 清理中间列
allowed_vc <- c(
  "Missense_Mutation", "Nonsense_Mutation",
  "Splice_Site",       "Splice_Region",
  "Frame_Shift_Del",   "Frame_Shift_Ins",
  "In_Frame_Del",      "In_Frame_Ins",
  "Nonstop_Mutation",  "Translation_Start_Site"
)


maf_oncokb <- maf_oncokb %>%
  mutate(
    Variant_Classification = case_when(
      # 大小写统一
      Variant_Classification == "silent"               ~ "Silent",
      Variant_Classification == "3'utr"                ~ "3'UTR",
      Variant_Classification == "5'utr"                ~ "5'UTR",
      Variant_Classification == "3'flank"              ~ "3'Flank",
      Variant_Classification == "5'flank"              ~ "5'Flank",
      Variant_Classification == "missense_mutation"    ~ "Missense_Mutation",
      Variant_Classification == "nonsense_mutation"    ~ "Nonsense_Mutation",
      Variant_Classification == "splice_site"          ~ "Splice_Site",
      Variant_Classification == "splice_region"        ~ "Splice_Region",
      Variant_Classification == "frame_shift_del"      ~ "Frame_Shift_Del",
      Variant_Classification == "frame_shift_ins"      ~ "Frame_Shift_Ins",
      Variant_Classification == "in_frame_del"         ~ "In_Frame_Del",
      Variant_Classification == "in_frame_ins"         ~ "In_Frame_Ins",
      Variant_Classification == "nonstop_mutation"     ~ "Nonstop_Mutation",
      Variant_Classification == "translation_start_site" ~ "Translation_Start_Site",
      Variant_Classification == "intron"               ~ "Intron",
      Variant_Classification == "rna"                  ~ "RNA",
      TRUE ~ Variant_Classification  # 其他保持原样
    )
  )

# 过滤掉 oncokbR 不支持且无法产生 actionable 结果的类型
# Silent / 3'UTR / 5'UTR / Intron 等对 actionable 分析无意义，直接移除
maf_oncokb_filtered <- maf_oncokb %>%
  filter(Variant_Classification %in% allowed_vc)
# 验证
cat("过滤前:", nrow(maf_oncokb), "条\n")
cat("过滤后:", nrow(maf_oncokb_filtered), "条\n")
cat("移除了:", nrow(maf_oncokb) - nrow(maf_oncokb_filtered), "条非编码/同义突变\n\n")

# ---- 2. Annotate with OncoKB API ----
library(oncokbR)
library(dplyr)

# ---- Token ----
oncokb_token <- Sys.getenv("ONCOKB_API_TOKEN")
if (!nzchar(oncokb_token)) {
  stop("Please set ONCOKB_API_TOKEN before running this script.", call. = FALSE)
}

# ---- 参数 ----
batch_size <- 10000
n_batches  <- ceiling(nrow(maf_oncokb_filtered) / batch_size)

cache_dir <- file.path(PROCESSED_DIR, "oncokb_batches")
dir.create(cache_dir, showWarnings = FALSE)

# ---- 2. Annotate with OncoKB API ----
# 带指数退避的单批注释函数
annotate_batch_safe <- function(batch, batch_idx, max_retries = 5) {
  for (attempt in seq_len(max_retries)) {
    tryCatch({
      result <- annotate_mutations(mutations = batch)
      return(result)
    }, error = function(e) {
      wait_sec <- 2^attempt + runif(1, 0, 2)
      message(sprintf(
        "  ✗ 批次 %d 第 %d 次尝试失败: %s | 等待 %.1f 秒后重试...",
        batch_idx, attempt, conditionMessage(e), wait_sec
      ))
      Sys.sleep(wait_sec)
    })
  }
  warning(sprintf("批次 %d 全部 %d 次重试均失败，返回 NULL", batch_idx, max_retries))
  return(NULL)  # ← 明确返回 NULL，不再返回原始 batch
}

# ---- 分批注释（支持断点续传）----
batch_size  <- 500   # 从1000降到500，减少单次请求压力
n_batches   <- ceiling(nrow(maf_oncokb_filtered) / batch_size)
cache_dir   <- file.path(PROCESSED_DIR, "oncokb_batch_cache")
dir.create(cache_dir, showWarnings = FALSE)
final_cache <- file.path(PROCESSED_DIR, "oncokb_annotated_cache.rds")

if (file.exists(final_cache)) {
  message("✓ 发现最终缓存，直接加载")
  annotated_all <- readRDS(final_cache)
  
} else {
  message(sprintf("开始分批注释：共 %d 批，每批 %d 条", n_batches, batch_size))
  
  for (i in seq_len(n_batches)) {
    batch_file <- file.path(cache_dir, sprintf("batch_%04d.rds", i))
    
    # 已有缓存则跳过（断点续传核心逻辑）
    if (file.exists(batch_file)) {
      message(sprintf("[%d/%d] 已缓存，跳过", i, n_batches))
      next
    }
    
    idx_start <- (i - 1) * batch_size + 1
    idx_end   <- min(i * batch_size, nrow(maf_oncokb_filtered))
    batch     <- maf_oncokb_filtered[idx_start:idx_end, ]
    
    message(sprintf("[%d/%d] 注释第 %d-%d 条...", 
                    i, n_batches, idx_start, idx_end))
    
    result <- annotate_batch_safe(batch, batch_idx = i)
    if (is.null(result) || ncol(result) <= ncol(maf_oncokb_filtered)) {
      warning(sprintf("批次 %d 注释失败（列数未增加），跳过缓存", i))
      next
    }
    saveRDS(result, batch_file)  # 每批立即保存
    
    # 动态休眠：每10批额外休息，避免长时间连续请求
    base_sleep <- 1.5
    if (i %% 10 == 0) {
      message(sprintf("  → 已完成 %d 批，休息 30 秒...", i))
      Sys.sleep(30)
    } else {
      Sys.sleep(base_sleep)
    }
  }
  
  # 合并所有批次
  message("合并所有批次结果...")
  batch_files   <- list.files(cache_dir, pattern = "^batch_\\d+\\.rds$",
                              full.names = TRUE)
  annotated_all <- batch_files %>%
    sort() %>%
    lapply(readRDS) %>%
    bind_rows()
  
  saveRDS(annotated_all, final_cache)
  message("✓ 全部完成，最终缓存已保存")
}
setdiff(colnames(annotated_all),colnames(maf_oncokb_filtered))
