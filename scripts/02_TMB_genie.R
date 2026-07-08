###############################################################################
# Script: 02_TMB_genie.R
# Purpose: Calculate Tumor Mutational Burden (TMB) for GENIE dataset
# Author: Pancheng Chen
# Date: 2026-02-06
# Output: 
###############################################################################

# ---- 0. Evnvironment Setup ----
# Clear workspace and run garbage collection to ensure clean environment
rm(list=ls())
gc()

source("./scripts/00_pipelines.R")

# Load libraries
library(tidyverse)
library(data.table)
library(janitor)
library(ggplot2)
library(cowplot)
library(RColorBrewer)

# ---- Part 1: Read and merge TMB with clinical data ----
PROJECT_DIR <- here::here()
RAW_DIR <- file.path(PROJECT_DIR, "data/raw/aacr")
PROCESSED_DIR <- file.path(PROJECT_DIR, "data/processed")
OUT_TABLES <- file.path(PROJECT_DIR, "output/Tables")
OUT_FIGS <- file.path(PROJECT_DIR, "output/Figures")

dir.create(OUT_TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIGS, recursive = TRUE, showWarnings = FALSE)

cat("Reading clinical (processed) and TMB files...\n")

# clinical merged data (from 01_clean_data.R)
clin_path <- file.path(PROCESSED_DIR, "clinical_16type.csv")
tmb_path <- file.path(RAW_DIR, "tmb_19.0-public.tsv")

if (!file.exists(clin_path)) stop("Clinical merged file not found: ", clin_path)
if (!file.exists(tmb_path)) stop("TMB file not found: ", tmb_path)

clin <- fread(clin_path, data.table = FALSE) %>%
  clean_names() %>%
  dplyr::select(-c(last_col(offset = 3):last_col())) %>% 
  mutate(
    primary_race = case_when(
      primary_race %in% c("Asian", "Black", "White") ~ primary_race,
      primary_race %in% c("Native American", "Pacific Islander", "Other") ~ "Other",
      primary_race == "Unknown" ~ NA_character_,
      TRUE ~ NA_character_
    ),
    primary_race = factor(
      primary_race,
      levels = c("White", "Asian", "Black", "Other", "Unknown")
    )
  )
tmb  <- fread(tmb_path, data.table = FALSE) %>% clean_names()

# Normalize column names
# tmb has SAMPLE_ID, tmb, tmb_bin -> clean_names -> sample_id, tmb, tmb_bin

cat("Merging TMB with clinical data by sample_id...\n")
merged_tmb <- clin %>%
  left_join(tmb, by = c("sample_id" = "sample_id")) %>%
  # compute tmb per megabase (tmb in file appears to be per base)
  mutate(
    tmb = as.numeric(tmb),
    tmb_per_mb = if_else(!is.na(tmb), tmb * 1e6, NA_real_),
    tmb_bin = as.character(tmb_bin)
  )

cat("Merged records:", nrow(merged_tmb), "\n")

# Save merged TMB for downstream use
write_csv(merged_tmb, file.path(PROCESSED_DIR, "clinical_with_tmb.csv"))

# ---- Part 2: Summaries and plots ----

cat("Computing summary statistics...\n")

# Overall TMB summary
tmb_overall <- merged_tmb %>%
  summarise(
    n_samples = n(),
    n_with_tmb = sum(!is.na(tmb_per_mb)),
    tmb_median = median(tmb_per_mb, na.rm = TRUE),
    tmb_mean = mean(tmb_per_mb, na.rm = TRUE),
    tmb_sd = sd(tmb_per_mb, na.rm = TRUE),
    tmb_min = min(tmb_per_mb, na.rm = TRUE),
    tmb_max = max(tmb_per_mb, na.rm = TRUE),
    tmb_q1 = quantile(tmb_per_mb, 0.25, na.rm = TRUE),
    tmb_q3 = quantile(tmb_per_mb, 0.75, na.rm = TRUE)
  )

write_csv(tmb_overall, file.path(OUT_TABLES, "02_TMB_overall.csv"))

# By age_group
if (!"age_group" %in% colnames(merged_tmb)) {
  merged_tmb <- merged_tmb %>% mutate(age_group = if_else(!is.na(age_at_seq_report) & age_at_seq_report < 50, "EO", "LO"))
}

tmb_by_age <- merged_tmb %>%
  group_by(age_group) %>%
  summarise(
    n_samples = n(),
    n_with_tmb = sum(!is.na(tmb_per_mb)),
    tmb_median = median(tmb_per_mb, na.rm = TRUE),
    tmb_mean = mean(tmb_per_mb, na.rm = TRUE),
    tmb_sd = sd(tmb_per_mb, na.rm = TRUE),
    tmb_q1 = quantile(tmb_per_mb, 0.25, na.rm = TRUE),
    tmb_q3 = quantile(tmb_per_mb, 0.75, na.rm = TRUE)
  ) %>%
  arrange(age_group)

write_csv(tmb_by_age, file.path(OUT_TABLES, "02_TMB_by_age_group.csv"))

# By cancer_type (top 16 types by sample count)
tmb_by_cancer <- merged_tmb %>%
  group_by(cancer_type) %>%
  summarise(n_samples = n()) %>%
  arrange(desc(n_samples)) %>%
  slice(1:16) %>%
  pull(cancer_type)

tmb_by_cancer_df <- merged_tmb %>%
  filter(cancer_type %in% tmb_by_cancer) %>%
  group_by(cancer_type) %>%
  summarise(
    n_samples = n(),
    n_with_tmb = sum(!is.na(tmb_per_mb)),
    tmb_median = median(tmb_per_mb, na.rm = TRUE),
    tmb_mean = mean(tmb_per_mb, na.rm = TRUE),
    tmb_sd = sd(tmb_per_mb, na.rm = TRUE),
    tmb_q1 = quantile(tmb_per_mb, 0.25, na.rm = TRUE),
    tmb_q3 = quantile(tmb_per_mb, 0.75, na.rm = TRUE)
  ) %>%
  arrange(desc(n_samples))

write_csv(tmb_by_cancer_df, file.path(OUT_TABLES, "02_TMB_by_cancer_type_top16.csv"))

# Scatter plot of samples ordered by TMB in descending order (log10 TMB, save as PDF and PNG)
cat("Saving sample scatter plot (samples ordered by TMB descending) to output/Figures as PDF and PNG...\n")
df_scatter <- merged_tmb %>%
  filter(!is.na(tmb_per_mb)) %>%
  arrange(desc(tmb_per_mb)) %>%
  mutate(rank = row_number(), log10_tmb = log10(tmb_per_mb+1)) # add 1 to avoid log10(0))
write_csv(df_scatter, file.path(OUT_TABLES, "02_TMB_samples_scatter_data.csv"))

p_scatter <- ggplot(df_scatter, aes(x = rank, y = log10_tmb)) +
  geom_point(size = 0.35, alpha = 0.6, color = brewer.pal(9, "Set1")[1]) +
  labs(x = "Sample rank", y = "log10 (TMB+1)",
       title = "TMB distribution") +
  theme_cowplot()
if (isTRUE(getOption("legacy.figure.output", FALSE))) {
  ggsave(filename = file.path(OUT_FIGS, "02_TMB_samples_scatter.pdf"), plot = p_scatter, width = 10, height = 6)
  ggsave(filename = file.path(OUT_FIGS, "02_TMB_samples_scatter.png"), plot = p_scatter, width = 10, height = 6, dpi = 300)
}

# ---- Part 3: Segmented linear regression ("broken-stick") to find hypermutation threshold ----
cat("Running segmented (broken-stick) regression to find hypermutation threshold...\n")

library(segmented)

# Step 1: 按 TMB 升序排列（原文用升序，斜率从平缓变陡处即为阈值）
df_seg <- merged_tmb %>%
  filter(!is.na(tmb_per_mb), tmb_per_mb > 0) %>%
  filter(
    tmb_per_mb >= quantile(tmb_per_mb, 0.025) &
      tmb_per_mb <= quantile(tmb_per_mb, 0.975)
  ) %>%
  arrange(tmb_per_mb) %>%
  mutate(
    rank      = row_number(),
    log10_tmb = log10(tmb_per_mb)
  )

# Step 2: 基础线性模型
lm_base <- lm(log10_tmb ~ rank, data = df_seg)

# Step 3: 网格搜索初始 psi，找最稳健的拐点
# 在 rank 的 5%~95% 范围内均匀取候选初始值
psi_grid <- quantile(df_seg$rank, probs = seq(0.05, 0.95, by = 0.05))

bp_results <- map_dfr(psi_grid, function(p) {
  tryCatch({
    fit <- segmented(
      lm_base,
      seg.Z = ~rank,
      psi   = list(rank = p),
      control = seg.control(it.max = 1000, tol = 1e-7, display = FALSE)
    )
    data.frame(
      init_psi     = p,
      converged_bp = fit$psi[, "Est."],
      bp_se        = fit$psi[, "St.Err"],
      converged    = TRUE
    )
  }, error = function(e) {
    data.frame(init_psi = p, converged_bp = NA, bp_se = NA, converged = FALSE)
  })
})

cat("Grid search results:\n")
print(bp_results)

# 取收敛结果的众数区间（最多初始值收敛到的拐点）
bp_stable <- bp_results %>%
  filter(converged) %>%
  summarise(
    bp_mean   = mean(converged_bp, na.rm = TRUE),
    bp_median = median(converged_bp, na.rm = TRUE),
    bp_sd     = sd(converged_bp, na.rm = TRUE),
    n_converged = n()
  )
cat("Stable breakpoint (median rank):", bp_stable$bp_median, "\n")

# Step 4: 用稳健的初始值重新拟合最终模型
seg_final <- segmented(
  lm_base,
  seg.Z = ~rank,
  psi   = list(rank = bp_stable$bp_median),
  control = seg.control(it.max = 1000, tol = 1e-7, display = FALSE)
)

summary(seg_final)

# Step 5: 提取最终拐点，换算回真实 TMB 值
final_bp_rank <- seg_final$psi[, "Est."]
final_bp_se   <- seg_final$psi[, "St.Err"]

# 找最近 rank 对应的样本
nearest_idx      <- which.min(abs(df_seg$rank - final_bp_rank))
final_bp_log10   <- df_seg$log10_tmb[nearest_idx]
final_bp_tmb     <- 10^final_bp_log10   # 反变换，不需要 -1（因为没有 +1）

cat(sprintf(
  "Hypermutation threshold: rank = %.1f (SE = %.1f), TMB = %.2f mut/Mb\n",
  final_bp_rank, final_bp_se, final_bp_tmb
))

# Step 6: 保存拐点信息表
bp_table <- data.frame(
  breakpoint_rank    = final_bp_rank,
  breakpoint_rank_se = final_bp_se,
  log10_tmb_at_bp    = final_bp_log10,
  tmb_per_mb_at_bp   = final_bp_tmb
)
write_csv(bp_table, file.path(OUT_TABLES, "03_TMB_hypermutation_threshold.csv"))

# Step 7: 绘图
df_seg$fitted_seg <- fitted(seg_final)
write.csv(df_seg, file.path(OUT_TABLES, "02_TMB_broken_stick_plot_data.csv"))

# 拐点标注文字
bp_label <- sprintf("Threshold: %.1f mut/Mb\n(rank = %d)", final_bp_tmb, round(final_bp_rank))

p_broken_stick <- ggplot(df_seg, aes(x = rank, y = log10_tmb)) +
  geom_point(size = 0.3, alpha = 0.3, color = brewer.pal(9, "Blues")[6]) +
  geom_line(aes(y = fitted_seg), color = "black", linewidth = 0.9) +
  geom_vline(
    xintercept = final_bp_rank,
    linetype   = "dashed",
    color      = brewer.pal(9, "Set1")[1],
    linewidth  = 0.8
  ) +
  annotate(
    "label",
    x     = final_bp_rank,
    y     = max(df_seg$log10_tmb) * 0.5,
    label = bp_label,
    color = brewer.pal(9, "Set1")[1],
    size  = 3.5,
    hjust = -0.08,
    fontface = "bold"
  ) +
  labs(
    x     = "Sample rank (TMB ascending)",
    y     = expression(log[10]~"TMB (mut/Mb)"),
    title = "Broken-stick regression: hypermutation threshold"
  ) +
  theme_cowplot()

if (isTRUE(getOption("legacy.figure.output", FALSE))) {
  ggsave(file.path(OUT_FIGS, "02_TMB_broken_stick.pdf"), p_broken_stick, width = 10, height = 6)
  ggsave(file.path(OUT_FIGS, "02_TMB_broken_stick.png"), p_broken_stick, width = 10, height = 6, dpi = 300)
}

# Step 8: 用拐点将样本分为 hypermutated / non-hypermutated
merged_tmb <- merged_tmb %>%
  mutate(
    hypermutated = case_when(
      is.na(tmb_per_mb)          ~ NA_character_,
      tmb_per_mb >= final_bp_tmb ~ "Hypermutated",
      TRUE                       ~ "Non-hypermutated"
    )
  )

cat("Hypermutation classification:\n")
print(table(merged_tmb$hypermutated, useNA = "ifany"))

# 保存含分类的临床数据
write_csv(merged_tmb, file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv"))

cat("Part 3 complete.\n")
