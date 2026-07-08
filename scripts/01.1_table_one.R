###############################################################################
# Script: 01.1_table_one.R
# Purpose: Generate Table 1 summarizing the clinical characteristics of the cohort,
# Author: Pancheng Chen
# Date: 2026-06-08
###############################################################################

# ---- 0. Environment Setup ----
rm(list=ls())
gc()
# Set directories
PROJECT_DIR <- here::here()
RAW_DIR <- file.path(PROJECT_DIR, "data/raw")
PROCESSED_DIR <- file.path(PROJECT_DIR, "data/processed")
OUT_TABLES <- file.path(PROJECT_DIR, "output/Tables")
OUT_FIGS <- file.path(PROJECT_DIR, "output/Figures")
source(file.path(PROJECT_DIR, "scripts/00_pipelines.R"))

# ---- 1. Load Data ----
clinical_data <- fread(
  file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv"),
  data.table = FALSE) %>%
  janitor::clean_names() %>%
  filter(sample_type_detailed == "Primary tumor")

# ---- 2. Generate Table 1 ----
##基线表走起
library(gtsummary)
# # 把all_df的Code这列删除
# t_clinical_data <- clinical_data %>%
#   select('age_at_seq_report','age_group','sex','primary_race') %>% 
#   tbl_summary(
#     by = age_group,
#     statistic = list(
#       all_continuous() ~ "{mean} ({sd})", # will display: mean (standard deviation)
#       all_categorical() ~ "{n} / {N} ({p}%)" # will display: n / N (percentage)
#     ),
#     missing = "no"
#   ) %>%
#   add_overall() %>% # statistics for all observations
#   #add_p() %>% # add p-values
#   bold_labels() %>% # make label in bold
#   italicize_levels() # make categories in label in italic

t_clinical_data <- clinical_data %>%
  select('age_at_seq_report','age_group','sex','primary_race','cancer_type') %>% 
  tbl_summary(
    by = age_group,
    statistic = list(
      all_continuous() ~ "{mean} ({sd})", # will display: mean (standard deviation)
      all_categorical() ~ "{n} / {N} ({p}%)" # will display: n / N (percentage)
    ),
    missing = "no"
  ) %>%
  add_overall() %>% # statistics for all observations
  #add_p() %>% # add p-values
  bold_labels() %>% # make label in bold
  italicize_levels() # make categories in label in italic
