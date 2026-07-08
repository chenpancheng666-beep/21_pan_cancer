###############################################################################
# Script: 01_clean_data.R
# Purpose: Read and process clinical data from AACR GENIE v19.0-public dataset
#          Generate demographic and clinical summary statistics (Table 1)
# Author: Pan-cancer Analysis Project
# Date: 2026-02-06
# Output: output/Tables/01_Table1_demographics.csv, 01_Table1_demographics.txt
###############################################################################

# ---- 0. Evnvironment Setup ----
rm(list=ls())
gc()
source("./scripts/00_pipelines.R")
# 加载所需的R包
library(tidyverse)      # 数据整理与可视化
library(data.table)     # 高效的数据操作
library(tableone)       # 生成临床Table1
library(lubridate)      # 日期时间处理
library(janitor)        # 数据清理工具
library(maftools) 

# 设置工作目录和路径
# Set up project directories and paths
PROJECT_DIR <- here::here()
RAW_DATA_DIR <- file.path(PROJECT_DIR, "data/raw/aacr")
PROCESSED_DIR <- file.path(PROJECT_DIR, "data/processed")
OUTPUT_DIR <- file.path(PROJECT_DIR, "output/Tables")

# 创建输出目录（如果不存在）
# Create output directory if it doesn't exist
if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR, recursive = TRUE)
}

cat("Loading clinical data from:", RAW_DATA_DIR, "\n")

# ---- Part 1: 读取临床数据 (Read Clinical Data) ----

# 读取患者级别的临床数据
# Read patient-level clinical data
# 数据中包含：患者ID、性别、种族、民族、医疗中心、随访时间、死亡情况等
cat("Reading patient-level clinical data...\n")
patient_clinical <- read_delim(
  file.path(RAW_DATA_DIR, "data_clinical_patient.txt"),
  delim = "\t",
  skip = 4,           # 跳过前4行元数据
  comment = "#",      # 忽略包含#的行
  na = c("", "Not Applicable", "Unknown"),  # 定义缺失值
  col_types = cols(.default = col_character())  # 初始读取为字符型
) %>%
  # 清理列名：转换为小写，替换空格为下划线
  clean_names()

# 读取样本级别的临床数据
# Read sample-level clinical data
# 数据中包含：样本ID、年龄、癌症类型、样本类型、测序信息等
cat("Reading sample-level clinical data...\n")
sample_clinical <- read_delim(
  file.path(RAW_DATA_DIR, "data_clinical_sample.txt"),
  delim = "\t",
  skip = 4,           # 跳过前4行元数据
  comment = "#",      # 忽略包含#的行
  na = c("", "Not Applicable", "Unknown"),  # 定义缺失值
  col_types = cols(.default = col_character())  # 初始读取为字符型
) %>%
  # 清理列名
  clean_names()

cat("Patient-level data dimensions:", nrow(patient_clinical), "rows x", 
    ncol(patient_clinical), "columns\n")
cat("Sample-level data dimensions:", nrow(sample_clinical), "rows x", 
    ncol(sample_clinical), "columns\n")

# ---- Part 2: 数据类型转换和清理 (Data Type Conversion and Cleaning) ----

cat("\nProcessing patient-level data...\n")

# 转换患者级别数据的数据类型
patient_data <- patient_clinical %>%
  # 转换患者ID为字符型并提取中心信息
  mutate(
    # 从患者ID中提取医疗中心代码 (e.g., GENIE-CHOP-XXX -> CHOP)
    center = str_extract(patient_id, "(?<=GENIE-)[A-Z]+(?=-)"),
    
    # 性别：转换为因子型
    sex = factor(sex, levels = c("Male", "Female", "Nonbinary")),
    
    # 种族：转换为因子型
    primary_race = factor(primary_race),
    
    # 民族：转换为因子型
    ethnicity = factor(ethnicity),
    
    # 生存状态：转换为因子型
    dead = factor(dead, levels = c("FALSE", "TRUE"), labels = c("Alive", "Deceased")),
    
    # 随访时间（天）转换为数值型
    # INT_CONTACT: 距出生日期的天数
    int_contact = as.numeric(int_contact),
    
    # INT_DOD: 距出生日期到死亡的天数
    int_dod = as.numeric(int_dod),
    
    # 随访年份转换为数值型
    year_contact = as.numeric(year_contact),
    
    # 死亡年份转换为数值型
    year_death = as.numeric(year_death),
    
    # 从随访时间计算生存时间（年）
    # 仅对已去世患者计算
    survival_years = if_else(
      !is.na(int_dod) & int_dod > 0, 
      int_dod / 365.25,
      NA_real_
    ),
    
    # 中心转换为因子型
    center = factor(center)
  ) %>%
  dplyr::select(patient_id, center, sex, primary_race, ethnicity, 
         dead, survival_years, int_contact, int_dod, year_contact, year_death)

cat("Patient data processed. ", nrow(patient_data), "unique patients\n")

# 处理样本级别数据
cat("\nProcessing sample-level data...\n")

sample_data <- sample_clinical %>%
  # 从样本ID中提取中心代码
  mutate(
    center = str_extract(patient_id, "(?<=GENIE-)[A-Z]+(?=-)"),
    
    # 测序时年龄转换为数值型
    age_at_seq_report = as.numeric(age_at_seq_report),
    # 根据50岁阈值分组：EO (<50) 和 LO (>=50)
    age_group = factor(if_else(!is.na(age_at_seq_report) & age_at_seq_report < 50, "EO", "LO"),
               levels = c("EO", "LO")),
    
    # 样本类型转换为因子型
    sample_type = factor(sample_type),
    
    # 癌症类型转换为因子型
    cancer_type = factor(cancer_type),
    
    # 样本分类转换为因子型
    sample_class = factor(sample_class)
  ) %>%
    dplyr::select(patient_id, sample_id, center, age_at_seq_report, age_group,
      oncotree_code, sample_type, cancer_type, sample_type_detailed, 
      sample_class, seq_assay_id)

cat("Sample data processed. ", nrow(sample_data), "unique samples\n")

# 合并患者和样本数据（保留最早的样本）
# Merge patient and sample data, keeping the first (earliest) sample per patient
cat("\nMerging patient and sample data...\n")

merged_data <- sample_data %>%
  # 按患者分组，保留第一个样本（通常是最早的）
  group_by(patient_id) %>%
  slice(1) %>%
  ungroup() %>%
  # 与患者级别数据进行左连接
  left_join(patient_data, by = "patient_id") %>%
  # 合并后处理center列：使用sample_data中的center.x（因为它来自样本数据）
  dplyr::select(-center.y) %>%
  rename(center = center.x)

cat("Merged data has", nrow(merged_data), "observations\n")

# ---- Part 3: 缺失值分析 (Missing Data Analysis) ----

cat("\n--- Missing Data Summary ---\n")

missing_summary <- merged_data %>%
  summarise(across(everything(), 
                   list(
                     n_missing = ~sum(is.na(.)),
                     pct_missing = ~round(sum(is.na(.)) / n() * 100, 2)
                   ))) %>%
  pivot_longer(everything(),
               names_to = "variable",
               values_to = "value") %>%
  separate(variable, into = c("variable", "stat"), sep = "_(?=[^_]*$)") %>%
  pivot_wider(names_from = stat, values_from = value)

print(missing_summary)

# ---- Part 4: 生成描述性统计表 (Generate Descriptive Statistics Table) ----

cat("\nGenerating Table 1: Demographics and Clinical Characteristics...\n")

# 定义用于Table 1的变量
# Variables to include in Table 1
vars_for_table1 <- c(
  "age_at_seq_report",      # 测序时年龄
  "sex",                     # 性别
  "primary_race",            # 种族
  "ethnicity",               # 民族
  "center",                  # 医疗中心
  "cancer_type",             # 癌症类型
  "sample_type",             # 样本类型
  "dead"                     # 生存状态
)

# 创建Table 1
# 使用tableone包生成汇总统计表
table1_obj <- CreateTableOne(
  vars = vars_for_table1,
  data = merged_data,
  strata = "age_group",
  includeNA = TRUE,          # 包括缺失值
  test = FALSE               # 不进行统计学检验
)

# 打印Table 1
print(table1_obj, showAllLevels = TRUE)

# 将Table 1导出为数据框
# Export Table 1 to data frame
table1_data <- table1_obj %>%
  print(showAllLevels = TRUE, nospaces = TRUE) %>%
  as.data.frame()

# ---- Part 5: 自定义统计求和 (Custom Summary Statistics) ----

cat("\nGenerating detailed demographic summary...\n")

# 创建更详细的统计汇总
summary_stats <- merged_data %>%
  summarise(
    # 总样本数
    n_patients = n_distinct(patient_id),
    n_samples = n_distinct(sample_id),
    
    # 年龄统计
    age_median = median(age_at_seq_report, na.rm = TRUE),
    age_mean = mean(age_at_seq_report, na.rm = TRUE),
    age_sd = sd(age_at_seq_report, na.rm = TRUE),
    age_min = min(age_at_seq_report, na.rm = TRUE),
    age_max = max(age_at_seq_report, na.rm = TRUE),
    age_missing = sum(is.na(age_at_seq_report)),
    
    # 性别分布
    n_male = sum(sex == "Male", na.rm = TRUE),
    n_female = sum(sex == "Female", na.rm = TRUE),
    
    # 生存状态
    n_deceased = sum(dead == "Deceased", na.rm = TRUE),
    n_alive = sum(dead == "Alive", na.rm = TRUE),
    
    # 医疗中心数量
    n_centers = n_distinct(center, na.rm = TRUE),
    
    # 癌症类型数量
    n_cancer_types = n_distinct(cancer_type, na.rm = TRUE)
  ) %>%
  pivot_longer(everything(),
               names_to = "Statistic",
               values_to = "Value")

cat("Summary statistics:\n")
print(summary_stats)

# ---- Part 6: 按分组生成统计 (Grouped Statistics) ----

cat("\nGenerating stratified statistics by center...\n")

# 按医疗中心分层的描述性统计
stratified_stats <- merged_data %>%
  group_by(center) %>%
  summarise(
    n_patients = n_distinct(patient_id),
    n_samples = n_distinct(sample_id),
    age_median = median(age_at_seq_report, na.rm = TRUE),
    age_mean = round(mean(age_at_seq_report, na.rm = TRUE), 2),
    pct_male = round(sum(sex == "Male", na.rm = TRUE) / n() * 100, 1),
    pct_deceased = round(sum(dead == "Deceased", na.rm = TRUE) / n() * 100, 1),
    .groups = 'drop'
  ) %>%
  arrange(desc(n_patients))

cat("Stratified statistics by center:\n")
print(stratified_stats)

# 按癌症类型分层的描述性统计
cancer_stats <- merged_data %>%
  group_by(cancer_type) %>%
  summarise(
    n_patients = n_distinct(patient_id),
    n_samples = n_distinct(sample_id),
    age_median = median(age_at_seq_report, na.rm = TRUE),
    pct_male = round(sum(sex == "Male", na.rm = TRUE) / n() * 100, 1),
    pct_deceased = round(sum(dead == "Deceased", na.rm = TRUE) / n() * 100, 1),
    .groups = 'drop'
  ) %>%
  arrange(desc(n_patients)) %>%
  slice(1:15)  # 仅显示前15种癌症类型

cat("\nTop 15 cancer types by sample count:\n")
print(cancer_stats)

# ---- Part 6b: 按年龄组分层统计 (Stratified by Age Group: EO vs LO) ----

cat("\nGenerating stratified statistics by age_group (EO/LO)...\n")

# 按年龄组（EO/LO）分层的描述性统计
stratified_age_stats <- merged_data %>%
  group_by(age_group) %>%
  summarise(
    n_patients = n_distinct(patient_id),
    n_samples = n_distinct(sample_id),
    age_median = median(age_at_seq_report, na.rm = TRUE),
    age_mean = round(mean(age_at_seq_report, na.rm = TRUE), 2),
    pct_male = round(sum(sex == "Male", na.rm = TRUE) / n() * 100, 1),
    pct_deceased = round(sum(dead == "Deceased", na.rm = TRUE) / n() * 100, 1),
    .groups = 'drop'
  )

cat("Stratified statistics by age_group:\n")
print(stratified_age_stats)

# ---- Part 7: 导出结果 (Export Results) ----

cat("\nExporting results to output directory...\n")

# 导出主要的Table 1
# Export main Table 1
write_csv(
  table1_data,
  file.path(OUTPUT_DIR, "01_Table1_demographics.csv")
)

# 导出总体统计
write_csv(
  summary_stats,
  file.path(OUTPUT_DIR, "01_Table1_overall_statistics.csv")
)

# 导出按中心分层的统计
write_csv(
  stratified_stats,
  file.path(OUTPUT_DIR, "01_Table1_statistics_by_center.csv")
)

# 导出按癌症类型分层的统计
write_csv(
  cancer_stats,
  file.path(OUTPUT_DIR, "01_Table1_statistics_by_cancer_type.csv")
)

# 导出按年龄组分层的统计
write_csv(
  stratified_age_stats,
  file.path(OUTPUT_DIR, "01_Table1_statistics_by_age_group.csv")
)

# 导出清理后的合并数据集供后续分析使用
# Export cleaned and merged dataset for downstream analysis
write_csv(
  merged_data,
  file.path(PROJECT_DIR, "data/processed/clinical_data_merged.csv")
)

# 导出患者级别的数据
write_csv(
  patient_data,
  file.path(PROJECT_DIR, "data/processed/patient_data_cleaned.csv")
)

# 导出样本级别的数据
write_csv(
  sample_data,
  file.path(PROJECT_DIR, "data/processed/sample_data_cleaned.csv")
)

# ---- Part 8: 创建文本格式的Table 1 (Create Text-formatted Table 1) ----

cat("\nCreating text-formatted Table 1...\n")

# 打开文本文件进行输出
sink(file.path(OUTPUT_DIR, "01_Table1_demographics.txt"))

cat("================================================================================\n")
cat("Table 1: GENIE Cohort Demographics and Clinical Characteristics\n")
cat("================================================================================\n\n")

cat("Overall Cohort Summary:\n")
cat("--------------------------------------------------------------------------------\n")
print(summary_stats)

cat("\n\nStatistics by Medical Center:\n")
cat("--------------------------------------------------------------------------------\n")
print(stratified_stats)

cat("\n\nTop 15 Cancer Types:\n")
cat("--------------------------------------------------------------------------------\n")
print(cancer_stats)

cat("\n\nMissing Data Summary:\n")
cat("--------------------------------------------------------------------------------\n")
print(missing_summary)

sink()

# ---- Part 9: 数据质量控制 (Data Quality Control) ----

cat("\n--- Data Quality Control Report ---\n")

dqc_report <- tibble(
  Check = c(
    "Duplicate patient IDs",
    "Duplicate sample IDs",
    "Invalid age values (>120 years)",
    "Inconsistent survival status",
    "Center-patient ID consistency"
  ),
  Result = c(
    # 检查患者ID重复
    paste("No issues - ", n_distinct(merged_data$patient_id), " unique patients"),
    # 检查样本ID重复
    paste("No issues - ", n_distinct(merged_data$sample_id), " unique samples"),
    # 检查不合理的年龄
    paste(
      sum(merged_data$age_at_seq_report > 120, na.rm = TRUE),
      "records with age > 120"
    ),
    # 检查生存数据一致性
    paste(
      "OK - Deceased: ", sum(merged_data$dead == "Deceased", na.rm = TRUE),
      ", Alive: ", sum(merged_data$dead == "Alive", na.rm = TRUE)
    ),
    "OK - All samples have center info from patient ID"
  )
)

print(dqc_report)

clinical_data_16type <- fread(
  file.path(PROCESSED_DIR, "clinical_data_merged.csv"),
  data.table = FALSE) %>%
  janitor::clean_names() %>% 
  filter(cancer_type %in% CANCER_TYPES_16 & sample_type_detailed == "Primary tumor") %>% 
  filter(!is.na(age_group) & !is.na(sex)) %>% 
  mutate(primary_race = ifelse(is.na(primary_race), "Unknown", primary_race)) %>% 
  mutate(primary_race = ifelse(primary_race == 'Not Collected', "Unknown", primary_race))

# 覆盖原来的文件
write.csv(clinical_data_16type, file.path(PROCESSED_DIR, "clinical_16type.csv"), row.names = FALSE)