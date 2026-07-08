###############################################################################
# Script: 14_signature_analyze.R
# Purpose: 对找到的signature进行统计分析
# Author: Pancheng Chen
# Date: 2026-03-19
# Input: Assignment_Solution_Activities.txt (signature文件), clinical_with_tmb_classified.csv (临床数据文件)
# Assignment_Solution_Samples_Stats.txt (signature统计文件)
# Output: bubble.plot.pdf (气泡图, 行为signature，列为癌种，气泡大小代表差异，气泡分两半用颜色表示SBS的contribution,
# 右边的条形注释显著的数量，上面的条形注释各个signature的平均差异。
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

max_proportion_zero <- 0.95
p_threshold <- 0.1

# ---- 1. Load Data ----

# Load clinical data，只要高突变负荷的原发肿瘤样本
clinical_data <- fread(
  file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv"),
  data.table = FALSE) %>%
  janitor::clean_names() %>% 
  filter(hypermutated == 'Hypermutated' & sample_type_detailed == "Primary tumor")
# Load signature data
signature_data <- read.table(file.path(PROCESSED_DIR, "Assignment_Solution_Activities.txt"), 
                             header = TRUE, sep = "\t")
int <- intersect(clinical_data$sample_id, signature_data$Samples)
signature_data <- signature_data %>%
  filter(Samples %in% int) %>%
  column_to_rownames("Samples") 
# 将绝对计数转换为相对贡献，标准化：每个signature/每个样本总突变数
signature_data <- sweep(signature_data, 1, rowSums(signature_data), FUN = "/")

clinical_data <- clinical_data %>%
  filter(sample_id %in% int) %>%
  column_to_rownames("sample_id")
clinical_data$age_group <- factor(clinical_data$age_group, levels = c("LO", "EO"))

# ---- 2. Analyze Signatures ----
# 先选择一种肿瘤进行测试
tumor_type <- "Non-Small Cell Lung Cancer"
all_regression_results <- data.frame()
regression_results <- data.frame()
all_significant_results <- data.frame()
for (tumor_type in CANCER_TYPES_16) {
  cat("Processing", tumor_type, "...\n")
  
  tumor_clinical_data <- clinical_data %>%
    filter(cancer_type == tumor_type)
  # 进行筛选
  tumor_signature_data <- signature_data %>%
     filter(rownames(signature_data) %in% rownames(tumor_clinical_data))
  zero_prop <- colMeans(tumor_signature_data == 0, na.rm = TRUE)
  tumor_signature_data <- tumor_signature_data[, zero_prop <= max_proportion_zero]
  
  #合并
  # 用logistic regression比较早发和晚发之间的signature贡献差异
  combined_data <- cbind(tumor_clinical_data, tumor_signature_data) %>% 
    filter(!is.na(age_group)) 
  for (signature in colnames(tumor_signature_data)) {
    combined_data$signature <- combined_data[,signature]
    tryCatch({
      model <- lm(signature ~ age_group + center + sex + primary_race, data = combined_data)
      summary_model <- summary(model)
      p_value <- coef(summary_model)[2, "Pr(>|t|)"]
      estimate <- coef(summary_model)[2, "Estimate"]
      regression_results <- data.frame(cancer_type = tumor_type, signature = signature, estimate = estimate, p_value = p_value)
      all_regression_results <- rbind(all_regression_results, regression_results)
    }, error = function(e) {
      cat("Error processing", signature, "in", tumor_type, ":", e$message, "\n")
    })
  }
}
all_regression_results$adjusted_p_value <- p.adjust(all_regression_results$p_value, method = "fdr")
all_significant_results <- all_regression_results %>%
  filter(adjusted_p_value < p_threshold)

# ---- 4. Save results ----
write.csv(all_regression_results, file.path(OUT_TABLES, "14_signature_regression_results.csv"), row.names = FALSE)
write.csv(all_significant_results, file.path(OUT_TABLES, "14_signature_significant_results.csv"), row.names = FALSE)


# ---- 5. 用卡方检验做 ----
tumor_type <- "Non-Small Cell Lung Cancer"
all_regression_results <- data.frame()
regression_results <- data.frame()
all_significant_results <- data.frame()

for (tumor_type in CANCER_TYPES_16) {
  cat("Processing", tumor_type, "...\n")
  
  tumor_clinical_data <- clinical_data %>%
    filter(cancer_type == tumor_type)
  # 进行筛选
  tumor_signature_data <- signature_data %>%
    filter(rownames(signature_data) %in% rownames(tumor_clinical_data)) %>% 
    mutate_all(~ ifelse(. > 0, 1, 0)) # 转换为二元数据，是否有贡献
  zero_prop <- colMeans(tumor_signature_data == 0, na.rm = TRUE)
  tumor_signature_data <- tumor_signature_data[, zero_prop <= max_proportion_zero]
  
  #合并
  # 用卡方检验比较早发和晚发之间的signature贡献差异
  combined_data <- cbind(tumor_clinical_data, tumor_signature_data) %>% 
    filter(!is.na(age_group)) 
  
  for (signature in colnames(tumor_signature_data)) {
    contingency_table <- table(combined_data$age_group, combined_data[[signature]])
    test_result <- chisq.test(contingency_table)
    #加上EO和LO的比例
    eo_count <- sum(combined_data$age_group == "EO" & combined_data[[signature]] == 1)
    lo_count <- sum(combined_data$age_group == "LO" & combined_data[[signature]] == 1)
    eo_total <- sum(combined_data$age_group == "EO")
    lo_total <- sum(combined_data$age_group == "LO")
    eo_prop <- eo_count / eo_total
    lo_prop <- lo_count / lo_total
    # estimate <- eo_prop - lo_prop
    p_value <- test_result$p.value
    estimate <- test_result$statistic
    regression_results <- data.frame(cancer_type = tumor_type, signature = signature, estimate = estimate, p_value = p_value, 
                                     eo_count = eo_count, eo_total = eo_total, eo_prop = eo_prop,
                                     lo_count = lo_count, lo_total=lo_total, lo_prop = lo_prop)
    all_regression_results <- rbind(all_regression_results, regression_results)
  }
}
all_regression_results$adjusted_p_value <- p.adjust(all_regression_results$p_value, method = "fdr")
all_significant_results <- all_regression_results %>%
  filter(adjusted_p_value < p_threshold)

# ---- 6. Save results ----
write.csv(all_regression_results, file.path(OUT_TABLES, "14_signature_chisq_results.csv"), row.names = FALSE)
write.csv(all_significant_results, file.path(OUT_TABLES, "14_signature_chisq_significant_results.csv"), row.names = FALSE)
