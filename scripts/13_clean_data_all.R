###############################################################################
# Script: 13_clean_data_all.R
# Purpose: 对所有数据库的临床数据进行清洗并合并，确定纳入和排除标准，统计基线数据
# Author: Pan-cancer Analysis Project
# Date: 2026-03-10
# Output: 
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

# ---- 1. genie数据 ----
#需要保留的行：c('donor_id','sample_id', 'age', 'sex', 'primary_race', 'cancer_type', 'sample_type')
clinical_genie <- fread(
  file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv"),data.table = FALSE) %>%
  janitor::clean_names() %>%
  mutate(
    age_group = ifelse(is.na(age_group), "Unknown", age_group),
    tmb = as.numeric(tmb),
    sex = ifelse(is.na(sex), "Unknown", sex),
    primary_race = ifelse(is.na(primary_race), "Unknown", primary_race)
  ) %>%
  filter(sample_type_detailed == "Primary tumor" & sample_class == "Tumor")
clinical_genie <- clinical_genie %>%
  mutate(
    donor_id = as.character(patient_id),
    sample_id = as.character(sample_id),
    age = age_at_seq_report,
    sex = sex,
    race = primary_race,
    cancer_type = ifelse((cancer_type %in% CANCER_TYPES), cancer_type, "Other"),
    sample_type = sample_type_detailed,
    data_base = "GENIE",
    assay = seq_assay_id
  ) %>%
  select('donor_id','sample_id', 'age', 'sex', 'primary_race', 'cancer_type', 'sample_type', 'data_base', 'assay')
colnames(clinical_genie)

# ---- 2. TCGA数据 ----
clinical_tcga <- fread(
  file.path(RAW_DIR,"tcga/clinical_data_tcga")) %>% 
  filter(substr(sample, 14, 15) == "01") %>% 
  mutate(
    donor_id = as.character(`_PATIENT`),
    sample_id = as.character(sample),
    age = age_at_initial_pathologic_diagnosis,
    sex = ifelse(gender == "MALE", 'Male', 'Female'),
    primary_race = case_when(
      race == "WHITE" ~ "White",
      race == "BLACK OR AFRICAN AMERICAN" ~ "Black",
      race == "ASIAN" ~ "Asian",
      TRUE ~ "Unknown"
    ),
    cancer_type = case_when(
      # 呼吸系统
      `cancer type abbreviation` %in% c("LUAD", "LUSC") ~ "Non-Small Cell Lung Cancer",
      `cancer type abbreviation` == "MESO"              ~ "Small Cell Lung Cancer",
      
      # 消化系统
      `cancer type abbreviation` == "ESCA"              ~ "Esophagogastric Cancer",
      `cancer type abbreviation` %in% c("COAD", "READ") ~ "Colorectal Cancer",
      `cancer type abbreviation` == "PAAD"              ~ "Pancreatic Cancer",
      `cancer type abbreviation` %in% c("LIHC", "CHOL") ~ "Hepatobiliary Cancer",
      `cancer type abbreviation` == "STAD"              ~ "Gastric Cancer",
      
      # 泌尿系统
      `cancer type abbreviation` %in% c("KIRC", "KIRP", "KICH") ~ "Renal Cell Carcinoma",
      `cancer type abbreviation` == "BLCA"              ~ "Bladder Cancer",
      
      # 男性生殖系统
      `cancer type abbreviation` == "PRAD"              ~ "Prostate Cancer",
      
      # 女性生殖系统
      `cancer type abbreviation` == "BRCA"              ~ "Breast Cancer",
      `cancer type abbreviation` == "OV"                ~ "Ovarian Cancer",
      `cancer type abbreviation` == "UCEC"              ~ "Endometrial Cancer",
      `cancer type abbreviation` == "CESC"              ~ "Cervical Cancer",
      
      # 神经系统
      `cancer type abbreviation` %in% c("GBM", "LGG")  ~ "Glioma",
      
      # 皮肤系统
      `cancer type abbreviation` == "SKCM"              ~ "Melanoma",
      
      # 头颈部
      `cancer type abbreviation` == "HNSC"              ~ "Head and Neck Cancer",
      
      # 内分泌系统
      `cancer type abbreviation` == "THCA"              ~ "Thyroid Cancer",
      `cancer type abbreviation` == "ACC"               ~ "Adrenal Cortical Carcinoma",
      
      # 血液系统
      `cancer type abbreviation` == "LAML"              ~ "Acute Myeloid Leukemia",
      
      # 骨与软组织
      `cancer type abbreviation` == "SARC"              ~ "Soft Tissue Sarcoma",
      
      # 其他
      TRUE ~ "Other"
    ),
    sample_type = "Primary tumor",
    data_base = "TCGA",
    assay = "WES"
  ) %>%
  select('donor_id','sample_id', 'age', 'sex', 'primary_race', 'cancer_type', 'sample_type', 'data_base', 'assay')
# ---- 3. PCAWG数据 ----
donor_clinical_pcawg <- read_excel(
  file.path(RAW_DIR,"pcawg/clinical_and_histology/pcawg_donor_clinical_August2016_v9.xlsx")) 
sample_clinical_pcawg <- read_excel(
  file.path(RAW_DIR,"pcawg/clinical_and_histology/pcawg_specimen_histology_August2016_v9.xlsx")) 
# 把两个表合并，保留需要的列，过滤掉不符合条件的样本
clinical_pcawg <- merge(donor_clinical_pcawg, sample_clinical_pcawg, by.x = "icgc_donor_id", by.y = "icgc_donor_id") %>% 
  #distinct(donor_id, .keep_all = TRUE) %>% 
  filter(donor_wgs_included_excluded.y %in% c("Included") & specimen_library_strategy == "WGS") %>%
  mutate(
    donor_id = as.character(icgc_donor_id),
    sample_id = as.character(icgc_sample_id),
    age = donor_age_at_diagnosis,
    sex = case_when(
      donor_sex == "male" ~ "Male",
      donor_sex == "female" ~ "Female",
      TRUE ~ "Unknown"
    ),
    primary_race = "Unknown",
    cancer_type = case_when(
      # 呼吸系统 - Non-Small Cell Lung Cancer
      str_starts(donor_diagnosis_icd10, "C33") |
        str_starts(donor_diagnosis_icd10, "C34")  ~ "Non- Small Cell Lung Cancer",
      # 呼吸系统 - Small Cell Lung Cancer (间皮瘤/胸膜)
      donor_diagnosis_icd10 %in% c("C38.4", "C39.9", "C45")            ~ "Small Cell Lung Cancer",
      # 消化系统 - Esophagogastric Cancer
      str_starts(donor_diagnosis_icd10, "C15")                          ~ "Esophagogastric Cancer",
      # 消化系统 - Gastric Cancer
      str_starts(donor_diagnosis_icd10, "C16")                          ~ "Gastric Cancer",
      # 消化系统 - Colorectal Cancer
      str_starts(donor_diagnosis_icd10, "C18") |
        str_starts(donor_diagnosis_icd10, "C19") |
        str_starts(donor_diagnosis_icd10, "C20") |
        str_starts(donor_diagnosis_icd10, "C21")                          ~ "Colorectal Cancer",
      # 消化系统 - Hepatobiliary Cancer
      str_starts(donor_diagnosis_icd10, "C22") |
        str_starts(donor_diagnosis_icd10, "C23") |
        str_starts(donor_diagnosis_icd10, "C24")                          ~ "Hepatobiliary Cancer",
      # 消化系统 - Pancreatic Cancer
      str_starts(donor_diagnosis_icd10, "C25")                          ~ "Pancreatic Cancer",
      # 泌尿系统 - Renal Cell Carcinoma
      str_starts(donor_diagnosis_icd10, "C64") |
        str_starts(donor_diagnosis_icd10, "C65") |
        str_starts(donor_diagnosis_icd10, "C66")                          ~ "Renal Cell Carcinoma",
      # 泌尿系统 - Bladder Cancer
      str_starts(donor_diagnosis_icd10, "C67") |
        str_starts(donor_diagnosis_icd10, "C68")                          ~ "Bladder Cancer",
      # 男性生殖系统 - Prostate Cancer
      str_starts(donor_diagnosis_icd10, "C61")                          ~ "Prostate Cancer",
      # 女性生殖系统 - Breast Cancer
      str_starts(donor_diagnosis_icd10, "C50")                          ~ "Breast Cancer",
      # 女性生殖系统 - Ovarian Cancer
      str_starts(donor_diagnosis_icd10, "C56") |
        str_starts(donor_diagnosis_icd10, "C57")                          ~ "Ovarian Cancer",
      # 女性生殖系统 - Endometrial Cancer
      str_starts(donor_diagnosis_icd10, "C54") |
        str_starts(donor_diagnosis_icd10, "C55")                          ~ "Endometrial Cancer",
      # 女性生殖系统 - Cervical Cancer
      str_starts(donor_diagnosis_icd10, "C53")                          ~ "Cervical Cancer",
      # 神经系统 - Glioma
      str_starts(donor_diagnosis_icd10, "C71") |
        str_starts(donor_diagnosis_icd10, "C72")                          ~ "Glioma",
      # 皮肤系统 - Melanoma
      str_starts(donor_diagnosis_icd10, "C43")                          ~ "Melanoma",
      # 头颈部 - Head and Neck Cancer
      str_starts(donor_diagnosis_icd10, "C00") |
        str_starts(donor_diagnosis_icd10, "C01") |
        str_starts(donor_diagnosis_icd10, "C02") |
        str_starts(donor_diagnosis_icd10, "C03") |
        str_starts(donor_diagnosis_icd10, "C04") |
        str_starts(donor_diagnosis_icd10, "C05") |
        str_starts(donor_diagnosis_icd10, "C06") |
        str_starts(donor_diagnosis_icd10, "C07") |
        str_starts(donor_diagnosis_icd10, "C08") |
        str_starts(donor_diagnosis_icd10, "C09") |
        str_starts(donor_diagnosis_icd10, "C10") |
        str_starts(donor_diagnosis_icd10, "C12") |
        str_starts(donor_diagnosis_icd10, "C13") |
        str_starts(donor_diagnosis_icd10, "C14") |
        str_starts(donor_diagnosis_icd10, "C30") |
        str_starts(donor_diagnosis_icd10, "C31") | 
        str_starts(donor_diagnosis_icd10, "C32")                          ~ "Head and Neck Cancer",
      # 头颈部 - Nasopharyngeal Cancer
      str_starts(donor_diagnosis_icd10, "C11")                          ~ "Nas opharyngeal Cancer",
      # 内分泌系统 - Thyroid Cancer
      str_starts(donor_diagnosis_icd10, "C73")                          ~ "Thyroid Cancer",
      # 内分泌系统 - Adrenal Cortical Carcinoma
      str_starts(donor_diagnosis_icd10, "C74")                          ~ "Adrenal Cortical Carcinoma",
      # 血液系统 - Acute Myeloid Leukemia (暂无精确AML编码，用C84近似)
      donor_diagnosis_icd10 == "C84"                                     ~ "Acute Myeloid Leukemia",
      # 骨与软组织 - Soft Tissue Sarcoma
      str_starts(donor_diagnosis_icd10, "C47") |
        str_starts(donor_diagnosis_icd10, "C48") |
        str_starts(donor_diagnosis_icd10, "C49")                          ~ "Soft Tissue Sarcoma",
      # 骨与软组织 - Osteosarcoma
      str_starts(donor_diagnosis_icd10, "C40") |
        str_starts(donor_diagnosis_icd10, "C41")                          ~ "Osteosarcoma",
      # 其他
      TRUE ~ "Other"),
    sample_type = "Unknown",
    data_base = "PCAWG",
    assay = "WGS"
  ) %>%
  select('donor_id','sample_id', 'age', 'sex', 'primary_race', 'cancer_type', 'sample_type', 'data_base', 'assay')

# # ---- 3. ICGC数据 ----  
# clinical_icgc <- fread(
#   file.path(RAW_DIR,"icgc/clinical_data/clinical_merged.tsv")) %>% 
#   distinct(donor_id, .keep_all = TRUE) %>% 
#   filter(specimen_type %in% c('Primary tumour', 'Metastatic tumour')) %>%
#   mutate(
#     donor_id = as.character(submitter_donor_id),
#     sample_id = as.character(submitter_sample_id),
#     age = age_at_diagnosis,
#     sex = gender,
#     primary_race = "Unknown",
#     cancer_type = case_when(
#       # 呼吸系统 - Non-Small Cell Lung Cancer
#       str_starts(cancer_type_code, "C33") |
#         str_starts(cancer_type_code, "C34")                          ~ "Non-Small Cell Lung Cancer",
#       
#       # 呼吸系统 - Small Cell Lung Cancer (间皮瘤/胸膜)
#       cancer_type_code %in% c("C38.4", "C39.9", "C45")            ~ "Small Cell Lung Cancer",
#       
#       # 消化系统 - Esophagogastric Cancer
#       str_starts(cancer_type_code, "C15")                          ~ "Esophagogastric Cancer",
#       
#       # 消化系统 - Gastric Cancer
#       str_starts(cancer_type_code, "C16")                          ~ "Gastric Cancer",
#       
#       # 消化系统 - Colorectal Cancer
#       str_starts(cancer_type_code, "C18") |
#         str_starts(cancer_type_code, "C19") |
#         str_starts(cancer_type_code, "C20") |
#         str_starts(cancer_type_code, "C21")                          ~ "Colorectal Cancer",
#       
#       # 消化系统 - Hepatobiliary Cancer
#       str_starts(cancer_type_code, "C22") |
#         str_starts(cancer_type_code, "C23") |
#         str_starts(cancer_type_code, "C24")                          ~ "Hepatobiliary Cancer",
#       
#       # 消化系统 - Pancreatic Cancer
#       str_starts(cancer_type_code, "C25")                          ~ "Pancreatic Cancer",
#       
#       # 泌尿系统 - Renal Cell Carcinoma
#       str_starts(cancer_type_code, "C64") |
#         str_starts(cancer_type_code, "C65") |
#         str_starts(cancer_type_code, "C66")                          ~ "Renal Cell Carcinoma",
#       
#       # 泌尿系统 - Bladder Cancer
#       str_starts(cancer_type_code, "C67") |
#         str_starts(cancer_type_code, "C68")                          ~ "Bladder Cancer",
#       
#       # 男性生殖系统 - Prostate Cancer
#       str_starts(cancer_type_code, "C61")                          ~ "Prostate Cancer",
#       
#       # 女性生殖系统 - Breast Cancer
#       str_starts(cancer_type_code, "C50")                          ~ "Breast Cancer",
#       
#       # 女性生殖系统 - Ovarian Cancer
#       str_starts(cancer_type_code, "C56") |
#         str_starts(cancer_type_code, "C57")                          ~ "Ovarian Cancer",
#       
#       # 女性生殖系统 - Endometrial Cancer
#       str_starts(cancer_type_code, "C54") |
#         str_starts(cancer_type_code, "C55")                          ~ "Endometrial Cancer",
#       
#       # 女性生殖系统 - Cervical Cancer
#       str_starts(cancer_type_code, "C53")                          ~ "Cervical Cancer",
#       
#       # 神经系统 - Glioma
#       str_starts(cancer_type_code, "C71") |
#         str_starts(cancer_type_code, "C72")                          ~ "Glioma",
#       
#       # 皮肤系统 - Melanoma
#       str_starts(cancer_type_code, "C43")                          ~ "Melanoma",
#       
#       # 头颈部 - Head and Neck Cancer
#       str_starts(cancer_type_code, "C00") |
#         str_starts(cancer_type_code, "C01") |
#         str_starts(cancer_type_code, "C02") |
#         str_starts(cancer_type_code, "C03") |
#         str_starts(cancer_type_code, "C04") |
#         str_starts(cancer_type_code, "C05") |
#         str_starts(cancer_type_code, "C06") |
#         str_starts(cancer_type_code, "C07") |
#         str_starts(cancer_type_code, "C08") |
#         str_starts(cancer_type_code, "C09") |
#         str_starts(cancer_type_code, "C10") |
#         str_starts(cancer_type_code, "C12") |
#         str_starts(cancer_type_code, "C13") |
#         str_starts(cancer_type_code, "C14") |
#         str_starts(cancer_type_code, "C30") |
#         str_starts(cancer_type_code, "C31") |
#         str_starts(cancer_type_code, "C32")                          ~ "Head and Neck Cancer",
#       
#       # 头颈部 - Nasopharyngeal Cancer
#       str_starts(cancer_type_code, "C11")                          ~ "Nasopharyngeal Cancer",
#       
#       # 内分泌系统 - Thyroid Cancer
#       str_starts(cancer_type_code, "C73")                          ~ "Thyroid Cancer",
#       
#       # 内分泌系统 - Adrenal Cortical Carcinoma
#       str_starts(cancer_type_code, "C74")                          ~ "Adrenal Cortical Carcinoma",
#       
#       # 血液系统 - Acute Myeloid Leukemia (暂无精确AML编码，用C84近似)
#       cancer_type_code == "C84"                                     ~ "Acute Myeloid Leukemia",
#       
#       # 骨与软组织 - Soft Tissue Sarcoma
#       str_starts(cancer_type_code, "C47") |
#         str_starts(cancer_type_code, "C48") |
#         str_starts(cancer_type_code, "C49")                          ~ "Soft Tissue Sarcoma",
#       
#       # 骨与软组织 - Osteosarcoma
#       str_starts(cancer_type_code, "C40") |
#         str_starts(cancer_type_code, "C41")                          ~ "Osteosarcoma",
#       
#       # 其他
#       TRUE ~ "Other"),
#     sample_type = ifelse(specimen_type == "Primary tumour", "Primary tumor", "Metastatic tumor"),
#     data_base = "ICGC"
#     ) %>%
#   select('donor_id','sample_id', 'age', 'sex', 'primary_race', 'cancer_type', 'sample_type', 'data_base')

# # ---- 4. origimed数据（不能用就算啦） ----
# origimed_patient <- fread(
#   file.path(RAW_DIR,"origimed/pan_origimed_2020/data_clinical_sample.txt"), skip = 4)
#   mutate(
#     donor_id = as.character(PATIENT_ID),
#     sample_id = as.character(SAMPLE_ID),
#     
#   )%>%
#   select('donor_id','sample_id', 'age', 'sex', 'primary_race', 'cancer_type', 'sample_type')

# ---- 4. 合并数据 ----
clinical_all <- bind_rows(clinical_genie, clinical_tcga, clinical_pcawg) %>% 
  mutate(
    age_group = case_when(
      age < 50 ~ "EO",
      age >= 50 ~ "LO",
      TRUE ~ "Unknown"
    )
  )

write.csv(clinical_all, file.path(PROCESSED_DIR, "clinical_all.csv"), row.names = FALSE)

# ---- 5. 统计基线数据 (tableone) ----
library(tableone)

# 定义要展示的变量
vars <- c("age", "age_group", "sex", "primary_race", "cancer_type", "sample_type")

# 定义分类变量（非连续的都列进去）
cat_vars <- c("age_group", "sex", "primary_race", "cancer_type", "sample_type")

# 创建 Table 1
table1 <- CreateTableOne(
  vars = vars,
  strata = "data_base",        # 按数据库分组
  test = FALSE,
  data = clinical_all,
  factorVars = cat_vars,
  addOverall = TRUE             # 添加总体列
)

# 打印（showAllLevels 展示所有分类水平）
print(table1, 
      showAllLevels = TRUE, 
      formatOptions = list(big.mark = ","))

# 导出为 CSV
table1_export <- print(table1, 
                       showAllLevels = TRUE, 
                       printToggle = FALSE,      # 不在控制台打印
                       noSpaces = TRUE)          # 去掉多余空格

write.csv(table1_export, 
          file.path(OUT_TABLES, "13_baseline_table1.csv"), 
          row.names = TRUE)
