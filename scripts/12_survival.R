###############################################################################
# Script: 12_survival.R
# Purpose: Perform survival analysis to evaluate the association between TMB, age group
# and patient outcomes across different cancer types. This includes Kaplan-Meier survival curves, log-rank tests, 
# and Cox proportional hazards models to assess the prognostic value of TMB while adjusting for potential confounders.
# Author: Pancheng Chen
# Date: 2026-02-23
# Output: PDF and PNG figures with statistics
###############################################################################

# ---- 0. Environment Setup ----
rm(list=ls())
gc()

source("./scripts/00_pipelines.R")

# Set directories
PROJECT_DIR <- here::here()
PROCESSED_DIR <- file.path(PROJECT_DIR, "data/processed")
RAW_DIR <- file.path(PROJECT_DIR, "data/raw")
OUT_TABLES <- file.path(PROJECT_DIR, "output/Tables")
OUT_FIGS <- file.path(PROJECT_DIR, "output/Figures")

# ---- 1. Parameters ----
# Specify cancer types for analysis (top 20 from data)
CANCER_TYPES_20 <- c(
  "Non-Small Cell Lung Cancer",
  "Colorectal Cancer",
  "Breast Cancer",
  "Glioma",
  "Pancreatic Cancer",
  "Melanoma",
  "Ovarian Cancer",
  "Endometrial Cancer",
  "Prostate Cancer",
  "Soft Tissue Sarcoma",
  "Esophagogastric Cancer",
  "Bladder Cancer",
  "Hepatobiliary Cancer",
  "Renal Cell Carcinoma",
  "Thyroid Cancer",
  "Head and Neck Cancer"
)
# Significance level
ALPHA <- 0.05
Q_THRESHOLD <- 0.1

# ---- 2. Load Data ----
clinical <- fread(
  file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv"),
  data.table = FALSE) %>%
  janitor::clean_names() %>%
  #filter(cancer_type %in% CANCER_TYPES_20 & sample_type_detailed == 'Primary tumor' & !is.na(dead)) %>%
  filter(cancer_type %in% CANCER_TYPES_20 & !is.na(dead)) %>%
  mutate(
    age_group = ifelse(is.na(age_group), "Unknown", age_group),
    tmb = as.numeric(tmb),
    sex = ifelse(is.na(sex), "Unknown", sex),
    primary_race = ifelse(is.na(primary_race), "Unknown", primary_race),
    death_time = ifelse(dead == "Deceased", int_dod, int_contact),
    death_status = ifelse(dead == "Deceased", 1, 0)
  )
  
cat("  - Clinical data: ", nrow(clinical), " samples\n", sep = "")

# ---- 3. Survival Analysis ----
cancer_type1 <- "Glioma"
tmb_states <- c("All","Hypermutated", "Non-Hypermutated")
library(pdftools)
for (cancer_type1 in CANCER_TYPES_20) {
  if (nrow(clinical %>% filter(cancer_type == cancer_type1 & age_group == 'EO')) < 10) {
    cat("  - Skipping ", cancer_type1, " due to insufficient samples\n", sep = "")
    next
  }
  sub_clinical <- clinical %>%
    filter(cancer_type == cancer_type1) %>% 
    select(patient_id, age_group, hypermutated, death_time, death_status)
  
  fit1 = survfit(Surv(death_time, death_status) ~ age_group, data = sub_clinical)
  p <- generate_plot_with_pairwise_pvals(
    fit = fit1,
    data = sub_clinical,
    strata_label = "Group",
    title = paste("Survival Analysis for", cancer_type1),
    y_label = "Overall Survival Probability",
  )
  if (isTRUE(getOption("legacy.figure.output", FALSE))) {
    # save pdf
    pdf(file.path(OUT_FIGS,'temp', paste0("12_survival_analysis_", cancer_type1, ".pdf")), width = 8, height = 6)
    print(p)
    dev.off()
    input  <- file.path(OUT_FIGS,'temp', paste0("12_survival_analysis_", cancer_type1, ".pdf"))
    output <- file.path(OUT_FIGS, paste0("12_survival_analysis_", cancer_type1, "_trim.pdf"))
    info <- pdf_info(input)
    pdf_subset(input, pages = 2:info$pages, output = output)
  } else {
    cat("Skipping legacy figure output; use scripts/22_all_figures.R.\n")
  }
}
# 
