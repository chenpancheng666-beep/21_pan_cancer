###############################################################################
# Script: 08_gene_mutation_frequency.R
# Purpose: 1. 用multiple logistic regression的方法，比较EO和LO组基因的突变频率，缺失值要进行校正。
# 2. 对基因的突变频率进行可视化。
# Author: Pancheng Chen
# Date: 2026-02-23
# Output: PDF and PNG figures with statistics
###############################################################################

# ---- 0. Environment Setup ----
rm(list=ls())
gc()

# Load required libraries
library(data.table)
library(dplyr)
library(janitor)
library(car)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(gridExtra)
source("./scripts/00_pipelines.R")

# Set directories
PROJECT_DIR <- here::here()
PROCESSED_DIR <- file.path(PROJECT_DIR, "data/processed")
RAW_DIR <- file.path(PROJECT_DIR, "data/raw")
OUT_TABLES <- file.path(PROJECT_DIR, "output/Tables")
OUT_FIGS <- file.path(PROJECT_DIR, "output/Figures")

# Create output directories
dir.create(OUT_TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIGS, recursive = TRUE, showWarnings = FALSE)
# Require ≥ 10 samples per age_group within each stratum to fit a model
MIN_N_PER_GROUP <- 10

# ---- 1. Parameters ----
# Number of top genes to show in heatmap
N_TOP_GENES <- 30

# Significance level
ALPHA <- 0.05
Q_THRESHOLD <- 0.1

# Frequency thresholds for gene analysis
TOTAL_FREQUENCY_THRESHOLD <- 0.05  # Minimum mutation frequency in total population
CANCER_FREQUENCY_THRESHOLD <- 0.30  # Minimum mutation frequency in any cancer type

# ---- 2. Load Data ----
cat("Loading data...\n")
# Load clinical data with TMB
clinical <- fread(
  file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv"),
  data.table = FALSE
) %>%
  janitor::clean_names() %>%
  mutate(
    age_group = ifelse(is.na(age_group), "Unknown", age_group),
    tmb = as.numeric(tmb),
    sex = ifelse(is.na(sex), "Unknown", sex),
    primary_race = ifelse(is.na(primary_race), "Unknown", primary_race)
  ) %>%
  filter(sample_type_detailed == "Primary tumor")
cat("  - Clinical data: ", nrow(clinical), " samples\n", sep = "")

# cancer_vec <- clinical %>%
#   filter(sample_type_detailed == "Primary tumor") %>%   # 仅原发肿瘤
#   filter(age_group %in% c("EO", "LO")) %>%               # 只保留EO和LO
#   count(cancer_type, age_group) %>%                      # 统计每个癌种中EO/LO数量
#   pivot_wider(names_from = age_group, values_from = n, values_fill = 0) %>%
#   filter(EO > 100, LO > 100) %>%                          # 双重阈值
#   pull(cancer_type)

# Load gene mutation frequency data
gene_freq <- fread(
  file.path(OUT_TABLES, "03_DriverGenes_frequency.csv"),
  data.table = FALSE
) %>%
  filter(cancer_type %in% CANCER_TYPES) %>% 
  filter(alteration_types != "CNA")

# Calculate total population mutation frequency for each gene
total_freq <- gene_freq %>%
  group_by(gene) %>%
  summarize(
    total_mutations = sum(mutation_count),
    total_samples = sum(total_samples),
    total_frequency = total_mutations / total_samples
  )

# Filter genes based on new criteria:
# 1. Total population frequency > 5%
# 2. OR frequency > 30% in any cancer type
genes_by_total_freq <- total_freq %>%
  filter(total_frequency > TOTAL_FREQUENCY_THRESHOLD) %>%
  pull(gene)

genes_by_cancer_freq <- gene_freq %>%
  filter(frequency > CANCER_FREQUENCY_THRESHOLD) %>%
  pull(gene)

# Combine and get unique genes
selected_genes <- unique(c(genes_by_total_freq, genes_by_cancer_freq))

# Filter gene_freq to only include selected genes
gene_freq <- gene_freq %>%
  filter(gene %in% selected_genes)

head(gene_freq)

cat("  - Gene frequency data: ", nrow(gene_freq), " records\n", sep = "")
cat("  - Selected genes: ", length(selected_genes), "\n", sep = "")
cat("  - Genes with total frequency >", TOTAL_FREQUENCY_THRESHOLD, ":", length(genes_by_total_freq), "\n", sep = "")
cat("  - Genes with cancer-specific frequency >", CANCER_FREQUENCY_THRESHOLD, ":", length(genes_by_cancer_freq), "\n", sep = "")

cat("\n2. Reading mutation data (this may take a moment)...\n")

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
mut_matrix <- mut %>%
  filter(hugo_symbol %in% selected_genes) %>%
  dplyr::select(tumor_sample_barcode, hugo_symbol) %>%
  distinct() %>%                          # 去重（同一样本同一基因可能有多条记录）
  mutate(mutated = 1) %>%
  pivot_wider(
    names_from  = hugo_symbol,
    values_from = mutated,
    values_fill = 0
  ) %>% 
  rename(sample_id = tumor_sample_barcode)

cat("  Total mutations: ", nrow(mut), "\n", sep = "")
cat("  Columns: ", paste(names(mut)[1:10], collapse = ", "), "...\n", sep = "")

# Select relevant columns for driver gene analysis
# The mutation file typically has: Hugo_Symbol (gene name), Tumor_Sample_Barcode (sample ID)
mut_processed <- mut %>%
  filter(!is.na(hugo_symbol)) %>%
  dplyr::select(hugo_symbol, tumor_sample_barcode) %>%
  rename(gene = hugo_symbol, sample_id = tumor_sample_barcode) %>%
  distinct()
cat("  Driver gene mutations: ", nrow(mut_processed), "\n", sep = "")
cat("  Samples with driver mutations: ", n_distinct(mut_processed$sample_id), "\n", sep = "")
cat("  Driver genes with mutations: ", n_distinct(mut_processed$gene), "\n", sep = "")

# ---- 2.1 Missing Value Analysis ----
cat("\n=== Missing Value Analysis ===\n")

# Analyze missing values in clinical data
missing_clinical <- clinical %>%
  summarize_all(~ sum(is.na(.)))

missing_clinical_pct <- missing_clinical %>%
  mutate_all(~ . / nrow(clinical) * 100)

cat("Missing values in clinical data:\n")
print(missing_clinical_pct)

# Analyze missing values in gene frequency data
missing_gene <- gene_freq %>%
  summarize_all(~ sum(is.na(.)))

missing_gene_pct <- missing_gene %>%
  mutate_all(~ . / nrow(gene_freq) * 100)

cat("\nMissing values in gene frequency data:\n")
print(missing_gene_pct)

# Save missing value analysis results
fwrite(
  missing_clinical_pct,
  file.path(OUT_TABLES, "08_MissingValues_clinical.csv")
)

fwrite(
  missing_gene_pct,
  file.path(OUT_TABLES, "08_MissingValues_gene.csv")
)

# ---- 2.2 Handle Missing Values ----
cat("\n=== Handling Missing Values ===\n")

# Prepare data for analysis
complete_data <- clinical %>%
  mutate(
    # Handle missing values with simple imputation
    sex = ifelse(is.na(sex), "Unknown", sex),
    primary_race = ifelse(is.na(primary_race), "Unknown", primary_race),
    tmb = ifelse(is.na(tmb), median(tmb, na.rm = TRUE), tmb)
  )

cat("Missing value handling completed. Created", nrow(complete_data), "complete records.\n")

# Save processed data
fwrite(
  complete_data,
  file.path(OUT_TABLES, "08_Processed_ClinicalData.csv")
)

# ---- 3. Statistical Analysis ----
# ---- 3.1 Prepare Data for Regression Analysis ----
cat("\n=== Preparing Data for Regression Analysis ===\n")

# Merge mut_processed with clinical data
merged_data <- complete_data %>%
  left_join(
    mut_matrix,
    by = "sample_id"
  ) %>% 
  mutate(primary_race = case_when(
    primary_race %in% c("White", "Asian", "Black") ~ primary_race,
    TRUE ~ "Other"
  )) %>% 
  mutate(age_group = factor(age_group, levels = c('LO','EO')))

cat("Merged data created with", nrow(merged_data), "records.\n")

# ---- 3.3 Multiple Logistic Regression Analysis by Hypermutated Strata ----
cat("\n=== Multiple Logistic Regression Analysis ===\n")

# Get unique genes and cancer types
unique_genes <- selected_genes
#unique_cancers <- unique(merged_data$cancer_type)
unique_cancers <- CANCER_TYPES_16
stratum = "All"
cancer = "Glioma"
the_gene = 'ALK'
# Define hypermutated strata
strata <- c("All","Non-hypermutated", "Hypermutated")

# Analyze each hypermutated stratum
for (stratum in strata) {
  cat("\n===== Analyzing",stratum, "stratum =====\n")
  
  all_regression_results <- data.frame()
  all_significant_results <- data.frame()
  
  cat("Analyzing", length(unique_genes), "genes across", length(unique_cancers), "cancer types...\n")
  
  # Loop through each cancer type and gene
  for (cancer in unique_cancers) {
    cat("Processing", cancer, "...\n")
    # Prepare results dataframe for current stratum
    regression_results <- data.frame()
    for (the_gene in unique_genes) {
      # Filter data for current gene
      if (stratum == "All") {
        gene_data <- merged_data %>%
          dplyr::filter(cancer_type == cancer) %>% 
          dplyr::select(age_group, sex, seq_assay_id, primary_race, all_of(the_gene)) %>% 
          rename(gene_mutated = !!the_gene)
      } else {
      gene_data <- merged_data %>%
        filter(hypermutated == stratum & cancer_type == cancer) %>% 
        dplyr::select(age_group, seq_assay_id, sex, primary_race, all_of(the_gene)) %>% 
        rename(gene_mutated = !!the_gene)
      }
        
      # Ensure we have both EO and LO groups
      eo_count <- nrow(gene_data %>% filter(age_group == "EO"))
      lo_count <- nrow(gene_data %>% filter(age_group == "LO"))
      
      # Check sample size
      #if (min(eo_count, lo_count) >= MIN_N_PER_GROUP) {
        # Perform logistic regression
      vars <- c("age_group", "seq_assay_id", "sex", "primary_race")
      
      model_data <- na.omit(gene_data[, c("gene_mutated", vars)])
      
      valid_vars <- vars[sapply(model_data[, vars], function(x) {
        length(unique(droplevels(factor(x)))) >= 2
      })]
      
      formula <- as.formula(
        paste("gene_mutated ~", paste(valid_vars, collapse = " + "))
      )
      
      model <- glm(
        formula,
        data = model_data,
        family = binomial(link = "logit")
      )
        
        # Extract results
        summary_model <- summary(model)
        coef_table <- coef(summary_model)
        
        # Get OR and 95% CI
        if ("age_groupEO" %in% rownames(coef_table)) {
          or <- exp(coef_table["age_groupEO", "Estimate"])
          ci_lower <- exp(coef_table["age_groupEO", "Estimate"] - 1.96 * coef_table["age_groupEO", "Std. Error"])
          ci_upper <- exp(coef_table["age_groupEO", "Estimate"] + 1.96 * coef_table["age_groupEO", "Std. Error"])
          p_value <- coef_table["age_groupEO", "Pr(>|z|)"]
          
          # Calculate mutation counts for EO and LO
          eo_mutation_count <- sum(gene_data %>% filter(age_group == "EO") %>% pull(gene_mutated), na.rm = TRUE)
          lo_mutation_count <- sum(gene_data %>% filter(age_group == "LO") %>% pull(gene_mutated), na.rm = TRUE)
          eo_frequency <- ifelse(eo_count > 0, eo_mutation_count / eo_count, NA)
          lo_frequency <- ifelse(lo_count > 0, lo_mutation_count / lo_count, NA)
          # Add to results
          regression_results <- rbind(
            regression_results,
            data.frame(
              cancer_type = cancer,
              gene = the_gene,
              or = or,
              ci_lower = ci_lower,
              ci_upper = ci_upper,
              p_value = p_value,
              mutation_count_eo = eo_mutation_count,
              total_samples_eo = eo_count,
              mutation_count_lo = lo_mutation_count,
              total_samples_lo = lo_count,
              eo_frequency = eo_frequency,
              lo_frequency = lo_frequency
            )
          )
        }

        #}
    }
    # ---- 4. Multiple Testing Correction ----
    cat("=== Multiple Testing Correction ===\n\n")
    
    if (nrow(regression_results) > 0) {
      # Perform FDR correction
      regression_results <- regression_results %>%
        mutate(q_value = p.adjust(p_value, method = "fdr"))
      
      # Filter significant results
      significant_results <- regression_results %>%
        filter(q_value < Q_THRESHOLD)
      
      cat("Found", nrow(significant_results), "significant genes after FDR correction.\n")
      
      # Save regression results
      stratum_label <- stratum
      
      fwrite(
        regression_results,
        file.path(OUT_TABLES, "08_Regression_Results", paste0(cancer,'_', stratum_label, ".csv"))
      )
      
      fwrite(
        significant_results,
        file.path(OUT_TABLES, "08_Significant_Genes", paste0(cancer,'_', stratum_label, ".csv"))
      )
      all_regression_results <- rbind(all_regression_results,regression_results)
      all_significant_results <- rbind(all_significant_results,significant_results)}
    }
  fwrite(
    all_significant_results,
    file.path(OUT_TABLES, paste0("08_All_Significant_Genes_", stratum_label, ".csv"))
  )
  fwrite(
    all_regression_results,
    file.path(OUT_TABLES, paste0("08_All_Genes_", stratum_label, ".csv"))
  )
  # ---- 5. Visualization ----
  cat("\n=== Creating Visualizations ===\n")
  
  # ---- 5.1 Heatmap of Top Differentially Mutated Genes ----
  cat("1. Creating heatmap of top differentially mutated genes...\n")
  # top_genes <- regression_results %>%
  #   arrange(q_value) %>%
  #   head(N_TOP_GENES) %>%
  #   pull(gene)
  if(stratum == 'All'){
    top_genes <- all_regression_results %>%
      filter(q_value < Q_THRESHOLD) %>% 
      pull(gene)
  } 
  
  cat("Selected top genes:", paste(top_genes, collapse = ", "), "\n")

  # Prepare data for heatmap using base R
  heatmap_data <- all_regression_results %>%
    filter(gene %in% top_genes) %>%
    dplyr::select(cancer_type, gene, or, q_value)

  cat("Heatmap data dimensions:", nrow(heatmap_data), "x", ncol(heatmap_data), "\n")
  # Create matrix using base R
  heatmap_matrix <- reshape2::dcast(
    heatmap_data,
    gene ~ cancer_type,
    value.var = "or"
  )
  #保存heatmap_matrix
  fwrite(
    heatmap_matrix,
    file.path(OUT_TABLES, paste0("08_Heatmap_Matrix_", stratum_label, ".csv"))
  )

  # Create significance matrix
  significance_matrix <- reshape2::dcast(
    heatmap_data,
    gene ~ cancer_type,
    value.var = "q_value",
    fun.aggregate = function(x) ifelse(min(x) < Q_THRESHOLD, "*", "")
  )

  # Extract significance matrix values
  significance_matrix <- as.matrix(significance_matrix[, -1])
  rownames(significance_matrix) <- heatmap_matrix$gene

  cat("Heatmap matrix dimensions after dcast:", nrow(heatmap_matrix), "x", ncol(heatmap_matrix), "\n")

  # Extract gene names and convert to matrix
  gene_names <- heatmap_matrix$gene
  heatmap_matrix <- as.matrix(heatmap_matrix[, -1])
  rownames(heatmap_matrix) <- gene_names

  # Create PDF device
  pdf_file <- file.path(OUT_FIGS, paste0("08_Gene_Mutation_Heatmap_", stratum_label, ".pdf"))
  cat("Saving heatmap to:", pdf_file, "\n")
  
  bubble_data <- heatmap_data %>% 
    mutate(
      log10FDR = -log10(q_value),
      significant = q_value < Q_THRESHOLD
    )
  
  p <- ggplot(bubble_data, aes(x = cancer_type, y = gene)) +
    geom_point(
      aes(size = log10FDR, stroke = ifelse(significant, 1.2, 0.2)),
      shape = 21,
      fill = "transparent",
      alpha = 0.9
    ) +
    geom_point(
      aes(size = log10FDR, fill = or),
      shape = 21,
      color = ifelse(bubble_data$significant, "black", "white"),
      stroke = ifelse(bubble_data$significant, 1.2, 0),
      alpha = 0.85
    ) +
    scale_fill_gradientn(
      colors = c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0",
                 "#F7F7F7",
                 "#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F"),
      values = scales::rescale(c(0, 0.5, 0.75, 0.9, 1,
                                 1.5, 3, 5, 7, 10),
                               from = c(0, 10), to = c(0, 1)),
      limits = c(0, 10),
      name = "Odds Ratio"
    )+
    scale_size_continuous(
      name = "-log10(FDR)",
      range = c(2, 7),        # 缩小范围，减少大小差异
      trans = "sqrt"          # 平方根变换，压缩极端值
    ) +
    labs(
      title = paste("Top Differentially Mutated Genes (", stratum, ")"),
      x = NULL, y = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x    = element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y    = element_text(size = 8),
      panel.grid.major = element_line(color = "grey93"),
      panel.border   = element_rect(color = "grey60"),
      legend.key.size = unit(0.8, "lines"),
      plot.title     = element_text(size = 11, face = "bold", hjust = 0.5)
    )
  
  if (isTRUE(getOption("legacy.figure.output", FALSE))) {
    pdf(pdf_file, width = 6, height = 18)
    print(p)
    dev.off()
    cat("PDF device closed.\n")
  } else {
    cat("Skipping legacy figure output; use scripts/22_all_figures.R.\n")
  }
}

cat("\n=== Analysis Complete ===\n")
cat("Results saved to:", OUT_TABLES, "\n")
cat("Figures saved to:", OUT_FIGS, "\n")
