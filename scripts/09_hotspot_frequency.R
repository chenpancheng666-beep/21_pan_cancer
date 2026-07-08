###############################################################################
# Script: 09_gene_mutation_frequency.R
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
MIN_N_PER_GROUP <- 0

# ---- 1. Parameters ----
# Number of top genes to show in heatmap
N_TOP_GENES <- 30

# Panel height ratios (Panel A : Panel B : Panel C : Panel D)
PANEL_HEIGHT_RATIOS <- c(1, 1, 1)

# Significance level
ALPHA <- 0.05
Q_THRESHOLD <- 0.1

# Frequency thresholds for gene analysis
TOTAL_FREQUENCY_THRESHOLD <- 0.05  # Minimum mutation frequency in total population
CANCER_FREQUENCY_THRESHOLD <- 0.30  # Minimum mutation frequency in any cancer type

cat("=== Statistical Analysis and Visualization ===\n")
cat("Analysis parameters:\n")
cat("  - Cancer types: ", length(CANCER_TYPES), "\n", sep = "")
cat("  - Top genes for heatmap: ", N_TOP_GENES, "\n", sep = "")
cat("  - Significance threshold (α): ", ALPHA, "\n", sep = "")
cat("  - FDR threshold (q): ", Q_THRESHOLD, "\n", sep = "")
cat("  - Total population frequency threshold: ", TOTAL_FREQUENCY_THRESHOLD, "\n", sep = "")
cat("  - Cancer-specific frequency threshold: ", CANCER_FREQUENCY_THRESHOLD, "\n", sep = "")
cat("\n")

# ---- 2. Load Data ----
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

# Read with header but skip metadata lines
mutations_file <- file.path(RAW_DIR, "aacr", "data_mutations_extended.txt")
mut <- fread(
  mutations_file,
  header = TRUE,
  skip = 0,
  comment.char = "#",
  na.strings = c("", "NA", "Unknown"),
  data.table = FALSE) %>%
  clean_names() %>% 
  filter(tumor_sample_barcode %in% clinical$sample_id)
cat("  - Mutation data: ", nrow(mut), " records\n", sep = "")

# ---- 3. Identify Mutation Hotspots ----
# 3.1 Prepare mutation data for hotspot analysis
mut_clean <- mut %>%
  filter(!is.na(hugo_symbol), !is.na(protein_position)) %>%
  mutate(
    # Use protein_position directly as amino acid position
    aa_position = as.integer(protein_position),
    # Create a unique identifier for each mutation position
    mutation_key = paste(hugo_symbol, aa_position, sep = "_")
  ) %>%
  filter(!is.na(aa_position))

# 3.2 Calculate mutation frequency per position
mutation_counts <- mut_clean %>%
  group_by(hugo_symbol, aa_position, mutation_key) %>%
  summarise(
    total_mutations = n(),
    unique_samples = n_distinct(tumor_sample_barcode)
  ) %>%
  ungroup()
selected_genes <- mutation_counts %>%
  arrange(desc(unique_samples)) %>%
  slice_head(n = 50) %>%
  pull(mutation_key)

# 3.3 Define hotspots (positions with ≥100 mutations to reduce matrix size)
HOTSPOT_THRESHOLD <- 100
hotspots <- mutation_counts %>%
  filter(total_mutations >= HOTSPOT_THRESHOLD) %>%
  arrange(desc(total_mutations))

cat("  - Identified ", nrow(hotspots), " mutation hotspots\n", sep = "")

# ---- 4. Create Sample × Hotspot Matrix ----
# 4.1 Prepare sample-hotspot pairs
mut_hotspot <- mut_clean %>%
  inner_join(hotspots, by = c("hugo_symbol", "aa_position", "mutation_key"))

# 4.2 Create binary matrix (1 = mutated, 0 = not mutated)
hotspot_matrix <- mut_hotspot %>%
  dplyr::select(tumor_sample_barcode, mutation_key) %>%
  distinct() %>%  # Remove duplicate sample-hotspot pairs
  mutate(mutated = 1) %>%
  pivot_wider(
    names_from = mutation_key,
    values_from = mutated,
    values_fill = 0
  )
# 4.3 Add clinical information
merged_data <- clinical %>%
  dplyr::select(sample_id, cancer_type,seq_assay_id, sex, primary_race, age_group, hypermutated) %>%
  mutate(age_group = factor(age_group, levels = c('LO','EO'))) %>%
  right_join(hotspot_matrix, by = c("sample_id" = "tumor_sample_barcode"))

cat("  - Created hotspot matrix with ", nrow(hotspot_matrix), " samples and ", 
    ncol(hotspot_matrix) - 4, " hotspots\n", sep = "")
# ---- 3. Statistical Analysis ----

# ---- 3.2 Multiple Logistic Regression Analysis by Hypermutated Strata ----
cat("\n=== Multiple Logistic Regression Analysis ===\n")

# Get unique genes and cancer types
unique_genes <- selected_genes
#unique_cancers <- unique(merged_data$cancer_type)
unique_cancers <- CANCER_TYPES_16
stratum = "All"
cancer = "Glioma"
the_gene = 'KRAS_12'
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
    }
      
    # ---- 4. Multiple Testing Correction ----
    cat("\n=== Multiple Testing Correction ===\n")
    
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
        file.path(OUT_TABLES, "09_Regression_Results", paste0(cancer,'_', stratum_label, ".csv"))
      )
      fwrite(
        significant_results,
        file.path(OUT_TABLES, "09_Significant_Genes", paste0(cancer,'_', stratum_label, ".csv"))
      )
      all_regression_results <- rbind(all_regression_results,regression_results)
      all_significant_results <- rbind(all_significant_results,significant_results)
    }
    fwrite(
      all_significant_results,
      file.path(OUT_TABLES, paste0("09_All_Significant_Genes_", stratum, ".csv"))
    )
    fwrite(
      all_regression_results,
      file.path(OUT_TABLES, paste0("09_All_Genes_", stratum, ".csv"))
    )
    # ---- 5. Visualization ----
    cat("=== Creating Visualizations ===\n")
    
    # ---- 5.1 Heatmap of Top Differentially Mutated Genes ----
    cat("1. Creating heatmap of top differentially mutated genes...\n")
    
      # top_genes <- regression_results %>%
      #   arrange(q_value) %>%
      #   head(N_TOP_GENES) %>%
      #   pull(gene)
    if (stratum == 'All') {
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
      if (nrow(heatmap_data) > 0) {
        # Create matrix using base R
        heatmap_matrix <- reshape2::dcast(
          heatmap_data,
          gene ~ cancer_type,
          value.var = "or"
        )
        #保存heatmap_matrix
        fwrite(
          heatmap_matrix,
          file.path(OUT_TABLES, paste0("09_Heatmap_Matrix_", stratum, ".csv"))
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
    
        cat("Final heatmap matrix dimensions:", nrow(heatmap_matrix), "x", ncol(heatmap_matrix), "\n")
        cat("Heatmap matrix row names:", paste(rownames(heatmap_matrix), collapse = ", "), "\n")
        cat("Heatmap matrix column names:", paste(colnames(heatmap_matrix), collapse = ", "), "\n")
    
        # Create heatmap
        cat("Creating heatmap...\n")
        
        # Create PDF device
        pdf_file <- file.path(OUT_FIGS, paste0("09_Gene_Mutation_Heatmap_", stratum, ".pdf"))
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
          pdf(pdf_file, width = 6, height = 9)
          print(p)
          dev.off()
          cat("PDF device closed.\n")
        } else {
          cat("Skipping legacy figure output; use scripts/22_all_figures.R.\n")
        }
      } else {
        cat("No data available for heatmap.\n")
      }
    }
  }
cat("\n=== Analysis Complete ===\n")
cat("Results saved to:", OUT_TABLES, "\n")
cat("Figures saved to:", OUT_FIGS, "\n")
