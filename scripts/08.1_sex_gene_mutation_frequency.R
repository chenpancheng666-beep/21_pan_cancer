###############################################################################
# Script: 08.1_sex_gene_mutation_frequency.R
# Purpose: 只选取早发的肿瘤，比较不同性别的基因突变频率差异
# Author: Pancheng Chen
# Date: 2026-06-20
# Output: 1. 不同性别的基因突变频率表格（包括OR，FDR）。2. 气泡图。
###############################################################################

# ---- 0. Environment Setup ----
rm(list = ls())
gc()

library(data.table)
library(dplyr)
library(tidyr)
library(janitor)
library(ggplot2)
library(grid)
library(scales)
source("./scripts/00_pipelines.R")

PROJECT_DIR <- here::here()
PROCESSED_DIR <- file.path(PROJECT_DIR, "data/processed")
RAW_DIR <- file.path(PROJECT_DIR, "data/raw")
OUT_TABLES <- file.path(PROJECT_DIR, "output/Tables")
OUT_FIGS <- file.path(PROJECT_DIR, "output/Figures")

dir.create(OUT_TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIGS, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_TABLES, "08.1_Sex_Regression_Results"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT_TABLES, "08.1_Sex_Significant_Genes"), recursive = TRUE, showWarnings = FALSE)

# ---- 1. Parameters ----
N_TOP_GENES <- 30
Q_THRESHOLD <- 0.1
MIN_N_PER_SEX <- 10
TOTAL_FREQUENCY_THRESHOLD <- 0.05
CANCER_FREQUENCY_THRESHOLD <- 0.30

# ---- 2. Load Data ----
cat("Loading clinical data...\n")
clinical <- fread(
  file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv"),
  data.table = FALSE
) %>%
  clean_names() %>%
  mutate(
    age_group = ifelse(is.na(age_group), "Unknown", age_group),
    age_at_seq_report = as.numeric(age_at_seq_report),
    tmb = as.numeric(tmb),
    sex = ifelse(is.na(sex), "Unknown", sex),
    primary_race = ifelse(is.na(primary_race), "Unknown", primary_race)
  ) %>%
  filter(
    sample_type_detailed == "Primary tumor",
    cancer_type %in% CANCER_TYPES_16,
    age_group == "EO",
    sex %in% c("Male", "Female")
  )

cat("  - EO primary tumor samples with Male/Female sex: ", nrow(clinical), "\n", sep = "")

cat("Loading driver gene frequency data...\n")
gene_freq <- fread(
  file.path(OUT_TABLES, "03_DriverGenes_frequency.csv"),
  data.table = FALSE
) %>%
  filter(cancer_type %in% CANCER_TYPES, alteration_types != "CNA")

total_freq <- gene_freq %>%
  group_by(gene) %>%
  summarize(
    total_mutations = sum(mutation_count, na.rm = TRUE),
    total_samples = sum(total_samples, na.rm = TRUE),
    total_frequency = total_mutations / total_samples,
    .groups = "drop"
  )

genes_by_total_freq <- total_freq %>%
  filter(total_frequency > TOTAL_FREQUENCY_THRESHOLD) %>%
  pull(gene)

genes_by_cancer_freq <- gene_freq %>%
  filter(frequency > CANCER_FREQUENCY_THRESHOLD) %>%
  pull(gene)

selected_genes <- unique(c(genes_by_total_freq, genes_by_cancer_freq))

gene_freq <- gene_freq %>%
  filter(gene %in% selected_genes)

cat("  - Selected genes: ", length(selected_genes), "\n", sep = "")
cat("  - Genes with total frequency >", TOTAL_FREQUENCY_THRESHOLD, ": ", length(genes_by_total_freq), "\n", sep = "")
cat("  - Genes with cancer-specific frequency >", CANCER_FREQUENCY_THRESHOLD, ": ", length(genes_by_cancer_freq), "\n", sep = "")

cat("Reading mutation data...\n")
mutations_file <- file.path(RAW_DIR, "aacr", "data_mutations_extended.txt")

mut <- fread(
  mutations_file,
  header = TRUE,
  skip = 0,
  comment.char = "#",
  na.strings = c("", "NA", "Unknown"),
  data.table = FALSE
) %>%
  clean_names()

mut_matrix <- mut %>%
  filter(hugo_symbol %in% selected_genes) %>%
  select(tumor_sample_barcode, hugo_symbol) %>%
  distinct() %>%
  mutate(mutated = 1L) %>%
  pivot_wider(
    names_from = hugo_symbol,
    values_from = mutated,
    values_fill = 0L
  ) %>%
  rename(sample_id = tumor_sample_barcode)

cat("  - Total mutation records: ", nrow(mut), "\n", sep = "")
cat("  - Samples with selected gene mutations: ", nrow(mut_matrix), "\n", sep = "")

# ---- 3. Prepare Analysis Data ----
cat("\nPreparing EO analysis data...\n")

merged_data <- clinical %>%
  left_join(mut_matrix, by = "sample_id") %>%
  mutate(
    across(all_of(selected_genes), ~ ifelse(is.na(.x), 0L, as.integer(.x))),
    sex = factor(sex, levels = c("Male", "Female")),
    primary_race = case_when(
      primary_race %in% c("White", "Asian", "Black") ~ primary_race,
      TRUE ~ "Other"
    ),
    primary_race = factor(primary_race, levels = c("White", "Asian", "Black", "Other"))
  )

sample_counts <- merged_data %>%
  count(cancer_type, sex, name = "n") %>%
  pivot_wider(names_from = sex, values_from = n, values_fill = 0) %>%
  mutate(min_n_per_sex = pmin(Male, Female)) %>%
  arrange(cancer_type)

fwrite(sample_counts, file.path(OUT_TABLES, "08.1_EO_Sex_Sample_Counts.csv"))

runnable_cancers <- sample_counts %>%
  filter(min_n_per_sex >= MIN_N_PER_SEX) %>%
  pull(cancer_type)

cat("  - Cancer types with >=", MIN_N_PER_SEX, " EO samples per sex: ", length(runnable_cancers), "\n", sep = "")

# ---- 4. Multiple Logistic Regression ----
cat("\n=== Multiple Logistic Regression: Female vs Male in EO tumors ===\n")

all_regression_results <- data.frame()
all_skipped_models <- data.frame()

for (cancer in runnable_cancers) {
  cat("Processing ", cancer, "...\n", sep = "")
  regression_results <- data.frame()
  skipped_models <- data.frame()

  for (the_gene in selected_genes) {
    gene_data <- merged_data %>%
      filter(cancer_type == cancer) %>%
      select(
        gene_mutated = all_of(the_gene),
        sex,
        age_at_seq_report,
        seq_assay_id,
        primary_race
      )

    male_count <- sum(gene_data$sex == "Male", na.rm = TRUE)
    female_count <- sum(gene_data$sex == "Female", na.rm = TRUE)
    male_mutation_count <- sum(gene_data$gene_mutated[gene_data$sex == "Male"], na.rm = TRUE)
    female_mutation_count <- sum(gene_data$gene_mutated[gene_data$sex == "Female"], na.rm = TRUE)
    male_frequency <- ifelse(male_count > 0, male_mutation_count / male_count, NA_real_)
    female_frequency <- ifelse(female_count > 0, female_mutation_count / female_count, NA_real_)

    model_data <- na.omit(gene_data)

    if (nrow(model_data) == 0 || length(unique(model_data$gene_mutated)) < 2) {
      skipped_models <- rbind(
        skipped_models,
        data.frame(
          cancer_type = cancer,
          gene = the_gene,
          reason = "gene_mutated_has_less_than_2_levels",
          total_samples_male = male_count,
          total_samples_female = female_count,
          mutation_count_male = male_mutation_count,
          mutation_count_female = female_mutation_count
        )
      )
      next
    }

    if (length(unique(droplevels(model_data$sex))) < 2) {
      skipped_models <- rbind(
        skipped_models,
        data.frame(
          cancer_type = cancer,
          gene = the_gene,
          reason = "sex_has_less_than_2_levels_after_complete_case_filtering",
          total_samples_male = male_count,
          total_samples_female = female_count,
          mutation_count_male = male_mutation_count,
          mutation_count_female = female_mutation_count
        )
      )
      next
    }

    adjustment_vars <- c("age_at_seq_report", "seq_assay_id", "primary_race")
    valid_adjustment_vars <- adjustment_vars[sapply(model_data[, adjustment_vars, drop = FALSE], function(x) {
      if (is.numeric(x)) {
        length(unique(x[!is.na(x)])) >= 2
      } else {
        length(unique(droplevels(factor(x)))) >= 2
      }
    })]

    formula <- as.formula(
      paste("gene_mutated ~ sex", paste(valid_adjustment_vars, collapse = " + "), sep = ifelse(length(valid_adjustment_vars) > 0, " + ", ""))
    )

    fit_warning <- NA_character_
    model <- tryCatch(
      withCallingHandlers(
        glm(formula, data = model_data, family = binomial(link = "logit")),
        warning = function(w) {
          fit_warning <<- conditionMessage(w)
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) e
    )

    if (inherits(model, "error")) {
      skipped_models <- rbind(
        skipped_models,
        data.frame(
          cancer_type = cancer,
          gene = the_gene,
          reason = paste("glm_error:", conditionMessage(model)),
          total_samples_male = male_count,
          total_samples_female = female_count,
          mutation_count_male = male_mutation_count,
          mutation_count_female = female_mutation_count
        )
      )
      next
    }

    coef_table <- coef(summary(model))

    if (!"sexFemale" %in% rownames(coef_table)) {
      skipped_models <- rbind(
        skipped_models,
        data.frame(
          cancer_type = cancer,
          gene = the_gene,
          reason = "sexFemale_coefficient_not_available",
          total_samples_male = male_count,
          total_samples_female = female_count,
          mutation_count_male = male_mutation_count,
          mutation_count_female = female_mutation_count
        )
      )
      next
    }

    estimate <- coef_table["sexFemale", "Estimate"]
    std_error <- coef_table["sexFemale", "Std. Error"]

    regression_results <- rbind(
      regression_results,
      data.frame(
        cancer_type = cancer,
        gene = the_gene,
        comparison = "Female vs Male",
        estimate = estimate,
        std_error = std_error,
        or = exp(estimate),
        ci_lower = exp(estimate - 1.96 * std_error),
        ci_upper = exp(estimate + 1.96 * std_error),
        p_value = coef_table["sexFemale", "Pr(>|z|)"],
        mutation_count_female = female_mutation_count,
        total_samples_female = female_count,
        mutation_count_male = male_mutation_count,
        total_samples_male = male_count,
        female_frequency = female_frequency,
        male_frequency = male_frequency,
        adjusted_covariates = paste(valid_adjustment_vars, collapse = ";"),
        glm_warning = fit_warning
      )
    )
  }

  if (nrow(regression_results) > 0) {
    regression_results <- regression_results %>%
      mutate(
        q_value = p.adjust(p_value, method = "fdr"),
        direction = case_when(
          or > 1 ~ "Female higher",
          or < 1 ~ "Male higher",
          TRUE ~ "No difference"
        )
      ) %>%
      arrange(q_value, p_value)

    significant_results <- regression_results %>%
      filter(q_value < Q_THRESHOLD)

    fwrite(
      regression_results,
      file.path(OUT_TABLES, "08.1_Sex_Regression_Results", paste0(cancer, "_EO.csv"))
    )
    fwrite(
      significant_results,
      file.path(OUT_TABLES, "08.1_Sex_Significant_Genes", paste0(cancer, "_EO.csv"))
    )

    all_regression_results <- rbind(all_regression_results, regression_results)
  }

  if (nrow(skipped_models) > 0) {
    all_skipped_models <- rbind(all_skipped_models, skipped_models)
  }
}

if (nrow(all_regression_results) == 0) {
  stop("No regression models were successfully fitted. Please check EO sample counts and selected genes.")
}

all_regression_results <- all_regression_results %>%
  arrange(cancer_type, q_value, p_value)

all_significant_results <- all_regression_results %>%
  filter(q_value < Q_THRESHOLD)

fwrite(all_regression_results, file.path(OUT_TABLES, "08.1_All_Genes_EO_Sex.csv"))
fwrite(all_significant_results, file.path(OUT_TABLES, "08.1_All_Significant_Genes_EO_Sex.csv"))
fwrite(all_skipped_models, file.path(OUT_TABLES, "08.1_Skipped_Models_EO_Sex.csv"))

cat("  - Successful models: ", nrow(all_regression_results), "\n", sep = "")
cat("  - Significant models at FDR <", Q_THRESHOLD, ": ", nrow(all_significant_results), "\n", sep = "")
cat("  - Skipped models: ", nrow(all_skipped_models), "\n", sep = "")

# ---- 5. Visualization ----
cat("\nCreating EO sex-difference bubble plot...\n")

if (nrow(all_significant_results) > 0) {
  top_genes <- all_significant_results %>%
    arrange(q_value) %>%
    pull(gene) %>%
    unique()
} else {
  top_genes <- all_regression_results %>%
    arrange(q_value) %>%
    pull(gene) %>%
    unique() %>%
    head(N_TOP_GENES)
}

heatmap_data <- all_regression_results %>%
  filter(gene %in% top_genes) %>%
  mutate(
    log10_fdr = -log10(pmax(q_value, .Machine$double.xmin)),
    significant = q_value < Q_THRESHOLD,
    or_plot = pmin(or, 10)
  )

heatmap_matrix <- heatmap_data %>%
  select(gene, cancer_type, or) %>%
  tidyr::pivot_wider(names_from = cancer_type, values_from = or)

fwrite(heatmap_matrix, file.path(OUT_TABLES, "08.1_Heatmap_Matrix_EO_Sex.csv"))

bubble_plot <- ggplot(heatmap_data, aes(x = cancer_type, y = gene)) +
  geom_point(
    aes(size = log10_fdr, fill = or_plot),
    shape = 21,
    color = ifelse(heatmap_data$significant, "black", "grey85"),
    stroke = ifelse(heatmap_data$significant, 1.1, 0.25),
    alpha = 0.9
  ) +
  scale_fill_gradientn(
    colors = c(
      "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0",
      "#F7F7F7",
      "#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F"
    ),
    values = scales::rescale(
      c(0, 0.5, 0.75, 0.9, 1, 1.5, 3, 5, 7, 10),
      from = c(0, 10),
      to = c(0, 1)
    ),
    limits = c(0, 10),
    name = "Odds Ratio\nFemale vs Male"
  ) +
  scale_size_continuous(
    name = "-log10(FDR)",
    range = c(2, 7),
    trans = "sqrt"
  ) +
  labs(
    title = "Sex Differences in Gene Mutation Frequency among EO Tumors",
    subtitle = "OR > 1 indicates higher mutation odds in Female patients; outlined points have FDR < 0.1",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y = element_text(size = 8),
    panel.grid.major = element_line(color = "grey93"),
    panel.border = element_rect(color = "grey60"),
    legend.key.size = unit(0.8, "lines"),
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 9, hjust = 0.5)
  )

pdf_file <- file.path(OUT_FIGS, "08.1_EO_Sex_Gene_Mutation_BubblePlot.pdf")
png_file <- file.path(OUT_FIGS, "08.1_EO_Sex_Gene_Mutation_BubblePlot.png")

plot_height <- max(6, min(18, 0.25 * length(unique(heatmap_data$gene)) + 3))

if (isTRUE(getOption("legacy.figure.output", FALSE))) {
  ggsave(pdf_file, bubble_plot, width = 7, height = plot_height, limitsize = FALSE)
  ggsave(png_file, bubble_plot, width = 7, height = plot_height, dpi = 300, limitsize = FALSE)
} else {
  cat("Skipping legacy figure output; use scripts/22_all_figures.R.\n")
}

cat("\n=== Analysis Complete ===\n")
cat("Results saved to: ", OUT_TABLES, "\n", sep = "")
cat("Figures saved to: ", OUT_FIGS, "\n", sep = "")
