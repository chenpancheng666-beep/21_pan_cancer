###############################################################################
# Script: 07_TMB_comparison.R
# Purpose: Compare TMB between EO and LO cancers at pan-cancer and cancer-type
#          levels, overall and stratified by hypermutation status.
###############################################################################

rm(list = ls())
gc()

source("scripts/00_pipelines.R")

PROJECT_DIR <- here::here()
PROCESSED_DIR <- file.path(PROJECT_DIR, "data/processed")
OUT_TABLES <- file.path(PROJECT_DIR, "output/Tables")
OUT_FIGS <- file.path(PROJECT_DIR, "output/Figures")

dir.create(OUT_TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIGS, recursive = TRUE, showWarnings = FALSE)

MIN_N_PER_GROUP <- 10
Q_THRESHOLD <- 0.05
TMB_OFFSET <- 0.01

cat("=== TMB comparison: EO vs LO ===\n")

# ---- 1. Load and prepare data ----
clinical <- fread(
  file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv"),
  data.table = FALSE
) %>%
  janitor::clean_names() %>%
  filter(
    cancer_type %in% CANCER_TYPES_16,
    sample_type_detailed == "Primary tumor",
    age_group %in% c("LO", "EO"),
    !is.na(tmb_per_mb),
    is.finite(tmb_per_mb)
  ) %>%
  mutate(
    age_group = factor(age_group, levels = c("LO", "EO")),
    tmb_per_mb = as.numeric(tmb_per_mb),
    tmb_gamma = tmb_per_mb + TMB_OFFSET,
    log_tmb = log10(tmb_per_mb + TMB_OFFSET),
    hypermutated = case_when(
      is.na(hypermutated) ~ "Unknown",
      str_to_lower(hypermutated) %in% c("hypermutated", "high", "high tmb") ~ "Hypermutated",
      str_to_lower(hypermutated) %in% c("non-hypermutated", "non hypermutated", "low", "low tmb") ~ "Non-hypermutated",
      TRUE ~ as.character(hypermutated)
    ),
    sex = if_else(is.na(sex), "Unknown", as.character(sex)),
    primary_race = if_else(is.na(primary_race), "Unknown", as.character(primary_race)),
    seq_assay_id = if_else(is.na(seq_assay_id), "Unknown", as.character(seq_assay_id))
  )

cat("Samples included: ", nrow(clinical), "\n", sep = "")

analysis_data <- bind_rows(
  clinical %>% mutate(tmb_stratum = "All"),
  clinical %>% filter(hypermutated %in% c("Hypermutated", "Non-hypermutated")) %>%
    mutate(tmb_stratum = hypermutated)
) %>%
  mutate(tmb_stratum = factor(tmb_stratum, levels = c("All", "Hypermutated", "Non-hypermutated")))

stratum_labels <- c(
  "All" = "All",
  "Hypermutated" = "High TMB",
  "Non-hypermutated" = "Low TMB"
)

# ---- 2. Helper functions ----
summarise_tmb <- function(df, group_vars) {
  df %>%
    group_by(across(all_of(group_vars)), age_group) %>%
    summarise(
      n = n(),
      median_tmb = median(tmb_per_mb, na.rm = TRUE),
      mean_tmb = mean(tmb_per_mb, na.rm = TRUE),
      q1_tmb = quantile(tmb_per_mb, 0.25, na.rm = TRUE),
      q3_tmb = quantile(tmb_per_mb, 0.75, na.rm = TRUE),
      median_log_tmb = median(log_tmb, na.rm = TRUE),
      .groups = "drop"
    )
}

make_formula <- function(df, adjust_vars, response = "log_tmb") {
  usable_adjust_vars <- adjust_vars[vapply(adjust_vars, function(v) {
    v %in% names(df) && dplyr::n_distinct(df[[v]], na.rm = TRUE) > 1
  }, logical(1))]
  rhs <- c("age_group", usable_adjust_vars)
  as.formula(paste(response, "~", paste(rhs, collapse = " + ")))
}

prepare_model_data <- function(df, adjust_vars, response) {
  formula <- make_formula(df, adjust_vars, response = response)
  model_vars <- all.vars(formula)
  df_model <- df %>%
    filter(if_all(all_of(model_vars), ~ !is.na(.x))) %>%
    filter(is.finite(.data[[response]]))

  list(data = df_model, formula = formula)
}

fit_lm_comparison <- function(df, adjust_vars = character()) {
  df <- df %>%
    filter(age_group %in% c("LO", "EO")) %>%
    mutate(age_group = factor(age_group, levels = c("LO", "EO")))

  prepared <- prepare_model_data(df, adjust_vars, response = "log_tmb")
  df <- prepared$data

  if (sum(df$age_group == "LO") < MIN_N_PER_GROUP ||
      sum(df$age_group == "EO") < MIN_N_PER_GROUP) {
    return(data.frame())
  }

  fit <- tryCatch(
    lm(prepared$formula, data = df),
    error = function(e) NULL
  )
  if (is.null(fit) || !"age_groupEO" %in% rownames(coef(summary(fit)))) return(data.frame())

  coef_table <- coef(summary(fit))
  ci <- tryCatch(confint(fit, "age_groupEO"), error = function(e) c(NA_real_, NA_real_))

  data.frame(
    n_LO = sum(df$age_group == "LO"),
    n_EO = sum(df$age_group == "EO"),
    estimate = unname(coef_table["age_groupEO", "Estimate"]),
    std_error = unname(coef_table["age_groupEO", "Std. Error"]),
    conf_low = unname(ci[1]),
    conf_high = unname(ci[2]),
    p_value = unname(coef_table["age_groupEO", "Pr(>|t|)"]),
    stringsAsFactors = FALSE
  )
}

fit_gamma_comparison <- function(df, adjust_vars = character()) {
  df <- df %>%
    filter(age_group %in% c("LO", "EO"), tmb_gamma > 0) %>%
    mutate(age_group = factor(age_group, levels = c("LO", "EO")))

  adjust_sets <- list(adjust_vars)
  if ("seq_assay_id" %in% adjust_vars) {
    adjust_sets <- append(adjust_sets, list(setdiff(adjust_vars, "seq_assay_id")))
  }
  if (any(c("seq_assay_id", "primary_race") %in% adjust_vars)) {
    adjust_sets <- append(adjust_sets, list(setdiff(adjust_vars, c("seq_assay_id", "primary_race"))))
  }
  adjust_sets <- append(adjust_sets, list(character()))

  fit <- NULL
  df_model <- NULL
  used_adjust_vars <- character()

  for (candidate_vars in adjust_sets) {
    prepared <- prepare_model_data(df, candidate_vars, response = "tmb_gamma")
    candidate_df <- prepared$data

    if (sum(candidate_df$age_group == "LO") < MIN_N_PER_GROUP ||
        sum(candidate_df$age_group == "EO") < MIN_N_PER_GROUP) {
      next
    }

    candidate_fit <- tryCatch(
      suppressWarnings(
        glm(
          prepared$formula,
          family = Gamma(link = "log"),
          data = candidate_df,
          control = glm.control(maxit = 100)
        )
      ),
      error = function(e) NULL
    )

    if (!is.null(candidate_fit) && "age_groupEO" %in% rownames(coef(summary(candidate_fit)))) {
      fit <- candidate_fit
      df_model <- candidate_df
      used_adjust_vars <- candidate_vars
      break
    }
  }

  if (is.null(fit)) return(data.frame())

  coef_table <- coef(summary(fit))
  p_col <- grep("^Pr\\(", colnames(coef_table), value = TRUE)[1]
  ci <- tryCatch(confint.default(fit, "age_groupEO"), error = function(e) c(NA_real_, NA_real_))

  data.frame(
    n_LO = sum(df_model$age_group == "LO"),
    n_EO = sum(df_model$age_group == "EO"),
    estimate = unname(coef_table["age_groupEO", "Estimate"]),
    std_error = unname(coef_table["age_groupEO", "Std. Error"]),
    conf_low = unname(ci[1]),
    conf_high = unname(ci[2]),
    ratio = exp(unname(coef_table["age_groupEO", "Estimate"])),
    ratio_conf_low = exp(unname(ci[1])),
    ratio_conf_high = exp(unname(ci[2])),
    p_value = unname(coef_table["age_groupEO", p_col]),
    model_adjustments = paste(used_adjust_vars, collapse = " + "),
    stringsAsFactors = FALSE
  )
}

add_result_labels <- function(df, correction_group) {
  df %>%
    group_by(across(all_of(correction_group))) %>%
    mutate(q_value = p.adjust(p_value, method = "BH")) %>%
    ungroup() %>%
    mutate(
      sig_label = case_when(
        q_value < 0.001 ~ "***",
        q_value < 0.01 ~ "**",
        q_value < 0.05 ~ "*",
        TRUE ~ "ns"
      ),
      significant = q_value < Q_THRESHOLD,
      direction = if_else(estimate > 0, "EO > LO", "EO < LO")
    )
}

save_plot <- function(plot, file_base, width, height) {
  if (!isTRUE(getOption("legacy.figure.output", FALSE))) {
    message("Skipping legacy figure output for ", file_base, "; use scripts/22_all_figures.R.")
    return(invisible(NULL))
  }
  ggsave(file.path(OUT_FIGS, paste0(file_base, ".pdf")), plot, width = width, height = height, dpi = 300)
  ggsave(file.path(OUT_FIGS, paste0(file_base, ".png")), plot, width = width, height = height, dpi = 300)
}

theme_pub <- theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.title = element_text(face = "bold"),
    strip.background = element_rect(fill = "grey92", color = NA),
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

pal_age <- c("LO" = "#4E79A7", "EO" = "#F28E2B")
pal_sig <- c("TRUE" = "firebrick", "FALSE" = "grey55")

make_pancancer_bar <- function(summary_df, results_df, title) {
  summary_df %>%
    mutate(
      tmb_stratum_label = recode(as.character(tmb_stratum), !!!stratum_labels),
      median_tmb_plot = median_tmb + TMB_OFFSET,
      q1_tmb_plot = q1_tmb + TMB_OFFSET,
      q3_tmb_plot = q3_tmb + TMB_OFFSET
    ) %>%
    left_join(
      results_df %>% dplyr::select(tmb_stratum, sig_label, q_value),
      by = "tmb_stratum"
    ) %>%
    ggplot(aes(x = tmb_stratum_label, y = median_tmb_plot, fill = age_group)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.65, color = "grey25", linewidth = 0.25) +
    geom_errorbar(
      aes(ymin = q1_tmb_plot, ymax = q3_tmb_plot),
      position = position_dodge(width = 0.75),
      width = 0.18,
      linewidth = 0.35
    ) +
    geom_text(
      data = summary_df %>%
        group_by(tmb_stratum) %>%
        summarise(y = (max(q3_tmb, na.rm = TRUE) + TMB_OFFSET) * 1.08, .groups = "drop") %>%
        left_join(results_df %>% dplyr::select(tmb_stratum, sig_label), by = "tmb_stratum") %>%
        mutate(tmb_stratum_label = recode(as.character(tmb_stratum), !!!stratum_labels)),
      aes(x = tmb_stratum_label, y = y, label = sig_label),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 4
    ) +
    scale_fill_manual(values = pal_age) +
    scale_y_continuous(trans = "log10", labels = scales::label_number(accuracy = 0.1)) +
    labs(
      title = title,
      x = NULL,
      y = "Median TMB per Mb + 0.01 (IQR)",
      fill = "Age group"
    ) +
    theme_pub
}

make_forest <- function(df_res, stratum_name, model_label) {
  df_res %>%
    mutate(
      ct_label = str_wrap(as.character(cancer_type), 22),
      ct_label = fct_reorder(ct_label, estimate)
    ) %>%
    ggplot(aes(x = estimate, y = ct_label, color = significant)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.5) +
    geom_errorbar(
      aes(xmin = conf_low, xmax = conf_high),
      orientation = "y",
      width = 0.35,
      linewidth = 0.55
    ) +
    geom_point(size = 2.4) +
    geom_text(aes(label = sig_label), nudge_y = 0.35, size = 3, fontface = "bold", show.legend = FALSE) +
    scale_color_manual(
      values = pal_sig,
      labels = c("TRUE" = sprintf("q < %.2f", Q_THRESHOLD), "FALSE" = sprintf("q >= %.2f", Q_THRESHOLD)),
      name = "FDR"
    ) +
    labs(
      title = paste("EO vs LO TMB by Cancer Type:", stratum_name),
      subtitle = model_label,
      x = "EO - LO coefficient",
      y = NULL
    ) +
    theme_pub +
    theme(legend.position = "right")
}

# ---- 3. Pan-cancer comparisons: All, high TMB, low TMB ----
cat("Running pan-cancer comparisons...\n")

pancancer_summary <- summarise_tmb(analysis_data, "tmb_stratum")
write.csv(
  pancancer_summary,
  file.path(OUT_TABLES, "07_pancancer_tmb_summary.csv"),
  row.names = FALSE
)

pancancer_results <- analysis_data %>%
  group_by(tmb_stratum) %>%
  group_modify(~ fit_lm_comparison(.x, adjust_vars = c("cancer_type", "sex", "primary_race", "seq_assay_id"))) %>%
  ungroup() %>%
  add_result_labels("tmb_stratum") %>%
  mutate(tmb_stratum_label = recode(as.character(tmb_stratum), !!!stratum_labels))

write.csv(
  pancancer_results,
  file.path(OUT_TABLES, "07_pancancer_lm_results.csv"),
  row.names = FALSE
)

pancancer_gamma_results <- bind_rows(lapply(levels(analysis_data$tmb_stratum), function(stratum) {
  fit_gamma_comparison(
    analysis_data %>% filter(tmb_stratum == stratum),
    adjust_vars = c("cancer_type", "sex", "primary_race", "seq_assay_id")
  ) %>%
    mutate(tmb_stratum = stratum, .before = 1)
})) %>%
  mutate(tmb_stratum = factor(tmb_stratum, levels = levels(analysis_data$tmb_stratum))) %>%
  add_result_labels("tmb_stratum") %>%
  mutate(tmb_stratum_label = recode(as.character(tmb_stratum), !!!stratum_labels))

write.csv(
  pancancer_gamma_results,
  file.path(OUT_TABLES, "07_pancancer_gamma_results.csv"),
  row.names = FALSE
)

save_plot(
  make_pancancer_bar(pancancer_summary, pancancer_results, "Pan-cancer TMB by Age Group"),
  "07_pancancer_tmb_barplot",
  width = 7,
  height = 4.5
)

save_plot(
  make_pancancer_bar(pancancer_summary, pancancer_gamma_results, "Pan-cancer TMB by Age Group (Gamma regression)"),
  "07_pancancer_tmb_barplot_gamma",
  width = 7,
  height = 4.5
)

# ---- 4. Cancer-type comparisons: All, high TMB, low TMB ----
cat("Running cancer-type comparisons...\n")

strata_counts <- analysis_data %>%
  group_by(tmb_stratum, cancer_type, age_group) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(names_from = age_group, values_from = n, values_fill = 0) %>%
  mutate(
    n_min = pmin(LO, EO),
    runnable = n_min >= MIN_N_PER_GROUP
  )

write.csv(
  strata_counts,
  file.path(OUT_TABLES, "07_cancer_type_sample_counts.csv"),
  row.names = FALSE
)

cancer_results <- analysis_data %>%
  semi_join(strata_counts %>% filter(runnable), by = c("tmb_stratum", "cancer_type")) %>%
  group_by(tmb_stratum, cancer_type) %>%
  group_modify(~ fit_lm_comparison(.x, adjust_vars = c("sex", "primary_race", "seq_assay_id"))) %>%
  ungroup() %>%
  add_result_labels("tmb_stratum") %>%
  mutate(
    tmb_stratum_label = recode(as.character(tmb_stratum), !!!stratum_labels),
    cancer_type = factor(cancer_type, levels = CANCER_TYPES_16)
  ) %>%
  arrange(tmb_stratum, cancer_type)

write.csv(
  cancer_results,
  file.path(OUT_TABLES, "07_cancer_type_lm_results.csv"),
  row.names = FALSE
)

cancer_gamma_results <- bind_rows(lapply(seq_len(nrow(strata_counts %>% filter(runnable))), function(i) {
  runnable_row <- strata_counts %>% filter(runnable) %>% slice(i)
  stratum <- as.character(runnable_row$tmb_stratum)
  cancer <- as.character(runnable_row$cancer_type)

  fit_gamma_comparison(
    analysis_data %>% filter(tmb_stratum == stratum, cancer_type == cancer),
    adjust_vars = c("sex", "primary_race", "seq_assay_id")
  ) %>%
    mutate(tmb_stratum = stratum, cancer_type = cancer, .before = 1)
})) %>%
  mutate(tmb_stratum = factor(tmb_stratum, levels = levels(analysis_data$tmb_stratum))) %>%
  add_result_labels("tmb_stratum") %>%
  mutate(
    tmb_stratum_label = recode(as.character(tmb_stratum), !!!stratum_labels),
    cancer_type = factor(cancer_type, levels = CANCER_TYPES_16)
  ) %>%
  arrange(tmb_stratum, cancer_type)

write.csv(
  cancer_gamma_results,
  file.path(OUT_TABLES, "07_cancer_type_gamma_results.csv"),
  row.names = FALSE
)

for (stratum in levels(analysis_data$tmb_stratum)) {
  df_sub <- cancer_results %>% filter(tmb_stratum == stratum)
  if (nrow(df_sub) == 0) next

  stratum_name <- stratum_labels[[stratum]]
  forest_plot <- make_forest(
    df_sub,
    stratum_name,
    "Linear model coefficient = difference in log10(TMB per Mb + 0.01); error bars = 95% CI"
  )
  fig_height <- max(4.5, nrow(df_sub) * 0.32 + 1.8)
  file_base <- paste0("07_cancer_type_forest_", gsub("[^A-Za-z0-9]", "_", stratum))
  save_plot(forest_plot, file_base, width = 9, height = fig_height)
  cat("Saved: ", file_base, "\n", sep = "")
}

for (stratum in levels(analysis_data$tmb_stratum)) {
  df_sub <- cancer_gamma_results %>% filter(tmb_stratum == stratum)
  if (nrow(df_sub) == 0) next

  stratum_name <- stratum_labels[[stratum]]
  forest_plot <- make_forest(
    df_sub,
    stratum_name,
    "Gamma regression coefficient = log ratio of TMB; error bars = 95% CI"
  )
  fig_height <- max(4.5, nrow(df_sub) * 0.32 + 1.8)
  file_base <- paste0("07_cancer_type_forest_gamma_", gsub("[^A-Za-z0-9]", "_", stratum))
  save_plot(forest_plot, file_base, width = 9, height = fig_height)
  cat("Saved: ", file_base, "\n", sep = "")
}

cat("Done.\n")
