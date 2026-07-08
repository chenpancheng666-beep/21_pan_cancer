###############################################################################
# Script: 22_all_figures.R
# Purpose: Centralized PDF-only figure generation with a consistent visual style.
# Output: output/new_figure/*.pdf
###############################################################################

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(patchwork)
  library(readr)
  library(scales)
  library(segmented)
  library(stringr)
  library(survival)
  library(survminer)
  library(tidyr)
})

source("scripts/00_pipelines.R")

PROJECT_DIR <- here::here()
PROCESSED_DIR <- file.path(PROJECT_DIR, "data/processed")
OUT_TABLES <- file.path(PROJECT_DIR, "output/Tables")
OUT_FIGS <- file.path(PROJECT_DIR, "output/new_figure")
dir.create(OUT_FIGS, recursive = TRUE, showWarnings = FALSE)

# ---- Global figure style -----------------------------------------------------
# Optional knobs you may want to tune later:
# BASE_SIZE: try 8.5-10.5 for manuscript figures.
# FONT_FAMILY: set to "Arial" or "Helvetica" if your system embeds it reliably.
# OUTPUT_WIDTH / OUTPUT_HEIGHT: use save_pdf(..., width = , height = ) per figure.
BASE_SIZE <- 9
FONT_FAMILY <- ""
Q_THRESHOLD_GENE <- 0.1
Q_THRESHOLD_TMB <- 0.05
TMB_OFFSET <- 0.01
# Number of genes shown in the 08/09 three-panel mutation figures.
# Optional: increase to 40-60 for supplementary figures, decrease to 15-20 for compact main figures.
N_TOP_MUTATION_GENES <- 30

PAL_AGE <- c("LO" = "#4E79A7", "EO" = "#E15759")
PAL_SIG <- c("TRUE" = "#B2182B", "FALSE" = "#6B7280")
PAL_OR <- c(
  "#2166AC", "#4393C3", "#92C5DE", "#D1E5F0",
  "#F7F7F7", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B", "#67001F"
)
PAL_RACE <- c(White = "#8DA0CB", Black = "#FC8D62", Asian = "#A6D854", Other = "#FFD92F", Unknown = "grey75")
PAL_SEX <- c(Female = "#E78AC3", Male = "#66C2A5", Unknown = "grey75")
PAL_FIG1_AGE <- c(EO = "#0072B2", LO = "#D55E00")
PAL_FIG1_SOURCE <- c(GLOBOCAN = "#5E3C99", GENIE = "#1B9E77")
PAL_FIG1_SEX <- c(Female = "#CC6677", Male = "#4477AA", Unknown = "#B8B8B8")
PAL_FIG1_RACE <- c(White = "#117733", Black = "#882255", Asian = "#44AA99", Other = "#DDCC77", Unknown = "#B8B8B8")

theme_pan <- function(base_size = BASE_SIZE) {
  theme_classic(base_size = base_size, base_family = FONT_FAMILY) +
    theme(
      text = element_text(color = "#263238"),
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, color = "#4B5563", hjust = 0),
      axis.title = element_text(face = "bold", size = base_size),
      axis.text = element_text(size = base_size - 1, color = "#374151"),
      strip.background = element_rect(fill = "#F3F4F6", color = NA),
      strip.text = element_text(face = "bold", size = base_size),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = base_size - 1),
      legend.text = element_text(size = base_size - 1),
      panel.grid.major = element_line(color = "#E5E7EB", linewidth = 0.25),
      panel.grid.minor = element_blank(),
      plot.margin = margin(6, 8, 6, 8)
    )
}

theme_bubble <- function(base_size = BASE_SIZE) {
  theme_pan(base_size) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      axis.title = element_blank(),
      panel.border = element_rect(color = "#D1D5DB", fill = NA, linewidth = 0.35),
      legend.key.size = unit(0.75, "lines")
    )
}

save_pdf <- function(plot, stem, width = 7.2, height = 5.2, limitsize = FALSE) {
  path <- file.path(OUT_FIGS, paste0(stem, ".pdf"))
  ggsave(path, plot = plot, width = width, height = height, units = "in", limitsize = limitsize, device = "pdf")
  message("Saved: ", path)
}

save_surv_pdf <- function(surv_plot, stem, width = 7.2, height = 6.0) {
  path <- file.path(OUT_FIGS, paste0(stem, ".pdf"))
  pdf(path, width = width, height = height, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  suppressMessages(suppressWarnings(print(surv_plot)))
  message("Saved: ", path)
}

read_table <- function(stem) {
  path <- file.path(OUT_TABLES, stem)
  if (!file.exists(path)) stop("Missing table: ", path)
  fread(path, data.table = FALSE)
}

stratum_labels <- c(
  "All" = "All",
  "Hypermutated" = "High TMB",
  "Non-hypermutated" = "Low TMB"
)

# ---- 02: TMB distribution and broken-stick threshold ------------------------
make_tmb_scatter_data <- function() {
  path <- file.path(OUT_TABLES, "02_TMB_samples_scatter_data.csv")
  if (file.exists(path)) return(fread(path, data.table = FALSE))

  fread(file.path(PROCESSED_DIR, "clinical_with_tmb.csv"), data.table = FALSE) %>%
    filter(!is.na(tmb_per_mb)) %>%
    arrange(desc(tmb_per_mb)) %>%
    mutate(rank = row_number(), log10_tmb = log10(tmb_per_mb + 1))
}

df_scatter <- make_tmb_scatter_data()
p_scatter <- ggplot(df_scatter, aes(x = rank, y = log10_tmb)) +
  geom_point(size = 0.28, alpha = 0.55, color = PAL_AGE[["EO"]]) +
  labs(title = "TMB distribution", x = "Sample rank", y = "log10(TMB + 1)") +
  theme_pan()
save_pdf(p_scatter, "02_TMB_samples_scatter", width = 7.2, height = 4.8)

make_broken_stick_data <- function() {
  plot_path <- file.path(OUT_TABLES, "02_TMB_broken_stick_plot_data.csv")
  bp_path <- file.path(OUT_TABLES, "03_TMB_hypermutation_threshold.csv")
  if (file.exists(plot_path) && file.exists(bp_path)) {
    return(list(plot = fread(plot_path, data.table = FALSE), bp = fread(bp_path, data.table = FALSE)))
  }

  merged_tmb <- fread(file.path(PROCESSED_DIR, "clinical_with_tmb.csv"), data.table = FALSE)
  df_seg <- merged_tmb %>%
    filter(!is.na(tmb_per_mb), tmb_per_mb > 0) %>%
    filter(tmb_per_mb >= quantile(tmb_per_mb, 0.025), tmb_per_mb <= quantile(tmb_per_mb, 0.975)) %>%
    arrange(tmb_per_mb) %>%
    mutate(rank = row_number(), log10_tmb = log10(tmb_per_mb))

  lm_base <- lm(log10_tmb ~ rank, data = df_seg)
  bp_seed <- if (file.exists(bp_path)) {
    fread(bp_path, data.table = FALSE)$breakpoint_rank[1]
  } else {
    median(df_seg$rank)
  }
  seg_final <- segmented(lm_base, seg.Z = ~rank, psi = list(rank = bp_seed), control = seg.control(display = FALSE))
  df_seg$fitted_seg <- fitted(seg_final)
  bp <- data.frame(
    breakpoint_rank = seg_final$psi[, "Est."],
    breakpoint_rank_se = seg_final$psi[, "St.Err"]
  )
  nearest_idx <- which.min(abs(df_seg$rank - bp$breakpoint_rank[1]))
  bp$log10_tmb_at_bp <- df_seg$log10_tmb[nearest_idx]
  bp$tmb_per_mb_at_bp <- 10^bp$log10_tmb_at_bp
  list(plot = df_seg, bp = bp)
}

broken <- make_broken_stick_data()
bp_rank <- broken$bp$breakpoint_rank[1]
bp_tmb <- broken$bp$tmb_per_mb_at_bp[1]
p_broken <- ggplot(broken$plot, aes(x = rank, y = log10_tmb)) +
  geom_point(size = 0.28, alpha = 0.35, color = "#4E79A7") +
  geom_line(aes(y = fitted_seg), color = "#111827", linewidth = 0.65) +
  geom_vline(xintercept = bp_rank, linetype = "dashed", color = PAL_AGE[["EO"]], linewidth = 0.65) +
  annotate(
    "label",
    x = bp_rank,
    y = max(broken$plot$log10_tmb, na.rm = TRUE) * 0.55,
    label = sprintf("Threshold %.1f mut/Mb\nrank %d", bp_tmb, round(bp_rank)),
    color = PAL_AGE[["EO"]],
    size = 2.8,
    hjust = -0.05,
    family = FONT_FAMILY
  ) +
  labs(title = "Broken-stick regression", x = "Sample rank (TMB ascending)", y = expression(log[10]~"TMB (mut/Mb)")) +
  theme_pan()
save_pdf(p_broken, "02_TMB_broken_stick", width = 7.2, height = 4.8)

# ---- 07: TMB comparison ------------------------------------------------------
make_pancancer_bar <- function(summary_df, results_df, title) {
  summary_df %>%
    dplyr::mutate(
      tmb_stratum_label = dplyr::recode(as.character(tmb_stratum), !!!stratum_labels),
      median_tmb_plot = median_tmb + TMB_OFFSET,
      q1_tmb_plot = q1_tmb + TMB_OFFSET,
      q3_tmb_plot = q3_tmb + TMB_OFFSET
    ) %>%
    left_join(results_df %>% select(tmb_stratum, sig_label, q_value), by = "tmb_stratum") %>%
    ggplot(aes(x = tmb_stratum_label, y = median_tmb_plot, fill = age_group)) +
    geom_col(position = position_dodge(width = 0.72), width = 0.62, color = "#374151", linewidth = 0.22) +
    geom_errorbar(
      aes(ymin = q1_tmb_plot, ymax = q3_tmb_plot),
      position = position_dodge(width = 0.72),
      width = 0.16,
      linewidth = 0.32
    ) +
    geom_text(
      data = summary_df %>%
        group_by(tmb_stratum) %>%
        summarise(y = (max(q3_tmb, na.rm = TRUE) + TMB_OFFSET) * 1.1, .groups = "drop") %>%
        left_join(results_df %>% select(tmb_stratum, sig_label), by = "tmb_stratum") %>%
        dplyr::mutate(tmb_stratum_label = dplyr::recode(as.character(tmb_stratum), !!!stratum_labels)),
      aes(x = tmb_stratum_label, y = y, label = sig_label),
      inherit.aes = FALSE,
      size = 3,
      fontface = "bold"
    ) +
    scale_fill_manual(values = PAL_AGE) +
    scale_y_continuous(trans = "log10", labels = label_number(accuracy = 0.1)) +
    labs(title = title, x = NULL, y = "Median TMB per Mb + 0.01 (IQR)", fill = "Age group") +
    theme_pan()
}

make_forest <- function(df_res, stratum_name, model_label) {
  df_res %>%
    mutate(ct_label = str_wrap(as.character(cancer_type), 22), ct_label = fct_reorder(ct_label, estimate)) %>%
    ggplot(aes(x = estimate, y = ct_label, color = significant)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#9CA3AF", linewidth = 0.45) +
    geom_errorbar(aes(xmin = conf_low, xmax = conf_high), orientation = "y", width = 0.32, linewidth = 0.48) +
    geom_point(size = 2) +
    geom_text(aes(label = sig_label), nudge_y = 0.35, size = 2.6, fontface = "bold", show.legend = FALSE) +
    scale_color_manual(values = PAL_SIG, labels = c("TRUE" = sprintf("q < %.2f", Q_THRESHOLD_TMB), "FALSE" = sprintf("q >= %.2f", Q_THRESHOLD_TMB)), name = "FDR") +
    labs(title = paste("EO vs LO TMB:", stratum_name), subtitle = model_label, x = "EO - LO coefficient", y = NULL) +
    theme_pan() +
    theme(legend.position = "right")
}

pancancer_summary <- read_table("07_pancancer_tmb_summary.csv")
pancancer_lm <- read_table("07_pancancer_lm_results.csv")
pancancer_gamma <- read_table("07_pancancer_gamma_results.csv")
p_pancancer_lm <- make_pancancer_bar(pancancer_summary, pancancer_lm, "Pan-cancer TMB by age group")
p_pancancer_gamma <- make_pancancer_bar(pancancer_summary, pancancer_gamma, "Pan-cancer TMB by age group (Gamma regression)")
save_pdf(p_pancancer_lm, "07_pancancer_tmb_barplot", 7.2, 4.8)
save_pdf(p_pancancer_gamma, "07_pancancer_tmb_barplot_gamma", 7.2, 4.8)

forest_plots <- list(lm = list(), gamma = list())
for (result_file in c("07_cancer_type_lm_results.csv", "07_cancer_type_gamma_results.csv")) {
  df_res <- read_table(result_file)
  is_gamma <- str_detect(result_file, "gamma")
  model_key <- if (is_gamma) "gamma" else "lm"
  for (stratum in names(stratum_labels)) {
    df_sub <- df_res %>% filter(as.character(tmb_stratum) == stratum)
    if (nrow(df_sub) == 0) next
    model_label <- if (is_gamma) "Gamma regression coefficient = log ratio of TMB; error bars = 95% CI" else "Linear model coefficient = difference in log10(TMB per Mb + 0.01); error bars = 95% CI"
    file_prefix <- if (is_gamma) "07_cancer_type_forest_gamma_" else "07_cancer_type_forest_"
    stem <- paste0(file_prefix, gsub("[^A-Za-z0-9]", "_", stratum))
    forest_plot <- make_forest(df_sub, stratum_labels[[stratum]], model_label)
    forest_plots[[model_key]][[stratum]] <- forest_plot
    save_pdf(forest_plot, stem, width = 7.6, height = max(4.8, nrow(df_sub) * 0.28 + 1.5))
  }
}

tmb_combined_lm <- (
  p_broken | p_pancancer_lm
) / (
  forest_plots$lm$All | forest_plots$lm$Hypermutated | forest_plots$lm$`Non-hypermutated`
) +
  plot_layout(heights = c(0.9, 1.15), guides = "collect") +
  plot_annotation(tag_levels = "A")
save_pdf(tmb_combined_lm, "07_TMB_combined_linear", width = 15.5, height = 9.8, limitsize = FALSE)

tmb_combined_gamma <- (
  p_broken | p_pancancer_gamma
) / (
  forest_plots$gamma$All | forest_plots$gamma$Hypermutated | forest_plots$gamma$`Non-hypermutated`
) +
  plot_layout(heights = c(0.9, 1.15), guides = "collect") +
  plot_annotation(tag_levels = "A")
save_pdf(tmb_combined_gamma, "07_TMB_combined_gamma", width = 15.5, height = 9.8, limitsize = FALSE)

# ---- 08/09/08.1/08.2: mutation bubble plots --------------------------------
make_or_bubble <- function(df, title, fill_title = "Odds Ratio", facet_var = NULL, horizontal = FALSE) {
  aes_mapping <- if (horizontal) aes(x = gene, y = cancer_type) else aes(x = cancer_type, y = gene)
  p <- ggplot(df, aes_mapping) +
    geom_point(
      aes(size = log10_fdr, fill = or_plot),
      shape = 21,
      color = ifelse(df$significant, "#111827", "#D1D5DB"),
      stroke = ifelse(df$significant, 0.9, 0.2),
      alpha = 0.9
    ) +
    scale_fill_gradientn(
      colors = PAL_OR,
      values = scales::rescale(c(0, 0.5, 0.75, 0.9, 1, 1.5, 3, 5, 7, 10), from = c(0, 10), to = c(0, 1)),
      limits = c(0, 10),
      name = fill_title
    ) +
    scale_size_continuous(name = "-log10(FDR)", range = c(1.8, 6.2), trans = "sqrt") +
    labs(title = title, x = NULL, y = NULL) +
    theme_bubble()
  if (horizontal) {
    p <- p +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = BASE_SIZE - 1)
      )
  }
  if (!is.null(facet_var)) p <- p + facet_wrap(as.formula(paste("~", facet_var)), ncol = 1)
  p
}

read_gene_results <- function(prefix, stratum) {
  path <- file.path(OUT_TABLES, sprintf("%s_All_Genes_%s.csv", prefix, stratum))
  if (!file.exists(path)) {
    fallback_path <- file.path(OUT_TABLES, sprintf("%s_All_Significant_Genes_%s.csv", prefix, stratum))
    if (!file.exists(fallback_path)) stop("Missing mutation table for ", prefix, " ", stratum)
    path <- fallback_path
  }
  fread(path, data.table = FALSE) %>%
    mutate(
      or = as.numeric(or),
      q_value = as.numeric(q_value),
      tmb_stratum = stratum
    )
}

select_common_genes <- function(results_by_stratum, n_top = N_TOP_MUTATION_GENES) {
  bind_rows(results_by_stratum) %>%
    group_by(gene) %>%
    summarise(min_q = min(q_value, na.rm = TRUE), max_log10_fdr = max(-log10(pmax(q_value, .Machine$double.xmin)), na.rm = TRUE), .groups = "drop") %>%
    arrange(min_q, desc(max_log10_fdr), gene) %>%
    slice_head(n = n_top) %>%
    pull(gene)
}

make_gene_stratum_plot <- function(all_results, stratum, genes_to_show, gene_order, title_prefix) {
  plot_data <- all_results %>%
    filter(gene %in% genes_to_show) %>%
    mutate(
      log10_fdr = -log10(pmax(q_value, .Machine$double.xmin)),
      significant = q_value < Q_THRESHOLD_GENE,
      or_plot = pmin(or, 10),
      cancer_type = factor(cancer_type, levels = rev(CANCER_TYPES_16)),
      gene = factor(gene, levels = gene_order)
    )
  make_or_bubble(
    plot_data,
    sprintf("%s (%s)", title_prefix, stratum_labels[[stratum]]),
    horizontal = TRUE
  )
}

make_three_stratum_mutation_figure <- function(prefix, title_prefix, output_stem) {
  results_by_stratum <- setNames(lapply(names(stratum_labels), function(stratum) {
    read_gene_results(prefix, stratum)
  }), names(stratum_labels))

  common_genes <- select_common_genes(results_by_stratum)
  gene_order <- rev(common_genes)
  panel_plots <- list()

  for (stratum in names(stratum_labels)) {
    panel_plot <- make_gene_stratum_plot(results_by_stratum[[stratum]], stratum, common_genes, gene_order, title_prefix)
    panel_plots[[stratum]] <- panel_plot
    save_pdf(
      panel_plot,
      sprintf("%s_Gene_Mutation_Heatmap_%s", prefix, stratum),
      width = 10.5,
      height = 5.4,
      limitsize = FALSE
    )
  }

  combined_plot <- wrap_plots(panel_plots, ncol = 1, guides = "collect") +
    plot_annotation(tag_levels = "A")
  save_pdf(combined_plot, output_stem, width = 12.5, height = 13.5, limitsize = FALSE)
  invisible(panel_plots)
}

gene_panels_08 <- make_three_stratum_mutation_figure("08", "Gene mutation frequency: EO vs LO", "08_Figure3_Gene_Mutation_ThreeStrata")
gene_panels_09 <- make_three_stratum_mutation_figure("09", "Mutation hotspot frequency: EO vs LO", "09_Figure3_Hotspot_Mutation_ThreeStrata")

sex_results <- read_table("08.1_All_Genes_EO_Sex.csv")
sex_sig <- sex_results %>% filter(q_value < Q_THRESHOLD_GENE)
sex_top <- if (nrow(sex_sig) > 0) unique(sex_sig$gene) else head(unique(sex_results$gene[order(sex_results$q_value)]), 30)
sex_plot_data <- sex_results %>%
  filter(gene %in% sex_top) %>%
  mutate(or = as.numeric(or), q_value = as.numeric(q_value), log10_fdr = -log10(pmax(q_value, .Machine$double.xmin)), significant = q_value < Q_THRESHOLD_GENE, or_plot = pmin(or, 10), cancer_type = factor(cancer_type, levels = CANCER_TYPES_16))
save_pdf(
  make_or_bubble(sex_plot_data, "Sex differences in gene mutation frequency among EO tumors", "OR\nFemale vs Male"),
  "08.1_EO_Sex_Gene_Mutation_BubblePlot",
  width = 7.2,
  height = max(5.2, min(12.5, 0.22 * n_distinct(sex_plot_data$gene) + 3.2)),
  limitsize = FALSE
)

race_results <- read_table("08.2_All_Genes_EO_Race.csv")
race_sig <- race_results %>% filter(q_value < Q_THRESHOLD_GENE)
race_top <- if (nrow(race_sig) > 0) unique(race_sig$gene) else head(unique(race_results$gene[order(race_results$q_value)]), 30)
race_plot_data <- race_results %>%
  filter(gene %in% race_top) %>%
  mutate(
    or = as.numeric(or),
    q_value = as.numeric(q_value),
    log10_fdr = -log10(pmax(q_value, .Machine$double.xmin)),
    significant = q_value < Q_THRESHOLD_GENE,
    or_plot = pmin(or, 10),
    comparison = factor(comparison, levels = paste(setdiff(c("White", "Asian", "Black", "Other"), "White"), "vs White")),
    cancer_type = factor(cancer_type, levels = CANCER_TYPES_16)
  )
save_pdf(
  make_or_bubble(race_plot_data, "Primary race differences in gene mutation frequency among EO tumors", "OR\nRace vs White", facet_var = "comparison"),
  "08.2_EO_Race_Gene_Mutation_BubblePlot",
  width = 7.2,
  height = max(6.0, min(16, 0.18 * n_distinct(race_plot_data$gene) * n_distinct(race_plot_data$comparison) + 3.5)),
  limitsize = FALSE
)

# ---- 12: Survival curves -----------------------------------------------------
clinical_surv_path <- file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv")
if (file.exists(clinical_surv_path)) {
  CANCER_TYPES_20 <- c(
    "Non-Small Cell Lung Cancer", "Colorectal Cancer", "Breast Cancer", "Glioma",
    "Pancreatic Cancer", "Melanoma", "Ovarian Cancer", "Endometrial Cancer",
    "Prostate Cancer", "Soft Tissue Sarcoma", "Esophagogastric Cancer",
    "Bladder Cancer", "Hepatobiliary Cancer", "Renal Cell Carcinoma",
    "Thyroid Cancer", "Head and Neck Cancer"
  )
  clinical_surv_raw <- fread(clinical_surv_path, data.table = FALSE) %>%
    janitor::clean_names() %>%
    filter(cancer_type %in% CANCER_TYPES_20, !is.na(dead))

  if (all(c("int_dod", "int_contact") %in% names(clinical_surv_raw))) {
    clinical_surv <- clinical_surv_raw %>%
      mutate(death_time = ifelse(dead == "Deceased", int_dod, int_contact))
  } else if ("survival_years" %in% names(clinical_surv_raw)) {
    clinical_surv <- clinical_surv_raw %>%
      mutate(death_time = as.numeric(survival_years) * 365.25)
  } else {
    clinical_surv <- clinical_surv_raw %>%
      mutate(death_time = NA_real_)
    message("Skipping survival figures: no int_dod/int_contact or survival_years column found.")
  }

  clinical_surv <- clinical_surv %>%
    mutate(
      age_group = ifelse(is.na(age_group), "Unknown", age_group),
      death_status = ifelse(dead == "Deceased", 1, 0)
    ) %>%
    filter(age_group %in% c("EO", "LO"), !is.na(death_time), death_time > 0)

  for (ct in CANCER_TYPES_20) {
    sub_clinical <- clinical_surv %>% filter(cancer_type == ct)
    if (sum(sub_clinical$age_group == "EO") < 10 || sum(sub_clinical$age_group == "LO") < 10) next
    fit <- survfit(Surv(death_time, death_status) ~ age_group, data = sub_clinical)
    sp <- suppressMessages(suppressWarnings(
      ggsurvplot(
        fit,
        data = sub_clinical,
        pval = TRUE,
        conf.int = TRUE,
        risk.table = TRUE,
        risk.table.height = 0.22,
        legend.title = "Age group",
        legend.labs = c("EO", "LO"),
        palette = c(PAL_AGE[["EO"]], PAL_AGE[["LO"]]),
        title = paste("Overall survival:", ct),
        xlab = "Time (days)",
        ylab = "Overall survival probability",
        ggtheme = theme_pan(BASE_SIZE)
      )
    ))
    stem <- paste0("12_survival_analysis_", gsub("[^A-Za-z0-9]+", "_", ct))
    save_surv_pdf(sp, stem, width = 7.2, height = 6.0)
  }
}

# ---- 21: Figure 1 ------------------------------------------------------------
theme_fig1 <- function(base_size = BASE_SIZE) {
  theme_pan(base_size) +
    theme(
      axis.title.y = element_blank(),
      legend.position = "top",
      legend.title = element_blank()
    )
}

if (file.exists(file.path(OUT_TABLES, "21_globocan_incidence_eo_lo.csv"))) {
  globocan_incidence <- read_table("21_globocan_incidence_eo_lo.csv")
} else {
  globocan_incidence <- NULL
}
genie_prop <- read_table("21_genie_eo_proportion.csv")
genie_demo <- read_table("21_genie_sample_counts.csv")
sex_race <- read_table("21_genie_sex_race_composition.csv")
sex_comp <- sex_race %>% filter(variable == "Sex")
race_comp <- sex_race %>% filter(variable == "Race")

globocan_prop <- if (file.exists(file.path(OUT_TABLES, "21_globocan_eo_proportion.csv"))) read_table("21_globocan_eo_proportion.csv") else NULL

if (!is.null(globocan_incidence) && any(globocan_incidence$age_group == "EO", na.rm = TRUE)) {
  cancer_order <- globocan_incidence %>% filter(age_group == "EO") %>% arrange(incidence_rate) %>% pull(cancer_type)
} else {
  cancer_order <- genie_prop %>% arrange(eo_proportion) %>% pull(cancer_type)
}

if (!is.null(globocan_incidence)) {
  panel_a <- globocan_incidence %>%
    filter(!is.na(incidence_rate), incidence_rate > 0) %>%
    mutate(cancer_type = factor(cancer_type, levels = cancer_order)) %>%
    ggplot(aes(x = incidence_rate, y = cancer_type, color = age_group)) +
    geom_line(aes(group = cancer_type), color = "#D1D5DB", linewidth = 0.45) +
    geom_errorbar(aes(xmin = lower_ci, xmax = upper_ci), orientation = "y", width = 0.16, linewidth = 0.32, na.rm = TRUE) +
    geom_point(size = 1.9) +
    scale_x_log10(labels = label_number(), breaks = c(0.1, 1, 10, 100, 1000)) +
    scale_color_manual(values = PAL_FIG1_AGE) +
    labs(title = "A. GLOBOCAN incidence by age group", x = "Incidence rate per 100,000 population") +
    theme_fig1()
  save_pdf(panel_a, "21_figure1A_globocan_incidence", 7.2, 5.2)
}

prop_plot_data <- bind_rows(globocan_prop, genie_prop) %>%
  filter(!is.na(eo_proportion)) %>%
  mutate(
    cancer_type = factor(cancer_type, levels = cancer_order),
    source = factor(source, levels = c("GLOBOCAN", "GENIE")),
    y_base = as.numeric(cancer_type),
    y_offset = if_else(source == "GLOBOCAN", 0.18, -0.18),
    y_plot = y_base + y_offset
  )
panel_b <- prop_plot_data %>%
  ggplot(aes(x = eo_proportion, y = y_plot, color = source)) +
  geom_segment(aes(x = 0, xend = eo_proportion, yend = y_plot), linewidth = 0.5, alpha = 0.55) +
  geom_point(size = 2.2) +
  scale_y_continuous(
    breaks = seq_along(cancer_order),
    labels = cancer_order,
    expand = expansion(add = 0.45)
  ) +
  scale_x_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0.02, 0.22))) +
  scale_color_manual(values = PAL_FIG1_SOURCE) +
  labs(title = "B. Early-onset proportion", x = "EO proportion") +
  theme_fig1() +
  theme(panel.grid.major.y = element_line(color = "#EEF2F6", linewidth = 0.25))
save_pdf(panel_b, "21_figure1B_eo_proportion", 8.2, 5.6)

demo_order <- genie_demo %>%
  arrange(desc(samples), cancer_type) %>%
  pull(cancer_type)

panel_c1 <- genie_demo %>%
  mutate(cancer_type = factor(cancer_type, levels = rev(demo_order))) %>%
  ggplot(aes(x = samples, y = cancer_type)) +
  geom_col(fill = "#364F6B", width = 0.72) +
  geom_text(aes(label = comma(samples)), hjust = -0.1, size = 2.4) +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.18))) +
  labs(title = "C. GENIE sample count", x = "Primary tumor samples") +
  theme_fig1() +
  theme(legend.position = "none")

panel_c2 <- sex_comp %>%
  mutate(cancer_type = factor(cancer_type, levels = rev(demo_order))) %>%
  ggplot(aes(x = prop, y = cancer_type, fill = level)) +
  geom_col(width = 0.72) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = PAL_FIG1_SEX) +
  labs(title = "Sex", x = "Composition") +
  theme_fig1() +
  guides(fill = guide_legend(nrow = 1))

panel_c3 <- race_comp %>%
  mutate(cancer_type = factor(cancer_type, levels = rev(demo_order))) %>%
  ggplot(aes(x = prop, y = cancer_type, fill = level)) +
  geom_col(width = 0.72) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = PAL_FIG1_RACE) +
  labs(title = "Race", x = "Composition") +
  theme_fig1() +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

panel_c <- panel_c1 + panel_c2 + panel_c3 + plot_layout(widths = c(1.05, 1, 1.15))
save_pdf(panel_c, "21_figure1C_genie_demographics", 11.5, 5.4)

if (exists("panel_a")) {
  figure1 <- (panel_a | panel_b) / panel_c + plot_layout(heights = c(1, 1.05))
  save_pdf(figure1, "21_figure1_combined", 12, 9.2)
} else {
  figure1_genie_only <- panel_b / panel_c + plot_layout(heights = c(0.95, 1.05))
  save_pdf(figure1_genie_only, "21_figure1_combined_genie_only", 10.5, 8.8)
}

message("All centralized PDF figures written to: ", OUT_FIGS)
