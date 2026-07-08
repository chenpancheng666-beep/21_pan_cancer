###############################################################################
# Script: 21_seer_and_figure1.R
# Purpose: Build Figure 1 from GLOBOCAN incidence exports and GENIE clinical data.
# Output: output/Tables/21_* and output/Figures/21_*
###############################################################################

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(forcats)
  library(ggplot2)
  library(janitor)
  library(patchwork)
  library(readr)
  library(scales)
  library(stringr)
  library(tidyr)
})

PROJECT_DIR <- here::here()
GLOBOCAN_DIR <- file.path(PROJECT_DIR, "data/raw/globocan")
PROCESSED_DIR <- file.path(PROJECT_DIR, "data/processed")
OUT_TABLES <- file.path(PROJECT_DIR, "output/Tables")
OUT_FIGS <- file.path(PROJECT_DIR, "output/Figures")
dir.create(GLOBOCAN_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TABLES, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIGS, recursive = TRUE, showWarnings = FALSE)

source(file.path(PROJECT_DIR, "scripts/00_pipelines.R"))

RATE_SCALE <- 100000

cancer_types_16 <- CANCER_TYPES_16

# Map common export labels back to the GENIE-aligned cancer labels used here.
normalize_cancer_type <- function(x) {
  x <- str_squish(as.character(x))
  dplyr::case_when(
    str_detect(str_to_lower(x), "non.?small|\\bnsclc\\b") ~ "Non-Small Cell Lung Cancer",
    str_detect(str_to_lower(x), "esoph|gastric|stomach") ~ "Esophagogastric Cancer",
    str_detect(str_to_lower(x), "colorectal|colon|rect") ~ "Colorectal Cancer",
    str_detect(str_to_lower(x), "pancre") ~ "Pancreatic Cancer",
    str_detect(str_to_lower(x), "hepato|liver|bile|gallbladder|cholangi") ~ "Hepatobiliary Cancer",
    str_detect(str_to_lower(x), "renal|kidney") ~ "Renal Cell Carcinoma",
    str_detect(str_to_lower(x), "bladder") ~ "Bladder Cancer",
    str_detect(str_to_lower(x), "prostate") ~ "Prostate Cancer",
    str_detect(str_to_lower(x), "breast") ~ "Breast Cancer",
    str_detect(str_to_lower(x), "ovarian|ovary") ~ "Ovarian Cancer",
    str_detect(str_to_lower(x), "endometr") ~ "Endometrial Cancer",
    str_detect(str_to_lower(x), "glioma|glio") ~ "Glioma",
    str_detect(str_to_lower(x), "melanoma") ~ "Melanoma",
    str_detect(str_to_lower(x), "head|neck|oral|pharyn|laryn") ~ "Head and Neck Cancer",
    str_detect(str_to_lower(x), "thyroid") ~ "Thyroid Cancer",
    str_detect(str_to_lower(x), "sarcoma|soft tissue") ~ "Soft Tissue Sarcoma",
    TRUE ~ x
  )
}

map_globocan_site <- function(label, icd_code = NA) {
  site <- str_squish(str_to_lower(as.character(label)))
  icd <- str_squish(str_to_upper(as.character(icd_code)))
  case_when(
    str_detect(site, "^all cancers|non-melanoma|other specified|unspecified") ~ NA_character_,
    str_detect(site, "non.?small|\\bnsclc\\b") ~ "Non-Small Cell Lung Cancer",
    str_detect(icd, "C33-34") | str_detect(site, "\\blung\\b|trachea|bronch") ~ "Non-Small Cell Lung Cancer",
    str_detect(icd, "^C15$|^C16$") | str_detect(site, "oesoph|esoph|stomach|gastric") ~ "Esophagogastric Cancer",
    str_detect(icd, "C18-C21") | str_detect(site, "colon|rectum|colorect") ~ "Colorectal Cancer",
    str_detect(icd, "^C25$") | str_detect(site, "pancre") ~ "Pancreatic Cancer",
    str_detect(icd, "^C22$|^C23$|^C24$") | str_detect(site, "liver|gallbladder|bile duct|cholangi") ~ "Hepatobiliary Cancer",
    str_detect(icd, "^C64$") | str_detect(site, "kidney|renal") ~ "Renal Cell Carcinoma",
    str_detect(icd, "^C67$") | str_detect(site, "bladder") ~ "Bladder Cancer",
    str_detect(icd, "^C61$") | str_detect(site, "prostate") ~ "Prostate Cancer",
    str_detect(icd, "^C50$") | str_detect(site, "breast") ~ "Breast Cancer",
    str_detect(icd, "^C56$") | str_detect(site, "ovary|ovarian") ~ "Ovarian Cancer",
    str_detect(icd, "^C54$") | str_detect(site, "corpus uteri|endometr") ~ "Endometrial Cancer",
    str_detect(icd, "C70-72") | str_detect(site, "brain|central nervous|cns|glioma") ~ "Glioma",
    str_detect(icd, "^C43$") | str_detect(site, "^melanoma|melanoma of skin") ~ "Melanoma",
    str_detect(icd, "C00-06|C07-08|C09-10|^C11$|C12-13|^C32$") |
      str_detect(site, "lip|oral|mouth|salivary|nasopharynx|oropharynx|hypopharynx|pharynx|larynx|head and neck") ~ "Head and Neck Cancer",
    str_detect(icd, "^C73$") | str_detect(site, "thyroid") ~ "Thyroid Cancer",
    str_detect(site, "soft tissue sarcoma") ~ "Soft Tissue Sarcoma",
    TRUE ~ NA_character_
  )
}

mapping_note <- function(source_site, cancer_type) {
  site <- str_to_lower(as.character(source_site))
  case_when(
    cancer_type == "Non-Small Cell Lung Cancer" & str_detect(site, "\\blung\\b|trachea|bronch") ~
      "GLOBOCAN lung/trachea/bronchus used as proxy; public site tables do not separate NSCLC from SCLC.",
    cancer_type == "Glioma" & str_detect(site, "brain|central nervous|cns") ~
      "GLOBOCAN brain/CNS used as proxy; public site tables do not separate glioma from non-glial CNS tumors.",
    cancer_type == "Renal Cell Carcinoma" & str_detect(site, "kidney|renal") ~
      "GLOBOCAN kidney used as proxy for renal cell carcinoma.",
    TRUE ~ NA_character_
  )
}

first_existing <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit) == 0) NA_character_ else hit[1]
}

read_delim_auto <- function(path) {
  if (str_detect(path, "\\.tsv$|\\.txt$")) {
    fread(path, sep = "\t", data.table = FALSE)
  } else {
    fread(path, data.table = FALSE)
  }
}

infer_age_group_from_path <- function(path) {
  p <- str_to_lower(basename(path))
  case_when(
    str_detect(p, "age[-_ ]*0[-_ ]*49|0-49") ~ "EO",
    str_detect(p, "age[-_ ]*50[-_ ]*85|50-85|50\\+") ~ "LO",
    TRUE ~ NA_character_
  )
}

age_lower <- function(x) {
  y <- str_to_lower(as.character(x))
  out <- suppressWarnings(parse_number(y))
  out[str_detect(y, "^all|total|unknown")] <- NA_real_
  out
}

poisson_rate_bound <- function(cases, population, bound = c("lower", "upper")) {
  bound <- match.arg(bound)
  mapply(function(x, pt) {
    if (is.na(x) || is.na(pt) || pt <= 0) return(NA_real_)
    ci <- poisson.test(x, T = pt)$conf.int * RATE_SCALE
    if (bound == "lower") ci[1] else ci[2]
  }, cases, population)
}

standardize_globocan_export <- function(path) {
  raw <- read_delim_auto(path) %>% clean_names()
  nms <- names(raw)
  cancer_col <- first_existing(nms, c("cancer_type", "genie_cancer_type", "tumor_type"))
  site_col <- first_existing(nms, c("site", "cancer", "label", "cancer_site", "gco_cancer_site", "primary_site"))
  icd_col <- first_existing(nms, c("icd_code", "icd", "icd10", "icd_10"))
  age_group_col <- first_existing(nms, c("age_group", "eo_lo", "early_late", "age_at_diagnosis_group"))
  age_col <- first_existing(nms, c("age", "age_group_label", "age_label", "age_recode", "age_group_name"))
  sex_col <- first_existing(nms, c("sex", "gender"))
  cases_col <- first_existing(nms, c("cases", "case_count", "number", "n", "incidence_cases", "value"))
  pop_col <- first_existing(nms, c("population", "pop", "person_years"))
  rate_col <- first_existing(nms, c("incidence_rate", "rate", "crude_rate", "age_specific_rate", "asr_world"))
  lower_col <- first_existing(nms, c("lower_ci", "ci_lower", "rate_lower_ci", "lci"))
  upper_col <- first_existing(nms, c("upper_ci", "ci_upper", "rate_upper_ci", "uci"))
  file_age_group <- infer_age_group_from_path(path)

  if ((is.na(cancer_col) && is.na(site_col)) || (is.na(age_group_col) && is.na(age_col) && is.na(file_age_group)) || is.na(cases_col)) {
    stop(
      "GLOBOCAN export must include cancer_type or site, age_group or age, and cases. ",
      "See scripts/21_seer_and_figure1/README_GLOBOCAN_export.md"
    )
  }

  x <- raw %>%
    mutate(
      cancer_type = if (!is.na(cancer_col)) {
        normalize_cancer_type(.data[[cancer_col]])
      } else {
        map_globocan_site(.data[[site_col]], if (!is.na(icd_col)) .data[[icd_col]] else NA)
      },
      source_site = if (!is.na(site_col)) as.character(.data[[site_col]]) else as.character(.data[[cancer_col]]),
      mapping_note = mapping_note(source_site, cancer_type),
      sex = if (!is.na(sex_col)) as.character(.data[[sex_col]]) else "Both sexes",
      cases = as.numeric(str_replace_all(as.character(.data[[cases_col]]), ",", "")),
      population = if (!is.na(pop_col)) as.numeric(str_replace_all(as.character(.data[[pop_col]]), ",", "")) else NA_real_,
      incidence_rate = if (!is.na(rate_col)) as.numeric(.data[[rate_col]]) else NA_real_,
      lower_ci = if (!is.na(lower_col)) as.numeric(.data[[lower_col]]) else NA_real_,
      upper_ci = if (!is.na(upper_col)) as.numeric(.data[[upper_col]]) else NA_real_
    )

  if (!is.na(file_age_group)) {
    x <- x %>% mutate(age_group = file_age_group)
  } else if (!is.na(age_group_col)) {
    x <- x %>%
      mutate(
        age_group_raw = as.character(.data[[age_group_col]]),
        age_num = age_lower(age_group_raw),
        age_group = case_when(
          str_detect(str_to_lower(age_group_raw), "^eo|<\\s*50|early") ~ "EO",
          str_detect(str_to_lower(age_group_raw), "^lo|>=\\s*50|50\\+|late") ~ "LO",
          !is.na(age_num) & age_num < 50 ~ "EO",
          !is.na(age_num) & age_num >= 50 ~ "LO",
          TRUE ~ age_group_raw
        )
      )
  } else {
    x <- x %>%
      mutate(
        age_num = age_lower(.data[[age_col]]),
        age_group = ifelse(age_num < 50, "EO", "LO")
      )
  }

  x %>%
    filter(cancer_type %in% cancer_types_16, age_group %in% c("EO", "LO")) %>%
    filter(!str_detect(str_to_lower(sex), "female") | cancer_type %in% c("Breast Cancer", "Ovarian Cancer", "Endometrial Cancer")) %>%
    filter(!str_detect(str_to_lower(sex), "male") | cancer_type %in% c("Prostate Cancer")) %>%
    group_by(cancer_type, age_group) %>%
    summarise(
      cases = sum(cases, na.rm = TRUE),
      population = if (all(is.na(population))) NA_real_ else sum(population, na.rm = TRUE),
      incidence_rate = if (all(is.na(incidence_rate))) NA_real_ else sum(incidence_rate, na.rm = TRUE),
      lower_ci = if (all(is.na(lower_ci))) NA_real_ else weighted.mean(lower_ci, cases, na.rm = TRUE),
      upper_ci = if (all(is.na(upper_ci))) NA_real_ else weighted.mean(upper_ci, cases, na.rm = TRUE),
      mapping_note = paste(sort(unique(na.omit(mapping_note))), collapse = "; "),
      .groups = "drop"
    ) %>%
    mutate(
      incidence_rate = ifelse(is.na(incidence_rate) & !is.na(population) & population > 0,
                              cases / population * RATE_SCALE, incidence_rate),
      lower_ci = ifelse(is.na(lower_ci) & !is.na(population) & population > 0,
                        poisson_rate_bound(cases, population, "lower"),
                        lower_ci),
      upper_ci = ifelse(is.na(upper_ci) & !is.na(population) & population > 0,
                        poisson_rate_bound(cases, population, "upper"),
                        upper_ci)
    )
}

find_globocan_files <- function() {
  files <- list.files(GLOBOCAN_DIR, pattern = "\\.(csv|tsv|txt)$", full.names = TRUE, ignore.case = TRUE)
  files <- files[!str_detect(basename(files), "expected_columns|template|readme")]
  files
}

save_plot <- function(plot, stem, width, height) {
  if (!isTRUE(getOption("legacy.figure.output", FALSE))) {
    message("Skipping legacy figure output for ", stem, "; use scripts/22_all_figures.R.")
    return(invisible(NULL))
  }
  ggsave(file.path(OUT_FIGS, paste0(stem, ".pdf")), plot, width = width, height = height)
  ggsave(file.path(OUT_FIGS, paste0(stem, ".png")), plot, width = width, height = height, dpi = 300)
}

theme_21 <- function(base_size = 9) {
  theme_classic(base_size = base_size) +
    theme(
      axis.title.y = element_blank(),
      legend.position = "top",
      legend.title = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold")
    )
}

# ---- GENIE summaries ----
clinical <- fread(file.path(PROCESSED_DIR, "clinical_with_tmb_classified.csv"), data.table = FALSE) %>%
  clean_names() %>%
  filter(cancer_type %in% cancer_types_16, sample_type_detailed == "Primary tumor") %>%
  mutate(
    cancer_type = factor(cancer_type, levels = cancer_types_16),
    age_group = factor(age_group, levels = c("EO", "LO")),
    sex = ifelse(is.na(sex), "Unknown", sex),
    primary_race = ifelse(is.na(primary_race) | primary_race == "Not Collected", "Unknown", primary_race)
  )

genie_prop <- clinical %>%
  filter(age_group %in% c("EO", "LO")) %>%
  group_by(cancer_type) %>%
  summarise(
    source = "GENIE",
    eo_n = n_distinct(sample_id[age_group == "EO"]),
    all_n = n_distinct(sample_id),
    eo_proportion = eo_n / all_n,
    label = sprintf("%.1f%% (%s/%s)", 100 * eo_proportion, comma(eo_n), comma(all_n)),
    .groups = "drop"
  )

genie_demo <- clinical %>%
  group_by(cancer_type) %>%
  summarise(samples = n_distinct(sample_id), .groups = "drop")

sex_comp <- clinical %>%
  count(cancer_type, sex, name = "n") %>%
  group_by(cancer_type) %>%
  mutate(prop = n / sum(n), variable = "Sex", level = sex) %>%
  ungroup()

race_comp <- clinical %>%
  count(cancer_type, primary_race, name = "n") %>%
  group_by(cancer_type) %>%
  mutate(prop = n / sum(n), variable = "Race", level = primary_race) %>%
  ungroup()

write.csv(genie_prop, file.path(OUT_TABLES, "21_genie_eo_proportion.csv"), row.names = FALSE)
write.csv(genie_demo, file.path(OUT_TABLES, "21_genie_sample_counts.csv"), row.names = FALSE)
write.csv(bind_rows(sex_comp, race_comp), file.path(OUT_TABLES, "21_genie_sex_race_composition.csv"), row.names = FALSE)

# ---- GLOBOCAN summaries, if exports are present ----
globocan_paths <- find_globocan_files()
globocan_incidence <- NULL
globocan_prop <- NULL

if (length(globocan_paths) > 0) {
  message("Reading GLOBOCAN exports: ", paste(basename(globocan_paths), collapse = ", "))
  globocan_incidence <- bind_rows(lapply(globocan_paths, standardize_globocan_export)) %>%
    group_by(cancer_type, age_group) %>%
    summarise(
      cases = sum(cases, na.rm = TRUE),
      population = if (all(is.na(population))) NA_real_ else sum(population, na.rm = TRUE),
      incidence_rate = if (all(is.na(incidence_rate))) NA_real_ else sum(incidence_rate, na.rm = TRUE),
      lower_ci = if (all(is.na(lower_ci))) NA_real_ else weighted.mean(lower_ci, cases, na.rm = TRUE),
      upper_ci = if (all(is.na(upper_ci))) NA_real_ else weighted.mean(upper_ci, cases, na.rm = TRUE),
      mapping_note = paste(sort(unique(na.omit(mapping_note))), collapse = "; "),
      .groups = "drop"
    ) %>%
    tidyr::complete(
      cancer_type = cancer_types_16,
      age_group = c("EO", "LO"),
      fill = list(cases = 0)
    ) %>%
    mutate(cancer_type = factor(cancer_type, levels = cancer_types_16))
  write.csv(globocan_incidence, file.path(OUT_TABLES, "21_globocan_incidence_eo_lo.csv"), row.names = FALSE)

  globocan_prop <- globocan_incidence %>%
    group_by(cancer_type) %>%
    summarise(
      source = "GLOBOCAN",
      eo_n = sum(cases[age_group == "EO"], na.rm = TRUE),
      all_n = sum(cases, na.rm = TRUE),
      eo_proportion = ifelse(all_n > 0, eo_n / all_n, NA_real_),
      label = sprintf("%.1f%% (%s/%s)", 100 * eo_proportion, comma(eo_n), comma(all_n)),
      .groups = "drop"
    )
  write.csv(globocan_prop, file.path(OUT_TABLES, "21_globocan_eo_proportion.csv"), row.names = FALSE)
} else {
  message("No GLOBOCAN export found in data/raw/globocan. GENIE-only panels will be generated.")
}

# ---- Shared cancer-type order ----
if (!is.null(globocan_incidence) && any(globocan_incidence$age_group == "EO")) {
  cancer_order <- globocan_incidence %>%
    filter(age_group == "EO") %>%
    arrange(incidence_rate) %>%
    pull(cancer_type)
} else {
  cancer_order <- genie_prop %>%
    arrange(eo_proportion) %>%
    pull(cancer_type)
}

# ---- Figure 1A: GLOBOCAN EO/LO incidence ----
if (!is.null(globocan_incidence)) {
  panel_a <- globocan_incidence %>%
    filter(!is.na(incidence_rate), incidence_rate > 0) %>%
    mutate(cancer_type = factor(cancer_type, levels = cancer_order)) %>%
    ggplot(aes(x = incidence_rate, y = cancer_type, color = age_group)) +
    geom_line(aes(group = cancer_type), color = "grey78", linewidth = 0.45) +
    geom_errorbarh(
      aes(xmin = lower_ci, xmax = upper_ci),
      height = 0.16, linewidth = 0.35, na.rm = TRUE
    ) +
    geom_point(size = 2.1) +
    scale_x_log10(labels = label_number(), breaks = c(0.1, 1, 10, 100, 1000)) +
    scale_color_manual(values = c(EO = "#2B8CBE", LO = "#D95F02")) +
    labs(
      title = "A. GLOBOCAN incidence by age group",
      x = "Incidence rate per 100,000 population"
    ) +
    theme_21()
  save_plot(panel_a, "21_figure1A_globocan_incidence", 7.2, 5.2)
}

# ---- Figure 1B: EO proportion in GLOBOCAN and GENIE ----
prop_plot_data <- bind_rows(globocan_prop, genie_prop) %>%
  mutate(
    cancer_type = factor(cancer_type, levels = cancer_order),
    source = factor(source, levels = c("GLOBOCAN", "GENIE"))
  )
write.csv(prop_plot_data, file.path(OUT_TABLES, "21_eo_proportion_globocan_genie.csv"), row.names = FALSE)

panel_b <- prop_plot_data %>%
  ggplot(aes(x = eo_proportion, y = cancer_type, color = source)) +
  geom_segment(aes(x = 0, xend = eo_proportion, yend = cancer_type), color = "grey82", linewidth = 0.45) +
  geom_point(size = 2.2, position = position_dodge(width = 0.45)) +
  geom_text(
    aes(label = percent(eo_proportion, accuracy = 0.1)),
    hjust = -0.15, size = 2.6, position = position_dodge(width = 0.45), show.legend = FALSE
  ) +
  scale_x_continuous(labels = percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.18))) +
  scale_color_manual(values = c(GLOBOCAN = "#4D4D4D", GENIE = "#1B9E77")) +
  labs(title = "B. Early-onset proportion", x = "EO proportion") +
  theme_21()
save_plot(panel_b, "21_figure1B_eo_proportion", 7.2, 5.2)

# ---- Figure 1C: GENIE samples, sex composition, and race composition ----
panel_c1 <- genie_demo %>%
  mutate(cancer_type = factor(cancer_type, levels = cancer_order)) %>%
  ggplot(aes(x = samples, y = cancer_type)) +
  geom_col(fill = "#5C6B73", width = 0.72) +
  geom_text(aes(label = comma(samples)), hjust = -0.1, size = 2.6) +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0, 0.18))) +
  labs(title = "C. GENIE sample count", x = "Primary tumor samples") +
  theme_21() +
  theme(legend.position = "none")

panel_c2 <- sex_comp %>%
  mutate(cancer_type = factor(cancer_type, levels = cancer_order)) %>%
  ggplot(aes(x = prop, y = cancer_type, fill = level)) +
  geom_col(width = 0.72) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(Female = "#E78AC3", Male = "#66C2A5", Unknown = "grey75")) +
  labs(title = "Sex", x = "Composition") +
  theme_21() +
  guides(fill = guide_legend(nrow = 1)) +
  theme(legend.position = "bottom")

panel_c3 <- race_comp %>%
  mutate(cancer_type = factor(cancer_type, levels = cancer_order)) %>%
  ggplot(aes(x = prop, y = cancer_type, fill = level)) +
  geom_col(width = 0.72) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(values = c(White = "#8DA0CB", Black = "#FC8D62", Asian = "#A6D854", Other = "#FFD92F", Unknown = "grey75")) +
  labs(title = "Race", x = "Composition") +
  theme_21() +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(legend.position = "bottom")

panel_c <- panel_c1 + panel_c2 + panel_c3 + plot_layout(widths = c(1.05, 1, 1.15))
save_plot(panel_c, "21_figure1C_genie_demographics", 11.5, 5.4)

if (exists("panel_a")) {
  figure1 <- (panel_a | panel_b) / panel_c + plot_layout(heights = c(1, 1.05))
  save_plot(figure1, "21_figure1_combined", 14, 10.5)
} else {
  figure1_genie_only <- panel_b / panel_c + plot_layout(heights = c(0.95, 1.05))
  save_plot(figure1_genie_only, "21_figure1_combined_genie_only", 12, 10)
}

message("Done. Outputs written to output/Tables and output/Figures with prefix 21_.")
