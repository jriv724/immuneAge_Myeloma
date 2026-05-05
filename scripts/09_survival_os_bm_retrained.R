#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(survival)
  library(survminer)
  library(broom)
  library(ggplot2)
})

PROJECT <- "/samurlab1/Joshua/marrow_clock_benchmark"

infile <- file.path(
  PROJECT,
  "results",
  "bm_retrained_cell_split_applied",
  "bm_retrained_sample_summary_all_celltypes.rds"
)

surv_file <- "/samurlab1/Joshua/scImAge/MMRF_CoMMpass_IA21_STAND_ALONE_SURVIVAL.tsv"

outdir  <- file.path(PROJECT, "results", "survival_os_bm_retrained")
plotdir <- file.path(PROJECT, "plots", "survival_os_bm_retrained")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# Load BM-retrained immune-age sample summary
# -----------------------------
sample_summary <- readRDS(infile)

print(dim(sample_summary))
print(colnames(sample_summary))
print(table(sample_summary$cell_type, useNA = "ifany"))

stopifnot("mean_bm_retrained_age" %in% colnames(sample_summary))

# -----------------------------
# Keep MMRF baseline-like / earliest samples
# -----------------------------
mmrf_immune <- sample_summary %>%
  filter(dataset == "MMRF_ImmuneAtlas") %>%
  mutate(
    mmrf_num = str_extract(sample, "^[0-9]{4}"),
    mmrf_id = paste0("MMRF_", mmrf_num),
    sample_time = suppressWarnings(as.numeric(str_extract(sample, "[0-9]+$")))
  ) %>%
  filter(!is.na(mmrf_num))

mmrf_immune_earliest <- mmrf_immune %>%
  group_by(mmrf_id, cell_type) %>%
  arrange(sample_time, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

# -----------------------------
# Wide immune-age table
# -----------------------------
immune_wide <- mmrf_immune_earliest %>%
  select(
    mmrf_id,
    cell_type,
    mean_bm_retrained_age,
    age_years,
    sample,
    stage_model,
    event_model
  ) %>%
  distinct(mmrf_id, cell_type, .keep_all = TRUE) %>%
  mutate(cell_type = paste0(cell_type, "_pred_age")) %>%
  pivot_wider(
    id_cols = mmrf_id,
    names_from = cell_type,
    values_from = mean_bm_retrained_age
  )

age_tbl <- mmrf_immune_earliest %>%
  group_by(mmrf_id) %>%
  summarise(
    age_years = median(age_years, na.rm = TRUE),
    .groups = "drop"
  )

immune_wide <- immune_wide %>%
  left_join(age_tbl, by = "mmrf_id")

# -----------------------------
# Load survival data
# -----------------------------
surv <- read_tsv(surv_file, show_col_types = FALSE) %>%
  mutate(mmrf_id = str_extract(PUBLIC_ID, "^MMRF_[0-9]{4}")) %>%
  filter(!is.na(mmrf_id)) %>%
  distinct(mmrf_id, .keep_all = TRUE)

survival_tbl <- surv %>%
  select(mmrf_id, ttcos, censos, ttcpfs, censpfs)

# -----------------------------
# Join
# -----------------------------
cox_df <- immune_wide %>%
  left_join(survival_tbl, by = "mmrf_id")

write_tsv(
  cox_df,
  file.path(outdir, "cox_input_patient_level_bm_retrained.tsv")
)

print(dim(cox_df))
print(colnames(cox_df))

# -----------------------------
# Z-scale predictors
# -----------------------------
pred_cols <- c(
  "B_pred_age",
  "CD4T_pred_age",
  "CD8T_pred_age",
  "MONO_pred_age",
  "NK_pred_age"
)

present_pred_cols <- intersect(pred_cols, colnames(cox_df))

cox_df <- cox_df %>%
  mutate(across(
    all_of(present_pred_cols),
    ~ as.numeric(scale(.x)),
    .names = "{.col}_z"
  ))

z_cols <- paste0(present_pred_cols, "_z")

# -----------------------------
# Single-cell-type Cox models adjusted for chronological age
# -----------------------------
single_results <- map_dfr(z_cols, function(z) {
  form <- as.formula(paste0("Surv(ttcos, censos) ~ age_years + ", z))
  
  df <- cox_df %>%
    select(ttcos, censos, age_years, all_of(z)) %>%
    filter(complete.cases(.))
  
  if (nrow(df) < 20 || length(unique(df$censos)) < 2) {
    return(tibble(
      predictor = z,
      n = nrow(df),
      term = NA_character_,
      estimate = NA_real_,
      conf.low = NA_real_,
      conf.high = NA_real_,
      p.value = NA_real_
    ))
  }
  
  fit <- coxph(form, data = df)
  
  broom::tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == z) %>%
    mutate(
      predictor = z,
      n = nrow(df),
      .before = 1
    )
})

write_tsv(
  single_results,
  file.path(outdir, "cox_os_single_celltype_age_adjusted.tsv")
)

print(single_results)

# -----------------------------
# Multi-cell-type Cox model adjusted for age
# -----------------------------
multi_df <- cox_df %>%
  select(ttcos, censos, age_years, all_of(z_cols)) %>%
  filter(complete.cases(.))

if (nrow(multi_df) >= 20 && length(unique(multi_df$censos)) >= 2) {
  multi_formula <- as.formula(
    paste0("Surv(ttcos, censos) ~ age_years + ", paste(z_cols, collapse = " + "))
  )
  
  cox_multi <- coxph(multi_formula, data = multi_df)
  
  multi_results <- broom::tidy(
    cox_multi,
    exponentiate = TRUE,
    conf.int = TRUE
  )
  
  write_tsv(
    multi_results,
    file.path(outdir, "cox_os_multicelltype_age_adjusted.tsv")
  )
  
  saveRDS(
    cox_multi,
    file.path(outdir, "cox_os_multicelltype_age_adjusted.rds")
  )
  
  print(summary(cox_multi))
  print(cox.zph(cox_multi))
} else {
  warning("Not enough complete cases for multi-cell-type Cox model.")
}

# -----------------------------
# Composite immune age
# -----------------------------
cox_df <- cox_df %>%
  mutate(
    immune_age_mean_z = rowMeans(across(all_of(z_cols)), na.rm = TRUE)
  )

composite_df <- cox_df %>%
  select(ttcos, censos, age_years, immune_age_mean_z) %>%
  filter(complete.cases(.))

if (nrow(composite_df) >= 20 && length(unique(composite_df$censos)) >= 2) {
  cox_composite <- coxph(
    Surv(ttcos, censos) ~ age_years + immune_age_mean_z,
    data = composite_df
  )
  
  composite_results <- broom::tidy(
    cox_composite,
    exponentiate = TRUE,
    conf.int = TRUE
  )
  
  write_tsv(
    composite_results,
    file.path(outdir, "cox_os_composite_immune_age_age_adjusted.tsv")
  )
  
  saveRDS(
    cox_composite,
    file.path(outdir, "cox_os_composite_immune_age_age_adjusted.rds")
  )
  
  print(summary(cox_composite))
}

saveRDS(
  cox_df,
  file.path(outdir, "cox_df_bm_retrained_with_zscores.rds")
)

# -----------------------------
# Forest plot for single models
# -----------------------------
plot_df <- single_results %>%
  filter(!is.na(estimate)) %>%
  mutate(
    predictor = str_replace(predictor, "_pred_age_z", ""),
    predictor = factor(predictor, levels = predictor[order(estimate)])
  )

p <- ggplot(plot_df, aes(x = predictor, y = estimate, ymin = conf.low, ymax = conf.high)) +
  geom_pointrange() +
  geom_hline(yintercept = 1, linetype = "dotted") +
  coord_flip() +
  labs(
    x = "Cell type BM-retrained immune age predictor",
    y = "OS hazard ratio per 1 SD increase",
    title = "Age-adjusted OS Cox models: BM-retrained immune age"
  ) +
  theme_classic(base_size = 14)

ggsave(
  file.path(plotdir, "cox_os_single_celltype_forest.pdf"),
  p,
  width = 7,
  height = 5
)

ggsave(
  file.path(plotdir, "cox_os_single_celltype_forest.png"),
  p,
  width = 7,
  height = 5,
  dpi = 300
)

print(p)

# -----------------------------
# KM plots for all cell types
# -----------------------------
km_predictors <- intersect(z_cols, colnames(cox_df))

for (z in km_predictors) {
  celltype <- str_replace(z, "_pred_age_z", "")
  
  km_df <- cox_df %>%
    select(ttcos, censos, all_of(z)) %>%
    filter(complete.cases(.)) %>%
    mutate(
      immune_age_group = ifelse(
        .data[[z]] > median(.data[[z]], na.rm = TRUE),
        paste0("High ", celltype, " immune age"),
        paste0("Low ", celltype, " immune age")
      ),
      immune_age_group = factor(
        immune_age_group,
        levels = c(
          paste0("Low ", celltype, " immune age"),
          paste0("High ", celltype, " immune age")
        )
      )
    )
  
  if (nrow(km_df) < 20 || length(unique(km_df$censos)) < 2) {
    warning("Skipping KM plot for ", celltype, ": insufficient complete cases/events.")
    next
  }
  
  fit <- survfit(
    Surv(ttcos, censos) ~ immune_age_group,
    data = km_df
  )
  
  p_km <- ggsurvplot(
    fit,
    data = km_df,
    risk.table = TRUE,
    conf.int = TRUE,
    pval = TRUE,
    palette = c("steelblue", "firebrick3"),
    xlab = "Days",
    ylab = "Overall survival probability",
    title = paste0(celltype, " BM-retrained immune age and OS"),
    legend.title = paste0(celltype, " immune age"),
    legend.labs = c("Low", "High")
  )
  
  pdf(
    file.path(plotdir, paste0("km_os_", celltype, "_high_vs_low_immune_age.pdf")),
    width = 7,
    height = 7
  )
  print(p_km)
  dev.off()
  
  png(
    file.path(plotdir, paste0("km_os_", celltype, "_high_vs_low_immune_age.png")),
    width = 2100,
    height = 2100,
    res = 300
  )
  print(p_km)
  dev.off()
  
  message("Saved KM plot for: ", celltype)
}

# -----------------------------
# KM plot for composite immune age
# -----------------------------
km_comp_df <- cox_df %>%
  select(ttcos, censos, immune_age_mean_z) %>%
  filter(complete.cases(.)) %>%
  mutate(
    immune_age_group = ifelse(
      immune_age_mean_z > median(immune_age_mean_z, na.rm = TRUE),
      "High composite immune age",
      "Low composite immune age"
    ),
    immune_age_group = factor(
      immune_age_group,
      levels = c("Low composite immune age", "High composite immune age")
    )
  )

if (nrow(km_comp_df) >= 20 && length(unique(km_comp_df$censos)) >= 2) {
  fit_comp <- survfit(
    Surv(ttcos, censos) ~ immune_age_group,
    data = km_comp_df
  )
  
  p_comp <- ggsurvplot(
    fit_comp,
    data = km_comp_df,
    risk.table = TRUE,
    conf.int = TRUE,
    pval = TRUE,
    palette = c("steelblue", "firebrick3"),
    xlab = "Days",
    ylab = "Overall survival probability",
    title = "Composite BM-retrained immune age and OS",
    legend.title = "Composite immune age",
    legend.labs = c("Low", "High")
  )
  
  pdf(
    file.path(plotdir, "km_os_composite_high_vs_low_immune_age.pdf"),
    width = 7,
    height = 7
  )
  print(p_comp)
  dev.off()
  
  png(
    file.path(plotdir, "km_os_composite_high_vs_low_immune_age.png"),
    width = 2100,
    height = 2100,
    res = 300
  )
  print(p_comp)
  dev.off()
}

message("Done.")
message("Saved survival results to: ", outdir)
message("Saved survival plots to: ", plotdir)




# -----------------------------
# KM plots: individual BM-retrained immune ages
# -----------------------------
km_predictors <- c(
  "B_pred_age_z",
  "CD4T_pred_age_z",
  "CD8T_pred_age_z",
  "MONO_pred_age_z",
  "NK_pred_age_z"
)

km_predictors <- intersect(km_predictors, colnames(cox_df))

for (z in km_predictors) {
  celltype <- stringr::str_replace(z, "_pred_age_z", "")
  
  km_df <- cox_df %>%
    dplyr::select(ttcos, censos, all_of(z)) %>%
    dplyr::filter(complete.cases(.)) %>%
    dplyr::mutate(
      immune_age_group = ifelse(
        .data[[z]] > median(.data[[z]], na.rm = TRUE),
        paste0("High ", celltype, " BM immune age"),
        paste0("Low ", celltype, " BM immune age")
      ),
      immune_age_group = factor(
        immune_age_group,
        levels = c(
          paste0("Low ", celltype, " BM immune age"),
          paste0("High ", celltype, " BM immune age")
        )
      )
    )
  
  fit <- survival::survfit(
    survival::Surv(ttcos, censos) ~ immune_age_group,
    data = km_df
  )
  
  p_km <- survminer::ggsurvplot(
    fit,
    data = km_df,
    risk.table = TRUE,
    conf.int = TRUE,
    pval = TRUE,
    palette = c("steelblue", "firebrick3"),
    xlab = "Days",
    ylab = "Overall survival probability",
    title = paste0(celltype, " BM-retrained immune age and OS"),
    legend.title = paste0(celltype, " immune age"),
    legend.labs = c("Low", "High")
  )
  
  pdf(
    file.path(plotdir, paste0("km_os_", celltype, "_bm_retrained_high_vs_low.pdf")),
    width = 7,
    height = 7
  )
  print(p_km)
  dev.off()
  
  png(
    file.path(plotdir, paste0("km_os_", celltype, "_bm_retrained_high_vs_low.png")),
    width = 2100,
    height = 2100,
    res = 300
  )
  print(p_km)
  dev.off()
  
  message("Saved KM plot for: ", celltype)
}



