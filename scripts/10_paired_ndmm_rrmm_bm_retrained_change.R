#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(purrr)
  library(broom)
})

PROJECT <- "/samurlab1/Joshua/marrow_clock_benchmark"

infile <- file.path(
  PROJECT,
  "results",
  "bm_retrained_cell_split_applied",
  "bm_retrained_sample_summary_all_celltypes.rds"
)

outdir <- file.path(PROJECT, "results", "paired_ndmm_rrmm_bm_retrained")
plotdir <- file.path(PROJECT, "plots", "paired_ndmm_rrmm_bm_retrained")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# Load BM-retrained sample summary
# -----------------------------
df <- readRDS(infile)

stopifnot(all(c(
  "sample",
  "cell_type",
  "stage_model",
  "mean_bm_retrained_age"
) %in% colnames(df)))

# -----------------------------
# Derive patient ID from first 4 digits
# -----------------------------
df2 <- df %>%
  mutate(
    patient_id = str_extract(sample, "^[0-9]{4}")
  ) %>%
  filter(
    !is.na(patient_id),
    stage_model %in% c("NDMM", "RRMM"),
    !is.na(mean_bm_retrained_age)
  )

# -----------------------------
# Keep only patients with both NDMM and RRMM
# -----------------------------
paired_patients <- df2 %>%
  distinct(patient_id, stage_model) %>%
  count(patient_id) %>%
  filter(n == 2) %>%
  pull(patient_id)

message("Paired NDMM/RRMM patients found: ", length(paired_patients))

paired_df <- df2 %>%
  filter(patient_id %in% paired_patients)

write_tsv(
  paired_df,
  file.path(outdir, "paired_ndmm_rrmm_long_input.tsv")
)

# -----------------------------
# If multiple NDMM/RRMM samples per patient/cell type,
# average within patient x stage x cell type
# -----------------------------
paired_avg <- paired_df %>%
  group_by(patient_id, cell_type, stage_model) %>%
  summarise(
    mean_bm_retrained_age = mean(mean_bm_retrained_age, na.rm = TRUE),
    n_samples = n_distinct(sample),
    samples = paste(unique(sample), collapse = ";"),
    .groups = "drop"
  )

# -----------------------------
# Wide paired table and delta
# -----------------------------
paired_wide <- paired_avg %>%
  pivot_wider(
    id_cols = c(patient_id, cell_type),
    names_from = stage_model,
    values_from = c(mean_bm_retrained_age, n_samples, samples)
  ) %>%
  filter(
    !is.na(mean_bm_retrained_age_NDMM),
    !is.na(mean_bm_retrained_age_RRMM)
  ) %>%
  mutate(
    delta_RRMM_minus_NDMM =
      mean_bm_retrained_age_RRMM - mean_bm_retrained_age_NDMM
  )

write_tsv(
  paired_wide,
  file.path(outdir, "paired_ndmm_rrmm_delta_by_patient_celltype.tsv")
)

# -----------------------------
# Paired Wilcoxon / t-test by cell type
# -----------------------------
stats_tbl <- paired_wide %>%
  group_by(cell_type) %>%
  summarise(
    n_pairs = n(),
    mean_delta = mean(delta_RRMM_minus_NDMM, na.rm = TRUE),
    median_delta = median(delta_RRMM_minus_NDMM, na.rm = TRUE),
    sd_delta = sd(delta_RRMM_minus_NDMM, na.rm = TRUE),
    wilcox_p = ifelse(
      n_pairs >= 3,
      wilcox.test(
        mean_bm_retrained_age_RRMM,
        mean_bm_retrained_age_NDMM,
        paired = TRUE
      )$p.value,
      NA_real_
    ),
    paired_t_p = ifelse(
      n_pairs >= 3,
      t.test(
        mean_bm_retrained_age_RRMM,
        mean_bm_retrained_age_NDMM,
        paired = TRUE
      )$p.value,
      NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    wilcox_p_adj_BH = p.adjust(wilcox_p, method = "BH"),
    paired_t_p_adj_BH = p.adjust(paired_t_p, method = "BH")
  )

write_tsv(
  stats_tbl,
  file.path(outdir, "paired_ndmm_rrmm_delta_stats_by_celltype.tsv")
)

print(stats_tbl)

# -----------------------------
# Paired slope plot
# -----------------------------
plot_long <- paired_wide %>%
  select(
    patient_id,
    cell_type,
    NDMM = mean_bm_retrained_age_NDMM,
    RRMM = mean_bm_retrained_age_RRMM
  ) %>%
  pivot_longer(
    cols = c(NDMM, RRMM),
    names_to = "stage_model",
    values_to = "mean_bm_retrained_age"
  ) %>%
  mutate(
    stage_model = factor(stage_model, levels = c("NDMM", "RRMM"))
  )

p_slope <- ggplot(
  plot_long,
  aes(x = stage_model, y = mean_bm_retrained_age, group = patient_id)
) +
  geom_line(alpha = 0.35) +
  geom_point(size = 1.8, alpha = 0.8) +
  facet_wrap(~cell_type, scales = "free_y") +
  labs(
    x = NULL,
    y = "BM-retrained immune age",
    title = "Paired BM-retrained immune age shift: NDMM to RRMM"
  ) +
  theme_classic(base_size = 14)

ggsave(
  file.path(plotdir, "paired_ndmm_rrmm_slopeplot_by_celltype.pdf"),
  p_slope,
  width = 10,
  height = 6
)

ggsave(
  file.path(plotdir, "paired_ndmm_rrmm_slopeplot_by_celltype.png"),
  p_slope,
  width = 10,
  height = 6,
  dpi = 300
)

# -----------------------------
# Delta boxplot
# -----------------------------
p_delta <- ggplot(
  paired_wide,
  aes(x = cell_type, y = delta_RRMM_minus_NDMM)
) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.7, size = 1.8) +
  labs(
    x = "Cell type",
    y = "Delta immune age: RRMM - NDMM",
    title = "Within-patient immune-age change from NDMM to RRMM"
  ) +
  theme_classic(base_size = 14)

ggsave(
  file.path(plotdir, "paired_ndmm_rrmm_delta_boxplot_by_celltype.pdf"),
  p_delta,
  width = 8,
  height = 5
)

ggsave(
  file.path(plotdir, "paired_ndmm_rrmm_delta_boxplot_by_celltype.png"),
  p_delta,
  width = 8,
  height = 5,
  dpi = 300
)

# -----------------------------
# Heatmap: patients x cell types
# -----------------------------
heat_df <- paired_wide %>%
  mutate(
    patient_id = factor(patient_id),
    cell_type = factor(cell_type)
  )

p_heat <- ggplot(
  heat_df,
  aes(x = cell_type, y = patient_id, fill = delta_RRMM_minus_NDMM)
) +
  geom_tile() +
  labs(
    x = "Cell type",
    y = "Patient",
    fill = "RRMM - NDMM",
    title = "Patient-level BM-retrained immune-age change"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )

ggsave(
  file.path(plotdir, "paired_ndmm_rrmm_delta_heatmap.pdf"),
  p_heat,
  width = 7,
  height = 10
)

ggsave(
  file.path(plotdir, "paired_ndmm_rrmm_delta_heatmap.png"),
  p_heat,
  width = 7,
  height = 10,
  dpi = 300
)

message("Done.")
message("Saved paired results to: ", outdir)
message("Saved paired plots to: ", plotdir)