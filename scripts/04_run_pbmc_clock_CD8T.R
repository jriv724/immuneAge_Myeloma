#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(ggplot2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(scImmuAging)
  library(glmnet)
  library(progress)
})

set.seed(123)

PROJECT <- "/samurlab1/Joshua/marrow_clock_benchmark"

rds_in <- file.path(PROJECT, "objects", "bonemarrow_2p7M_model_Wmeta.rds")
outdir <- file.path(PROJECT, "results", "pbmc_scimmuneage_CD8T")
plotdir <- file.path(PROJECT, "plots", "pbmc_scimmuneage_CD8T")
logdir <- file.path(PROJECT, "logs")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)
dir.create(logdir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# Load official CIIM/scImmuAging CD8T model + features
# -----------------------------
model_set <- readRDS(
  system.file("data", "all_model.RDS", package = "scImmuAging")
)

feature_set <- readRDS(
  system.file("data", "all_model_inputfeatures.RDS", package = "scImmuAging")
)

class_tag <- "CD8T"
model <- model_set[[class_tag]]

if (is.null(model)) stop("CD8T model not found in all_model.RDS")
if (!class_tag %in% names(feature_set)) stop("CD8T not found in feature_set.")

message("Using official CIIM/scImmuAging model: ", class_tag)
message("Project dir: ", PROJECT)

# -----------------------------
# Load Seurat object
# -----------------------------
seu <- readRDS(rds_in)
DefaultAssay(seu) <- "RNA"

message("Loaded Seurat object:")
print(seu)

# -----------------------------
# Collapse preserved cell types for CD8T
# -----------------------------
if (!"preserved" %in% colnames(seu@meta.data)) {
  stop("Missing metadata column: preserved")
}

message("Candidate preserved labels containing CD8/GZMK/GZMB/MAIT/cytotoxic/effector/exhaust:")
print(sort(unique(
  as.character(seu$preserved)[
    grepl(
      "CD8|GZMK|GZMB|MAIT|cytotoxic|effector|exhaust",
      as.character(seu$preserved),
      ignore.case = TRUE
    )
  ]
)))

cd8_preserved <- c(
  "Naive CD8 T cell",
  "Memory CD8 T cell",
  "GZMK CD8 T cell",
  "GZMB CD8 T cell",
  "Effector CD8 T cell",
  "Cytotoxic CD8 T cell",
  "Activated CD8 T cell",
  "Exhausted CD8 T cell",
  "Tcm CD8 T cell",
  "Tem CD8 T cell",
  "TEMRA CD8 T cell",
  "MAIT cell"
)

cd8_preserved_present <- intersect(cd8_preserved, unique(as.character(seu$preserved)))

message("CD8 preserved labels included:")
print(cd8_preserved_present)

seu$celltype_collapsed <- NA_character_
seu$celltype_collapsed[as.character(seu$preserved) %in% cd8_preserved_present] <- "CD8T"
seu$celltype_collapsed <- factor(seu$celltype_collapsed)

message("Preserved labels captured as CD8T:")
print(table(seu$preserved[seu$celltype_collapsed == "CD8T"], useNA = "ifany"))

message("Celltype collapsed table:")
print(table(seu$celltype_collapsed, useNA = "ifany"))

# -----------------------------
# Normalize
# -----------------------------
seu <- NormalizeData(
  seu,
  normalization.method = "LogNormalize",
  scale.factor = 1e4,
  verbose = TRUE
)

E_raw <- GetAssayData(seu, layer = "data")

# -----------------------------
# SYMBOL/ALIAS -> ENSG helpers
# -----------------------------
map_symbol_to_ensg <- function(symbols) {
  symbols <- unique(as.character(symbols))
  
  df_sym <- AnnotationDbi::select(
    org.Hs.eg.db,
    keys = symbols,
    keytype = "SYMBOL",
    columns = "ENSEMBL"
  )
  
  df_sym <- df_sym[!is.na(df_sym$ENSEMBL), , drop = FALSE]
  df_sym <- df_sym[!duplicated(df_sym$SYMBOL), , drop = FALSE]
  map_sym <- setNames(df_sym$ENSEMBL, df_sym$SYMBOL)
  
  unresolved <- setdiff(symbols, names(map_sym))
  
  if (length(unresolved) > 0) {
    df_alias <- AnnotationDbi::select(
      org.Hs.eg.db,
      keys = unresolved,
      keytype = "ALIAS",
      columns = c("SYMBOL", "ENSEMBL")
    )
    
    df_alias <- df_alias[!is.na(df_alias$ENSEMBL), , drop = FALSE]
    
    if (nrow(df_alias) > 0) {
      df_alias <- df_alias[!duplicated(df_alias$ALIAS), , drop = FALSE]
      map_alias <- setNames(df_alias$ENSEMBL, df_alias$ALIAS)
      map_all <- c(map_sym, map_alias[setdiff(names(map_alias), names(map_sym))])
    } else {
      map_all <- map_sym
    }
  } else {
    map_all <- map_sym
  }
  
  map_all
}

rowsum_sparse_by_group <- function(mat, group_ids) {
  stopifnot(length(group_ids) == nrow(mat))
  
  lv <- unique(group_ids)
  gidx <- match(group_ids, lv)
  sm <- summary(as(mat, "TsparseMatrix"))
  
  out <- sparseMatrix(
    i = gidx[sm$i],
    j = sm$j,
    x = sm$x,
    dims = c(length(lv), ncol(mat)),
    dimnames = list(lv, colnames(mat))
  )
  
  as(out, "dgCMatrix")
}

rowsum_any <- function(mat, group_ids) {
  if (inherits(mat, "sparseMatrix")) {
    rowsum_sparse_by_group(mat, group_ids)
  } else {
    dense <- rowsum(
      as.matrix(mat),
      group = factor(group_ids, levels = unique(group_ids)),
      reorder = FALSE
    )
    as(as.matrix(dense), "dgCMatrix")
  }
}

# -----------------------------
# Convert feature names to ENSG
# -----------------------------
rn <- rownames(E_raw)
rn_novers <- sub("\\.\\d+$", "", rn)
looks_ensg <- mean(grepl("^ENSG\\d+", rn_novers)) > 0.5

if (looks_ensg) {
  ensg_ids <- rn_novers
  E_ensg <- rowsum_any(E_raw, group_ids = ensg_ids)
  rownames(E_ensg) <- unique(ensg_ids)
  message("Detected Ensembl IDs.")
} else {
  map <- map_symbol_to_ensg(rn)
  ensg_ids <- ifelse(rn %in% names(map), unname(map[rn]), rn)
  E_ensg <- rowsum_any(E_raw, group_ids = ensg_ids)
  rownames(E_ensg) <- unique(ensg_ids)
  message("Mapped SYMBOL/ALIAS to Ensembl.")
}

E <- E_ensg[grepl("^ENSG", rownames(E_ensg)), , drop = FALSE]

# -----------------------------
# CD8T input
# -----------------------------
marker_full <- as.character(feature_set[[class_tag]])
genes_needed <- intersect(rownames(E), marker_full)
cells_idx <- which(seu$celltype_collapsed == class_tag)

message("CD8T cells: ", length(cells_idx))
message("Overlapping feature-set genes: ", length(genes_needed))

if (!length(cells_idx)) stop("No CD8T cells found.")
if (!length(genes_needed)) stop("No overlapping CD8T model genes found.")

expr_mat <- as.matrix(E[genes_needed, cells_idx, drop = FALSE])
storage.mode(expr_mat) <- "double"

df <- as.data.frame(t(expr_mat))

df$sample <- seu$sample[cells_idx]
df$dataset <- seu$dataset[cells_idx]
df$stage_model <- seu$stage_model[cells_idx]
df$event_model <- seu$event_model[cells_idx]
df$age_years <- seu$age_years[cells_idx]
df$cell_type <- class_tag

gene_cols <- setdiff(
  colnames(df),
  c("sample", "dataset", "stage_model", "event_model", "age_years", "cell_type")
)

# -----------------------------
# Pseudocell helper
# -----------------------------
pseudocell <- function(input, gene_cols, size = 15, n = 100, replace = "dynamic") {
  input_num <- input[, gene_cols, drop = FALSE]
  
  if (replace == "dynamic") {
    replace <- nrow(input_num) <= size
  }
  
  out <- matrix(
    NA_real_,
    nrow = n,
    ncol = length(gene_cols),
    dimnames = list(NULL, gene_cols)
  )
  
  for (i in seq_len(n)) {
    rows <- sample(seq_len(nrow(input_num)), size = size, replace = replace)
    out[i, ] <- colMeans(input_num[rows, , drop = FALSE], na.rm = TRUE)
  }
  
  as_tibble(out)
}

# -----------------------------
# Build pseudocells by sample/state
# -----------------------------
message("Building pseudocells...")

preprocessed <- df %>%
  group_by(sample, dataset, stage_model, event_model, age_years, cell_type) %>%
  nest() %>%
  ungroup()

message("Number of sample/state groups: ", nrow(preprocessed))

pb_groups <- progress_bar$new(
  format = "  pseudocells [:bar] :current/:total :percent eta: :eta",
  total = nrow(preprocessed),
  clear = FALSE,
  width = 80
)

preprocessed$pseudocells <- map(
  preprocessed$data,
  function(x) {
    pb_groups$tick()
    pseudocell(x, gene_cols = gene_cols)
  }
)

preprocessed <- preprocessed %>%
  dplyr::select(-data) %>%
  unnest(pseudocells)

# -----------------------------
# Pad/order features to official CIIM CD8T model
# -----------------------------
model_features <- rownames(model$glmnet.fit$beta)

expr_cols <- setdiff(
  colnames(preprocessed),
  c("sample", "dataset", "stage_model", "event_model", "age_years", "cell_type")
)

present_genes <- intersect(model_features, expr_cols)
missing_genes <- setdiff(model_features, expr_cols)

message("Model features: ", length(model_features))
message("Present genes: ", length(present_genes))
message("Missing genes padded as 0: ", length(missing_genes))

X_present <- as.matrix(preprocessed[, present_genes, drop = FALSE])

if (length(missing_genes) > 0) {
  X_missing <- matrix(
    0,
    nrow = nrow(preprocessed),
    ncol = length(missing_genes),
    dimnames = list(NULL, missing_genes)
  )
  X_full <- cbind(X_present, X_missing)
} else {
  X_full <- X_present
}

X_full <- X_full[, model_features, drop = FALSE]
stopifnot(identical(colnames(X_full), model_features))

# -----------------------------
# Predict using official CIIM CD8T model
# -----------------------------
message("Predicting official CIIM PBMC CD8T immune age...")

pred <- as.numeric(predict(
  model,
  newx = X_full,
  s = "lambda.min"
))

preprocessed$pred_pbmc_cd8t_age <- pred
preprocessed$n_model_features <- length(model_features)
preprocessed$n_present_features <- length(present_genes)
preprocessed$n_missing_features <- length(missing_genes)

# -----------------------------
# Sample summary
# -----------------------------
sample_summary <- preprocessed %>%
  group_by(sample, dataset, stage_model, event_model, cell_type) %>%
  summarise(
    n_pseudocells = dplyr::n(),
    mean_pbmc_cd8t_age = mean(pred_pbmc_cd8t_age, na.rm = TRUE),
    sd_pbmc_cd8t_age = sd(pred_pbmc_cd8t_age, na.rm = TRUE),
    age_years = median(age_years, na.rm = TRUE),
    n_model_features = dplyr::first(n_model_features),
    n_present_features = dplyr::first(n_present_features),
    n_missing_features = dplyr::first(n_missing_features),
    .groups = "drop"
  )
# -----------------------------
# Save outputs
# -----------------------------
write.table(
  preprocessed,
  file = file.path(outdir, "pbmc_cd8t_pseudocell_predictions.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  sample_summary,
  file = file.path(outdir, "pbmc_cd8t_sample_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(
  sample_summary,
  file = file.path(outdir, "pbmc_cd8t_sample_summary.rds")
)

# -----------------------------
# Plot
# -----------------------------
df_plot <- sample_summary %>%
  filter(!is.na(age_years), age_years > 20)

p <- ggplot(df_plot, aes(x = age_years, y = mean_pbmc_cd8t_age)) +
  geom_point(aes(size = n_pseudocells), alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, colour = "firebrick3") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", alpha = 0.6) +
  labs(
    x = "Chronological age",
    y = "Official CIIM PBMC CD8T predicted immune age",
    title = "Official CIIM/scImmuAging CD8T model on marrow benchmark"
  ) +
  theme_classic(base_size = 14)

ggsave(file.path(plotdir, "official_ciim_pbmc_cd8t_age_vs_chrono.pdf"), p, width = 7, height = 5)
ggsave(file.path(plotdir, "official_ciim_pbmc_cd8t_age_vs_chrono.png"), p, width = 7, height = 5, dpi = 300)

print(p)

# -----------------------------
# Extra plots: dataset-colored scatter + violin by dataset/stage
# -----------------------------
df_plot <- sample_summary %>%
  filter(!is.na(age_years), age_years > 20)

p_dataset <- ggplot(
  df_plot,
  aes(x = age_years, y = mean_pbmc_cd8t_age, color = dataset)
) +
  geom_point(aes(size = n_pseudocells), alpha = 0.75) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", alpha = 0.6) +
  scale_size_continuous(name = "Pseudocells") +
  labs(
    x = "Chronological age",
    y = "Official CIIM PBMC CD8T predicted immune age",
    color = "Dataset",
    title = "CD8T immune age vs chronological age by dataset"
  ) +
  theme_classic(base_size = 14)

ggsave(
  file.path(plotdir, "official_ciim_pbmc_cd8t_age_vs_chrono_by_dataset.pdf"),
  p_dataset,
  width = 9,
  height = 6
)

ggsave(
  file.path(plotdir, "official_ciim_pbmc_cd8t_age_vs_chrono_by_dataset.png"),
  p_dataset,
  width = 9,
  height = 6,
  dpi = 300
)

print(p_dataset)


# Violin: mean immune age by stage_model
p_violin_stage <- ggplot(
  sample_summary,
  aes(x = stage_model, y = mean_pbmc_cd8t_age, fill = stage_model)
) +
  geom_violin(trim = FALSE, alpha = 0.75) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 1.8, alpha = 0.65) +
  labs(
    x = "Disease stage",
    y = "Mean official CIIM PBMC CD8T immune age",
    title = "Mean CD8T immune age by disease stage"
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

ggsave(
  file.path(plotdir, "official_ciim_pbmc_cd8t_violin_by_stage.pdf"),
  p_violin_stage,
  width = 7,
  height = 5
)

ggsave(
  file.path(plotdir, "official_ciim_pbmc_cd8t_violin_by_stage.png"),
  p_violin_stage,
  width = 7,
  height = 5,
  dpi = 300
)

print(p_violin_stage)


# Violin: mean immune age by dataset
p_violin_dataset <- ggplot(
  sample_summary,
  aes(x = dataset, y = mean_pbmc_cd8t_age, fill = dataset)
) +
  geom_violin(trim = FALSE, alpha = 0.75) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.12, size = 1.4, alpha = 0.55) +
  labs(
    x = "Dataset",
    y = "Mean official CIIM PBMC CD8T immune age",
    title = "Mean CD8T immune age by dataset"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  file.path(plotdir, "official_ciim_pbmc_cd8t_violin_by_dataset.pdf"),
  p_violin_dataset,
  width = 10,
  height = 5.5
)

ggsave(
  file.path(plotdir, "official_ciim_pbmc_cd8t_violin_by_dataset.png"),
  p_violin_dataset,
  width = 10,
  height = 5.5,
  dpi = 300
)

print(p_violin_dataset)


stage_order <- c("NBM", "MGUS", "SMM", "NDMM", "RRMM")

sample_summary_stage <- sample_summary %>%
  filter(stage_model %in% stage_order) %>%
  mutate(stage_model = factor(stage_model, levels = stage_order))

p_violin_stage <- ggplot(
  sample_summary_stage,
  aes(x = stage_model, y = mean_pbmc_cd8t_age, fill = stage_model)
) +
  geom_violin(trim = FALSE, alpha = 0.3) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 1) +
  geom_jitter(width = 0.12, size = 1.8, alpha = 0.3) +
  labs(
    x = "Disease stage",
    y = "Mean official CIIM PBMC CD8T immune age",
    title = "Mean CD8T immune age by disease stage"
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

ggsave(
  file.path(plotdir, "official_ciim_pbmc_cd8t_violin_by_stage_ordered.pdf"),
  p_violin_stage,
  width = 7,
  height = 5
)

ggsave(
  file.path(plotdir, "official_ciim_pbmc_cd8t_violin_by_stage_ordered.png"),
  p_violin_stage,
  width = 7,
  height = 5,
  dpi = 300
)

print(p_violin_stage)


library(rstatix)

# -----------------------------
# Boxplot by stage
# -----------------------------
p_box_stage <- ggplot(
  sample_summary_stage,
  aes(x = stage_model, y = mean_pbmc_cd8t_age, fill = stage_model)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.55) +
  geom_jitter(width = 0.12, size = 1.8, alpha = 0.55) +
  labs(
    x = "Disease stage",
    y = "Mean official CIIM PBMC CD8T immune age",
    title = "Mean CD8T immune age by disease stage"
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")

ggsave(file.path(plotdir, "official_ciim_pbmc_cd8t_boxplot_by_stage.pdf"),
       p_box_stage, width = 7, height = 5)

ggsave(file.path(plotdir, "official_ciim_pbmc_cd8t_boxplot_by_stage.png"),
       p_box_stage, width = 7, height = 5, dpi = 300)

print(p_box_stage)


# -----------------------------
# Stats: Kruskal-Wallis + pairwise Wilcoxon
# -----------------------------
kw_stage <- sample_summary_stage %>%
  kruskal_test(mean_pbmc_cd8t_age ~ stage_model)

pairwise_stage <- sample_summary_stage %>%
  pairwise_wilcox_test(
    mean_pbmc_cd8t_age ~ stage_model,
    p.adjust.method = "BH"
  )

write.table(
  kw_stage,
  file = file.path(outdir, "stats_kruskal_stage_mean_pbmc_cd8t_age.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  pairwise_stage,
  file = file.path(outdir, "stats_pairwise_wilcox_stage_mean_pbmc_cd8t_age.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(kw_stage)
print(pairwise_stage)

message("Done.")
message("Saved results to: ", outdir)
message("Saved plots to: ", plotdir)

