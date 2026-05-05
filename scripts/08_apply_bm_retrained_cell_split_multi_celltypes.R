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
modeldir <- file.path(PROJECT, "models", "bm_retrained_cell_split")
outdir <- file.path(PROJECT, "results", "bm_retrained_cell_split_applied")
plotdir <- file.path(PROJECT, "plots", "bm_retrained_cell_split_applied")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)

feature_set <- readRDS(
  system.file("data", "all_model_inputfeatures.RDS", package = "scImmuAging")
)

celltype_map <- list(
  CD4T = c("Naive CD4 T cell", "Memory CD4 T cell", "Treg cell"),
  CD8T = c("Naive CD8 T cell", "GZMK CD8 T cell", "GZMB CD8 T cell", "MAIT cell"),
  MONO = c("CD16 monocyte", "MHCII high CD14 monocyte", "MHCII low CD14 monocyte"),
  NK   = c("CD16 NK cell", "CD56 NK cell", "Tissue-resident NK cell", "ILC"),
  B    = c("Naive B cell", "Memory B cell")
)

classes <- intersect(names(celltype_map), names(feature_set))
message("Applying BM-retrained clocks for: ", paste(classes, collapse = ", "))

# -----------------------------
# Load Seurat object
# -----------------------------
seu <- readRDS(rds_in)
DefaultAssay(seu) <- "RNA"

seu$celltype_collapsed <- NA_character_
for (ct in names(celltype_map)) {
  seu$celltype_collapsed[as.character(seu$preserved) %in% celltype_map[[ct]]] <- ct
}
seu$celltype_collapsed <- factor(seu$celltype_collapsed)

print(table(seu$celltype_collapsed, useNA = "ifany"))

# -----------------------------
# Normalize
# -----------------------------
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = TRUE)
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
# Helpers
# -----------------------------
pseudocell <- function(input, gene_cols, size = 15, n = 100, replace = "dynamic") {
  gc <- intersect(gene_cols, colnames(input))
  if (!length(gc)) stop("No gene columns found.")
  
  input_num <- input[, gc, drop = FALSE]
  input_num <- as.data.frame(lapply(input_num, function(x) {
    x <- as.numeric(as.character(x))
    x[!is.finite(x)] <- 0
    x
  }))
  
  if (replace == "dynamic") replace <- nrow(input_num) <= size
  
  out <- matrix(NA_real_, nrow = n, ncol = length(gc), dimnames = list(NULL, gc))
  
  for (i in seq_len(n)) {
    rows <- sample(seq_len(nrow(input_num)), size = size, replace = replace)
    out[i, ] <- colMeans(input_num[rows, , drop = FALSE], na.rm = TRUE)
  }
  
  tibble::as_tibble(out)
}

predict_bm_ref <- function(ref, df) {
  gene_cols <- ref$gene_cols
  
  X <- as.matrix(df[, gene_cols, drop = FALSE])
  X[!is.finite(X)] <- 0
  
  Xs <- scale(X, center = ref$x_center, scale = ref$x_scale)
  Xs[!is.finite(Xs)] <- 0
  
  predictedgae <- as.numeric(predict(ref$new_model, newx = Xs, s = "lambda.min"))
  
  pred_bm_age <- as.numeric(
    predict(ref$modelbias, newdata = data.frame(predictedgae = predictedgae))
  )
  
  list(
    predictedgae = predictedgae,
    pred_bm_age = pred_bm_age
  )
}

# -----------------------------
# Apply one BM-retrained model
# -----------------------------
apply_one_class <- function(class_tag) {
  message("\n==============================")
  message("Applying BM-retrained model: ", class_tag)
  message("==============================")
  
  ref_file <- file.path(modeldir, paste0("NBM_", class_tag, "_glmnet_reference_cell_split.rds"))
  
  if (!file.exists(ref_file)) {
    warning("Missing model file: ", ref_file)
    return(NULL)
  }
  
  ref <- readRDS(ref_file)
  
  marker_full <- as.character(feature_set[[class_tag]])
  genes_needed <- intersect(rownames(E), marker_full)
  cells_idx <- which(seu$celltype_collapsed == class_tag)
  
  message("Cells: ", length(cells_idx))
  message("Feature-set overlap genes: ", length(genes_needed))
  message("Reference gene_cols: ", length(ref$gene_cols))
  
  if (!length(cells_idx)) return(NULL)
  
  missing_ref_genes <- setdiff(ref$gene_cols, rownames(E))
  present_ref_genes <- intersect(ref$gene_cols, rownames(E))
  
  message("Reference genes present in E: ", length(present_ref_genes))
  message("Reference genes missing in E, padded as 0: ", length(missing_ref_genes))
  
  expr_mat <- as.matrix(E[present_ref_genes, cells_idx, drop = FALSE])
  storage.mode(expr_mat) <- "double"
  
  df <- as.data.frame(t(expr_mat))
  
  if (length(missing_ref_genes) > 0) {
    missing_mat <- matrix(
      0,
      nrow = nrow(df),
      ncol = length(missing_ref_genes),
      dimnames = list(NULL, missing_ref_genes)
    )
    df <- cbind(df, as.data.frame(missing_mat))
  }
  
  df <- df[, ref$gene_cols, drop = FALSE]
  
  df$sample <- seu$sample[cells_idx]
  df$dataset <- seu$dataset[cells_idx]
  df$stage_model <- seu$stage_model[cells_idx]
  df$event_model <- seu$event_model[cells_idx]
  df$age_years <- seu$age_years[cells_idx]
  df$cell_type <- class_tag
  
  gene_cols <- ref$gene_cols
  
  preprocessed <- df %>%
    group_by(sample, dataset, stage_model, event_model, age_years, cell_type) %>%
    nest() %>%
    ungroup()
  
  message("Number of sample/state groups: ", nrow(preprocessed))
  
  pb_groups <- progress_bar$new(
    format = paste0("  ", class_tag, " pseudocells [:bar] :current/:total :percent eta: :eta"),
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
  
  preprocessed[, gene_cols] <- lapply(
    preprocessed[, gene_cols, drop = FALSE],
    function(x) {
      x <- as.numeric(x)
      x[!is.finite(x)] <- 0
      x
    }
  )
  
  pred <- predict_bm_ref(ref, preprocessed)
  
  preprocessed$predictedgae_bm <- pred$predictedgae
  preprocessed$pred_bm_retrained_age <- pred$pred_bm_age
  preprocessed$n_ref_genes <- length(ref$gene_cols)
  preprocessed$n_ref_genes_present <- length(present_ref_genes)
  preprocessed$n_ref_genes_missing <- length(missing_ref_genes)
  
  sample_summary <- preprocessed %>%
    group_by(sample, dataset, stage_model, event_model, cell_type) %>%
    summarise(
      n_pseudocells = dplyr::n(),
      mean_bm_retrained_age = mean(pred_bm_retrained_age, na.rm = TRUE),
      sd_bm_retrained_age = sd(pred_bm_retrained_age, na.rm = TRUE),
      age_years = median(age_years, na.rm = TRUE),
      n_ref_genes = dplyr::first(n_ref_genes),
      n_ref_genes_present = dplyr::first(n_ref_genes_present),
      n_ref_genes_missing = dplyr::first(n_ref_genes_missing),
      .groups = "drop"
    )
  
  write.table(
    preprocessed,
    file = file.path(outdir, paste0("bm_retrained_pseudocell_predictions_", class_tag, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  write.table(
    sample_summary,
    file = file.path(outdir, paste0("bm_retrained_sample_summary_", class_tag, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  saveRDS(
    sample_summary,
    file = file.path(outdir, paste0("bm_retrained_sample_summary_", class_tag, ".rds"))
  )
  
  stage_order <- c("NBM", "MGUS", "SMM", "NDMM", "RRMM")
  
  ss_stage <- sample_summary %>%
    filter(stage_model %in% stage_order) %>%
    mutate(stage_model = factor(stage_model, levels = stage_order))
  
  p_violin <- ggplot(
    ss_stage,
    aes(x = stage_model, y = mean_bm_retrained_age, fill = stage_model)
  ) +
    geom_violin(trim = FALSE, alpha = 0.35) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.9) +
    geom_jitter(width = 0.12, size = 1.5, alpha = 0.5) +
    labs(
      x = "Disease stage",
      y = "Mean BM-retrained immune age",
      title = paste0("BM-retrained ", class_tag, " immune age by stage")
    ) +
    theme_classic(base_size = 14) +
    theme(legend.position = "none")
  
  ggsave(
    file.path(plotdir, paste0("bm_retrained_violin_by_stage_", class_tag, ".png")),
    p_violin,
    width = 7,
    height = 5,
    dpi = 300
  )
  
  df_age <- sample_summary %>%
    filter(!is.na(age_years), age_years > 20)
  
  p_age <- ggplot(
    df_age,
    aes(x = age_years, y = mean_bm_retrained_age, color = dataset)
  ) +
    geom_point(aes(size = n_pseudocells), alpha = 0.75) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", alpha = 0.6) +
    labs(
      x = "Chronological age",
      y = "Mean BM-retrained immune age",
      color = "Dataset",
      title = paste0(class_tag, " BM-retrained immune age vs chronological age")
    ) +
    theme_classic(base_size = 14)
  
  ggsave(
    file.path(plotdir, paste0("bm_retrained_age_vs_chrono_by_dataset_", class_tag, ".png")),
    p_age,
    width = 9,
    height = 6,
    dpi = 300
  )
  
  list(
    pseudocell_predictions = preprocessed,
    sample_summary = sample_summary
  )
}

# -----------------------------
# Run all classes
# -----------------------------
results <- list()

for (ct in classes) {
  results[[ct]] <- apply_one_class(ct)
}

results <- results[!vapply(results, is.null, logical(1))]

all_pseudocells <- bind_rows(lapply(results, `[[`, "pseudocell_predictions"))
all_sample_summary <- bind_rows(lapply(results, `[[`, "sample_summary"))

write.table(
  all_pseudocells,
  file = file.path(outdir, "bm_retrained_pseudocell_predictions_all_celltypes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  all_sample_summary,
  file = file.path(outdir, "bm_retrained_sample_summary_all_celltypes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(
  all_sample_summary,
  file = file.path(outdir, "bm_retrained_sample_summary_all_celltypes.rds")
)

message("Done.")
message("Saved results to: ", outdir)
message("Saved plots to: ", plotdir)



all_sample_summary <- bind_rows(lapply(results, `[[`, "sample_summary"))





# -----------------------------
# Boxplots + stats: BM-retrained immune age by cell type and stage
# -----------------------------
suppressPackageStartupMessages({
  library(rstatix)
})

stage_order <- c("NBM", "MGUS", "SMM", "NDMM", "RRMM")
cell_order <- c("B", "CD4T", "CD8T", "MONO", "NK")

stats_df <- all_sample_summary %>%
  filter(
    stage_model %in% stage_order,
    cell_type %in% cell_order,
    !is.na(mean_bm_retrained_age)
  ) %>%
  mutate(
    stage_model = factor(stage_model, levels = stage_order),
    cell_type = factor(cell_type, levels = cell_order)
  )

# Boxplot: cell types within disease stage
p_box_celltype_by_stage <- ggplot(
  stats_df,
  aes(x = cell_type, y = mean_bm_retrained_age, fill = cell_type)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 1.3, alpha = 0.45) +
  facet_wrap(~ stage_model, scales = "free_y") +
  labs(
    x = "Cell type",
    y = "Mean BM-retrained immune age",
    title = "BM-retrained immune age by cell type across disease stages"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  file.path(plotdir, "bm_retrained_boxplot_celltype_by_stage.png"),
  p_box_celltype_by_stage,
  width = 11,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(plotdir, "bm_retrained_boxplot_celltype_by_stage.pdf"),
  p_box_celltype_by_stage,
  width = 11,
  height = 6
)

# Boxplot: stages within each cell type
p_box_stage_by_celltype <- ggplot(
  stats_df,
  aes(x = stage_model, y = mean_bm_retrained_age, fill = stage_model)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 1.3, alpha = 0.45) +
  facet_wrap(~ cell_type, scales = "free_y") +
  labs(
    x = "Disease stage",
    y = "Mean BM-retrained immune age",
    title = "BM-retrained immune age by disease stage within cell type"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  file.path(plotdir, "bm_retrained_boxplot_stage_by_celltype.png"),
  p_box_stage_by_celltype,
  width = 11,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(plotdir, "bm_retrained_boxplot_stage_by_celltype.pdf"),
  p_box_stage_by_celltype,
  width = 11,
  height = 6
)

# Stats: within each stage, compare cell types
kw_celltype_by_stage <- stats_df %>%
  group_by(stage_model) %>%
  kruskal_test(mean_bm_retrained_age ~ cell_type)

pairwise_celltype_by_stage <- stats_df %>%
  group_by(stage_model) %>%
  pairwise_wilcox_test(
    mean_bm_retrained_age ~ cell_type,
    p.adjust.method = "BH"
  )

# Stats: within each cell type, compare stages
kw_stage_by_celltype <- stats_df %>%
  group_by(cell_type) %>%
  kruskal_test(mean_bm_retrained_age ~ stage_model)

pairwise_stage_by_celltype <- stats_df %>%
  group_by(cell_type) %>%
  pairwise_wilcox_test(
    mean_bm_retrained_age ~ stage_model,
    p.adjust.method = "BH"
  )

write.table(
  kw_celltype_by_stage,
  file = file.path(outdir, "stats_kruskal_celltype_by_stage.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  pairwise_celltype_by_stage,
  file = file.path(outdir, "stats_pairwise_wilcox_celltype_by_stage.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  kw_stage_by_celltype,
  file = file.path(outdir, "stats_kruskal_stage_by_celltype.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  pairwise_stage_by_celltype,
  file = file.path(outdir, "stats_pairwise_wilcox_stage_by_celltype.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

print(p_box_celltype_by_stage)
print(p_box_stage_by_celltype)
print(kw_celltype_by_stage)
print(kw_stage_by_celltype)





stage_order <- c("NBM", "MGUS", "SMM", "NDMM", "RRMM")
cell_order <- c("B", "CD4T", "CD8T", "MONO", "NK")

stats_df <- all_sample_summary %>%
  filter(
    stage_model %in% stage_order,
    cell_type %in% cell_order,
    !is.na(mean_bm_retrained_age)
  ) %>%
  mutate(
    stage_model = factor(stage_model, levels = stage_order),
    cell_type = factor(cell_type, levels = cell_order)
  )

p_stage_by_celltype <- ggplot(
  stats_df,
  aes(x = stage_model, y = mean_bm_retrained_age, fill = stage_model)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 1.3, alpha = 0.45) +
  facet_wrap(~ cell_type, scales = "free_y") +
  labs(
    x = "Disease stage",
    y = "Mean BM-retrained immune age",
    title = "BM-retrained immune age across NBM → MGUS → SMM → NDMM → RRMM by cell type"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(
  file.path(plotdir, "bm_retrained_stage_progression_by_celltype_boxplot.png"),
  p_stage_by_celltype,
  width = 11,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(plotdir, "bm_retrained_stage_progression_by_celltype_boxplot.pdf"),
  p_stage_by_celltype,
  width = 11,
  height = 6
)

print(p_stage_by_celltype)

