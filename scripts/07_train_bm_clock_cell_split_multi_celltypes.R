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
outdir <- file.path(PROJECT, "results", "bm_retrained_cell_split")
modeldir <- file.path(PROJECT, "models", "bm_retrained_cell_split")
plotdir <- file.path(PROJECT, "plots", "bm_retrained_cell_split")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(modeldir, recursive = TRUE, showWarnings = FALSE)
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
message("Training BM clocks for: ", paste(classes, collapse = ", "))

seu <- readRDS(rds_in)
DefaultAssay(seu) <- "RNA"

# NBM only, with age
seu <- subset(seu, subset = stage_model == "NBM" & !is.na(age_years) & age_years > 20)

seu$celltype_collapsed <- NA_character_
for (ct in names(celltype_map)) {
  seu$celltype_collapsed[as.character(seu$preserved) %in% celltype_map[[ct]]] <- ct
}
seu$celltype_collapsed <- factor(seu$celltype_collapsed)

print(table(seu$celltype_collapsed, useNA = "ifany"))

seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = TRUE)
E_raw <- GetAssayData(seu, layer = "data")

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
} else {
  map <- map_symbol_to_ensg(rn)
  ensg_ids <- ifelse(rn %in% names(map), unname(map[rn]), rn)
  E_ensg <- rowsum_any(E_raw, group_ids = ensg_ids)
  rownames(E_ensg) <- unique(ensg_ids)
}

E <- E_ensg[grepl("^ENSG", rownames(E_ensg)), , drop = FALSE]

pseudocell <- function(input, gene_cols, size = 15, n = 100, replace = "dynamic") {
  gc <- intersect(gene_cols, colnames(input))
  if (!length(gc)) stop("No gene columns found.")
  
  input_num <- input[, gc, drop = FALSE]
  input_num <- as.data.frame(lapply(input_num, function(x) as.numeric(as.character(x))))
  
  if (replace == "dynamic") replace <- nrow(input_num) <= size
  
  out <- matrix(NA_real_, nrow = n, ncol = length(gc), dimnames = list(NULL, gc))
  
  for (i in seq_len(n)) {
    rows <- sample(seq_len(nrow(input_num)), size = size, replace = replace)
    out[i, ] <- colMeans(input_num[rows, , drop = FALSE], na.rm = TRUE)
  }
  
  tibble::as_tibble(out)
}

predict_cvglmnet_scaled <- function(model, df, gene_cols, center, scale, s = "lambda.min") {
  X <- as.matrix(df[, gene_cols, drop = FALSE])
  Xs <- scale(X, center = center, scale = scale)
  as.numeric(predict(model, newx = Xs, s = s))
}

train_one_class <- function(class_tag) {
  message("\n==============================")
  message("Training BM cell-split model: ", class_tag)
  message("==============================")
  
  marker_full <- as.character(feature_set[[class_tag]])
  genes_needed <- intersect(rownames(E), marker_full)
  cells_idx <- which(seu$celltype_collapsed == class_tag)
  
  message("Cells: ", length(cells_idx))
  message("Overlapping genes: ", length(genes_needed))
  
  if (!length(cells_idx) || !length(genes_needed)) return(NULL)
  
  expr_mat <- as.matrix(E[genes_needed, cells_idx, drop = FALSE])
  storage.mode(expr_mat) <- "double"
  
  expr_matr <- as.data.frame(t(expr_mat))
  expr_matr$sample <- seu$sample[cells_idx]
  expr_matr$dataset <- seu$dataset[cells_idx]
  expr_matr$age_years <- seu$age_years[cells_idx]
  expr_matr$cell_type <- class_tag
  
  expr_matr <- expr_matr %>%
    filter(!is.na(age_years), is.finite(age_years), age_years > 20)
  
  gene_cols <- setdiff(
    colnames(expr_matr),
    c("sample", "dataset", "age_years", "cell_type")
  )
  
  expr_matr[, gene_cols] <- lapply(expr_matr[, gene_cols, drop = FALSE], as.numeric)
  
  n <- nrow(expr_matr)
  idx <- sample.int(n, size = floor(0.8 * n))
  
  train <- expr_matr[idx, , drop = FALSE]
  test  <- expr_matr[-idx, , drop = FALSE]
  
  preprocessed_train <- train %>%
    group_by(sample, dataset, age_years, cell_type) %>%
    nest() %>%
    mutate(pseudocells = map(data, pseudocell, gene_cols = gene_cols)) %>%
    dplyr::select(-data) %>%
    unnest(pseudocells)
  
  nbins <- 20
  age_bin <- cut(preprocessed_train$age_years, breaks = nbins, include.lowest = TRUE)
  bin_counts <- as.numeric(table(age_bin))
  names(bin_counts) <- levels(age_bin)
  
  sample.weight <- 1 / bin_counts[as.character(age_bin)]
  sample.weight <- sample.weight / mean(sample.weight)
  
  
  # -----------------------------
  # Clean pseudocell matrices before glmnet
  # -----------------------------
  preprocessed_train[, gene_cols] <- lapply(
    preprocessed_train[, gene_cols, drop = FALSE],
    function(x) {
      x <- as.numeric(x)
      x[!is.finite(x)] <- 0
      x
    }
  )
  
  X_train <- as.matrix(preprocessed_train[, gene_cols, drop = FALSE])
  X_train[!is.finite(X_train)] <- 0
  
  X_train_sc <- scale(X_train)
  X_train_sc[!is.finite(X_train_sc)] <- 0
  
  x_center <- attr(X_train_sc, "scaled:center")
  x_scale  <- attr(X_train_sc, "scaled:scale")
  
  x_center[!is.finite(x_center)] <- 0
  x_scale[!is.finite(x_scale) | x_scale == 0] <- 1
  
  new_model <- cv.glmnet(
    x = X_train_sc,
    y = preprocessed_train$age_years,
    type.measure = "mae",
    standardize = FALSE,
    relax = FALSE,
    weights = sample.weight,
    nfolds = 5
  )
  
  preprocessed_train$predictedgae <- predict_cvglmnet_scaled(
    new_model,
    preprocessed_train,
    gene_cols,
    x_center,
    x_scale
  )
  
  modelbias <- lm(
    age_years ~ poly(predictedgae, degree = 2, raw = TRUE),
    data = preprocessed_train
  )
  
  preprocessed_train$pred_bm_age <- as.numeric(
    predict(modelbias, newdata = preprocessed_train)
  )
  
  train_summary <- preprocessed_train %>%
    group_by(sample, dataset, cell_type) %>%
    summarise(
      split = "train",
      n_pseudocells = dplyr::n(),
      mean_bm_age = mean(pred_bm_age, na.rm = TRUE),
      sd_bm_age = sd(pred_bm_age, na.rm = TRUE),
      age_years = median(age_years, na.rm = TRUE),
      .groups = "drop"
    )
  
  preprocessed_test <- test %>%
    group_by(sample, dataset, age_years, cell_type) %>%
    nest() %>%
    mutate(pseudocells = map(data, pseudocell, gene_cols = gene_cols)) %>%
    dplyr::select(-data) %>%
    unnest(pseudocells)
  
  preprocessed_test$predictedgae <- predict_cvglmnet_scaled(
    new_model,
    preprocessed_test,
    gene_cols,
    x_center,
    x_scale
  )
  
  preprocessed_test$pred_bm_age <- as.numeric(
    predict(modelbias, newdata = preprocessed_test)
  )
  
  test_summary <- preprocessed_test %>%
    group_by(sample, dataset, cell_type) %>%
    summarise(
      split = "test",
      n_pseudocells = dplyr::n(),
      mean_bm_age = mean(pred_bm_age, na.rm = TRUE),
      sd_bm_age = sd(pred_bm_age, na.rm = TRUE),
      age_years = median(age_years, na.rm = TRUE),
      .groups = "drop"
    )
  
  summary_all <- bind_rows(train_summary, test_summary)
  
  r_val <- suppressWarnings(cor(
    test_summary$age_years,
    test_summary$mean_bm_age,
    use = "complete.obs"
  ))
  
  fit <- lm(mean_bm_age ~ age_years, data = test_summary)
  r2_val <- summary(fit)$r.squared
  mae_val <- mean(abs(test_summary$mean_bm_age - test_summary$age_years), na.rm = TRUE)
  mse_val <- mean((test_summary$mean_bm_age - test_summary$age_years)^2, na.rm = TRUE)
  
  metrics <- tibble(
    cell_type = class_tag,
    n_cells = n,
    n_train_cells = nrow(train),
    n_test_cells = nrow(test),
    n_train_pseudocells = nrow(preprocessed_train),
    n_test_pseudocells = nrow(preprocessed_test),
    n_model_genes = length(gene_cols),
    n_selected_genes = sum(coef(new_model, s = "lambda.min")[-1] != 0),
    test_r = r_val,
    test_r2 = r2_val,
    test_mae = mae_val,
    test_mse = mse_val
  )
  
  write.table(
    summary_all,
    file = file.path(outdir, paste0("bm_cell_split_sample_summary_", class_tag, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  write.table(
    metrics,
    file = file.path(outdir, paste0("bm_cell_split_metrics_", class_tag, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  saveRDS(
    list(
      new_model = new_model,
      modelbias = modelbias,
      x_center = x_center,
      x_scale = x_scale,
      gene_cols = gene_cols,
      nbins = nbins,
      class_tag = class_tag,
      celltype_labels = celltype_map[[class_tag]],
      split_type = "cell_split",
      metrics = metrics
    ),
    file = file.path(modeldir, paste0("NBM_", class_tag, "_glmnet_reference_cell_split.rds"))
  )
  
  p <- ggplot(test_summary, aes(x = age_years, y = mean_bm_age)) +
    geom_point(aes(size = n_pseudocells), alpha = 0.8) +
    geom_smooth(method = "lm", se = FALSE, colour = "skyblue") +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", alpha = 0.6) +
    labs(
      x = "Chronological age",
      y = "BM-retrained predicted immune age",
      title = paste0("NBM BM-retrained clock TEST: ", class_tag)
    ) +
    theme_classic(base_size = 14)
  
  ggsave(
    file.path(plotdir, paste0("bm_cell_split_test_age_vs_pred_", class_tag, ".png")),
    p,
    width = 7,
    height = 5,
    dpi = 300
  )
  
  print(p)
  
  list(summary = summary_all, metrics = metrics)
}

pb <- progress_bar$new(
  format = " training [:bar] :current/:total :percent eta: :eta",
  total = length(classes),
  clear = FALSE,
  width = 80
)

results <- list()

for (ct in classes) {
  pb$tick()
  results[[ct]] <- train_one_class(ct)
}

results <- results[!vapply(results, is.null, logical(1))]

all_summary <- bind_rows(lapply(results, `[[`, "summary"))
all_metrics <- bind_rows(lapply(results, `[[`, "metrics"))

write.table(
  all_summary,
  file = file.path(outdir, "bm_cell_split_sample_summary_all_celltypes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  all_metrics,
  file = file.path(outdir, "bm_cell_split_metrics_all_celltypes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(
  all_summary,
  file = file.path(outdir, "bm_cell_split_sample_summary_all_celltypes.rds")
)

message("Done.")
message("Saved models to: ", modeldir)
message("Saved results to: ", outdir)
message("Saved plots to: ", plotdir)