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

outdir <- file.path(PROJECT, "results", "ciim_pbmc_scimmuneage_multi")
plotdir <- file.path(PROJECT, "plots", "ciim_pbmc_scimmuneage_multi")
logdir <- file.path(PROJECT, "logs")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(plotdir, recursive = TRUE, showWarnings = FALSE)
dir.create(logdir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# Load official CIIM/scImmuAging models
# -----------------------------
model_set <- readRDS(
  system.file("data", "all_model.RDS", package = "scImmuAging")
)

feature_set <- readRDS(
  system.file("data", "all_model_inputfeatures.RDS", package = "scImmuAging")
)

celltype_map <- list(
  CD4T = c(
    "Naive CD4 T cell",
    "Memory CD4 T cell",
    "Treg cell"
  ),
  CD8T = c(
    "Naive CD8 T cell",
    "GZMK CD8 T cell",
    "GZMB CD8 T cell",
    "MAIT cell"
  ),
  Mono = c(
    "CD16 monocyte",
    "MHCII high CD14 monocyte",
    "MHCII low CD14 monocyte"
  ),
  NK = c(
    "CD16 NK cell",
    "CD56 NK cell",
    "Tissue-resident NK cell",
    "ILC"
  ),
  B = c(
    "Naive B cell",
    "Memory B cell"
  )
)

classes <- intersect(names(celltype_map), intersect(names(model_set), names(feature_set)))

message("Running CIIM/scImmuAging classes: ", paste(classes, collapse = ", "))

# -----------------------------
# Load Seurat object
# -----------------------------
seu <- readRDS(rds_in)
DefaultAssay(seu) <- "RNA"

message("Loaded Seurat object:")
print(seu)

if (!"preserved" %in% colnames(seu@meta.data)) {
  stop("Missing metadata column: preserved")
}

# -----------------------------
# Derive celltype_collapsed from preserved
# -----------------------------
seu$celltype_collapsed <- NA_character_

for (ct in names(celltype_map)) {
  labs <- celltype_map[[ct]]
  seu$celltype_collapsed[as.character(seu$preserved) %in% labs] <- ct
}

seu$celltype_collapsed <- factor(seu$celltype_collapsed)

message("Celltype collapsed table:")
print(table(seu$celltype_collapsed, useNA = "ifany"))

message("Preserved labels captured by class:")
for (ct in classes) {
  message("\n", ct)
  print(table(seu$preserved[seu$celltype_collapsed == ct], useNA = "ifany"))
}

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
# Run one class
# -----------------------------
run_one_class <- function(class_tag) {
  message("\n==============================")
  message("Running class: ", class_tag)
  message("==============================")
  
  model <- model_set[[class_tag]]
  marker_full <- as.character(feature_set[[class_tag]])
  
  genes_needed <- intersect(rownames(E), marker_full)
  cells_idx <- which(seu$celltype_collapsed == class_tag)
  
  message(class_tag, " cells: ", length(cells_idx))
  message(class_tag, " overlapping feature-set genes: ", length(genes_needed))
  
  if (!length(cells_idx)) {
    warning("No cells found for ", class_tag)
    return(NULL)
  }
  
  if (!length(genes_needed)) {
    warning("No overlapping genes found for ", class_tag)
    return(NULL)
  }
  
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
  
  preprocessed <- df %>%
    group_by(sample, dataset, stage_model, event_model, age_years, cell_type) %>%
    nest() %>%
    ungroup()
  
  message("Number of sample/state groups for ", class_tag, ": ", nrow(preprocessed))
  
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
  
  pred <- as.numeric(predict(
    model,
    newx = X_full,
    s = "lambda.min"
  ))
  
  preprocessed$pred_pbmc_immune_age <- pred
  preprocessed$n_model_features <- length(model_features)
  preprocessed$n_present_features <- length(present_genes)
  preprocessed$n_missing_features <- length(missing_genes)
  
  sample_summary <- preprocessed %>%
    group_by(sample, dataset, stage_model, event_model, cell_type) %>%
    summarise(
      n_pseudocells = dplyr::n(),
      mean_pbmc_immune_age = mean(pred_pbmc_immune_age, na.rm = TRUE),
      sd_pbmc_immune_age = sd(pred_pbmc_immune_age, na.rm = TRUE),
      age_years = median(age_years, na.rm = TRUE),
      n_model_features = dplyr::first(n_model_features),
      n_present_features = dplyr::first(n_present_features),
      n_missing_features = dplyr::first(n_missing_features),
      .groups = "drop"
    )
  
  write.table(
    preprocessed,
    file = file.path(outdir, paste0("pseudocell_predictions_", class_tag, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  write.table(
    sample_summary,
    file = file.path(outdir, paste0("sample_summary_", class_tag, ".tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  saveRDS(
    sample_summary,
    file = file.path(outdir, paste0("sample_summary_", class_tag, ".rds"))
  )
  
  stage_order <- c("NBM", "MGUS", "SMM", "NDMM", "RRMM")
  
  ss_stage <- sample_summary %>%
    filter(stage_model %in% stage_order) %>%
    mutate(stage_model = factor(stage_model, levels = stage_order))
  
  p_violin <- ggplot(
    ss_stage,
    aes(x = stage_model, y = mean_pbmc_immune_age, fill = stage_model)
  ) +
    geom_violin(trim = FALSE, alpha = 0.75) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +
    geom_jitter(width = 0.12, size = 1.5, alpha = 0.55) +
    labs(
      x = "Disease stage",
      y = "Mean CIIM PBMC predicted immune age",
      title = paste0("Mean ", class_tag, " immune age by disease stage")
    ) +
    theme_classic(base_size = 14) +
    theme(legend.position = "none")
  
  ggsave(file.path(plotdir, paste0("violin_by_stage_", class_tag, ".pdf")), p_violin, width = 7, height = 5)
  ggsave(file.path(plotdir, paste0("violin_by_stage_", class_tag, ".png")), p_violin, width = 7, height = 5, dpi = 300)
  
  p_box <- ggplot(
    ss_stage,
    aes(x = stage_model, y = mean_pbmc_immune_age, fill = stage_model)
  ) +
    geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.55) +
    geom_jitter(width = 0.12, size = 1.5, alpha = 0.55) +
    labs(
      x = "Disease stage",
      y = "Mean CIIM PBMC predicted immune age",
      title = paste0("Mean ", class_tag, " immune age by disease stage")
    ) +
    theme_classic(base_size = 14) +
    theme(legend.position = "none")
  
  ggsave(file.path(plotdir, paste0("boxplot_by_stage_", class_tag, ".pdf")), p_box, width = 7, height = 5)
  ggsave(file.path(plotdir, paste0("boxplot_by_stage_", class_tag, ".png")), p_box, width = 7, height = 5, dpi = 300)
  
  df_age <- sample_summary %>%
    filter(!is.na(age_years), age_years > 20)
  
  p_age <- ggplot(
    df_age,
    aes(x = age_years, y = mean_pbmc_immune_age, color = dataset)
  ) +
    geom_point(aes(size = n_pseudocells), alpha = 0.75) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", alpha = 0.6) +
    labs(
      x = "Chronological age",
      y = "Mean CIIM PBMC predicted immune age",
      color = "Dataset",
      title = paste0(class_tag, " immune age vs chronological age by dataset")
    ) +
    theme_classic(base_size = 14)
  
  ggsave(file.path(plotdir, paste0("age_vs_chrono_by_dataset_", class_tag, ".pdf")), p_age, width = 9, height = 6)
  ggsave(file.path(plotdir, paste0("age_vs_chrono_by_dataset_", class_tag, ".png")), p_age, width = 9, height = 6, dpi = 300)
  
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
  results[[ct]] <- run_one_class(ct)
}

results <- results[!vapply(results, is.null, logical(1))]

all_pseudocells <- bind_rows(lapply(results, `[[`, "pseudocell_predictions"))
all_sample_summary <- bind_rows(lapply(results, `[[`, "sample_summary"))

write.table(
  all_pseudocells,
  file = file.path(outdir, "pseudocell_predictions_all_celltypes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  all_sample_summary,
  file = file.path(outdir, "sample_summary_all_celltypes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(
  all_sample_summary,
  file = file.path(outdir, "sample_summary_all_celltypes.rds")
)

message("Done.")
message("Saved results to: ", outdir)
message("Saved plots to: ", plotdir)